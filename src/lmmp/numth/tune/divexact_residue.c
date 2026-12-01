/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation; either version 3 of
 *  the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library.  If not, see
 *  <https://www.gnu.org/licenses/>.
 *
 *  SPDX-License-Identifier: LGPL-3.0-or-later
 */

#include <stdlib.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/kernels.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: DIVEXACT_RESIDUE_THRESHOLD。
Dispatch: nn >= T 时每次求 2 limb 商，否则逐 limb 求商。
Forced paths: 经 lmmp_divexact_1_ 调用，逐 limb 路绑定 T=nn+1，residue 路绑定 T=nn。
Equivalence: 每次调用只读取一次阈值，且两条路径都不递归。
Scoring: 对独立输出和就地计算取等权平均，两种输出均稳定的长度才计分。
Oracle: 两条路径均须还原构造被除数时使用的商，并核对实际分派结果。
*/
enum { MAX_NN = 96, CANDIDATE_MAX = MAX_NN + 1 };

typedef struct {
    mp_ptr np, q, dst, copies, cursor;
    mp_size_t nn;
    mp_limb_t d, dinv;
    mp_size_t saved_threshold;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
} tune_state;

static void bind_scalar(void* opaque) {
    const tune_state* state = opaque;
    lmmp_tune_DIVEXACT_RESIDUE_THRESHOLD = state->nn + 1;
}

static void bind_residue(void* opaque) {
    const tune_state* state = opaque;
    lmmp_tune_DIVEXACT_RESIDUE_THRESHOLD = state->nn;
}

static void reset_output(void* opaque) {
    const tune_state* state = opaque;
    lmmp_fill(state->dst, state->dst + state->nn, LIMB_MAX);
}

static void reset_batch(void* opaque, mp_size_t count) {
    tune_state* state = opaque;
    for (mp_size_t i = 0; i < count; ++i)
        lmmp_copy(state->copies + i * state->nn, state->np, state->nn);
    state->cursor = state->copies;
}

static mp_limb_t call_separate(void* opaque) {
    const tune_state* state = opaque;
    lmmp_divexact_1_(state->dst, state->np, state->nn, state->d, state->dinv);
    return state->dst[0] ^ state->dst[state->nn - 1];
}

static mp_limb_t call_inplace(void* opaque) {
    tune_state* state = opaque;
    mp_ptr np = state->cursor;
    state->cursor += state->nn;
    lmmp_divexact_1_(np, np, state->nn, state->d, state->dinv);
    return np[0] ^ np[state->nn - 1];
}

static bool check_path(const lmmp_tune_bench* bench, bool residue) {
    tune_state* state = bench->context;
    mp_srcptr result = state->dst;
    bench->bind(state);
    if (bench->reset_batch != NULL) {
        bench->reset_batch(state, 1);
        result = state->copies;
    } else {
        bench->reset(state);
    }
    lmmp_tune_divexact_1_used_residue = !residue;
    bench->call(state);
    return lmmp_tune_divexact_1_used_residue == residue && lmmp_cmp_(result, state->q, state->nn) == 0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->np = alloc_limbs((3 + LMMP_TUNE_BATCH_COPIES) * MAX_NN);
    if (state->np == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->q = state->np + MAX_NN;
    state->dst = state->q + MAX_NN;
    state->copies = state->dst + MAX_NN;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_DIVEXACT_RESIDUE_THRESHOLD = state->saved_threshold;
    if (state->np != NULL) lmmp_free(state->np);
}

static int measure_point(void* opaque,
                         const lmmp_tune_options* options,
                         mp_size_t nn,
                         double* low_us,
                         double* high_us,
                         bool* stable) {
    tune_state* state = opaque;
    state->nn = nn;
    const mp_limb_t seed = (mp_limb_t)(options->seed + 2 * nn);
    fill_random(&state->d, 1, seed);
    state->d |= 1;
    if (nn == 1) {
        state->d >>= 2;
        state->d |= 1;
        state->q[0] = 3;
        lmmp_mul_1_(state->np, state->q, 1, state->d);
    } else {
        fill_random(state->q, nn - 1, seed + 1);
        state->q[nn - 1] = 0;
        state->np[nn - 1] = lmmp_mul_1_(state->np, state->q, nn - 1, state->d);
    }
    state->dinv = lmmp_binvert_ulong_(state->d);

    *low_us = *high_us = 0;
    *stable = true;
    for (int inplace = 0; inplace <= 1; ++inplace) {
        const char* output = inplace ? "inplace" : "separate";
        const lmmp_tune_bench scalar = {
            .bind = bind_scalar,
            .reset = inplace ? NULL : reset_output,
            .reset_batch = inplace ? reset_batch : NULL,
            .call = inplace ? call_inplace : call_separate,
            .context = state,
        };
        lmmp_tune_bench residue = scalar;
        residue.bind = bind_residue;
        if (!check_path(&scalar, false) || !check_path(&residue, true)) {
            fprintf(stderr, "divexact_1 path or quotient mismatch at nn=%llu output=%s\n",
                    (unsigned long long)nn, output);
            return EXIT_FAILURE;
        }
        double scalar_us, scalar_mad, residue_us, residue_mad;
        unsigned retries;
        bool pair_stable;
        if (!lmmp_tune_measure_pair(&scalar, &residue, options, &scalar_us, &scalar_mad,
                                    &residue_us, &residue_mad, &retries, &pair_stable)) {
            fprintf(stderr, "measurement failed at nn=%llu output=%s\n", (unsigned long long)nn, output);
            return EXIT_FAILURE;
        }
        lmmp_tune_verbosef(options,
                           "point nn=%llu output=%s scalar_us=%.6f scalar_mad=%.6f "
                           "residue_us=%.6f residue_mad=%.6f retries=%u stable=%d\n",
                           (unsigned long long)nn, output, scalar_us, scalar_mad, residue_us, residue_mad,
                           retries, pair_stable);
        *low_us += 0.5 * scalar_us;
        *high_us += 0.5 * residue_us;
        *stable = *stable && pair_stable;
    }
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    const lmmp_tune_simple_1d spec = {
        .parameter = "DIVEXACT_RESIDUE_THRESHOLD",
        .min_n = 1,
        .max_n = MAX_NN,
        .step_n = 1,
        .candidate_min = 1,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = 1,
        .current = (int)state->saved_threshold,
        .point_count = MAX_NN,
        .measure_point = measure_point,
    };
    return lmmp_tune_run_simple_1d(&spec, options, progress, state, state->scores, state->counts);
}

int main(int argc, char** argv) {
    tune_state state = {.saved_threshold = lmmp_tune_DIVEXACT_RESIDUE_THRESHOLD};
    const lmmp_tune_param_value parameter = {
        .name = "DIVEXACT_RESIDUE_THRESHOLD",
        .default_value = DIVEXACT_RESIDUE_THRESHOLD,
        .current_value = (double)state.saved_threshold,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_divexact_residue",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_divexact_1_ dispatch (nn >= threshold)",
        .params = &parameter,
        .param_count = 1,
        .candidates = "1..97 step 1 (97 uses the scalar path for all sampled inputs)",
        .inputs = "nn=1..96, odd divisors, separate and in-place output",
        .total_points = MAX_NN,
    };
    static const char* const extra_info[] = {
        "forced_paths=scalar at T=nn+1; residue at T=nn, including high inverse setup",
        "oracle=both paths reproduce the constructed quotient and reach the selected branch",
        "score=mean elapsed time for the two output modes, using lengths stable in both modes",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
