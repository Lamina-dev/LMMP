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

/*
Tune target: DIVEXACT_DIVIDE_MODM_THRESHOLD。
Dispatch: 每点调用完整的 lmmp_divexact_divide_。
Forced paths: 全乘绑定 T=qn+1，梅森乘法绑定 T=qn。
Equivalence: 阈值只在测量的这一层读取。
Scoring: 每点除以该点最快耗时后再等权计分。
Oracle: 两路都与构造被除数时使用的商对拍。
*/
enum {
    MIN_QN = 64, CANDIDATE_MAX = 4096, STEP_QN = 32, MAX_QN = 8192,
    MAX_DN = 2 * MAX_QN, MAX_NN = MAX_DN + MAX_QN - 1,
    SHAPE_COUNT = 2,
    GRID_POINTS = 2 * ((CANDIDATE_MAX - MIN_QN) / STEP_QN + 1)
};

static const char parameter_name[] = "DIVEXACT_DIVIDE_MODM_THRESHOLD";
static const mp_size_t tail_qn[] = {4608, 6144, MAX_QN};

typedef struct {
    mp_ptr np, dp, q, dst;
    mp_size_t nn, dn, qn, saved_threshold;
    double scores[CANDIDATE_MAX + 1], current_score;
    unsigned long counts[CANDIDATE_MAX + 1];
    unsigned stable_points;
} tune_state;

static void bind_full(void* opaque) {
    const tune_state* state = opaque;
    lmmp_tune_DIVEXACT_DIVIDE_MODM_THRESHOLD = state->qn + 1;
}

static void bind_modm(void* opaque) {
    const tune_state* state = opaque;
    lmmp_tune_DIVEXACT_DIVIDE_MODM_THRESHOLD = state->qn;
}

static void reset_output(void* opaque) {
    const tune_state* state = opaque;
    lmmp_fill(state->dst, state->dst + state->qn + 1, LIMB_MAX);
}

static mp_limb_t call_entry(void* opaque) {
    const tune_state* state = opaque;
    lmmp_divexact_divide_(state->dst, state->np, state->nn, state->dp, state->dn);
    return state->dst[0] ^ state->dst[state->qn - 1];
}

static bool check_path(const lmmp_tune_bench* bench, bool modm) {
    tune_state* state = bench->context;
    bench->bind(state);
    bench->reset(state);
    const mp_limb_t hits = lmmp_tune_divexact_divide_modm_hits;
    bench->call(state);
    return lmmp_tune_divexact_divide_modm_hits - hits == (mp_limb_t)modm &&
           lmmp_cmp_(state->dst, state->q, state->qn) == 0 && state->dst[state->qn] == LIMB_MAX;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->np = alloc_limbs(MAX_NN + MAX_DN + 2 * MAX_QN + 1);
    if (state->np == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->dp = state->np + MAX_NN;
    state->q = state->dp + MAX_DN;
    state->dst = state->q + MAX_QN;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_DIVEXACT_DIVIDE_MODM_THRESHOLD = state->saved_threshold;
    if (state->np != NULL) lmmp_free(state->np);
}

static int measure_size(tune_state* state,
                        mp_size_t qn,
                        const lmmp_tune_options* options,
                        lmmp_tune_progress* progress) {
    state->qn = qn;
    fill_random(state->q, qn - 1, (mp_limb_t)(options->seed + 3 * qn));
    state->q[qn - 1] = 0;
    const lmmp_tune_bench full = {
        .bind = bind_full, .reset = reset_output, .call = call_entry, .context = state,
    };
    lmmp_tune_bench modm = full;
    modm.bind = bind_modm;
    for (unsigned shape = 0; shape < SHAPE_COUNT; ++shape) {
        const mp_size_t dn = (shape + 1) * qn;
        state->dn = dn;
        state->nn = dn + qn - 1;
        fill_random(state->dp, dn, (mp_limb_t)(options->seed + 3 * qn + shape + 1));
        state->dp[0] |= 1;
        state->dp[dn - 1] |= 1;
        lmmp_mul_(state->np, state->dp, dn, state->q, qn - 1);
        if (!check_path(&full, false) || !check_path(&modm, true)) {
            fprintf(stderr, "divexact divide path or quotient mismatch at qn=%llu dn=%llu\n",
                    (unsigned long long)qn, (unsigned long long)dn);
            return EXIT_FAILURE;
        }

        double full_us, full_mad, modm_us, modm_mad;
        unsigned retries;
        bool stable;
        if (!lmmp_tune_measure_pair(&full, &modm, options, &full_us, &full_mad, &modm_us, &modm_mad,
                                    &retries, &stable)) {
            fprintf(stderr, "measurement failed at qn=%llu dn=%llu\n", (unsigned long long)qn,
                    (unsigned long long)dn);
            return EXIT_FAILURE;
        }
        lmmp_tune_verbosef(options,
                           "point qn=%llu dn=%llu full_us=%.6f full_mad=%.6f modm_us=%.6f modm_mad=%.6f "
                           "retries=%u stable=%d\n",
                           (unsigned long long)qn, (unsigned long long)dn, full_us, full_mad, modm_us, modm_mad,
                           retries, stable);
        if (stable) {
            const double fastest = full_us < modm_us ? full_us : modm_us;
            lmmp_tune_score_point_step(state->scores, state->counts, MIN_QN, CANDIDATE_MAX, STEP_QN, qn, 0,
                                       full_us / fastest, modm_us / fastest);
            state->current_score += (qn < state->saved_threshold ? full_us : modm_us) / fastest;
            ++state->stable_points;
        }
        lmmp_tune_progress_step(progress, "qn=%llu dn=%llu%s", (unsigned long long)qn, (unsigned long long)dn,
                                stable ? "" : " unstable");
    }
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t qn = MIN_QN; qn <= CANDIDATE_MAX; qn += STEP_QN) {
        if (measure_size(state, qn, options, progress) != EXIT_SUCCESS ||
            measure_size(state, qn + STEP_QN / 2 + 1, options, progress) != EXIT_SUCCESS)
            return EXIT_FAILURE;
    }
    for (unsigned i = 0; i < ARRAY_SIZE(tail_qn); ++i)
        if (measure_size(state, tail_qn[i], options, progress) != EXIT_SUCCESS)
            return EXIT_FAILURE;

    lmmp_tune_progress_finish(progress);
    if (state->stable_points == 0) {
        fputs("no stable measurement points\n", stderr);
        return EXIT_FAILURE;
    }
    for (int candidate = MIN_QN; candidate <= CANDIDATE_MAX; candidate += STEP_QN)
        lmmp_tune_verbosef(options, "candidate=%d mean_relative_time=%.8f points=%lu\n", candidate,
                           state->scores[candidate] / (double)state->counts[candidate], state->counts[candidate]);
    lmmp_tune_verbosef(options, "current=%llu mean_relative_time=%.8f points=%u\n",
                       (unsigned long long)state->saved_threshold, state->current_score / state->stable_points,
                       state->stable_points);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        parameter_name, state->scores, state->counts, MIN_QN, CANDIDATE_MAX, STEP_QN, (int)state->saved_threshold,
        state->stable_points, (GRID_POINTS + ARRAY_SIZE(tail_qn)) * SHAPE_COUNT);
    lmmp_tune_print_result_1d(&result);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {.saved_threshold = lmmp_tune_DIVEXACT_DIVIDE_MODM_THRESHOLD};
    const lmmp_tune_param_value parameter = {
        .name = parameter_name,
        .default_value = DIVEXACT_DIVIDE_MODM_THRESHOLD,
        .current_value = (double)state.saved_threshold,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_divexact_divide_modm",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_divexact_divide_ dispatch (qn >= threshold, FFT modulus shorter than full product)",
        .params = &parameter,
        .param_count = 1,
        .candidates = "64..4096 step 32",
        .inputs = "qn=64..4096 step 32 and qn+17, plus qn=4608/6144/8192; dn=qn or 2*qn",
        .total_points = (GRID_POINTS + ARRAY_SIZE(tail_qn)) * SHAPE_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_paths=full at T=qn+1; Mersenne at T=qn",
        "oracle=both paths reproduce the constructed quotient and reach the selected branch",
        "score=equal-weight mean relative time versus the faster path at each stable point",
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
