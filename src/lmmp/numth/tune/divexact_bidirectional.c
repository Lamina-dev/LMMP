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

#include <stdio.h>
#include <stdlib.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: DIVEXACT_BIDIRECTIONAL_THRESHOLD。
Dispatch: 通过朴素法分派后，qn ∈ {dn, dn+1} 且 dn <= DIVEXACT_BIDIRECTIONAL_THRESHOLD 时用双向求商。
Forced paths: 两路都经 lmmp_divexact_，双向路绑定为 dn，另一条路绑定为 dn-1。
Equivalence: 此阈值只在根层读取一次。未启用双向求商时，qn=dn 走分治，qn=dn+1 走 mu。
Scoring: 按候选上限选路，取稳定点的平均耗时。每个 dn 测两种商长及独立输出和就地输出。
Oracle: 两条路径都须算出用于构造被除数的商。
*/
enum {
    CANDIDATE_MAX = 4096,
    CANDIDATE_STEP = 64,
    MAX_DN_POINTS = 2 * (CANDIDATE_MAX / CANDIDATE_STEP),
    MAX_QN = CANDIDATE_MAX + 1,
    MAX_NN = 2 * CANDIDATE_MAX
};

typedef struct {
    mp_ptr dst, copies, cursor;
    mp_srcptr np, dp;
    mp_size_t nn, dn, qn;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr np, dp, q, dst, copies;
    mp_size_t dn_points[MAX_DN_POINTS];
    unsigned dn_count, stable_points;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    lmmp_tune_run_spec* spec;
} tune_state;

static void bind_bidirectional(void* opaque) {
    const path_context* context = opaque;
    lmmp_tune_DIVEXACT_BIDIRECTIONAL_THRESHOLD = context->dn;
}

static void bind_standard(void* opaque) {
    const path_context* context = opaque;
    lmmp_tune_DIVEXACT_BIDIRECTIONAL_THRESHOLD = context->dn - 1;
}

static void reset_output(void* opaque) {
    const path_context* context = opaque;
    lmmp_fill(context->dst, context->dst + context->qn, ~(mp_limb_t)0);
}

static void reset_batch(void* opaque, mp_size_t count) {
    path_context* context = opaque;
    for (mp_size_t i = 0; i < count; ++i)
        lmmp_copy(context->copies + i * context->nn, context->np, context->nn);
    context->cursor = context->copies;
}

static mp_limb_t call_entry(void* opaque) {
    const path_context* context = opaque;
    lmmp_divexact_(context->dst, context->np, context->nn, context->dp, context->dn);
    return context->dst[0] ^ context->dst[context->qn - 1];
}

static mp_limb_t call_inplace(void* opaque) {
    path_context* context = opaque;
    mp_ptr np = context->cursor;
    context->cursor += context->nn;
    lmmp_divexact_(np, np, context->nn, context->dp, context->dn);
    return np[0] ^ np[context->qn - 1];
}

static bool check_path(const lmmp_tune_bench* bench, mp_srcptr q) {
    path_context* context = bench->context;
    bench->bind(context);
    mp_srcptr result = context->dst;
    if (bench->reset_batch != NULL) {
        bench->reset_batch(context, 1);
        result = context->copies;
    } else {
        bench->reset(context);
    }
    bench->call(context);
    return lmmp_cmp_(result, q, context->qn) == 0;
}

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t basecase = lmmp_tune_DIVEXACT_BASECASE_THRESHOLD;
    const mp_size_t min_dn = basecase > 2 ? basecase : 3;
    for (mp_size_t upper = CANDIDATE_STEP; upper <= CANDIDATE_MAX; upper += CANDIDATE_STEP) {
        if (upper < min_dn) continue;
        /* 首个区间取可达起点，其余区间取中间的奇数。每个区间都测上界。 */
        const mp_size_t middle = upper - CANDIDATE_STEP / 2 + 1;
        const mp_size_t first = upper - CANDIDATE_STEP < min_dn ? min_dn : middle;
        if (first < upper) state->dn_points[state->dn_count++] = first;
        state->dn_points[state->dn_count++] = upper;
    }
    state->spec->total_points = 4 * state->dn_count;
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->dn_count == 0) {
        fputs("no divisor lengths reach the bidirectional dispatch\n", stderr);
        return EXIT_FAILURE;
    }
    state->storage = alloc_limbs(MAX_NN + CANDIDATE_MAX + 2 * MAX_QN + (mp_size_t)MAX_NN * LMMP_TUNE_BATCH_COPIES);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->np = state->storage;
    state->dp = state->np + MAX_NN;
    state->q = state->dp + CANDIDATE_MAX;
    state->dst = state->q + MAX_QN;
    state->copies = state->dst + MAX_QN;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_DIVEXACT_BIDIRECTIONAL_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point_at(tune_state* state,
                            path_context* context,
                            bool inplace,
                            const lmmp_tune_options* options,
                            lmmp_tune_progress* progress) {
    const unsigned long long dn = context->dn, qn = context->qn;
    const char* output = inplace ? "inplace" : "separate";
    const lmmp_tune_bench bidirectional = {
        .bind = bind_bidirectional,
        .reset = inplace ? NULL : reset_output,
        .reset_batch = inplace ? reset_batch : NULL,
        .call = inplace ? call_inplace : call_entry,
        .context = context,
    };
    lmmp_tune_bench standard = bidirectional;
    standard.bind = bind_standard;
    if (!check_path(&bidirectional, state->q) || !check_path(&standard, state->q)) {
        fprintf(stderr, "divexact result mismatch at dn=%llu qn=%llu output=%s\n", dn, qn, output);
        return EXIT_FAILURE;
    }
    double bidirectional_us, bidirectional_mad, standard_us, standard_mad;
    unsigned retries;
    bool stable;
    if (!lmmp_tune_measure_pair(&bidirectional, &standard, options, &bidirectional_us, &bidirectional_mad,
                                &standard_us, &standard_mad, &retries, &stable)) {
        fprintf(stderr, "measurement failed at dn=%llu qn=%llu output=%s\n", dn, qn, output);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point dn=%llu qn=%llu output=%s bidirectional_us=%.6f bidirectional_mad=%.6f "
                       "standard_us=%.6f standard_mad=%.6f retries=%u stable=%d\n",
                       dn, qn, output, bidirectional_us, bidirectional_mad, standard_us, standard_mad, retries,
                       stable);
    if (stable) {
        for (int candidate = 0; candidate <= CANDIDATE_MAX; candidate += CANDIDATE_STEP) {
            state->scores[candidate] += context->dn <= (mp_size_t)candidate ? bidirectional_us : standard_us;
            ++state->counts[candidate];
        }
        ++state->stable_points;
    }
    lmmp_tune_progress_step(progress, "dn=%llu qn=%llu %s%s", dn, qn, output, stable ? "" : " unstable");
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int candidate = 0; candidate <= CANDIDATE_MAX; candidate += CANDIDATE_STEP) {
        if (state->counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               state->scores[candidate] / (double)state->counts[candidate], state->counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u\n", state->stable_points,
                       state->spec->total_points - state->stable_points);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        "DIVEXACT_BIDIRECTIONAL_THRESHOLD", state->scores, state->counts, 0, CANDIDATE_MAX, CANDIDATE_STEP,
        (int)state->saved_threshold, state->stable_points, state->spec->total_points);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (unsigned i = 0; i < state->dn_count; ++i) {
        const mp_size_t dn = state->dn_points[i];
        fill_random(state->dp, dn, (mp_limb_t)(options->seed + 3 * dn));
        state->dp[0] |= 1;
        for (mp_size_t qn = dn; qn <= dn + 1; ++qn) {
            fill_random(state->q, qn - 1, (mp_limb_t)(options->seed + 3 * dn + 1 + (qn - dn)));
            state->q[qn - 1] = 0;
            lmmp_mul_(state->np, state->dp, dn, state->q, qn - 1);
            path_context context = {.dst = state->dst, .copies = state->copies, .np = state->np, .dp = state->dp,
                                    .nn = dn + qn - 1, .dn = dn, .qn = qn};
            if (measure_point_at(state, &context, false, options, progress) != EXIT_SUCCESS ||
                measure_point_at(state, &context, true, options, progress) != EXIT_SUCCESS)
                return EXIT_FAILURE;
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    const lmmp_tune_param_value params[] = {
        {.name = "DIVEXACT_BIDIRECTIONAL_THRESHOLD", .default_value = DIVEXACT_BIDIRECTIONAL_THRESHOLD,
         .current_value = (double)lmmp_tune_DIVEXACT_BIDIRECTIONAL_THRESHOLD},
        {.name = "DIVEXACT_BASECASE_THRESHOLD", .default_value = DIVEXACT_BASECASE_THRESHOLD,
         .current_value = (double)lmmp_tune_DIVEXACT_BASECASE_THRESHOLD, .fixed = true},
    };
    lmmp_tune_run_spec spec = {
        .program = "tune_numth_divexact_bidirectional",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_divexact_ root dispatch (dn <= threshold)",
        .params = params,
        .param_count = ARRAY_SIZE(params),
        .candidates = "0..4096 step 64 (0 disables bidirectional division)",
        .inputs = "reachable dn up to 4096, two sizes per 64-limb interval; qn=dn/dn+1; separate/in-place output",
    };
    static const char* const extra_info[] = {
        "forced_paths=bidirectional at T=dn; divide/mu at T=dn-1",
        "oracle=both paths reproduce the constructed quotient",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    tune_state state = {.saved_threshold = lmmp_tune_DIVEXACT_BIDIRECTIONAL_THRESHOLD, .spec = &spec};
    return lmmp_tune_main(argc, argv, &app, &state);
}
