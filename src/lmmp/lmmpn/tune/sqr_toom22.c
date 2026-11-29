/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation, either version 3 of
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
#include "mparam.h"
#include "support/perf.h"
#include "tune/kernels.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: SQR_TOOM22_THRESHOLD.
Dispatch: square uses the hard/basecase family below the threshold and toom2 at
or above it. The threshold is re-read by recursive subproblems.
Forced paths: low calls the hard square dispatcher; high calls lmmp_sqr_toom2_.
Equivalence: the comparison changes only the root path. Both kernels keep the
saved threshold for recursion, leaving candidate-specific subproblem timings
unverified.
Scoring: mean selected-path time over stable balanced inputs.
Oracle: hard and toom2 squares must match limb for limb.
*/
enum {
    MIN_N = 4,
    MAX_N = 48,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N + 4,
    POINT_COUNT = MAX_N - MIN_N + 1
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t n;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, low, high;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_path(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_SQR_TOOM22_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, 2 * context->n);
}

static mp_limb_t call_hard(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_sqr_hard_n_(context->dst, context->numa, context->n);
    return context->dst[0] + context->dst[2 * context->n - 1];
}

static mp_limb_t call_toom2(void* opaque) {
    path_context* context = opaque;
    lmmp_sqr_toom2_(context->dst, context->numa, context->n);
    return context->dst[0] + context->dst[2 * context->n - 1];
}

static int measure_point(void* opaque,
                         const lmmp_tune_options* options,
                         mp_size_t n,
                         double* low_us,
                         double* high_us,
                         bool* stable);

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = 2 * input_stride + 4;
    state->storage = alloc_limbs(input_stride + 2 * output_stride);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->low = state->numa + input_stride;
    state->high = state->low + output_stride;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "SQR_TOOM22_THRESHOLD",
        .min_n = MIN_N,
        .max_n = MAX_N,
        .step_n = 1,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = 1,
        .current = (int)lmmp_tune_SQR_TOOM22_THRESHOLD,
        .point_count = POINT_COUNT,
        .measure_point = measure_point,
    };
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point(void* opaque,
                         const lmmp_tune_options* options,
                         mp_size_t n,
                         double* low_us,
                         double* high_us,
                         bool* stable) {
    tune_state* state = opaque;
    fill_random(state->numa, n, (mp_limb_t)(options->seed + 4 * n));
    const mp_size_t saved_threshold = lmmp_tune_SQR_TOOM22_THRESHOLD;
    path_context low_context = {.dst = state->low, .numa = state->numa, .n = n, .threshold = saved_threshold};
    path_context high_context = {.dst = state->high, .numa = state->numa, .n = n, .threshold = saved_threshold};
    lmmp_tune_sqr_hard_n_(state->low, state->numa, n);
    lmmp_sqr_toom2_(state->high, state->numa, n);
    if (lmmp_cmp_(state->low, state->high, 2 * n) != 0) {
        fprintf(stderr, "sqr result mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_hard, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_toom2, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)n, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    return lmmp_tune_run_simple_1d(&state->simple, options, progress, state, state->scores, state->counts);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "SQR_TOOM22_THRESHOLD",
        .default_value = (double)SQR_TOOM22_THRESHOLD,
        .current_value = (double)lmmp_tune_SQR_TOOM22_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_sqr_toom22",
        .binding_mode = "runtime-branch",
        .consumer = "balanced square root dispatch; hard/basecase versus toom2",
        .params = &parameter,
        .param_count = 1,
        .candidates = "4..52 step 1",
        .inputs = "balanced n=4..48 step 1",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=root comparison only; candidate-specific recursive timings are unverified",
        "oracle=hard and toom2 squares must match",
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
