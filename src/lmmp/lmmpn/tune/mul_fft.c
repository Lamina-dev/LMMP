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
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: MUL_FFT_THRESHOLD.
Dispatch: balanced multiplication uses toom8h below the threshold and FFT at or
above it. The threshold is read only at the root of the deployed ladder.
Forced paths: low calls the toom8h kernel; high calls the FFT kernel.
Equivalence: FFT recursion is keyed by MUL_FFT_MODF_THRESHOLD and toom8h recursion
uses its own thresholds, so all candidates share the same measured subpaths.
Scoring: mean selected-path time over stable balanced inputs at or above
MUL_TOOM8H_THRESHOLD.
Oracle: toom8h and FFT products must match limb for limb.
*/
enum {
    MIN_N = MUL_TOOM8H_THRESHOLD,
    MAX_N = 5400,
    STEP_N = 8,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N,
    CANDIDATE_STEP = 1,
    LAST_N = MIN_N + (MAX_N - MIN_N) / STEP_N * STEP_N,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t n;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, numb, low, high;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_path(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MUL_FFT_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, 2 * context->n);
}

static mp_limb_t call_toom8h(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_toom8h_(context->dst, context->numa, context->n, context->numb, context->n);
    return context->dst[0] + context->dst[2 * context->n - 1];
}

static mp_limb_t call_fft(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_fft_(context->dst, context->numa, context->n, context->numb, context->n);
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
    state->storage = alloc_limbs(2 * input_stride + 2 * output_stride);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->numb = state->numa + input_stride;
    state->low = state->numb + input_stride;
    state->high = state->low + output_stride;
    state->saved_threshold = lmmp_tune_MUL_FFT_THRESHOLD;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "MUL_FFT_THRESHOLD",
        .min_n = MIN_N,
        .max_n = LAST_N,
        .step_n = STEP_N,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = CANDIDATE_STEP,
        .current = (int)state->saved_threshold,
        .point_count = POINT_COUNT,
        .measure_point = measure_point,
    };
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MUL_FFT_THRESHOLD = state->saved_threshold;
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
    fill_random(state->numb, n, (mp_limb_t)(options->seed + 4 * n + 1));

    path_context low_context = {
        .dst = state->low, .numa = state->numa, .numb = state->numb, .n = n, .threshold = state->saved_threshold};
    path_context high_context = {
        .dst = state->high, .numa = state->numa, .numb = state->numb, .n = n, .threshold = state->saved_threshold};
    lmmp_mul_toom8h_(state->low, state->numa, n, state->numb, n);
    lmmp_mul_fft_(state->high, state->numa, n, state->numb, n);
    if (lmmp_cmp_(state->low, state->high, 2 * n) != 0) {
        fprintf(stderr, "mul result mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_toom8h, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_fft, .context = &high_context};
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
    char candidates[64], inputs[64];
    snprintf(candidates, sizeof(candidates), "%d..%d step %d", CANDIDATE_MIN, CANDIDATE_MAX, CANDIDATE_STEP);
    snprintf(inputs, sizeof(inputs), "balanced n=%d..%d step %d", MIN_N, LAST_N, STEP_N);
    const lmmp_tune_param_value parameter = {
        .name = "MUL_FFT_THRESHOLD",
        .default_value = (double)MUL_FFT_THRESHOLD,
        .current_value = (double)lmmp_tune_MUL_FFT_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mul_fft",
        .binding_mode = "runtime-branch",
        .consumer = "balanced multiplication root dispatch; toom8h versus FFT",
        .params = &parameter,
        .param_count = 1,
        .candidates = candidates,
        .inputs = inputs,
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; FFT and toom8h recursion use independent thresholds",
        "oracle=toom8h and FFT products must match",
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
