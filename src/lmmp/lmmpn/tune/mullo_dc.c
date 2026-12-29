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
Tune target: MULLO_DC_THRESHOLD.
Dispatch: root mullo dispatch uses dc below the threshold and the FFT path at or
above it. The dc recursion is keyed by MULLO_BASECASE_THRESHOLD and FFT internals
by MUL_FFT_MODF_THRESHOLD, neither of which is bound here.
Forced paths: low calls lmmp_mullo_dc_; high calls lmmp_mullo_fft_.
Equivalence: all candidates reuse the same two root kernels. Shortened FFT
compensation has t <= 2*n/7 < MULLO_DC_THRESHOLD throughout 1024..6144, so
lmmp_mullo_fft_ does not depend on MULLO_DC_THRESHOLD in this window.
Scoring: mean selected-path time over stable balanced inputs.
Oracle: dc and FFT low halves must match, and both must match the low half of the
full product.
*/
enum {
    MIN_N = 1024,
    MAX_N = 6144,
    STEP_N = 32,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N,
    CANDIDATE_STEP = 1,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_ptr tp;
    mp_size_t n;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, numb, low, high, tp;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_path(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MULLO_DC_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->n);
}

static mp_limb_t call_dc(void* opaque) {
    path_context* context = opaque;
    lmmp_mullo_dc_(context->dst, context->numa, context->numb, context->tp, context->n);
    return context->dst[0] + context->dst[context->n - 1];
}

static mp_limb_t call_fft(void* opaque) {
    path_context* context = opaque;
    lmmp_mullo_fft_(context->dst, context->numa, context->numb, context->n, context->tp);
    return context->dst[0] + context->dst[context->n - 1];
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
    const mp_size_t output_stride = input_stride;
    const mp_size_t tp_stride = 2 * input_stride + 4;
    state->storage = alloc_limbs(2 * input_stride + 2 * output_stride + tp_stride);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->numb = state->numa + input_stride;
    state->low = state->numb + input_stride;
    state->high = state->low + output_stride;
    state->tp = state->high + output_stride;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "MULLO_DC_THRESHOLD",
        .min_n = MIN_N,
        .max_n = MAX_N,
        .step_n = STEP_N,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = 1,
        .current = (int)lmmp_tune_MULLO_DC_THRESHOLD,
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
    fill_random(state->numb, n, (mp_limb_t)(options->seed + 4 * n + 1));

    const mp_size_t saved_threshold = lmmp_tune_MULLO_DC_THRESHOLD;
    path_context low_context = {
        .dst = state->low, .numa = state->numa, .numb = state->numb, .tp = state->tp, .n = n,
        .threshold = saved_threshold};
    path_context high_context = {
        .dst = state->high, .numa = state->numa, .numb = state->numb, .tp = state->tp, .n = n,
        .threshold = saved_threshold};
    lmmp_mullo_dc_(state->low, state->numa, state->numb, state->tp, n);
    lmmp_mullo_fft_(state->high, state->numa, state->numb, n, state->tp);
    if (lmmp_cmp_(state->low, state->high, n) != 0) {
        fprintf(stderr, "mullo result mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_mul_(state->tp, state->numa, n, state->numb, n);
    if (lmmp_cmp_(state->low, state->tp, n) != 0) {
        fprintf(stderr, "mullo full-product anchor mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_dc, .context = &low_context};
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
    const lmmp_tune_param_value parameter = {
        .name = "MULLO_DC_THRESHOLD",
        .default_value = (double)MULLO_DC_THRESHOLD,
        .current_value = (double)lmmp_tune_MULLO_DC_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mullo_dc",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_mullo_ root dispatch and lmmp_mullo_n_ callers",
        .params = &parameter,
        .param_count = 1,
        .candidates = "1024..6144 step 1",
        .inputs = "balanced n=1024..6144 step 32",
        .total_points = POINT_COUNT,
        .adaptive = true,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; dc and FFT recursion use independent thresholds",
        "basis=uncached kernel timing; cached FFT callers are not measured",
        "oracle=dc, FFT, and the full-product low half must match",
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
