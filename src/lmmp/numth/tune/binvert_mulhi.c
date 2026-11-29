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
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: MULHI_MERSENNE_THRESHOLD.
Dispatch: binvert_mulhi_ uses a direct full multiplication below the threshold and
the Mersenne high-half product at or above it. The threshold is read once per
unbalance call and is not recursive.
Forced paths: low binds T=na+1, high binds T=na, and both enter lmmp_binvert_
with the unbalance dispatch pinned on.
Equivalence: the threshold is read once, so all candidates share the same path.
Scoring: mean selected-path time over stable na values with shape n=3*na.
Oracle: both forced paths must match, and a*x == 1 (mod B^n).
*/
enum {
    MIN_NA = 32,
    MAX_NA = 4096,
    STEP_NA = 32,
    CANDIDATE_MIN = MIN_NA,
    CANDIDATE_MAX = MAX_NA,
    CANDIDATE_STEP = 1,
    SHAPE_K = 3,
    POINT_COUNT = (MAX_NA - MIN_NA) / STEP_NA + 1
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na;
    mp_size_t n;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, low, high, pad, prod;
    mp_size_t max_n;
    mp_size_t saved_mulhi;
    mp_size_t saved_slope;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_low(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = 1;
    lmmp_tune_MULHI_MERSENNE_THRESHOLD = context->na + 1;
}

static void bind_high(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = 1;
    lmmp_tune_MULHI_MERSENNE_THRESHOLD = context->na;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->n);
}

static mp_limb_t call_entry(void* opaque) {
    path_context* context = opaque;
    lmmp_binvert_(context->dst, context->numa, context->na, context->n);
    return context->dst[0] ^ context->dst[context->n - 1];
}

static int check_inverse(mp_srcptr numa, mp_size_t na, mp_srcptr x, mp_size_t n, mp_ptr pad, mp_ptr prod) {
    lmmp_copy(pad, numa, na);
    lmmp_zero(pad + na, n - na);
    lmmp_mul_(prod, pad, n, x, n);
    if (prod[0] != 1) return 0;
    for (mp_size_t i = 1; i < n; ++i)
        if (prod[i] != 0) return 0;
    return 1;
}

static int measure_point(void* opaque,
                         const lmmp_tune_options* options,
                         mp_size_t na,
                         double* low_us,
                         double* high_us,
                         bool* stable);

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->max_n = SHAPE_K * MAX_NA;
    state->storage = alloc_limbs(MAX_NA + 4 + 3 * (state->max_n + 4) + 2 * state->max_n + 4);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->low = state->numa + MAX_NA + 4;
    state->high = state->low + state->max_n + 4;
    state->pad = state->high + state->max_n + 4;
    state->prod = state->pad + state->max_n + 4;
    state->saved_mulhi = lmmp_tune_MULHI_MERSENNE_THRESHOLD;
    state->saved_slope = lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "MULHI_MERSENNE_THRESHOLD",
        .min_n = MIN_NA,
        .max_n = MAX_NA,
        .step_n = STEP_NA,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = 1,
        .current = (int)state->saved_mulhi,
        .point_count = POINT_COUNT,
        .measure_point = measure_point,
    };
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_mulhi != 0) lmmp_tune_MULHI_MERSENNE_THRESHOLD = state->saved_mulhi;
    if (state->saved_slope != 0) lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = state->saved_slope;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point(void* opaque,
                         const lmmp_tune_options* options,
                         mp_size_t na,
                         double* low_us,
                         double* high_us,
                         bool* stable) {
    tune_state* state = opaque;
    const mp_size_t n = SHAPE_K * na;
    fill_random(state->numa, na, (mp_limb_t)(options->seed + 8 * n + na));
    state->numa[0] |= 1;

    path_context check_context = {.dst = state->low, .numa = state->numa, .na = na, .n = n};
    bind_low(&check_context);
    lmmp_zero(state->low, n);
    lmmp_binvert_(state->low, state->numa, na, n);
    bind_high(&check_context);
    check_context.dst = state->high;
    lmmp_zero(state->high, n);
    lmmp_binvert_(state->high, state->numa, na, n);
    if (lmmp_cmp_(state->low, state->high, n) != 0 ||
        !check_inverse(state->numa, na, state->low, n, state->pad, state->prod)) {
        fprintf(stderr, "inverse identity mismatch at na=%llu\n", (unsigned long long)na);
        return EXIT_FAILURE;
    }

    path_context context = {.dst = state->low, .numa = state->numa, .na = na, .n = n};
    const lmmp_tune_bench low_bench = {
        .bind = bind_low, .reset = reset_output, .call = call_entry, .context = &context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_high, .reset = reset_output, .call = call_entry, .context = &context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at na=%llu\n", (unsigned long long)na);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point na=%llu n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u "
                       "stable=%d\n",
                       (unsigned long long)na, (unsigned long long)n, *low_us, low_mad, *high_us, high_mad, retries,
                       *stable);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    return lmmp_tune_run_simple_1d(&state->simple, options, progress, state, state->scores, state->counts);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "MULHI_MERSENNE_THRESHOLD",
        .default_value = (double)MULHI_MERSENNE_THRESHOLD,
        .current_value = (double)lmmp_tune_MULHI_MERSENNE_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_binvert_mulhi",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_binvert_unbalance_ high-half product",
        .params = &parameter,
        .param_count = 1,
        .candidates = "32..4096 step 1",
        .inputs = "na=32..4096 step 32, shape n=3*na",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; the threshold is read once per unbalance call",
        "oracle=both forced paths match and a*x == 1 (mod B^n)",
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
