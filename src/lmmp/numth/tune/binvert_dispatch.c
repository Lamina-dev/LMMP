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

/*
Tune target: BINVERT_UNBALANCE_SLOPE_THRESHOLD.
Dispatch: 256*n >= na*T selects unbalance; otherwise binvert uses the
zero-padded newton path. The dispatch is read once.
Forced paths: low binds T=1<<20, high binds T=1; both enter lmmp_binvert_.
Equivalence: neither backend rereads this dispatch threshold.
Scoring: mean selected-path time over na columns and ratio rows.
Oracle: both paths match and a*x == 1 (mod B^n).
*/
enum {
    R_STEP = 16,
    R_COUNT = 16,
    NA_COUNT = 9,
    CANDIDATE_MIN = 256,
    CANDIDATE_MAX = 768,
    CANDIDATE_STEP = 16,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    MAX_NA = 4096,
    MAX_N = 2 * MAX_NA
};

static const mp_size_t na_values[NA_COUNT] = {16, 32, 64, 128, 256, 512, 1024, 2048, 4096};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na;
    mp_size_t n;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, low, high, pad, prod;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    double column_cross[NA_COUNT];
    mp_size_t saved_threshold;
    unsigned stable_inputs;
    unsigned unstable_inputs;
} tune_state;

static void bind_low(void* opaque) {
    (void)opaque;
    lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = 1 << 20;
}

static void bind_high(void* opaque) {
    (void)opaque;
    lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = 1;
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

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->storage = alloc_limbs(MAX_NA + 4 + 3 * (MAX_N + 4) + 2 * MAX_N + 4);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->low = state->numa + MAX_NA + 4;
    state->high = state->low + MAX_N + 4;
    state->pad = state->high + MAX_N + 4;
    state->prod = state->pad + MAX_N + 4;
    state->saved_threshold = lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD;
    for (int i = 0; i < NA_COUNT; ++i) state->column_cross[i] = -1.0;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point_at(tune_state* state,
                            int na_index,
                            int row,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    const mp_size_t na = na_values[na_index];
    const mp_size_t n = na + row * na / R_STEP;
    fill_random(state->numa, na, (mp_limb_t)(options->seed + 8 * n + na));
    state->numa[0] |= 1;
    path_context context = {.dst = state->low, .numa = state->numa, .na = na, .n = n};
    bind_low(&context);
    lmmp_zero(state->low, n);
    lmmp_binvert_(state->low, state->numa, na, n);
    bind_high(&context);
    context.dst = state->high;
    lmmp_zero(state->high, n);
    lmmp_binvert_(state->high, state->numa, na, n);
    if (lmmp_cmp_(state->low, state->high, n) != 0 ||
        !check_inverse(state->numa, na, state->low, n, state->pad, state->prod)) {
        fprintf(stderr, "inverse identity mismatch at na=%llu n=%llu\n", (unsigned long long)na,
                (unsigned long long)n);
        return EXIT_FAILURE;
    }
    context.dst = state->low;
    const lmmp_tune_bench low_bench = {
        .bind = bind_low, .reset = reset_output, .call = call_entry, .context = &context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_high, .reset = reset_output, .call = call_entry, .context = &context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at na=%llu n=%llu\n", (unsigned long long)na, (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point na=%llu n=%llu ratio=%.4f low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)na, (unsigned long long)n, (double)n / (double)na, *low_us, low_mad,
                       *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if (state->counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d slope=%.4f mean_us=%.6f points=%lu\n", candidate,
                               candidate / 256.0, state->scores[candidate] / (double)state->counts[candidate],
                               state->counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u\n", state->stable_inputs, state->unstable_inputs);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        "BINVERT_UNBALANCE_SLOPE_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_LAST,
        CANDIDATE_STEP, (int)state->saved_threshold, state->stable_inputs,
        (unsigned)(NA_COUNT * R_COUNT));
    if (!result.available) {
        const lmmp_tune_result_text text = {.available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_text(&text);
        return;
    }
    char recommended[96], flat[128], canonical[128];
    snprintf(recommended, sizeof(recommended), "recommended  %.0f (slope %.4f)", result.recommended,
             result.recommended / 256.0);
    snprintf(flat, sizeof(flat), "flat range   %.0f..%.0f (slopes %.4f..%.4f)", result.flat_low, result.flat_high,
             result.flat_low / 256.0, result.flat_high / 256.0);
    snprintf(canonical, sizeof(canonical), "recommended BINVERT_UNBALANCE_SLOPE_THRESHOLD = %.0f (slope %.4f)",
             result.recommended, result.recommended / 256.0);
    const char* details[] = {recommended, flat};
    const lmmp_tune_result_text text = {.details = details,
                                        .detail_count = ARRAY_SIZE(details),
                                        .canonical = canonical,
                                        .available = true,
                                        .stable_points = state->stable_inputs,
                                        .total_points = NA_COUNT * R_COUNT};
    lmmp_tune_print_result_text(&text);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (int na_index = 0; na_index < NA_COUNT; ++na_index) {
        const mp_size_t na = na_values[na_index];
        for (int row = 1; row <= R_COUNT; ++row) {
            const mp_size_t n = na + row * na / R_STEP;
            double low_us, high_us;
            bool stable;
            if (measure_point_at(state, na_index, row, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable_inputs;
                lmmp_tune_progress_step(progress, "na=%llu n=%llu unstable", (unsigned long long)na,
                                        (unsigned long long)n);
                continue;
            }
            for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
                const int use_high = 256 * n >= na * (mp_size_t)candidate;
                state->scores[candidate] += use_high ? high_us : low_us;
                ++state->counts[candidate];
            }
            if (state->column_cross[na_index] < 0.0 && high_us < low_us)
                state->column_cross[na_index] = (double)n / (double)na;
            ++state->stable_inputs;
            lmmp_tune_progress_step(progress, "na=%llu n=%llu", (unsigned long long)na, (unsigned long long)n);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "BINVERT_UNBALANCE_SLOPE_THRESHOLD",
        .default_value = (double)BINVERT_UNBALANCE_SLOPE_THRESHOLD,
        .current_value = (double)lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_binvert_dispatch",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_binvert_ unbalance versus zero-padded newton dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "fixed-point slope 256..768 step 16",
        .inputs = "9 na columns x ratios 1+1/16..2",
        .total_points = NA_COUNT * R_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; the dispatch is read once",
        "oracle=both paths match and a*x == 1 (mod B^n)",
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
