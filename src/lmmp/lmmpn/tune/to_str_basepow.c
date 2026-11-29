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

#include "impl/str_conv.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"

/*
Tune target: TO_STR_BASEPOW_THRESHOLD.
Dispatch: the decimal output entry uses the basecase below the threshold and the
power-table divide path at or above it. The gate is read once at entry.
Forced paths: low calls lmmp_to_str_basecase_; high enters lmmp_to_str_ or
lmmp_to_decimal_ with T=na.
Equivalence: the gate is read once, so all candidates share the same path.
Scoring: mean selected-path time for the uncached to_str_ shape and,
separately, the cached to_decimal_ shape. The uncached shape is primary.
Oracle: basecase and entry digits must match, and a decimal round trip must
reproduce the input limbs.
*/
enum {
    MIN_N = 4,
    MAX_N = 512,
    STEP_N = 4,
    CANDIDATE_MIN = 4,
    CANDIDATE_MAX = 512,
    CANDIDATE_STEP = 4,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1,
    TOTAL_POINTS = 2 * POINT_COUNT
};

_Static_assert(MAX_N <= 1024, "grid must stay within TO_STR_BASEPOW_TUNE_STACK_MAX");

enum { SHAPE_CACHED = 0, SHAPE_UNCACHED = 1, SHAPE_COUNT = 2 };

typedef struct {
    mp_byte_t* dst;
    mp_srcptr numa;
    mp_size_t na;
    int shape;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, anchor;
    mp_byte_t* digits_low;
    mp_byte_t* digits_high;
    mp_size_t max_digits;
    double scores[SHAPE_COUNT][CANDIDATE_MAX + 1];
    unsigned long counts[SHAPE_COUNT][CANDIDATE_MAX + 1];
    unsigned stable[SHAPE_COUNT];
    unsigned unstable[SHAPE_COUNT];
    mp_size_t saved_threshold;
    lmmp_tune_run_spec* spec;
} tune_state;

static int select_floor(void) {
    const mp_size_t need = TO_STR_DIVIDE_THRESHOLD > 1 ? TO_STR_DIVIDE_THRESHOLD - 1 : 1;
    int floor = CANDIDATE_MIN;
    while (floor < (int)need && floor + CANDIDATE_STEP <= CANDIDATE_LAST) floor += CANDIDATE_STEP;
    return floor;
}

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_TO_STR_BASEPOW_THRESHOLD = context->threshold;
}

static void reset_outputs(void* opaque) {
    path_context* context = opaque;
    context->dst[0] = 0;
}

static mp_limb_t call_basecase(void* opaque) {
    path_context* context = opaque;
    const mp_size_t digits = lmmp_to_str_basecase_(context->dst, context->numa, context->na, DEC_BASE, 0);
    return (mp_limb_t)digits ^ context->dst[0] ^ context->dst[digits - 1];
}

static mp_limb_t call_entry(void* opaque) {
    path_context* context = opaque;
    const mp_size_t digits = context->shape == SHAPE_UNCACHED
                                  ? lmmp_to_str_(context->dst, context->numa, context->na, DEC_BASE)
                                  : lmmp_to_decimal_((char*)context->dst, context->numa, context->na);
    return (mp_limb_t)digits ^ context->dst[0] ^ context->dst[digits - 1];
}

static mp_size_t check_pair(path_context* low, path_context* high) {
    const mp_size_t saved = lmmp_tune_TO_STR_BASEPOW_THRESHOLD;
    const mp_size_t low_n = lmmp_to_str_basecase_(low->dst, low->numa, low->na, DEC_BASE, 0);
    lmmp_tune_TO_STR_BASEPOW_THRESHOLD = high->threshold;
    const mp_size_t high_n = high->shape == SHAPE_UNCACHED
                                 ? lmmp_to_str_(high->dst, high->numa, high->na, DEC_BASE)
                                 : lmmp_to_decimal_((char*)high->dst, high->numa, high->na);
    lmmp_tune_TO_STR_BASEPOW_THRESHOLD = saved;
    if (low_n != high_n) return (mp_size_t)-1;
    const mp_byte_t off = high->shape == SHAPE_UNCACHED ? 0 : '0';
    for (mp_size_t i = 0; i < low_n; ++i)
        if (low->dst[i] != high->dst[i] - off) return (mp_size_t)-1;
    return low_n;
}

static int check_roundtrip(mp_srcptr numa, mp_size_t na, const mp_byte_t* digits, mp_size_t ndigits, mp_ptr back) {
    if (lmmp_from_decimal_(back, (const char*)digits, ndigits) != na) return 0;
    return lmmp_cmp_(back, numa, na) == 0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->max_digits = MAX_N * LIMB_BITS / 3 + 16;
    state->storage = alloc_limbs(2 * (MAX_N + 4));
    state->digits_low = lmmp_alloc(state->max_digits);
    state->digits_high = lmmp_alloc(state->max_digits);
    if (state->storage == NULL || state->digits_low == NULL || state->digits_high == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->anchor = state->numa + MAX_N + 4;
    state->saved_threshold = lmmp_tune_TO_STR_BASEPOW_THRESHOLD;
    state->spec->total_points = TOTAL_POINTS;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_TO_STR_BASEPOW_THRESHOLD = state->saved_threshold;
    if (state->digits_high != NULL) lmmp_free(state->digits_high);
    if (state->digits_low != NULL) lmmp_free(state->digits_low);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_shape_at(tune_state* state,
                            mp_size_t na,
                            int shape,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    path_context low_context = {.dst = state->digits_low, .numa = state->numa, .na = na, .shape = shape,
                                .threshold = state->saved_threshold};
    path_context high_context = {.dst = state->digits_high, .numa = state->numa, .na = na, .shape = shape,
                                 .threshold = na};
    const mp_size_t digits_n = check_pair(&low_context, &high_context);
    if (digits_n == (mp_size_t)-1) {
        fprintf(stderr, "to_str basepow pair mismatch at na=%llu shape=%d\n", (unsigned long long)na, shape);
        return EXIT_FAILURE;
    }
    if (shape == SHAPE_CACHED && !check_roundtrip(state->numa, na, state->digits_high, digits_n, state->anchor)) {
        fprintf(stderr, "to_str roundtrip mismatch at na=%llu\n", (unsigned long long)na);
        return EXIT_FAILURE;
    }
    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_outputs, .call = call_basecase, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset = reset_outputs, .call = call_entry, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at na=%llu shape=%d\n", (unsigned long long)na, shape);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point shape=%s na=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u "
                       "stable=%d\n",
                       shape == SHAPE_UNCACHED ? "to_str_uncached" : "decimal_cached", (unsigned long long)na, *low_us,
                       low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int shape = 0; shape < SHAPE_COUNT; ++shape) {
        for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
            if (state->counts[shape][candidate] != 0)
                lmmp_tune_verbosef(options, "shape=%s candidate=%d mean_us=%.6f points=%lu\n",
                                   shape == SHAPE_UNCACHED ? "to_str_uncached" : "decimal_cached", candidate,
                                   state->scores[shape][candidate] / (double)state->counts[shape][candidate],
                                   state->counts[shape][candidate]);
        }
    }
    lmmp_tune_verbosef(options, "summary uncached_stable=%u cached_stable=%u\n", state->stable[SHAPE_UNCACHED],
                       state->stable[SHAPE_CACHED]);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d uncached =
        lmmp_tune_compute_result_1d_step("TO_STR_BASEPOW_THRESHOLD", state->scores[SHAPE_UNCACHED],
                                         state->counts[SHAPE_UNCACHED], CANDIDATE_MIN, CANDIDATE_LAST,
                                         CANDIDATE_STEP, (int)state->saved_threshold, state->stable[SHAPE_UNCACHED],
                                         POINT_COUNT);
    const lmmp_tune_result_1d cached =
        lmmp_tune_compute_result_1d_step("TO_STR_BASEPOW_THRESHOLD", state->scores[SHAPE_CACHED],
                                         state->counts[SHAPE_CACHED], CANDIDATE_MIN, CANDIDATE_LAST,
                                         CANDIDATE_STEP, (int)state->saved_threshold, state->stable[SHAPE_CACHED],
                                         POINT_COUNT);
    if (!uncached.available) {
        const lmmp_tune_result_text result = {.available = false, .reason = "no stable uncached-shape points"};
        lmmp_tune_print_result_text(&result);
        return;
    }
    int primary = (int)uncached.recommended;
    const int floor = select_floor();
    for (int candidate = floor; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if (state->counts[SHAPE_UNCACHED][candidate] != 0 &&
            state->scores[SHAPE_UNCACHED][candidate] / (double)state->counts[SHAPE_UNCACHED][candidate] <
                state->scores[SHAPE_UNCACHED][primary] / (double)state->counts[SHAPE_UNCACHED][primary])
            primary = candidate;
    }
    char uncached_line[160], cached_line[160], canonical[96];
    snprintf(uncached_line, sizeof(uncached_line), "uncached     %d flat floor=%d", primary, floor);
    if (cached.available)
        snprintf(cached_line, sizeof(cached_line), "cached       %.0f", cached.recommended);
    else
        snprintf(cached_line, sizeof(cached_line), "cached       unavailable");
    snprintf(canonical, sizeof(canonical), "recommended TO_STR_BASEPOW_THRESHOLD = %d", primary);
    const char* details[] = {uncached_line, cached_line};
    const lmmp_tune_result_text result = {.details = details,
                                          .detail_count = ARRAY_SIZE(details),
                                          .canonical = canonical,
                                          .available = true,
                                          .stable_points = state->stable[SHAPE_UNCACHED],
                                          .total_points = POINT_COUNT};
    lmmp_tune_print_result_text(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t na = MIN_N; na <= MAX_N; na += STEP_N) {
        fill_random(state->numa, na, (mp_limb_t)(options->seed + 2 * na));
        for (int shape = 0; shape < SHAPE_COUNT; ++shape) {
            double low_us, high_us;
            bool stable;
            if (measure_shape_at(state, na, shape, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable[shape];
                lmmp_tune_progress_step(progress, "na=%llu shape=%d unstable", (unsigned long long)na, shape);
                continue;
            }
            for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
                state->scores[shape][candidate] += na >= (mp_size_t)candidate ? high_us : low_us;
                ++state->counts[shape][candidate];
            }
            ++state->stable[shape];
            lmmp_tune_progress_step(progress, "na=%llu shape=%d", (unsigned long long)na, shape);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "TO_STR_BASEPOW_THRESHOLD",
        .default_value = (double)TO_STR_BASEPOW_THRESHOLD,
        .current_value = (double)lmmp_tune_TO_STR_BASEPOW_THRESHOLD,
        .is_double = false,
    };
    lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_to_str_basepow",
        .binding_mode = "runtime-with-fallback",
        .consumer = "lmmp_to_str_ and lmmp_to_decimal_ entry gates",
        .params = &parameter,
        .param_count = 1,
        .candidates = "4..512 step 4; selection floor depends on TO_STR_DIVIDE_THRESHOLD",
        .inputs = "2 shapes x na=4..512 step 4",
        .total_points = TOTAL_POINTS,
    };
    static const char* const extra_info[] = {
        "recommend_basis=uncached_to_str_shape",
        "forced_root_equivalence=all; the gate is read once at entry",
        "constraint=production basecase stack bound; selection starts at TO_STR_DIVIDE-1",
        "oracle=basecase/entry digits match and decimal round trip",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    state.spec = &spec;
    return lmmp_tune_main(argc, argv, &app, &state);
}
