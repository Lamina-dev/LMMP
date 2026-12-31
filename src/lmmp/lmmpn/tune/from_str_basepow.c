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

#include "impl/str_conv.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: FROM_STR_BASEPOW_THRESHOLD.
Dispatch: the decimal conversion entry uses the basecase below the threshold and
the power-table divide path at or above it. The gate is read once at entry.
Forced paths: low calls lmmp_from_str_basecase_; high enters
lmmp_from_str_ or lmmp_from_decimal_ with T=n.
Equivalence: the gate is read once, so all candidates share the same path.
Scoring: mean selected-path time for the uncached from_str_ shape and,
separately, the cached from_decimal_ shape.
Oracle: basecase and entry results must match, and a decimal round trip must
reproduce the source string.
*/
enum {
    MIN_N = 8,
    MAX_N = 512,
    STEP_N = 4,
    CANDIDATE_MIN = 8,
    CANDIDATE_MAX = 512,
    CANDIDATE_STEP = 4,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1,
    TOTAL_POINTS = 2 * POINT_COUNT
};

enum { SHAPE_CACHED = 0, SHAPE_UNCACHED = 1, SHAPE_COUNT = 2 };

typedef struct {
    mp_ptr out;
    const mp_byte_t* src;
    const char* src_chars;
    mp_size_t len;
    int shape;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_byte_t* src;
    char* src_chars;
    char* rt;
    mp_size_t max_len;
    mp_size_t len;
    double scores[SHAPE_COUNT][CANDIDATE_MAX + 1];
    unsigned long counts[SHAPE_COUNT][CANDIDATE_MAX + 1];
    unsigned stable[SHAPE_COUNT];
    unsigned unstable[SHAPE_COUNT];
    mp_size_t saved_threshold;
    lmmp_tune_run_spec* spec;
} tune_state;

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_FROM_STR_BASEPOW_THRESHOLD = context->threshold;
}

static void reset_outputs(void* opaque) {
    path_context* context = opaque;
    context->out[0] = 0;
}

static mp_limb_t call_basecase(void* opaque) {
    path_context* context = opaque;
    const mp_size_t limbs = lmmp_from_str_basecase_(context->out, context->src, context->len, DEC_BASE, 0);
    return (mp_limb_t)limbs ^ context->out[0] ^ context->out[limbs - 1];
}

static mp_limb_t call_entry(void* opaque) {
    path_context* context = opaque;
    const mp_size_t limbs = context->shape == SHAPE_UNCACHED
                                ? lmmp_from_str_(context->out, context->src, context->len, DEC_BASE)
                                : lmmp_from_decimal_(context->out, context->src_chars, context->len);
    return (mp_limb_t)limbs ^ context->out[0] ^ context->out[limbs - 1];
}

static mp_size_t check_pair(path_context* low, path_context* high) {
    const mp_size_t saved = lmmp_tune_FROM_STR_BASEPOW_THRESHOLD;
    const mp_size_t low_n = lmmp_from_str_basecase_(low->out, low->src, low->len, DEC_BASE, 0);
    lmmp_tune_FROM_STR_BASEPOW_THRESHOLD = high->threshold;
    const mp_size_t high_n = high->shape == SHAPE_UNCACHED
                                 ? lmmp_from_str_(high->out, high->src, high->len, DEC_BASE)
                                 : lmmp_from_decimal_(high->out, high->src_chars, high->len);
    lmmp_tune_FROM_STR_BASEPOW_THRESHOLD = saved;
    if (low_n != high_n || lmmp_cmp_(low->out, high->out, low_n) != 0) return (mp_size_t)-1;
    return low_n;
}

static int check_roundtrip(const mp_byte_t* src, mp_size_t len, mp_srcptr limbs, mp_size_t limbs_n, char* rt) {
    if (lmmp_to_decimal_(rt, limbs, limbs_n) != len) return 0;
    for (mp_size_t i = 0; i < len; ++i)
        if (rt[i] != (char)('0' + src[i])) return 0;
    return 1;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    mp_size_t max_len = 0;
    while (lmmp_from_str_len_(0, max_len, DEC_BASE) <= MAX_N) ++max_len;
    state->max_len = max_len + 2;
    state->storage = alloc_limbs(3 * (MAX_N + 4));
    state->src = lmmp_alloc(state->max_len);
    state->src_chars = lmmp_alloc(state->max_len + 2);
    state->rt = lmmp_alloc(state->max_len + 2);
    if (state->storage == NULL || state->src == NULL || state->src_chars == NULL || state->rt == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->saved_threshold = lmmp_tune_FROM_STR_BASEPOW_THRESHOLD;
    state->spec->total_points = TOTAL_POINTS;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_FROM_STR_BASEPOW_THRESHOLD = state->saved_threshold;
    if (state->rt != NULL) lmmp_free(state->rt);
    if (state->src_chars != NULL) lmmp_free(state->src_chars);
    if (state->src != NULL) lmmp_free(state->src);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int prepare_source(tune_state* state, mp_size_t n, const lmmp_tune_options* options) {
    mp_size_t len_probe = 1;
    while (lmmp_from_str_len_(0, len_probe, DEC_BASE) < n) ++len_probe;
    if (lmmp_from_str_len_(0, len_probe, DEC_BASE) != n) return EXIT_FAILURE;
    state->len = len_probe;
    mp_limb_t seed = options->seed + 2 * n;
    for (mp_size_t i = 0; i < state->len; ++i) {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        state->src[i] = (mp_byte_t)(seed % 10);
        state->src_chars[i] = (char)('0' + state->src[i]);
    }
    if (state->src[state->len - 1] == 0) {
        state->src[state->len - 1] = 1;
        state->src_chars[state->len - 1] = '1';
    }
    return EXIT_SUCCESS;
}

static int measure_shape_at(tune_state* state,
                            mp_size_t n,
                            int shape,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    mp_ptr low_out = state->storage;
    mp_ptr high_out = state->storage + MAX_N + 4;
    path_context low_context = {.out = low_out, .src = state->src, .src_chars = state->src_chars, .len = state->len,
                                .shape = shape, .threshold = state->saved_threshold};
    path_context high_context = {.out = high_out, .src = state->src, .src_chars = state->src_chars, .len = state->len,
                                 .shape = shape, .threshold = n};
    const mp_size_t limbs = check_pair(&low_context, &high_context);
    if (limbs == (mp_size_t)-1) {
        fprintf(stderr, "from_str basepow pair mismatch at n=%llu shape=%d\n", (unsigned long long)n, shape);
        return EXIT_FAILURE;
    }
    if (!check_roundtrip(state->src, state->len, low_out, limbs, state->rt)) {
        fprintf(stderr, "from_str roundtrip mismatch at n=%llu shape=%d\n", (unsigned long long)n, shape);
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
        fprintf(stderr, "measurement failed at n=%llu shape=%d\n", (unsigned long long)n, shape);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point shape=%s n=%llu len=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       shape == SHAPE_UNCACHED ? "from_str_uncached" : "decimal_cached", (unsigned long long)n,
                       (unsigned long long)state->len, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int shape = 0; shape < SHAPE_COUNT; ++shape) {
        for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
            if (state->counts[shape][candidate] != 0)
                lmmp_tune_verbosef(options, "shape=%s candidate=%d mean_us=%.6f points=%lu\n",
                                   shape == SHAPE_UNCACHED ? "from_str_uncached" : "decimal_cached", candidate,
                                   state->scores[shape][candidate] / (double)state->counts[shape][candidate],
                                   state->counts[shape][candidate]);
        }
    }
    lmmp_tune_verbosef(options, "summary uncached_stable=%u cached_stable=%u\n", state->stable[SHAPE_UNCACHED],
                       state->stable[SHAPE_CACHED]);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d uncached =
        lmmp_tune_compute_result_1d_step("FROM_STR_BASEPOW_THRESHOLD", state->scores[SHAPE_UNCACHED],
                                         state->counts[SHAPE_UNCACHED], CANDIDATE_MIN, CANDIDATE_LAST,
                                         CANDIDATE_STEP, (int)state->saved_threshold, state->stable[SHAPE_UNCACHED],
                                         POINT_COUNT);
    const lmmp_tune_result_1d cached =
        lmmp_tune_compute_result_1d_step("FROM_STR_BASEPOW_THRESHOLD", state->scores[SHAPE_CACHED],
                                         state->counts[SHAPE_CACHED], CANDIDATE_MIN, CANDIDATE_LAST,
                                         CANDIDATE_STEP, (int)state->saved_threshold, state->stable[SHAPE_CACHED],
                                         POINT_COUNT);
    char uncached_line[160], cached_line[160], canonical[96];
    if (cached.available)
        snprintf(cached_line, sizeof(cached_line), "cached       %.0f flat %.0f..%.0f (%u/%u stable)",
                 cached.recommended, cached.flat_low, cached.flat_high, cached.stable_points, cached.total_points);
    else
        snprintf(cached_line, sizeof(cached_line), "cached       unavailable (%u/%u stable)",
                 cached.stable_points, cached.total_points);
    if (uncached.available) {
        snprintf(uncached_line, sizeof(uncached_line), "uncached     %.0f flat %.0f..%.0f (%u/%u stable)",
                 uncached.recommended, uncached.flat_low, uncached.flat_high, uncached.stable_points,
                 uncached.total_points);
        snprintf(canonical, sizeof(canonical), "recommended FROM_STR_BASEPOW_THRESHOLD = %.0f", uncached.recommended);
    } else {
        snprintf(uncached_line, sizeof(uncached_line), "uncached     unavailable (%u/%u stable)",
                 uncached.stable_points, uncached.total_points);
    }
    const char* details[] = {uncached_line, cached_line};
    const lmmp_tune_result_text result = {.details = details,
                                          .detail_count = ARRAY_SIZE(details),
                                          .canonical = uncached.available ? canonical : NULL,
                                          .available = uncached.available,
                                          .reason = "no stable uncached-shape points",
                                          .stable_points = uncached.stable_points,
                                          .total_points = uncached.total_points,
                                          .quality_scope = "primary uncached recommendation"};
    lmmp_tune_print_result_text(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t n = MIN_N; n <= MAX_N; n += STEP_N) {
        if (prepare_source(state, n, options) != EXIT_SUCCESS) return EXIT_FAILURE;
        for (int shape = 0; shape < SHAPE_COUNT; ++shape) {
            double low_us, high_us;
            bool stable;
            if (measure_shape_at(state, n, shape, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable[shape];
                lmmp_tune_progress_step(progress, "n=%llu shape=%d unstable", (unsigned long long)n, shape);
                continue;
            }
            for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
                state->scores[shape][candidate] += n >= (mp_size_t)candidate ? high_us : low_us;
                ++state->counts[shape][candidate];
            }
            ++state->stable[shape];
            lmmp_tune_progress_step(progress, "n=%llu shape=%d", (unsigned long long)n, shape);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "FROM_STR_BASEPOW_THRESHOLD",
        .default_value = (double)FROM_STR_BASEPOW_THRESHOLD,
        .current_value = (double)lmmp_tune_FROM_STR_BASEPOW_THRESHOLD,
        .is_double = false,
    };
    lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_from_str_basepow",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_from_str_ and lmmp_from_decimal_ entry gates",
        .params = &parameter,
        .param_count = 1,
        .candidates = "8..512 step 4",
        .inputs = "2 shapes x decimal lengths for result estimate n=8..512 step 4",
        .total_points = TOTAL_POINTS,
    };
    static const char* const extra_info[] = {
        "recommend_basis=uncached_from_str_shape",
        "forced_root_equivalence=all; the gate is read once at entry",
        "oracle=basecase/entry match and decimal round trip",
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
