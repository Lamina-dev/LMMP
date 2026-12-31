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
Tune target: POW_1_EXP_THRESHOLD.
Dispatch: for a single-limb base and exp>2, lmmp_pow_ uses sequential mul_1 below
the threshold and pow_1_ at or above it. The gate is read once at the root.
Forced paths: low binds T=exp and high binds T=exp-1; both enter lmmp_pow_.
Equivalence: pow_1_ uses independent multiplication thresholds, so all candidates
share the same measured path.
Scoring: mean selected-path time over 12 bases x 42 exponents, both including
and excluding pure power-of-two bases.
Oracle: forced sequential and window paths must match limb for limb.
*/
enum {
    EXP_FINE_MAX = 40,
    CAND_MIN = 2,
    CAND_MAX = 128,
    MAX_RN = 136,
    BASE_COUNT = 12,
    EXP_TAIL_COUNT = 4,
    EXP_COUNT = (EXP_FINE_MAX - 3 + 1) + EXP_TAIL_COUNT,
    POINT_COUNT = BASE_COUNT * EXP_COUNT,
    TIME_BUDGET_MS = 60000
};

static const mp_limb_t bases[BASE_COUNT] = {
    2, 3, 8, 15, 17, 255, 257, 65537, 0xFFFFFFFFul, 0x100000001ull, 0xFEDCBA9876543211ull, (3ull << 40)};
static const mp_limb_t exp_tail[EXP_TAIL_COUNT] = {48, 64, 96, 128};

typedef struct {
    mp_ptr dst;
    mp_limb_t base;
    mp_limb_t exp;
    mp_size_t cap;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr dst_low, dst_high;
    double scores_all[CAND_MAX + 1];
    double scores_nopow2[CAND_MAX + 1];
    unsigned long counts_all[CAND_MAX + 1];
    unsigned long counts_nopow2[CAND_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_all;
    unsigned stable_nopow2;
    unsigned unstable;
    double deadline;
} tune_state;

static int is_pow2_base(mp_limb_t base) { return base == 2 || base == 8; }

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_POW_1_EXP_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->cap);
}

static mp_limb_t call_entry(void* opaque) {
    path_context* context = opaque;
    const mp_size_t rn = lmmp_pow_(context->dst, context->cap, &context->base, 1, context->exp);
    return context->dst[0] ^ context->dst[rn - 1] ^ context->base;
}

static mp_size_t run_forced(path_context* context, mp_size_t threshold) {
    context->threshold = threshold;
    bind_threshold(context);
    lmmp_zero(context->dst, context->cap);
    return lmmp_pow_(context->dst, context->cap, &context->base, 1, context->exp);
}

static void configure_options(lmmp_tune_options* options, void* context) {
    (void)context;
    options->samples = 3;
    options->min_ms = 2.0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->storage = alloc_limbs(2 * MAX_RN + 4);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->dst_low = state->storage;
    state->dst_high = state->storage + MAX_RN + 2;
    state->saved_threshold = lmmp_tune_POW_1_EXP_THRESHOLD;
    state->deadline = bench_clock() + TIME_BUDGET_MS * 1e-3;
#if defined(LMMP_WINDOWS)
    SetProcessAffinityMask(GetCurrentProcess(), (DWORD_PTR)0xFFF);
#endif
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_POW_1_EXP_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point_at(tune_state* state,
                            mp_limb_t base,
                            mp_limb_t exp,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    const mp_size_t cap = lmmp_pow_size_(&base, 1, exp);
    if (cap > MAX_RN) {
        fprintf(stderr, "cap overflow at base=%llu exp=%llu\n", (unsigned long long)base, (unsigned long long)exp);
        return EXIT_FAILURE;
    }
    path_context low_context = {.dst = state->dst_low, .base = base, .exp = exp, .cap = cap, .threshold = exp};
    path_context high_context = {.dst = state->dst_high, .base = base, .exp = exp, .cap = cap, .threshold = exp - 1};
    const mp_size_t low_n = run_forced(&low_context, exp);
    const mp_size_t high_n = run_forced(&high_context, exp - 1);
    if (low_n != high_n || lmmp_cmp_(state->dst_low, state->dst_high, low_n) != 0) {
        fprintf(stderr, "pow_1 result mismatch at base=%llu exp=%llu\n", (unsigned long long)base,
                (unsigned long long)exp);
        return EXIT_FAILURE;
    }
    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_entry, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_entry, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at base=%llu exp=%llu\n", (unsigned long long)base,
                (unsigned long long)exp);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point base=%llu exp=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u "
                       "stable=%d\n",
                       (unsigned long long)base, (unsigned long long)exp, *low_us, low_mad, *high_us, high_mad,
                       retries, *stable);
    return EXIT_SUCCESS;
}

static void score_point(tune_state* state, mp_limb_t base, mp_limb_t exp, double low_us, double high_us) {
    const int non_pow2 = !is_pow2_base(base);
    for (int candidate = CAND_MIN; candidate <= CAND_MAX; ++candidate) {
        const double chosen = exp <= (mp_limb_t)candidate ? low_us : high_us;
        state->scores_all[candidate] += chosen;
        ++state->counts_all[candidate];
        if (non_pow2) {
            state->scores_nopow2[candidate] += chosen;
            ++state->counts_nopow2[candidate];
        }
    }
    ++state->stable_all;
    state->stable_nopow2 += (unsigned)non_pow2;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int candidate = CAND_MIN; candidate <= CAND_MAX; ++candidate) {
        if (state->counts_all[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               state->scores_all[candidate] / (double)state->counts_all[candidate],
                               state->counts_all[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u stable_nopow2=%u unstable=%u\n", state->stable_all,
                       state->stable_nopow2, state->unstable);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d all =
        lmmp_tune_compute_result_1d("POW_1_EXP_THRESHOLD", state->scores_all, state->counts_all, CAND_MIN, CAND_MAX,
                                    (int)state->saved_threshold, state->stable_all, POINT_COUNT);
    const lmmp_tune_result_1d non_pow2 =
        lmmp_tune_compute_result_1d("POW_1_EXP_THRESHOLD_nopow2", state->scores_nopow2,
                                    state->counts_nopow2, CAND_MIN, CAND_MAX, (int)state->saved_threshold,
                                    state->stable_nopow2, POINT_COUNT);
    if (!all.available) {
        const lmmp_tune_result_text result = {.available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_text(&result);
        return;
    }
    char all_line[160], non_pow2_line[160], canonical[96];
    snprintf(all_line, sizeof(all_line), "all          %.0f flat %.0f..%.0f", all.recommended, all.flat_low,
             all.flat_high);
    if (non_pow2.available)
        snprintf(non_pow2_line, sizeof(non_pow2_line), "non_pow2     %.0f flat %.0f..%.0f", non_pow2.recommended,
                 non_pow2.flat_low, non_pow2.flat_high);
    else
        snprintf(non_pow2_line, sizeof(non_pow2_line), "non_pow2     unavailable");
    snprintf(canonical, sizeof(canonical), "recommended POW_1_EXP_THRESHOLD = %.0f", all.recommended);
    const char* details[] = {all_line, non_pow2_line};
    const lmmp_tune_result_text result = {.details = details,
                                          .detail_count = ARRAY_SIZE(details),
                                          .canonical = canonical,
                                          .available = true,
                                          .stable_points = state->stable_all,
                                          .total_points = POINT_COUNT};
    lmmp_tune_print_result_text(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (int bi = 0; bi < BASE_COUNT; ++bi) {
        const mp_limb_t base = bases[bi];
        for (int ei = 0; ei < EXP_COUNT; ++ei) {
            if (bench_clock() > state->deadline) {
                fprintf(stderr, "time budget exceeded (%d ms); grid/samples must be reduced\n", TIME_BUDGET_MS);
                return EXIT_FAILURE;
            }
            const mp_limb_t exp =
                ei < (EXP_FINE_MAX - 3 + 1) ? (mp_limb_t)(3 + ei) : exp_tail[ei - (EXP_FINE_MAX - 3 + 1)];
            double low_us, high_us;
            bool stable;
            if (measure_point_at(state, base, exp, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable;
                lmmp_tune_progress_step(progress, "base=%llu exp=%llu unstable", (unsigned long long)base,
                                        (unsigned long long)exp);
                continue;
            }
            score_point(state, base, exp, low_us, high_us);
            lmmp_tune_progress_step(progress, "base=%llu exp=%llu", (unsigned long long)base, (unsigned long long)exp);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "POW_1_EXP_THRESHOLD",
        .default_value = (double)POW_1_EXP_THRESHOLD,
        .current_value = (double)lmmp_tune_POW_1_EXP_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_pow_1_exp",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_pow_ root gate for single-limb bases",
        .params = &parameter,
        .param_count = 1,
        .candidates = "2..128 step 1",
        .inputs = "12 bases x exp=3..40 plus {48,64,96,128}",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; pow_1_ uses independent multiplication thresholds",
        "scoring=all bases and non-power-of-two bases",
        "oracle=forced sequential and window paths must match",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .configure_options = configure_options,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
