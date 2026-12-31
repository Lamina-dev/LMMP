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

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: POW_WIN2_EXP_THRESHOLD and POW_WIN2_N_THRESHOLD.
Dispatch: odd exponents with the popcount shape condition use win2 only when
exp > POW_WIN2_EXP_THRESHOLD and n > POW_WIN2_N_THRESHOLD; all other inputs use
basecase or the independent even-exponent path.
Forced paths: low binds exp=exp; high binds exp=exp-1 and n=n-1. Both calls enter
lmmp_pow_ through the public dispatch point.
Equivalence: both gates are read once at the root, so every forced pair matches
the deployed path for the measured input.
Scoring: mean selected-path loss relative to the faster of the two measured paths.
Oracle: forced basecase and forced win2 results must match limb for limb.
*/
enum {
    N_COUNT = 11,
    MAX_N = 1024,
    MAX_EXP = 256,
    MAX_RN = MAX_N * MAX_EXP + 2,
    TN_COUNT = 12
};

static const mp_size_t n_grid[N_COUNT] = {2, 8, 32, 64, 128, 256, 384, 512, 640, 768, 1024};
static const mp_limb_t exp_grid[] = {3, 7,  15, 31, 63, 95,  127, 159, 191, 223, 255,
                                 5, 13, 29, 53, 93, 125, 141, 173, 205, 237, 253};
enum { EXP_COUNT = ARRAY_SIZE(exp_grid), TE_COUNT = EXP_COUNT + 1 };
static const double tn_cand[TN_COUNT] = {1, 2, 8, 32, 64, 128, 256, 384, 512, 640, 768, 1024};

typedef struct {
    mp_ptr dst;
    mp_srcptr base;
    mp_size_t n;
    mp_limb_t exp;
    mp_size_t cap;
    mp_size_t bind_te;
    mp_size_t bind_tn;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr dst_low, dst_high, base_buf;
    double te_cand[TE_COUNT];
    unsigned te_count;
    double scores[TE_COUNT * TN_COUNT];
    unsigned long counts[TE_COUNT * TN_COUNT];
    mp_size_t saved_te;
    mp_size_t saved_tn;
    unsigned stable_points;
    unsigned unstable_points;
    unsigned skipped_shape;
    const lmmp_tune_run_spec* spec;
} tune_state;

/* win2 是否可达的指数形状判据，与 lmmp_pow_ 根层一致。 */
static int shape_ok(mp_limb_t exp) {
    return (exp & 1) && (2 * lmmp_limb_popcnt_(exp) >= lmmp_limb_bits_(exp));
}

static unsigned grid_point_count(void) {
    unsigned count = 0;
    for (int i = 0; i < EXP_COUNT; ++i)
        if (shape_ok(exp_grid[i]))
            ++count;
    return count * N_COUNT;
}

static void build_exp_candidates(tune_state* state) {
    state->te_cand[0] = 1;
    state->te_count = 1;
    for (int i = 0; i < EXP_COUNT; ++i) {
        if (shape_ok(exp_grid[i]))
            lmmp_tune_add_double(state->te_cand, &state->te_count, TE_COUNT, (double)exp_grid[i]);
    }
}

static void configure_options(lmmp_tune_options* options, void* context) {
    (void)context;
    /* 大尺寸的单次调用会超过最短采样块，读数靠多轮合并。 */
    options->samples = 3;
    options->min_ms = 2.0;
}

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_POW_WIN2_EXP_THRESHOLD = context->bind_te;
    lmmp_tune_POW_WIN2_N_THRESHOLD = context->bind_tn;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->cap);
}

static mp_limb_t call_entry(void* opaque) {
    path_context* context = opaque;
    const mp_size_t rn = lmmp_pow_(context->dst, context->cap, context->base, context->n, context->exp);
    return context->dst[0] ^ context->dst[rn - 1] ^ context->base[0];
}

static mp_size_t run_forced(path_context* context, mp_size_t te, mp_size_t tn) {
    context->bind_te = te;
    context->bind_tn = tn;
    bind_threshold(context);
    lmmp_zero(context->dst, context->cap);
    return lmmp_pow_(context->dst, context->cap, context->base, context->n, context->exp);
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->storage = alloc_limbs(2 * MAX_RN + MAX_N + 4);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->dst_low = state->storage;
    state->dst_high = state->dst_low + MAX_RN;
    state->base_buf = state->dst_high + MAX_RN;
    state->saved_te = lmmp_tune_POW_WIN2_EXP_THRESHOLD;
    state->saved_tn = lmmp_tune_POW_WIN2_N_THRESHOLD;
    build_exp_candidates(state);
#if defined(LMMP_WINDOWS)
    SetProcessAffinityMask(GetCurrentProcess(), (DWORD_PTR)0xFFF);
#endif
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_te != 0) lmmp_tune_POW_WIN2_EXP_THRESHOLD = state->saved_te;
    if (state->saved_tn != 0) lmmp_tune_POW_WIN2_N_THRESHOLD = state->saved_tn;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point_at(tune_state* state,
                            mp_size_t n,
                            mp_limb_t exp,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    const mp_size_t cap = lmmp_pow_size_(state->base_buf, n, exp);
    if (cap > MAX_RN) {
        fprintf(stderr, "cap overflow at n=%llu exp=%llu\n", (unsigned long long)n, (unsigned long long)exp);
        return EXIT_FAILURE;
    }
    path_context low_context = {.dst = state->dst_low,
                                .base = state->base_buf,
                                .n = n,
                                .exp = exp,
                                .cap = cap,
                                .bind_te = exp,
                                .bind_tn = n - 1};
    path_context high_context = {.dst = state->dst_high,
                                 .base = state->base_buf,
                                 .n = n,
                                 .exp = exp,
                                 .cap = cap,
                                 .bind_te = exp - 1,
                                 .bind_tn = n - 1};
    const mp_size_t low_n = run_forced(&low_context, exp, n - 1);
    const mp_size_t high_n = run_forced(&high_context, exp - 1, n - 1);
    if (low_n != high_n || lmmp_cmp_(state->dst_low, state->dst_high, low_n) != 0) {
        fprintf(stderr, "win2 result mismatch at n=%llu exp=%llu\n", (unsigned long long)n, (unsigned long long)exp);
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
        fprintf(stderr, "measurement failed at n=%llu exp=%llu\n", (unsigned long long)n, (unsigned long long)exp);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point n=%llu exp=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f ratio=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)n, (unsigned long long)exp, *low_us, low_mad, *high_us, high_mad,
                       *high_us / *low_us, retries, *stable);
    return EXIT_SUCCESS;
}

static void score_point(tune_state* state, mp_size_t n, mp_limb_t exp, double low_us, double high_us) {
    const double faster = low_us < high_us ? low_us : high_us;
    const double excess_low = low_us / faster - 1.0;
    const double excess_high = high_us / faster - 1.0;
    for (unsigned x = 0; x < state->te_count; ++x) {
        for (int y = 0; y < TN_COUNT; ++y) {
            const int use_win2 = (exp > (mp_limb_t)state->te_cand[x]) && (n > (mp_size_t)tn_cand[y]);
            state->scores[x * TN_COUNT + y] += use_win2 ? excess_high : excess_low;
            ++state->counts[x * TN_COUNT + y];
        }
    }
    ++state->stable_points;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (unsigned x = 0; x < state->te_count; ++x) {
        for (int y = 0; y < TN_COUNT; ++y) {
            const unsigned long count = state->counts[x * TN_COUNT + y];
            if (count != 0)
                lmmp_tune_verbosef(options, "score exp=%.0f n=%.0f mean_loss_pct=%.6f points=%lu\n",
                                   state->te_cand[x], tn_cand[y],
                                   100.0 * state->scores[x * TN_COUNT + y] / (double)count, count);
        }
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u shape_skipped=%u\n", state->stable_points,
                       state->unstable_points, state->skipped_shape);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_pair recommendation = lmmp_tune_compute_result_pair(
        "POW_WIN2_EXP_THRESHOLD", "POW_WIN2_N_THRESHOLD", state->scores, state->counts, state->te_cand,
        state->te_count, tn_cand, TN_COUNT, (double)state->saved_te, (double)state->saved_tn, false, false,
        state->stable_points, state->spec->total_points);
    lmmp_tune_print_result_pair(&recommendation);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (int ni = 0; ni < N_COUNT; ++ni) {
        const mp_size_t n = n_grid[ni];
        fill_random(state->base_buf, n, (mp_limb_t)(options->seed + 7 * n));
        if (state->base_buf[0] == 0) state->base_buf[0] = 1;
        for (int ei = 0; ei < EXP_COUNT; ++ei) {
            const mp_limb_t exp = exp_grid[ei];
            if (!shape_ok(exp)) {
                ++state->skipped_shape;
                continue;
            }
            double low_us, high_us;
            bool stable;
            if (measure_point_at(state, n, exp, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable_points;
                lmmp_tune_progress_step(progress, "n=%llu exp=%llu unstable", (unsigned long long)n,
                                        (unsigned long long)exp);
                continue;
            }
            score_point(state, n, exp, low_us, high_us);
            lmmp_tune_progress_step(progress, "n=%llu exp=%llu", (unsigned long long)n, (unsigned long long)exp);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value params[] = {
        {.name = "POW_WIN2_EXP_THRESHOLD",
         .default_value = (double)POW_WIN2_EXP_THRESHOLD,
         .current_value = (double)lmmp_tune_POW_WIN2_EXP_THRESHOLD,
         .is_double = false},
        {.name = "POW_WIN2_N_THRESHOLD",
         .default_value = (double)POW_WIN2_N_THRESHOLD,
         .current_value = (double)lmmp_tune_POW_WIN2_N_THRESHOLD,
         .is_double = false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_pow_win2",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_pow_ root dispatch: basecase versus win2 for odd exponents",
        .params = params,
        .param_count = 2,
        .candidates = "exp candidate: shape-filtered odd-exponent grid; n candidate: 12-point grid",
        .inputs = "11 n values x 22 odd exponents, shape-filtered",
        .total_points = grid_point_count(),
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; both gates are read once at the root",
        "score=mean selected-path loss over stable shape-filtered inputs",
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
    state.spec = &spec;
    return lmmp_tune_main(argc, argv, &app, &state);
}
