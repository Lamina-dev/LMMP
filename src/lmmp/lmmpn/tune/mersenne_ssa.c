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

#include "impl/mul_ssa.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"


/*
Tune target: MUL_MERSENNE_SSA_THRESHOLD.
Dispatch: SSA-aligned Mersenne products use the SSA path at or above the
threshold and fall back to dc below it. The threshold is read once at the root.
Forced paths: low calls lmmp_mul_mersenne_dc_; high calls
lmmp_mul_mersenne_ssa_.
Equivalence: dc and SSA recursion use independent thresholds, so no deployed
scan is needed.
Scoring: adaptive sampling over balanced SSA-feasible inputs, scored over the
full sampled grid with linear interpolation in settled intervals.
Oracle: dc, SSA, and a full-product Mersenne fold must match, including all-ones
zero-class inputs.
*/
enum { MIN_N = 128, MAX_N = 2048, GRID_CAP = 2048, GRID_STRIDE = 4 };

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t rn;
} path_context;

typedef struct {
    double low_us, high_us;
    bool measured, stable;
} grid_point;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, low, high, ref, ones, full;
    mp_size_t cands[GRID_CAP];
    mp_size_t grid[GRID_CAP];
    grid_point points[GRID_CAP];
    int cand_count;
    int grid_count;
    double* scores;
    unsigned long* counts;
    mp_size_t saved_threshold;
    unsigned measured, stable;
    const lmmp_tune_options* options;
    lmmp_tune_progress* progress;
    lmmp_tune_run_spec* spec;
} tune_state;

static void bind_default(void* opaque) { (void)opaque; }

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->rn);
}

static mp_limb_t call_dc(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_mersenne_dc_(context->dst, context->rn, context->numa, context->rn, context->numb, context->rn);
    return context->dst[0] + context->dst[context->rn - 1];
}

static mp_limb_t call_ssa(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_mersenne_ssa_(context->dst, context->rn, context->numa, context->rn, context->numb, context->rn);
    return context->dst[0] + context->dst[context->rn - 1];
}

static void mersenne_oracle(mp_ptr r, mp_size_t rn, mp_srcptr a, mp_srcptr b, mp_ptr full) {
    lmmp_zero(full, 2 * rn + 2);
    lmmp_mul_n_(full, a, b, rn);
    const mp_limb_t cy = lmmp_add_n_(r, full, full + rn, rn);
    lmmp_inc_1(r, cy);
    mp_size_t i = 0;
    while (i < rn && r[i] == ~(mp_limb_t)0) ++i;
    if (i == rn) lmmp_zero(r, rn);
}

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    mp_size_t next = lmmp_ssa_next_mersenne_size_(MIN_N, 1);
    while (next <= MAX_N && state->cand_count < GRID_CAP) {
        if (state->cand_count % GRID_STRIDE == 0) state->grid[state->grid_count++] = next;
        state->cands[state->cand_count++] = next;
        next = lmmp_ssa_next_mersenne_size_(next + 1, 1);
    }
    state->spec->total_points = (unsigned)state->grid_count;
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t stride = MAX_N + 4;
    state->storage = alloc_limbs(6 * stride);
    state->full = alloc_limbs(2 * MAX_N + 2);
    state->scores = calloc((size_t)state->cand_count, sizeof(double));
    state->counts = calloc((size_t)state->cand_count, sizeof(unsigned long));
    if (state->storage == NULL || state->full == NULL || state->scores == NULL || state->counts == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->low = state->numa + stride;
    state->high = state->low + stride;
    state->ref = state->high + stride;
    state->ones = state->ref + stride;
    for (mp_size_t i = 0; i < stride; ++i) state->ones[i] = ~(mp_limb_t)0;
    state->saved_threshold = lmmp_tune_MUL_MERSENNE_SSA_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MUL_MERSENNE_SSA_THRESHOLD = state->saved_threshold;
    free(state->counts);
    free(state->scores);
    if (state->full != NULL) lmmp_free(state->full);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_grid_idx(void* opaque, unsigned index) {
    tune_state* state = opaque;
    const mp_size_t rn = state->grid[index];
    const lmmp_tune_options* options = state->options;
    grid_point* point = &state->points[index];
    fill_random(state->numa, rn, (mp_limb_t)(options->seed + 4 * rn));

    lmmp_mul_mersenne_dc_(state->low, rn, state->numa, rn, state->numa, rn);
    lmmp_mul_mersenne_ssa_(state->high, rn, state->numa, rn, state->numa, rn);
    mersenne_oracle(state->ref, rn, state->numa, state->numa, state->full);
    if (lmmp_cmp_(state->low, state->high, rn) != 0 || lmmp_cmp_(state->low, state->ref, rn) != 0) {
        fprintf(stderr, "mersenne result mismatch at rn=%llu\n", (unsigned long long)rn);
        return EXIT_FAILURE;
    }
    lmmp_mul_mersenne_dc_(state->low, rn, state->ones, rn, state->ones, rn);
    lmmp_mul_mersenne_ssa_(state->high, rn, state->ones, rn, state->ones, rn);
    mersenne_oracle(state->ref, rn, state->ones, state->ones, state->full);
    if (lmmp_cmp_(state->low, state->high, rn) != 0 || lmmp_cmp_(state->low, state->ref, rn) != 0) {
        fprintf(stderr, "mersenne all-ones mismatch at rn=%llu\n", (unsigned long long)rn);
        return EXIT_FAILURE;
    }

    path_context low_ctx = {.dst = state->low, .numa = state->numa, .numb = state->numa, .rn = rn};
    path_context high_ctx = {.dst = state->high, .numa = state->numa, .numb = state->numa, .rn = rn};
    const lmmp_tune_bench low_bench = {.bind = bind_default, .reset = reset_output, .call = call_dc, .context = &low_ctx};
    const lmmp_tune_bench high_bench = {.bind = bind_default, .reset = reset_output, .call = call_ssa, .context = &high_ctx};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, &point->low_us, &low_mad,
                                &point->high_us, &high_mad, &retries, &point->stable)) {
        fprintf(stderr, "measurement failed at rn=%llu\n", (unsigned long long)rn);
        return EXIT_FAILURE;
    }
    point->measured = true;
    ++state->measured;
    state->stable += point->stable;
    lmmp_tune_verbosef(options, "point rn=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)rn, point->low_us, low_mad, point->high_us, high_mad, retries, point->stable);
    lmmp_tune_progress_step(state->progress, "rn=%llu%s", (unsigned long long)rn, point->stable ? "" : " unstable");
    return EXIT_SUCCESS;
}

static int clear_winner(const grid_point* point, double margin) {
    if (!point->stable) return 0;
    if (point->low_us > (1.0 + margin) * point->high_us) return 1;
    if (point->high_us > (1.0 + margin) * point->low_us) return -1;
    return 0;
}

static bool interval_settled(const void* opaque, unsigned left, unsigned mid, unsigned right) {
    const tune_state* state = opaque;
    const double margin = fmax(0.03, state->options->mad_limit);
    const int winner = clear_winner(&state->points[mid], margin);
    return winner != 0 && clear_winner(&state->points[left], margin) == winner &&
           clear_winner(&state->points[right], margin) == winner;
}

static void score_full_grid(tune_state* state) {
    int left = 0, right = 0;
    for (int i = 0; i < state->grid_count; ++i) {
        double low_us, high_us;
        if (state->points[i].measured) {
            left = i;
            if (!state->points[i].stable) continue;
            low_us = state->points[i].low_us;
            high_us = state->points[i].high_us;
        } else {
            if (right <= left) {
                right = left + 1;
                while (!state->points[right].measured) ++right;
            }
            const double frac = (double)(state->grid[i] - state->grid[left]) /
                                (double)(state->grid[right] - state->grid[left]);
            low_us = state->points[left].low_us + frac * (state->points[right].low_us - state->points[left].low_us);
            high_us = state->points[left].high_us + frac * (state->points[right].high_us - state->points[left].high_us);
        }
        for (int ci = 0; ci < state->cand_count; ++ci) {
            state->scores[ci] += state->grid[i] >= state->cands[ci] ? high_us : low_us;
            ++state->counts[ci];
        }
    }
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    int best = 0;
    for (int i = 1; i < state->cand_count; ++i)
        if (state->counts[i] != 0 &&
            state->scores[i] / (double)state->counts[i] < state->scores[best] / (double)state->counts[best])
            best = i;
    for (int i = 0; i < state->cand_count; ++i)
        if (state->counts[i] != 0)
            lmmp_tune_verbosef(options, "candidate=%llu mean_us=%.6f points=%lu\n",
                               (unsigned long long)state->cands[i], state->scores[i] / (double)state->counts[i],
                               state->counts[i]);
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u measured=%u grid=%d\n",
                       state->stable, state->measured - state->stable, state->measured, state->grid_count);
    lmmp_tune_progress_finish(progress);

    int flat_low = best, flat_high = best;
    if (state->stable > 0 && state->counts[best] != 0) {
        const double best_score = state->scores[best] / (double)state->counts[best];
        while (flat_low > 0 && state->counts[flat_low - 1] != 0 &&
               state->scores[flat_low - 1] / (double)state->counts[flat_low - 1] <= best_score * 1.01)
            --flat_low;
        while (flat_high + 1 < state->cand_count && state->counts[flat_high + 1] != 0 &&
               state->scores[flat_high + 1] / (double)state->counts[flat_high + 1] <= best_score * 1.01)
            ++flat_high;
    }
    const lmmp_tune_result_1d result = {
        .name = "MUL_MERSENNE_SSA_THRESHOLD",
        .recommended = (double)state->cands[best],
        .current = (double)state->saved_threshold,
        .flat_low = (double)state->cands[flat_low],
        .flat_high = (double)state->cands[flat_high],
        .is_double = false,
        .flat_metric = "average time <= best * 1.01",
        .stable_points = state->stable,
        .total_points = state->measured,
        .grid_points = (unsigned)state->grid_count,
        .at_boundary = (best == 0 || best + 1 == state->cand_count),
        .available = (state->stable > 0),
        .reason = "no stable measurement points",
    };
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    state->options = options;
    state->progress = progress;
    const int status = lmmp_tune_sample_grid((unsigned)state->grid_count, options->full_grid, state,
                                             measure_grid_idx, interval_settled);
    if (status != EXIT_SUCCESS) return status;
    score_full_grid(state);
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "MUL_MERSENNE_SSA_THRESHOLD",
        .default_value = (double)MUL_MERSENNE_SSA_THRESHOLD,
        .current_value = (double)lmmp_tune_MUL_MERSENNE_SSA_THRESHOLD,
        .is_double = false,
    };
    lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mersenne_ssa",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_mul_mersenne_ root dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "all SSA-feasible sizes in 128..2048",
        .inputs = "balanced every fourth SSA-feasible rn in 128..2048",
        .adaptive = true,
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    state.spec = &spec;
    return lmmp_tune_main(argc, argv, &app, &state);
}
