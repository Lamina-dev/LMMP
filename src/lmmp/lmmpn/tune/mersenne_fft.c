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

#include "impl/fft_ssa.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"

/*
Tune target: MUL_MERSENNE_FFT_THRESHOLD.
Dispatch: FFT-aligned Mersenne products use the SSA path at or above the
threshold and fall back to dc below it. The threshold is read once at the root.
Forced paths: low calls lmmp_mul_mersenne_dc_; high calls
lmmp_mul_mersenne_fft_.
Equivalence: dc and FFT recursion use independent thresholds, so no deployed
scan is needed.
Scoring: mean selected-path time over the feasible candidate grid; the
recommendation uses the balanced shape.
Oracle: dc, FFT, and a full-product Mersenne fold must match, including all-ones
zero-class inputs.
*/
enum { MIN_N = 128, MAX_N = 2048, GRID_CAP = 2048, GRID_STRIDE = 4 };

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t rn;
    mp_size_t na;
    mp_size_t nb;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, numb, low, high, ref, ones, full;
    mp_size_t cands[GRID_CAP];
    mp_size_t grid[GRID_CAP];
    int cand_count;
    int grid_count;
    double* scores;
    unsigned long* counts;
    mp_size_t saved_threshold;
    unsigned stable_inputs;
    unsigned unstable_inputs;
    lmmp_tune_run_spec* spec;
} tune_state;

static void bind_default(void* opaque) { (void)opaque; }

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->rn);
}

static mp_limb_t call_dc(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_mersenne_dc_(context->dst, context->rn, context->numa, context->na, context->numb, context->nb);
    return context->dst[0] + context->dst[context->rn - 1];
}

static mp_limb_t call_fft(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_mersenne_fft_(context->dst, context->rn, context->numa, context->na, context->numb, context->nb);
    return context->dst[0] + context->dst[context->rn - 1];
}

static void mersenne_oracle(mp_ptr r, mp_size_t rn, mp_srcptr a, mp_size_t na, mp_srcptr b, mp_size_t nb,
                            mp_ptr full) {
    lmmp_zero(full, 2 * rn + 2);
    if (na >= nb)
        lmmp_mul_(full, a, na, b, nb);
    else
        lmmp_mul_(full, b, nb, a, na);
    const mp_size_t pn = na + nb;
    if (pn <= rn) {
        lmmp_copy(r, full, pn);
        lmmp_zero(r + pn, rn - pn);
    } else {
        const mp_limb_t cy = lmmp_add_(r, full, rn, full + rn, pn - rn);
        lmmp_inc_1(r, cy);
    }
    mp_size_t i = 0;
    while (i < rn && r[i] == ~(mp_limb_t)0) ++i;
    if (i == rn) lmmp_zero(r, rn);
}

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    mp_size_t next = lmmp_fft_next_size_(MIN_N);
    while (next <= MAX_N && state->cand_count < GRID_CAP) {
        if (state->cand_count % GRID_STRIDE == 0) state->grid[state->grid_count++] = next;
        state->cands[state->cand_count++] = next;
        next = lmmp_fft_next_size_(next + 1);
    }
    state->spec->total_points = (unsigned)(2 * state->grid_count);
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = MAX_N + 4;
    state->storage = alloc_limbs(2 * input_stride + 4 * output_stride);
    state->full = alloc_limbs(2 * MAX_N + 2);
    state->scores = calloc((size_t)state->cand_count, sizeof(double));
    state->counts = calloc((size_t)state->cand_count, sizeof(unsigned long));
    if (state->storage == NULL || state->full == NULL || state->scores == NULL || state->counts == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->numb = state->numa + input_stride;
    state->low = state->numb + input_stride;
    state->high = state->low + output_stride;
    state->ref = state->high + output_stride;
    state->ones = state->ref + output_stride;
    for (mp_size_t i = 0; i < input_stride; ++i) state->ones[i] = ~(mp_limb_t)0;
    state->saved_threshold = lmmp_tune_MUL_MERSENNE_FFT_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MUL_MERSENNE_FFT_THRESHOLD = state->saved_threshold;
    free(state->counts);
    free(state->scores);
    if (state->full != NULL) lmmp_free(state->full);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_shape_at(tune_state* state,
                            mp_size_t rn,
                            int shape,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    fill_random(state->numa, rn, (mp_limb_t)(options->seed + 4 * rn));
    const mp_size_t na = rn;
    const mp_size_t nb = shape == 0 ? rn : rn / 2 + 1;
    if (shape == 1) fill_random(state->numb, nb, (mp_limb_t)(options->seed + 4 * rn + 1));
    mp_srcptr bp = shape == 0 ? state->numa : state->numb;

    lmmp_mul_mersenne_dc_(state->low, rn, state->numa, na, bp, nb);
    lmmp_mul_mersenne_fft_(state->high, rn, state->numa, na, bp, nb);
    mersenne_oracle(state->ref, rn, state->numa, na, bp, nb, state->full);
    if (lmmp_cmp_(state->low, state->high, rn) != 0 || lmmp_cmp_(state->low, state->ref, rn) != 0) {
        fprintf(stderr, "mersenne result mismatch at rn=%llu shape=%d\n", (unsigned long long)rn, shape);
        return EXIT_FAILURE;
    }
    lmmp_mul_mersenne_dc_(state->low, rn, state->ones, na, state->ones, nb);
    lmmp_mul_mersenne_fft_(state->high, rn, state->ones, na, state->ones, nb);
    mersenne_oracle(state->ref, rn, state->ones, na, state->ones, nb, state->full);
    if (lmmp_cmp_(state->low, state->high, rn) != 0 || lmmp_cmp_(state->low, state->ref, rn) != 0) {
        fprintf(stderr, "mersenne all-ones mismatch at rn=%llu shape=%d\n", (unsigned long long)rn, shape);
        return EXIT_FAILURE;
    }

    path_context low_context = {.dst = state->low, .numa = state->numa, .numb = bp, .rn = rn, .na = na, .nb = nb};
    path_context high_context = {.dst = state->high, .numa = state->numa, .numb = bp, .rn = rn, .na = na, .nb = nb};
    const lmmp_tune_bench low_bench = {
        .bind = bind_default, .reset = reset_output, .call = call_dc, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_default, .reset = reset_output, .call = call_fft, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at rn=%llu shape=%d\n", (unsigned long long)rn, shape);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point rn=%llu shape=%d low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u "
                       "stable=%d\n",
                       (unsigned long long)rn, shape, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    int best = 0;
    for (int i = 1; i < state->cand_count; ++i)
        if (state->counts[i] != 0 &&
            state->scores[i] / (double)state->counts[i] < state->scores[best] / (double)state->counts[best])
            best = i;
    for (int i = 0; i < state->cand_count; ++i) {
        if (state->counts[i] != 0)
            lmmp_tune_verbosef(options, "candidate=%llu mean_us=%.6f points=%lu\n",
                               (unsigned long long)state->cands[i], state->scores[i] / (double)state->counts[i],
                               state->counts[i]);
    }
    lmmp_tune_verbosef(options, "summary balanced_stable=%u balanced_unstable=%u\n", state->stable_inputs,
                       state->unstable_inputs);
    lmmp_tune_progress_finish(progress);
    if (state->stable_inputs == 0) {
        const lmmp_tune_result_text result = {.available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_text(&result);
        return;
    }
    const double best_score = state->scores[best] / (double)state->counts[best];
    int flat_low = best, flat_high = best;
    while (flat_low > 0 && state->counts[flat_low - 1] != 0 &&
           state->scores[flat_low - 1] / (double)state->counts[flat_low - 1] <= best_score * 1.01)
        --flat_low;
    while (flat_high + 1 < state->cand_count && state->counts[flat_high + 1] != 0 &&
           state->scores[flat_high + 1] / (double)state->counts[flat_high + 1] <= best_score * 1.01)
        ++flat_high;
    char recommended[96], flat_range[96], canonical[96];
    snprintf(recommended, sizeof(recommended), "recommended  %llu", (unsigned long long)state->cands[best]);
    snprintf(flat_range, sizeof(flat_range), "flat range   %llu..%llu (average time <= best * 1.01)",
             (unsigned long long)state->cands[flat_low], (unsigned long long)state->cands[flat_high]);
    snprintf(canonical, sizeof(canonical), "recommended MUL_MERSENNE_FFT_THRESHOLD = %llu",
             (unsigned long long)state->cands[best]);
    const char* details[] = {recommended, flat_range};
    const lmmp_tune_result_text result = {.details = details,
                                          .detail_count = ARRAY_SIZE(details),
                                          .canonical = canonical,
                                          .available = true,
                                          .stable_points = state->stable_inputs,
                                          .total_points = (unsigned)state->grid_count};
    lmmp_tune_print_result_text(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (int gi = 0; gi < state->grid_count; ++gi) {
        const mp_size_t rn = state->grid[gi];
        for (int shape = 0; shape < 2; ++shape) {
            double low_us, high_us;
            bool stable;
            if (measure_shape_at(state, rn, shape, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (shape == 0 && !stable) {
                ++state->unstable_inputs;
                lmmp_tune_progress_step(progress, "rn=%llu shape=0 unstable", (unsigned long long)rn);
                continue;
            }
            if (shape == 0) {
                for (int ci = 0; ci < state->cand_count; ++ci) {
                    state->scores[ci] += rn >= state->cands[ci] ? high_us : low_us;
                    ++state->counts[ci];
                }
                ++state->stable_inputs;
            }
            lmmp_tune_progress_step(progress, "rn=%llu shape=%d", (unsigned long long)rn, shape);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "MUL_MERSENNE_FFT_THRESHOLD",
        .default_value = (double)MUL_MERSENNE_FFT_THRESHOLD,
        .current_value = (double)lmmp_tune_MUL_MERSENNE_FFT_THRESHOLD,
        .is_double = false,
    };
    lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mersenne_fft",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_mul_mersenne_ root dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "all FFT-feasible sizes in 128..2048",
        .inputs = "2 shapes x every fourth FFT-feasible rn",
        .total_points = 0,
    };
    static const char* const extra_info[] = {
        "recommend_basis=balanced_shape_only",
        "forced_root_equivalence=all; dc and FFT recursion use independent thresholds",
        "oracle=dc/FFT and full-product Mersenne fold, including all-ones inputs",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    state.spec = &spec;
    return lmmp_tune_main(argc, argv, &app, &state);
}
