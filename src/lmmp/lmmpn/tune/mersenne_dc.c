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
Tune target: MUL_MERSENNE_DC_THRESHOLD.
Dispatch: mrs_mul_core_ uses the direct Mersenne fold below the threshold and the
recursive dc path at or above it. The threshold is read at every recursion level
and also selects mersenne_next_size_ rounding tiers.
Forced paths: low binds T=rn+1 and high binds T=rn.
Equivalence: candidates above rn/2 reuse the high path; candidates at or below
rn/2 are measured deployed with that candidate bound.
Scoring: mean selected-path time; the recommendation uses the balanced shape.
Oracle: low and high paths match, and both match a full-product Mersenne fold.
*/
enum {
    MIN_N = 64,
    MAX_N = 2048,
    STEP_N = 32,
    CANDIDATE_MIN = 32,
    CANDIDATE_MAX = 2048,
    CANDIDATE_STEP = 8,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1,
    TOTAL_POINTS = 2 * POINT_COUNT
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t rn;
    mp_size_t na;
    mp_size_t nb;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, numb, low, high, ref;
    mp_ptr full;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_inputs;
    unsigned unstable_inputs;
    unsigned unstable_deployed;
    const lmmp_tune_run_spec* spec;
} tune_state;

typedef enum { ROW_STABLE, ROW_UNSTABLE, ROW_FAILED } row_status;

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MUL_MERSENNE_DC_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->rn);
}

static mp_limb_t call_dc(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_mersenne_dc_(context->dst, context->rn, context->numa, context->na, context->numb, context->nb);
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

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = MAX_N + 4;
    state->storage = alloc_limbs(2 * input_stride + 3 * output_stride);
    state->full = alloc_limbs(2 * MAX_N + 2);
    if (state->storage == NULL || state->full == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->numb = state->numa + input_stride;
    state->low = state->numb + input_stride;
    state->high = state->low + output_stride;
    state->ref = state->high + output_stride;
    state->saved_threshold = lmmp_tune_MUL_MERSENNE_DC_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MUL_MERSENNE_DC_THRESHOLD = state->saved_threshold;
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

    lmmp_tune_MUL_MERSENNE_DC_THRESHOLD = rn + 1;
    lmmp_mul_mersenne_dc_(state->low, rn, state->numa, na, bp, nb);
    lmmp_tune_MUL_MERSENNE_DC_THRESHOLD = rn;
    lmmp_mul_mersenne_dc_(state->high, rn, state->numa, na, bp, nb);
    lmmp_tune_MUL_MERSENNE_DC_THRESHOLD = state->saved_threshold;
    mersenne_oracle(state->ref, rn, state->numa, na, bp, nb, state->full);
    if (lmmp_cmp_(state->low, state->high, rn) != 0 || lmmp_cmp_(state->low, state->ref, rn) != 0) {
        fprintf(stderr, "mersenne dc result mismatch at rn=%llu shape=%d\n", (unsigned long long)rn, shape);
        return EXIT_FAILURE;
    }

    path_context low_context = {
        .dst = state->low, .numa = state->numa, .numb = bp, .rn = rn, .na = na, .nb = nb, .threshold = rn + 1};
    path_context high_context = {
        .dst = state->high, .numa = state->numa, .numb = bp, .rn = rn, .na = na, .nb = nb, .threshold = rn};
    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at rn=%llu shape=%d\n", (unsigned long long)rn, shape);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point rn=%llu shape=%d sub_n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)rn, shape, (unsigned long long)(rn >> 1), *low_us, low_mad, *high_us,
                       high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static row_status fill_candidate_row(tune_state* state,
                                     mp_size_t rn,
                                     mp_srcptr bp,
                                     mp_size_t na,
                                     mp_size_t nb,
                                     const lmmp_tune_options* options,
                                     double low_us,
                                     double high_us,
                                     double* row_us,
                                     bool* row_ready) {
    const mp_size_t sub_n = rn >> 1;
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if ((mp_size_t)candidate > sub_n) {
            row_us[candidate] = rn >= (mp_size_t)candidate ? high_us : low_us;
            row_ready[candidate] = true;
        }
    }
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST && (mp_size_t)candidate <= sub_n;
         candidate += CANDIDATE_STEP) {
        path_context context = {.dst = state->high, .numa = state->numa, .numb = bp, .rn = rn, .na = na,
                                .nb = nb, .threshold = candidate};
        const lmmp_tune_bench bench = {
            .bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &context};
        double deployed_us, deployed_mad;
        unsigned retries;
        if (!lmmp_tune_measure(&bench, options, &deployed_us, &deployed_mad, &retries)) {
            fprintf(stderr, "deployed measurement failed at rn=%llu T=%d\n", (unsigned long long)rn, candidate);
            return ROW_FAILED;
        }
        const bool stable = deployed_mad <= options->mad_limit;
        lmmp_tune_verbosef(options, "deployed rn=%llu T=%d us=%.6f mad=%.6f retries=%u stable=%d\n",
                           (unsigned long long)rn, candidate, deployed_us, deployed_mad, retries, stable);
        if (!stable) return ROW_UNSTABLE;
        row_us[candidate] = deployed_us;
        row_ready[candidate] = true;
    }
    return ROW_STABLE;
}

static int commit_row(tune_state* state, mp_size_t rn, const double* row_us, const bool* row_ready) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if (!row_ready[candidate]) {
            fprintf(stderr, "internal error: candidate %d was not measured at rn=%llu\n", candidate,
                    (unsigned long long)rn);
            return EXIT_FAILURE;
        }
        state->scores[candidate] += row_us[candidate];
        ++state->counts[candidate];
    }
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if (state->counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               state->scores[candidate] / (double)state->counts[candidate], state->counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary balanced_stable=%u balanced_unstable=%u unstable_deployed=%u\n",
                       state->stable_inputs, state->unstable_inputs, state->unstable_deployed);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        "MUL_MERSENNE_DC_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_LAST, CANDIDATE_STEP,
        (int)state->saved_threshold, state->stable_inputs, POINT_COUNT);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t rn = MIN_N; rn <= MAX_N; rn += STEP_N) {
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
                mp_srcptr bp = state->numa;
                double row_us[CANDIDATE_MAX + 1] = {0};
                bool row_ready[CANDIDATE_MAX + 1] = {false};
                const row_status status = fill_candidate_row(state, rn, bp, rn, rn, options, low_us, high_us, row_us,
                                                             row_ready);
                if (status == ROW_FAILED) return EXIT_FAILURE;
                if (status == ROW_UNSTABLE) {
                    ++state->unstable_deployed;
                    lmmp_tune_progress_step(progress, "rn=%llu shape=0 unstable", (unsigned long long)rn);
                    continue;
                }
                if (commit_row(state, rn, row_us, row_ready) != EXIT_SUCCESS) return EXIT_FAILURE;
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
        .name = "MUL_MERSENNE_DC_THRESHOLD",
        .default_value = (double)MUL_MERSENNE_DC_THRESHOLD,
        .current_value = (double)lmmp_tune_MUL_MERSENNE_DC_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mersenne_dc",
        .binding_mode = "runtime-branch",
        .consumer = "Mersenne multiplication recursive gate and next-size tiers",
        .params = &parameter,
        .param_count = 1,
        .candidates = "32..2048 step 8",
        .inputs = "2 shapes x even rn=64..2048 step 32",
        .total_points = TOTAL_POINTS,
        .limitation = "Both paths use the same fixed rn, so the recommendation omits limb-size rounding by "
                      "lmmp_mersenne_next_size_ and covers only the fixed-size comparison.",
    };
    static const char* const extra_info[] = {
        "recommend_basis=balanced_shape_only",
        "equivalence=candidates at or below rn/2 are measured deployed",
        "oracle=forced paths match and match a full-product Mersenne fold",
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
