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
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: DIV_DIVIDE_THRESHOLD.
Dispatch: division uses the basecase below the threshold and divide-and-conquer
at or above it. The threshold is read at the root and by the hi/lo subproblems.
Forced paths: low calls lmmp_div_basecase_; high calls lmmp_div_divide_ with the
threshold bound to the divisor length.
Equivalence: the high call represents candidates above ceil(n/2). Candidates at
or below the root subproblem size are measured through lmmp_div_s_ with that
candidate bound.
Scoring: mean selected-path time over the same stable inputs using the sparse
candidate step.
Oracle: quotient and remainder paths must match, and q*d+r must reconstruct the
dividend.
*/
enum {
    MIN_N = 6,
    MAX_N = 256,
    STEP_N = 2,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N,
    CANDIDATE_STEP = 4,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_ptr dstq;
    mp_ptr numa;
    mp_ptr cursor;
    mp_srcptr numa_orig;
    mp_srcptr numb;
    mp_size_t na;
    mp_size_t nb;
    mp_limb_t inv21;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa_orig, numb, numa_low, q_low, numa_high, q_high;
    mp_ptr qfull, anchor;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    mp_limb_t inv21;
    unsigned stable_inputs;
    unsigned unstable_inputs;
    unsigned unstable_deployed;
    const lmmp_tune_run_spec* spec;
} tune_state;

typedef enum { ROW_STABLE, ROW_UNSTABLE, ROW_FAILED } row_status;

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_DIV_DIVIDE_THRESHOLD = context->threshold;
}

static void reset_batch(void* opaque, mp_size_t count) {
    path_context* context = opaque;
    for (mp_size_t i = 0; i < count; ++i) lmmp_copy(context->numa + i * context->na, context->numa_orig, context->na);
    context->cursor = context->numa;
}

static mp_ptr take_dividend(path_context* context) {
    mp_ptr numa = context->cursor;
    context->cursor += context->na;
    return numa;
}

static mp_limb_t call_basecase(void* opaque) {
    path_context* context = opaque;
    mp_ptr numa = take_dividend(context);
    const mp_limb_t qh = lmmp_div_basecase_(context->dstq, numa, context->na, context->numb, context->nb, context->inv21);
    return qh ^ context->dstq[0] ^ numa[0];
}

static mp_limb_t call_divide(void* opaque) {
    path_context* context = opaque;
    mp_ptr numa = take_dividend(context);
    const mp_limb_t qh = lmmp_div_divide_(context->dstq, numa, context->na, context->numb, context->nb, context->inv21);
    return qh ^ context->dstq[0] ^ numa[0];
}

static mp_limb_t call_deployed(void* opaque) {
    path_context* context = opaque;
    mp_ptr numa = take_dividend(context);
    const mp_limb_t qh = lmmp_div_s_(context->dstq, numa, context->na, context->numb, context->nb);
    return qh ^ context->dstq[0] ^ numa[0];
}

static int check_pair(path_context* low, path_context* high) {
    const mp_limb_t qh_low = lmmp_div_basecase_(low->dstq, low->numa, low->na, low->numb, low->nb, low->inv21);
    const mp_size_t saved = lmmp_tune_DIV_DIVIDE_THRESHOLD;
    lmmp_tune_DIV_DIVIDE_THRESHOLD = high->nb;
    const mp_limb_t qh_high = lmmp_div_divide_(high->dstq, high->numa, high->na, high->numb, high->nb, high->inv21);
    lmmp_tune_DIV_DIVIDE_THRESHOLD = saved;
    return qh_low == qh_high && lmmp_cmp_(low->dstq, high->dstq, low->na - low->nb) == 0 &&
           lmmp_cmp_(low->numa, high->numa, low->nb) == 0;
}

static int check_anchor(mp_srcptr numa_orig, mp_size_t na, mp_srcptr numb, mp_size_t nb, mp_limb_t qh,
                        mp_srcptr q, mp_srcptr r, mp_ptr qfull, mp_ptr scratch) {
    const mp_size_t nq = na - nb;
    lmmp_copy(qfull, q, nq);
    qfull[nq] = qh;
    lmmp_mul_(scratch, qfull, nq + 1, numb, nb);
    lmmp_copy(qfull + nq + 1, r, nb);
    lmmp_zero(qfull + nq + 1 + nb, na - nb);
    lmmp_add_n_(scratch, scratch, qfull + nq + 1, na);
    return lmmp_cmp_(scratch, numa_orig, na) == 0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = 2 * MAX_N + 4;
    const mp_size_t pool_stride = LMMP_TUNE_BATCH_COPIES * 2 * MAX_N;
    state->storage = alloc_limbs(4 * input_stride + 2 * pool_stride);
    state->qfull = alloc_limbs(3 * MAX_N + 8);
    state->anchor = alloc_limbs(2 * MAX_N + 8);
    if (state->storage == NULL || state->qfull == NULL || state->anchor == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa_orig = state->storage;
    state->numb = state->numa_orig + input_stride;
    state->numa_low = state->numb + input_stride;
    state->q_low = state->numa_low + pool_stride;
    state->numa_high = state->q_low + input_stride;
    state->q_high = state->numa_high + pool_stride;
    state->saved_threshold = lmmp_tune_DIV_DIVIDE_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_DIV_DIVIDE_THRESHOLD = state->saved_threshold;
    if (state->anchor != NULL) lmmp_free(state->anchor);
    if (state->qfull != NULL) lmmp_free(state->qfull);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_pair_at(tune_state* state, mp_size_t nb, const lmmp_tune_options* options, double* low_us,
                           double* high_us, bool* stable) {
    const mp_size_t na = 2 * nb;
    fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 4 * nb));
    fill_random(state->numb, nb, (mp_limb_t)(options->seed + 4 * nb + 1));
    state->inv21 = lmmp_inv_2_1_(state->numb[nb - 1], state->numb[nb - 2]);
    path_context low_context = {.dstq = state->q_low, .numa = state->numa_low, .cursor = state->numa_low,
                                .numa_orig = state->numa_orig, .numb = state->numb, .na = na, .nb = nb,
                                .inv21 = state->inv21, .threshold = state->saved_threshold};
    path_context high_context = {.dstq = state->q_high, .numa = state->numa_high, .cursor = state->numa_high,
                                 .numa_orig = state->numa_orig, .numb = state->numb, .na = na, .nb = nb,
                                 .inv21 = state->inv21, .threshold = nb};
    lmmp_copy(state->numa_low, state->numa_orig, na);
    lmmp_copy(state->numa_high, state->numa_orig, na);
    if (!check_pair(&low_context, &high_context)) {
        fprintf(stderr, "div result mismatch at nb=%llu\n", (unsigned long long)nb);
        return EXIT_FAILURE;
    }
    lmmp_copy(state->numa_low, state->numa_orig, na);
    const mp_limb_t qh = lmmp_div_basecase_(state->q_low, state->numa_low, na, state->numb, nb, state->inv21);
    if (!check_anchor(state->numa_orig, na, state->numb, nb, qh, state->q_low, state->numa_low, state->qfull,
                      state->anchor)) {
        fprintf(stderr, "div anchor mismatch at nb=%llu\n", (unsigned long long)nb);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset_batch = reset_batch, .call = call_basecase, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset_batch = reset_batch, .call = call_divide, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at nb=%llu\n", (unsigned long long)nb);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point nb=%llu na=%llu sub_n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)nb, (unsigned long long)na, (unsigned long long)((nb + 1) / 2), *low_us,
                       low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static row_status fill_candidate_row(tune_state* state,
                                     mp_size_t nb,
                                     const lmmp_tune_options* options,
                                     double low_us,
                                     double high_us,
                                     double* row_us,
                                     bool* row_ready) {
    const mp_size_t na = 2 * nb;
    const mp_size_t sub_n = (nb + 1) / 2;
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if ((mp_size_t)candidate > sub_n) {
            row_us[candidate] = nb >= (mp_size_t)candidate ? high_us : low_us;
            row_ready[candidate] = true;
        }
    }
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST && (mp_size_t)candidate <= sub_n;
         candidate += CANDIDATE_STEP) {
        path_context context = {.dstq = state->q_high, .numa = state->numa_high, .cursor = state->numa_high,
                                .numa_orig = state->numa_orig, .numb = state->numb, .na = na, .nb = nb,
                                .inv21 = state->inv21, .threshold = candidate};
        const lmmp_tune_bench bench = {
            .bind = bind_threshold, .reset_batch = reset_batch, .call = call_deployed, .context = &context};
        double deployed_us, deployed_mad;
        unsigned retries;
        if (!lmmp_tune_measure(&bench, options, &deployed_us, &deployed_mad, &retries)) {
            fprintf(stderr, "deployed measurement failed at nb=%llu T=%d\n", (unsigned long long)nb, candidate);
            return ROW_FAILED;
        }
        const bool stable = deployed_mad <= options->mad_limit;
        lmmp_tune_verbosef(options, "deployed nb=%llu T=%d us=%.6f mad=%.6f retries=%u stable=%d\n",
                           (unsigned long long)nb, candidate, deployed_us, deployed_mad, retries, stable);
        if (!stable) return ROW_UNSTABLE;
        row_us[candidate] = deployed_us;
        row_ready[candidate] = true;
    }
    return ROW_STABLE;
}

static int commit_row(tune_state* state, mp_size_t nb, const double* row_us, const bool* row_ready) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if (!row_ready[candidate]) {
            fprintf(stderr, "internal error: candidate %d was not measured at nb=%llu\n", candidate,
                    (unsigned long long)nb);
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
    lmmp_tune_verbosef(options, "summary stable_inputs=%u unstable_inputs=%u unstable_deployed=%u\n",
                       state->stable_inputs, state->unstable_inputs, state->unstable_deployed);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        "DIV_DIVIDE_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_LAST, CANDIDATE_STEP,
        (int)state->saved_threshold, state->stable_inputs, state->spec->total_points);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t nb = MIN_N; nb <= MAX_N; nb += STEP_N) {
        double low_us, high_us;
        bool stable;
        if (measure_pair_at(state, nb, options, &low_us, &high_us, &stable) != EXIT_SUCCESS) return EXIT_FAILURE;
        if (!stable) {
            ++state->unstable_inputs;
            lmmp_tune_progress_step(progress, "nb=%llu unstable", (unsigned long long)nb);
            continue;
        }
        double row_us[CANDIDATE_MAX + 1] = {0};
        bool row_ready[CANDIDATE_MAX + 1] = {false};
        const row_status status = fill_candidate_row(state, nb, options, low_us, high_us, row_us, row_ready);
        if (status == ROW_FAILED) return EXIT_FAILURE;
        if (status == ROW_UNSTABLE) {
            ++state->unstable_deployed;
            lmmp_tune_progress_step(progress, "nb=%llu unstable", (unsigned long long)nb);
            continue;
        }
        if (commit_row(state, nb, row_us, row_ready) != EXIT_SUCCESS) return EXIT_FAILURE;
        ++state->stable_inputs;
        lmmp_tune_progress_step(progress, "nb=%llu", (unsigned long long)nb);
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "DIV_DIVIDE_THRESHOLD",
        .default_value = (double)DIV_DIVIDE_THRESHOLD,
        .current_value = (double)lmmp_tune_DIV_DIVIDE_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_div_divide",
        .binding_mode = "runtime-branch",
        .consumer = "division root dispatch and divide_n_ hi/lo recursion",
        .params = &parameter,
        .param_count = 1,
        .candidates = "6..254 step 4",
        .inputs = "na=2*nb, nb=6..256 step 2",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "equivalence=candidates at or below ceil(nb/2) are measured deployed",
        "oracle=quotients/remainders match and q*d+r reconstructs the dividend",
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
