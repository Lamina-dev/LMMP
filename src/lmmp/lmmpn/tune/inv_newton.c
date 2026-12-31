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
Tune target: INV_NEWTON_THRESHOLD.
Dispatch: inverse approximation uses the basecase below the threshold and the
Newton ladder at or above it. The threshold controls both root dispatch and the
number of Newton steps.
Forced paths: low calls lmmp_inv_basecase_; high calls lmmp_invappr_newton_ with
T=n, which leaves one Newton step.
Equivalence: candidates above (n>>1)+1 reuse the high path; candidates at or
below that size are measured deployed with the candidate bound.
Scoring: mean selected-path time over the sparse candidate grid.
Oracle: basecase and Newton values differ by at most one, and both satisfy the
inverse identity.
*/
enum {
    MIN_N = 5,
    MAX_N = 128,
    STEP_N = 1,
    CANDIDATE_MIN = 5,
    CANDIDATE_MAX = 128,
    CANDIDATE_STEP = 2,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    POINT_COUNT = MAX_N - MIN_N + 1
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, low, high, ref, scratch;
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
    lmmp_tune_INV_NEWTON_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->na);
}

static mp_limb_t call_basecase(void* opaque) {
    path_context* context = opaque;
    lmmp_inv_basecase_(context->dst, context->numa, context->na);
    return context->dst[0] ^ context->dst[context->na - 1];
}

static mp_limb_t call_newton(void* opaque) {
    path_context* context = opaque;
    lmmp_invappr_newton_(context->dst, context->numa, context->na);
    return context->dst[0] ^ context->dst[context->na - 1];
}

static int close_pm1(mp_srcptr x, mp_srcptr y, mp_size_t n) {
    const int c = lmmp_cmp_(x, y, n);
    if (c == 0) return 1;
    mp_srcptr lo = c > 0 ? y : x;
    mp_srcptr hi = c > 0 ? x : y;
    mp_size_t i = 0;
    while (i < n && lo[i] == LIMB_MAX) ++i;
    if (i == n || lo[i] + 1 != hi[i]) return 0;
    for (mp_size_t j = i + 1; j < n; ++j)
        if (lo[j] != hi[j]) return 0;
    for (mp_size_t j = 0; j < i; ++j)
        if (hi[j] != 0) return 0;
    return 1;
}

static int check_identity(mp_srcptr numa, mp_size_t na, mp_srcptr in, mp_ptr scratch) {
    lmmp_mul_(scratch, numa, na, in, na);
    lmmp_add_n_(scratch + na, scratch + na, numa, na);
    if (lmmp_add_1_(scratch, scratch, 2 * na, 1) != 0) return 0;
    lmmp_sub_1_(scratch, scratch, 2 * na, 1);
    mp_ptr N = scratch + 2 * na;
    for (mp_size_t i = 0; i < 2 * na; ++i) N[i] = LIMB_MAX;
    N[2 * na] = 0;
    mp_ptr q = scratch + 4 * na + 2;
    mp_ptr r = scratch + 5 * na + 3;
    lmmp_div_(q, r, N, 2 * na + 1, numa, na);
    if (q[na] != 1 && q[na] != 2) return 0;
    const int c = lmmp_cmp_(in, q, na);
    if (c == 0) return 1;
    if (c > 0) return 0;
    mp_size_t i = 0;
    while (i < na && q[i] == 0) ++i;
    if (i == na || q[i] - 1 != in[i]) return 0;
    for (mp_size_t j = i + 1; j < na; ++j)
        if (q[j] != in[j]) return 0;
    for (mp_size_t j = 0; j < i; ++j)
        if (in[j] != LIMB_MAX) return 0;
    return 1;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t stride = MAX_N + 4;
    state->storage = alloc_limbs(4 * stride + 6 * MAX_N + 16);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->low = state->numa + stride;
    state->high = state->low + stride;
    state->ref = state->high + stride;
    state->scratch = state->ref + stride;
    state->saved_threshold = lmmp_tune_INV_NEWTON_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_INV_NEWTON_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_pair_at(tune_state* state, mp_size_t n, const lmmp_tune_options* options, double* low_us,
                           double* high_us, bool* stable) {
    fill_random(state->numa, n, (mp_limb_t)(options->seed + 4 * n));
    lmmp_inv_basecase_(state->ref, state->numa, n);
    lmmp_inv_basecase_(state->low, state->numa, n);
    lmmp_tune_INV_NEWTON_THRESHOLD = n;
    lmmp_invappr_newton_(state->high, state->numa, n);
    lmmp_tune_INV_NEWTON_THRESHOLD = state->saved_threshold;
    if (!close_pm1(state->low, state->high, n) || !check_identity(state->numa, n, state->ref, state->scratch) ||
        !check_identity(state->numa, n, state->high, state->scratch)) {
        fprintf(stderr, "inv result/identity mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    path_context low_context = {.dst = state->low, .numa = state->numa, .na = n, .threshold = state->saved_threshold};
    path_context high_context = {.dst = state->high, .numa = state->numa, .na = n, .threshold = n};
    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_basecase, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_newton, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point n=%llu sub_n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u "
                       "stable=%d\n",
                       (unsigned long long)n, (unsigned long long)((n >> 1) + 1), *low_us, low_mad, *high_us, high_mad,
                       retries, *stable);
    return EXIT_SUCCESS;
}

static row_status fill_candidate_row(tune_state* state,
                                     mp_size_t n,
                                     const lmmp_tune_options* options,
                                     double low_us,
                                     double high_us,
                                     double* row_us,
                                     bool* row_ready) {
    const mp_size_t sub_n = (n >> 1) + 1;
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if ((mp_size_t)candidate > sub_n) {
            row_us[candidate] = n >= (mp_size_t)candidate ? high_us : low_us;
            row_ready[candidate] = true;
        }
    }
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST && (mp_size_t)candidate <= sub_n;
         candidate += CANDIDATE_STEP) {
        path_context context = {.dst = state->high, .numa = state->numa, .na = n, .threshold = candidate};
        const lmmp_tune_bench bench = {
            .bind = bind_threshold, .reset = reset_output, .call = call_newton, .context = &context};
        double deployed_us, deployed_mad;
        unsigned retries;
        if (!lmmp_tune_measure(&bench, options, &deployed_us, &deployed_mad, &retries)) {
            fprintf(stderr, "deployed measurement failed at n=%llu T=%d\n", (unsigned long long)n, candidate);
            return ROW_FAILED;
        }
        const bool stable = deployed_mad <= options->mad_limit;
        lmmp_tune_verbosef(options, "deployed n=%llu T=%d us=%.6f mad=%.6f retries=%u stable=%d\n",
                           (unsigned long long)n, candidate, deployed_us, deployed_mad, retries, stable);
        if (!stable) return ROW_UNSTABLE;
        row_us[candidate] = deployed_us;
        row_ready[candidate] = true;
    }
    return ROW_STABLE;
}

static int commit_row(tune_state* state, mp_size_t n, const double* row_us, const bool* row_ready) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if (!row_ready[candidate]) {
            fprintf(stderr, "internal error: candidate %d was not measured at n=%llu\n", candidate,
                    (unsigned long long)n);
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
        "INV_NEWTON_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_LAST, CANDIDATE_STEP,
        (int)state->saved_threshold, state->stable_inputs, state->spec->total_points);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t n = MIN_N; n <= MAX_N; n += STEP_N) {
        double low_us, high_us;
        bool stable;
        if (measure_pair_at(state, n, options, &low_us, &high_us, &stable) != EXIT_SUCCESS) return EXIT_FAILURE;
        if (!stable) {
            ++state->unstable_inputs;
            lmmp_tune_progress_step(progress, "n=%llu unstable", (unsigned long long)n);
            continue;
        }
        double row_us[CANDIDATE_MAX + 1] = {0};
        bool row_ready[CANDIDATE_MAX + 1] = {false};
        const row_status status = fill_candidate_row(state, n, options, low_us, high_us, row_us, row_ready);
        if (status == ROW_FAILED) return EXIT_FAILURE;
        if (status == ROW_UNSTABLE) {
            ++state->unstable_deployed;
            lmmp_tune_progress_step(progress, "n=%llu unstable", (unsigned long long)n);
            continue;
        }
        if (commit_row(state, n, row_us, row_ready) != EXIT_SUCCESS) return EXIT_FAILURE;
        ++state->stable_inputs;
        lmmp_tune_progress_step(progress, "n=%llu", (unsigned long long)n);
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {.name = "INV_NEWTON_THRESHOLD",
         .default_value = (double)INV_NEWTON_THRESHOLD,
         .current_value = (double)lmmp_tune_INV_NEWTON_THRESHOLD},
        {.name = "MULMID_MODM_THRESHOLD",
         .default_value = (double)MULMID_MODM_THRESHOLD,
         .current_value = (double)lmmp_tune_MULMID_MODM_THRESHOLD,
         .fixed = true},
        {.name = "DIV_DIVIDE_THRESHOLD",
         .default_value = (double)DIV_DIVIDE_THRESHOLD,
         .current_value = (double)lmmp_tune_DIV_DIVIDE_THRESHOLD,
         .fixed = true},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_inv_newton",
        .binding_mode = "runtime-branch",
        .consumer = "inverse approximation root dispatch and Newton ladder depth",
        .params = parameters,
        .param_count = ARRAY_SIZE(parameters),
        .candidates = "5..127 step 2",
        .inputs = "n=5..128 step 1",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "equivalence=candidates at or below (n>>1)+1 are measured deployed",
        "oracle=basecase/Newton differ by at most one and satisfy the inverse identity",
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
