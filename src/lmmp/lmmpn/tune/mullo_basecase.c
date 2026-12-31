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
Tune target: MULLO_BASECASE_THRESHOLD.
Dispatch: lmmp_mullo_dc_ uses the basecase kernel below the threshold and dc at
or above it. The same threshold is read again in recursive subproblems.
Forced paths: low calls lmmp_mullo_basecase_; high binds the threshold to n and
calls lmmp_mullo_dc_.
Equivalence: a candidate reuses the high measurement only when its deployed
subproblem does not cross the threshold. Candidates at or below the root
subproblem size are measured through lmmp_mullo_dc_ with that candidate bound.
Scoring: mean selected-path time over the same stable inputs.
Oracle: basecase, bound dc, and the deployed path must agree on every measured
low half.
*/
enum { MIN_N = 8, MAX_N = 128, CANDIDATE_MIN = 8, CANDIDATE_MAX = 128, POINT_COUNT = MAX_N - MIN_N + 1 };

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_ptr tp;
    mp_size_t n;
    mp_size_t threshold;
    mp_size_t force;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, numb, low, high, tp;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_inputs;
    unsigned unstable_inputs;
    const lmmp_tune_run_spec* spec;
} tune_state;

typedef enum { ROW_STABLE, ROW_UNSTABLE, ROW_FAILED } row_status;

/* Root subproblem size used by lmmp_mullo_dc_. It only describes the equivalence
   window; it does not participate in timing. */
static mp_size_t subproblem_n(mp_size_t n) {
    mp_size_t m;
    if (n < MUL_TOOM33_THRESHOLD)
        m = 25 * n / 36;
    else if (n < MUL_TOOM44_THRESHOLD)
        m = 31 * n / 40;
    else if (n < MUL_TOOM6H_THRESHOLD)
        m = 32 * n / 39;
    else if (n < MUL_TOOM8H_THRESHOLD)
        m = 27 * n / 31;
    else
        m = 9 * n / 10;
    return n - m;
}

static void bind_default(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MULLO_BASECASE_THRESHOLD = context->threshold;
}

static void bind_force_dc(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MULLO_BASECASE_THRESHOLD = context->n;
}

static void bind_candidate(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MULLO_BASECASE_THRESHOLD = context->force;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->n);
}

static mp_limb_t call_basecase(void* opaque) {
    path_context* context = opaque;
    lmmp_mullo_basecase_(context->dst, context->numa, context->numb, context->n);
    return context->dst[0] + context->dst[context->n - 1];
}

static mp_limb_t call_dc(void* opaque) {
    path_context* context = opaque;
    lmmp_mullo_dc_(context->dst, context->numa, context->numb, context->tp, context->n);
    return context->dst[0] + context->dst[context->n - 1];
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = input_stride;
    const mp_size_t tp_stride = 2 * input_stride + 4;
    state->storage = alloc_limbs(2 * input_stride + 2 * output_stride + tp_stride);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->numb = state->numa + input_stride;
    state->low = state->numb + input_stride;
    state->high = state->low + output_stride;
    state->tp = state->high + output_stride;
    state->saved_threshold = lmmp_tune_MULLO_BASECASE_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MULLO_BASECASE_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_pair_at(tune_state* state, mp_size_t n, const lmmp_tune_options* options, double* low_us,
                           double* high_us, bool* stable) {
    fill_random(state->numa, n, (mp_limb_t)(options->seed + 4 * n));
    fill_random(state->numb, n, (mp_limb_t)(options->seed + 4 * n + 1));
    path_context low_context = {.dst = state->low, .numa = state->numa, .numb = state->numb, .tp = state->tp,
                                .n = n, .threshold = state->saved_threshold};
    path_context high_context = {.dst = state->high, .numa = state->numa, .numb = state->numb, .tp = state->tp,
                                 .n = n, .threshold = state->saved_threshold};
    lmmp_mullo_basecase_(state->low, state->numa, state->numb, n);
    lmmp_tune_MULLO_BASECASE_THRESHOLD = n;
    lmmp_mullo_dc_(state->high, state->numa, state->numb, state->tp, n);
    lmmp_tune_MULLO_BASECASE_THRESHOLD = state->saved_threshold;
    if (lmmp_cmp_(state->low, state->high, n) != 0) {
        fprintf(stderr, "mullo result mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_default, .reset = reset_output, .call = call_basecase, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_force_dc, .reset = reset_output, .call = call_dc, .context = &high_context};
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
                       (unsigned long long)n, (unsigned long long)subproblem_n(n), *low_us, low_mad, *high_us,
                       high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static row_status fill_candidate_row(tune_state* state,
                                     mp_size_t n,
                                     const lmmp_tune_options* options,
                                     double low_us,
                                     double high_us,
                                     double* row_us,
                                     bool* row_ready) {
    const mp_size_t sub_n = subproblem_n(n);
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
        if ((mp_size_t)candidate > n) {
            row_us[candidate] = low_us;
            row_ready[candidate] = true;
        } else if ((mp_size_t)candidate > sub_n) {
            row_us[candidate] = high_us;
            row_ready[candidate] = true;
        }
    }

    const mp_size_t last = n < (mp_size_t)CANDIDATE_MAX ? n : (mp_size_t)CANDIDATE_MAX;
    const mp_size_t deploy_last = sub_n < last ? sub_n : last;
    for (mp_size_t candidate = CANDIDATE_MIN; candidate <= deploy_last; ++candidate) {
        path_context deploy_context = {.dst = state->high, .numa = state->numa, .numb = state->numb,
                                       .tp = state->tp, .n = n, .force = candidate};
        lmmp_tune_MULLO_BASECASE_THRESHOLD = candidate;
        lmmp_mullo_dc_(state->high, state->numa, state->numb, state->tp, n);
        lmmp_tune_MULLO_BASECASE_THRESHOLD = state->saved_threshold;
        if (lmmp_cmp_(state->low, state->high, n) != 0) {
            fprintf(stderr, "mullo deployed mismatch at n=%llu candidate=%llu\n", (unsigned long long)n,
                    (unsigned long long)candidate);
            return ROW_FAILED;
        }
        const lmmp_tune_bench deploy_bench = {
            .bind = bind_candidate, .reset = reset_output, .call = call_dc, .context = &deploy_context};
        double deployed_us, deployed_mad;
        unsigned retries;
        if (!lmmp_tune_measure(&deploy_bench, options, &deployed_us, &deployed_mad, &retries)) {
            fprintf(stderr, "deployed measurement failed at n=%llu candidate=%llu\n", (unsigned long long)n,
                    (unsigned long long)candidate);
            return ROW_FAILED;
        }
        const bool stable = deployed_mad <= options->mad_limit;
        lmmp_tune_verbosef(options, "deployed n=%llu candidate=%llu us=%.6f mad=%.6f retries=%u stable=%d\n",
                           (unsigned long long)n, (unsigned long long)candidate, deployed_us, deployed_mad, retries,
                           stable);
        if (!stable) return ROW_UNSTABLE;
        row_us[candidate] = deployed_us;
        row_ready[candidate] = true;
    }
    return ROW_STABLE;
}

static int commit_row(tune_state* state, mp_size_t n, const double* row_us, const bool* row_ready) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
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
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
        if (state->counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               state->scores[candidate] / (double)state->counts[candidate], state->counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable_inputs=%u unstable_inputs=%u\n", state->stable_inputs,
                       state->unstable_inputs);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d(
        "MULLO_BASECASE_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_MAX,
        (int)state->saved_threshold, state->stable_inputs, state->spec->total_points);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t n = MIN_N; n <= MAX_N; ++n) {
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
            ++state->unstable_inputs;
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
    const lmmp_tune_param_value parameter = {
        .name = "MULLO_BASECASE_THRESHOLD",
        .default_value = (double)MULLO_BASECASE_THRESHOLD,
        .current_value = (double)lmmp_tune_MULLO_BASECASE_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mullo_basecase",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_mullo_dc_ recursion gate",
        .params = &parameter,
        .param_count = 1,
        .candidates = "8..128 step 1",
        .inputs = "balanced n=8..128 step 1",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=candidates at or below the root subproblem size are measured with their threshold",
        "oracle=basecase, bound dc, and deployed paths must match",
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
