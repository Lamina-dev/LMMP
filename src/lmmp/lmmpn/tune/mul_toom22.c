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
#include "tune/kernels.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: MUL_TOOM22_THRESHOLD.
Dispatch: balanced multiplication uses hard/basecase below the threshold and toom22
above it. The threshold is read again in recursive subproblems.
Forced paths: low calls the hard dispatcher directly; high calls the toom22 kernel.
Equivalence: reuse the direct pair time only when the forced root path and the
deployed subproblem path agree. Candidates that reroute a subproblem are measured
through the deployed toom22 entry with that candidate bound.
Scoring: mean time of the path selected by each candidate over the same stable inputs.
Oracle: hard, toom22, and bound-deployed calls must produce identical products.
*/
enum { MIN_N = 5, MAX_N = 48, CANDIDATE_MIN = 20, CANDIDATE_MAX = MAX_N + 4, POINT_COUNT = MAX_N - MIN_N + 1 };

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t n;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, numb, low, high;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_inputs;
    unsigned unstable_inputs;
    const lmmp_tune_run_spec* spec;
} tune_state;

typedef enum { ROW_STABLE, ROW_UNSTABLE, ROW_FAILED } row_status;

static void bind_path(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MUL_TOOM22_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, 2 * context->n);
}

static mp_limb_t call_hard(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_mul_hard_n_(context->dst, context->numa, context->numb, context->n);
    return context->dst[0] + context->dst[2 * context->n - 1];
}

static mp_limb_t call_toom22(void* opaque) {
    path_context* context = opaque;
    lmmp_mul_toom22_(context->dst, context->numa, context->n, context->numb, context->n);
    return context->dst[0] + context->dst[2 * context->n - 1];
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = 2 * input_stride + 4;
    state->storage = alloc_limbs(2 * input_stride + 2 * output_stride);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->numb = state->numa + input_stride;
    state->low = state->numb + input_stride;
    state->high = state->low + output_stride;
    state->saved_threshold = lmmp_tune_MUL_TOOM22_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MUL_TOOM22_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_pair_at(tune_state* state, mp_size_t n, const lmmp_tune_options* options, double* low_us,
                           double* high_us, bool* stable) {
    fill_random(state->numa, n, (mp_limb_t)(options->seed + 4 * n));
    fill_random(state->numb, n, (mp_limb_t)(options->seed + 4 * n + 1));

    path_context low_context = {
        .dst = state->low, .numa = state->numa, .numb = state->numb, .n = n, .threshold = state->saved_threshold};
    path_context high_context = {
        .dst = state->high, .numa = state->numa, .numb = state->numb, .n = n, .threshold = state->saved_threshold};
    lmmp_tune_mul_hard_n_(state->low, state->numa, state->numb, n);
    bind_path(&high_context);
    lmmp_mul_toom22_(state->high, state->numa, n, state->numb, n);
    if (lmmp_cmp_(state->low, state->high, 2 * n) != 0) {
        fprintf(stderr, "mul result mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_hard, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_path, .reset = reset_output, .call = call_toom22, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)n, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static bool candidate_row_is_complete(const bool* row_ready, mp_size_t n) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
        if (!row_ready[candidate]) {
            fprintf(stderr, "internal error: candidate %d was not measured at n=%llu\n", candidate,
                    (unsigned long long)n);
            return false;
        }
    }
    return true;
}

static row_status fill_candidate_row(tune_state* state, mp_size_t n, const lmmp_tune_options* options,
                                     double low_us, double high_us, double* row_us, bool* row_ready) {
    const mp_size_t sub_n = n - (n >> 1);
    const mp_size_t deploy_max = n < (mp_size_t)CANDIDATE_MAX ? n : (mp_size_t)CANDIDATE_MAX;
    mp_size_t deploy_lo, deploy_hi;
    if (sub_n < state->saved_threshold) {
        for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
            if ((mp_size_t)candidate > sub_n) {
                row_us[candidate] = n >= (mp_size_t)candidate ? high_us : low_us;
                row_ready[candidate] = true;
            }
        }
        deploy_lo = CANDIDATE_MIN;
        deploy_hi = sub_n < deploy_max ? sub_n : deploy_max;
    } else {
        for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
            if ((mp_size_t)candidate > n) {
                row_us[candidate] = low_us;
                row_ready[candidate] = true;
            } else if ((mp_size_t)candidate <= (n >> 1)) {
                row_us[candidate] = high_us;
                row_ready[candidate] = true;
            }
        }
        deploy_lo = (n >> 1) + 1;
        deploy_hi = deploy_max;
    }

    for (mp_size_t candidate = deploy_lo; candidate <= deploy_hi; ++candidate) {
        path_context deploy_context = {.dst = state->high, .numa = state->numa, .numb = state->numb, .n = n,
                                       .threshold = candidate};
        lmmp_tune_MUL_TOOM22_THRESHOLD = candidate;
        lmmp_mul_toom22_(state->high, state->numa, n, state->numb, n);
        lmmp_tune_MUL_TOOM22_THRESHOLD = state->saved_threshold;
        if (lmmp_cmp_(state->low, state->high, 2 * n) != 0) {
            fprintf(stderr, "mul deployed mismatch at n=%llu candidate=%llu\n", (unsigned long long)n,
                    (unsigned long long)candidate);
            return ROW_FAILED;
        }

        const lmmp_tune_bench deploy_bench = {
            .bind = bind_path, .reset = reset_output, .call = call_toom22, .context = &deploy_context};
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

static int commit_candidate_row(tune_state* state, mp_size_t n, const double* row_us, const bool* row_ready) {
    if (!candidate_row_is_complete(row_ready, n)) return EXIT_FAILURE;
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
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
    const lmmp_tune_result_1d recommendation =
        lmmp_tune_compute_result_1d("MUL_TOOM22_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN,
                                    CANDIDATE_MAX, (int)state->saved_threshold, state->stable_inputs,
                                    state->spec->total_points);
    lmmp_tune_print_result_1d(&recommendation);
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
        if (commit_candidate_row(state, n, row_us, row_ready) != EXIT_SUCCESS) return EXIT_FAILURE;
        ++state->stable_inputs;
        lmmp_tune_progress_step(progress, "n=%llu", (unsigned long long)n);
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "MUL_TOOM22_THRESHOLD",
        .default_value = (double)MUL_TOOM22_THRESHOLD,
        .current_value = (double)lmmp_tune_MUL_TOOM22_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mul_toom22",
        .binding_mode = "runtime-branch",
        .consumer = "balanced multiplication root dispatch; hard/basecase versus toom22",
        .params = &parameter,
        .param_count = 1,
        .candidates = "20..52 step 1",
        .inputs = "balanced n=5..48 step 1 (44 points)",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=reuse direct pair only when deployed subproblem paths agree",
        "oracle=hard, toom22, and bound-deployed products must match",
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
