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
Tune target: FROM_STR_DIVIDE_THRESHOLD.
Dispatch: decimal-to-limb conversion uses the basecase below the threshold and
the divide-and-conquer ladder at or above it. The threshold gates every
recursive node through the estimated result-limb count.
Forced paths: low calls lmmp_from_str_basecase_; high binds T=n and calls
lmmp_from_str_divide_.
Equivalence: the high call covers the root and the same-length power descent.
Candidates at or below the larger child estimate are measured deployed with
that candidate bound.
Scoring: mean selected-path time over the same stable decimal lengths.
Oracle: basecase and divide results must match, and a decimal round trip must
reproduce the source string.
*/
enum {
    MIN_N = 8,
    MAX_N = 256,
    STEP_N = 4,
    CANDIDATE_MIN = 8,
    CANDIDATE_MAX = 256,
    CANDIDATE_STEP = 4,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_ptr out;
    mp_ptr scratch;
    mp_basepow_t* upows;
    int ctop;
    const mp_byte_t* src;
    mp_size_t len;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_byte_t* src;
    char* rt;
    mp_size_t max_len;
    mp_basepow_t upows[LIMB_BITS];
    int ctop;
    mp_size_t len;
    mp_ptr low_out, high_out, high_scratch;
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
    lmmp_tune_FROM_STR_DIVIDE_THRESHOLD = context->threshold;
}

static void reset_outputs(void* opaque) {
    path_context* context = opaque;
    context->out[0] = 0;
}

static mp_limb_t call_basecase(void* opaque) {
    path_context* context = opaque;
    const mp_size_t limbs = lmmp_from_str_basecase_(context->out, context->src, context->len, DEC_BASE, '0');
    return (mp_limb_t)limbs ^ context->out[0] ^ context->out[limbs - 1];
}

static mp_limb_t call_divide(void* opaque) {
    path_context* context = opaque;
    const mp_size_t limbs = lmmp_from_str_divide_(context->out, context->src, context->len,
                                                  context->upows + context->ctop, context->scratch, '0');
    return (mp_limb_t)limbs ^ context->out[0] ^ context->out[limbs - 1];
}

static int check_pair(path_context* low, path_context* high) {
    const mp_size_t saved = lmmp_tune_FROM_STR_DIVIDE_THRESHOLD;
    const mp_size_t low_n = lmmp_from_str_basecase_(low->out, low->src, low->len, DEC_BASE, '0');
    lmmp_tune_FROM_STR_DIVIDE_THRESHOLD = high->threshold;
    const mp_size_t high_n = lmmp_from_str_divide_(high->out, high->src, high->len, high->upows + high->ctop,
                                                   high->scratch, '0');
    lmmp_tune_FROM_STR_DIVIDE_THRESHOLD = saved;
    return low_n == high_n && lmmp_cmp_(low->out, high->out, low_n) == 0;
}

static int check_roundtrip(const mp_byte_t* src, mp_size_t len, mp_srcptr limbs, mp_size_t limbs_n, char* rt) {
    if (lmmp_to_decimal_(rt, limbs, limbs_n) != len) return 0;
    for (mp_size_t i = 0; i < len; ++i)
        if (rt[i] != (char)src[i]) return 0;
    return 1;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    mp_size_t max_len = 0;
    while (lmmp_from_str_len_(0, max_len, DEC_BASE) <= MAX_N) ++max_len;
    state->max_len = max_len + 2;
    const mp_size_t pow_region = 4 * MAX_N + 64;
    state->storage = alloc_limbs(pow_region + 4 * (MAX_N + 4));
    state->src = lmmp_alloc(state->max_len);
    state->rt = lmmp_alloc(state->max_len + 2);
    if (state->storage == NULL || state->src == NULL || state->rt == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->saved_threshold = lmmp_tune_FROM_STR_DIVIDE_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_FROM_STR_DIVIDE_THRESHOLD = state->saved_threshold;
    if (state->rt != NULL) lmmp_free(state->rt);
    if (state->src != NULL) lmmp_free(state->src);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int prepare_point_inputs(tune_state* state, mp_size_t n, const lmmp_tune_options* options, mp_size_t* sub_n) {
    mp_size_t len_probe = 1;
    while (lmmp_from_str_len_(0, len_probe, DEC_BASE) < n) ++len_probe;
    if (lmmp_from_str_len_(0, len_probe, DEC_BASE) != n) return EXIT_FAILURE;
    state->len = len_probe;
    mp_limb_t seed = options->seed + 2 * n;
    for (mp_size_t i = 0; i < state->len; ++i) {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        state->src[i] = (mp_byte_t)('0' + seed % 10);
    }
    if (state->src[state->len - 1] == '0') state->src[state->len - 1] = '1';

    const mp_size_t groups = (state->len - 1) / lmmp_bases_table[DEC_BASE - 2].digits_in_limb + 1;
    mp_basepow_t* pows = lmmp_dec_pow_table_(groups, &state->ctop);
    mp_ptr cp = state->storage;
    for (int i = 0; i <= state->ctop; ++i) {
        state->upows[i] = pows[i];
        lmmp_copy(cp, pows[i].p, pows[i].np);
        if (pows[i].norm_cnt) lmmp_shr_(cp, cp, pows[i].np, pows[i].norm_cnt);
        state->upows[i].p = cp;
        cp += pows[i].np + 1;
    }
    mp_size_t pd = pows[state->ctop].digits;
    while (state->len <= pd) pd /= 2;
    *sub_n = lmmp_from_str_len_(0, pd, DEC_BASE);
    state->low_out = cp;
    state->high_out = state->low_out + MAX_N + 4;
    state->high_scratch = state->high_out + MAX_N + 4;
    return EXIT_SUCCESS;
}

static int measure_pair_at(tune_state* state, mp_size_t n, const lmmp_tune_options* options, double* low_us,
                           double* high_us, bool* stable) {
    mp_size_t sub_n;
    if (prepare_point_inputs(state, n, options, &sub_n) != EXIT_SUCCESS) return EXIT_FAILURE;
    path_context low_context = {.out = state->low_out, .scratch = NULL, .upows = state->upows, .ctop = state->ctop,
                                .src = state->src, .len = state->len, .threshold = state->saved_threshold};
    path_context high_context = {.out = state->high_out, .scratch = state->high_scratch, .upows = state->upows,
                                 .ctop = state->ctop, .src = state->src, .len = state->len, .threshold = n};
    if (!check_pair(&low_context, &high_context)) {
        fprintf(stderr, "from_str divide pair mismatch at n=%llu len=%llu\n", (unsigned long long)n,
                (unsigned long long)state->len);
        return EXIT_FAILURE;
    }
    const mp_size_t low_n = lmmp_from_str_basecase_(state->low_out, state->src, state->len, DEC_BASE, '0');
    if (!check_roundtrip(state->src, state->len, state->low_out, low_n, state->rt)) {
        fprintf(stderr, "from_str roundtrip mismatch at n=%llu len=%llu\n", (unsigned long long)n,
                (unsigned long long)state->len);
        return EXIT_FAILURE;
    }
    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_outputs, .call = call_basecase, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset = reset_outputs, .call = call_divide, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point n=%llu len=%llu sub_n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)n, (unsigned long long)state->len, (unsigned long long)sub_n, *low_us,
                       low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static row_status fill_candidate_row(tune_state* state,
                                     mp_size_t n,
                                     const lmmp_tune_options* options,
                                     double low_us,
                                     double high_us,
                                     double* row_us,
                                     bool* row_ready) {
    mp_size_t pd = state->upows[state->ctop].digits;
    while (state->len <= pd) pd /= 2;
    const mp_size_t sub_n = lmmp_from_str_len_(0, pd, DEC_BASE);
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST; candidate += CANDIDATE_STEP) {
        if ((mp_size_t)candidate > sub_n) {
            row_us[candidate] = n >= (mp_size_t)candidate ? high_us : low_us;
            row_ready[candidate] = true;
        }
    }
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_LAST && (mp_size_t)candidate <= sub_n;
         candidate += CANDIDATE_STEP) {
        path_context context = {.out = state->high_out, .scratch = state->high_scratch, .upows = state->upows,
                                .ctop = state->ctop, .src = state->src, .len = state->len, .threshold = candidate};
        const lmmp_tune_bench bench = {
            .bind = bind_threshold, .reset = reset_outputs, .call = call_divide, .context = &context};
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
        "FROM_STR_DIVIDE_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_LAST, CANDIDATE_STEP,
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
    const lmmp_tune_param_value parameter = {
        .name = "FROM_STR_DIVIDE_THRESHOLD",
        .default_value = (double)FROM_STR_DIVIDE_THRESHOLD,
        .current_value = (double)lmmp_tune_FROM_STR_DIVIDE_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_from_str_divide",
        .binding_mode = "runtime-branch",
        .consumer = "decimal conversion recursive gate",
        .params = &parameter,
        .param_count = 1,
        .candidates = "8..256 step 4",
        .inputs = "decimal lengths for result estimate n=8..256 step 4",
        .total_points = POINT_COUNT,
    };
    static const char* const extra_info[] = {
        "equivalence=candidates at or below the larger child estimate are measured deployed",
        "oracle=basecase/divide match and decimal round trip",
        "constraint=candidates must be at least 3",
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
