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
Tune target: DIVEXACT_BASECASE_THRESHOLD.
Dispatch: exact division uses the basecase below the threshold and the divide or
unbalance/mu path at or above it. The gate is read once at the root.
Forced paths: low binds T=dn+1; high binds T=dn. Both enter lmmp_divexact_.
Equivalence: the other internal thresholds are independent, so no deployed scan
is needed.
Scoring: mean selected-path time over two shape scans using candidate step 4.
Oracle: the forced paths must reproduce the constructed quotient.
*/
enum {
    MIN_DN = 8,
    MAX_DN = 256,
    STEP_DN = 4,
    CAND_MIN = 8,
    CAND_MAX = 256,
    CAND_STEP = 4,
    NN_SCAN_DN_COUNT = 20,
    NN_SCAN_NN_COUNT = 27,
    MAX_NN = 12288,
    MAX_POINTS = 3 * ((MAX_DN - MIN_DN) / STEP_DN + 1) + NN_SCAN_DN_COUNT * NN_SCAN_NN_COUNT
};

static const mp_size_t nn_scan_dn[NN_SCAN_DN_COUNT] = {8,  16, 24, 32,  40,  48,  56,  64,  80,  96,
                                                       112, 128, 144, 160, 176, 192, 208, 224, 240, 256};
static const mp_size_t nn_scan_nn[NN_SCAN_NN_COUNT] = {96,   160,  224,  288,  352,  416,  480,  544,  608,
                                                       672,  704,  768,  896,  1024, 1280, 1536, 1792, 2048,
                                                       2560, 3072, 4096, 5120, 6144, 7168, 8192, 10240, 12288};

typedef struct {
    mp_size_t nn, dn;
} point_spec;

typedef struct {
    mp_ptr dst;
    mp_srcptr np;
    mp_srcptr dp;
    mp_size_t nn;
    mp_size_t dn;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_ptr np_orig, q_ref, d_buf, dst_low, dst_high;
    point_spec points[MAX_POINTS];
    unsigned point_count;
    double scores[CAND_MAX + 1];
    unsigned long counts[CAND_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_inputs;
    unsigned unstable_inputs;
    lmmp_tune_run_spec* spec;
} tune_state;

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_DIVEXACT_BASECASE_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    lmmp_zero(context->dst, context->nn - context->dn + 2);
}

static mp_limb_t call_entry(void* opaque) {
    path_context* context = opaque;
    lmmp_divexact_(context->dst, context->np, context->nn, context->dp, context->dn);
    return context->dst[0] ^ context->dst[context->nn - context->dn] ^ context->np[0];
}

static int check_path(path_context* context, mp_srcptr q, mp_size_t qa) {
    bind_threshold(context);
    lmmp_zero(context->dst, context->nn - context->dn + 2);
    lmmp_divexact_(context->dst, context->np, context->nn, context->dp, context->dn);
    return lmmp_cmp_(context->dst, q, qa) == 0 && context->dst[qa] == 0;
}

static void build_input(mp_ptr np, mp_srcptr q, mp_srcptr d, mp_size_t qa, mp_size_t dn) {
    if (qa >= dn)
        lmmp_mul_(np, q, qa, d, dn);
    else
        lmmp_mul_(np, d, dn, q, qa);
}

static void build_points(tune_state* state) {
    for (mp_size_t dn = MIN_DN; dn <= MAX_DN; dn += STEP_DN) {
        state->points[state->point_count++] = (point_spec){.nn = dn + dn / 2 + 2, .dn = dn};
        state->points[state->point_count++] = (point_spec){.nn = 2 * dn, .dn = dn};
        state->points[state->point_count++] = (point_spec){.nn = 4 * dn, .dn = dn};
    }
    for (int i = 0; i < NN_SCAN_DN_COUNT; ++i) {
        for (int j = 0; j < NN_SCAN_NN_COUNT; ++j) {
            const mp_size_t nn = nn_scan_nn[j];
            const mp_size_t dn = nn_scan_dn[i];
            if (nn >= dn + 2) state->points[state->point_count++] = (point_spec){.nn = nn, .dn = dn};
        }
    }
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    build_points(state);
    const mp_size_t stride = MAX_NN + 4;
    state->storage = alloc_limbs(4 * stride + MAX_DN + 4);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->np_orig = state->storage;
    state->q_ref = state->storage + stride;
    state->d_buf = state->storage + 2 * stride;
    state->dst_low = state->storage + 2 * stride + MAX_DN + 4;
    state->dst_high = state->storage + 3 * stride + MAX_DN + 4;
    state->saved_threshold = lmmp_tune_DIVEXACT_BASECASE_THRESHOLD;
    state->spec->total_points = state->point_count;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_DIVEXACT_BASECASE_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point_at(tune_state* state,
                            const point_spec* point,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    const mp_size_t nn = point->nn;
    const mp_size_t dn = point->dn;
    const mp_size_t qn = nn - dn + 1;
    const mp_size_t qa = qn - 1;
    fill_random(state->q_ref, qa, (mp_limb_t)(options->seed + 8 * nn + dn));
    fill_random(state->d_buf, dn, (mp_limb_t)(options->seed + 8 * nn + dn + 1));
    state->d_buf[0] |= 1;
    build_input(state->np_orig, state->q_ref, state->d_buf, qa, dn);

    path_context low_context = {.dst = state->dst_low, .np = state->np_orig, .dp = state->d_buf, .nn = nn,
                                .dn = dn, .threshold = dn + 1};
    path_context high_context = {.dst = state->dst_high, .np = state->np_orig, .dp = state->d_buf, .nn = nn,
                                 .dn = dn, .threshold = dn};
    if (!check_path(&low_context, state->q_ref, qa) || !check_path(&high_context, state->q_ref, qa)) {
        fprintf(stderr, "divexact result mismatch at nn=%llu dn=%llu\n", (unsigned long long)nn,
                (unsigned long long)dn);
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
        fprintf(stderr, "measurement failed at nn=%llu dn=%llu\n", (unsigned long long)nn, (unsigned long long)dn);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point nn=%llu dn=%llu qn=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)nn, (unsigned long long)dn, (unsigned long long)qn, *low_us, low_mad,
                       *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int candidate = CAND_MIN; candidate <= CAND_MAX; candidate += CAND_STEP) {
        if (state->counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               state->scores[candidate] / (double)state->counts[candidate], state->counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u\n", state->stable_inputs, state->unstable_inputs);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        "DIVEXACT_BASECASE_THRESHOLD", state->scores, state->counts, CAND_MIN, CAND_MAX, CAND_STEP,
        (int)state->saved_threshold, state->stable_inputs, state->spec->total_points);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (unsigned i = 0; i < state->point_count; ++i) {
        const point_spec* point = &state->points[i];
        double low_us, high_us;
        bool stable;
        if (measure_point_at(state, point, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        if (!stable) {
            ++state->unstable_inputs;
            lmmp_tune_progress_step(progress, "dl=%llu nn=%llu unstable", (unsigned long long)point->dn,
                                    (unsigned long long)point->nn);
            continue;
        }
        for (int candidate = CAND_MIN; candidate <= CAND_MAX; candidate += CAND_STEP) {
            state->scores[candidate] += point->dn < (mp_size_t)candidate ? low_us : high_us;
            ++state->counts[candidate];
        }
        ++state->stable_inputs;
        lmmp_tune_progress_step(progress, "dn=%llu nn=%llu", (unsigned long long)point->dn,
                                (unsigned long long)point->nn);
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "DIVEXACT_BASECASE_THRESHOLD",
        .default_value = (double)DIVEXACT_BASECASE_THRESHOLD,
        .current_value = (double)lmmp_tune_DIVEXACT_BASECASE_THRESHOLD,
        .is_double = false,
    };
    lmmp_tune_run_spec spec = {
        .program = "tune_numth_divexact",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_divexact_ root dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "8..256 step 4",
        .inputs = "three shape scans plus a dn x nn ladder",
        .total_points = 0,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; the gate is read once at the root",
        "oracle=forced paths reproduce the constructed quotient",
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
