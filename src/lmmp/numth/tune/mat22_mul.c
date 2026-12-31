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

#include "mparam.h"
#include "numth/mat22_mul.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: MAT22_MUL_STRASSEN_THRESHOLD.
Dispatch: 2x2 matrix multiplication uses the basecase below the threshold and
Strassen at or above it. The threshold is read once at the matrix dispatch point.
Forced paths: low binds T=minimum+1; high binds T=minimum, where minimum is the
smallest entry length of the shape.
Equivalence: Strassen's scalar multiplications do not read this threshold, so
the root-level comparison is the complete deployed path.
Scoring: mean selected-path time; the recommendation uses the balanced shape.
Oracle: basecase and Strassen matrix results must match on every shape.
*/
enum { MIN_N = 8, MAX_N = 80, SHAPE_COUNT = 4, CANDIDATE_MIN = 2, CANDIDATE_MAX = MAX_N + 4 };
enum { POINT_COUNT = MAX_N - MIN_N + 1, TOTAL_POINTS = SHAPE_COUNT * (MAX_N - MIN_N + 1) };

typedef struct {
    mp_size_t n[2][2];
} matrix_shape;

typedef struct {
    lmmp_mat22_t* a;
    lmmp_mat22_t* b;
    lmmp_mat22_t* output;
    mp_ptr scratch;
    mp_size_t threshold;
} path_context;

typedef struct {
    mp_ptr storage;
    lmmp_mat22_t a, b, low, high;
    mp_ptr scratch;
    double scores[SHAPE_COUNT][CANDIDATE_MAX + 1];
    unsigned long counts[SHAPE_COUNT][CANDIDATE_MAX + 1];
    unsigned stable[SHAPE_COUNT];
    unsigned unstable[SHAPE_COUNT];
    mp_size_t saved_threshold;
    const lmmp_tune_run_spec* spec;
} tune_state;

static const matrix_shape shapes[SHAPE_COUNT] = {
    {{{0, 0}, {0, 0}}},
    {{{0, 1}, {2, 3}}},
    {{{3, 1}, {2, 0}}},
    {{{2, 3}, {1, 0}}},
};

static lmmp_mat22_t matrix_view(mp_ptr storage, mp_size_t stride) {
    return (lmmp_mat22_t){
        .p = {{storage, storage + stride}, {storage + 2 * stride, storage + 3 * stride}},
    };
}

static bool matrix_equal(const lmmp_mat22_t* a, const lmmp_mat22_t* b) {
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 2; ++j) {
            const mp_size_t n = a->n[i][j];
            if (n != b->n[i][j]) return false;
            if (n != 0 && lmmp_cmp_(a->p[i][j], b->p[i][j], n) != 0) return false;
        }
    }
    return true;
}

static mp_limb_t matrix_mix(const lmmp_mat22_t* matrix) {
    mp_limb_t result = 0;
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 2; ++j) {
            const mp_size_t n = matrix->n[i][j];
            result ^= n;
            if (n != 0) result ^= matrix->p[i][j][0] + matrix->p[i][j][n - 1];
        }
    }
    return result;
}

static void bind_threshold(void* opaque) {
    path_context* context = opaque;
    lmmp_tune_MAT22_MUL_STRASSEN_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    path_context* context = opaque;
    for (size_t i = 0; i < 2; ++i)
        for (size_t j = 0; j < 2; ++j) context->output->n[i][j] = 0;
}

static mp_limb_t call_mul(void* opaque) {
    path_context* context = opaque;
    lmmp_mat22_mul_(context->output, context->a, context->b, context->scratch);
    return matrix_mix(context->output);
}

static mp_size_t shape_value(const matrix_shape* shape, mp_size_t n, size_t i, size_t j) {
    switch (shape->n[i][j]) {
        case 0: return n;
        case 1: return n + 1;
        case 2: return n + 2;
        default: return n + 3;
    }
}

static mp_size_t shape_min(const matrix_shape* shape, mp_size_t n) {
    mp_size_t result = shape_value(shape, n, 0, 0);
    for (size_t i = 0; i < 2; ++i)
        for (size_t j = 0; j < 2; ++j) {
            const mp_size_t value = shape_value(shape, n, i, j);
            if (value < result) result = value;
        }
    return result;
}

static void fill_matrix(lmmp_mat22_t* matrix, const matrix_shape* shape, mp_size_t n, unsigned long long seed) {
    for (size_t i = 0; i < 2; ++i) {
        for (size_t j = 0; j < 2; ++j) {
            matrix->n[i][j] = shape_value(shape, n, i, j);
            fill_random(matrix->p[i][j], matrix->n[i][j], (mp_limb_t)(seed + 4 * n + 2 * i + j));
        }
    }
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = 2 * input_stride + 4;
    const mp_size_t scratch_size = 16 * input_stride + 16;
    state->storage = alloc_limbs(8 * input_stride + 8 * output_stride + scratch_size);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->a = matrix_view(state->storage, input_stride);
    state->b = matrix_view(state->storage + 4 * input_stride, input_stride);
    state->low = matrix_view(state->storage + 8 * input_stride, output_stride);
    state->high = matrix_view(state->storage + 8 * input_stride + 4 * output_stride, output_stride);
    state->scratch = state->storage + 8 * input_stride + 8 * output_stride;
    state->saved_threshold = lmmp_tune_MAT22_MUL_STRASSEN_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_threshold != 0) lmmp_tune_MAT22_MUL_STRASSEN_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_shape_at(tune_state* state,
                            unsigned shape_id,
                            mp_size_t n,
                            const lmmp_tune_options* options,
                            mp_size_t* minimum,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    const matrix_shape* shape = &shapes[shape_id];
    *minimum = shape_min(shape, n);
    fill_matrix(&state->a, shape, n, options->seed + 0x9e3779b97f4a7c15ULL * (shape_id + 1));
    fill_matrix(&state->b, shape, n, options->seed + 0x9e3779b97f4a7c15ULL * (shape_id + 1) + 0x1234567ULL);

    path_context low_context = {.a = &state->a, .b = &state->b, .output = &state->low,
                                .scratch = state->scratch, .threshold = *minimum + 1};
    path_context high_context = {.a = &state->a, .b = &state->b, .output = &state->high,
                                 .scratch = state->scratch, .threshold = *minimum};
    lmmp_tune_MAT22_MUL_STRASSEN_THRESHOLD = low_context.threshold;
    lmmp_mat22_mul_(&state->low, &state->a, &state->b, state->scratch);
    lmmp_tune_MAT22_MUL_STRASSEN_THRESHOLD = high_context.threshold;
    lmmp_mat22_mul_(&state->high, &state->a, &state->b, state->scratch);
    if (!matrix_equal(&state->low, &state->high)) {
        fprintf(stderr, "matrix result mismatch at shape %u, n=%llu\n", shape_id, (unsigned long long)n);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_mul, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset = reset_output, .call = call_mul, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at shape %u, n=%llu\n", shape_id, (unsigned long long)n);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point shape=%u n=%llu minimum=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       shape_id, (unsigned long long)n, (unsigned long long)*minimum, *low_us, low_mad, *high_us,
                       high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
        if (state->counts[0][candidate] != 0)
            lmmp_tune_verbosef(options, "balanced_candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               state->scores[0][candidate] / (double)state->counts[0][candidate],
                               state->counts[0][candidate]);
    }
    lmmp_tune_verbosef(options, "summary balanced_stable=%u balanced_unstable=%u\n", state->stable[0],
                       state->unstable[0]);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d(
        "MAT22_MUL_STRASSEN_THRESHOLD", state->scores[0], state->counts[0], CANDIDATE_MIN, CANDIDATE_MAX,
        (int)state->saved_threshold, state->stable[0], POINT_COUNT);
    lmmp_tune_print_result_1d(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (unsigned shape_id = 0; shape_id < SHAPE_COUNT; ++shape_id) {
        for (mp_size_t n = MIN_N; n <= MAX_N; ++n) {
            mp_size_t minimum;
            double low_us, high_us;
            bool stable;
            if (measure_shape_at(state, shape_id, n, options, &minimum, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable[shape_id];
                lmmp_tune_progress_step(progress, "shape=%u n=%llu unstable", shape_id, (unsigned long long)n);
                continue;
            }
            lmmp_tune_score_point(state->scores[shape_id], state->counts[shape_id], CANDIDATE_MIN, CANDIDATE_MAX,
                                  minimum, 0, low_us, high_us);
            ++state->stable[shape_id];
            lmmp_tune_progress_step(progress, "shape=%u n=%llu", shape_id, (unsigned long long)n);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "MAT22_MUL_STRASSEN_THRESHOLD",
        .default_value = (double)MAT22_MUL_STRASSEN_THRESHOLD,
        .current_value = (double)lmmp_tune_MAT22_MUL_STRASSEN_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_mat22_mul",
        .binding_mode = "runtime-branch",
        .consumer = "2x2 matrix multiply dispatch; basecase versus Strassen",
        .params = &parameter,
        .param_count = 1,
        .candidates = "2..84 step 1",
        .inputs = "4 matrix shapes x n=8..80 step 1",
        .total_points = TOTAL_POINTS,
    };
    static const char* const extra_info[] = {
        "recommend_basis=balanced_shape_only",
        "forced_root_equivalence=all; Strassen scalar multiplication does not read this threshold",
        "oracle=basecase and Strassen matrix results must match",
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
