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
#include <string.h>

#include "impl/fft_ssa.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"

/*
Tune target: FFT_SSA_B, FFT_SSA_LAMBDA.
Dispatch: Continuous recursive Model S selector shared by mul/sqr/mullo.
Forced paths: Sweep (B, LAMBDA) over an orthogonal 2D grid on representative FFT sizes.
Equivalence: Share timings only for identical transforms, recursive levels and compensation.
Scoring: Mean candidate/current time minus one over the same stable (size, op) pairs.
Oracle: Compare every timed candidate with the saved product at current parameters.
*/

enum { OPS = 3, MAX_N = 654047 };

static const mp_size_t grid_b[] = {12, 16, 20, 24, 28, 32, 36, 40};
static const double grid_lambda[] = {3.0, 3.5, 4.0, 4.25, 4.5, 4.75, 5.0, 5.5};

enum { GRID = ARRAY_SIZE(grid_b) * ARRAY_SIZE(grid_lambda) };

/* 规则尺寸外，补测短补偿、长补偿及递归点乘发生切换的尺寸。 */
static const mp_size_t sizes[] = {
    4096, 5738, 8192, 9540, 16384, 32768, 49152, 53169, 65536, 98304, 130625,
    196608, 222745, 276465, 336818, 624439, MAX_N
};

typedef struct {
    mp_ptr a, b, dst, scratch;
    mp_size_t n, val_b;
    double val_lambda;
    unsigned op;
} path_context;

typedef struct {
    mp_ptr storage;
    mp_size_t saved_b;
    double saved_lambda;
    double score_sum[GRID];
    unsigned long counts[GRID];
    unsigned stable, measured;
    bool has_comparison;
} tune_state;

static void restore(tune_state* state) {
    lmmp_tune_FFT_SSA_B = state->saved_b;
    lmmp_tune_FFT_SSA_LAMBDA = state->saved_lambda;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->saved_b = lmmp_tune_FFT_SSA_B;
    state->saved_lambda = lmmp_tune_FFT_SSA_LAMBDA;
    state->storage = alloc_limbs(8 * MAX_N);
    return state->storage ? EXIT_SUCCESS : EXIT_FAILURE;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    restore(state);
    if (state->storage) lmmp_free(state->storage);
}

static void bind_path(void* opaque) {
    path_context* path = opaque;
    lmmp_tune_FFT_SSA_B = path->val_b;
    lmmp_tune_FFT_SSA_LAMBDA = path->val_lambda;
}

static void reset_output(void* opaque) {
    path_context* path = opaque;
    lmmp_zero(path->dst, path->op < 2 ? 2 * path->n : path->n);
}

static mp_limb_t call_path(void* opaque) {
    path_context* path = opaque;
    mp_size_t n = path->n;
    if (path->op == 0)
        lmmp_mul_fft_(path->dst, path->a, n, path->b, n);
    else if (path->op == 1)
        lmmp_sqr_fft_(path->dst, path->a, n);
    else
        lmmp_mullo_fft_(path->dst, path->a, path->b, n, path->scratch);
    return path->dst[0] ^ path->dst[n - 1];
}

/* 同一测量点的操作与输入长度固定。每域的 rn、k、lenw 确定顶层规格，
   其后的费马点乘只需逐层记录 k。短补偿若可能再次调用 FFT，则单独测量。 */
typedef struct {
    mp_size_t rn, k, lenw;
    mp_byte_t child_k[8];
} domain_path;

typedef struct {
    domain_path domain[4];
    double loss;
} measured_path;

static bool record_domain(domain_path* path, lmmp_fft_spec_t s) {
    path->rn = s.rn;
    path->k = s.k;
    path->lenw = s.lenw;
    for (size_t i = 0; s.lenw >= MUL_FFT_MODF_THRESHOLD; ++i) {
        if (i == ARRAY_SIZE(path->child_k)) return false;
        lmmp_fft_level_(&s, s.lenw, 1);
        path->child_k[i] = (mp_byte_t)s.k;
    }
    return true;
}

static bool record_path(measured_path* path, const path_context* ctx) {
    lmmp_fft_spec_t m, f;
    int sqr = ctx->op == 1;
    lmmp_fft_choose_(&m, &f, ctx->n, sqr);
    if (!record_domain(path->domain, m) || !record_domain(path->domain + 1, f)) return false;
    if (m.rn >= ctx->n) return true;

    mp_size_t t = 2 * (ctx->n - m.rn);
    if (t < MULLO_DC_THRESHOLD && (!sqr || t < SQRLO_DC_THRESHOLD))
        return t < MUL_FFT_THRESHOLD && (!sqr || t < SQR_FFT_THRESHOLD);

    mp_size_t h = lmmp_fft_next_size_(t);
    lmmp_fft_level_(&m, h, 0);
    lmmp_fft_level_(&f, h, 1);
    return record_domain(path->domain + 2, m) && record_domain(path->domain + 3, f);
}

static int measure_point(tune_state* state, const lmmp_tune_options* options, mp_size_t n, unsigned op) {
    mp_ptr a = state->storage;
    path_context base = {a, a + MAX_N, a + 2 * MAX_N, a + 6 * MAX_N, n, state->saved_b, state->saved_lambda, op};
    fill_random(base.a, n, options->seed + 4 * n);
    fill_random(base.b, n, options->seed + 4 * n + 1);

    /* 两条路径计时共用 dst，另存基准结果，避免后续候选覆盖对拍依据。 */
    mp_ptr ref = a + 4 * MAX_N;
    mp_size_t len = op < 2 ? 2 * n : n;
    bind_path(&base);
    call_path(&base);
    lmmp_copy(ref, base.dst, len);

    measured_path seen[GRID + 1] = {0};
    size_t used = record_path(seen, &base) ? 1 : 0;
    unsigned before = state->measured;
    double losses[GRID];
    bool complete = true;
    for (size_t idx = 0; idx < GRID; ++idx) {
        path_context cand = base;
        cand.val_b = grid_b[idx / ARRAY_SIZE(grid_lambda)];
        cand.val_lambda = grid_lambda[idx % ARRAY_SIZE(grid_lambda)];
        bind_path(&cand);
        measured_path path = {0};
        bool reusable = record_path(&path, &cand);
        if (reusable && !options->full_grid) {
            size_t match = 0;
            while (match < used && memcmp(seen[match].domain, path.domain, sizeof(path.domain)))
                ++match;
            if (match < used) {
                losses[idx] = seen[match].loss;
                continue;
            }
        }

        call_path(&cand);
        if (lmmp_cmp_(ref, cand.dst, len)) {
            fprintf(stderr, "FFT mismatch at n=%llu op=%u B=%llu LAMBDA=%.2f\n", (unsigned long long)n, op,
                    (unsigned long long)cand.val_b, cand.val_lambda);
            return EXIT_FAILURE;
        }
        const lmmp_tune_bench lo = {.context = &base, .bind = bind_path, .reset = reset_output, .call = call_path};
        const lmmp_tune_bench hi = {.context = &cand, .bind = bind_path, .reset = reset_output, .call = call_path};
        double x, y, mx, my;
        unsigned retries;
        bool stable;
        if (!lmmp_tune_measure_pair(&lo, &hi, options, &x, &mx, &y, &my, &retries, &stable) || x <= 0 || y <= 0)
            return EXIT_FAILURE;
        ++state->measured;
        if (stable) ++state->stable;
        complete &= stable;
        losses[idx] = path.loss = y / x - 1.0;
        if (reusable && !options->full_grid) seen[used++] = path;
        lmmp_tune_verbosef(options, "n=%llu op=%u B=%llu LAMBDA=%.2f base_us=%.6f cand_us=%.6f stable=%d\n",
                           (unsigned long long)n, op, (unsigned long long)cand.val_b,
                           cand.val_lambda, x, y, stable);
    }

    /* 任一路不稳定时整组剔除，所有参数组合共用同一批测量点。 */
    if (complete) {
        if (state->measured > before) state->has_comparison = true;
        for (size_t idx = 0; idx < GRID; ++idx) {
            state->score_sum[idx] += losses[idx];
            ++state->counts[idx];
        }
    }
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options) {
    if (!state->has_comparison) {
        lmmp_tune_print_unavailable("no complete stable comparisons", state->stable, state->measured);
        return;
    }
    const size_t nb = ARRAY_SIZE(grid_b);
    const size_t nl = ARRAY_SIZE(grid_lambda);
    double gb[ARRAY_SIZE(grid_b)];
    for (size_t i = 0; i < nb; ++i) gb[i] = (double)grid_b[i];

    for (size_t i = 0; i < GRID; ++i) {
        if (state->counts[i])
            lmmp_tune_verbosef(options, "candidate B=%.0f LAMBDA=%.2f loss=%.9f points=%lu\n", gb[i / nl], grid_lambda[i % nl],
                               state->score_sum[i] / state->counts[i], state->counts[i]);
    }
    lmmp_tune_result_pair result = lmmp_tune_compute_result_pair(
        "FFT_SSA_B", "FFT_SSA_LAMBDA", state->score_sum, state->counts, gb, nb, grid_lambda, nl,
        state->saved_b, state->saved_lambda, false, true, state->stable, state->measured);
    lmmp_tune_print_result_pair(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (unsigned i = 0; i < ARRAY_SIZE(sizes); ++i) {
        for (unsigned op = 0; op < OPS; ++op) {
            int status = measure_point(state, options, sizes[i], op);
            restore(state);
            if (status != EXIT_SUCCESS) return status;
            lmmp_tune_progress_step(progress, "n=%llu op=%u", (unsigned long long)sizes[i], op);
        }
    }
    finish_tuning(state, options);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value params[] = {
        {"FFT_SSA_B", FFT_SSA_B, (double)lmmp_tune_FFT_SSA_B, false, false},
        {"FFT_SSA_LAMBDA", FFT_SSA_LAMBDA, lmmp_tune_FFT_SSA_LAMBDA, true, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_fft_param",
        .binding_mode = "runtime-branch",
        .consumer = "unified Model S FFT-SSA selector (mul/sqr/mullo/mersenne)",
        .params = params,
        .param_count = ARRAY_SIZE(params),
        .candidates = "B in {12,16,20,24,28,32,36,40}, LAMBDA in {3,3.5,4,4.25,4.5,4.75,5,5.5}",
        .inputs = "mul_fft sqr_fft mullo_fft, n=4096..654047",
        .total_points = ARRAY_SIZE(sizes) * OPS,
        .limitation = "Shared paths exclude selector timing differences. Use --full-grid to time every pair.",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
