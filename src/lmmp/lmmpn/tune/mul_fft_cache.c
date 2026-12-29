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

#include "impl/fft_ssa.h"
#include "impl/mul_plan.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: MUL_FFT_CACHE_INF_THRESHOLD.
Dispatch: lmmp_mul_n_plan_ enables a cached dual-domain FFT plan when
(n - t_inf) * (repeats - 1) >= (t_2 - t_inf).
Forced paths: low calls uncached lmmp_mul_n_; high calls warm
lmmp_mul_fft_plan_exec_ at hn = lmmp_fft_next_size_(n).
Equivalence: both paths compute the exact 2*n limb product [numa,n]*[numb,n].
Scoring: mean selected-path time over stable inputs (R -> infinity endpoint).
Oracle: exact limb-by-limb match between uncached and cached full products.
*/

enum {
    MIN_N = 512,
    MAX_N = 4096,
    STEP_N = 64,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N,
    CANDIDATE_STEP = 1,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_ptr dst, numa, numb;
    mp_size_t n;
    lmmp_mul_plan_t plan;
} path_ctx;

typedef struct {
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_noop(void* opaque) {
    (void)opaque;
}

static mp_limb_t call_uncached(void* opaque) {
    path_ctx* ctx = opaque;
    lmmp_mul_n_(ctx->dst, ctx->numa, ctx->numb, ctx->n);
    return ctx->dst[0] ^ ctx->dst[2 * ctx->n - 1];
}

static mp_limb_t call_cached(void* opaque) {
    path_ctx* ctx = opaque;
    lmmp_mul_fft_plan_exec_(ctx->dst, ctx->numa, ctx->n, ctx->plan);
    return ctx->dst[0] ^ ctx->dst[2 * ctx->n - 1];
}

static int measure_point(void* opaque, const lmmp_tune_options* options, mp_size_t n,
                         double* low_us, double* high_us, bool* stable) {
    (void)opaque;
    mp_size_t hn = lmmp_fft_next_size_(n);
    mp_ptr buf = alloc_limbs(6 * n + 8);
    path_ctx ctx = {
        .numa = buf,
        .numb = buf + n,
        .dst = buf + 2 * n,
        .n = n,
        .plan = NULL,
    };
    mp_ptr ref = ctx.dst + 2 * n;
    lmmp_seed_random_(ctx.numa, n, options->seed + (mp_limb_t)n, 1);
    lmmp_seed_random_(ctx.numb, n, options->seed + (mp_limb_t)n * 3 + 5, 1);
    ctx.plan = lmmp_mul_fft_plan_create_(hn, ctx.numb, n);

    lmmp_mul_n_(ref, ctx.numa, ctx.numb, n);
    lmmp_mul_fft_plan_exec_(ctx.dst, ctx.numa, n, ctx.plan);
    if (lmmp_cmp_(ref, ctx.dst, 2 * n) != 0) {
        fprintf(stderr, "mul_fft_cache mismatch at n=%llu hn=%llu\n",
                (unsigned long long)n, (unsigned long long)hn);
        lmmp_mul_plan_free_(ctx.plan);
        lmmp_free(buf);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {.bind = bind_noop, .reset = bind_noop, .call = call_uncached, .context = &ctx};
    const lmmp_tune_bench high_bench = {.bind = bind_noop, .reset = bind_noop, .call = call_cached, .context = &ctx};
    double low_mad, high_mad;
    unsigned retries;
    bool ok = lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad,
                                     &retries, stable);
    lmmp_mul_plan_free_(ctx.plan);
    lmmp_free(buf);
    if (!ok)
        return EXIT_FAILURE;
    lmmp_tune_verbosef(options, "point n=%llu hn=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)n, (unsigned long long)hn, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "MUL_FFT_CACHE_INF_THRESHOLD",
        .min_n = MIN_N,
        .max_n = MAX_N,
        .step_n = STEP_N,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = CANDIDATE_STEP,
        .current = (int)lmmp_tune_MUL_FFT_CACHE_INF_THRESHOLD,
        .measure_point = measure_point,
    };
    return lmmp_tune_run_simple_1d(&state->simple, options, progress, state, state->scores, state->counts);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {.name = "MUL_FFT_CACHE_INF_THRESHOLD",
         .default_value = (double)MUL_FFT_CACHE_INF_THRESHOLD,
         .current_value = (double)lmmp_tune_MUL_FFT_CACHE_INF_THRESHOLD},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mul_fft_cache",
        .binding_mode = "runtime-branch",
        .consumer = "Dual-domain FFT plan cache asymptotic endpoint (R -> infinity)",
        .params = parameters,
        .param_count = ARRAY_SIZE(parameters),
        .candidates = "512..4096 step 1",
        .inputs = "n=512..4096 step 64",
        .total_points = POINT_COUNT,
        .adaptive = true,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning};
    return lmmp_tune_main(argc, argv, &app, &state);
}
