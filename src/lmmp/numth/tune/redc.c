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

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "impl/inlines.h"
#include "impl/mul_plan.h"
#include "impl/powmod.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: REDC_BASECASE_THRESHOLD.
Dispatch: lmmp_mont_redc_ uses basecase chain reduction below the threshold and
mullo + lmmp_mul_hi_known_lo_(LMMP_KNOWN_LO_NEG) at or above it.
Forced paths: low calls lmmp_mont_redc_bc_; high calls mullo_n_plan_ + mul_hi_known_lo_.
Equivalence: both paths produce the exact normalized REDC residue < m.
Scoring: mean selected-path time over stable inputs.
Oracle: exact limb-by-limb match between basecase and high path.
*/

enum {
    MIN_N = 8,
    MAX_N = 128,
    STEP_N = 1,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N,
    CANDIDATE_STEP = 1,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_size_t n;
    mp_ptr m, ninv, dst, work, hi, q, input, copies, next;
    mp_limb_t ninv1, ninv2;
} path_ctx;

typedef struct {
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_noop(void* opaque) {
    (void)opaque;
}

static void reset_copy_batch(void* opaque, mp_size_t count) {
    path_ctx* ctx = opaque;
    mp_size_t stride = 2 * ctx->n;
    for (mp_size_t i = 0; i < count; ++i)
        lmmp_copy(ctx->copies + i * stride, ctx->input, stride);
    ctx->next = ctx->copies;
}

static mp_limb_t call_bc(void* opaque) {
    path_ctx* ctx = opaque;
    mp_ptr tp = ctx->next;
    ctx->next += 2 * ctx->n;
    mp_limb_t cy = lmmp_mont_redc_bc_(ctx->dst, tp, ctx->m, ctx->n, ctx->ninv1, ctx->ninv2);
    if (cy || lmmp_cmp_(ctx->dst, ctx->m, ctx->n) >= 0)
        (void)lmmp_sub_n_(ctx->dst, ctx->dst, ctx->m, ctx->n);
    return ctx->dst[0];
}

static mp_limb_t call_high(void* opaque) {
    path_ctx* ctx = opaque;
    lmmp_mullo_n_plan_(ctx->q, ctx->input, ctx->ninv, ctx->n, ctx->work, 1, NULL);
    lmmp_mul_hi_known_lo_(ctx->hi, ctx->m, ctx->n, ctx->q, ctx->n, ctx->input, LMMP_KNOWN_LO_NEG, 1, NULL);
    mp_limb_t cy = lmmp_add_n_(ctx->dst, ctx->input + ctx->n, ctx->hi, ctx->n);
    if (cy || lmmp_cmp_(ctx->dst, ctx->m, ctx->n) >= 0)
        (void)lmmp_sub_n_(ctx->dst, ctx->dst, ctx->m, ctx->n);
    return ctx->dst[0];
}

static int measure_point(void* opaque, const lmmp_tune_options* options, mp_size_t n,
                         double* low_us, double* high_us, bool* stable) {
    (void)opaque;
    mp_ptr buf = alloc_limbs(10 * n + 4 + LMMP_TUNE_BATCH_COPIES * 2 * n);
    path_ctx ctx = {
        .n = n,
        .m = buf,
        .ninv = buf + n,
        .dst = buf + 2 * n,
        .q = buf + 3 * n,
        .hi = buf + 4 * n,
        .work = buf + 5 * n,
        .input = buf + 7 * n,
        .copies = buf + 9 * n,
        .next = buf + 9 * n,
    };
    mp_ptr prod = buf + 9 * n + LMMP_TUNE_BATCH_COPIES * 2 * n;
    lmmp_seed_random_(ctx.m, n, options->seed + (mp_limb_t)n, 1);
    ctx.m[0] |= 1;
    ctx.m[n - 1] |= LIMB_B_2;
    ctx.ninv1 = 0 - lmmp_binvert_ulong_(ctx.m[0]);
    if (n > 1) {
        mp_limb_t e = _umul64to64hi_(ctx.m[0], ctx.ninv1) + 1;
        ctx.ninv2 = ctx.ninv1 * e + ctx.m[1] * ctx.ninv1 * ctx.ninv1;
    }
    lmmp_binvert_(ctx.ninv, ctx.m, n, n);
    lmmp_not_(ctx.ninv, ctx.ninv, n);
    lmmp_inc(ctx.ninv);
    lmmp_seed_random_(ctx.input, 2 * n, options->seed + (mp_limb_t)n * 3 + 7, 1);
    ctx.input[2 * n - 1] %= ctx.m[n - 1];

    reset_copy_batch(&ctx, 1);
    call_bc(&ctx);
    lmmp_copy(prod, ctx.dst, n);
    call_high(&ctx);
    if (lmmp_cmp_(prod, ctx.dst, n) != 0) {
        fprintf(stderr, "REDC mismatch at n=%llu\n", (unsigned long long)n);
        lmmp_free(buf);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {.bind = bind_noop, .reset_batch = reset_copy_batch, .call = call_bc, .context = &ctx};
    const lmmp_tune_bench high_bench = {.bind = bind_noop, .reset = bind_noop, .call = call_high, .context = &ctx};
    double low_mad, high_mad;
    unsigned retries;
    bool ok = lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad,
                                     &retries, stable);
    lmmp_free(buf);
    if (!ok)
        return EXIT_FAILURE;
    lmmp_tune_verbosef(options, "point n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)n, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "REDC_BASECASE_THRESHOLD",
        .min_n = MIN_N,
        .max_n = MAX_N,
        .step_n = STEP_N,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = CANDIDATE_STEP,
        .current = (int)REDC_BASECASE_THRESHOLD,
        .measure_point = measure_point,
    };
    return lmmp_tune_run_simple_1d(&state->simple, options, progress, state, state->scores, state->counts);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {.name = "REDC_BASECASE_THRESHOLD",
         .default_value = (double)REDC_BASECASE_THRESHOLD,
         .current_value = (double)REDC_BASECASE_THRESHOLD},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_redc",
        .binding_mode = "forced-path",
        .consumer = "Montgomery reduction basecase vs mulhi cutoff",
        .params = parameters,
        .param_count = ARRAY_SIZE(parameters),
        .candidates = "8..128 step 1",
        .inputs = "n=8..128 step 1",
        .total_points = POINT_COUNT,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning};
    return lmmp_tune_main(argc, argv, &app, &state);
}
