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
Tune target: MULMID_MODM_THRESHOLD (and MULMID_SPLIT_THRESHOLD reported).
Dispatch: lmmp_mul_mid_known_lo_ uses full product below MULMID_SPLIT_THRESHOLD,
split mul_n + mullo below MULMID_MODM_THRESHOLD, and Mersenne modm at or above it.
Forced paths: low runs split (mul_n + mullo); high runs Mersenne modm recovery.
Equivalence: both paths produce exact middle k = na - nb limbs given known low nb.
Scoring: mean selected-path time over stable 2:1 inputs (nb = (na+1)/2).
Oracle: exact limb-by-limb match between split and modm paths.
*/

enum {
    MIN_N = 64,
    MAX_N = 1024,
    STEP_N = 8,
    CANDIDATE_MIN = MIN_N,
    CANDIDATE_MAX = MAX_N,
    CANDIDATE_STEP = 1,
    POINT_COUNT = (MAX_N - MIN_N) / STEP_N + 1
};

typedef struct {
    mp_ptr dst, numa, numb, lo, tp;
    mp_size_t na, nb;
} path_ctx;

typedef struct {
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    lmmp_tune_simple_1d simple;
} tune_state;

static void bind_noop(void* opaque) {
    (void)opaque;
}

static mp_limb_t call_split(void* opaque) {
    path_ctx* ctx = opaque;
    mp_size_t k = ctx->na - ctx->nb;
    lmmp_mul_n_(ctx->tp, ctx->numa, ctx->numb, ctx->nb);
    lmmp_copy(ctx->dst, ctx->tp + ctx->nb, k);
    lmmp_mullo_n_plan_(ctx->tp, ctx->numa + ctx->nb, ctx->numb, k, ctx->tp + k, 1, NULL);
    (void)lmmp_add_n_(ctx->dst, ctx->dst, ctx->tp, k);
    return ctx->dst[0] ^ ctx->dst[k - 1];
}

static mp_limb_t call_modm(void* opaque) {
    path_ctx* ctx = opaque;
    mp_size_t k = ctx->na - ctx->nb;
    mp_size_t m = lmmp_mersenne_next_size_(ctx->na);
    if (m >= ctx->na + ctx->nb)
        m = ctx->na;
    lmmp_mul_mersenne_(ctx->tp, m, ctx->numa, ctx->na, ctx->numb, ctx->nb);
    mp_limb_t carry = (mp_limb_t)(lmmp_cmp_(ctx->tp, ctx->lo, ctx->nb) < 0);
    lmmp_copy(ctx->dst, ctx->tp + ctx->nb, k);
    if (carry)
        (void)lmmp_sub_1_(ctx->dst, ctx->dst, k, 1);
    return ctx->dst[0] ^ ctx->dst[k - 1];
}

static int measure_point(void* opaque, const lmmp_tune_options* options, mp_size_t na,
                         double* low_us, double* high_us, bool* stable) {
    (void)opaque;
    mp_size_t nb = (na + 1) / 2;
    mp_size_t k = na - nb;
    mp_ptr buf = alloc_limbs(4 * na + 4 * nb + 8);
    path_ctx ctx = {
        .numa = buf,
        .numb = buf + na,
        .dst = buf + na + nb,
        .lo = buf + na + nb + k,
        .tp = buf + na + 2 * nb + k,
        .na = na,
        .nb = nb,
    };
    mp_ptr ref = ctx.tp + na + nb;
    lmmp_seed_random_(ctx.numa, na, options->seed + (mp_limb_t)na, 1);
    lmmp_seed_random_(ctx.numb, nb, options->seed + (mp_limb_t)na * 3 + 7, 1);
    lmmp_mul_(ctx.tp, ctx.numa, na, ctx.numb, nb);
    lmmp_copy(ctx.lo, ctx.tp, nb);
    lmmp_copy(ref, ctx.tp + nb, k);

    call_split(&ctx);
    if (lmmp_cmp_(ref, ctx.dst, k) != 0) {
        fprintf(stderr, "mulmid split mismatch at na=%llu\n", (unsigned long long)na);
        lmmp_free(buf);
        return EXIT_FAILURE;
    }
    call_modm(&ctx);
    if (lmmp_cmp_(ref, ctx.dst, k) != 0) {
        fprintf(stderr, "mulmid modm mismatch at na=%llu\n", (unsigned long long)na);
        lmmp_free(buf);
        return EXIT_FAILURE;
    }

    const lmmp_tune_bench low_bench = {.bind = bind_noop, .reset = bind_noop, .call = call_split, .context = &ctx};
    const lmmp_tune_bench high_bench = {.bind = bind_noop, .reset = bind_noop, .call = call_modm, .context = &ctx};
    double low_mad, high_mad;
    unsigned retries;
    bool ok = lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad,
                                     &retries, stable);
    lmmp_free(buf);
    if (!ok)
        return EXIT_FAILURE;
    lmmp_tune_verbosef(options, "point na=%llu nb=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)na, (unsigned long long)nb, *low_us, low_mad, *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    state->simple = (lmmp_tune_simple_1d){
        .parameter = "MULMID_MODM_THRESHOLD",
        .min_n = MIN_N,
        .max_n = MAX_N,
        .step_n = STEP_N,
        .candidate_min = CANDIDATE_MIN,
        .candidate_max = CANDIDATE_MAX,
        .candidate_step = CANDIDATE_STEP,
        .current = (int)lmmp_tune_MULMID_MODM_THRESHOLD,
        .measure_point = measure_point,
    };
    return lmmp_tune_run_simple_1d(&state->simple, options, progress, state, state->scores, state->counts);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {.name = "MULMID_MODM_THRESHOLD",
         .default_value = (double)MULMID_MODM_THRESHOLD,
         .current_value = (double)lmmp_tune_MULMID_MODM_THRESHOLD},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mulmid_modm",
        .binding_mode = "runtime-branch",
        .consumer = "2:1 middle product split vs Mersenne modm cutoff",
        .params = parameters,
        .param_count = ARRAY_SIZE(parameters),
        .candidates = "64..1024 step 1",
        .inputs = "na=64..1024 step 8, nb=(na+1)/2",
        .total_points = POINT_COUNT,
        .adaptive = true,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning};
    return lmmp_tune_main(argc, argv, &app, &state);
}
