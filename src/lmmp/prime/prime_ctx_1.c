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

#include "prime/prime_ctx_1.h"
#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"

lmmp_prime_1_ctx_t* lmmp_prime_1_ctx_init_(unsigned flags) {
    lmmp_param_assert(flags == LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_1_ctx_t* ctx = lmmp_alloc(sizeof(*ctx));
    ctx->bound = false;
    ctx->n = 0;
    ctx->common_sieved_hint = ctx->common_sieved_proven = 0;
    ctx->lucas_mode = LMMP_PRIME_LUCAS_STANDARD;
    lmmp_prime_1_ctx_reset_(ctx);
    return ctx;
}

lmmp_prime_1_ctx_t* lmmp_prime_1_ctx_init_bind_(mp_limb_t n, unsigned flags) {
    lmmp_prime_1_ctx_t* ctx = lmmp_prime_1_ctx_init_(flags);
    ctx->bound = true;
    ctx->n = n;
    return ctx;
}

void lmmp_prime_1_ctx_reset_(lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    prime_small_reset_(&ctx->current, ctx->common_sieved_proven);
    ctx->cache.n = 0;
}

void lmmp_prime_1_ctx_clear_cache_(lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    ctx->cache.n = 0;
}

void lmmp_prime_1_ctx_free_(lmmp_prime_1_ctx_t* ctx) {
    if (ctx) lmmp_free(ctx);
}

void prime_ctx_enter_1_(lmmp_prime_1_ctx_t* ctx, mp_limb_t n) {
    if (!ctx) return;
    if (ctx->bound) {
        lmmp_param_assert(ctx->n == n);
        return;
    }
    lmmp_prime_1_ctx_reset_(ctx);
    ctx->n = n;
}

void lmmp_prime_1_ctx_set_lucas_mode_(lmmp_prime_1_ctx_t* ctx, lmmp_prime_lucas_mode_t mode) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)mode <= LMMP_PRIME_LUCAS_BFW);
    ctx->lucas_mode = mode;
}

void lmmp_prime_1_ctx_set_sieved_hint_(lmmp_prime_1_ctx_t* ctx, mp_limb_t bound) {
    lmmp_param_assert(ctx != NULL);
    if (bound > ctx->common_sieved_hint) ctx->common_sieved_hint = bound;
}

void lmmp_prime_1_ctx_set_sieved_proven_(lmmp_prime_1_ctx_t* ctx, mp_limb_t bound) {
    lmmp_param_assert(ctx != NULL);
    if (bound > ctx->common_sieved_proven) ctx->common_sieved_proven = bound;
    if (bound > ctx->current.sieved_premise) ctx->current.sieved_premise = bound;
}

int lmmp_prime_1_ctx_result_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.result;
}

mp_limb_t lmmp_prime_1_ctx_sieved_verified_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_after == 0 ? ctx->current.sieved_through : 0;
}

mp_limb_t lmmp_prime_1_ctx_sieved_premise_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_premise;
}

mp_limb_t lmmp_prime_1_ctx_min_factor_bound_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    const prime_small_info_t* cur = &ctx->current;
    if (cur->sieved_premise < cur->sieved_after) return cur->sieved_premise;
    return cur->sieved_through > cur->sieved_premise ? cur->sieved_through : cur->sieved_premise;
}

int lmmp_prime_1_ctx_query_square_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.is_square;
}

int lmmp_prime_1_ctx_query_sprp_1_(const lmmp_prime_1_ctx_t* ctx, mp_limb_t base) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert(base >= 2);
    return prime_small_query_(&ctx->current, base, ctx->n > 3 && base <= ctx->n - 2);
}

int lmmp_prime_1_ctx_query_strong_lucas_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.lucas_std;
}

int lmmp_prime_1_ctx_query_bfw_lucas_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.lucas_bfw;
}

mp_ssize_t lmmp_prime_1_ctx_v2_nm1_(const lmmp_prime_1_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.v2_nm1;
}

void prime_1_ctx_record_sieved_(lmmp_prime_1_ctx_t* ctx, mp_qlimb_t start_pi, mp_qlimb_t bound) {
    if (ctx == NULL) return;
    prime_small_info_t* cur = &ctx->current;
    /* 同一整数的试除目标固定，两个多 limb 入口共用同一段。 */
    lmmp_debug_assert(start_pi >= 1 && start_pi <= PRIME_SHORT_TABLE_SIZE);
    lmmp_debug_assert(cur->sieved_through == 0);
    cur->sieved_after = start_pi == 1 ? 0 : prime_short_table[start_pi - 1];
    cur->sieved_through = bound;
}

void prime_1_ctx_record_lucas_(lmmp_prime_1_ctx_t* ctx, int std_ok, int bfw_ok) {
    if (ctx == NULL) return;
    if (std_ok >= 0) {
        ctx->current.lucas_std = std_ok ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
        if (!std_ok) prime_1_ctx_record_composite_(ctx);
    }
    if (bfw_ok >= 0) {
        ctx->current.lucas_bfw = bfw_ok ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
        if (!bfw_ok) prime_1_ctx_record_composite_(ctx);
    }
}

void prime_ctx_prepare_1_(lmmp_prime_1_ctx_t* ctx, mp_limb_t n) {
    lmmp_debug_assert(ctx != NULL);
    if (ctx->cache.n == n) return;
    prime_ctx_cache1_t* c1 = &ctx->cache;
    c1->n = n;
    c1->ninv = lmmp_binvert_ulong_(n);
#if defined(LMMP_ASM_X64) && (defined(__GNUC__) || defined(__clang__))
    _udiv128by64to64_(1, 0, n, &c1->one);
    _udiv128by64to64_(c1->one, 0, n, &c1->R2);
#else
    c1->R2 = mont1_R2(n);
    c1->one = mont1_redc(c1->R2, n, c1->ninv);
#endif
    c1->m1 = n - c1->one;
    ctz_shr_u64(c1->d, n - 1, c1->t);
    c1->ebits = lmmp_limb_bits_(c1->d);
    c1->loose = (n < ((mp_limb_t)1 << 62));
    prime_1_ctx_record_v2_nm1_(ctx, c1->t);
}
