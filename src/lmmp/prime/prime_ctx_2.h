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

#ifndef __LMMP_PRIME_CTX_2_H__
#define __LMMP_PRIME_CTX_2_H__

#include "impl/lmmp_macro.h"
#include "prime/prime_ctx_small.h"

/**
 * @brief 2 limb 整数的 Montgomery 与指数分解可重算缓存
 */
typedef struct {
    u128 n;       /**< 对应的 128 位奇数模数 */
    u128 ninv;    /**< n 对 B^2 的正逆元 */
    u128 R2;      /**< B^4 mod n */
    u128 one;     /**< 蒙域 1（B^2 mod n） */
    u128 m1;      /**< 蒙域 -1（n - one） */
    u128 d;       /**< n-1 的奇部 (n-1)>>t */
    mp_slimb_t t; /**< v2(n-1) */
    int ebits;    /**< d 的有效位数 */
} prime_ctx_cache2_t;

struct lmmp_prime_2_ctx_t {
    mp_limb_t lo, hi;
    bool bound;
    lmmp_prime_lucas_mode_t lucas_mode;
    mp_limb_t common_sieved_hint, common_sieved_proven;
    prime_small_info_t current;
    prime_ctx_cache2_t cache;
};

LMMP_IMPL void prime_ctx_enter_2_(lmmp_prime_2_ctx_t* ctx, mp_limb_t lo, mp_limb_t hi);
LMMP_IMPL void prime_ctx_prepare_2_(lmmp_prime_2_ctx_t* ctx, mp_limb_t lo, mp_limb_t hi);
LMMP_IMPL void prime_2_ctx_record_sieved_(lmmp_prime_2_ctx_t* ctx, mp_qlimb_t start_pi, mp_qlimb_t bound);
LMMP_IMPL void prime_2_ctx_record_lucas_(lmmp_prime_2_ctx_t* ctx, int std_ok, int bfw_ok);

static inline void prime_2_ctx_record_sprp_1_(lmmp_prime_2_ctx_t* ctx, mp_limb_t base, bool pass) {
    if (ctx) prime_small_record_(&ctx->current, base, pass);
}

static inline void prime_2_ctx_record_composite_(lmmp_prime_2_ctx_t* ctx) {
    if (ctx == NULL) return;
    ctx->current.result = LMMP_PRIME_COMPOSITE;
}

static inline void prime_2_ctx_record_proven_(lmmp_prime_2_ctx_t* ctx) {
    if (ctx == NULL) return;
    ctx->current.result = LMMP_PRIME_PROVEN;
}

static inline void prime_2_ctx_record_square_(lmmp_prime_2_ctx_t* ctx, bool is_sq) {
    if (ctx == NULL) return;
    ctx->current.is_square = is_sq ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
}

static inline void prime_2_ctx_record_v2_nm1_(lmmp_prime_2_ctx_t* ctx, mp_bitcnt_t v2) {
    if (ctx == NULL) return;
    ctx->current.v2_nm1 = (mp_ssize_t)v2;
}

static inline void prime_2_ctx_record_sprp2_(lmmp_prime_2_ctx_t* ctx, bool pass, int m1) {
    if (ctx == NULL) return;
    ctx->current.sprp2 = pass ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
    if (m1 >= 0) {
        ctx->current.sprp2_m1 = m1 ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
    }
    if (!pass) prime_2_ctx_record_composite_(ctx);
}

/**
 * @brief 计算可以跳过的试除上界，仅用于分派，可能包含未经验证的提示
 */
static inline mp_limb_t prime_2_ctx_effective_sieved_(const lmmp_prime_2_ctx_t* ctx) {
    if (ctx == NULL) return 0;
    mp_limb_t b = ctx->common_sieved_hint;
    if (ctx->current.sieved_premise > b) b = ctx->current.sieved_premise;
    if (ctx->current.sieved_through > b) b = ctx->current.sieved_through;
    return b;
}

/**
 * @brief 判断当前上下文是否选择 BFW 加强版强 Lucas（NULL 默认返回 false 即标准版）
 */
static inline bool prime_2_ctx_want_bfw_(const lmmp_prime_2_ctx_t* ctx) {
    return ctx != NULL && ctx->lucas_mode == LMMP_PRIME_LUCAS_BFW;
}

#endif
