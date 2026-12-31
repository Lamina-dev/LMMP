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

#include "impl/lmmp_macro.h"
#include "impl/trialdiv.h"
#include "prime/is_prime.h"
#include "prime/prime_ctx_2.h"


/*
    2-limb 统一判素入口（不对 n 本身试除，要求输入为奇数）：
      1. n < SWbound：直接走 1.5-limb SW-MR 确定性入口；
      2. n >= SWbound：先跑基底 2 强伪素数测试，再对 n-1 做小素因子试除提取
         n - 1 = F * q（不引入复杂分解）。若满足平方根界 F < q，则按 q 的区间
         使用无试除检验（64 位确定性 / SW / 基底 2 过滤后转伪平方或 GRH-MR）并
         验证 2^F != 1 (mod n)（Pocklington 平方根界定理免 GCD 判素）；
      3. 未触发归约或归约失败（不可由 q 合数判 n 合数）时，复用已算基底 2 结果
         回退到加强版伪平方（<= PS_MAX）或 GRH-MR（> PS_MAX）。
*/

/* trialdiv_blk 第 28 块（下标 0..27）末素数为 1049，恰好用满全部 28 块 */
#ifndef LMMP_IP2_NM1_TRIAL_BOUND
#define LMMP_IP2_NM1_TRIAL_BOUND 1049
#endif

/* 同档位内至少提取出该因子才转入 q（跨档或降出 1.5-limb 窗外时始终转入） */
#ifndef LMMP_IP2_NM1_SAME_TIER_MIN_F
#define LMMP_IP2_NM1_SAME_TIER_MIN_F 4096
#endif

LMMP_STATIC_ASSERT(LMMP_IP2_LL_6N_HI_BOUND < LMMP_IP2_GRH_MIN_HI,
                   "1.5-limb 6n bound must precede GRH minimum hi");
LMMP_STATIC_ASSERT(LMMP_IP2_GRH_MIN_HI < LMMP_IP2_PS_MAX_HI,
                   "GRH minimum must overlap below PS_MAX");

/* 判断当前 (n, q, F) 是否值得切到子问题 q 上完成证明 */
static inline bool ip2_should_try_cofactor(u128 n, u128 q, mp_limb_t F) {
    if (q < LMMP_IP2_SWBOUND) return true;
    if (n > LMMP_IP2_PS_MAX && q <= LMMP_IP2_PS_MAX) return true;
    if (_u128high(n) >= LMMP_IP2_LL_6N_HI_BOUND &&
        _u128high(q) < LMMP_IP2_LL_6N_HI_BOUND) {
        return true;
    }
    return F >= (mp_limb_t)LMMP_IP2_NM1_SAME_TIER_MIN_F;
}

/* 验证 2^F != 1 (mod n)；已知 F >= 2 且 F < q */
static inline bool ip2_pow2_not_one(
    u128 n, mp_limb_t lo, mp_limb_t hi, mp_limb_t F,
    int have_mont, u128 ninv, u128 R2
) {
    lmmp_debug_assert(F >= 2);
    if (F < (mp_limb_t)ip2_bitlen_(n)) return true;
    if (have_mont) {
        int ebits = 64 - lmmp_leading_zeros_(F);
        u128 y = ip2_mont_pow2_((u128)F, ebits, R2, n, ninv);
        u128 one = ip2_mont_to_mont1_(1, R2, n, ninv);
        return y != one;
    }
    return lmmp_ip2_ll_pow2_not_one_(lo, hi, F);
}

/* 对已过基底 2 强测试且 >= SWbound 的候选因子 q 完成确定性证明 */
static inline int ip2_prove_large_q(
    u128 q, mp_limb_t q_lo, mp_limb_t q_hi,
    int q_have_mont, u128 q_ninv, u128 q_R2, int q_m1
) {
    if (q <= LMMP_IP2_PS_MAX) {
        if (q_hi < LMMP_IP2_LL_6N_HI_BOUND) {
            return lmmp_ip2_psquare_ll_(q_lo, q_hi);
        }
        lmmp_debug_assert(q_have_mont);
        return lmmp_ip2_psquare_from_sprp2_(q, q_ninv, q_R2, q_m1);
    }
    lmmp_debug_assert(q_have_mont);
    return lmmp_ip2_grhmr_from_sprp2_(q, q_ninv, q_R2);
}

bool lmmp_is_prime_2_(mp_limb_t lo, mp_limb_t hi, lmmp_prime_2_ctx_t* ctx) {
    lmmp_param_assert(hi > 0);
    lmmp_param_assert((lo & 1) == 1);

    prime_ctx_enter_2_(ctx, lo, hi);
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return false;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return true;
    }

    u128 n = ((u128)hi << 64) | lo;
    if (n < LMMP_IP2_SWBOUND) {
        bool ok = lmmp_ip2_sw_(lo, hi);
        if (ok)
            prime_2_ctx_record_proven_(ctx);
        else
            prime_2_ctx_record_composite_(ctx);
        return ok;
    }

    u128 ninv = 0, R2 = 0;
    int m1 = 0;
    int have_mont = 0;
    if (ctx != NULL && ctx->current.sprp2 != LMMP_PRIME_TRUTH_UNKNOWN) {
        if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_NO) {
            prime_2_ctx_record_composite_(ctx);
            return false;
        }
        m1 = (ctx->current.sprp2_m1 == LMMP_PRIME_TRUTH_YES) ? 1 : 0;
        if (hi >= LMMP_IP2_LL_SPRP2_HI_BOUND || n > LMMP_IP2_PS_MAX) {
            prime_ctx_prepare_2_(ctx, lo, hi);
            ninv = ctx->cache.ninv;
            R2 = ctx->cache.R2;
            have_mont = 1;
        }
    } else if (hi < LMMP_IP2_LL_SPRP2_HI_BOUND) {
        bool pass = lmmp_ip2_ll_sprp2_(lo, hi, &m1);
        prime_2_ctx_record_sprp2_(ctx, pass, m1);
        if (!pass) return false;
    } else {
        if (ctx != NULL) {
            prime_ctx_prepare_2_(ctx, lo, hi);
            ninv = ctx->cache.ninv;
            R2 = ctx->cache.R2;
            u128 y = ip2_mont_pow2_(ctx->cache.d, ctx->cache.ebits, R2, n, ninv);
            bool pass = ip2_mont_sprp_stage2_(
                y, ctx->cache.t, ctx->cache.one, ctx->cache.m1, n, ninv, &m1
            ) != 0;
            prime_2_ctx_record_sprp2_(ctx, pass, m1);
            if (!pass) return false;
        } else {
            if (!lmmp_ip2_mont_sprp2_(lo, hi, &ninv, &R2, &m1)) return false;
        }
        have_mont = 1;
    }
    /* n == 5 (mod 8) 时素数恒有 (2|n) = -1，即 2^((n-1)/2) == -1 (mod n) */
    if ((lo & 7) == 5 && !m1) {
        prime_2_ctx_record_composite_(ctx);
        return false;
    }

    /* 单步 n-1 试除缩减（平方根界 F < q） */
    mp_slimb_t t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    prime_2_ctx_record_v2_nm1_(ctx, (mp_bitcnt_t)t);
    if (t < 64) {
        mp_limb_t q_arr[2] = {_u128low(d), _u128high(d)};
        mp_limb_t f_arr[2] = {(mp_limb_t)1 << t, 0};
        lmmp_trialdiv_2_extract_(q_arr, f_arr, LMMP_IP2_NM1_TRIAL_BOUND);

        u128 q = ((u128)q_arr[1] << 64) | q_arr[0];
        u128 F = ((u128)f_arr[1] << 64) | f_arr[0];
        if (F < q) {
            lmmp_debug_assert(f_arr[1] == 0);
            mp_limb_t F_u64 = (mp_limb_t)F;
            if (ip2_should_try_cofactor(n, q, F_u64)) {
                mp_limb_t q_lo = q_arr[0], q_hi = q_arr[1];
                if (q_hi == 0) {
                    if (lmmp_is_prime_ulong_notrial_(q_lo) &&
                        ip2_pow2_not_one(n, lo, hi, F_u64, have_mont, ninv, R2)) {
                        prime_2_ctx_record_proven_(ctx);
                        return true;
                    }
                } else if (q < LMMP_IP2_SWBOUND) {
                    if (lmmp_ip2_sw_(q_lo, q_hi) &&
                        ip2_pow2_not_one(n, lo, hi, F_u64, have_mont, ninv, R2)) {
                        prime_2_ctx_record_proven_(ctx);
                        return true;
                    }
                } else {
                    /* q >= SWbound：先用无试除基底 2 MR 过滤，再查 2^F != 1 并完成证明 */
                    u128 q_ninv = 0, q_R2 = 0;
                    int q_m1 = 0, q_have_mont = 0, q_pass = 0;
                    if (q_hi < LMMP_IP2_LL_SPRP2_HI_BOUND) {
                        q_pass = lmmp_ip2_ll_sprp2_(q_lo, q_hi, &q_m1);
                    } else {
                        q_pass = lmmp_ip2_mont_sprp2_(q_lo, q_hi, &q_ninv, &q_R2, &q_m1);
                        q_have_mont = 1;
                    }
                    if (q_pass && ((q_lo & 7) != 5 || q_m1) &&
                        ip2_pow2_not_one(n, lo, hi, F_u64, have_mont, ninv, R2) &&
                        ip2_prove_large_q(q, q_lo, q_hi, q_have_mont, q_ninv, q_R2, q_m1) == 1) {
                        prime_2_ctx_record_proven_(ctx);
                        return true;
                    }
                }
            }
        }
    }

    /* 未能由 q 完成归约时，回退判定原数 n */
    if (n <= LMMP_IP2_PS_MAX) {
        int r = hi < LMMP_IP2_LL_6N_HI_BOUND
              ? lmmp_ip2_psquare_ll_(lo, hi)
              : lmmp_ip2_psquare_from_sprp2_(n, ninv, R2, m1);
        /* 短表耗尽仅表示尚缺 -1 见证，此时不能记录合数结论。 */
        bool ok = r < 0 ? lmmp_ip2_psquare_m1_(lo, hi) : r == 1;
        if (ok)
            prime_2_ctx_record_proven_(ctx);
        else
            prime_2_ctx_record_composite_(ctx);
        return ok;
    }
    lmmp_debug_assert(have_mont);
    bool ok = (lmmp_ip2_grhmr_from_sprp2_(n, ninv, R2) == 1);
    if (ok)
        prime_2_ctx_record_proven_(ctx);
    else
        prime_2_ctx_record_composite_(ctx);
    return ok;
}
