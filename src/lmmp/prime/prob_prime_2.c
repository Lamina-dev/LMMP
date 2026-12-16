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

#include "impl/prime_table.h"
#include "impl/trialdiv.h"
#include "prime/is_prime.h"
#include "prime/prime_ctx.h"


/* (b|A) 二进制算法：A 奇，b < A（移位/比较/减法，几次迭代） */
static inline int jacobi_small(mp_limb_t b, mp_limb_t A) {
    int sign = 1;
    if (b == 0) return 0;
    for (;;) {
        int tz = lmmp_tailing_zeros_(b);
        b >>= tz;
        if ((tz & 1) && ((A & 7) == 3 || (A & 7) == 5)) sign = -sign;
        if (b == 1) return sign;
        if (b < A) {
            mp_limb_t s = b;
            b = A;
            A = s;
            if ((b & 3) == 3 && (A & 3) == 3) sign = -sign;
        }
        b -= A;
        if (b == 0) return 0;
    }
}

/*
    (±Dabs|n)：Dabs 奇（uint 范围），n 128 位奇。n 的 2 个 limb 逐个经模乘链对 A 取模
    （r = (r*(B mod A) + limb) mod A，全程 64 位），再经二次互反律
    (A|n) = (n|A)*(-1)^(((A-1)/2)((n-1)/2)) 归结到 jacobi_small；
    D 为负时乘 (-1|n) 因子。gcd(|D|,n)>1 返回 0
*/
static inline int jacobi_D(mp_hlimb_t Dabs, int Dneg, u128 n) {
    mp_limb_t A = Dabs;
    mp_limb_t Bm = (mp_limb_t)-1 % A + 1;
    mp_limb_t b;
    int sign = 1;
    if (Bm >= A) Bm -= A; /* Bm = 2^64 mod A */
    b = _u128high(n) % A;
    b = (b * Bm + _u128low(n) % A) % A;
    if ((A & 3) == 3 && (_u128low(n) & 3) == 3) sign = -sign;
    sign *= jacobi_small(b, A);
    if (sign == 0) return 0;
    if (Dneg && (_u128low(n) & 3) == 3) sign = -sign;
    return sign;
}

/* 预计算 REDC 所需的逆元，并取 [nn,5] 除以 n 的余数作为 R2。 */
void lmmp_ip2_mont_preinv_(u128* ninv, u128* R2, u128 n) {
    mp_limb_t i2[2], q[4], nn[5] = {0, 0, 0, 0, 1};
    mp_limb_t n2[2];

    i2[0] = _u128low(n);
    i2[1] = _u128high(n);
    n2[0] = i2[0];
    n2[1] = i2[1];
    lmmp_binvert_2_(i2, i2);
    lmmp_div_2_(q, nn, 5, n2);
    *ninv = ((u128)i2[1] << 64) | i2[0];
    *R2 = ((u128)n2[1] << 64) | n2[0];
}

static inline int is_square_2(u128 n) {
    mp_limb_t hi = _u128high(n), lo = _u128low(n);
    mp_limb_t src[2], rr[2], r;
    lmmp_debug_assert(hi != 0);
    int nsh = lmmp_leading_zeros_(hi) / 2;
    if (nsh) {
        mp_limb_t limbs[2] = {lo, hi};
        lmmp_shl_(src, limbs, 2, 2 * nsh);
    } else {
        src[0] = lo;
        src[1] = hi;
    }
    r = lmmp_sqrt_2_(rr, src) >> nsh;
    return (u128)r * r == n;
}

/*
    ============ 强 Lucas-Selfridge 测试（V-only 阶梯） ============

    Selfridge 方法 A：P = 1，Q = (1-D)/4，D 取 5, -7, 9, -11, ... 中
    首个 (D|n) = -1 者；A* 脆弱区绕行——首候选 D=5 命中时改参数化
    (P,Q)=(1,1/5)（(5,5) 的 V/P^m 归一化像），使全部输入脱离 Q≡±1
    脆弱区。V 阶梯递推（蒙域）：
      V_{2k}   = V_k^2 - 2Q^k
      V_{2k+1} = V_k*V_{k+1} - Q^k
      V_{2k+2} = V_{k+1}^2 - 2Q^{k+1}
    判据（与标准 U/V 强 Lucas 测试精确一致）：
      U_d = 0（经 2V_{d+1} = V_d 检出），或 V_{d*2^r} = 0（0 <= r < s），d*2^s = n+1。
    判据命中后再叠加 BFW vpsp 与 Q-Euler 两项强化检查。通过返回 1；判定合数返回 0
*/
/*
    2 limb 强 Lucas-Selfridge 内核（V-only 阶梯）：
    use_astar 控制 D=5 时是否改用 (P,Q)=(1,1/5) 规避脆弱区；
    分别输出标准强 Lucas（std_ok_out，开启 A* 且 D=5 时置 -1 避免污染标准版）、
    BFW 强化版（bfw_ok_out）与完全平方检测结果（is_sq_out）。
*/
static void mont2_lucas_core_(
    u128 n, u128 ninv, u128 R2, bool use_astar,
    int* std_ok_out, int* bfw_ok_out, int* is_sq_out
) {
    u128 one, Qm, Qk, Qk1, Vk, Vk1, d, u, w, r;
    mp_slimb_t s, i;
    int j, Dneg;
    mp_hlimb_t Dabs, Qabs;
    int is_sq = -1;

    Dabs = 5;
    Dneg = 0;
    for (;;) {
        j = jacobi_D(Dabs, Dneg, n);
        if (j == 0) {
            *std_ok_out = 0;
            *bfw_ok_out = 0;
            *is_sq_out = is_sq;
            return;
        }
        if (j == -1) break;
        Dabs += 2;
        Dneg ^= 1;
        if (Dabs == 17) {
            is_sq = is_square_2(n) ? 1 : 0;
            if (is_sq) {
                *std_ok_out = 0;
                *bfw_ok_out = 0;
                *is_sq_out = 1;
                return;
            }
        }
    }
    if (is_sq < 0) is_sq = 0;
    *is_sq_out = is_sq;

    Qabs = Dneg ? (Dabs + 1) / 4 : (Dabs - 1) / 4;
    d = ip2_factor_2adic_(n + 1, &s);

    one = ip2_mont_to_mont1_(1, R2, n, ninv);
    bool astar_active = use_astar && (Dabs == 5 && !Dneg);
    if (astar_active) {
        static const mp_byte_t kt[5] = {0, 4, 2, 3, 1};
        static const u128 inv5 =
            (((u128)0xcccccccccccccccc) << 64) | 0xcccccccccccccccd; /* 5^{-1} mod 2^128 */
        mp_limb_t r5 = (_u128low(n) % 5 + _u128high(n) % 5) % 5;
        u128 q = (((u128)kt[r5]) * n + 1) * inv5;
        Qm = ip2_mont_to_mont2_(q, R2, n, ninv);
    } else {
        Qm = ip2_mont_to_mont1_(Qabs, R2, n, ninv);
        if (!Dneg) Qm = ip2_mont_neg_(Qm, n);
    }

    Vk = one;
    Vk1 = ip2_mont_sub_(one, ip2_mont_dbl_(Qm, n), n);
    Qk = Qm;
    Qk1 = mont2_sqr(Qm, n, ninv);

    for (i = ip2_bitlen_(d) - 2; i >= 0; i--) {
        if ((d >> i) & 1) {
            u = mont2_mul(Vk, Vk1, n, ninv);
            w = mont2_sqr(Vk1, n, ninv);
            r = ip2_mont_dbl_(Qk1, n);
            Vk = ip2_mont_sub_(u, Qk, n);
            Vk1 = ip2_mont_sub_(w, r, n);
            Qk = mont2_mul(Qk, Qk1, n, ninv);
            Qk1 = mont2_sqr(Qk1, n, ninv);
        } else {
            u = mont2_sqr(Vk, n, ninv);
            w = mont2_mul(Vk, Vk1, n, ninv);
            r = ip2_mont_dbl_(Qk, n);
            Vk = ip2_mont_sub_(u, r, n);
            Vk1 = ip2_mont_sub_(w, Qk, n);
            w = mont2_sqr(Qk, n, ninv);
            Qk1 = mont2_mul(w, Qm, n, ninv);
            Qk = w;
        }
    }

    int hit = (Vk == 0) | (ip2_mont_dbl_(Vk1, n) == Vk);
    u = mont2_sqr(Vk, n, ninv);
    for (s--; s > 0; s--) {
        r = ip2_mont_dbl_(Qk, n);
        Vk = ip2_mont_sub_(u, r, n);
        Qk = mont2_sqr(Qk, n, ninv);
        u = mont2_sqr(Vk, n, ninv);
        if (Vk == 0) hit = 1;
    }

    int bfw_ok = 0;
    if (hit) {
        bfw_ok = 1;
        if (ip2_mont_sub_(u, ip2_mont_dbl_(Qk, n), n) != ip2_mont_dbl_(Qm, n)) bfw_ok = 0;
        if (Qk != Qm && Qk != ip2_mont_neg_(Qm, n)) bfw_ok = 0;
    }

    *std_ok_out = astar_active ? -1 : hit;
    *bfw_ok_out = bfw_ok;
}

u128 lmmp_ip2_mont_pow2_ctx_(ip2_small_ctx* ctx, u128 exp, int ebits) {
    u128 n = ctx->n;
    lmmp_ip2_mont_preinv_(&ctx->ninv, &ctx->R2, n);
    ctx->one = ip2_mont_to_mont1_(1, ctx->R2, n, ctx->ninv);
    ctx->m_1 = ip2_mont_to_mont2_(n - 1, ctx->R2, n, ctx->ninv);
    return ip2_mont_pow2_(exp, ebits, ctx->R2, n, ctx->ninv);
}

bool lmmp_ip2_mont_sprp2_cyc_(
    ip2_small_ctx* ctx, u128 d, int ebits, mp_slimb_t t, int cap_j, u128* y_out, int* k_out
) {
    u128 n = ctx->n;
    u128 y = lmmp_ip2_mont_pow2_ctx_(ctx, d, ebits);
    if (cap_j == 0) {
        return ip2_mont_sprp_stage2_(y, t, ctx->one, ctx->m_1, n, ctx->ninv, NULL) != 0;
    }
    return ip2_mont_sprp_stage2_cyc_(
               y, t, cap_j, ctx->one, ctx->m_1, n, ctx->ninv, y_out, k_out
           ) != 0;
}

bool lmmp_ip2_mont_sprp2_(mp_limb_t lo, mp_limb_t hi, u128* ninv_out, u128* R2_out, int* m1_out) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1);

    u128 n = ((u128)hi << 64) | lo;
    u128 nm1 = n - 1;
    mp_slimb_t t;
    u128 d = ip2_factor_2adic_(nm1, &t);
    int ebits = ip2_bitlen_(d);

    u128 ninv, R2, one, m_1, y;
    lmmp_ip2_mont_preinv_(&ninv, &R2, n);
    if (ninv_out != NULL) *ninv_out = ninv;
    if (R2_out != NULL) *R2_out = R2;
    if (m1_out != NULL) *m1_out = 0;

    one = ip2_mont_to_mont1_(1, R2, n, ninv);
    m_1 = ip2_mont_to_mont2_(nm1, R2, n, ninv);
    y = ip2_mont_pow2_(d, ebits, R2, n, ninv);
    return ip2_mont_sprp_stage2_(y, t, one, m_1, n, ninv, m1_out) != 0;
}

/* 2 limb 蒙域模幂：bm^d（蒙域表示，ebits 为 d 的有效位数） */
static inline u128 ip2_mont_pow_u128_(
    u128 bm, u128 d, int ebits, u128 n, u128 ninv, u128 one
) {
    u128 v = one;
    for (int bit = ebits - 1; bit >= 0; bit--) {
        v = mont2_sqr(v, n, ninv);
        if ((d >> bit) & 1) v = mont2_mul(v, bm, n, ninv);
    }
    return v;
}

bool lmmp_sprp_test_2_1_(mp_limb_t lo, mp_limb_t hi, mp_limb_t base, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(hi > 0);
    lmmp_param_assert((lo & 1) == 1);
    lmmp_param_assert(base >= 2);

    prime_ctx_enter_2_(ctx, lo, hi);
    if (ctx != NULL) {
        int cached = lmmp_prime_ctx_query_sprp_1_(ctx, base);
        if (cached != LMMP_PRIME_TRUTH_UNKNOWN) return cached == LMMP_PRIME_TRUTH_YES;
    }

    u128 n = ((u128)hi << 64) | lo;
    if (base == 2 && hi < LMMP_IP2_LL_SPRP2_HI_BOUND &&
        (ctx == NULL || ctx->cache.tier != 2 || ctx->cache.c2.n != n)) {
        int m1 = 0;
        bool pass = lmmp_ip2_ll_sprp2_(lo, hi, &m1);
        prime_ctx_record_sprp2_(ctx, pass, m1);
        return pass;
    }

    u128 ninv, R2, one, m_1, d;
    mp_slimb_t t;
    int ebits;
    if (ctx != NULL) {
        prime_ctx_prepare_2_(ctx, lo, hi);
        ninv = ctx->cache.c2.ninv;
        R2 = ctx->cache.c2.R2;
        one = ctx->cache.c2.one;
        m_1 = ctx->cache.c2.m1;
        d = ctx->cache.c2.d;
        t = ctx->cache.c2.t;
        ebits = ctx->cache.c2.ebits;
    } else {
        lmmp_ip2_mont_preinv_(&ninv, &R2, n);
        one = ip2_mont_to_mont1_(1, R2, n, ninv);
        m_1 = ip2_mont_to_mont2_(n - 1, R2, n, ninv);
        d = ip2_factor_2adic_(n - 1, &t);
        ebits = ip2_bitlen_(d);
    }

    u128 y = (base == 2)
           ? ip2_mont_pow2_(d, ebits, R2, n, ninv)
           : ip2_mont_pow_u128_(ip2_mont_to_mont1_(base, R2, n, ninv), d, ebits, n, ninv, one);
    int m1 = 0;
    bool pass = ip2_mont_sprp_stage2_(y, t, one, m_1, n, ninv, base == 2 ? &m1 : NULL) != 0;
    if (base == 2)
        prime_ctx_record_sprp2_(ctx, pass, m1);
    else
        prime_ctx_record_sprp_1_(ctx, base, pass);
    return pass;
}

bool lmmp_sprp_test_2_(mp_limb_t lo, mp_limb_t hi, mp_limb_t blo, mp_limb_t bhi, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(hi > 0);
    lmmp_param_assert((lo & 1) == 1);
    u128 n = ((u128)hi << 64) | lo;
    u128 b = ((u128)bhi << 64) | blo;
    lmmp_param_assert(b >= 2);
    lmmp_param_assert(b <= n - 2);

    if (bhi == 0) return lmmp_sprp_test_2_1_(lo, hi, blo, ctx);

    prime_ctx_enter_2_(ctx, lo, hi);
    u128 ninv, R2, one, m_1, d;
    mp_slimb_t t;
    int ebits;
    if (ctx != NULL) {
        prime_ctx_prepare_2_(ctx, lo, hi);
        ninv = ctx->cache.c2.ninv;
        R2 = ctx->cache.c2.R2;
        one = ctx->cache.c2.one;
        m_1 = ctx->cache.c2.m1;
        d = ctx->cache.c2.d;
        t = ctx->cache.c2.t;
        ebits = ctx->cache.c2.ebits;
    } else {
        lmmp_ip2_mont_preinv_(&ninv, &R2, n);
        one = ip2_mont_to_mont1_(1, R2, n, ninv);
        m_1 = ip2_mont_to_mont2_(n - 1, R2, n, ninv);
        d = ip2_factor_2adic_(n - 1, &t);
        ebits = ip2_bitlen_(d);
    }

    u128 bm = ip2_mont_to_mont2_(b, R2, n, ninv);
    u128 y = ip2_mont_pow_u128_(bm, d, ebits, n, ninv, one);
    bool pass = ip2_mont_sprp_stage2_(y, t, one, m_1, n, ninv, NULL) != 0;
    if (!pass) prime_ctx_record_composite_(ctx);
    return pass;
}

bool lmmp_strong_lucas_test_2_(mp_limb_t lo, mp_limb_t hi, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(hi > 0);
    lmmp_param_assert((lo & 1) == 1);

    prime_ctx_enter_2_(ctx, lo, hi);
    bool want_bfw = prime_ctx_want_bfw_(ctx);
    if (ctx != NULL) {
        int cached = want_bfw ? ctx->current.lucas_bfw : ctx->current.lucas_std;
        if (cached != LMMP_PRIME_TRUTH_UNKNOWN) return cached == LMMP_PRIME_TRUTH_YES;
    }

    u128 n = ((u128)hi << 64) | lo;
    u128 ninv, R2;
    if (ctx != NULL) {
        prime_ctx_prepare_2_(ctx, lo, hi);
        ninv = ctx->cache.c2.ninv;
        R2 = ctx->cache.c2.R2;
    } else {
        lmmp_ip2_mont_preinv_(&ninv, &R2, n);
    }

    int std_ok = -1, bfw_ok = -1, is_sq = -1;
    mont2_lucas_core_(n, ninv, R2, false, &std_ok, &bfw_ok, &is_sq);
    if (is_sq >= 0) prime_ctx_record_square_(ctx, is_sq != 0);
    prime_ctx_record_lucas_(ctx, std_ok, bfw_ok);
    return want_bfw ? (bfw_ok != 0) : (std_ok != 0);
}

int lmmp_prob_prime_2_(mp_limb_t lo, mp_limb_t hi, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(hi > 0);
    prime_ctx_enter_2_(ctx, lo, hi);

    if ((lo & 1) == 0) {
        prime_ctx_record_composite_(ctx);
        return LMMP_PRIME_COMPOSITE;
    }
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return LMMP_PRIME_COMPOSITE;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return LMMP_PRIME_PROVEN;
        if (ctx->current.has_probable) return LMMP_PRIME_PROBABLE;
    }

    mp_limb_t eff = prime_ctx_effective_sieved_(ctx);
    if (eff < 137) {
        bool hit = (eff < 3)
                 ? (!ip2_trial_3_137_(lo, hi))
                 : lmmp_trialdiv_2_range_(lo, hi, lmmp_prime_cnt16_((mp_qlimb_t)eff), 137);
        if (hit) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        prime_ctx_record_sieved_verified_(ctx, 137);
    }

    u128 n = ((u128)hi << 64) | lo;
    u128 ninv, R2;
    if (ctx != NULL) {
        if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_NO) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_UNKNOWN) {
            if (hi < LMMP_IP2_LL_SPRP2_HI_BOUND) {
                int m1 = 0;
                bool pass = lmmp_ip2_ll_sprp2_(lo, hi, &m1);
                prime_ctx_record_sprp2_(ctx, pass, m1);
                if (!pass) return LMMP_PRIME_COMPOSITE;
                prime_ctx_prepare_2_(ctx, lo, hi);
            } else {
                prime_ctx_prepare_2_(ctx, lo, hi);
                u128 y = ip2_mont_pow2_(ctx->cache.c2.d, ctx->cache.c2.ebits, ctx->cache.c2.R2, n, ctx->cache.c2.ninv);
                int m1 = 0;
                bool pass = ip2_mont_sprp_stage2_(
                    y, ctx->cache.c2.t, ctx->cache.c2.one, ctx->cache.c2.m1, n, ctx->cache.c2.ninv, &m1
                ) != 0;
                prime_ctx_record_sprp2_(ctx, pass, m1);
                if (!pass) return LMMP_PRIME_COMPOSITE;
            }
        } else {
            prime_ctx_prepare_2_(ctx, lo, hi);
        }
        ninv = ctx->cache.c2.ninv;
        R2 = ctx->cache.c2.R2;
    } else {
        if (hi < LMMP_IP2_LL_SPRP2_HI_BOUND) {
            if (!lmmp_ip2_ll_sprp2_(lo, hi, NULL)) return LMMP_PRIME_COMPOSITE;
            lmmp_ip2_mont_preinv_(&ninv, &R2, n);
        } else {
            if (!lmmp_ip2_mont_sprp2_(lo, hi, &ninv, &R2, NULL)) return LMMP_PRIME_COMPOSITE;
        }
    }

    if (ctx != NULL && ctx->current.lucas_bfw != LMMP_PRIME_TRUTH_UNKNOWN) {
        if (ctx->current.lucas_bfw == LMMP_PRIME_TRUTH_NO) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
    } else {
        int std_ok = -1, bfw_ok = -1, is_sq = -1;
        mont2_lucas_core_(n, ninv, R2, true, &std_ok, &bfw_ok, &is_sq);
        if (is_sq >= 0) prime_ctx_record_square_(ctx, is_sq != 0);
        prime_ctx_record_lucas_(ctx, std_ok, bfw_ok);
        if (!bfw_ok) return LMMP_PRIME_COMPOSITE;
    }

    prime_ctx_record_probable_(
        ctx,
        ctx ? ctx->effort : LMMP_PRIME_EFFORT_DEFAULT,
        ctx ? ctx->source : LMMP_PRIME_SOURCE_GENERAL
    );
    return LMMP_PRIME_PROBABLE;
}
