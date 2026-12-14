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

#include "numth/is_prime.h"


/* (b|A) 二进制算法：A 奇，b < A（移位/比较/减法，几次迭代） */
static inline int jacobi_small(ulong b, ulong A) {
    int sign = 1;
    if (b == 0) return 0;
    for (;;) {
        int tz = lmmp_tailing_zeros_(b);
        b >>= tz;
        if ((tz & 1) && ((A & 7) == 3 || (A & 7) == 5)) sign = -sign;
        if (b == 1) return sign;
        if (b < A) {
            ulong s = b;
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
static inline int jacobi_D(uint Dabs, int Dneg, u128 n) {
    ulong A = Dabs;
    ulong Bm = (ulong)-1 % A + 1;
    ulong b;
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

/*
    基底 2 专用幂 y = 2^d（蒙域）：指数最高 k 位（k <= 6）对应的 2^t
   （t < 2^6，普通域一次移位）经一次 REDC 跳启动，其后逐位平方，
   逢 1 蒙域加倍。ebits = d 的有效位数
*/
static u128 mont2_powmod_2_(u128 d, int ebits, u128 R2, u128 n, u128 ninv) {
    int k = ebits > 6 ? 6 : ebits;
    int bit;
    u128 v = ip2_mont_to_mont1_((ulong)1 << (ulong)(d >> (ebits - k)), R2, n, ninv);
    for (bit = ebits - k - 1; bit >= 0; bit--) {
        v = mont2_sqr(v, n, ninv);
        if ((d >> bit) & 1) v = ip2_mont_dbl_(v, n);
    }
    return v;
}

/* 预计算 REDC 所需的逆元，并取 [nn,5] 除以 n 的余数作为 R2。 */
void lmmp_ip2_mont_preinv_(u128* ninv, u128* R2, u128 n) {
    ulong i2[2], q[4], nn[5] = {0, 0, 0, 0, 1};
    ulong n2[2];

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
    ulong hi = _u128high(n), lo = _u128low(n);
    ulong src[2], rr[2], r;
    lmmp_debug_assert(hi != 0);
    int nsh = lmmp_leading_zeros_(hi) / 2;
    if (nsh) {
        ulong limbs[2] = {lo, hi};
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
static int mont2_lucas_strong_(u128 n, u128 ninv, u128 R2) {
    u128 one, Qm, Qk, Qk1, Vk, Vk1, d, u, w, r;
    slong s, i;
    int j, Dneg;
    uint Dabs, Qabs;

    Dabs = 5;
    Dneg = 0;
    for (;;) {
        j = jacobi_D(Dabs, Dneg, n);
        if (j == 0) return 0;
        if (j == -1) break;
        Dabs += 2;
        Dneg ^= 1;
        if (Dabs == 17 && is_square_2(n)) return 0;
    }

    Qabs = Dneg ? (Dabs + 1) / 4 : (Dabs - 1) / 4;
    d = ip2_factor_2adic_(n + 1, &s);

    one = ip2_mont_to_mont1_(1, R2, n, ninv);
    if (Dabs == 5 && !Dneg) {
        static const uchar kt[5] = {0, 4, 2, 3, 1};
        static const u128 inv5 =
            (((u128)0xcccccccccccccccc) << 64) | 0xcccccccccccccccd; /* 5^{-1} mod 2^128 */
        ulong r5 = (_u128low(n) % 5 + _u128high(n) % 5) % 5;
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
    if (!hit) return 0;
    if (ip2_mont_sub_(u, ip2_mont_dbl_(Qk, n), n) != ip2_mont_dbl_(Qm, n)) return 0;
    if (Qk != Qm && Qk != ip2_mont_neg_(Qm, n)) return 0;
    return 1;
}

u128 lmmp_ip2_mont_pow2_ctx_(ip2_small_ctx* ctx, u128 exp, int ebits) {
    u128 n = ctx->n;
    lmmp_ip2_mont_preinv_(&ctx->ninv, &ctx->R2, n);
    ctx->one = ip2_mont_to_mont1_(1, ctx->R2, n, ctx->ninv);
    ctx->m_1 = ip2_mont_to_mont2_(n - 1, ctx->R2, n, ctx->ninv);
    return mont2_powmod_2_(exp, ebits, ctx->R2, n, ctx->ninv);
}

bool lmmp_ip2_mont_sprp2_cyc_(
    ip2_small_ctx* ctx, u128 d, int ebits, slong t, int cap_j, u128* y_out, int* k_out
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
    slong t;
    u128 d = ip2_factor_2adic_(nm1, &t);
    int ebits = ip2_bitlen_(d);

    u128 ninv, R2, one, m_1, y;
    lmmp_ip2_mont_preinv_(&ninv, &R2, n);
    if (ninv_out != NULL) *ninv_out = ninv;
    if (R2_out != NULL) *R2_out = R2;
    if (m1_out != NULL) *m1_out = 0;

    one = ip2_mont_to_mont1_(1, R2, n, ninv);
    m_1 = ip2_mont_to_mont2_(nm1, R2, n, ninv);
    y = mont2_powmod_2_(d, ebits, R2, n, ninv);
    return ip2_mont_sprp_stage2_(y, t, one, m_1, n, ninv, m1_out) != 0;
}

int lmmp_prob_prime_2_notrial_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0);
    if ((lo & 1) == 0) return 0;

    u128 n = ((u128)hi << 64) | lo;
    u128 ninv, R2;
    if (hi < LMMP_IP2_LL_SPRP2_HI_BOUND) {
        if (!lmmp_ip2_ll_sprp2_(lo, hi, NULL)) return 0;
        lmmp_ip2_mont_preinv_(&ninv, &R2, n);
    } else {
        if (!lmmp_ip2_mont_sprp2_(lo, hi, &ninv, &R2, NULL)) return 0;
    }
    return mont2_lucas_strong_(n, ninv, R2) ? 2 : 0;
}

int lmmp_prob_prime_2_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0);
    if ((lo & 1) == 0) return 0;
    if (!ip2_trial_3_137_(lo, hi)) return 0;
    return lmmp_prob_prime_2_notrial_(lo, hi);
}
