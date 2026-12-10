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
#include "numth/is_prime.h"

/*
    1.5-limb sloppy 算术（供 SW-MR 与 2^92 以内基底 2 MR 共用）：
    minv = floor(B^3 / n)，3-limb 中间积 x 的近似商

      q' = mulhi_sloppy(floor(x / B), minv)    满足    q - 5 <= q' <= q

    （q = floor(x / n)：截断倒数欠 4 + mulhi 丢交叉低位欠 1；上侧
    X*minv <= x*B^2/n 保证），故 0 <= x - q'*n < 6n 为非规范剩余：
      - 双 limb 截断算术对其精确（真值非负且 6n < 2^128，回绕减丢的借位无影响）；
      - bit=1 的小基底乘完全免约简：y*b < 6n*41 = 246n < 2^128 装下，
        下一平方 (246n)^2 < 2^182 < B^3 仍在 3-limb 窗内；
      - 基底 2 逢 1 双倍：2y < 12n < 2^128（只要 n < 2^96 / 12，链上平方 (2y)^2 < B^3）。
    链尾经 reduce2_precise 规范化后在普通域比较 1 / n-1。
*/

/* 1.5-limb 窗口契约的编译期兜底（推导见上方注释）：
   基底 2 双倍链 12n < 2^96；小基底乘 246n < 2^128（装 3 limb）；
   SW 上界须落在 GRH 查表的位长 b >= 82 段，且 psi_12 档在其之前。 */
LMMP_STATIC_ASSERT((u128)LMMP_IP2_LL_SPRP2_HI_BOUND * 12 <= ((u128)1 << 32),
                   "12*n must fit 96 bits for the 1.5-limb window");
LMMP_STATIC_ASSERT(LMMP_IP2_SWBOUND * 246 < ((u128)1 << 96), "246*n must fit 3 limbs");
LMMP_STATIC_ASSERT(LMMP_IP2_PSI12 < LMMP_IP2_SWBOUND, "psi_12 must precede the SW bound");
LMMP_STATIC_ASSERT(LMMP_IP2_SWBOUND > ((u128)1 << 81), "SW bound must imply bit length >= 82");

/* minv = floor(B^3 / n)：2^192 除以 n 的商 */
static void ll_small_preinv(u128* minv, u128 n) {
    ulong q[3], nn[4] = {0, 0, 0, 1}, d[2];

    _u128store(d, n);
    lmmp_div_2_(q, nn, 4, d);
    *minv = ((u128)q[1] << 64) | q[0];
}

/* 平方 + sloppy 归约到非规范剩余 < 6n */
static inline void ll_small_sqrmod_sloppy(
    ulong* r1, ulong* r0, ulong a1, ulong a0,
    ulong n1, ulong n0, ulong minv1, ulong minv0
) {
    /* a < 2^96，故 2*a1 与 a1^2 均装入单 limb。两处交叉积只取高位，
       x64 的 mulx 两输出同寄存器时保留高位。 */
#if defined(LMMP_ASM_X64) && !defined(LMMP_SLOPPY_NO_FUSED)
    ulong l, h, t, u;
    __asm__(
        /* 平方，先倍增高 limb */
        "lea  (%[b], %[b]), %[t]      \n\t"
        "imul  %[b], %[b]             \n\t"
        "mulx  %[a], %[l], %[h]       \n\t"
        "mulx  %[t], %[t], %[u]       \n\t"
        "add   %[t], %[h]             \n\t"
        "adc   %[u], %[b]             \n\t"
        /* 近似商 (b, a) */
        "mov   %[h], %[a]             \n\t"
        "mulx  %[v], %[t], %[t]       \n\t"
        "mov   %[b], %[a]             \n\t"
        "mulx  %[w], %[u], %[u]       \n\t"
        "mulx  %[v], %[a], %[b]       \n\t"
        "add   %[t], %[a]             \n\t"
        "adc   $0, %[b]               \n\t"
        "add   %[u], %[a]             \n\t"
        "adc   $0, %[b]               \n\t"
        /* 减去商与模数乘积的低双 limb */
        "imul  %[n], %[b]             \n\t"
        "mov   %[a], %[t]             \n\t"
        "imul  %[m], %[t]             \n\t"
        "mulx  %[n], %[a], %[u]       \n\t"
        "sub   %[a], %[l]             \n\t"
        "sbb   %[u], %[h]             \n\t"
        "sub   %[b], %[h]             \n\t"
        "sub   %[t], %[h]             \n\t"
        : [a] "+&d"(a0), [b] "+&r"(a1), [l] "=&r"(l), [h] "=&r"(h),
          [t] "=&r"(t), [u] "=&r"(u)
        : [n] "r"(n0), [m] "r"(n1), [v] "r"(minv1), [w] "r"(minv0)
        : "cc");
    *r0 = l;
    *r1 = h;
#elif defined(LMMP_ASM_ARM64) && !defined(LMMP_SLOPPY_NO_FUSED)
    ulong l, h, t, u;
    __asm__(
        /* 平方，先倍增高 limb */
        "lsl   %[t], %[b], #1         \n\t"
        "mul   %[l], %[a], %[a]       \n\t"
        "umulh %[h], %[a], %[a]       \n\t"
        "mul   %[u], %[a], %[t]       \n\t"
        "umulh %[a], %[a], %[t]       \n\t"
        "mul   %[b], %[b], %[b]       \n\t"
        "adds  %[h], %[h], %[u]       \n\t"
        "adc   %[b], %[b], %[a]       \n\t"
        /* 近似商 (b, a) */
        "umulh %[t], %[h], %[v]       \n\t"
        "umulh %[u], %[b], %[w]       \n\t"
        "mul   %[a], %[b], %[v]       \n\t"
        "umulh %[b], %[b], %[v]       \n\t"
        "adds  %[a], %[a], %[t]       \n\t"
        "adc   %[b], %[b], xzr        \n\t"
        "adds  %[a], %[a], %[u]       \n\t"
        "adc   %[b], %[b], xzr        \n\t"
        /* 减去商与模数乘积的低双 limb */
        "mul   %[t], %[a], %[n]       \n\t"
        "umulh %[u], %[a], %[n]       \n\t"
        "subs  %[l], %[l], %[t]       \n\t"
        "sbc   %[h], %[h], %[u]       \n\t"
        "msub  %[h], %[a], %[m], %[h] \n\t"
        "msub  %[h], %[b], %[n], %[h] \n\t"
        : [a] "+&r"(a0), [b] "+&r"(a1), [l] "=&r"(l), [h] "=&r"(h),
          [t] "=&r"(t), [u] "=&r"(u)
        : [n] "r"(n0), [m] "r"(n1), [v] "r"(minv1), [w] "r"(minv0)
        : "cc");
    *r0 = l;
    *r1 = h;
#else
    ulong s[3], q[2];
    u128 t;

    _usqr128to192_(a1, a0, s);
    _umulhi128_sloppy_(s[2], s[1], minv1, minv0, q);
    t = _umul128to128_(q[1], q[0], n1, n0);
    _sub_ddmmss(*r1, *r0, s[1], s[0], _u128high(t), _u128low(t));
#endif
}

/* 平方 + 归约到规范剩余 [0, n) */
static inline void ll_small_sqrmod(
    ulong* r1, ulong* r0, ulong a1, ulong a0,
    ulong n1, ulong n0, ulong minv1, ulong minv0
) {
    ll_small_sqrmod_sloppy(r1, r0, a1, a0, n1, n0, minv1, minv0);
    while (*r1 > n1 || (*r1 == n1 && *r0 >= n0))
        _sub_ddmmss(*r1, *r0, *r1, *r0, n1, n0);
}

/* 2-limb 值规范化到 [0, n) */
static inline void ll_small_reduce2_precise(
    ulong* r1, ulong* r0, ulong x1, ulong x0, ulong n1, ulong n0, ulong minv1
) {
    ulong t[2];

    _umullo128x64_(n1, n0, _umul64to64hi_(x1, minv1), t);
    _sub_ddmmss(x1, x0, x1, x0, t[1], t[0]);
    while (x1 > n1 || (x1 == n1 && x0 >= n0))
        _sub_ddmmss(x1, x0, x1, x0, n1, n0);
    *r0 = x0;
    *r1 = x1;
}

/* r = a * b 截断（小基底免约简乘） */
static inline void ll_small_mul1_(ulong* r1, ulong* r0, ulong a1, ulong a0, ulong b) {
    ulong t[2];

    _umullo128x64_(a1, a0, b, t);
    *r0 = t[0];
    *r1 = t[1];
}

static void ll_small_2_powmod(
    ulong y[2], u128 d, int ebits, ulong n1, ulong n0, ulong minv1, ulong minv0
) {
    int k = ebits > 6 ? 6 : ebits;
    int bit;
    ulong r1 = 0, r0 = (ulong)1 << (ulong)(d >> (ebits - k));

    for (bit = ebits - k - 1; bit >= 0; bit--) {
        ll_small_sqrmod_sloppy(&r1, &r0, r1, r0, n1, n0, minv1, minv0);
        if ((d >> bit) & 1) _add_ssaaaa(r1, r0, r1, r0, r1, r0);
    }
    ll_small_reduce2_precise(&y[1], &y[0], r1, r0, n1, n0, minv1);
}

/* 二次探测第二阶段（普通域规范剩余比较）：m1_out 非空时记录 b^((n-1)/2) == -1 (mod n) */
static inline int ll_small_sprp_stage2(
    ulong y1, ulong y0, slong t, ulong nm1_1, ulong nm1_0,
    ulong n1, ulong n0, ulong minv1, ulong minv0, int* m1_out
) {
    if (y1 == 0 && y0 == 1) return 1;
    if (y1 == nm1_1 && y0 == nm1_0) {
        if (m1_out != NULL && t == 1) *m1_out = 1;
        return 1;
    }
    for (slong rem = t - 1; rem > 0; rem--) {
        ll_small_sqrmod(&y1, &y0, y1, y0, n1, n0, minv1, minv0);
        if (y1 == nm1_1 && y0 == nm1_0) {
            if (m1_out != NULL && rem == 1) *m1_out = 1;
            return 1;
        }
    }
    return 0;
}

/* 三基底交错幂 y1 = b1^d, y2 = b2^d, y3 = b3^d */
static void ll_small_powmod_3_(
    ulong y1[2], ulong y2[2], ulong y3[2],
    ulong b1,    ulong b2,    ulong b3,    u128  d, int ebits,
    ulong n1,    ulong n0,    ulong minv1, ulong minv0
) {
    ulong xr1 = 0, xr0, yr1 = 0, yr0, zr1 = 0, zr0;
    int bit;

    if (ebits >= 3) {
        ulong bit1 = (ulong)(d >> (ebits - 2)) & 1;
        ulong bit2 = (ulong)(d >> (ebits - 3)) & 1;

        xr0 = b1 * b1;
        yr0 = b2 * b2;
        zr0 = b3 * b3;
        if (bit1) {
            xr0 *= b1;
            yr0 *= b2;
            zr0 *= b3;
        }
        xr0 = xr0 * xr0;
        yr0 = yr0 * yr0;
        zr0 = zr0 * zr0;
        if (bit2) {
            xr0 *= b1;
            yr0 *= b2;
            zr0 *= b3;
        }
        bit = ebits - 4;
    } else {
        xr0 = b1;
        yr0 = b2;
        zr0 = b3;
        bit = ebits - 2;
    }

    for (; bit >= 0; bit--) {
        ll_small_sqrmod_sloppy(&xr1, &xr0, xr1, xr0, n1, n0, minv1, minv0);
        ll_small_sqrmod_sloppy(&yr1, &yr0, yr1, yr0, n1, n0, minv1, minv0);
        ll_small_sqrmod_sloppy(&zr1, &zr0, zr1, zr0, n1, n0, minv1, minv0);
        if ((d >> bit) & 1) {
            ll_small_mul1_(&xr1, &xr0, xr1, xr0, b1);
            ll_small_mul1_(&yr1, &yr0, yr1, yr0, b2);
            ll_small_mul1_(&zr1, &zr0, zr1, zr0, b3);
        }
    }
    ll_small_reduce2_precise(&y1[1], &y1[0], xr1, xr0, n1, n0, minv1);
    ll_small_reduce2_precise(&y2[1], &y2[0], yr1, yr0, n1, n0, minv1);
    ll_small_reduce2_precise(&y3[1], &y3[0], zr1, zr0, n1, n0, minv1);
}

/* 双基底交错幂（nb == 11 时末尾两基底用） */
static void ll_small_powmod_2ch_(
    ulong y1[2], ulong y2[2], ulong    b1, ulong    b2, u128 d, int ebits,
    ulong    n1, ulong    n0, ulong minv1, ulong minv0
) {
    ulong xr1 = 0, xr0, yr1 = 0, yr0;
    int bit;

    if (ebits >= 3) {
        ulong bit1 = (ulong)(d >> (ebits - 2)) & 1;
        ulong bit2 = (ulong)(d >> (ebits - 3)) & 1;

        xr0 = b1 * b1;
        yr0 = b2 * b2;
        if (bit1) {
            xr0 *= b1;
            yr0 *= b2;
        }
        xr0 = xr0 * xr0;
        yr0 = yr0 * yr0;
        if (bit2) {
            xr0 *= b1;
            yr0 *= b2;
        }
        bit = ebits - 4;
    } else {
        xr0 = b1;
        yr0 = b2;
        bit = ebits - 2;
    }

    for (; bit >= 0; bit--) {
        ll_small_sqrmod_sloppy(&xr1, &xr0, xr1, xr0, n1, n0, minv1, minv0);
        ll_small_sqrmod_sloppy(&yr1, &yr0, yr1, yr0, n1, n0, minv1, minv0);
        if ((d >> bit) & 1) {
            ll_small_mul1_(&xr1, &xr0, xr1, xr0, b1);
            ll_small_mul1_(&yr1, &yr0, yr1, yr0, b2);
        }
    }
    ll_small_reduce2_precise(&y1[1], &y1[0], xr1, xr0, n1, n0, minv1);
    ll_small_reduce2_precise(&y2[1], &y2[0], yr1, yr0, n1, n0, minv1);
}

/* 确定性奇基底 MR（1.5-limb，基底 2 已由调用方做完）：nb 个基底 {3,5,...} 三链交错 */
static int ll_small_is_prime_mr(u128 n, u128 minv, u128 d, int ebits, slong t, int nb) {
    static const uchar bases[12] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};
    ulong n1 = _u128high(n), n0 = _u128low(n);
    ulong minv1 = _u128high(minv), minv0 = _u128low(minv);
    ulong nm1[2], y1[2], y2[2], y3[2];
    int j;

    _sub_ddmmss(nm1[1], nm1[0], n1, n0, 0, 1);

    for (j = 0; j + 3 <= nb; j += 3) {
        ll_small_powmod_3_(y1, y2, y3, bases[j], bases[j + 1], bases[j + 2], d, ebits,
                           n1, n0, minv1, minv0);
        if (!ll_small_sprp_stage2(y1[1], y1[0], t, nm1[1], nm1[0], n1, n0, minv1, minv0, NULL)) return 0;
        if (!ll_small_sprp_stage2(y2[1], y2[0], t, nm1[1], nm1[0], n1, n0, minv1, minv0, NULL)) return 0;
        if (!ll_small_sprp_stage2(y3[1], y3[0], t, nm1[1], nm1[0], n1, n0, minv1, minv0, NULL)) return 0;
    }
    if (nb == 11) {
        ll_small_powmod_2ch_(y1, y2, bases[9], bases[10], d, ebits, n1, n0, minv1, minv0);
        if (!ll_small_sprp_stage2(y1[1], y1[0], t, nm1[1], nm1[0], n1, n0, minv1, minv0, NULL)) return 0;
        if (!ll_small_sprp_stage2(y2[1], y2[0], t, nm1[1], nm1[0], n1, n0, minv1, minv0, NULL)) return 0;
    }
    return 1;
}

bool lmmp_ip2_ll_sprp2_(mp_limb_t lo, mp_limb_t hi, int* m1_out) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1 && hi < LMMP_IP2_LL_SPRP2_HI_BOUND);

    u128 n = ((u128)hi << 64) | lo;
    slong t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    int ebits = ip2_bitlen_(d);

    u128 minv;
    ll_small_preinv(&minv, n);
    ulong minv1 = _u128high(minv), minv0 = _u128low(minv);
    ulong nm1_1, nm1_0, y[2];
    _sub_ddmmss(nm1_1, nm1_0, hi, lo, 0, 1);

    if (m1_out != NULL) *m1_out = 0;
    ll_small_2_powmod(y, d, ebits, hi, lo, minv1, minv0);
    return ll_small_sprp_stage2(y[1], y[0], t, nm1_1, nm1_0, hi, lo, minv1, minv0, m1_out) != 0;
}

int lmmp_is_prime_2_sw_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1);
    u128 n = ((u128)hi << 64) | lo;
    if (n >= LMMP_IP2_SWBOUND) return -1;

    slong t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    int ebits = ip2_bitlen_(d);

    u128 minv;
    ll_small_preinv(&minv, n);
    ulong minv1 = _u128high(minv), minv0 = _u128low(minv);
    ulong nm1_1, nm1_0, y[2];
    _sub_ddmmss(nm1_1, nm1_0, hi, lo, 0, 1);

    ll_small_2_powmod(y, d, ebits, hi, lo, minv1, minv0);
    if (!ll_small_sprp_stage2(y[1], y[0], t, nm1_1, nm1_0, hi, lo, minv1, minv0, NULL)) return 0;

    int nb = n >= LMMP_IP2_PSI12 ? 12 : 11;
    return ll_small_is_prime_mr(n, minv, d, ebits, t, nb) ? 1 : 0;
}
