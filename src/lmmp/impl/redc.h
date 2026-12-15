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

#ifndef LMMP_NUMTH_REDC_H
#define LMMP_NUMTH_REDC_H

#include "impl/longlong.h"
#include "lmmp/lmmpn.h"

/* m 为奇数，inv 为 m 对 B 的正逆元，且 t < m*B。
   t 与 q*m 的低 limb 相等，高 limb 之差落在 (-m,m)。有借位时加回 m。 */
static inline mp_limb_t mont1_redc(u128 t, mp_limb_t m, mp_limb_t inv) {
    mp_limb_t q = _u128low(t) * inv;
    mp_limb_t qh = _u128high((u128)q * m);
    mp_limb_t hi = _u128high(t);
#if defined(LMMP_ASM_X64)
    /* 先加 m，两次减法可并行。第二次减法留下的借位用于选择结果。 */
    mp_limb_t corrected = hi + m;
    __asm__(
        "subq %[qh], %[corrected]\n\t"
        "subq %[qh], %[hi]\n\t"
        "cmovcq %[corrected], %[hi]"
        : [hi] "+&r"(hi), [corrected] "+&r"(corrected)
        : [qh] "r"(qh)
        : "cc");
    return hi;
#elif defined(LMMP_ASM_ARM64)
    mp_limb_t corrected;
    __asm__(
        "subs %[hi], %[hi], %[qh]\n\t"
        "add %[corrected], %[hi], %[m]\n\t"
        "csel %[hi], %[hi], %[corrected], cs"
        : [hi] "+&r"(hi), [corrected] "=&r"(corrected)
        : [qh] "r"(qh), [m] "r"(m)
        : "cc");
    return hi;
#else
    return hi - qh + (hi < qh ? m : 0);
#endif
}

static inline mp_limb_t mont1_mul(mp_limb_t a, mp_limb_t b, mp_limb_t m, mp_limb_t inv) {
    return mont1_redc((u128)a * b, m, inv);
}

/* 归一化模数以计算进蒙域所需的 B^2 mod m。 */
static inline mp_limb_t mont1_R2(mp_limb_t m) {
    mp_bitcnt_t shift = 0;
    clz_shl_u64(m, m, shift);
    return _bpow_preinv_(m, shift, 2, lmmp_inv_1_(m));
}

static inline void mont2_product(u128 a, u128 b, u128* hi, u128* lo) {
#if defined(__clang__) && !defined(LMMP_ASM_ARM64)
    mp_limb_t a0 = _u128low(a), a1 = _u128high(a);
    mp_limb_t b0 = _u128low(b), b1 = _u128high(b);
    u128 p00 = (u128)a0 * b0;
    u128 p01 = (u128)a0 * b1;
    u128 p10 = (u128)a1 * b0;
    u128 p11 = (u128)a1 * b1;
    u128 mid = p01 + p10;
    u128 cm = mid < p01; /* 129 位交叉和进位，属 hi 的第 64 位 */
    u128 l = (mid << 64) + p00;
    u128 cl = l < p00; /* 进位属 hi 的第 0 位 */
    *lo = l;
    *hi = p11 + (mid >> 64) + cl + (cm << 64);
#else
    mp_limb_t u[4];
    _umul128to256_(_u128high(a), _u128low(a), _u128high(b), _u128low(b), u);
    *lo = ((u128)u[1] << 64) | u[0];
    *hi = ((u128)u[3] << 64) | u[2];
#endif
}

/* a^2 -> (hi, lo)：交叉积单次乘法后整体加倍（3 乘法平方） */
static inline void mont2_square(u128 a, u128* hi, u128* lo) {
#if defined(__clang__) && !defined(LMMP_ASM_ARM64)
    mp_limb_t a0 = _u128low(a), a1 = _u128high(a);
    u128 p0 = (u128)a0 * a0;
    u128 m = (u128)a0 * a1; /* 交叉积，加倍后 129 位 */
    u128 p1 = (u128)a1 * a1;
    u128 ml = m << 1;
    u128 mh = m >> 127; /* 加倍进位（0/1），属 hi 的第 64 位 */
    u128 l = (ml << 64) + p0;
    u128 cl = l < p0;
    *lo = l;
    *hi = p1 + (ml >> 64) + cl + (mh << 64);
#else
    mp_limb_t u[4];
    _usqr128to256_(_u128high(a), _u128low(a), u);
    *lo = ((u128)u[1] << 64) | u[0];
    *hi = ((u128)u[3] << 64) | u[2];
#endif
}

/* n 为奇数，ninv 为 n 对 B^2 的正逆元，且 thi < n。
   T = thi*B^2 + tlo 与 q*n 的低半相等。高半减法有借位时加回 n。 */
static inline u128 mont2_redc(u128 thi, u128 tlo, u128 n, u128 ninv) {
    u128 q = tlo * ninv;
    mp_limb_t q0 = _u128low(q), q1 = _u128high(q);
    mp_limb_t n0 = _u128low(n), n1 = _u128high(n);
#if defined(LMMP_ASM_X64) && defined(__GNUC__) && !defined(__clang__)
    mp_limb_t t0 = _u128low(thi), t1 = _u128high(thi);
    mp_limb_t mid, part, cross0, cross1, hi, zero;
    __asm__(/* 用两条进位链分别累计交叉积。 */
            "mulxq %[n0], %[part], %[mid]\n\t"
            "mulxq %[n1], %[part], %[cross0]\n\t"
            "movq %[q1], %[q0]\n\t"
            "xorl %k[zero], %k[zero]\n\t"
            "adcxq %[part], %[mid]\n\t"
            "mulxq %[n0], %[part], %[cross1]\n\t"
            "adoxq %[part], %[mid]\n\t"
            "mulxq %[n1], %[part], %[hi]\n\t"
            "adcxq %[cross0], %[part]\n\t"
            "adoxq %[cross1], %[part]\n\t"
            "adcxq %[zero], %[hi]\n\t"
            "adoxq %[zero], %[hi]\n\t"
            "subq %[part], %[t0]\n\t"
            "sbbq %[hi], %[t1]\n\t"
            "cmovcq %[n0], %[zero]\n\t"
            "movl $0, %k[mid]\n\t"
            "cmovcq %[n1], %[mid]\n\t"
            "addq %[zero], %[t0]\n\t"
            "adcq %[mid], %[t1]"
            : [t0] "+&r"(t0), [t1] "+&r"(t1), [q0] "+&d"(q0), [mid] "=&r"(mid), [part] "=&r"(part),
              [cross0] "=&r"(cross0), [cross1] "=&r"(cross1), [hi] "=&r"(hi), [zero] "=&r"(zero)
            : [q1] "rm"(q1), [n0] "rm"(n0), [n1] "rm"(n1)
            : "cc");
    return ((u128)t1 << 64) | t0;
#elif defined(LMMP_ASM_ARM64)
    mp_limb_t t0 = _u128low(thi), t1 = _u128high(thi);
    mp_limb_t mid, part, hi0, hi1;
    __asm__(/* 第二个 limb 的两次加法只向高半传递进位。 */
            "mul %[mid], %[q0], %[n1]\n\t"
            "umulh %[part], %[q0], %[n0]\n\t"
            "mul %[hi0], %[q1], %[n1]\n\t"
            "umulh %[hi1], %[q1], %[n1]\n\t"
            "adds %[mid], %[mid], %[part]\n\t"
            "umulh %[part], %[q0], %[n1]\n\t"
            "adcs %[hi0], %[hi0], %[part]\n\t"
            "adc %[hi1], %[hi1], xzr\n\t"
            "mul %[part], %[q1], %[n0]\n\t"
            "cmn %[mid], %[part]\n\t"
            "umulh %[part], %[q1], %[n0]\n\t"
            "adcs %[hi0], %[hi0], %[part]\n\t"
            "adc %[hi1], %[hi1], xzr\n\t"
            /* AArch64 的 C 置位表示减法无借位。 */
            "subs %[t0], %[t0], %[hi0]\n\t"
            "sbcs %[t1], %[t1], %[hi1]\n\t"
            "csel %[hi0], xzr, %[n0], cs\n\t"
            "csel %[hi1], xzr, %[n1], cs\n\t"
            "adds %[t0], %[t0], %[hi0]\n\t"
            "adc %[t1], %[t1], %[hi1]"
            : [t0] "+&r"(t0), [t1] "+&r"(t1), [mid] "=&r"(mid), [part] "=&r"(part), [hi0] "=&r"(hi0), [hi1] "=&r"(hi1)
            : [q0] "r"(q0), [q1] "r"(q1), [n0] "r"(n0), [n1] "r"(n1)
            : "cc");
    return ((u128)t1 << 64) | t0;
#else
    u128 cross0 = (u128)q0 * n1, cross1 = (u128)q1 * n0;
    /* q*n 的第二个 limb 等于 tlo 的高 limb。从该值依次减去两个交叉积的低半，
       借位就是逆序恢复的两次加法进位，无需计算 q0*n0。 */
    mp_limb_t mid = _u128high(tlo), rem;
    mp_limb_t h0 = _u128high(cross0) + __builtin_sub_overflow(mid, _u128low(cross0), &rem);
    mp_limb_t h1 = _u128high(cross1) + (rem < _u128low(cross1));
    u128 qh = (u128)q1 * n1 + h0 + h1;
    u128 diff = thi - qh;
    return thi < qh ? diff + n : diff;
#endif
}

static inline u128 mont2_sqr(u128 a, u128 n, u128 ninv) {
    u128 h, l;
    mont2_square(a, &h, &l);
    return mont2_redc(h, l, n, ninv);
}

static inline u128 mont2_mul(u128 a, u128 b, u128 n, u128 ninv) {
    u128 h, l;
    mont2_product(a, b, &h, &l);
    return mont2_redc(h, l, n, ninv);
}

#endif /* LMMP_NUMTH_REDC_H */
