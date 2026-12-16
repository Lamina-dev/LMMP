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

#ifndef LMMP_IMPL_JACOBI_H
#define LMMP_IMPL_JACOBI_H

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

/*
    单 limb 正奇数模数下的 Jacobi 符号 (a | b)，已知 0 <= a < b 且 b > 1 为奇数；
    s 的 bit 1 记录已有符号翻转（0 表示 +1，2 表示 -1）。
*/
static inline int lmmp_jacobi_11_small_s_(mp_limb_t a, mp_limb_t b, int s) {
    lmmp_debug_assert(b > 1);
    lmmp_debug_assert((b & 1) == 1);
    lmmp_debug_assert(a < b);
    if (a == 0) return 0;
    if ((b >> 4) >= a) {
        int tz = lmmp_tailing_zeros_(a);
        a >>= tz;
        if (tz & 1) s ^= (int)(b ^ (b >> 1));
        if (a == 1) return 1 - (s & 2);
        s ^= (int)(a & b);
        mp_limb_t nb = a;
        a = b % a;
        b = nb;
        if (a == 0) return 0;
    }
    for (;;) {
        int tz = lmmp_tailing_zeros_(a);
        a >>= tz;
        if (tz & 1) s ^= (int)(b ^ (b >> 1));
        if (a == 1) return 1 - (s & 2);
        if (a == b) return 0;
        mp_limb_t t = a - b;
        mp_limb_t m = -(mp_limb_t)(a < b);
        s ^= (int)(m & a & b);
        b += m & t;
        a = (t ^ m) - m;
    }
}

/**
 * @brief 双 limb 无符号数 [ap,2] 模单 limb 正整数 b 的余数
 */
static inline mp_limb_t lmmp_jacobi_mod_2_1_(mp_srcptr ap, mp_limb_t b) {
    mp_limb_t hi = ap[1];
    if (hi >= b) hi %= b;
    mp_limb_t r;
    (void)_udiv128by64to64_(hi, ap[0], b, &r);
    return r;
}

/**
 * @brief 内部接口：单 limb 无符号分子对多 limb 正奇数的 Jacobi 符号 (a | [bp,bn])
 * @param a 分子（无符号单 limb）
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值（[-1|0|1]）
 */
static inline int lmmp_jacobi_1n_(mp_limb_t a, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(bn > 0);
    lmmp_param_assert(bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (a == 0) return 0;
    if (bn == 1) return lmmp_jacobi_11_(a, bp[0]);

    int tz = lmmp_tailing_zeros_(a);
    a >>= tz;
    int s = (tz & 1) ? (int)(bp[0] ^ (bp[0] >> 1)) : 0;
    if (a == 1) return 1 - (s & 2);

    s ^= (int)(a & bp[0]);
    mp_limb_t r = (bn == 2) ? lmmp_jacobi_mod_2_1_(bp, a) : lmmp_mod_1_(bp, bn, a);
    return lmmp_jacobi_11_small_s_(r, a, s);
}

/**
 * @brief 内部接口：单 limb 有符号分子对多 limb 正奇数的 Jacobi 符号 (a | [bp,bn])
 * @param a 分子（有符号单 limb）
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值（[-1|0|1]）
 */
static inline int lmmp_jacobi_s1n_(mp_slimb_t a, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(bn > 0);
    lmmp_param_assert(bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (a == 0) return 0;
    if (bn == 1) return lmmp_jacobi_s11_(a, bp[0]);

    int s;
    mp_limb_t ua;
    if (a < 0) {
        s = (int)bp[0]; /* (-1 | b) = -1 当且仅当 b ≡ 3 (mod 4) */
        ua = 0 - (mp_limb_t)a;
    } else {
        s = 0;
        ua = (mp_limb_t)a;
    }

    int tz = lmmp_tailing_zeros_(ua);
    ua >>= tz;
    if (tz & 1) s ^= (int)(bp[0] ^ (bp[0] >> 1));
    if (ua == 1) return 1 - (s & 2);

    s ^= (int)(ua & bp[0]);
    mp_limb_t r = (bn == 2) ? lmmp_jacobi_mod_2_1_(bp, ua) : lmmp_mod_1_(bp, bn, ua);
    return lmmp_jacobi_11_small_s_(r, ua, s);
}

/**
 * @brief 内部接口：双 limb 无符号分子对多 limb 正奇数的 Jacobi 符号 ([ap,2] | [bp,bn])
 * @param ap 分子指针（长度为 2 个 limb）
 * @param bp 分母指针（长度为 bn 个 limb）
 * @param bn 分母的 limb 长度
 * @warning ap!=NULL, ap[1]!=0, bp!=NULL, bn>0, bp[bn-1]!=0, bp[0]%2==1, (bn>1 || bp[0]>1)
 * @return Jacobi 符号值（[-1|0|1]）
 */
static inline int lmmp_jacobi_2n_(mp_srcptr ap, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(ap != NULL);
    lmmp_param_assert(ap[1] != 0);
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(bn > 0);
    lmmp_param_assert(bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    mp_limb_t a0 = ap[0], a1 = ap[1];
    int tz = a0 ? lmmp_tailing_zeros_(a0) : (64 + lmmp_tailing_zeros_(a1));
    if (tz) {
        if (tz < 64) {
            a0 = (a0 >> tz) | (a1 << (64 - tz));
            a1 >>= tz;
        } else {
            a0 = a1 >> (tz - 64);
            a1 = 0;
        }
    }
    int s = (tz & 1) ? (int)(bp[0] ^ (bp[0] >> 1)) : 0;

    if (a1 == 0) {
        if (a0 == 1) return 1 - (s & 2);
        s ^= (int)(a0 & bp[0]);
        mp_limb_t r = (bn == 1) ? (bp[0] % a0) : (bn == 2) ? lmmp_jacobi_mod_2_1_(bp, a0) : lmmp_mod_1_(bp, bn, a0);
        return lmmp_jacobi_11_small_s_(r, a0, s);
    }

    s ^= (int)(a0 & bp[0]);
    mp_limb_t a_odd[2] = {a0, a1};
    int j;
    if (bn == 1) {
        mp_limb_t b2[2] = {bp[0], 0};
        j = lmmp_jacobi_22_(b2, a_odd);
    } else if (bn == 2) {
        j = lmmp_jacobi_22_(bp, a_odd);
    } else {
        j = lmmp_jacobi_2_(bp, bn, a_odd);
    }
    return (s & 2) ? -j : j;
}

/*
    欧几里得 Jacobi 5-bit 状态机（Möller-Schönhage）：
      bits[1:0] = a mod 4
      bits[3:2] = b mod 4
      bits[4]   = 当前符号翻转（0 -> +1，1 -> -1）
    不变量：对不同时为偶的正整数 (a, b)，
      J(a, b) = (a | b) 若 b 为奇，(b | a) 若 b 为偶（此时 a 必为奇）。
*/

static inline unsigned int lmmp_jacobi_bits_init_(mp_limb_t a0, mp_limb_t b0) {
    return (unsigned int)((a0 & 3U) | ((b0 & 3U) << 2));
}

static inline int lmmp_jacobi_bits_sign_(unsigned int bits) {
    return (bits & 16U) ? -1 : 1;
}

static inline unsigned int lmmp_jacobi_bits_swap_(unsigned int bits) {
    unsigned int a4 = bits & 3U;
    unsigned int b4 = (bits >> 2) & 3U;
    unsigned int flip = ((a4 & b4) == 3U) ? 16U : 0U;
    return ((bits & 16U) ^ flip) | b4 | (a4 << 2);
}

/*
    T_0(q): (a, b) -> (a - q*b, b)（无交换，用于部分除法 E(q) 等只做减法的步进）。
    当 b ≡ 2 (mod 4) 且 a 为奇时，a - q*b = a'，(b | a) 与 (b | a') 的差异仅取决于
    q mod 4 与 a mod 4，b mod 8 的影响恰好相消。
*/
static inline unsigned int lmmp_jacobi_bits_sub_(unsigned int bits, mp_limb_t q) {
    unsigned int a4 = bits & 3U;
    unsigned int b4 = (bits >> 2) & 3U;
    unsigned int q4 = (unsigned int)(q & 3U);
    unsigned int flip = (b4 == 2U) ? ((((q4 >> 1) ^ (q4 & (a4 >> 1))) & 1U) << 4) : 0U;
    unsigned int r4 = (a4 - q4 * b4) & 3U;
    return ((bits & 16U) ^ flip) | r4 | (b4 << 2);
}

/*
    F(q)^{-1}: (a, b) -> (b, a - q*b)（先减再交换）。
*/
static inline unsigned int lmmp_jacobi_bits_step_(unsigned int bits, mp_limb_t q) {
    unsigned int a4 = bits & 3U;
    unsigned int b4 = (bits >> 2) & 3U;
    unsigned int q4 = (unsigned int)(q & 3U);
    unsigned int flip = (b4 == 2U) ? ((((q4 >> 1) ^ (q4 & (a4 >> 1))) & 1U) << 4) : 0U;
    unsigned int r4 = (a4 - q4 * b4) & 3U;
    flip ^= ((r4 & b4) == 3U) ? 16U : 0U;
    return ((bits & 16U) ^ flip) | b4 | (r4 << 2);
}

static inline void lmmp_jacobi_bits_check_(unsigned int bits, mp_limb_t a0, mp_limb_t b0) {
    lmmp_debug_assert((bits & 3U) == (a0 & 3U));
    lmmp_debug_assert(((bits >> 2) & 3U) == (b0 & 3U));
}

/* 跨文件内部接口（jacobi_lehmer.c 提供，供 hgcd.c 与 jacobi_hgcd.c 复用） */
int lmmp_jacobi_lehmer2_(mp_limb_t* pu00, mp_limb_t* pu01, mp_limb_t* pu10, mp_limb_t* pu11,
                         unsigned int* jbits, mp_srcptr ap, mp_srcptr bp, mp_size_t n);
int lmmp_jacobi_finish_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn, unsigned int jbits);
int lmmp_jacobi_lehmer_core_(mp_ptr wa, mp_size_t an, mp_ptr wb, mp_size_t bn, unsigned int jbits);
int lmmp_jacobi_prereduce_(mp_srcptr* pap, mp_size_t* pan, mp_srcptr* pbp, mp_size_t* pbn,
                           mp_ptr pre0, mp_ptr pre1, int* psign, int* presult);

#endif /* LMMP_IMPL_JACOBI_H */
