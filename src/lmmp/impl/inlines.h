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

#ifndef __LMMP_INLINES_H__
#define __LMMP_INLINES_H__

/*
用于内部内联，无缝替换
*/

#include "impl/lmmp_macro.h"
#include "lmmp/lmmpn.h"
#include <mparam.h>
#include "impl/mul_hard.h"
#include "impl/mul_plan.h"

static inline int __lmmp_limb_bits_(mp_limb_t x) {
    int k = 0;
    while (x) {
        x >>= 1;
        k++;
    }
    return k;
}

static inline int __lmmp_limb_popcnt_(mp_limb_t x) {
#if defined(__GNUC__) || defined(__clang__)
    mp_limb_t count;
#if defined(LMMP_ASM_X64)
    __asm__ volatile("popcnt %1, %0" : "=r"(count) : "r"(x) : "cc");
#else
    count = __builtin_popcountll(x);
#endif
    return (int)count;
#else
    int k = 0;
    while (x) {
        k += x & 1;
        x >>= 1;
    }
    return k;
#endif
}

static inline int __lmmp_leading_zeros_(mp_limb_t x) {
    if (x == 0) return 64;
#ifdef __GNUC__
    return __builtin_clzll(x);
#else
    int n = 0;
    if (x <= 0x00000000FFFFFFFF) { n += 32; x <<= 32; }
    if (x <= 0x0000FFFFFFFFFFFF) { n += 16; x <<= 16; }
    if (x <= 0x00FFFFFFFFFFFFFF) { n += 8;  x <<= 8; }
    if (x <= 0x0FFFFFFFFFFFFFFF) { n += 4;  x <<= 4; }
    if (x <= 0x3FFFFFFFFFFFFFFF) { n += 2;  x <<= 2; }
    if (x <= 0x7FFFFFFFFFFFFFFF) { n += 1;  x <<= 1; }
    return n;
#endif
}

static inline int __lmmp_tailing_zeros_(mp_limb_t x) {
    if (x == 0) return 64;
#ifdef __GNUC__
    return __builtin_ctzll(x);
#else
    int n = 0;
    if ((x & 0x00000000FFFFFFFF) == 0) { n += 32; x >>= 32; }
    if ((x & 0x000000000000FFFF) == 0) { n += 16; x >>= 16; }
    if ((x & 0x00000000000000FF) == 0) { n += 8;  x >>= 8; }
    if ((x & 0x000000000000000F) == 0) { n += 4;  x >>= 4; }
    if ((x & 0x0000000000000003) == 0) { n += 2;  x >>= 2; }
    if ((x & 0x0000000000000001) == 0) { n += 1;  x >>= 1; }
    return n;
#endif
}

static inline void __lmmp_mullh_(mp_limb_t a, mp_limb_t b, mp_ptr restrict dst) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__SIZEOF_INT128__)
    __uint128_t prod = (__uint128_t)a * b;
    dst[0] = (mp_limb_t)prod;
    dst[1] = (mp_limb_t)(prod >> 64);
#else
    uint64_t ah = a >> 32, bh = b >> 32;
    a = (uint32_t)a, b = (uint32_t)b;
    uint64_t r0 = a * b, r1 = a * bh, r2 = ah * b, r3 = ah * bh;
    r3 += (r1 >> 32) + (r2 >> 32);
    r1 = (uint32_t)r1, r2 = (uint32_t)r2;
    r1 += r2;
    r1 += (r0 >> 32);
    dst[1] = r3 + (r1 >> 32);
    dst[0] = (r1 << 32) | (uint32_t)r0;
#endif
}

static inline mp_limb_t __lmmp_mulh_(mp_limb_t a, mp_limb_t b) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__SIZEOF_INT128__)
    __uint128_t t = (__uint128_t)a * (__uint128_t)b;
    return (mp_limb_t)(t >> 64);
#else
    uint64_t ah = a >> 32, bh = b >> 32;
    a = (uint32_t)a, b = (uint32_t)b;
    uint64_t r0 = a * b, r1 = a * bh, r2 = ah * b, r3 = ah * bh;
    r3 += (r1 >> 32) + (r2 >> 32);
    r1 = (uint32_t)r1, r2 = (uint32_t)r2;
    r1 += r2;
    r1 += (r0 >> 32);
    return r3 + (r1 >> 32);
#endif
}

static inline void __lmmp_mul_n_(mp_ptr restrict dst, mp_srcptr restrict numa, mp_srcptr restrict numb, mp_size_t n) {
    if (n < MUL_TOOM22_THRESHOLD)
        lmmp_mul_hard_n_(dst, numa, numb, n);
    else if (n < MUL_TOOM33_THRESHOLD)
        lmmp_mul_toom22_(dst, numa, n, numb, n);
    else if (n < MUL_TOOM44_THRESHOLD)
        lmmp_mul_toom33_(dst, numa, n, numb, n);
    else if (n < MUL_TOOM6H_THRESHOLD)
        lmmp_mul_toom44_(dst, numa, n, numb, n);
    else if (n < MUL_TOOM8H_THRESHOLD)
        lmmp_mul_toom6h_(dst, numa, n, numb, n);
    else if (n < LMMP_MUL_LARGE_THRESHOLD)
        lmmp_mul_toom8h_(dst, numa, n, numb, n);
    else
        lmmp_mul_large_(dst, numa, n, numb, n);
}

static inline void __lmmp_sqr_(mp_ptr restrict dst, mp_srcptr restrict numa, mp_size_t na) {
    if (na < SQR_TOOM22_THRESHOLD)
        lmmp_sqr_hard_n_(dst, numa, na);
    else if (na < SQR_TOOM33_THRESHOLD)
        lmmp_sqr_toom2_(dst, numa, na);
    else if (na < SQR_TOOM44_THRESHOLD)
        lmmp_sqr_toom3_(dst, numa, na);
    else if (na < SQR_TOOM6_THRESHOLD)
        lmmp_sqr_toom4_(dst, numa, na);
    else if (na < SQR_TOOM8_THRESHOLD)
        lmmp_sqr_toom6_(dst, numa, na);
    else if (na < LMMP_SQR_LARGE_THRESHOLD)
        lmmp_sqr_toom8_(dst, numa, na);
    else
        lmmp_sqr_large_(dst, numa, na);
}

LMMP_IMPL extern const mp_byte_t lmmp_binv_tab_[128];

/**
 * @brief 计算奇数 a 模 B 的逆元，查表后将精度从 8 bit 逐次加倍至 64 bit
 */
static inline mp_limb_t lmmp_binvert_1_inline_(mp_limb_t a) {
    lmmp_param_assert(a % 2 == 1);
    mp_limb_t r, y;

    r = lmmp_binv_tab_[(a / 2) & 0x7F]; /* 8 bits */
    y = 1 - a * r;
    r = r * (1 + y); /* 16 bits */
    y *= y;
    r = r * (1 + y); /* 32 bits */
    y *= y;
    r = r * (1 + y); /* 64 bits */
    return r;
}

#define lmmp_leading_zeros_ __lmmp_leading_zeros_
#define lmmp_tailing_zeros_ __lmmp_tailing_zeros_
#define lmmp_limb_bits_ __lmmp_limb_bits_
#define lmmp_limb_popcnt_ __lmmp_limb_popcnt_
#define lmmp_mullh_ __lmmp_mullh_
#define lmmp_mulh_ __lmmp_mulh_
#define lmmp_sqr_ __lmmp_sqr_
#define lmmp_mul_n_ __lmmp_mul_n_

#endif // __LMMP_INLINES_H__
