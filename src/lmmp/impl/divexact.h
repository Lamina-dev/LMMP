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

#ifndef __LMMP_DIVEXACT_H__
#define __LMMP_DIVEXACT_H__

#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"

/* 奇除数模 B^2 的逆元，低 limb 在前。 */
#define BINVERT_3                ((mp_limb_t)0xAAAAAAAAAAAAAAAB)
#define BINVERT_3_HI             ((mp_limb_t)0xAAAAAAAAAAAAAAAA)
#define BINVERT_9                ((mp_limb_t)0x8E38E38E38E38E39)
#define BINVERT_9_HI             ((mp_limb_t)0x38E38E38E38E38E3)
#define BINVERT_15               ((mp_limb_t)0xEEEEEEEEEEEEEEEF)
#define BINVERT_15_HI            ((mp_limb_t)0xEEEEEEEEEEEEEEEE)
#define BINVERT_255              ((mp_limb_t)0xFEFEFEFEFEFEFEFF)
#define BINVERT_255_HI           ((mp_limb_t)0xFEFEFEFEFEFEFEFE)
#define BINVERT_2835             ((mp_limb_t)0x938CC70553E3771B)
#define BINVERT_2835_HI          ((mp_limb_t)0x3771AFFE8E21C5AA)
#define BINVERT_42525            ((mp_limb_t)0xE7B40D449F314C35)
#define BINVERT_42525_HI         ((mp_limb_t)0xF2A12DDDC5357393)
#define BINVERT_255x182712915    ((mp_limb_t)0x1B649A076FC4CB25)
#define BINVERT_255x182712915_HI ((mp_limb_t)0xDB0DF2411DA8166F)
#define BINVERT_255x188513325    ((mp_limb_t)0x06DB993A6864275B)
#define BINVERT_255x188513325_HI ((mp_limb_t)0x915C4952CDF98FD6)

/**
 * @brief 将 [numa,na] 分别精确除以 3、9 或 15，写入 [dst,na]。
 * @param dst 商，长度为 na limb
 * @param numa 被除数，长度为 na limb
 * @param na 被除数长度
 * @warning na>0，eqsep(dst,numa)
 */
LMMP_IMPL void lmmp_divexact_by3_(mp_ptr dst, mp_srcptr numa, mp_size_t na);
LMMP_IMPL void lmmp_divexact_by9_(mp_ptr dst, mp_srcptr numa, mp_size_t na);
LMMP_IMPL void lmmp_divexact_by15_(mp_ptr dst, mp_srcptr numa, mp_size_t na);

/**
 * @brief 逐 limb 计算 [dst,n] = [np,n]*d^(-1) mod B^n。
 * @param dst 商，长度为 n limb
 * @param np 被除数，长度为 n limb
 * @param n 被除数长度
 * @param d 奇除数
 * @param dinv 除数模 B 的逆元
 * @warning n>0，eqsep(dst,np)，d*dinv == 1 (mod B)
 * @return 最高 limb 减去低位传来的进位时产生的借位。精确整除时必为 0。
 */
static inline mp_limb_t divexact_odd_1_basecase(mp_ptr dst, mp_srcptr np, mp_size_t n,
                                               mp_limb_t d, mp_limb_t dinv) {
    mp_limb_t c = 0;
    for (mp_size_t i = 0; i < n - 1; ++i) {
        mp_limb_t s = np[i];
        mp_limb_t l = s - c;
        mp_limb_t q = l * dinv;
        dst[i] = q;
        c = _umul64to64hi_(q, d) + (l > s);
    }

    mp_limb_t s = np[n - 1];
    mp_limb_t l = s - c;
    dst[n - 1] = l * dinv;
    return l > s;
}

/**
 * @brief 用奇除数的预计算逆元求商，写入 [dst,na]。
 * @param dst 商，长度为 na limb
 * @param numa 被除数，长度为 na limb
 * @param na 被除数长度
 * @param d 奇除数
 * @param dinv 除数模 B^2 的逆元的低 limb
 * @param dinv_hi 除数模 B^2 的逆元的高 limb
 * @warning na>0，eqsep(dst,numa)，d 为奇数，d*[dinv_hi|dinv] == 1 (mod B^2)
 * @note 计算 [numa,na]*d^(-1) mod B^na。精确整除时得到商，也可用于 Toom 的补码中间值。
 */
LMMP_IMPL void lmmp_divexact_residue_odd_1_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_limb_t d,
                                  mp_limb_t dinv, mp_limb_t dinv_hi);

/**
 * @brief 将 [numa,na] 逻辑右移 shr 位，再用奇除数的预计算逆元求商，写入 [dst,na]。
 * @param dst 商，长度为 na limb
 * @param numa 被除数，长度为 na limb
 * @param na 被除数长度
 * @param d 除数的奇数部分
 * @param dinv d 模 B^2 的逆元的低 limb
 * @param dinv_hi d 模 B^2 的逆元的高 limb
 * @param shr 除数中 2 的幂因子的指数
 * @warning na>0，eqsep(dst,numa)，d 为奇数，d*[dinv_hi|dinv] == 1 (mod B^2)，0<shr<LIMB_BITS
 * @note 用于 Toom 的补码中间值时，调用方按低 na*LIMB_BITS-shr 位做符号扩展。shr==0 时调用方应直接使用
 * lmmp_divexact_residue_odd_1_。
 */
LMMP_IMPL void lmmp_divexact_residue_1_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_limb_t d,
                              mp_limb_t dinv, mp_limb_t dinv_hi, unsigned shr);

/**
 * @brief 计算双 limb 被除数乘以模 B^2 逆元的未修正商
 * @param s0 被除数低 limb
 * @param s1 被除数高 limb
 * @param dinv 奇除数模 B^2 逆元的低 limb
 * @param dinv_hi 奇除数模 B^2 逆元的高 limb
 * @param q0 输出未修正商的低 limb
 * @return 未修正商的高 limb
 */
static inline mp_limb_t
lmmp_divexact_pair_product_(mp_limb_t s0, mp_limb_t s1, mp_limb_t dinv, mp_limb_t dinv_hi, mp_ptr q0) {
    mp_limb_t q1;
    _umul64to128_(s0, dinv, q0, &q1);
    return q1 + s0 * dinv_hi + s1 * dinv;
}

/**
 * @brief 扣除低位进位 c 对应的逆元修正项，并写入双 limb 商
 * @param dst 输出商，长度为 2 limb
 * @param q0 未修正商的低 limb
 * @param q1 未修正商的高 limb
 * @param c 来自上一对 limb 的进位
 * @param dinv 奇除数模 B^2 逆元的低 limb
 * @param dinv_hi 奇除数模 B^2 逆元的高 limb
 * @return 修正后商的高 limb
 */
static inline mp_limb_t
lmmp_divexact_pair_correct_(mp_ptr dst, mp_limb_t q0, mp_limb_t q1, mp_limb_t c, mp_limb_t dinv, mp_limb_t dinv_hi) {
    mp_limb_t clo, chi;
    /* 从未修正的商减去 c*d^(-1) mod B^2。 */
    _umul64to128_(c, dinv, &clo, &chi);
    chi += c * dinv_hi;
    q1 -= chi + (q0 < clo);
    dst[0] = q0 - clo;
    dst[1] = q1;
    return q1;
}

/**
 * @brief 计算一对 limb 商向下一对 limb 传递的进位
 * @param q1 当前对商的高 limb
 * @param s1 当前对被除数的高 limb
 * @param d 奇除数
 * @return 传递到下一对 limb 的进位
 */
static inline mp_limb_t lmmp_divexact_pair_carry_(mp_limb_t q1, mp_limb_t s1, mp_limb_t d) {
    mp_limb_t lo, hi;
    _umul64to128_(q1, d, &lo, &hi);
    return hi + (lo > s1);
}

#endif  // __LMMP_DIVEXACT_H__
