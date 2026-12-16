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

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

/*
    单 limb 正奇数模数下的 Jacobi 符号 (a | b)，已知 0 <= a < b 且 b > 1 为奇数；
    s 的 bit 1 记录已有符号翻转（0 表示 +1，2 表示 -1）。
*/
static inline int jacobi_11_small_s(mp_limb_t a, mp_limb_t b, int s) {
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
static inline mp_limb_t jacobi_mod_2_1(mp_srcptr ap, mp_limb_t b) {
    mp_limb_t hi = ap[1];
    if (hi >= b) hi %= b;
    mp_limb_t r;
    (void)_udiv128by64to64_(hi, ap[0], b, &r);
    return r;
}

int lmmp_jacobi_22_(mp_srcptr ap, mp_srcptr bp) {
    lmmp_param_assert(ap != NULL);
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert((bp[1] | (bp[0] >> 1)) != 0);
    lmmp_param_assert((ap[1] | bp[1]) != 0);

    mp_limb_t a0 = ap[0], a1 = ap[1];
    mp_limb_t b0 = bp[0], b1 = bp[1];

    /* 混合形态：分母为单 limb 时先约简分子后直转 1 limb 核心 */
    if (b1 == 0) {
        mp_limb_t r = jacobi_mod_2_1(ap, b0);
        return jacobi_11_small_s(r, b0, 0);
    }

    if ((a0 | a1) == 0) return 0;

    int s = 0;
    int tz = a0 ? lmmp_tailing_zeros_(a0) : (64 + lmmp_tailing_zeros_(a1));
    if (tz) {
        if (tz < 64) {
            a0 = (a0 >> tz) | (a1 << (64 - tz));
            a1 >>= tz;
        } else {
            a0 = a1 >> (tz - 64);
            a1 = 0;
        }
        if (tz & 1) s ^= (int)(b0 ^ (b0 >> 1));
    }

    /* 主循环不变量：b1 != 0（b1==0 已在入口分流，且仅当 a1!=0 时才会交换） */
    for (;;) {
        if (a1 == 0) {
            if (a0 == 1) return 1 - (s & 2);
            s ^= (int)(a0 & b0);
            mp_limb_t b_buf[2] = {b0, b1};
            mp_limb_t r = jacobi_mod_2_1(b_buf, a0);
            return jacobi_11_small_s(r, a0, s);
        }

        if (a1 < b1 || (a1 == b1 && a0 < b0)) {
            mp_limb_t t0 = a0;
            a0 = b0;
            b0 = t0;
            mp_limb_t t1 = a1;
            a1 = b1;
            b1 = t1;
            s ^= (int)(a0 & b0);
        }

        mp_limb_t t0 = a0 - b0;
        mp_limb_t t1 = a1 - b1 - (a0 < b0);
        if ((t0 | t1) == 0) return 0;

        tz = t0 ? lmmp_tailing_zeros_(t0) : (64 + lmmp_tailing_zeros_(t1));
        if (tz < 64) {
            a0 = (t0 >> tz) | (t1 << (64 - tz));
            a1 = t1 >> tz;
        } else {
            a0 = t1 >> (tz - 64);
            a1 = 0;
        }
        if (tz & 1) s ^= (int)(b0 ^ (b0 >> 1));
    }
}
