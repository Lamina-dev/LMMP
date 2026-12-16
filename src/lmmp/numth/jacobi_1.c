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

int lmmp_jacobi_11_(mp_limb_t a, mp_limb_t b) {
    lmmp_param_assert(b > 1);
    lmmp_param_assert((b & 1) == 1);
    if (a >= b) a %= b;
    return jacobi_11_small_s(a, b, 0);
}

int lmmp_jacobi_s11_(mp_slimb_t a, mp_limb_t b) {
    lmmp_param_assert(b > 1);
    lmmp_param_assert((b & 1) == 1);
    int s = 0;
    mp_limb_t ua;
    if (a < 0) {
        s = (int)b; /* (-1 | b) = -1 当且仅当 b ≡ 3 (mod 4) */
        ua = 0 - (mp_limb_t)a;
    } else {
        ua = (mp_limb_t)a;
    }
    if (ua >= b) ua %= b;
    return jacobi_11_small_s(ua, b, s);
}

int lmmp_jacobi_1_(mp_srcptr ap, mp_size_t an, mp_limb_t b) {
    lmmp_param_assert(ap != NULL);
    lmmp_param_assert(an > 0);
    lmmp_param_assert(b > 1);
    lmmp_param_assert((b & 1) == 1);

    mp_limb_t r;
    if (an == 1) {
        r = ap[0];
        if (r >= b) r %= b;
    } else if (an == 2) {
        r = jacobi_mod_2_1(ap, b);
    } else {
        r = lmmp_mod_1_(ap, an, b);
    }
    return jacobi_11_small_s(r, b, 0);
}
