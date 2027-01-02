/**
 *  Copyright (C) 2026-2027 HJimmyK (Jericho Knox)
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
#include "lmmp/numth.h"


/* 第 i 项是 floor(cbrt(128*i+127))。从 125 起，每段至多跨过一个完全立方数。 */
static const mp_byte_t roots[64] = {
    5, 6, 7, 7, 8, 9, 9, 10, 10, 10, 11, 11, 11, 12, 12, 12,
    12, 13, 13, 13, 13, 14, 14, 14, 14, 14, 15, 15, 15, 15, 15, 15,
    16, 16, 16, 16, 16, 16, 17, 17, 17, 17, 17, 17, 17, 18, 18, 18,
    18, 18, 18, 18, 18, 19, 19, 19, 19, 19, 19, 19, 19, 19, 20, 20
};

static const double scale_table[] = {1.0, 1.2599210498948732, 1.5874010519681994};

/* n = m * 2^e，保留归一化尾数的高 53 位，缩放因子为 2^(e/3)。 */
static inline mp_limb_t cbrt_positive(mp_limb_t n) {
    unsigned e = 63U - (unsigned)lmmp_leading_zeros_(n);
    union {
        mp_limb_t u;
        double d;
    } m = {.u = 0x3ff0000000000000ULL | ((n << (63U - e)) >> 11)},
      scale = {.d = scale_table[e % 3]};
    scale.u += (mp_limb_t)(e / 3) << 52;

    /* 在 [1,2] 上按 T8 的零点插值立方根，用 Estrin 法求值。
       将区间八等分，各段 P(x)^3-x 的 Bernstein 系数绝对值均小于 1.24e-7。
       P(x) 和真实根均至少为 1，故根误差乘以最大缩放 2^21 后小于 0.087。
       尾数截断和双精度舍入误差远小于 0.001，取最近整数至多高估 1。 */
    double x = m.d, x2 = x * x, x4 = x2 * x2;
    double a = 0.4271992078573546 + 1.0494919967917438 * x;
    double b = -0.8763453843873724 + 0.6297732332370339 * x;
    double c = -0.3133092283040934 + 0.10019650911433674 * x;
    double d = -0.018506235872509408 + 0.0014999374772160568 * x;
    double y = (a + x2 * b) + x4 * (c + x2 * d);
    mp_limb_t r = (unsigned)(y * scale.d + 0.5);
    /* 2642246 的立方超出单 limb 范围。 */
    if (r > 2642245)
        r = 2642245;
    return r - (r * r * r > n);
}

mp_limb_t lmmp_cbrt_chebyshev_(mp_limb_t n) {
    lmmp_param_assert(n > 0);
    return cbrt_positive(n);
}

mp_limb_t lmmp_cbrt_ulong_(mp_limb_t n) {
    if (n >= 8192)
        return cbrt_positive(n);
    if (n < 125)
        return (n >= 1) + (n >= 8) + (n >= 27) + (n >= 64);

    mp_limb_t r = roots[n >> 7];
    return r - (r * r * r > n);
}
