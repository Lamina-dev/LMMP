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

#include "impl/divexact.h"


/* 表项为 c*3^(-1) mod B^2，索引是未约减的进位加 4，范围为 0 到 6。 */
static const struct {
    mp_limb_t lo, hi;
    unsigned carry;
} divexact_3_correction[7] = {
    {0x5555555555555556, 0x5555555555555555, 2}, {0, 0, 0}, {BINVERT_3, BINVERT_3_HI, 1},
    {0x5555555555555556, 0x5555555555555555, 2}, {0, 0, 0}, {BINVERT_3, BINVERT_3_HI, 1},
    {0x5555555555555556, 0x5555555555555555, 2},
};

void lmmp_divexact_by3_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    unsigned index = 4;
    for (; na >= 2; numa += 2, dst += 2, na -= 2) {
        mp_limb_t s0 = numa[0], s1 = numa[1];
        mp_limb_t lo0, hi0, lo1, hi1;
        _umul64to128_(s0, BINVERT_3, &lo0, &hi0);
        _umul64to128_(s1, BINVERT_3, &lo1, &hi1);

        mp_limb_t clo = divexact_3_correction[index].lo;
        mp_limb_t chi = divexact_3_correction[index].hi;
        mp_limb_t q1 = hi0 + s0 * BINVERT_3_HI + lo1;
        dst[0] = lo0 - clo;
        dst[1] = q1 - chi - (lo0 < clo);

        /* B == 1 (mod 3)，进位是 c-s0-s1 模 3。 */
        mp_limb_t t0 = hi0 >> 1, t1 = hi1 >> 1;
        unsigned r0 = (unsigned)(s0 - 3 * t0);
        unsigned r1 = (unsigned)(s1 - 3 * t1);
        index = divexact_3_correction[index].carry + 4 - r0 - r1;
    }
    if (na != 0)
        dst[0] = numa[0] * BINVERT_3 - divexact_3_correction[index].lo;
}

static inline void divexact_by_odd_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi) {
    mp_limb_t c = 0;
    for (; na >= 2; numa += 2, dst += 2, na -= 2) {
        mp_limb_t q0, s1 = numa[1];
        mp_limb_t q1 = lmmp_divexact_pair_product_(numa[0], s1, dinv, dinv_hi, &q0);
        mp_limb_t c0 = lmmp_divexact_pair_carry_(q1, s1, d);
        lmmp_divexact_pair_correct_(dst, q0, q1, c, dinv, dinv_hi);

        /* 在未修正的商得到的进位上加 c/B^2 mod d，消除商修正到下一组进位的依赖。
           B^(-2) 分别同余于 -2（模 9）和 1（模 15）。 */
        if (d == 9) {
            unsigned t = (unsigned)(c0 + 18 - 2 * c);
            /* 8 == -1 (mod 9)，拆开后 r 在 -3 到 7 之间。 */
            int r = (int)(t & 7) - (int)(t >> 3);
            c = (mp_limb_t)(r + (r < 0 ? 9 : 0));
        } else {
            c += c0;
            if (c >= 15)
                c -= 15;
        }
    }
    if (na != 0)
        dst[0] = (numa[0] - c) * dinv;
}

void lmmp_divexact_by9_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    divexact_by_odd_(dst, numa, na, 9, BINVERT_9, BINVERT_9_HI);
}

void lmmp_divexact_by15_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    divexact_by_odd_(dst, numa, na, 15, BINVERT_15, BINVERT_15_HI);
}
