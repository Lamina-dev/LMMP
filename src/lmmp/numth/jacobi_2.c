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

#include "impl/jacobi.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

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
        mp_limb_t r = lmmp_jacobi_mod_2_1_(ap, b0);
        return lmmp_jacobi_11_small_s_(r, b0, 0);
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
            mp_limb_t r = lmmp_jacobi_mod_2_1_(b_buf, a0);
            return lmmp_jacobi_11_small_s_(r, a0, s);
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

int lmmp_jacobi_2_(mp_srcptr ap, mp_size_t an, mp_srcptr bp) {
    lmmp_param_assert(ap != NULL);
    lmmp_param_assert(bp != NULL);
    lmmp_param_assert(an > 2);
    lmmp_param_assert(ap[an - 1] != 0);
    lmmp_param_assert(bp[1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);

    mp_limb_t rem[2] = {bp[0], bp[1]};
    lmmp_mod_2_(ap, an, rem);
    if ((rem[0] | rem[1]) == 0) return 0;
    return lmmp_jacobi_22_(rem, bp);
}
