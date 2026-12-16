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

#include <mparam.h>

#include "impl/longlong.h"
#include "lmmp/lmmpn.h"


mp_limb_t lmmp_inv_2_1_(mp_limb_t xh, mp_limb_t xl) {
    mp_limb_t r, m;
    {
        mp_limb_t p, ql;
        unsigned ul, uh, qh;

        /* For notation, let b denote the half-limb base, so that B = b^2.
           Split u1 = b uh + ul. */
        ul = xh & (mp_limb_t)MP_HLIMB_MAX;
        uh = xh >> MP_HLIMB_BITS;

        /* Approximation of the high half of quotient. Differs from the 2/1
           inverse of the half limb uh, since we have already subtracted
           u0. */
        qh = (xh ^ LIMB_MAX) / uh;

        /* Adjust to get a half-limb 3/2 inverse, i.e., we want

           qh' = floor( (b^3 - 1) / u) - b = floor ((b^3 - b u - 1) / u
        = floor( (b (~u) + b-1) / u),

           and the remainder

           r = b (~u) + b-1 - qh (b uh + ul)
           = b (~u - qh uh) + b-1 - qh ul

           Subtraction of qh ul may underflow, which implies adjustments.
           But by normalization, 2 u >= B > qh ul, so we need to adjust by
           at most 2.
        */

        r = ((~xh - (mp_limb_t)qh * uh) << MP_HLIMB_BITS) | (mp_limb_t)MP_HLIMB_MAX;

        p = (mp_limb_t)qh * ul;
        /* Adjustment steps taken from udiv_qrnnd_c */
        if (r < p) {
            qh--;
            r += xh;
            if (r >= xh) /* i.e. we didn't get carry when adding to r */
                if (r < p) {
                    qh--;
                    r += xh;
                }
        }
        r -= p;

        /* Low half of the quotient is

           ql = floor ( (b r + b-1) / u1).

           This is a 3/2 division (on half-limbs), for which qh is a
           suitable inverse. */

        p = (r >> (LIMB_BITS / 2)) * qh + r;
        /* Unlike full-limb 3/2, we can add 1 without overflow. For this to
           work, it is essential that ql is a full mp_limb_t. */
        ql = (p >> (LIMB_BITS / 2)) + 1;

        /* By the 3/2 trick, we don't need the high half limb. */
        r = (r << MP_HLIMB_BITS) + (mp_limb_t)MP_HLIMB_MAX - ql * xh;

        if (r >= (LIMB_MAX & (p << (LIMB_BITS / 2)))) {
            ql--;
            r += xh;
        }
        m = ((mp_limb_t)qh << (LIMB_BITS / 2)) + ql;
        if (r >= xh) {
            m++;
            r -= xh;
        }
    }

    /* Now m is the 2/1 inverse of u1. If u0 > 0, adjust it to become a
       3/2 inverse. */
    if (xl > 0) {
        mp_limb_t th, tl;
        r = ~r;
        r += xl;
        if (r < xl) {
            m--;
            if (r >= xh) {
                m--;
                r -= xh;
            }
            r -= xh;
        }
        _umul64to128_(xl, m, &tl, &th);
        r += th;
        if (r < th) {
            m--;
            m -= ((r > xh) | ((r == xh) & (tl > xl)));
        }
    }

    return m;
}

mp_limb_t lmmp_inv_1_(mp_limb_t x) {
    mp_limb_t r, m;
    {
        mp_limb_t p, ql;
        unsigned ul, uh, qh;

        ul = x & (mp_limb_t)MP_HLIMB_MAX;
        uh = x >> MP_HLIMB_BITS;
        qh = (x ^ LIMB_MAX) / uh;

        r = ((~x - (mp_limb_t)qh * uh) << MP_HLIMB_BITS) | (mp_limb_t)MP_HLIMB_MAX;
        p = (mp_limb_t)qh * ul;
        if (r < p) {
            qh--;
            r += x;
            if (r >= x)
                if (r < p) {
                    qh--;
                    r += x;
                }
        }
        r -= p;
        p = (r >> (LIMB_BITS / 2)) * qh + r;
        ql = (p >> (LIMB_BITS / 2)) + 1;
        r = (r << MP_HLIMB_BITS) + (mp_limb_t)MP_HLIMB_MAX - ql * x;
        if (r >= (LIMB_MAX & (p << (LIMB_BITS / 2)))) {
            ql--;
            r += x;
        }
        m = ((mp_limb_t)qh << (LIMB_BITS / 2)) + ql;
        if (r >= x) {
            m++;
            r -= x;
        }
    }
    return m;
}

/* 占位原型：arm64 暂空缺，待补齐并在 impl/trialdiv.h 取消注释后移除 */
void lmmp_inv_1_x8_(mp_ptr dst, mp_srcptr src);

void lmmp_inv_1_x8_(mp_ptr dst, mp_srcptr src) {
    lmmp_param_assert(dst != NULL && src != NULL);
    for (int i = 0; i < 8; ++i) {
        lmmp_param_assert(src[i] >= LIMB_B_2);
        dst[i] = lmmp_inv_1_(src[i]);
    }
}
