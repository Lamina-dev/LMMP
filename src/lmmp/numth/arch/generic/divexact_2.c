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

#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"

/* [rr,2] = hi128(a*b)，a、b 为 128 位（高/低 limb 传入）。
   只累加到 limb2、limb3，limb0、limb1 仅用于产生进位，不输出。 */
static inline void divexact_hi128_(mp_limb_t ah, mp_limb_t al, mp_limb_t bh, mp_limb_t bl, mp_limb_t rr[2]) {
    mp_limb_t p0l, p0h, p1l, p1h, p2l, p2h, p3l, p3h;
    _umul64to128_(al, bl, &p0l, &p0h);
    _umul64to128_(al, bh, &p1l, &p1h);
    _umul64to128_(ah, bl, &p2l, &p2h);
    _umul64to128_(ah, bh, &p3l, &p3h);
    mp_limb_t l1 = p0h + p1l;
    mp_limb_t c1 = (l1 < p0h);
    mp_limb_t t = l1 + p2l;
    c1 += (t < l1);
    mp_limb_t l2 = p1h + p2h;
    mp_limb_t c2 = (l2 < p1h);
    t = l2 + p3l;
    c2 += (t < l2);
    l2 = t + c1;
    c2 += (l2 < c1);
    rr[0] = l2;
    rr[1] = p3h + c2;
}

void lmmp_divexact_2_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr restrict dp, mp_srcptr restrict dinv) {
    lmmp_param_assert(nn > 1);
    lmmp_param_assert(dst != NULL && np != NULL);
    lmmp_param_assert(dp != NULL && dinv != NULL);
    lmmp_param_assert(dp[0] % 2 == 1);
    u128 c = 0;
    u128 l, s, q;
    mp_limb_t h[2];
    mp_size_t i;
    mp_limb_t d0 = dp[0], d1 = dp[1];
    mp_limb_t i0 = dinv[0], i1 = dinv[1];

    if (nn % 2 == 0) {
        for (i = 0; i < nn - 2; i += 2) {
            s = _u128load(np + i);
            l = s - c;
            mp_limb_t borrow = (mp_limb_t)(s < l);
            mp_limb_t l0 = _u128low(l), l1 = _u128high(l);
            mp_limb_t q0, q1;
            _umul64to128_(l0, i0, &q0, &q1);
            q1 += l0 * i1 + l1 * i0;
            dst[i] = q0;
            dst[i + 1] = q1;
            divexact_hi128_(q1, q0, d1, d0, h);
            c = _u128load(h) + borrow;
        }
        s = _u128load(np + i);
        l = s - c;
        q = _umul128to128_(_u128high(l), _u128low(l), i1, i0);
        dst[i] = _u128low(q);
    } else {
        i = 0;
        if (nn >= 5) {
            for (; i < nn - 4; i += 2) {
                s = _u128load(np + i);
                l = s - c;
                mp_limb_t borrow = (mp_limb_t)(s < l);
                mp_limb_t l0 = _u128low(l), l1 = _u128high(l);
                mp_limb_t q0, q1;
                _umul64to128_(l0, i0, &q0, &q1);
                q1 += l0 * i1 + l1 * i0;
                dst[i] = q0;
                dst[i + 1] = q1;
                divexact_hi128_(q1, q0, d1, d0, h);
                c = _u128load(h) + borrow;
            }
        }
        s = _u128load(np + i);
        l = s - c;
        q = _umul128to128_(_u128high(l), _u128low(l), i1, i0);
        dst[i] = _u128low(q);
        dst[i + 1] = _u128high(q);
    }
}
