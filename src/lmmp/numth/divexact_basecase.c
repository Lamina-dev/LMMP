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

void lmmp_divexact_basecase_(mp_ptr dst, mp_ptr np, mp_size_t nn, mp_srcptr restrict dp, mp_size_t dn) {
    lmmp_param_assert(dst != NULL && np != NULL && dp != NULL);
    lmmp_param_assert(dn > 0);
    lmmp_param_assert(nn >= dn);
    lmmp_param_assert((dp[0] & 1) != 0);

    const mp_size_t qn = nn - dn + 1;

    if (dn == 1) {
        lmmp_divexact_1_(dst, np, nn, dp[0], lmmp_binvert_ulong_(dp[0]));
        if (dst != np) {
            lmmp_zero(np, nn);
        }
        return;
    }

    /* 有效宽度：商 Q = N*D^(-1) mod B^qn 只需 d 的低 min(dn, qn) limb */
    const mp_size_t D = dn < qn ? dn : qn;

    const mp_limb_t ninv1 = 0 - lmmp_binvert_ulong_(dp[0]);
    const mp_limb_t e = _umul64to64hi_(dp[0], ninv1) + 1;
    const mp_limb_t ninv2 = ninv1 * e + dp[1] * ninv1 * ninv1;
    lmmp_debug_assert(dp[0] * ninv1 == ~(mp_limb_t)0);

    /* 商流式取负：Q_true = -Q mod B^qn = ~Q + 1，negc 为借位链 */
    mp_limb_t negc = 1;
#define LMMP_DIVX_PUT(k, qv)           \
    do {                               \
        mp_limb_t _q_ = (qv);          \
        dst[k] = ~_q_ + negc;          \
        negc &= (mp_limb_t)(_q_ == 0); \
    } while (0)

    mp_ptr up = np;
    mp_size_t i = 0;
    mp_limb_t cy = 0;

    for (; qn - i >= D + 2; i += 2, up += 2) {
        mp_limb_t q[2], qh;
        _umul64to128_(up[0], ninv1, &q[0], &qh);
        q[1] = qh + up[0] * ninv2 + up[1] * ninv1;
        const mp_limb_t sv = up[D];
        const mp_limb_t chi = lmmp_addmul_2_(up, dp, D, q);
        mp_limb_t s = sv + up[D];
        mp_limb_t c = s < sv;
        s += cy;
        c += s < cy;
        up[D] = s;
        mp_limb_t t = up[D + 1] + chi;
        cy = t < chi;
        t += c;
        cy += t < c;
        up[D + 1] = t;
        lmmp_debug_assert(up[0] == 0 && up[1] == 0);
        LMMP_DIVX_PUT(i, q[0]);
        LMMP_DIVX_PUT(i + 1, q[1]);
    }

    if (qn - i == D + 1) {
        const mp_limb_t q = up[0] * ninv1;
        const mp_limb_t hi = lmmp_addmul_1_(up, dp, D, q);
        up[D] += hi + cy;
        lmmp_debug_assert(up[0] == 0);
        LMMP_DIVX_PUT(i, q);
        i++;
        up++;
    }

    for (mp_size_t w = qn - i; w >= 2; w -= 2, i += 2, up += 2) {
        mp_limb_t q[2], qh;
        _umul64to128_(up[0], ninv1, &q[0], &qh);
        q[1] = qh + up[0] * ninv2 + up[1] * ninv1;
        lmmp_addmul_2_(up, dp, w, q);
        lmmp_debug_assert(up[0] == 0 && up[1] == 0);
        LMMP_DIVX_PUT(i, q[0]);
        LMMP_DIVX_PUT(i + 1, q[1]);
    }
    if (i < qn) {
        const mp_limb_t q = up[0] * ninv1;
        up[0] = 0;
        LMMP_DIVX_PUT(i, q);
    }
#undef LMMP_DIVX_PUT

    lmmp_zero(np + qn, nn - qn);
}
