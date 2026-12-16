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
#include "impl/mod_1.h"
#include "lmmp/lmmpn.h"

static inline mp_limb_t udiv_rnnd_preinv(mp_limb_t nh, mp_limb_t nl, mp_limb_t d, mp_limb_t bi) {
    mp_limb_t q, r;
    _udiv_qrnnd_preinv(q, r, nh, nl, d, bi);
    (void)q;
    return r;
}

mp_limb_t lmmp_mod_1_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps) {
    lmmp_param_assert(na >= 1);
    lmmp_param_assert(numa != NULL);
    lmmp_param_assert(x > 0);
    lmmp_param_assert(cps != NULL);

    const int k = (int)cps[1];
    const mp_limb_t d = x << k;
    if (na == 1) {
        mp_limb_t r0 = numa[0];
        mp_limb_t nh = k ? (r0 >> (LIMB_BITS - k)) : 0;
        mp_limb_t nl = r0 << k;
        if (nh >= d) nh -= d;
        return udiv_rnnd_preinv(nh, nl, d, cps[0]) >> k;
    }

    const mp_limb_t B1 = cps[2];
    const mp_limb_t B2 = cps[3];
    const mp_limb_t B3 = cps[4];
    const mp_limb_t B4 = cps[5];
    const mp_limb_t B5 = cps[6];
    const mp_limb_t B6 = cps[7];
    mp_limb_t r2 = 0, r1 = 0, r0 = 0;
    mp_size_t i = na;

    switch (i & 3) {
        case 0: {
            u128 p1 = (u128)numa[i - 3] * B1 + numa[i - 4];
            u128 p2 = (u128)numa[i - 2] * B2;
            u128 p3 = (u128)numa[i - 1] * B3;
            u128 slo = (u128)(mp_limb_t)p1 + (mp_limb_t)p2 + (mp_limb_t)p3;
            u128 shi = (p1 >> 64) + (p2 >> 64) + (p3 >> 64) + (slo >> 64);
            r0 = (mp_limb_t)slo;
            r1 = (mp_limb_t)shi;
            r2 = (mp_limb_t)(shi >> 64);
            i -= 4;
            break;
        }
        case 1:
            r0 = numa[--i];
            break;
        case 2:
            r1 = numa[i - 1];
            r0 = numa[i - 2];
            i -= 2;
            break;
        case 3: {
            u128 p1 = (u128)numa[i - 2] * B1 + numa[i - 3];
            u128 p2 = (u128)numa[i - 1] * B2;
            u128 slo = (u128)(mp_limb_t)p1 + (mp_limb_t)p2;
            u128 shi = (p1 >> 64) + (p2 >> 64) + (slo >> 64);
            r0 = (mp_limb_t)slo;
            r1 = (mp_limb_t)shi;
            r2 = (mp_limb_t)(shi >> 64);
            i -= 3;
            break;
        }
    }

    while (i >= 4) {
        i -= 4;
        u128 p1 = (u128)numa[i + 1] * B1 + numa[i];
        u128 p2 = (u128)numa[i + 2] * B2;
        u128 p3 = (u128)numa[i + 3] * B3;
        u128 p4 = (u128)r0 * B4;
        u128 p5 = (u128)r1 * B5;
        u128 p6 = (u128)r2 * B6;
        u128 slo = (u128)(mp_limb_t)p1 + (mp_limb_t)p2 + (mp_limb_t)p3 + (mp_limb_t)p4 +
                   (mp_limb_t)p5 + (mp_limb_t)p6;
        u128 shi = (p1 >> 64) + (p2 >> 64) + (p3 >> 64) + (p4 >> 64) + (p5 >> 64) + (p6 >> 64) +
                   (slo >> 64);
        r0 = (mp_limb_t)slo;
        r1 = (mp_limb_t)shi;
        r2 = (mp_limb_t)(shi >> 64);
    }

    u128 f1 = (u128)r1 * B1 + r0;
    u128 f2 = (u128)r2 * B2;
    u128 flo = (u128)(mp_limb_t)f1 + (mp_limb_t)f2;
    u128 fhi = (f1 >> 64) + (f2 >> 64) + (flo >> 64);
    r0 = (mp_limb_t)flo;
    r1 = (mp_limb_t)fhi;
    if (fhi >> 64) {
        u128 t = (((u128)r1 << 64) | r0) + B2;
        if (t < B2) t += B2;
        r0 = (mp_limb_t)t;
        r1 = (mp_limb_t)(t >> 64);
    }

    mp_limb_t nh = k ? ((r1 << k) | (r0 >> (LIMB_BITS - k))) : r1;
    mp_limb_t nl = r0 << k;
    if (nh >= d) nh -= d;
    return udiv_rnnd_preinv(nh, nl, d, cps[0]) >> k;
}
