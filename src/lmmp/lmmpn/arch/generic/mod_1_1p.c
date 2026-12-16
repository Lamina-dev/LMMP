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

mp_limb_t lmmp_mod_1_1p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps) {
    lmmp_param_assert(na >= 2);
    lmmp_param_assert(numa != NULL);
    lmmp_param_assert(x > 0);
    lmmp_param_assert(cps != NULL);

    mp_limb_t r0 = numa[na - 2];
    mp_limb_t r1 = numa[na - 1];
    mp_limb_t r2 = 0;

    if (na > 2) {
        const mp_limb_t B2 = cps[3];
        const mp_limb_t B2mb = B2 - x;
        u128 p = (u128)r1 * B2;
        u128 lo = (u128)numa[na - 3] + (mp_limb_t)p;
        u128 hi = (u128)r0 + (mp_limb_t)(p >> 64) + (lo >> 64);
        r0 = (mp_limb_t)lo;
        r1 = (mp_limb_t)hi;
        r2 = -(mp_limb_t)(hi >> 64);

        for (mp_size_t j = na - 3; j-- > 0;) {
            p = (u128)r1 * B2;
            mp_limb_t t = r0 + B2mb;
            mp_limb_t c = (r2 & B2) + r0;
            r0 = (c < r0) ? t : c;
            lo = (u128)numa[j] + (mp_limb_t)p;
            hi = (u128)r0 + (mp_limb_t)(p >> 64) + (lo >> 64);
            r0 = (mp_limb_t)lo;
            r1 = (mp_limb_t)hi;
            r2 = -(mp_limb_t)(hi >> 64);
        }
        r1 -= (r2 & x);
    }

    int k = (int)cps[1];
    mp_limb_t d = x << k;
    if (k != 0) {
        u128 t = (u128)r1 * cps[2] + r0;
        r0 = (mp_limb_t)t;
        r1 = (mp_limb_t)(t >> 64);
        r1 = (r1 << k) | (r0 >> (LIMB_BITS - k));
        r0 <<= k;
    } else {
        if (r1 >= x) r1 -= x;
    }
    return udiv_rnnd_preinv(r1, r0, d, cps[0]) >> k;
}
