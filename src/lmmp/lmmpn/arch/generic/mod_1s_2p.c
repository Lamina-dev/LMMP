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
#include "impl/mod_1.h"
#include "lmmp/lmmpn.h"

static inline mp_limb_t udiv_rnnd_preinv(mp_limb_t nh, mp_limb_t nl, mp_limb_t d, mp_limb_t bi) {
    mp_limb_t q, r;
    _udiv_qrnnd_preinv(q, r, nh, nl, d, bi);
    (void)q;
    return r;
}

mp_limb_t lmmp_mod_1s_2p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps) {
    lmmp_param_assert(na >= 1);
    lmmp_param_assert(numa != NULL);
    lmmp_param_assert(x > 0 && x < LIMB_B_2);
    lmmp_param_assert(cps != NULL);

    const int k = (int)cps[1];
    const mp_limb_t d = x << k;
    if (na == 1) {
        mp_limb_t rl = numa[0];
        return udiv_rnnd_preinv(rl >> (LIMB_BITS - k), rl << k, d, cps[0]) >> k;
    }

    const mp_limb_t B1 = cps[2];
    const mp_limb_t B2 = cps[3];
    const mp_limb_t B3 = cps[4];
    mp_limb_t rh = 0, rl = 0;
    mp_size_t i = na;

    if ((i & 1) != 0) {
        u128 p1 = (u128)numa[i - 2] * B1 + numa[i - 3];
        u128 p2 = (u128)numa[i - 1] * B2;
        u128 sum = p1 + p2;
        rl = (mp_limb_t)sum;
        rh = (mp_limb_t)(sum >> 64);
        i -= 3;
    } else {
        rh = numa[i - 1];
        rl = numa[i - 2];
        i -= 2;
    }

    while (i >= 2) {
        i -= 2;
        u128 p1 = (u128)numa[i + 1] * B1 + numa[i];
        u128 p2 = (u128)rl * B2;
        u128 p3 = (u128)rh * B3;
        u128 slo = (u128)(mp_limb_t)p1 + (mp_limb_t)p2 + (mp_limb_t)p3;
        u128 shi = (p1 >> 64) + (p2 >> 64) + (p3 >> 64) + (slo >> 64);
        rl = (mp_limb_t)slo;
        rh = (mp_limb_t)shi;
    }

    u128 fin = (u128)rh * B1 + rl;
    rl = (mp_limb_t)fin;
    rh = (mp_limb_t)(fin >> 64);
    mp_limb_t r1 = (rh << k) | (rl >> (LIMB_BITS - k));
    return udiv_rnnd_preinv(r1, rl << k, d, cps[0]) >> k;
}
