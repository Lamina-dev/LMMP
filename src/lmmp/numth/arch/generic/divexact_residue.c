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


static inline mp_limb_t
divexact_pair_(mp_ptr dst, mp_limb_t s0, mp_limb_t s1, mp_limb_t c, mp_limb_t dinv, mp_limb_t dinv_hi) {
    mp_limb_t q0;
    mp_limb_t q1 = lmmp_divexact_pair_product_(s0, s1, dinv, dinv_hi, &q0);
    return lmmp_divexact_pair_correct_(dst, q0, q1, c, dinv, dinv_hi);
}

static inline void check_inverse_(mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi) {
    lmmp_param_assert((d & 1) != 0);
    lmmp_param_assert(d * dinv == 1);
    lmmp_param_assert(_umul64to64hi_(d, dinv) + d * dinv_hi == 0);
}

void lmmp_divexact_residue_odd_1_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi) {
    lmmp_param_assert(na > 0);
    check_inverse_(d, dinv, dinv_hi);

    mp_limb_t c = 0;
    for (; na > 2; numa += 2, dst += 2, na -= 2) {
        mp_limb_t s1 = numa[1];
        mp_limb_t q1 = divexact_pair_(dst, numa[0], s1, c, dinv, dinv_hi);
        c = lmmp_divexact_pair_carry_(q1, s1, d);
    }
    if (na == 2)
        divexact_pair_(dst, numa[0], numa[1], c, dinv, dinv_hi);
    else
        dst[0] = (numa[0] - c) * dinv;
}

void lmmp_divexact_residue_1_(
    mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi, unsigned shr
) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(shr > 0 && shr < LIMB_BITS);
    check_inverse_(d, dinv, dinv_hi);

    unsigned shl = LIMB_BITS - shr;
    mp_limb_t raw0 = numa[0], c = 0;
    for (; na > 2; numa += 2, dst += 2, na -= 2) {
        mp_limb_t raw1 = numa[1], raw2 = numa[2];
        mp_limb_t s0 = (raw0 >> shr) | (raw1 << shl);
        mp_limb_t s1 = (raw1 >> shr) | (raw2 << shl);
        mp_limb_t q1 = divexact_pair_(dst, s0, s1, c, dinv, dinv_hi);
        c = lmmp_divexact_pair_carry_(q1, s1, d);
        raw0 = raw2;
    }
    if (na == 2) {
        mp_limb_t raw1 = numa[1];
        divexact_pair_(dst, (raw0 >> shr) | (raw1 << shl), raw1 >> shr, c, dinv, dinv_hi);
    } else {
        dst[0] = ((raw0 >> shr) - c) * dinv;
    }
}
