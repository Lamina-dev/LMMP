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

int lmmp_jacobi_11_(mp_limb_t a, mp_limb_t b) {
    lmmp_param_assert(b > 1);
    lmmp_param_assert((b & 1) == 1);
    if (a >= b) a %= b;
    return lmmp_jacobi_11_small_s_(a, b, 0);
}

int lmmp_jacobi_s11_(mp_slimb_t a, mp_limb_t b) {
    lmmp_param_assert(b > 1);
    lmmp_param_assert((b & 1) == 1);
    int s = 0;
    mp_limb_t ua;
    if (a < 0) {
        s = (int)b; /* (-1 | b) = -1 当且仅当 b ≡ 3 (mod 4) */
        ua = 0 - (mp_limb_t)a;
    } else {
        ua = (mp_limb_t)a;
    }
    if (ua >= b) ua %= b;
    return lmmp_jacobi_11_small_s_(ua, b, s);
}

int lmmp_jacobi_1_(mp_srcptr ap, mp_size_t an, mp_limb_t b) {
    lmmp_param_assert(ap != NULL);
    lmmp_param_assert(an > 0);
    lmmp_param_assert(b > 1);
    lmmp_param_assert((b & 1) == 1);

    mp_limb_t r;
    if (an == 1) {
        r = ap[0];
        if (r >= b) r %= b;
    } else if (an == 2) {
        r = lmmp_jacobi_mod_2_1_(ap, b);
    } else {
        r = lmmp_mod_1_(ap, an, b);
    }
    return lmmp_jacobi_11_small_s_(r, b, 0);
}
