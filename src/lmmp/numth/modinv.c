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

#include "impl/lmmp_macro.h"
#include "impl/tmp_alloc.h"
#include "numth/gcd.h"


LMMP_VECT_CONSERVATIVE

mp_limb_t lmmp_modinv_ulong_(mp_limb_t u, mp_limb_t m) {
    lmmp_param_assert(u > 0 && m > 0);

    if (m == 1)
        return 0;
    mp_limb_t r = u % m;
    if (r == 0)
        return 0;
    mp_slimb_t s;
    mp_limb_t g = lmmp_gcdext_11_(r, m, &s, NULL);
    if (g != 1)
        return 0;

    mp_limb_t sm = s < 0 ? (mp_limb_t)-s : (mp_limb_t)s;
    return s < 0 ? m - sm : sm;
}

mp_size_t lmmp_modinv_(mp_ptr dst, mp_srcptr up, mp_size_t un, mp_srcptr mp, mp_size_t mn) {
    lmmp_param_assert(un > 0 && mn > 0);
    lmmp_param_assert(up != NULL && mp != NULL && dst != NULL);
    lmmp_param_assert(up[un - 1] != 0 && mp[mn - 1] != 0);

    if (mn == 1) {
        if (mp[0] == 1) {
            dst[0] = 0;
            return 1;
        }
        mp_limb_t inv = lmmp_modinv_ulong_(lmmp_mod_1_(up, un, mp[0]), mp[0]);
        if (inv == 0)
            return 0;
        dst[0] = inv;
        return 1;
    }

    TEMP_DECL;
    mp_ptr r = TALLOC_TYPE(3 * mn + 1, mp_limb_t);
    mp_ptr g = r + mn;
    mp_ptr s = g + mn;

    mp_size_t rn;
    if (un < mn) {
        lmmp_copy(r, up, un);
        rn = un;
    } else {
        lmmp_div_(NULL, r, up, un, mp, mn);
        rn = mn;
    }
    rn = lmmp_gcd_norm_(r, rn);
    if (rn == 0) {
        TEMP_FREE;
        return 0;
    }
    /* r = u mod m。若 s*r + t*m = 1，则 s mod m 即为所求逆元。 */
    mp_ssize_t sn;
    mp_size_t gn = lmmp_gcdext_(g, s, &sn, NULL, NULL, r, rn, mp, mn);
    if (gn != 1 || g[0] != 1) {
        TEMP_FREE;
        return 0;
    }

    mp_size_t snn = sn < 0 ? -sn : sn;
    lmmp_debug_assert(snn > 0 && snn <= mn);
    if (sn < 0) {
        lmmp_sub_(s, mp, mn, s, snn);
        snn = mn;
    }
    if (snn == mn && lmmp_cmp_(s, mp, mn) >= 0) {
        lmmp_sub_(s, s, mn, mp, mn);
    }
    snn = lmmp_gcd_norm_(s, snn);
    lmmp_debug_assert(snn > 0);
    lmmp_copy(dst, s, snn);
    TEMP_FREE;
    return snn;
}
