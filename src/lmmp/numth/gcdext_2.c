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

mp_size_t lmmp_gcdext_2_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* restrict sn, mp_ptr dstt, mp_ssize_t* restrict tn, mp_srcptr up, mp_size_t un, mp_srcptr vp) {
    lmmp_param_assert(un > 2);
    lmmp_param_assert(up != NULL && vp != NULL && dstg != NULL && dsts != NULL && sn != NULL);
    lmmp_param_assert(vp[1] != 0);

    /* r = u mod v。s*r 与 s*u 模 v 同余，求 t 时仍需原数 u。 */
    mp_limb_t r[2] = {vp[0], vp[1]};
    lmmp_mod_2_(up, un, r);
    if (r[0] == 0 && r[1] == 0) {
        lmmp_copy(dstg, vp, 2);
        dsts[0] = 0;
        *sn = 0;
        if (dstt != NULL) {
            dstt[0] = 1;
            *tn = 1;
        }
        return 2;
    }
    mp_size_t rn = (r[1] != 0) ? 2 : 1;

    if (dstt == NULL)
        return lmmp_gcdext_lehmer_(dstg, dsts, sn, NULL, NULL, r, rn, vp, 2);

    TEMP_DECL;
    mp_ptr gb = TALLOC_TYPE(3, mp_limb_t);
    mp_ptr sb = TALLOC_TYPE(3, mp_limb_t);
    mp_ptr x = TALLOC_TYPE(un + 2, mp_limb_t);
    mp_ptr nb = TALLOC_TYPE(un + 2, mp_limb_t);
    mp_ptr tq = TALLOC_TYPE(un + 2, mp_limb_t);
    mp_ssize_t snn;
    mp_size_t gn = lmmp_gcdext_lehmer_(gb, sb, &snn, NULL, NULL, r, rn, vp, 2);
    mp_size_t snabs = snn < 0 ? -snn : snn;
    lmmp_debug_assert(snabs > 0 && snabs <= 2);

    if (snabs >= un)
        lmmp_mul_(x, sb, snabs, up, un);
    else
        lmmp_mul_(x, up, un, sb, snabs);
    mp_size_t xn = lmmp_gcd_norm_(x, snabs + un);
    mp_size_t nn;
    int tneg = 0;
    if (snn > 0) {
        lmmp_sub_(nb, x, xn, gb, gn);
        nn = lmmp_gcd_norm_(nb, xn);
        tneg = nn != 0;
    } else {
        mp_limb_t cy = lmmp_add_(nb, x, xn, gb, gn);
        nn = xn;
        if (cy != 0)
            nb[nn++] = cy;
    }
    mp_size_t tqn = 0;
    if (nn != 0) {
        lmmp_div_(tq, NULL, nb, nn, vp, 2);
        /* 双 limb 除法只写 nn-1 个 limb。 */
        tqn = lmmp_gcd_norm_(tq, nn - 1);
    }

    lmmp_copy(dstg, gb, gn);
    lmmp_copy(dsts, sb, snabs);
    *sn = snn;
    lmmp_copy(dstt, tq, tqn);
    if (tqn == 0)
        dstt[0] = 0;
    *tn = tneg ? -(mp_ssize_t)tqn : (mp_ssize_t)tqn;
    TEMP_FREE;
    return gn;
}
