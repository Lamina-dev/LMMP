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


mp_limb_t lmmp_gcdext_11_(mp_limb_t u, mp_limb_t v, mp_slimb_t* restrict s, mp_slimb_t* restrict t) {
    lmmp_param_assert(u > 0 && v > 0);
    lmmp_param_assert(s != NULL);

    int sw = 0;
    if (u < v) {
        LMMP_SWAP(u, v, mp_limb_t);
        sw = 1;
    }

    mp_limb_t r1 = u % v;
    if (r1 == 0) {
        *s = sw ? 1 : 0;
        if (t != NULL)
            *t = sw ? 0 : 1;
        return v;
    }

    /*
       r1 = s*u + t*v，phase 记录 s 的符号，t 与 s 异号。
       相邻余数的同侧系数符号交替，故幅度按 q*su1+su0 递推。
       幅度单调不减，终值分别不超过 v/(2*g) 和 u/(2*g)，乘加均在单 limb 内。
    */
    mp_limb_t r0 = v;
    mp_limb_t su0 = 0, su1 = 1;
    mp_limb_t tv0 = 1, tv1 = u / v;
    int phase = 1;
    for (;;) {
        mp_limb_t q = r0 / r1;
        mp_limb_t r2 = r0 % r1;
        if (r2 == 0)
            break;
        mp_limb_t su2 = q * su1 + su0;
        mp_limb_t tv2 = q * tv1 + tv0;
        r0 = r1;
        r1 = r2;
        su0 = su1;
        su1 = su2;
        tv0 = tv1;
        tv1 = tv2;
        phase = -phase;
    }
    mp_slimb_t gu = phase > 0 ? (mp_slimb_t)su1 : -(mp_slimb_t)su1;
    mp_slimb_t gv = phase > 0 ? -(mp_slimb_t)tv1 : (mp_slimb_t)tv1;
    *s = sw ? gv : gu;
    if (t != NULL)
        *t = sw ? gu : gv;
    return r1;
}

mp_size_t lmmp_gcdext_1_(mp_ptr dstg, mp_ptr dsts, mp_ssize_t* restrict sn, mp_ptr dstt, mp_ssize_t* restrict tn, mp_srcptr up, mp_size_t un, mp_limb_t v) {
    lmmp_param_assert(un > 0 && v > 0);
    lmmp_param_assert(up != NULL && dstg != NULL && dsts != NULL && sn != NULL);

    /* 取余保留 u 的极小系数 s，另一侧系数由 t = (g-s*u)/v 求得。 */
    mp_limb_t r = lmmp_mod_1_(up, un, v);
    if (r == 0) {
        dstg[0] = v;
        dsts[0] = 0;
        *sn = 0;
        if (dstt != NULL) {
            dstt[0] = 1;
            *tn = 1;
        }
        return 1;
    }

    mp_slimb_t sg;
    mp_limb_t g = lmmp_gcdext_11_(r, v, &sg, NULL);
    lmmp_debug_assert(sg != 0);

    if (dstt == NULL) {
        dstg[0] = g;
        dsts[0] = sg < 0 ? (mp_limb_t)-sg : (mp_limb_t)sg;
        *sn = sg < 0 ? -1 : 1;
        return 1;
    }

    TEMP_DECL;
    mp_ptr x = TALLOC_TYPE(un + 2, mp_limb_t);
    mp_ptr nb = TALLOC_TYPE(un + 2, mp_limb_t);
    mp_ptr tq = TALLOC_TYPE(un + 2, mp_limb_t);
    mp_limb_t sm = sg < 0 ? (mp_limb_t)-sg : (mp_limb_t)sg;
    mp_limb_t c = lmmp_mul_1_(x, up, un, sm);
    mp_size_t xn = un;
    if (c != 0)
        x[xn++] = c;
    mp_size_t nn;
    int tneg = 0;
    if (sg > 0) {
        lmmp_sub_(nb, x, xn, &g, 1);
        nn = lmmp_gcd_norm_(nb, xn);
        tneg = nn != 0;
    } else {
        mp_limb_t cy = lmmp_add_(nb, x, xn, &g, 1);
        nn = xn;
        if (cy != 0)
            nb[nn++] = cy;
    }
    mp_size_t tqn = 0;
    if (nn != 0) {
        mp_limb_t vv[1] = {v};
        lmmp_div_(tq, NULL, nb, nn, vv, 1);
        tqn = lmmp_gcd_norm_(tq, nn);
    }

    dstg[0] = g;
    dsts[0] = sm;
    *sn = sg < 0 ? -1 : 1;
    lmmp_copy(dstt, tq, tqn);
    if (tqn == 0)
        dstt[0] = 0;
    *tn = tneg ? -(mp_ssize_t)tqn : (mp_ssize_t)tqn;
    TEMP_FREE;
    return 1;
}
