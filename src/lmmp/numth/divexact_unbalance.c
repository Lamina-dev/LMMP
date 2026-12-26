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
#include "impl/mul_plan.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"


static void lmmp_divexact_mu_run_(
    mp_ptr              dst,
    mp_srcptr            np,
    mp_size_t            nn,
    mp_srcptr restrict   dp,
    mp_size_t            dn,
    mp_srcptr restrict dinv,
    mp_size_t            in,
    mp_ptr    restrict   tp
) {
    mp_size_t qn = nn - dn + 1;
    mp_size_t hi_repeats = (qn - 1) / in;
    mp_size_t lo_repeats = qn / in;
    lmmp_mul_plan_t mplan = NULL;
    lmmp_mul_plan_t lplan = NULL;

#define rp       (tp)          // [tp,        dn]    滑动余数窗
#define H        (tp + dn)     // [tp+dn,     dn]    高段乘积输出
#define mscratch (tp + 2 * dn) // [tp+2*dn, 2*in]    mullo scratch

    mp_limb_t cy = 0;
    mp_ptr qp = dst;

    lmmp_copy(rp, np, dn);
    np += dn;
    lmmp_mullo_n_plan_(qp, rp, dinv, in, mscratch, lo_repeats, &lplan);
    qn -= in;

    while (qn > in) {
        lmmp_mul_hi_known_lo_(H, dp, dn, qp, in, rp, LMMP_KNOWN_LO_EXACT, hi_repeats, &mplan);
        qp += in;
        if (dn != in) {
            cy += lmmp_sub_n_(rp, rp + in, H, dn - in);
            if (cy == 2) {
                lmmp_inc(H + dn - in);
                cy = 1;
            }
        }
        cy = lmmp_sub_nc_(rp + dn - in, np, H + dn - in, in, cy);
        np += in;
        lmmp_mullo_n_plan_(qp, rp, dinv, in, mscratch, lo_repeats, &lplan);
        qn -= in;
    }

    lmmp_mul_hi_known_lo_(H, dp, dn, qp, in, rp, LMMP_KNOWN_LO_EXACT, hi_repeats, &mplan);
    qp += in;
    if (dn != in) {
        cy += lmmp_sub_n_(rp, rp + in, H, dn - in);
        if (cy == 2) {
            lmmp_inc(H + dn - in);
            cy = 1;
        }
    }
    lmmp_sub_nc_(rp + dn - in, np, H + dn - in, qn - (dn - in), cy);
    if (qn == in)
        lmmp_mullo_n_plan_(qp, rp, dinv, in, mscratch, lo_repeats, &lplan);
    else
        lmmp_mullo_n_plan_(qp, rp, dinv, qn, mscratch, 1, NULL);

    lmmp_mul_plan_free_(mplan);
    lmmp_mul_plan_free_(lplan);

#undef rp
#undef H
#undef mscratch
}

void lmmp_divexact_unbalance_(
    mp_ptr              dst,
    mp_srcptr            np,
    mp_size_t            nn,
    mp_srcptr restrict   dp,
    mp_size_t            dn,
    mp_ptr    restrict dinv
) {
    lmmp_param_assert(dst != NULL && np != NULL && dp != NULL);
    lmmp_param_assert(dn > 0);
    lmmp_param_assert(nn >= dn);
    lmmp_param_assert((dp[0] & 1) != 0);

    TEMP_DECL;
    mp_size_t qn = nn - dn + 1;

    if (qn <= dn) {
        mp_ptr restrict l = TALLOC_TYPE(qn, mp_limb_t);
        mp_ptr restrict t2 = TALLOC_TYPE(3 * qn, mp_limb_t);
        if (dinv == NULL) {
            dinv = TALLOC_TYPE(qn, mp_limb_t);
            lmmp_binvert_n_dc_(dinv, dp, qn, t2);
        }
        lmmp_copy(l, np, qn);
        lmmp_mullo_n_plan_(dst, l, dinv, qn, t2, 1, NULL);
        TEMP_FREE;
        return;
    }
    mp_size_t b = (qn - 1) / dn + 1;
    mp_size_t in = (qn - 1) / b + 1;

    mp_ptr restrict tp = TALLOC_TYPE(2 * dn + 2 * in, mp_limb_t);
    if (dinv == NULL) {
        dinv = TALLOC_TYPE(in, mp_limb_t);
        lmmp_binvert_n_dc_(dinv, dp, in, tp);
    }

    lmmp_divexact_mu_run_(dst, np, nn, dp, dn, dinv, in, tp);

    TEMP_FREE;
}
