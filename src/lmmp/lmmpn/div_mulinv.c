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
#include "mparam.h"


void lmmp_inv_prediv_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_size_t ni) {
    lmmp_param_assert(na >= ni);
    lmmp_param_assert(ni > 0);
    lmmp_param_assert(dst != NULL && numa != NULL);
    lmmp_param_assert(numa[na - 1] >= LIMB_B_2);
    TEMP_DECL;
    mp_limb_t cy;
    mp_ptr restrict tp = TALLOC_TYPE(ni + 1, mp_limb_t);

    /* 取 [numa,na] 最高 ni+1 个 limb 并向上加 1，使所得近似倒数严格不超过精确倒数 */
    if (na == ni) {
        lmmp_copy(tp + 1, numa, ni);
        tp[0] = 1;
        cy = 0;
    } else {
        cy = lmmp_add_1_(tp, numa + na - (ni + 1), ni + 1, 1);
    }
    if (cy) {
        /* 最高 ni+1 个 limb 全为 B-1，加 1 溢出为 B^(ni+1)，对应近似倒数整数部分为 B^ni */
        lmmp_zero(dst, ni);
    } else {
        mp_ptr restrict invappr = TALLOC_TYPE(ni + 1, mp_limb_t);
        lmmp_invappr_(invappr, tp, ni + 1);
        lmmp_copy(dst, invappr + 1, ni);
    }
    TEMP_FREE;
}

mp_limb_t lmmp_div_mulinv_(
    mp_ptr    restrict    dstq,
    mp_ptr    restrict    numa,
    mp_size_t               na,
    mp_srcptr restrict    numb,
    mp_size_t               nb,
    mp_srcptr restrict invappr,
    mp_size_t               ni
) {
    lmmp_param_assert(na >= nb && nb >= ni);
    lmmp_param_assert(ni > 0);
    lmmp_param_assert(dstq != NULL && numa != NULL);
    lmmp_param_assert(invappr != NULL && numb != NULL);
    lmmp_param_assert(numb[nb - 1] >= LIMB_B_2);
    mp_size_t nq = na - nb, ntp = LMMP_MIN(ni, nq) + nb;
    mp_limb_t qh;
    TEMP_DECL;
    mp_ptr restrict tp = TALLOC_TYPE(ntp, mp_limb_t);

    numa += nq;
    dstq += nq;

    qh = lmmp_cmp_(numa, numb, nb) >= 0;
    if (qh) {
        lmmp_sub_n_(numa, numa, numb, nb);
    }

    lmmp_mul_plan_t mersenne_plan = NULL;
    lmmp_mul_plan_t mul_plan = NULL;
    mp_size_t mul_repeats = nq / ni;
    mp_size_t sub_repeats = nq / ni + (nq % ni >= MUL_TOOM22_THRESHOLD);

    while (nq) {
        int is_tail = (nq < ni);
        if (is_tail) {
            invappr += ni - nq;
            ni = nq;
        }
        numa -= ni;
        dstq -= ni;
        nq -= ni;

        mp_limb_t cy, r;

        /* 估商：[dstq,ni] = floor([numa+nb,ni] * (B^ni + [invappr,ni]) / B^ni) */
        lmmp_mul_n_plan_(tp, numa + nb, invappr, ni, is_tail ? 1 : mul_repeats, is_tail ? NULL : &mul_plan);
        cy = lmmp_add_n_(dstq, tp + ni, numa + nb, ni);
        lmmp_debug_assert(cy == 0);

        /*
        计算块余数 R = A - q*D，其中 A = [numa,nb+ni] < D*B^ni、D = [numb,nb]、q = [dstq,ni]。
        由 inv_prediv 误差界知 0 <= R < 6.2*B^nb < B^(nb+1)。
        */
        r = lmmp_submul_bounded_(numa, numb, nb, dstq, ni, is_tail ? 1 : sub_repeats, &mersenne_plan);

        // 修正低估商：至多执行数次
        while (r || lmmp_cmp_(numa, numb, nb) >= 0) {
            lmmp_inc(dstq);
            r -= lmmp_sub_n_(numa, numa, numb, nb);
        }
    }

    lmmp_mul_plan_free_(mersenne_plan);
    lmmp_mul_plan_free_(mul_plan);
    TEMP_FREE;
    return qh;
}
