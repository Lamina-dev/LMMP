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
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"

#if defined(LMMP_TUNE)
#include "tune/kernels.h"
#endif

static inline void lmmp_mullo_n_(
    mp_ptr    restrict  dst,
    mp_srcptr restrict numa,
    mp_srcptr restrict numb,
    mp_size_t             n,
    mp_ptr    restrict   tp
) {
    if (n < MULLO_DC_THRESHOLD) {
        lmmp_mullo_dc_(dst, numa, numb, tp, n);
    } else {
        lmmp_mullo_fft_(dst, numa, numb, n, tp);
    }
}

void lmmp_divexact_divide_(mp_ptr restrict dst, mp_srcptr restrict np, mp_size_t nn, mp_srcptr restrict dp, mp_size_t dn) {
    lmmp_param_assert(dst != NULL && np != NULL && dp != NULL);
    lmmp_param_assert(dn > 0);
    lmmp_param_assert(nn >= dn);
    lmmp_param_assert((dp[0] & 1) != 0);

    const mp_size_t qn = nn - dn + 1;
    lmmp_param_assert(qn <= dn);
    const mp_size_t hn = qn / 2;
    const mp_size_t ln = qn - hn;

    TEMP_DECL;
    mp_ptr restrict dinv = TALLOC_TYPE(ln, mp_limb_t);
    mp_ptr restrict tp = TALLOC_TYPE(3 * ln, mp_limb_t);
    lmmp_binvert_n_dc_(dinv, dp, ln, tp);
    lmmp_mullo_n_(dst, np, dinv, ln, tp);
    if (hn == 0) {
        TEMP_FREE;
        return;
    }

    const mp_size_t pn = qn + ln;
    const mp_size_t m = qn >= DIVEXACT_DIVIDE_MODM_THRESHOLD ? lmmp_fft_next_size_(qn) : pn;
    int carry = 0;
    if (m < pn) {
#if defined(LMMP_TUNE)
        ++lmmp_tune_divexact_divide_modm_hits;
#endif
        /*
          P = [dp,qn]*[dst,ln] = U + T*B^m，U < B^m，T <= B^ln-2（m >= qn）。
          R = U + T - e*(B^m-1)，e 为 0 或 1。T+e < B^ln，因此低 ln limb
          的进位等于 (R mod B^ln) < [np,ln]，其中 [np,ln] = U mod B^ln。
          从 [tp+ln,hn] 减去该进位即得 P 的中段。先相减，再将进位加回差值。
        */
        lmmp_mul_mersenne_(tp, m, dp, qn, dst, ln);
        carry = lmmp_cmp_(tp, np, ln) < 0;
    } else {
        lmmp_mul_(tp, dp, qn, dst, ln);
    }
    lmmp_sub_n_(tp, np + ln, tp + ln, hn);
    if (carry)
        lmmp_add_1_(tp, tp, hn, 1);
    lmmp_mullo_n_(dst + ln, tp, dinv, hn, tp + ln);
    TEMP_FREE;
}

static void lmmp_divexact_bidirectional_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr restrict dp, mp_size_t dn) {
    const mp_size_t qn = nn - dn + 1;
    const mp_size_t hn = qn / 2;
    const mp_size_t ln = qn - hn;
    const mp_size_t cut = dn > hn + 2 ? dn - hn - 2 : 0;
    const mp_size_t skip = cut + ln - 1;

    TEMP_DECL;
    const int inplace = dst == np;
    mp_ptr restrict tp = TALLOC_TYPE(4 * ln + (inplace ? ln : 0), mp_limb_t);
    mp_ptr dinv = tp + 3 * ln;
    mp_ptr lp = inplace ? dinv + ln : dst;
    lmmp_binvert_n_dc_(dinv, dp, ln, tp);
    lmmp_mullo_n_(lp, np, dinv, ln, tp);

    /* D' = floor(D/B^cut)。截断 D 时，D' >= B^(hn+1)，而 Q/B^(ln-1) < B^(hn+1)，
       所以 D 的截断使放大一位的商增加不到 1。截断 N 与除法向下取整可合并。
       [tp, hn+1] = B*Qh + lp[ln-1] + δ，δ=[0|1]。先减去 lp[ln-1] 再去掉低位。 */
    lmmp_div_(tp, NULL, np + skip, nn - skip, dp + cut, dn - cut);
    const mp_limb_t borrow = lmmp_sub_1_(tp, tp, hn + 1, lp[ln - 1]);
    lmmp_debug_assert(borrow == 0 && tp[0] <= 1);
    if (inplace)
        lmmp_copy(dst, lp, ln);
    lmmp_copy(dst + ln, tp + 1, hn);
    TEMP_FREE;
}

void lmmp_divexact_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr restrict dp, mp_size_t dn) {
    lmmp_param_assert(dst != NULL && np != NULL && dp != NULL);
    lmmp_param_assert(dn > 0);
    lmmp_param_assert(nn >= dn);
    lmmp_param_assert((dp[0] & 1) != 0);
    lmmp_param_assert(dp[dn - 1] > 0);

    if (dn == 1) {
        mp_limb_t dinv = lmmp_binvert_ulong_(dp[0]);
        lmmp_divexact_1_(dst, np, nn, dp[0], dinv);
    } else if (dn == 2) {
        if (nn == 2) {
            dst[0] = np[0] * lmmp_binvert_ulong_(dp[0]);
            return;
        }
        mp_limb_t dinv[2];
        lmmp_binvert_2_(dinv, dp);
        lmmp_divexact_2_(dst, np, nn, dp, dinv);
    } else {
        mp_size_t qn = nn - dn + 1;
        if (dn < DIVEXACT_BASECASE_THRESHOLD) {
            TEMP_DECL;
            mp_ptr restrict tp = TALLOC_TYPE(nn, mp_limb_t);
            lmmp_copy(tp, np, nn);
            lmmp_divexact_basecase_(dst, tp, nn, dp, dn);
            TEMP_FREE;
        } else if ((qn == dn || qn - 1 == dn) && dn <= DIVEXACT_BIDIRECTIONAL_THRESHOLD) {
            lmmp_divexact_bidirectional_(dst, np, nn, dp, dn);
        } else if (qn <= dn) {
            TEMP_DECL;
            mp_ptr restrict tp;
            if (dst == np) {
                tp = TALLOC_TYPE(nn, mp_limb_t);
                lmmp_copy(tp, np, nn);
                np = tp;
            }
            lmmp_divexact_divide_(dst, np, nn, dp, dn);
            TEMP_FREE;
        } else {
            lmmp_divexact_unbalance_(dst, np, nn, dp, dn, NULL);
        }
    }
}
