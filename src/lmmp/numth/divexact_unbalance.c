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
#include "impl/mul_cache.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"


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

static inline mp_size_t lmmp_divexact_mu_window_(mp_size_t dn) {
    return dn >= DIVEXACT_MERSENNE_CACHE_THRESHOLD ? lmmp_fft_next_size_(dn + 1)
                                                   : lmmp_mersenne_next_size_(dn + 1);
}

static int lmmp_divexact_all_ones_(mp_srcptr p, mp_size_t n) {
    for (mp_size_t i = 0; i < n; ++i)
        if (p[i] != ~(mp_limb_t)0)
            return 0;
    return 1;
}

/* m < n < 2m，允许用全 1 表示零余数。 */
static void lmmp_divexact_mu_fold_(mp_ptr dst, mp_srcptr src, mp_size_t n, mp_size_t m) {
    if (lmmp_add_(dst, src, m, src + m, n - m))
        lmmp_add_1_(dst, dst, m, 1);
}

static mp_ptr lmmp_divexact_mu_short_(
    mp_ptr    work,
    mp_srcptr dpad,
    mp_srcptr   rp,
    mp_srcptr   dp,
    mp_size_t   dn,
    mp_srcptr   qp,
    mp_size_t   in,
    mp_size_t    m
) {
    mp_ptr z = work + m;
    if (in <= m) {
        lmmp_mul_mersenne_(z, m, dpad, m, qp, in);
        lmmp_zero(work, m - in);
        lmmp_copy(work + m - in, rp, in);
    } else {
        lmmp_divexact_mu_fold_(work, qp, in, m);
        lmmp_mul_mersenne_(z, m, dpad, m, work, m);
        mp_size_t tail = in - m;
        lmmp_copy(work, rp + tail, m - tail);
        if (lmmp_add_n_(work + m - tail, rp, rp + m, tail))
            lmmp_add_1_(work, work, m, 1);
    }

    /* Hensel 递推给出乘积低段 [rp,in]。减掉它乘 B^(-in) 的余数后，
       [z,m] 是 H = ([dp,dn] * [qp,in]) div B^in 的规范余数。 */
    if (lmmp_sub_n_(z, z, work, m))
        lmmp_sub_1_(z, z, m, 1);

    /* 两个乘数分别保留最高 g+1 和 s 个 limb。截低位后所得下界 A 满足
       0 <= H-A < 2*B^(m-1) < B^m-1。因 dn >= 3g+3，A 的低段 A0
       和高段 A1 加在一起时不重叠，A mod (B^m-1) = A0+A1。 */
    mp_size_t g = dn - m;
    mp_size_t s = LMMP_MIN(in, g + 1);
    mp_size_t shift = m - 1 - s;
    lmmp_mul_(work, dp + m - 1, g + 1, qp + in - s, s);

    mp_srcptr a1 = work + s + 1;
    int cmp = lmmp_cmp_(z + shift, work, s + 1);
    mp_limb_t up = cmp < 0 || (cmp == 0 && lmmp_zero_q_(z + g, shift - g) && lmmp_cmp_(z, a1, g) < 0);

    /* 卷绕次数为 A1+up。H = [z,m] - (A1+up) + (A1+up)*B^m。
       低段用带借位减法，高段加 up 再减借位，允许 A1+up = B^g。 */
    mp_limb_t borrow = lmmp_sub_nc_(z, z, a1, g, up);
    if (borrow)
        borrow = lmmp_sub_1_(z + g, z + g, m - g, borrow);
    lmmp_copy(z + m, a1, g);
    if (up > borrow)
        lmmp_add_1_(z + m, z + m, g, 1);
    else if (borrow > up)
        lmmp_sub_1_(z + m, z + m, g, 1);
    return z;
}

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

    int ms_mode = dn >= DIVEXACT_MERSENNE_CACHE_THRESHOLD ? 2 : (dn >= DIVEXACT_MERSENNE_THRESHOLD ? 1 : 0);
    mp_size_t wn = lmmp_divexact_mu_window_(dn);
    mp_size_t m = wn;
    if (ms_mode == 1 && dn >= 9) {
        /* g <= dn/4，且 dn >= 9 保证 3g+3 <= dn。 */
        mp_size_t shorter = lmmp_mersenne_next_size_(dn - dn / 4);
        if (shorter < dn)
            m = shorter;
    }
    int use_lcache = in >= MULLO_DC_THRESHOLD;
    fft_gr_cache mctx;
    int mflag = 0;
    fft_mullo_cache lctx;
    int lflag = 0;

#define rp    (tp)            // [tp,        dn]    滑动余数窗
#define dpad  (tp + dn)       // [tp+dn,     wn]    常驻 D'（mode 0 闲置）
#define work  (tp + dn + wn)  // [tp+dn+wn, 2wn]    部分乘积或全积，亦作 mullo scratch

    /* D' = [dp,dn] * B^(-in) mod (B^m-1)。模长较短时先做梅森折叠。 */
    if (m < dn) {
        lmmp_divexact_mu_fold_(work, dp, dn, m);
        mp_size_t shift = in < m ? in : in - m;
        lmmp_copy(dpad, work + shift, m - shift);
        lmmp_copy(dpad + m - shift, work, shift);
    } else {
        lmmp_zero(dpad, m);
        lmmp_copy(dpad, dp + in, dn - in);
        lmmp_copy(dpad + m - in, dp, in);
    }

    mp_limb_t cy = 0;
    mp_ptr qp = dst;

    lmmp_copy(rp, np, dn);
    np += dn;
    if (use_lcache) {
        lmmp_mullo_fft_cache_init_(qp, rp, dinv, in, work, &lctx);
        lflag = 1;
    } else {
        lmmp_mullo_n_(qp, rp, dinv, in, work);
    }
    qn -= in;

    while (qn > in) {
        /* [H, dn] = dp×qp div B^in：mode 1/2 由部分乘积恢复，mode 0 全积取高段 */
        mp_ptr H;
        if (m < dn) {
            H = lmmp_divexact_mu_short_(work, dpad, rp, dp, dn, qp, in, m);
        } else if (ms_mode != 0) {
            lmmp_zero(work, m);
            lmmp_copy(work + m - in, rp, in); /* V = p_lo·B^(m-in) */
            if (ms_mode == 2) {
                if (mflag == 0) {
                    lmmp_mul_mersenne_cache_init_(work + m, m, qp, in, dpad, m, &mctx);
                    mflag = 1;
                } else {
                    lmmp_mul_mersenne_cache_(work + m, qp, &mctx);
                }
            } else {
                lmmp_mul_mersenne_(work + m, m, qp, in, dpad, m);
            }
            mp_ptr w = work + m; /* W' = D'×qp mod B^m-1，就地减 V 得 H */
            if (lmmp_sub_n_(w, w, work, m))
                lmmp_sub_1_(w, w, m, 1);
            if (lmmp_divexact_all_ones_(w, m))
                lmmp_zero(w, m);
            for (mp_size_t i = dn; i < m; ++i)
                lmmp_debug_assert(w[i] == 0); /* H < B^dn 的高段必为 0 */
            H = w;
        } else {
            lmmp_mul_(work, dp, dn, qp, in);
            H = work + in;
        }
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
        if (use_lcache) {
            lmmp_mullo_fft_cache_(qp, rp, work, &lctx);
        } else {
            lmmp_mullo_n_(qp, rp, dinv, in, work);
        }
        qn -= in;
    }

    mp_ptr H;
    if (m < dn) {
        H = lmmp_divexact_mu_short_(work, dpad, rp, dp, dn, qp, in, m);
    } else if (ms_mode != 0) {
        lmmp_zero(work, m);
        lmmp_copy(work + m - in, rp, in);
        if (ms_mode == 2) {
            if (mflag == 0) {
                lmmp_mul_mersenne_cache_init_(work + m, m, qp, in, dpad, m, &mctx);
                mflag = 1;
            } else {
                lmmp_mul_mersenne_cache_(work + m, qp, &mctx);
            }
        } else {
            lmmp_mul_mersenne_(work + m, m, qp, in, dpad, m);
        }
        mp_ptr w = work + m;
        if (lmmp_sub_n_(w, w, work, m))
            lmmp_sub_1_(w, w, m, 1);
        if (lmmp_divexact_all_ones_(w, m))
            lmmp_zero(w, m);
        for (mp_size_t i = dn; i < m; ++i)
            lmmp_debug_assert(w[i] == 0);
        H = w;
    } else {
        lmmp_mul_(work, dp, dn, qp, in);
        H = work + in;
    }
    qp += in;
    if (dn != in) {
        cy += lmmp_sub_n_(rp, rp + in, H, dn - in);
        if (cy == 2) {
            lmmp_inc(H + dn - in);
            cy = 1;
        }
    }
    lmmp_sub_nc_(rp + dn - in, np, H + dn - in, qn - (dn - in), cy);
    if (use_lcache && qn == in) {
        lmmp_mullo_fft_cache_(qp, rp, work, &lctx);
    } else {
        lmmp_mullo_n_(qp, rp, dinv, qn, work);
    }

    if (mflag == 1)
        lmmp_fft_gr_cache_free_(&mctx);
    if (lflag == 1)
        lmmp_mullo_cache_free_(&lctx);

#undef rp
#undef dpad
#undef work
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
        lmmp_mullo_n_(dst, l, dinv, qn, t2);
        TEMP_FREE;
        return;
    }
    mp_size_t b = (qn - 1) / dn + 1;
    mp_size_t in = (qn - 1) / b + 1;

    mp_ptr restrict tp = TALLOC_TYPE(dn + 3 * lmmp_divexact_mu_window_(dn), mp_limb_t);
    if (dinv == NULL) {
        dinv = TALLOC_TYPE(in, mp_limb_t);
        lmmp_binvert_n_dc_(dinv, dp, in, tp);
    }

    lmmp_divexact_mu_run_(dst, np, nn, dp, dn, dinv, in, tp);

    TEMP_FREE;
}
