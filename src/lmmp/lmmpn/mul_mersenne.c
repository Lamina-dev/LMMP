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

#include "impl/fft_ssa.h"
#include "impl/inlines.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"


/**
 * @brief 判断 rn 是否为费马变换可行尺寸（rn * LIMB_BITS 能被 2^best_k 整除）。
 * @param rn 目标模长（limb）
 * @return 1 表示可行，0 表示不可行
 */
static int mrs_fermat_usable(mp_size_t rn) {
    mp_size_t sh = lmmp_fft_best_k_(rn) - LOG2_LIMB_BITS;
    return (rn & (((mp_size_t)1 << sh) - 1)) == 0;
}

/**
 * @brief 取负 [dst,n] = B^n - [numa,n]。
 * @param dst 输出缓冲区，长度至少为 n
 * @param numa 输入操作数，长度为 n
 * @param n 操作数的 limb 长度
 * @warning n > 0, eqsep(dst,numa)
 * @return [numa,n] != 0 时返回 1，否则返回 0
 */
static mp_limb_t mrs_neg(mp_ptr dst, mp_srcptr numa, mp_size_t n) {
    if (lmmp_zero_q_(numa, n)) {
        lmmp_zero(dst, n);
        return 0;
    }
    /* B^n - x = ~x + 1；x != 0 保证 ~x + 1 不越过 [dst,n]。 */
    lmmp_not_(dst, numa, n);
    lmmp_inc(dst);
    return 1;
}

/**
 * @brief 模 B^n + 1 基例乘法 [rp,n+1] = [ap,n+1] * [bp,n+1] mod (B^n + 1)。
 * @param rp 输出缓冲区，长度至少为 n + 1
 * @param ap 第一操作数，值域 [0, B^n]
 * @param bp 第二操作数，值域 [0, B^n]
 * @param n 模长（limb）
 * @param tp 工作区，长度至少为 2*n（允许 tp == rp）
 * @warning n > 0, sep(tp,[ap|bp]) 或 tp == rp
 */
static void mrs_mul_bnp1(mp_ptr rp, mp_srcptr ap, mp_srcptr bp, mp_size_t n, mp_ptr tp) {
    mp_limb_t cy;
    if (ap[n] | bp[n]) {
        if (ap[n])
            cy = bp[n] + mrs_neg(rp, bp, n);
        else
            cy = mrs_neg(rp, ap, n);
    } else {
        lmmp_mul_n_(tp, ap, bp, n);
        cy = lmmp_sub_n_(rp, tp, tp + n, n);
    }
    rp[n] = 0;
    lmmp_inc_1(rp, cy);
}

/**
 * @brief 模 B^n + 1 基例平方 [rp,n+1] = [ap,n+1]^2 mod (B^n + 1)。
 * @param rp 输出缓冲区，长度至少为 n + 1
 * @param ap 输入操作数，值域 [0, B^n]
 * @param n 模长（limb）
 * @param tp 工作区，长度至少为 2*n（允许 tp == rp）
 * @warning n > 0, sep(tp,ap) 或 tp == rp
 */
static void mrs_sqr_bnp1(mp_ptr rp, mp_srcptr ap, mp_size_t n, mp_ptr tp) {
    mp_limb_t cy;
    if (ap[n]) {
        rp[0] = 1;
        lmmp_zero(rp + 1, n);
        return;
    }
    lmmp_sqr_(tp, ap, n);
    cy = lmmp_sub_n_(rp, tp, tp + n, n);
    rp[n] = 0;
    lmmp_inc_1(rp, cy);
}

/**
 * @brief 分治梅森乘法核心（半归一化约定：零类可表示为 B^rn - 1）。
 * @param rp 输出 [rp,rn] = [ap,an] * [bp,bn] mod (B^rn - 1)
 * @param rn 模长（limb）
 * @param ap 第一操作数，长度为 an
 * @param an 第一操作数的 limb 长度
 * @param bp 第二操作数，长度为 bn
 * @param bn 第二操作数的 limb 长度
 * @param tp 工作区，长度至少为 2*rn + 4
 * @warning 0 < bn <= an <= rn, an + bn > rn / 2, sep(rp,[ap|bp]), sep(tp,[rp|ap|bp])
 */
static void mrs_mul_core(mp_ptr rp, mp_size_t rn, mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn, mp_ptr tp) {
    if ((rn & 1) != 0 || rn < MUL_MERSENNE_DC_THRESHOLD) {
        if (bn < rn) {
            if (an + bn <= rn) {
                lmmp_mul_(rp, ap, an, bp, bn);
                lmmp_zero(rp + an + bn, rn - (an + bn));
            } else {
                lmmp_mul_(tp, ap, an, bp, bn);
                mp_limb_t cy = lmmp_add_(rp, tp, rn, tp + rn, an + bn - rn);
                lmmp_inc_1(rp, cy);
            }
        } else {
            lmmp_mul_n_(tp, ap, bp, rn);
            mp_limb_t cy = lmmp_add_n_(rp, tp, tp + rn, rn);
            lmmp_inc_1(rp, cy);
        }
        return;
    }

    mp_size_t n = rn >> 1;
    mp_limb_t cy;
    lmmp_debug_assert(an + bn > n);

    /* x = -xp * B^n + (B^n + 1) * [(xp + xm) / 2 mod (B^n - 1)] */
#define a0  ap
#define a1  (ap + n)
#define b0  bp
#define b1  (bp + n)
#define xp  tp
#define sp1 (tp + 2 * n + 2)

    {
        mp_srcptr am1, bm1;
        mp_size_t anm, bnm;
        mp_ptr so;

        bm1 = b0;
        bnm = bn;
        if (an > n) {
            am1 = xp;
            cy = lmmp_add_(xp, a0, n, a1, an - n);
            lmmp_inc_1(xp, cy);
            anm = n;
            so = xp + n;
            if (bn > n) {
                bm1 = so;
                cy = lmmp_add_(so, b0, n, b1, bn - n);
                lmmp_inc_1(so, cy);
                bnm = n;
                so += n;
            }
        } else {
            so = xp;
            am1 = a0;
            anm = an;
        }

        mrs_mul_core(rp, n, am1, anm, bm1, bnm, so);
    }

    {
        mp_srcptr ap1, bp1;
        mp_size_t anp, bnp;

        bp1 = b0;
        bnp = bn;
        if (an > n) {
            ap1 = sp1;
            cy = lmmp_sub_(sp1, a0, n, a1, an - n);
            sp1[n] = 0;
            lmmp_inc_1(sp1, cy);
            anp = n + sp1[n];
            if (bn > n) {
                bp1 = sp1 + n + 1;
                cy = lmmp_sub_(sp1 + n + 1, b0, n, b1, bn - n);
                sp1[2 * n + 1] = 0;
                lmmp_inc_1(sp1 + n + 1, cy);
                bnp = n + bp1[n];
            }
        } else {
            ap1 = a0;
            anp = an;
        }

        if (n >= MUL_MERSENNE_FERMAT_THRESHOLD && mrs_fermat_usable(n)) {
            lmmp_mul_fermat_(xp, n, ap1, anp, bp1, bnp);
        } else if (bp1 == b0) {
            lmmp_mul_(xp, ap1, anp, bp1, bnp);
            anp = anp + bnp - n;
            lmmp_debug_assert(anp <= n || xp[2 * n] == 0);
            anp -= anp > n;
            cy = lmmp_sub_(xp, xp, n, xp + n, anp);
            xp[n] = 0;
            lmmp_inc_1(xp, cy);
        } else {
            mrs_mul_bnp1(xp, ap1, bp1, n, xp);
        }
    }

    cy = lmmp_shr1add_nc_(rp, rp, xp, n, xp[n]);
    cy <<= LIMB_BITS - 1;
    rp[n - 1] += cy;
    if (rp[n - 1] < cy)
        lmmp_inc(rp);

    if (an + bn < rn) {
        /* 仅当值占 [rp,an+bn] 时补零至 rn。 */
        cy = lmmp_sub_n_(rp + n, rp, xp, an + bn - n);
        cy = xp[n] + lmmp_sub_nc_(xp + an + bn - n, rp + an + bn - n, xp + an + bn - n, rn - (an + bn), cy);
        cy = lmmp_sub_1_(rp, rp, an + bn, cy);
        lmmp_zero(rp + an + bn, rn - (an + bn));
    } else {
        cy = xp[n] + lmmp_sub_n_(rp + n, rp, xp, n);
        lmmp_dec_1(rp, cy);
    }

#undef a0
#undef a1
#undef b0
#undef b1
#undef xp
#undef sp1
}

/**
 * @brief 分治梅森平方核心（半归一化约定：零类可表示为 B^rn - 1）。
 * @param rp 输出 [rp,rn] = [ap,an]^2 mod (B^rn - 1)
 * @param rn 模长（limb）
 * @param ap 操作数，长度为 an
 * @param an 操作数的 limb 长度
 * @param tp 工作区，长度至少为 2*rn + 4
 * @warning 0 < an <= rn, 4*an > rn, sep(rp,ap), sep(tp,[rp|ap])
 */
static void mrs_sqr_core(mp_ptr rp, mp_size_t rn, mp_srcptr ap, mp_size_t an, mp_ptr tp) {
    if ((rn & 1) != 0 || rn < SQR_MERSENNE_DC_THRESHOLD) {
        if (an < rn) {
            if (2 * an <= rn) {
                lmmp_sqr_(rp, ap, an);
                lmmp_zero(rp + 2 * an, rn - 2 * an);
            } else {
                lmmp_sqr_(tp, ap, an);
                mp_limb_t cy = lmmp_add_(rp, tp, rn, tp + rn, 2 * an - rn);
                lmmp_inc_1(rp, cy);
            }
        } else {
            lmmp_sqr_(tp, ap, rn);
            mp_limb_t cy = lmmp_add_n_(rp, tp, tp + rn, rn);
            lmmp_inc_1(rp, cy);
        }
        return;
    }

    mp_size_t n = rn >> 1;
    mp_limb_t cy;
    lmmp_debug_assert(2 * an > n);

#define a0  ap
#define a1  (ap + n)
#define xp  tp
#define sp1 (tp + 2 * n + 2)

    {
        mp_srcptr am1;
        mp_size_t anm;
        mp_ptr so;

        if (an > n) {
            so = xp + n;
            am1 = xp;
            cy = lmmp_add_(xp, a0, n, a1, an - n);
            lmmp_inc_1(xp, cy);
            anm = n;
        } else {
            so = xp;
            am1 = a0;
            anm = an;
        }

        mrs_sqr_core(rp, n, am1, anm, so);
    }

    {
        mp_srcptr ap1;
        mp_size_t anp;

        if (an > n) {
            ap1 = sp1;
            cy = lmmp_sub_(sp1, a0, n, a1, an - n);
            sp1[n] = 0;
            lmmp_inc_1(sp1, cy);
            anp = n + sp1[n];
        } else {
            ap1 = a0;
            anp = an;
        }

        if (n >= SQR_MERSENNE_FERMAT_THRESHOLD && mrs_fermat_usable(n)) {
            lmmp_sqr_fermat_(xp, n, ap1, anp);
        } else if (ap1 == a0) {
            lmmp_sqr_(xp, a0, an);
            anp = 2 * an - n;
            cy = lmmp_sub_(xp, xp, n, xp + n, anp);
            xp[n] = 0;
            lmmp_inc_1(xp, cy);
        } else {
            mrs_sqr_bnp1(xp, ap1, n, xp);
        }
    }

    cy = lmmp_shr1add_nc_(rp, rp, xp, n, xp[n]);
    cy <<= LIMB_BITS - 1;
    rp[n - 1] += cy;
    if (rp[n - 1] < cy)
        lmmp_inc(rp);

    if (2 * an < rn) {
        /* 仅当值占 [rp,2*an] 时补零至 rn。 */
        cy = lmmp_sub_n_(rp + n, rp, xp, 2 * an - n);
        cy = xp[n] + lmmp_sub_nc_(xp + 2 * an - n, rp + 2 * an - n, xp + 2 * an - n, rn - 2 * an, cy);
        cy = lmmp_sub_1_(rp, rp, 2 * an, cy);
        lmmp_zero(rp + 2 * an, rn - 2 * an);
    } else {
        cy = xp[n] + lmmp_sub_n_(rp + n, rp, xp, n);
        lmmp_dec_1(rp, cy);
    }

#undef a0
#undef a1
#undef xp
#undef sp1
}

/**
 * @brief 将半归一化零类 B^n - 1 归一化为 0。
 * @param p 输入输出缓冲区，长度为 n
 * @param n limb 长度
 */
static void mrs_norm_zero(mp_ptr p, mp_size_t n) {
    mp_size_t i = 0;
    while (i < n && p[i] == ~(mp_limb_t)0)
        ++i;
    if (i == n)
        lmmp_zero(p, n);
}

void lmmp_mul_mersenne_dc_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(na > 0 && nb > 0);
    lmmp_param_assert(nb <= na && na <= rn);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    lmmp_debug_assert(na + nb > rn / 2);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(2 * rn + 4, mp_limb_t);
    mrs_mul_core(dst, rn, numa, na, numb, nb, tp);
    mrs_norm_zero(dst, rn);
    TEMP_FREE;
}

void lmmp_sqr_mersenne_dc_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na) {
    lmmp_param_assert(na > 0 && na <= rn);
    lmmp_param_assert(dst != NULL && numa != NULL);
    lmmp_debug_assert(4 * na > rn);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(2 * rn + 4, mp_limb_t);
    mrs_sqr_core(dst, rn, numa, na, tp);
    mrs_norm_zero(dst, rn);
    TEMP_FREE;
}

mp_size_t lmmp_mersenne_next_size_(mp_size_t n) {
    if (n < MUL_MERSENNE_DC_THRESHOLD)
        return n;
    if (n < 4 * (MUL_MERSENNE_DC_THRESHOLD - 1) + 1)
        return (n + 1) & ~(mp_size_t)1;
    if (n < 8 * (MUL_MERSENNE_DC_THRESHOLD - 1) + 1)
        return (n + 3) & ~(mp_size_t)3;
    mp_size_t nh = (n + 1) >> 1;
    if (nh < MUL_FFT_MODF_THRESHOLD)
        return (n + 7) & ~(mp_size_t)7;
    return 2 * lmmp_fft_next_size_(nh);
}

void lmmp_mul_mersenne_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    if (na < nb) {
        mp_srcptr tp = numa;
        mp_size_t tn = na;
        numa = numb;
        na = nb;
        numb = tp;
        nb = tn;
    }
    if (na + nb <= rn / 2) {
        lmmp_mul_(dst, numa, na, numb, nb);
        lmmp_zero(dst + na + nb, rn - (na + nb));
        return;
    }
    if (rn >= MUL_MERSENNE_FFT_THRESHOLD && lmmp_fft_next_size_(rn) == rn)
        lmmp_mul_mersenne_fft_(dst, rn, numa, na, numb, nb);
    else
        lmmp_mul_mersenne_dc_(dst, rn, numa, na, numb, nb);
}

void lmmp_sqr_mersenne_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na) {
    if (4 * na <= rn) {
        lmmp_sqr_(dst, numa, na);
        lmmp_zero(dst + 2 * na, rn - 2 * na);
        return;
    }
    if (rn >= SQR_MERSENNE_FFT_THRESHOLD && lmmp_fft_next_size_(rn) == rn)
        lmmp_sqr_mersenne_fft_(dst, rn, numa, na);
    else
        lmmp_sqr_mersenne_dc_(dst, rn, numa, na);
}
