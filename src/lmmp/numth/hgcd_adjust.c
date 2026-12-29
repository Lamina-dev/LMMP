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
#include "impl/lmmp_macro.h"
#include "impl/mul_plan.h"
#include "numth/gcd.h"

LMMP_VECT_CONSERVATIVE


mp_size_t lmmp_hgcd_adjust_(
    const lmmp_hgcd_matrix_t* restrict      M1,
    int                                detsign,
    mp_ptr                    restrict     dap,
    mp_ptr                    restrict     dbp,
    mp_size_t*                restrict    blen,
    mp_srcptr                 restrict      ha,
    mp_srcptr                 restrict      hb,
    mp_size_t                              hn0,
    mp_srcptr                 restrict      ap,
    mp_srcptr                 restrict      bp,
    mp_size_t                                n,
    mp_size_t                                p,
    lmmp_hgcd_scratch_t                     sc
) {
    mp_size_t mn = lmmp_gcd_matrix_maxlen_(M1);
    mp_size_t N = p + mn + 1;
    mp_ptr t0 = lmmp_hgcd_salloc_(&sc, N);
    mp_ptr t1 = lmmp_hgcd_salloc_(&sc, N);
    mp_ptr t2 = lmmp_hgcd_salloc_(&sc, N);
    mp_ptr t3 = lmmp_hgcd_salloc_(&sc, N);

    if (n - p < mn || n < p + mn) {
        *blen = 0;
        return 0;
    }

    /*
       设低 p 个 limb 为 a0 和 b0，d = det(M1)。完整结果为
           a' = ha*B^p + d*(m11*a0 - m01*b0)
           b' = hb*B^p + d*(m00*b0 - m10*a0)
       四个乘积按 p+mn 个 limb 相加减，较短的乘积须先补零。
    */
    int det = detsign;
    mp_size_t n11 = M1->n[1][1], n10 = M1->n[1][0], n01 = M1->n[0][1], n00 = M1->n[0][0];
    if (n11 != 0) {
        lmmp_gcd_mul_(t0, ap, p, M1->m[1][1], n11);
        lmmp_zero(t0 + p + n11, mn - n11);
    } else {
        lmmp_zero(t0, N);
    }
    if (n10 != 0) {
        lmmp_gcd_mul_(t1, ap, p, M1->m[1][0], n10);
        lmmp_zero(t1 + p + n10, mn - n10);
    } else {
        lmmp_zero(t1, N);
    }
    if (n01 != 0) {
        lmmp_gcd_mul_(t2, bp, p, M1->m[0][1], n01);
        lmmp_zero(t2 + p + n01, mn - n01);
    } else {
        lmmp_zero(t2, N);
    }
    if (n00 != 0) {
        lmmp_gcd_mul_(t3, bp, p, M1->m[0][0], n00);
        lmmp_zero(t3 + p + n00, mn - n00);
    } else {
        lmmp_zero(t3, N);
    }

    mp_ptr adda = det > 0 ? t0 : t2;
    mp_ptr suba = det > 0 ? t2 : t0;
    mp_ptr addb = det > 0 ? t3 : t1;
    mp_ptr subb = det > 0 ? t1 : t3;

    lmmp_copy(dap + p, ha, hn0);
    lmmp_zero(dap + p + hn0, n - p - hn0);
    lmmp_copy(dap, adda, p);
    mp_limb_t carry = lmmp_add_(dap + p, dap + p, n - p, adda + p, mn);
    if (carry != 0) {
        return 0;
    }
    mp_limb_t borrow = lmmp_sub_(dap, dap, n, suba, p + mn);
    if (borrow != 0) {
        return 0;
    }

    lmmp_copy(dbp + p, hb, hn0);
    lmmp_zero(dbp + p + hn0, n - p - hn0);
    lmmp_copy(dbp, addb, p);
    carry = lmmp_add_(dbp + p, dbp + p, n - p, addb + p, mn);
    if (carry != 0) {
        return 0;
    }
    borrow = lmmp_sub_(dbp, dbp, n, subb, p + mn);
    if (borrow != 0) {
        return 0;
    }

    mp_size_t la = lmmp_gcd_norm_(dap, n);
    mp_size_t lb = lmmp_gcd_norm_(dbp, n);
    mp_size_t rn = la > lb ? la : lb;
    lmmp_zero(dap + la, rn - la);
    lmmp_zero(dbp + lb, rn - lb);
    *blen = lb;
    return rn;
}

/**
 * @brief 将 [src,sn] 梅森折叠为模 B^rn - 1 同余的 [dst,rn]。
 * @param dst 输出缓冲区（容量至少 rn 个 limb）
 * @param src 输入数组（长度为 sn 个 limb）
 * @param sn 输入 limb 长度
 * @param rn 目标模长（limb）
 * @warning rn > 0, sn > 0, sep(dst,src)
 * @note 每折叠一段产生进位时对 dst 加 1（利用 B^rn ≡ 1 mod (B^rn - 1)）。
 */
static void hgcd_fold_mersenne_(mp_ptr restrict dst, mp_srcptr restrict src, mp_size_t sn, mp_size_t rn) {
    lmmp_copy(dst, src, sn <= rn ? sn : rn);
    lmmp_zero(dst + (sn <= rn ? sn : rn), rn - (sn <= rn ? sn : rn));
    while (sn > rn) {
        src += rn;
        sn -= rn;
        mp_limb_t cy = lmmp_add_(dst, dst, rn, src, sn <= rn ? sn : rn);
        if (cy != 0) {
            lmmp_inc(dst);
        }
    }
}

mp_size_t lmmp_hgcd_apply_mod_(
    lmmp_hgcd_matrix_t* restrict        M1,
    int                            detsign,
    mp_ptr              restrict       dap,
    mp_ptr              restrict       dbp,
    mp_size_t*          restrict      blen,
    mp_srcptr           restrict        ap,
    mp_srcptr           restrict        bp,
    mp_size_t                            n,
    lmmp_hgcd_scratch_t                 sc
) {
    mp_size_t m00 = M1->n[0][0];
    mp_size_t m01 = M1->n[0][1];
    mp_size_t m10 = M1->n[1][0];
    mp_size_t m11 = M1->n[1][1];
    mp_size_t an = n;

    mp_size_t bn = lmmp_gcd_norm_(bp, n);

    mp_size_t nn = lmmp_hgcd_bound_(an, bn, m00, m01, m10, m11);
    int use_cache = lmmp_should_cache_mersenne_(nn + 1, 2);
    /* 模长至少比结果上界多一个 limb，用于识别模减后的负差。 */
    mp_size_t rn = use_cache ? lmmp_fft_mersenne_next_size_(nn + 1, 2)
                             : lmmp_mersenne_next_size_(nn + 1);
    if (rn <= lmmp_gcd_matrix_maxlen_(M1) || rn > n + 1) {
        *blen = 0;
        return 0;
    }

    mp_ptr fa = lmmp_hgcd_salloc_(&sc, rn);
    mp_ptr fb = lmmp_hgcd_salloc_(&sc, rn);
    hgcd_fold_mersenne_(fa, ap, an, rn);
    hgcd_fold_mersenne_(fb, bp, bn, rn);

    mp_ptr t11 = lmmp_hgcd_salloc_(&sc, rn);
    mp_ptr t01 = lmmp_hgcd_salloc_(&sc, rn);
    mp_ptr t00 = lmmp_hgcd_salloc_(&sc, rn);
    mp_ptr t10 = lmmp_hgcd_salloc_(&sc, rn);
    /* 同行两次乘法复用同一变换，矩阵元素按行补零，但不改实际长度。 */
    mp_size_t ml1 = LMMP_MAX(m00, m01);
    mp_size_t ml2 = LMMP_MAX(m10, m11);
    lmmp_zero(M1->m[0][0] + m00, ml1 - m00);
    lmmp_zero(M1->m[0][1] + m01, ml1 - m01);
    lmmp_zero(M1->m[1][0] + m10, ml2 - m10);
    lmmp_zero(M1->m[1][1] + m11, ml2 - m11);
    if (use_cache) {
        lmmp_mul_plan_t pa = lmmp_mul_mersenne_plan_create_(rn, fa, rn, 0);
        lmmp_mul_mersenne_plan_exec_(t11, M1->m[1][1], ml2, pa);
        lmmp_mul_mersenne_plan_exec_(t10, M1->m[1][0], ml2, pa);
        lmmp_mul_plan_free_(pa);
        lmmp_mul_plan_t pb = lmmp_mul_mersenne_plan_create_(rn, fb, rn, 0);
        lmmp_mul_mersenne_plan_exec_(t01, M1->m[0][1], ml1, pb);
        lmmp_mul_mersenne_plan_exec_(t00, M1->m[0][0], ml1, pb);
        lmmp_mul_plan_free_(pb);
    } else {
        lmmp_mul_mersenne_(t11, rn, fa, rn, M1->m[1][1], ml2);
        lmmp_mul_mersenne_(t10, rn, fa, rn, M1->m[1][0], ml2);
        lmmp_mul_mersenne_(t01, rn, fb, rn, M1->m[0][1], ml1);
        lmmp_mul_mersenne_(t00, rn, fb, rn, M1->m[0][0], ml1);
    }

    /* 借位时补入的是 B^rn，须再减 1 才等价于补入 B^rn-1。 */
    mp_ptr va, vb;
    mp_limb_t cy;
    if (detsign > 0) {
        va = t11;
        vb = t00;
        cy = lmmp_sub_n_(va, t11, t01, rn);
        if (cy)
            lmmp_dec(va);
        cy = lmmp_sub_n_(vb, t00, t10, rn);
        if (cy)
            lmmp_dec(vb);
    } else {
        va = t01;
        vb = t10;
        cy = lmmp_sub_n_(va, t01, t11, rn);
        if (cy)
            lmmp_dec(va);
        cy = lmmp_sub_n_(vb, t10, t00, rn);
        if (cy)
            lmmp_dec(vb);
    }

    /* rn > nn。负差的模表示接近 B^rn，不能作为合法的 nn limb 结果。 */

    mp_size_t alen = lmmp_gcd_norm_(va, rn);
    mp_size_t lb = lmmp_gcd_norm_(vb, rn);
    if (alen > nn || lb > nn) {
        *blen = 0;
        return 0;
    }

    mp_size_t rn_out = alen > lb ? alen : lb;
    if (rn_out == 0) {
        *blen = 0;
        return 0;
    }
    *blen = lb;
    lmmp_copy(dap, va, alen);
    lmmp_zero(dap + alen, rn_out - alen);
    lmmp_copy(dbp, vb, lb);
    lmmp_zero(dbp + lb, rn_out - lb);
    return rn_out;
}
