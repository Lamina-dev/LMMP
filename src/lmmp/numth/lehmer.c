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
#include "numth/gcd.h"


LMMP_VECT_CONSERVATIVE

/**
 * @brief 从顶端对齐的 127 bit 窗口中连续估商，累积单 limb 非负变换矩阵 U。
 * @param U 输出单 limb 变换矩阵（元素小于 2^62，行列式为 1 或 -1）
 * @param ap 较大分量数组（长度为 n 个 limb，最高 limb 非零）
 * @param bp 较小分量数组（长度为 n 个 limb，允许高位补零）
 * @param n 公共 limb 长度
 * @param jbits 可选 5 bit Jacobi 状态指针；非 NULL 时同步按接受的商更新
 * @param trial 为 true 时在常规估商前先试商 1 和 2
 * @warning n >= 2, ap[n-1] != 0, sep(U,jbits)
 * @return 至少接受一个商时返回 true；否则返回 false 且 U 与 *jbits 不变
 * @note 对窗口 (uh*B + ul, vh*B + vl) 仅在 q = floor(uh/(vh+1)) <= vh 且 vh >= 2 时迭代，
 *       停止时保证余数 >= 2^65，从而应用到完整数对时截断误差不会翻转符号。
 */
static inline bool lehmer_window_(
    lmmp_lehmer_matrix_t* restrict     U,
    mp_srcptr             restrict    ap,
    mp_srcptr             restrict    bp,
    mp_size_t                          n,
    unsigned int*         restrict jbits,
    bool                           trial
) {
    lmmp_debug_assert(n >= 2);
    lmmp_debug_assert(ap[n - 1] != 0);

    mp_limb_t xh, xl, yh, yl;
    int kz = lmmp_limb_bits_(ap[n - 1]);
    if (kz >= 64) {
        xh = ap[n - 1] >> 1;
        xl = (ap[n - 1] << 63) | (ap[n - 2] >> 1);
        yh = bp[n - 1] >> 1;
        yl = (bp[n - 1] << 63) | (bp[n - 2] >> 1);
    } else if (kz == 63) {
        xh = ap[n - 1];
        xl = ap[n - 2];
        yh = bp[n - 1];
        yl = bp[n - 2];
    } else {
        int sh = 63 - kz; /* [1, 62] */
        xh = (ap[n - 1] << sh) | (ap[n - 2] >> (64 - sh));
        xl = (ap[n - 2] << sh) | (n > 2 ? ap[n - 3] >> (64 - sh) : 0);
        yh = (bp[n - 1] << sh) | (bp[n - 2] >> (64 - sh));
        yl = (bp[n - 2] << sh) | (n > 2 ? bp[n - 3] >> (64 - sh) : 0);
    }
    if ((xh == yh && xl == yl) || yh < 2)
        return 0;

    mp_limb_t u00 = 1, u01 = 0, u10 = 0, u11 = 1;
    mp_limb_t uh = xh, ul = xl, vh = yh, vl = yl;
    unsigned int bits = jbits ? *jbits : 0;

    for (;;) {
        mp_limb_t q, rl, rh;
        rl = ul - vl;
        rh = uh - vh - (ul < vl);
        if (trial && (rh < vh || (rh == vh && rl < vl))) {
            q = 1;
        } else {
            mp_limb_t rl2 = rl - vl;
            mp_limb_t rh2 = rh - vh - (rl < vl);
            if (trial && (rh2 < vh || (rh2 == vh && rl2 < vl))) {
                q = 2;
                rl = rl2;
                rh = rh2;
            } else {
                /* 余数小于 (vh+1+q)B。只在 q <= vh 时校正，最多减两次。 */
                q = uh / (vh + 1);
                if (q > vh)
                    break;
                mp_limb_t al, ah, bl, bh;
                _umul64to128_(q, vl, &bl, &bh);
                _umul64to128_(q, vh, &al, &ah);
                (void)ah;
                rl = ul - bl;
                rh = uh - al - bh - (ul < bl);
                while (rh > vh || (rh == vh && rl >= vl)) {
                    ++q;
                    mp_limb_t t = rl - vl;
                    int borrow = rl < vl;
                    rl = t;
                    rh = rh - vh - borrow;
                }
            }
        }
        if (rh < 2)
            break; /* 保证停止时 v >= 2^65 */
        if (jbits)
            bits = lmmp_jacobi_bits_step_(bits, q);
        mp_limb_t a00 = u00, a10 = u10;
        u00 = q * a00 + u01;
        u10 = q * a10 + u11;
        u01 = a00;
        u11 = a10;
        uh = vh;
        ul = vl;
        vh = rh;
        vl = rl;
    }

    if (u00 == 1 && u01 == 0 && u10 == 0 && u11 == 1)
        return 0;
    /* det = +1 或 -1，按无符号模 B 计算即可确定符号。 */
    mp_limb_t d = u00 * u11 - u01 * u10;
    lmmp_debug_assert(d == 1 || d == (mp_limb_t)-1);
    *U = (lmmp_lehmer_matrix_t){u00, u01, u10, u11, d == 1 ? 1 : -1};
    if (jbits)
        *jbits = bits;
    return true;
}

/**
 * @brief 计算线性差 [dst,n] = k * [x,n] - m * [y,n]，返回实际 limb 长度。
 * @param dst 输出缓冲区（容量至少 n 个 limb）
 * @param x 正项向量指针（长度为 n 个 limb）
 * @param k 正项单 limb 标量系数
 * @param y 负项向量指针（长度为 n 个 limb）
 * @param m 负项单 limb 标量系数
 * @param n 公共 limb 长度
 * @warning n >= 2, sep(dst,[x|y])；保证数学结果落在 (0, B^n) 内
 * @return 结果长度（n 或 n - 1）
 */
static inline mp_size_t lehmer_mul_sub_(
    mp_ptr    restrict dst,
    mp_srcptr restrict   x,
    mp_limb_t            k,
    mp_srcptr restrict   y,
    mp_limb_t            m,
    mp_size_t            n
) {
    /*
       窗口余数至少为 2^65，矩阵元素小于 2^62，截断误差小于 2^63 个最低位单位。
       两行差均为正且小于 B^n，乘法的高位应与乘减的借位相等。
    */
    mp_limb_t high = lmmp_mul_1_(dst, x, n, k);
    mp_limb_t borrow = lmmp_submul_1_(dst, y, n, m);
    lmmp_debug_assert(high == borrow);
    lmmp_debug_assert(dst[n - 1] || dst[n - 2]);
    return n - (dst[n - 1] == 0);
}

bool lmmp_lehmer_try_(
    lmmp_lehmer_matrix_t* restrict     U,
    lmmp_gcd_pair_t*      restrict   out,
    mp_srcptr             restrict     a,
    mp_srcptr             restrict     b,
    mp_size_t                          n,
    mp_size_t                      floor,
    unsigned int*         restrict jbits
) {
    unsigned int bits = jbits ? *jbits : 0;
    /* 在商循环之外选择是否维护 Jacobi 状态。 */
    if (jbits) {
        if (!lehmer_window_(U, a, b, n, &bits, true))
            return false;
    } else if (n <= 4) {
        if (!lehmer_window_(U, a, b, n, NULL, true))
            return false;
    } else if (!lehmer_window_(U, a, b, n, NULL, false)) {
        return false;
    }
    if (U->det > 0) {
        out->an = lehmer_mul_sub_(out->a, a, U->m11, b, U->m01, n);
        out->bn = lehmer_mul_sub_(out->b, b, U->m00, a, U->m10, n);
    } else {
        out->an = lehmer_mul_sub_(out->a, b, U->m01, a, U->m11, n);
        out->bn = lehmer_mul_sub_(out->b, a, U->m10, b, U->m00, n);
    }
    if (out->an < floor || out->bn < floor)
        return false;
    if (lmmp_cmp_(out->a, out->b, n) < 0) {
        LMMP_SWAP(out->a, out->b, mp_ptr);
        LMMP_SWAP(out->an, out->bn, mp_size_t);
        LMMP_SWAP(U->m00, U->m01, mp_limb_t);
        LMMP_SWAP(U->m10, U->m11, mp_limb_t);
        U->det = -U->det;
        if (jbits)
            bits = lmmp_jacobi_bits_swap_(bits);
    }
    if (jbits)
        *jbits = bits;
    return true;
}

/**
 * @brief 用 127 bit Lehmer 窗口与除法步将工作数对归约至第二分量不超过 2 个 limb。
 * @param pair 工作数对（原地更新）
 * @param work 临时工作缓冲区（bits 为 NULL 时需 2*pair->an，否则需 3*pair->an 个 limb）
 * @param bits 可选 5 bit Jacobi 状态指针；非 NULL 时同步按商更新
 * @warning pair!=NULL, work!=NULL, pair->an >= pair->bn > 0
 */
static inline void lehmer_reduce_pair_(
    lmmp_gcd_pair_t* restrict pair,
    mp_ptr                    work,
    unsigned int*    restrict bits
) {
    lmmp_gcd_pair_t cur = *pair;
    lmmp_gcd_pair_t next = {work, work + cur.an, 0, 0};
    /* 普通 GCD 只求余数。Jacobi 还需要商的低两位。 */
    mp_ptr q = bits ? work + 2 * cur.an : NULL;
    lmmp_zero(cur.b + cur.bn, cur.an - cur.bn);
    while (cur.bn > 2) {
        lmmp_lehmer_matrix_t U;
        if (lmmp_lehmer_try_(&U, &next, cur.a, cur.b, cur.an, 0, bits)) {
            LMMP_SWAP(cur, next, lmmp_gcd_pair_t);
        } else {
            lmmp_div_(q, cur.a, cur.a, cur.an, cur.b, cur.bn);
            if (bits)
                *bits = lmmp_jacobi_bits_step_(*bits, q[0]);
            cur = (lmmp_gcd_pair_t){cur.b, cur.a, cur.bn, lmmp_gcd_norm_(cur.a, cur.bn)};
        }
        if (bits)
            lmmp_jacobi_bits_check_(*bits, cur.a[0], cur.b[0]);
    }
    *pair = cur;
}

mp_size_t lmmp_gcd_lehmer_core_(mp_ptr restrict dst, lmmp_gcd_pair_t* restrict pair, mp_ptr work) {
    lehmer_reduce_pair_(pair, work, NULL);
    lmmp_gcd_pair_t r = *pair;
    if (!r.bn) {
        lmmp_copy(dst, r.a, r.an);
        return r.an;
    }
    if (r.bn == 1) {
        dst[0] = r.an == 1 ? lmmp_gcd_11_(r.a[0], r.b[0]) : lmmp_gcd_1_(r.a, r.an, r.b[0]);
        return 1;
    }
    return r.an == 2 ? lmmp_gcd_22_(dst, r.a, r.b) : lmmp_gcd_2_(dst, r.a, r.an, r.b);
}

int lmmp_jacobi_lehmer_core_(lmmp_gcd_pair_t* restrict pair, unsigned int bits, mp_ptr work) {
    lehmer_reduce_pair_(pair, work, &bits);
    lmmp_gcd_pair_t r = *pair;
    return lmmp_jacobi_finish_(r.a, r.an, r.b, r.bn, bits);
}
