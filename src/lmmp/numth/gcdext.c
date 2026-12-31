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
#include "mparam.h"
#include "numth/gcd.h"


LMMP_VECT_CONSERVATIVE

/*
    对原数对 U >= V，维护 V = x*a + y*b。若 (a,b)^T = M*(a',b')^T，
    则系数行右乘 M，det 记录累积行列式的符号。
    当 (a,b) = (g,0) 时，x = V/g，U 的系数为 det*y mod x。
*/
typedef struct {
    mp_ptr x, y;
    mp_size_t xn, yn;
    int det;
} gcdext_row_t;

/**
 * @brief 按欧几里得商 q 更新系数行 (x, y) 为 (q*x + y, x)。
 * @param r 系数行结构，满足 V = x*a + y*b（x、y 非负）
 * @param q 单 limb 欧几里得商
 * @warning r!=NULL, r->x 与 r->y 容量足以容纳更新后的长度（至少 max(r->xn, r->yn) + 2）
 * @note 若 r->xn 为 0，则仅交换两项及其长度；更新后不改变 r->det，由调用方负责取反。
 */
static void gcdext_row_apply_quotient_(gcdext_row_t* restrict r, mp_limb_t q) {
    if (r->xn) {
        mp_size_t n = LMMP_MAX(r->xn, r->yn);
        if (r->yn < n)
            lmmp_zero(r->y + r->yn, n - r->yn);
        mp_limb_t cy = lmmp_addmul_1_(r->y, r->x, r->xn, q);
        if (cy && n > r->xn)
            cy = lmmp_add_1_(r->y + r->xn, r->y + r->xn, n - r->xn, cy);
        r->y[n] = cy;
        r->yn = n + (cy != 0);
    }
    LMMP_SWAP(r->x, r->y, mp_ptr);
    LMMP_SWAP(r->xn, r->yn, mp_size_t);
}

/**
 * @brief 计算系数行 (x, y) 与矩阵 M 第 col 列的内积。
 * @param dst 输出缓冲区（容量至少 max(xn, yn) + maxlen(M) + 1 个 limb）
 * @param tmp 临时缓冲区（容量至少 max(xn, yn) + maxlen(M) + 2 个 limb）
 * @param x 与 M 对角元相乘的系数幅度数组（长度为 xn 个 limb）
 * @param xn x 的 limb 长度
 * @param y 与 M 非对角元相乘的系数幅度数组（长度为 yn 个 limb）
 * @param yn y 的 limb 长度
 * @param M 变换矩阵
 * @param col 列索引，取值 [0|1]
 * @warning eqsep(dst,x), sep(dst,y), sep(tmp,[dst|x|y]), M!=NULL, col==0 || col==1
 * @return 内积去除高位零后的实际 limb 长度
 * @note 计算结果为 x * M[col][col] + y * M[1-col][col]；调用者按 col 对调 (x, y) 即可复用。
 */
static mp_size_t gcdext_row_dot_(
    mp_ptr                             dst,
    mp_ptr                    restrict tmp,
    mp_srcptr                            x,
    mp_size_t                           xn,
    mp_srcptr                 restrict   y,
    mp_size_t                           yn,
    const lmmp_hgcd_matrix_t* restrict   M,
    int                                col
) {
    mp_size_t a = M->n[col][col], b = M->n[1 - col][col];
    mp_size_t n = 0, m = 0;
    if (xn && a) {
        lmmp_gcd_mul_(tmp, x, xn, M->m[col][col], a);
        n = xn + a;
    }
    if (yn && b) {
        lmmp_gcd_mul_(dst, y, yn, M->m[1 - col][col], b);
        m = yn + b;
    }
    if (!m) {
        lmmp_copy(dst, tmp, n);
        return lmmp_gcd_norm_(dst, n);
    }
    if (!n)
        return lmmp_gcd_norm_(dst, m);
    mp_limb_t cy = m >= n ? lmmp_add_(dst, dst, m, tmp, n) : lmmp_add_(dst, tmp, n, dst, m);
    mp_size_t len = LMMP_MAX(m, n);
    if (cy)
        dst[len++] = cy;
    return lmmp_gcd_norm_(dst, len);
}

/**
 * @brief 将系数行 r 右乘变换矩阵 M，并乘入行列式符号 det。
 * @param r 系数行结构（原地更新）
 * @param M 变换矩阵（非负元素）
 * @param det M 的行列式符号，取值 [1|-1]
 * @param sc 临时工作空间（按值传入，返回后父层可复用）
 * @warning r!=NULL, M!=NULL, det==1 || det==-1, sep(r,M)
 * @note 维持行不变式 V = x*a + y*b：当 (a, b)^T = M * (a', b')^T 时，
 *       新系数行为 (x', y') = (x, y) * M，同时 r->det 乘以 det。
 */
static void gcdext_row_mul_(
    gcdext_row_t*             restrict   r,
    const lmmp_hgcd_matrix_t* restrict   M,
    int                                det,
    lmmp_hgcd_scratch_t                 sc
) {
    r->det *= det;
    /* 行有一项为零时，另一项必为 1。 */
    if (!r->xn || !r->yn) {
        int i = r->xn ? 0 : 1;
        r->xn = M->n[i][0];
        r->yn = M->n[i][1];
        lmmp_copy(r->x, M->m[i][0], r->xn);
        lmmp_copy(r->y, M->m[i][1], r->yn);
        return;
    }
    /* 保留 x 的副本。第二列先用原 y 计算暂存项，再覆盖 y。 */
    mp_size_t xn = r->xn, yn = r->yn;
    mp_ptr x = lmmp_hgcd_salloc_(&sc, xn);
    lmmp_copy(x, r->x, xn);
    mp_ptr tmp = lmmp_hgcd_salloc_(&sc, LMMP_MAX(xn, yn) + lmmp_gcd_matrix_maxlen_(M) + 2);
    r->xn = gcdext_row_dot_(r->x, tmp, x, xn, r->y, yn, M, 0);
    r->yn = gcdext_row_dot_(r->y, tmp, r->y, yn, x, xn, M, 1);
}

/**
 * @brief 从同余类 det*u1 (mod u0) 中选取绝对值最小的代表元，平局时取正。
 * @param sp 输出代表元幅度（容量至少 u0n 个 limb）
 * @param sneg 输出代表元符号（1 表示负，0 表示非负）
 * @param u0p 模数 u0 = V/g 数组（长度为 u0n 个 limb）
 * @param u0n u0 的 limb 长度
 * @param u1p 原始系数幅度 u1 数组（长度为 u1n 个 limb，满足 0 <= u1 <= u0）
 * @param u1n u1 的 limb 长度
 * @param det 当前累积行列式符号，取值 [1|-1]
 * @param t1 临时缓冲区（容量至少 u1n + 1 个 limb）
 * @warning sep(sp,sneg,u0p,u1p,t1), u0n>0, u1n<=u0n, det==1 || det==-1
 * @return 所选系数的实际 limb 长度（0 表示系数为零）
 * @note 若 2*u1 <= u0，则直接取 det*u1（2*u1 == u0 时平局取正）；
 *       否则取 -det*(u0 - u1)。
 */
static mp_size_t gcdext_min_coeff_(
    mp_ptr    restrict   sp,
    int*      restrict sneg,
    mp_srcptr restrict  u0p,
    mp_size_t           u0n,
    mp_srcptr restrict  u1p,
    mp_size_t           u1n,
    int                 det,
    mp_ptr    restrict   t1
) {
    if (u1n == 0) {
        *sneg = 0;
        return 0;
    }
    mp_limb_t c2 = lmmp_shl_(t1, u1p, u1n, 1);
    t1[u1n] = c2;
    mp_size_t twon = u1n + (c2 != 0);
    int cmp2;
    if (twon != u0n) {
        cmp2 = twon < u0n ? -1 : 1;
    } else {
        cmp2 = lmmp_cmp_(t1, u0p, u0n);
    }
    if (cmp2 <= 0) {
        lmmp_copy(sp, u1p, u1n);
        *sneg = cmp2 == 0 ? 0 : det < 0;
        return u1n;
    }

    lmmp_sub_(sp, u0p, u0n, u1p, u1n);
    mp_size_t rn = lmmp_gcd_norm_(sp, u0n);
    *sneg = (det > 0 && rn != 0);
    return rn;
}

/**
 * @brief 由已知系数 S 导出另一侧系数 T = (g - S*X) / Y，返回 |T| 的长度。
 * @param dst 输出 |T| 的缓冲区（容量至少 xn + 1 个 limb，不足时会先写 qt 再拷贝）
 * @param tneg 输出 T 的符号（1 表示负，0 表示非负）
 * @param gp 最大公约数 g 数组（长度为 gn 个 limb）
 * @param gn g 的 limb 长度
 * @param sp 已知系数 |S| 数组（长度为 sn 个 limb）
 * @param sn |S| 的 limb 长度
 * @param sneg S 的符号（1 表示负，0 表示非负）
 * @param xp 已知系数对应的原输入 X（长度为 xn 个 limb）
 * @param xn X 的 limb 长度
 * @param yp 待求解系数对应的原输入 Y（长度为 yn 个 limb）
 * @param yn Y 的 limb 长度
 * @param nb 临时缓冲区，存放 |g - S*X|（容量至少 sn + xn + 2 个 limb）
 * @param yt 临时缓冲区，存放约去因子 2 后的 Y（容量至少 yn 个 limb）
 * @param qt 临时缓冲区，存放精确除法商（容量至少 sn + xn + 2 个 limb）
 * @warning gn>0, xn>0, yn>0, sep(tneg,gp,sp,nb,yt,qt), sep(dst,[gp|sp|nb|yt|qt]),
 *          eqsep(dst,[xp|yp]), Y 整除 (g - S*X)
 * @return |T| 去除高位零后的实际 limb 长度（0 表示 T == 0）
 * @note 若 S == 0，则直接取 T = 1（g == Y）；否则先约去 Y 中全部因子 2，
 *       再调用 lmmp_divexact_ 精确求商。
 */
static mp_size_t gcdext_derive_coeff_(
    mp_ptr              dst,
    int*      restrict tneg,
    mp_srcptr restrict   gp,
    mp_size_t            gn,
    mp_srcptr restrict   sp,
    mp_size_t            sn,
    int                sneg,
    mp_srcptr            xp,
    mp_size_t            xn,
    mp_srcptr            yp,
    mp_size_t            yn,
    mp_ptr    restrict   nb,
    mp_ptr    restrict   yt,
    mp_ptr    restrict   qt
) {
    if (sn == 0) {
        dst[0] = 1;
        *tneg = 0;
        return 1;
    }

    if (sn >= xn)
        lmmp_mul_(nb, sp, sn, xp, xn);
    else
        lmmp_mul_(nb, xp, xn, sp, sn);
    mp_size_t pn = lmmp_gcd_norm_(nb, sn + xn);
    lmmp_debug_assert(pn > 0);

    if (sneg) {
        mp_limb_t c = lmmp_add_(nb, nb, pn, gp, gn);
        if (c != 0)
            nb[pn++] = c;
        *tneg = 0;
    } else {
        mp_limb_t bw = lmmp_sub_(nb, nb, pn, gp, gn);
        lmmp_debug_assert(bw == 0);
        pn = lmmp_gcd_norm_(nb, pn);
        *tneg = pn != 0;
    }
    if (pn == 0) {
        dst[0] = 0;
        *tneg = 0;
        return 0;
    }
    /* N = |g-S*X| 能被 Y 整除。约去 Y 中所有因子 2，使精确除法的除数为奇数。 */
    mp_size_t j = 0;
    LMMP_NOVECTOR
    while (yp[j] == 0) ++j;
    mp_limb_t y0;
    int sb;
    ctz_shr_u64(y0, yp[j], sb);
    (void)y0;

    mp_ptr np = nb + j;
    mp_size_t nn = pn - j;
    if (sb != 0) {
        mp_limb_t out = lmmp_shr_(np, np, nn, sb);
        lmmp_debug_assert(out == 0);
        nn = lmmp_gcd_norm_(np, nn);
    }

    mp_size_t yn2 = yn - j;
    if (sb != 0) {
        lmmp_shr_(yt, yp + j, yn2, sb);
        yn2 = lmmp_gcd_norm_(yt, yn2);
    } else {
        lmmp_copy(yt, yp + j, yn2);
    }
    lmmp_debug_assert(yn2 > 0 && (yt[0] & 1) == 1);
    lmmp_debug_assert(nn >= yn2);
    /* 精确除法会写 nn-yn2+1 个 limb，可能超过 dst 的容量，须先写入 qt。 */
    lmmp_divexact_(qt, np, nn, yt, yn2);
    mp_size_t rn = lmmp_gcd_norm_(qt, nn - yn2 + 1);
    lmmp_debug_assert(rn > 0);
    lmmp_copy(dst, qt, rn);
    return rn;
}

/**
 * @brief 按原输入顺序 (u, v) 写出最大公约数 g 和贝祖系数 s、t。
 * @param dstg 输出 g 的缓冲区（长度至少 gn 个 limb）
 * @param dsts 输出 |s| 的缓冲区（容量至少 vn 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度
 * @param dstt 输出 |t| 的缓冲区（容量至少 un 个 limb；可为 NULL 表示不需要 t）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param gp 内部计算所得 g 数组（长度为 gn 个 limb）
 * @param gn g 的 limb 长度
 * @param sp 较长操作数（若 sw != 0 则为 v，否则为 u）对应的极小系数幅度
 * @param sun sp 的实际 limb 长度
 * @param suneg sp 对应系数的符号（1 表示负，0 表示非负）
 * @param sw 入口是否交换过 (u, v)（1 表示内部已交换为 (v, u)）
 * @param up 内部较大输入 U（sw == 0 时为原 u，sw == 1 时为原 v）
 * @param un up 的 limb 长度
 * @param vp 内部较小输入 V（sw == 0 时为原 v，sw == 1 时为原 u）
 * @param vn vp 的 limb 长度
 * @param nb 临时缓冲区（用于导出另一侧系数，sw == 0 && dstt == NULL 时可为 NULL）
 * @param yt 临时缓冲区（用于存放去偶数因子后的除数）
 * @param qt 临时缓冲区（用于存放精确除法商）
 * @warning sep(dstg,dsts,dstt), sep(sn,tn), sep([sn|tn],[dstg|dsts|dstt|gp|sp|up|vp|nb|yt|qt]),
 *          sep([gp|sp],[dstg|dsts|dstt]), eqsep([dstg|dsts|dstt],[up|vp])
 * @note 当 sw != 0 时，即使 dstt 为 NULL 也必须由 sp 导出原 u 对应的系数写入 dsts。
 */
static void gcdext_store_result_(
    mp_ptr                dstg,
    mp_ptr                dsts,
    mp_ssize_t* restrict    sn,
    mp_ptr                dstt,
    mp_ssize_t* restrict    tn,
    mp_srcptr   restrict    gp,
    mp_size_t               gn,
    mp_srcptr   restrict    sp,
    mp_size_t              sun,
    int                  suneg,
    int                     sw,
    mp_srcptr               up,
    mp_size_t               un,
    mp_srcptr               vp,
    mp_size_t               vn,
    mp_ptr      restrict    nb,
    mp_ptr      restrict    yt,
    mp_ptr      restrict    qt
) {
    if (!sw) {
        if (dstt != NULL) {
            int tneg;
            mp_size_t rn = gcdext_derive_coeff_(dstt, &tneg, gp, gn, sp, sun, suneg, up, un, vp, vn, nb, yt, qt);
            if (rn == 0)
                dstt[0] = 0;
            *tn = (rn != 0 && tneg) ? -(mp_ssize_t)rn : (mp_ssize_t)rn;
        }
        lmmp_copy(dstg, gp, gn);
        lmmp_copy(dsts, sp, sun);
        if (sun == 0)
            dsts[0] = 0;
        *sn = (sun != 0 && suneg) ? -(mp_ssize_t)sun : (mp_ssize_t)sun;
    } else {
        int tneg;
        mp_size_t rn = gcdext_derive_coeff_(dsts, &tneg, gp, gn, sp, sun, suneg, up, un, vp, vn, nb, yt, qt);
        lmmp_copy(dstg, gp, gn);
        if (dstt != NULL) {
            lmmp_copy(dstt, sp, sun);
            if (sun == 0)
                dstt[0] = 0;
            *tn = (sun != 0 && suneg) ? -(mp_ssize_t)sun : (mp_ssize_t)sun;
        }
        if (rn == 0)
            dsts[0] = 0;
        *sn = (rn != 0 && tneg) ? -(mp_ssize_t)rn : (mp_ssize_t)rn;
    }
}

/**
 * @brief 将系数行 r 右乘单 limb Lehmer 矩阵 m，并乘入行列式符号。
 * @param r 系数行结构（原地更新）
 * @param m 单 limb 变换矩阵（元素非负，det 为 1 或 -1）
 * @param tmp 临时缓冲区（容量至少 max(r->xn, r->yn) + 2 个 limb）
 * @warning r!=NULL, m!=NULL, sep(r,m,tmp)
 * @note 先将第二列结果写入 tmp，再原地更新第一列 r->x，最后拷贝到 r->y。
 */
static void gcdext_row_mul_lehmer_(
    gcdext_row_t*               restrict   r,
    const lmmp_lehmer_matrix_t* restrict   m,
    mp_ptr                      restrict tmp
) {
    mp_size_t n = lmmp_lehmer_dot_(tmp, r->x, r->xn, m->m01, r->y, r->yn, m->m11);
    r->xn = lmmp_lehmer_dot_(r->x, r->x, r->xn, m->m00, r->y, r->yn, m->m10);
    lmmp_copy(r->y, tmp, n);
    r->yn = n;
    r->det *= m->det;
}

/**
 * @brief 执行一次完整欧几里得除法步，将 (a, b) 更新为 (b, a mod b) 并同步更新系数行。
 * @param pair 工作数对（满足 pair->a >= pair->b > 0，原地交换指针并写回余数）
 * @param r 系数行结构（原地更新为 (q*x + y, x) 且 det 取反）
 * @param sc 临时工作空间（容量至少 pair->an 个 limb）
 * @warning pair!=NULL, r!=NULL, pair->an >= pair->bn > 0, sep(pair,r)
 * @note 若 an == bn 且商为 1，直接用一次减法避免通用除法开销。
 */
static void gcdext_div_step_(lmmp_gcd_pair_t* restrict pair, gcdext_row_t* restrict r, lmmp_hgcd_scratch_t sc) {
    mp_ptr a = pair->a, b = pair->b;
    mp_size_t an = pair->an, bn = pair->bn;
    mp_ptr q = lmmp_hgcd_salloc_(&sc, an - bn + 1);
    lmmp_debug_assert(sc.cap >= an);
    mp_size_t qn;
    if (an == bn && (a[an - 1] >> 1) <= b[bn - 1] && lmmp_sub_n_(sc.base, a, b, an) == 0 &&
        lmmp_cmp_(sc.base, b, bn) < 0) {
        lmmp_copy(a, sc.base, bn);
        q[0] = 1;
        qn = 1;
    } else {
        lmmp_div_(q, a, a, an, b, bn);
        qn = an - bn + 1 - (q[an - bn] == 0);
    }
    if (qn == 1 || !r->xn) {
        gcdext_row_apply_quotient_(r, q[0]);
    } else {
        mp_size_t pn = qn + r->xn;
        mp_ptr product = lmmp_hgcd_salloc_(&sc, LMMP_MAX(pn, r->yn) + 1);
        lmmp_gcd_mul_(product, q, qn, r->x, r->xn);
        if (r->yn) {
            if (pn < r->yn) {
                lmmp_zero(product + pn, r->yn - pn);
                pn = r->yn;
            }
            mp_limb_t cy = lmmp_add_(product, product, pn, r->y, r->yn);
            if (cy)
                product[pn++] = cy;
        }
        r->yn = lmmp_gcd_norm_(product, pn);
        lmmp_copy(r->y, product, r->yn);
        LMMP_SWAP(r->x, r->y, mp_ptr);
        LMMP_SWAP(r->xn, r->yn, mp_size_t);
    }
    r->det = -r->det;
    pair->a = b;
    pair->an = bn;
    pair->b = a;
    pair->bn = lmmp_gcd_norm_(a, bn);
}

/**
 * @brief 用 127 bit Lehmer 窗口与除法步将数对归约至 (g, 0)，同步更新系数行与行列式符号。
 * @param pair 工作数对（出口时 pair->a 为 gcd，pair->bn 为 0）
 * @param row 系数行结构（保持 V = x*a + y*b 及 det）
 * @param sc 临时工作空间
 * @warning pair!=NULL, row!=NULL, pair->an >= pair->bn, sc.cap 足以容纳候选对与行乘积
 * @note 当第二分量降至单 limb 时，调用 lmmp_gcdext_11_ 一次性收尾。
 */
static void gcdext_lehmer_reduce_(
    lmmp_gcd_pair_t*    restrict pair,
    gcdext_row_t*       restrict  row,
    lmmp_hgcd_scratch_t            sc
) {
    mp_size_t cap = pair->an;
    mp_ptr a = lmmp_hgcd_salloc_(&sc, cap);
    mp_ptr b = lmmp_hgcd_salloc_(&sc, cap);
    lmmp_gcd_pair_t next = {a, b, 0, 0};
    lmmp_debug_assert(sc.cap >= LMMP_MAX(row->xn, row->yn) + 2);
    while (pair->bn && pair->an > 1) {
        lmmp_lehmer_matrix_t m;
        if (pair->bn > 1 && lmmp_lehmer_try_(&m, &next, pair->a, pair->b, pair->an, 0, NULL)) {
            gcdext_row_mul_lehmer_(row, &m, sc.base);
            LMMP_SWAP(*pair, next, lmmp_gcd_pair_t);
        } else {
            gcdext_div_step_(pair, row, sc);
        }
    }
    if (!pair->bn)
        return;
    /* s*a+t*b=g，末次矩阵两列分别为 (a/g,b/g) 与 (|t|,|s|)。
       s 为 0 时 b 整除 a，取 F(a/b)，行列式为 -1。 */
    mp_slimb_t s, t;
    mp_limb_t x = pair->a[0], y = pair->b[0];
    mp_limb_t g = lmmp_gcdext_11_(x, y, &s, &t);
    lmmp_lehmer_matrix_t last = {x / g, t < 0 ? -t : t, y / g, s < 0 ? -s : s, s > 0 ? 1 : -1};
    gcdext_row_mul_lehmer_(row, &last, sc.base);
    pair->a[0] = g;
    pair->bn = 0;
}

/**
 * @brief 对数对高位重复执行 HGCD 归约并更新系数行；高位修补失败时改用完整除法步。
 * @param pair 工作数对（原地更新）
 * @param row 系数行结构（原地更新）
 * @param work 临时工作空间
 * @warning pair!=NULL, row!=NULL, pair->an >= pair->bn
 * @note 首轮切分低位 p = n/2，后续轮次切分 p = n/3，直至 pair->an <= HGCD_RECURSE_THRESHOLD 或 pair->bn == 0。
 */
static void gcdext_hgcd_reduce_(
    lmmp_gcd_pair_t*    restrict pair,
    gcdext_row_t*       restrict  row,
    lmmp_hgcd_scratch_t          work
) {
    bool first = true;
    while (pair->an > HGCD_RECURSE_THRESHOLD && pair->bn) {
        mp_size_t n = pair->an, p = first ? n / 2 : n / 3;
        if (pair->bn <= p) {
            gcdext_div_step_(pair, row, work);
            continue;
        }
        lmmp_hgcd_scratch_t sc = work;
        lmmp_hgcd_matrix_t M;
        mp_size_t cap = n - p + 2;
        lmmp_gcd_matrix_init_buf_(&M, lmmp_hgcd_salloc_(&sc, 4 * cap), cap);
        int det;
        mp_size_t rn = lmmp_hgcd_split_(&M, &det, pair->a, pair->b, n, p, sc, NULL);
        if (!rn) {
            gcdext_div_step_(pair, row, work);
            continue;
        }
        gcdext_row_mul_(row, &M, det, sc);
        pair->an = rn;
        pair->bn = lmmp_gcd_norm_(pair->b, rn);
        first = false;
    }
}

/**
 * @brief 扩展欧几里得核心实现：求 g = gcd([up,un], [vp,vn]) 及极小贝祖系数。
 * @param dstg 输出 g 的缓冲区（容量至少 min(un,vn) 个 limb）
 * @param dsts 输出 |s| 的缓冲区（容量至少 vn 个 limb；s == 0 时写入 0）
 * @param sn 输出 s 的带符号 limb 长度
 * @param dstt 输出 |t| 的缓冲区（容量至少 un 个 limb；可为 NULL）
 * @param tn 输出 t 的带符号 limb 长度（dstt == NULL 时忽略，可为 NULL）
 * @param up 第一个无符号整数指针（长度为 un 个 limb）
 * @param un up 的 limb 长度
 * @param vp 第二个无符号整数指针（长度为 vn 个 limb）
 * @param vn vp 的 limb 长度
 * @param high 为 true 时先走 HGCD 分治归约，再由 Lehmer 收尾
 * @warning up!=NULL, vp!=NULL, dstg!=NULL, dsts!=NULL, sn!=NULL, (dstt==NULL || tn!=NULL),
 *          un>0, vn>0, up[un-1]!=0, vp[vn-1]!=0,
 *          sep(dstg,dsts,dstt), sep(sn,tn), sep([sn|tn],[dstg|dsts|dstt|up|vp]),
 *          eqsep([dstg|dsts|dstt],[up|vp])
 * @return g 的实际 limb 长度（去除高位零后的长度，至少为 1）
 * @note 内部按值序归一化为 U >= V 并维护 V = x*a + y*b，出口时按原参数顺序写出极小系数。
 */
static mp_size_t gcdext_reduce_(
    mp_ptr               dstg,
    mp_ptr               dsts,
    mp_ssize_t* restrict   sn,
    mp_ptr               dstt,
    mp_ssize_t* restrict   tn,
    mp_srcptr              up,
    mp_size_t              un,
    mp_srcptr              vp,
    mp_size_t              vn,
    bool                 high
) {
    lmmp_param_assert(un > 0 && vn > 0);
    lmmp_param_assert(up != NULL && vp != NULL && dstg != NULL && dsts != NULL && sn != NULL);
    lmmp_param_assert(up[un - 1] != 0 && vp[vn - 1] != 0);

    int sw = 0;
    if (un < vn) {
        LMMP_SWAP(up, vp, mp_srcptr);
        LMMP_SWAP(un, vn, mp_size_t);
        sw = 1;
    } else if (un == vn) {
        int c = lmmp_cmp_(up, vp, un);
        if (c == 0) {
            lmmp_copy(dstg, up, un);
            dsts[0] = 0;
            *sn = 0;
            if (dstt != NULL) {
                dstt[0] = 1;
                *tn = 1;
            }
            return un;
        }
        if (c < 0) {
            LMMP_SWAP(up, vp, mp_srcptr);
            sw = 1;
        }
    }

    /* 数对与行各两段，容量按较小输入 V 计算。长输入 U 只参与首次
       取余和最终系数导出。三个阶段共用剩余空间，最后一对须先移出。 */
    mp_size_t cap = vn + 2;
    /* Lehmer 需要候选对、商和行乘积。HGCD 另需四个矩阵元素及
       两份高位，子递归与修补串行，后者含候选对与最多 6*(vn+1) 梅森暂存。 */
    mp_size_t size = 5 * cap;
    if (high && vn > HGCD_RECURSE_THRESHOLD) {
        mp_size_t hn = vn - vn / 3 + 2;
        size = 6 * hn + LMMP_MAX(lmmp_hgcd_scratch_size_(hn), 10 * cap + 512);
    }
    if (sw || dstt)
        size = LMMP_MAX(size, 2 * (un + vn) + 8);
    TEMP_DECL;
    mp_ptr buf = TALLOC_TYPE(4 * cap + size, mp_limb_t);
    lmmp_hgcd_scratch_t sc = {buf, 4 * cap + size};
    mp_ptr a = lmmp_hgcd_salloc_(&sc, cap);
    mp_ptr b = lmmp_hgcd_salloc_(&sc, cap);
    mp_ptr x = lmmp_hgcd_salloc_(&sc, cap);
    mp_ptr y = lmmp_hgcd_salloc_(&sc, cap);
    lmmp_gcd_pair_t pair = {a, b, vn, vn};
    gcdext_row_t row = {x, y, 0, 1, 1};
    if (un > vn) {
        /* (U,V) = F(q)*(V,U mod V)，第二行与 q 无关。 */
        lmmp_copy(a, vp, vn);
        lmmp_div_(NULL, b, up, un, vp, vn);
        pair.bn = lmmp_gcd_norm_(b, vn);
        row.xn = 1;
        row.yn = 0;
        row.det = -1;
        x[0] = 1;
    } else {
        lmmp_copy(a, up, un);
        lmmp_copy(b, vp, vn);
        y[0] = 1;
    }
    if (high) {
        gcdext_hgcd_reduce_(&pair, &row, sc);
        /* 系数行长于尾段时，用一次行乘替代逐窗口对长行的更新。 */
        if (pair.bn && pair.an > 1 && LMMP_MAX(row.xn, row.yn) > pair.an) {
            lmmp_hgcd_scratch_t tmp = sc;
            lmmp_hgcd_matrix_t M;
            mp_size_t len = pair.an + 2;
            lmmp_gcd_matrix_init_buf_(&M, lmmp_hgcd_salloc_(&tmp, 4 * len), len);
            int det;
            lmmp_hgcd_tail_(&M, &det, &pair, tmp);
            gcdext_row_mul_(&row, &M, det, tmp);
        }
    }
    gcdext_lehmer_reduce_(&pair, &row, sc);
    mp_size_t gn = pair.an;
    if (pair.a != a)
        lmmp_copy(a, pair.a, gn);
    int neg;
    mp_size_t len = gcdext_min_coeff_(b, &neg, row.x, row.xn, row.y, row.yn, row.det, sc.base);
    mp_ptr product = NULL, odd = NULL, quotient = NULL;
    if (sw || dstt) {
        product = lmmp_hgcd_salloc_(&sc, un + vn + 2);
        odd = lmmp_hgcd_salloc_(&sc, vn + 2);
        quotient = lmmp_hgcd_salloc_(&sc, un + 2);
    }
    gcdext_store_result_(dstg, dsts, sn, dstt, tn, a, gn, b, len, neg, sw, up, un, vp, vn, product, odd, quotient);
    TEMP_FREE;
    return gn;
}

mp_size_t lmmp_gcdext_lehmer_(
    mp_ptr               dstg,
    mp_ptr               dsts,
    mp_ssize_t* restrict   sn,
    mp_ptr               dstt,
    mp_ssize_t* restrict   tn,
    mp_srcptr              up,
    mp_size_t              un,
    mp_srcptr              vp,
    mp_size_t              vn
) {
    return gcdext_reduce_(dstg, dsts, sn, dstt, tn, up, un, vp, vn, false);
}

mp_size_t lmmp_gcdext_hgcd_(
    mp_ptr               dstg,
    mp_ptr               dsts,
    mp_ssize_t* restrict   sn,
    mp_ptr               dstt,
    mp_ssize_t* restrict   tn,
    mp_srcptr              up,
    mp_size_t              un,
    mp_srcptr              vp,
    mp_size_t              vn
) {
    return gcdext_reduce_(dstg, dsts, sn, dstt, tn, up, un, vp, vn, true);
}

mp_size_t lmmp_gcdext_(
    mp_ptr               dstg,
    mp_ptr               dsts,
    mp_ssize_t* restrict   sn,
    mp_ptr               dstt,
    mp_ssize_t* restrict   tn,
    mp_srcptr              up,
    mp_size_t              un,
    mp_srcptr              vp,
    mp_size_t              vn
) {
    lmmp_param_assert(un > 0 && vn > 0);
    lmmp_param_assert(up != NULL && vp != NULL && dstg != NULL && dsts != NULL && sn != NULL);
    lmmp_param_assert(up[un - 1] != 0 && vp[vn - 1] != 0);

    if (vn == 1)
        return lmmp_gcdext_1_(dstg, dsts, sn, dstt, tn, up, un, vp[0]);
    if (vn == 2 && un > 2)
        return lmmp_gcdext_2_(dstg, dsts, sn, dstt, tn, up, un, vp);
    if (vn >= GCDEXT_HGCD_THRESHOLD && un >= GCDEXT_HGCD_THRESHOLD)
        return lmmp_gcdext_hgcd_(dstg, dsts, sn, dstt, tn, up, un, vp, vn);
    return lmmp_gcdext_lehmer_(dstg, dsts, sn, dstt, tn, up, un, vp, vn);
}
