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
#include "impl/longlong.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "numth/gcd.h"
#include "numth/mat22_mul.h"

LMMP_VECT_CONSERVATIVE

mp_size_t lmmp_hgcd_scratch_size_(mp_size_t n) {
    /*
       子问题长度至多为 2*n/3+2。跨层保留的只有两个高位副本和四个矩阵元素。
       同层的递归、修补和矩阵乘法依次复用剩余空间，取各阶段峰值的最大值。
       15*n+512 覆盖合并和模长取整，8*n+64 覆盖单步除法及矩阵更新。
    */
    mp_size_t acc = 0;
    mp_size_t best = 8 * n + 64;
    while (n > HGCD_RECURSE_THRESHOLD) {
        mp_size_t hn = 2 * n / 3 + 2;
        mp_size_t level = acc + 15 * n + 512;
        if (level > best) {
            best = level;
        }
        acc += 6 * hn + 16;
        mp_size_t steps = acc + 8 * n + 64;
        if (steps > best) {
            best = steps;
        }
        n = hn;
    }
    mp_size_t tail = acc + 8 * n + 64;
    if (tail > best) {
        best = tail;
    }
    return best;
}

/**
 * @brief 将单 limb 变换矩阵 U 右乘到 M 上，原地更新 M = M * U。
 * @param M 待更新的变换矩阵
 * @param sc 临时工作空间（容量至少 maxlen(M) + 2 个 limb）
 * @param u00 U 的 (0,0) 元素
 * @param u01 U 的 (0,1) 元素
 * @param u10 U 的 (1,0) 元素
 * @param u11 U 的 (1,1) 元素
 * @warning M!=NULL, maxlen(M) + 2 <= M->alloc
 */
static void hgcd_matrix_mul_lehmer_(
    lmmp_hgcd_matrix_t*   M,
    lmmp_hgcd_scratch_t  sc,
    mp_limb_t           u00,
    mp_limb_t           u01,
    mp_limb_t           u10,
    mp_limb_t           u11
) {
    mp_size_t mx = lmmp_gcd_matrix_maxlen_(M);
    lmmp_debug_assert(mx + 2 <= M->alloc);
    mp_ptr t = lmmp_hgcd_salloc_(&sc, mx + 2);

    for (int row = 0; row < 2; ++row) {
        mp_ptr x = M->m[row][0], y = M->m[row][1];
        mp_size_t xn = M->n[row][0], yn = M->n[row][1];
        mp_size_t tn = lmmp_lehmer_dot_(t, x, xn, u01, y, yn, u11);
        M->n[row][0] = lmmp_lehmer_dot_(x, x, xn, u00, y, yn, u10);
        lmmp_copy(y, t, tn);
        M->n[row][1] = tn;
    }
}

/**
 * @brief 用欧几里得商 [q,qn] 更新变换矩阵 M 的列与行列式符号。
 * @param M 待更新的变换矩阵
 * @param sc 临时工作空间（容量至少 qn + maxlen(M) + 1 个 limb）
 * @param detsign 行列式符号指针（col == 0 时取反，col == 1 时不变）
 * @param q 商数组（长度为 qn 个 limb）
 * @param qn q 的 limb 长度
 * @param col 0 表示数对变为 (b, a - q*b)；1 表示数对变为 (a - q*b, b)
 * @warning M!=NULL, detsign!=NULL, q!=NULL, qn > 0, (col == 0 || col == 1), sep(q,M)
 * @note 设 M 的两列为 (x, y)：col == 0 时更新为 (q*x + y, x) 并翻转 detsign；
 *       col == 1 时仅将第二列更新为 q*x + y。
 */
static void hgcd_matrix_apply_quotient_(
    lmmp_hgcd_matrix_t* restrict       M,
    lmmp_hgcd_scratch_t               sc,
    int*                restrict detsign,
    mp_srcptr           restrict       q,
    mp_size_t                         qn,
    int                              col
) {
    /*
       设 M 的两列为 x 和 y。若归约后的数对为 (b,a-q*b)，
       新列为 (q*x+y,x)，行列式变号。若数对为 (a-q*b,b)，只更新第二列。
    */
    if (col == 0) {
        *detsign = -*detsign;
    }
    mp_size_t mx = lmmp_gcd_matrix_maxlen_(M);
    mp_ptr t = lmmp_hgcd_salloc_(&sc, qn + mx + 1);

    for (int row = 0; row < 2; ++row) {
        mp_size_t l0 = M->n[row][0];
        mp_size_t l1 = M->n[row][1];
        mp_size_t lt;
        if (l0 == 0) {
            lmmp_copy(t, M->m[row][1], l1);
            lt = l1;
        } else {
            lmmp_gcd_mul_(t, q, qn, M->m[row][0], l0);
            if (l1 == 0) {
                lt = qn + l0 - (t[qn + l0 - 1] == 0);
            } else {
                mp_size_t m = qn + l0;
                if (l1 > m) {
                    lmmp_zero(t + m, l1 - m);
                    m = l1;
                }
                mp_limb_t carry = lmmp_add_(t, t, m, M->m[row][1], l1);
                if (carry != 0) {
                    t[m] = carry;
                }
                lt = m + (carry != 0);

                if (t[lt - 1] == 0 && lt > 1) {
                    --lt;
                }
                if (t[lt - 1] == 0 && lt > 1) {
                    --lt;
                }
            }
        }
        int dst = col == 0 ? 0 : 1;
        if (col == 0) {
            lmmp_copy(M->m[row][1], M->m[row][0], l0);
            M->n[row][1] = l0;
        }
        lmmp_copy(M->m[row][dst], t, lt);
        M->n[row][dst] = lt;
    }
}

/**
 * @brief 原地计算变换矩阵乘积 M = M * M1，各元素单独维护归一化长度。
 * @param M 左乘数兼输出矩阵
 * @param M1 右乘数矩阵
 * @param sc 临时工作空间（M 非单位阵时需 8*(maxlen(M) + maxlen(M1)) + 16 个 limb）
 * @warning M!=NULL, M1!=NULL, sep(M,M1)；M 非单位阵时需 maxlen(M) + maxlen(M1) + 4 <= M->alloc
 * @note 若 M 为单位矩阵，则直接拷贝 M1。
 */
static void hgcd_matrix_mul_(
    lmmp_hgcd_matrix_t*       restrict  M,
    const lmmp_hgcd_matrix_t* restrict M1,
    lmmp_hgcd_scratch_t                sc
) {
    if (M->n[0][0] == 1 && M->m[0][0][0] == 1 && M->n[1][1] == 1 && M->m[1][1][0] == 1 && M->n[0][1] == 0 &&
        M->n[1][0] == 0) {
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                lmmp_copy(M->m[i][j], M1->m[i][j], M1->n[i][j]);
                M->n[i][j] = M1->n[i][j];
            }
        }
        return;
    }

    mp_size_t mx = lmmp_gcd_matrix_maxlen_(M);
    mp_size_t mx1 = lmmp_gcd_matrix_maxlen_(M1);
    lmmp_debug_assert(mx + mx1 + 4 <= M->alloc);
    mp_ptr tp = lmmp_hgcd_salloc_(&sc, 8 * (mx + mx1) + 16);
    lmmp_mat22_mul_((lmmp_mat22_t*)M, (const lmmp_mat22_t*)M, (const lmmp_mat22_t*)M1, tp);
}

/**
 * @brief 用一次 127 bit Lehmer 窗口或一次完整除法归约 (a, b)，保证输出分量不小于 fl 个 limb。
 * @param M 可选变换矩阵（为 NULL 时不累积）
 * @param ap 较大分量输入兼输出数组（长度为 n 个 limb）
 * @param bp 较小分量输入兼输出数组（长度为 n 个 limb，允许高位补零）
 * @param n 公共 limb 长度
 * @param fl 分量长度下限（尾段归约可取 0，此时允许余数为 0）
 * @param sc 临时工作空间
 * @param detsign 行列式符号指针（M 非 NULL 时同步更新）
 * @param jbits 可选 5 bit Jacobi 状态指针
 * @warning n >= 2, n > fl, a >= b > 0, sep(ap,bp)
 * @return 归约后的新公共 limb 长度；无法在保持长度下限 fl 的前提下继续归约时返回 0
 * @note 若完整除法余数短于 fl，则取下界 L = B^(fl-1) 与商 Q = floor((a - L) / b) 做保守步进。
 */
static mp_size_t hgcd_step_(
    lmmp_hgcd_matrix_t* restrict       M,
    mp_ptr              restrict      ap,
    mp_ptr              restrict      bp,
    mp_size_t                          n,
    mp_size_t                         fl,
    lmmp_hgcd_scratch_t               sc,
    int*                restrict detsign,
    unsigned int*       restrict   jbits
) {
    lmmp_hgcd_scratch_t tmp = sc;
    mp_ptr a = lmmp_hgcd_salloc_(&tmp, n);
    mp_ptr b = lmmp_hgcd_salloc_(&tmp, n);
    lmmp_gcd_pair_t next = {a, b, 0, 0};
    lmmp_lehmer_matrix_t U;
    if (lmmp_lehmer_try_(&U, &next, ap, bp, n, fl, jbits)) {
        if (M) {
            hgcd_matrix_mul_lehmer_(M, tmp, U.m00, U.m01, U.m10, U.m11);
            *detsign *= U.det;
        }
        lmmp_copy(ap, next.a, next.an);
        lmmp_copy(bp, next.b, next.an);
        return next.an;
    }

    mp_size_t nb = lmmp_gcd_norm_(bp, n);
    mp_ptr q = lmmp_hgcd_salloc_(&sc, n + 2);
    mp_ptr r = lmmp_hgcd_salloc_(&sc, n + 2);
    lmmp_div_(q, r, ap, n, bp, nb);

    mp_size_t qn = n - nb + 1 - (q[n - nb] == 0);
    mp_size_t rr = lmmp_gcd_norm_(r, nb);

    if (rr >= fl) {
        if (M)
            hgcd_matrix_apply_quotient_(M, sc, detsign, q, qn, 0);
        mp_size_t nn = nb > rr ? nb : rr;
        lmmp_copy(ap, bp, nb);
        lmmp_zero(ap + nb, nn - nb);
        lmmp_copy(bp, r, rr);
        lmmp_zero(bp + rr, nn - rr);
        if (jbits) {
            *jbits = lmmp_jacobi_bits_step_(*jbits, q[0]);
        }
        return nn;
    }

    /*
       完整除法的余数过短。取 L = B^(fl-1)，Q = floor((a-L)/b)，
       则 a-Q*b = L + ((a-L) mod b) >= L。Q 为零时保留原数对。
    */
    mp_ptr t = lmmp_hgcd_salloc_(&sc, n + 1);
    lmmp_copy(t, ap, n);
    lmmp_dec(t + (fl - 1));
    lmmp_div_(q, r, t, n, bp, nb);

    qn = lmmp_gcd_norm_(q, n - nb + 1);
    if (qn == 0) {
        return 0;
    }

    lmmp_zero(r + nb, n + 2 - nb);
    lmmp_inc(r + (fl - 1));
    rr = lmmp_gcd_norm_(r, n + 1);
    lmmp_debug_assert(rr >= fl && rr <= n);
    mp_size_t nn = nb > rr ? nb : rr;
    if (lmmp_cmp_(bp, r, nn) > 0) {
        if (M)
            hgcd_matrix_apply_quotient_(M, sc, detsign, q, qn, 0);
        lmmp_copy(ap, bp, nb);
        lmmp_zero(ap + nb, nn - nb);
        lmmp_copy(bp, r, rr);
        lmmp_zero(bp + rr, nn - rr);
        if (jbits) {
            *jbits = lmmp_jacobi_bits_step_(*jbits, q[0]);
        }
    } else {
        if (M)
            hgcd_matrix_apply_quotient_(M, sc, detsign, q, qn, 1);
        lmmp_copy(ap, r, rr);
        lmmp_zero(ap + rr, nn - rr);
        lmmp_zero(bp + nb, nn - nb);
        if (jbits) {
            *jbits = lmmp_jacobi_bits_sub_(*jbits, q[0]);
        }
    }
    return nn;
}

/**
 * @brief 对高 n-p 个 limb 执行递归 HGCD；精确模式下再将子矩阵应用到低 p 个 limb 完成合并。
 * @param M 输出子变换矩阵（初值须为单位阵，容量至少 n - p + 2 个 limb）
 * @param det 输出 M 的行列式符号，取值 [1|-1]
 * @param ap 完整数对第一分量（长度为 n 个 limb）
 * @param bp 完整数对第二分量（长度为 n 个 limb，允许高位补零）
 * @param n 完整数对公共 limb 长度
 * @param p 切分的低位 limb 数
 * @param sc 临时工作空间
 * @param appr 非零时仅返回有效子矩阵与符号，不修改完整数对
 * @param bits 可选 5 bit Jacobi 状态指针
 * @warning M!=NULL, det!=NULL, sep(ap,bp), 0 < p < n
 * @return 精确模式返回新公共长度，近似模式返回 n，失败或未归约返回 0
 */
static mp_size_t hgcd_reduce_high_(
    lmmp_hgcd_matrix_t* restrict    M,
    int*                restrict  det,
    mp_ptr              restrict   ap,
    mp_ptr              restrict   bp,
    mp_size_t                       n,
    mp_size_t                       p,
    lmmp_hgcd_scratch_t            sc,
    int                          appr,
    unsigned int*       restrict bits
) {
    mp_size_t hn = n - p;
    if (lmmp_zero_q_(bp + p, hn) || lmmp_cmp_(ap + p, bp + p, hn) <= 0)
        return 0;
    /* 修补可能失败。递归只改写高位副本，原数对仍可用于精确除法。 */
    mp_ptr ha = lmmp_hgcd_salloc_(&sc, hn);
    mp_ptr hb = lmmp_hgcd_salloc_(&sc, hn);
    lmmp_copy(ha, ap + p, hn);
    lmmp_copy(hb, bp + p, hn);
    /* 模乘从原数对重构结果，只需子矩阵。普通修补还需要精确的高位数对。 */
    int mod = n >= HGCD_MODMUL_THRESHOLD;
    unsigned int next = bits ? *bits : 0;
    mp_size_t nn = lmmp_hgcd_core_j_(M, ha, hb, hn, sc, det, appr || mod, bits ? &next : NULL);
    if (!nn)
        return 0;
    if (appr) {
        if (bits)
            *bits = next;
        return n;
    }
    mp_ptr a = lmmp_hgcd_salloc_(&sc, n + 1);
    mp_ptr b = lmmp_hgcd_salloc_(&sc, n + 1);
    mp_size_t bn;
    mp_size_t rn = mod ? lmmp_hgcd_apply_mod_(M, *det, a, b, &bn, ap, bp, n, n >= HGCD_MODMUL_CACHE_THRESHOLD, sc)
                       : lmmp_hgcd_adjust_(M, *det, a, b, &bn, ha, hb, nn, ap, bp, n, p, sc);
    if (!rn || rn >= n || bn <= lmmp_gcd_matrix_maxlen_(M))
        return 0;
    if (lmmp_cmp_(a, b, rn) < 0) {
        LMMP_SWAP(a, b, mp_ptr);
        lmmp_gcd_matrix_swap_cols_(M);
        *det = -*det;
        if (bits)
            next = lmmp_jacobi_bits_swap_(next);
    }
    lmmp_copy(ap, a, rn);
    lmmp_copy(bp, b, rn);
    if (bits)
        *bits = next;
    return rn;
}

mp_size_t lmmp_hgcd_split_(
    lmmp_hgcd_matrix_t* restrict     M,
    int*                restrict   det,
    mp_ptr              restrict    ap,
    mp_ptr              restrict    bp,
    mp_size_t                        n,
    mp_size_t                        p,
    lmmp_hgcd_scratch_t             sc,
    unsigned int*       restrict jbits
) {
    return hgcd_reduce_high_(M, det, ap, bp, n, p, sc, 0, jbits);
}

/**
 * @brief 对高 n-p 个 limb 执行归约并将所得子矩阵右乘到 M 上，同时更新 det 与 Jacobi 状态。
 * @param M 可选父层变换矩阵（为 NULL 时不累积矩阵）
 * @param det 父层行列式符号指针
 * @param ap 完整数对第一分量（长度为 n 个 limb）
 * @param bp 完整数对第二分量（长度为 n 个 limb）
 * @param n 完整数对公共 limb 长度
 * @param p 切分的低位 limb 数
 * @param sc 临时工作空间
 * @param appr 非零时按近似模式运行（仅用于第二次递归）
 * @param bits 可选 5 bit Jacobi 状态指针
 * @warning sep(ap,bp), 0 < p < n
 * @return 归约后的公共长度；拒绝本次变换或容量不足时返回 0（M、det、bits 不变）
 */
static mp_size_t hgcd_merge_high_(
    lmmp_hgcd_matrix_t* restrict    M,
    int*                restrict  det,
    mp_ptr              restrict   ap,
    mp_ptr              restrict   bp,
    mp_size_t                       n,
    mp_size_t                       p,
    lmmp_hgcd_scratch_t            sc,
    int                          appr,
    unsigned int*       restrict bits
) {
    lmmp_hgcd_matrix_t child;
    mp_size_t cap = n - p + 2;
    lmmp_gcd_matrix_init_buf_(&child, lmmp_hgcd_salloc_(&sc, 4 * cap), cap);
    /* 近似模式下还须检查矩阵容量，通过后才能更新完整数对的 Jacobi 状态。 */
    unsigned int next = bits ? *bits : 0;
    int sign;
    mp_size_t rn = hgcd_reduce_high_(&child, &sign, ap, bp, n, p, sc, appr, bits ? &next : NULL);
    if (!rn)
        return 0;
    if (M) {
        if (appr && lmmp_gcd_matrix_maxlen_(M) + lmmp_gcd_matrix_maxlen_(&child) + 4 > M->alloc)
            return 0;
        hgcd_matrix_mul_(M, &child, sc);
        *det *= sign;
    }
    if (bits)
        *bits = next;
    return rn;
}

mp_size_t lmmp_hgcd_core_j_(
    lmmp_hgcd_matrix_t* restrict       M,
    mp_ptr              restrict      ap,
    mp_ptr              restrict      bp,
    mp_size_t                          n,
    lmmp_hgcd_scratch_t               sc,
    int*                restrict detsign,
    int                             appr,
    unsigned int*       restrict   jbits
) {
    *detsign = 1;
    if (n < 3) {
        return 0;
    }
    lmmp_debug_assert(!M || M->alloc >= n + 2);

    mp_size_t s = n / 2 + 1;
    mp_size_t fl = s + 1;
    if (fl > n - 1) {
        fl = n - 1;
    }
    /* 递归矩阵只作用于高位。下限 fl 为合并低位时的乘减保留足够的高位。 */
    int success = 0;
    mp_size_t n0 = n;

    if (n0 > HGCD_RECURSE_THRESHOLD) {
        mp_size_t rn = hgcd_merge_high_(M, detsign, ap, bp, n, n / 2, sc, 0, jbits);
        if (rn) {
            n = rn;
            success = 1;
        }

        mp_size_t n2 = (3 * n0) / 4 + 1;
        while (n > n2) {
            mp_size_t nn = hgcd_step_(M, ap, bp, n, fl, sc, detsign, jbits);
            if (nn == 0) {
                return success ? n : 0;
            }
            n = nn;
            success = 1;
        }

        if (n > fl + 2) {
            /* 第二次归约取高 n-p2 个 limb，使 p2 + floor((n-p2)/2) = fl。 */
            mp_size_t p2 = 2 * fl - n + 1;
            rn = hgcd_merge_high_(M, detsign, ap, bp, n, p2, sc, appr, jbits);
            if (rn) {
                if (appr)
                    return n;
                n = rn;
                success = 1;
            }
        }
    }

    while (n > fl) {
        mp_size_t nn = hgcd_step_(M, ap, bp, n, fl, sc, detsign, jbits);
        if (nn == 0) {
            return success ? n : 0;
        }
        n = nn;
        success = 1;
    }
    return success ? n : 0;
}

mp_size_t lmmp_hgcd_core_(
    lmmp_hgcd_matrix_t* restrict       M,
    mp_ptr              restrict      ap,
    mp_ptr              restrict      bp,
    mp_size_t                          n,
    lmmp_hgcd_scratch_t               sc,
    int*                restrict detsign,
    int                             appr
) {
    return lmmp_hgcd_core_j_(M, ap, bp, n, sc, detsign, appr, NULL);
}

void lmmp_hgcd_matrix_init_(lmmp_hgcd_matrix_t* M, mp_size_t alloc) {
    lmmp_param_assert(M != NULL);
    lmmp_param_assert(alloc > 0);
    if (alloc > SIZE_MAX / (4 * sizeof(mp_limb_t)))
        lmmp_abort(LMMP_ERROR_MEMORY_ALLOC_FAILURE, "Matrix allocation size is too large", __func__, __LINE__);
    mp_ptr buf = lmmp_alloc(4 * (size_t)alloc * sizeof(mp_limb_t));
    lmmp_gcd_matrix_init_buf_(M, buf, alloc);
}

void lmmp_hgcd_matrix_free_(lmmp_hgcd_matrix_t* M) {
    lmmp_param_assert(M != NULL);
    lmmp_free(M->m[0][0]);
    M->m[0][0] = NULL;
    M->m[0][1] = NULL;
    M->m[1][0] = NULL;
    M->m[1][1] = NULL;
    M->n[0][0] = M->n[0][1] = M->n[1][0] = M->n[1][1] = 0;
    M->alloc = 0;
}

mp_size_t lmmp_hgcd_(lmmp_hgcd_matrix_t* M, mp_ptr ap, mp_ptr bp, mp_size_t n) {
    lmmp_param_assert(M != NULL && ap != NULL && bp != NULL);
    lmmp_param_assert(n > 0);
    lmmp_debug_assert(M->alloc >= n + 2);
    lmmp_param_assert(ap[n - 1] != 0);
    if (lmmp_cmp_(ap, bp, n) <= 0) {
        return 0;
    }

    mp_size_t scsz = lmmp_hgcd_scratch_size_(n);
    TEMP_DECL;
    mp_ptr scbuf = TALLOC_TYPE(scsz, mp_limb_t);
    lmmp_hgcd_scratch_t sc = {scbuf, scsz};
    int dtop = 1;
    mp_size_t rn = lmmp_hgcd_core_(M, ap, bp, n, sc, &dtop, 0);
    TEMP_FREE;
    return rn;
}

void lmmp_hgcd_tail_(
    lmmp_hgcd_matrix_t* restrict    M,
    int*                restrict  det,
    lmmp_gcd_pair_t*    restrict pair,
    lmmp_hgcd_scratch_t            sc
) {
    *det = 1;
    while (pair->an > 1 && pair->bn) {
        pair->an = hgcd_step_(M, pair->a, pair->b, pair->an, 0, sc, det, NULL);
        pair->bn = lmmp_gcd_norm_(pair->b, pair->an);
    }
}

void lmmp_hgcd_reduce_(
    lmmp_gcd_pair_t*    restrict      pair,
    mp_size_t                    threshold,
    unsigned int*       restrict     jbits,
    lmmp_hgcd_scratch_t                 sc
) {
    mp_size_t n = pair->an;
    lmmp_zero(pair->b + pair->bn, n - pair->bn);
    do {
        int det;
        mp_size_t nn = lmmp_hgcd_core_j_(NULL, pair->a, pair->b, n, sc, &det, 0, jbits);
        if (!nn || nn >= n)
            break;
        n = nn;
        if (jbits)
            lmmp_jacobi_bits_check_(*jbits, pair->a[0], pair->b[0]);
        if (lmmp_zero_q_(pair->b, n))
            break;
    } while (n >= threshold && n > HGCD_RECURSE_THRESHOLD);
    pair->an = lmmp_gcd_norm_(pair->a, n);
    pair->bn = lmmp_gcd_norm_(pair->b, n);
}
