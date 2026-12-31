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


/**
 * @brief 判断 [p,n] 是否全为 LIMB_MAX。
 * @param p 待检查缓冲区指针
 * @param n 缓冲区 limb 长度
 * @return 全为 1 返回 1，否则返回 0
 */
static int partial_all_ones(mp_srcptr p, mp_size_t n) {
    for (mp_size_t i = 0; i < n; ++i)
        if (p[i] != ~(mp_limb_t)0)
            return 0;
    return 1;
}

/**
 * @brief 将 [src,n] 按模 B^m - 1 折叠一次写入 [dst,m]。
 * @param dst 输出缓冲区，长度至少为 m
 * @param src 输入缓冲区，长度为 n
 * @param n 输入 limb 长度
 * @param m 目标模长（limb）
 * @warning m < n < 2*m，允许以全 1 表示零余数
 */
static void partial_fold_once(mp_ptr dst, mp_srcptr src, mp_size_t n, mp_size_t m) {
    if (lmmp_add_(dst, src, m, src + m, n - m))
        lmmp_add_1_(dst, dst, m, 1);
}

void lmmp_mul_n_plan_(
    mp_ptr               dst,
    mp_srcptr           numa,
    mp_srcptr           numb,
    mp_size_t              n,
    mp_size_t        repeats,
    lmmp_mul_plan_t*    plan
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL && n > 0);
    if (plan != NULL && (*plan != NULL || lmmp_should_cache_mul_n_(n, repeats))) {
        if (*plan == NULL)
            *plan = lmmp_mul_n_plan_create_(numb, n, repeats);
        lmmp_mul_n_plan_exec_(dst, numa, *plan);
    } else {
        lmmp_mul_n_(dst, numa, numb, n);
    }
}

void lmmp_mullo_n_plan_(
    mp_ptr               dst,
    mp_srcptr           numa,
    mp_srcptr           numb,
    mp_size_t              n,
    mp_ptr           scratch,
    mp_size_t        repeats,
    lmmp_mul_plan_t*    plan
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL && n > 0);
    int sqr = numa == numb;
    if (!sqr && plan != NULL && (*plan != NULL || lmmp_should_cache_mullo_(n, repeats))) {
        if (*plan == NULL)
            *plan = lmmp_mullo_plan_create_(numb, n, repeats);
        lmmp_mullo_plan_exec_(dst, numa, *plan);
    } else if (n >= (sqr ? SQRLO_DC_THRESHOLD : MULLO_DC_THRESHOLD)) {
        lmmp_mullo_large_(dst, numa, numb, n);
    } else if (!scratch) {
        lmmp_mullo_(dst, numa, numb, n);
    } else if (sqr) {
        lmmp_sqrlo_dc_(dst, numa, scratch, n);
    } else {
        lmmp_mullo_dc_(dst, numa, numb, scratch, n);
    }
}

void lmmp_sqr_hi_known_lo_(mp_ptr dst, mp_srcptr numa, mp_size_t n, mp_srcptr lo, mp_ptr tp) {
    lmmp_param_assert(dst != NULL && numa != NULL && lo != NULL && tp != NULL && n > 0);

    mp_size_t s = n < SQR_MERSENNE_DC_THRESHOLD ? 0 : lmmp_mersenne_size_(n, 1);
    if (s == 0 || s < SQR_MERSENNE_DC_THRESHOLD || s >= 2 * n) {
        lmmp_sqr_(tp, numa, n);
        lmmp_copy(dst, tp + n, n);
        return;
    }

    /*
        A^2 = L + B^n H，0 <= H <= B^n - 2。模 B^s - 1 减去 L 后，
        借位对应多加了 B^s，须再减 1。将差循环右移 n limb 即得 H。
        H 严格小于模数，全 1 只能表示零。
    */
    mp_ptr w = s == n ? dst : tp;
    lmmp_sqr_mersenne_(w, s, numa, n);
    if (lmmp_sub_(w, w, s, lo, n))
        (void)lmmp_sub_1_(w, w, s, 1);
    if (partial_all_ones(w, s)) {
        lmmp_zero(dst, n);
    } else if (s > n) {
        lmmp_copy(dst, w + n, s - n);
        lmmp_copy(dst + (s - n), w, 2 * n - s);
    }
}

/**
 * @brief 计算完整乘积 [fixed,na] * [var,nb] 并提取高 na 个 limb（负低段模式按需加一）。
 * @param dst 输出缓冲区，长度至少为 na
 * @param fixed 较长操作数指针，长度为 na
 * @param na fixed 与输出 limb 长度
 * @param var 较短操作数指针，长度为 nb
 * @param nb var 与已知低段 limb 长度
 * @param lo 已知低段指针（LMMP_KNOWN_LO_ONE 时可为 NULL）
 * @param mode 已知低段约束形式
 */
static void mul_hi_full(
    mp_ptr                 dst,
    mp_srcptr            fixed,
    mp_size_t               na,
    mp_srcptr              var,
    mp_size_t               nb,
    mp_srcptr               lo,
    lmmp_known_lo_mode_t  mode
) {
    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(na + nb, mp_limb_t);
    lmmp_mul_(tp, fixed, na, var, nb);
    if (mode == LMMP_KNOWN_LO_NEG) {
        mp_limb_t cy = !lmmp_zero_q_(lo, nb);
        (void)lmmp_add_1_(dst, tp + nb, na, cy);
    } else {
        lmmp_copy(dst, tp + nb, na);
    }
    TEMP_FREE;
}

/**
 * @brief 精确低段模式下，由模 B^m - 1 的旋转乘积 [w,m] 与已知低段 [lo,nb] 恢复高 na 个 limb。
 * @param dst 输出缓冲区，长度至少为 na
 * @param w 输入输出旋转乘积缓冲区，长度为 m
 * @param v 临时对齐缓冲区，长度至少为 m
 * @param lo 已知低段指针，长度为 nb
 * @param na 输出高段 limb 长度
 * @param nb 已知低段 limb 长度
 * @param m 梅森模长（limb），满足 na + 1 <= m
 */
static void mul_hi_recover_exact(
    mp_ptr     dst,
    mp_ptr       w,
    mp_ptr       v,
    mp_srcptr   lo,
    mp_size_t   na,
    mp_size_t   nb,
    mp_size_t    m
) {
    lmmp_zero(v, m - nb);
    lmmp_copy(v + m - nb, lo, nb);
    if (lmmp_sub_n_(w, w, v, m))
        lmmp_sub_1_(w, w, m, 1);
    if (partial_all_ones(w, m))
        lmmp_zero(w, m);
    lmmp_copy(dst, w, na);
}

/**
 * @brief 低 nb limb 恒为 1 时，由模 B^m - 1 的乘积 [v,m] 恢复高 na 个 limb。
 * @param dst 输出缓冲区，长度至少为 na
 * @param v 输入输出乘积缓冲区，长度为 m
 * @param na 输出高段 limb 长度
 * @param nb 已知低段 limb 长度
 * @param m 梅森模长（limb），满足 na + 1 <= m
 */
static void mul_hi_recover_one(mp_ptr dst, mp_ptr v, mp_size_t na, mp_size_t nb, mp_size_t m) {
    mp_size_t fn = m - nb;
    (void)lmmp_sub_1_(v, v, nb, 1);
    if (fn < na) {
        lmmp_copy(dst, v + nb, fn);
        lmmp_copy(dst + fn, v, na - fn);
    } else {
        lmmp_copy(dst, v + nb, na);
    }
}

/**
 * @brief 低段满足 (P + lo) mod B^nb == 0 时，由模 B^m - 1 的乘积 [v,m] 恢复高 na 个 limb。
 * @param dst 输出缓冲区，长度至少为 na
 * @param v 输入输出乘积缓冲区，长度为 m
 * @param lo 低段补项指针，长度为 nb
 * @param na 输出高段 limb 长度
 * @param nb 低段 limb 长度
 * @param m 梅森模长（limb），满足 na <= m
 */
static void mul_hi_recover_neg(
    mp_ptr     dst,
    mp_ptr       v,
    mp_srcptr   lo,
    mp_size_t   na,
    mp_size_t   nb,
    mp_size_t    m
) {
    mp_size_t fn = m - nb;
    mp_size_t sn = na - fn;
    mp_limb_t cy = lmmp_add_(v, v, m, lo, nb);
    if (cy)
        lmmp_inc(v);
    if (fn < na) {
        lmmp_copy(dst, v + nb, fn);
        lmmp_copy(dst + fn, v, sn);
    } else {
        lmmp_copy(dst, v + nb, na);
    }
}

/**
 * @brief 使用短梅森模长 B^m - 1（m < na）与顶片下界唯一恢复卷绕次数并输出高 na 个 limb。
 * @param dst 输出缓冲区，长度至少为 na
 * @param fixed 较长操作数指针，长度为 na
 * @param na fixed 与输出 limb 长度
 * @param var 较短操作数指针，长度为 nb
 * @param nb var 与已知低段 limb 长度
 * @param lo 已知低段指针，长度为 nb
 * @param m 短梅森模长（limb），满足 m < na 且 3*(na - m) + 3 <= na
 */
static void mul_hi_short_exact(
    mp_ptr      dst,
    mp_srcptr fixed,
    mp_size_t    na,
    mp_srcptr   var,
    mp_size_t    nb,
    mp_srcptr    lo,
    mp_size_t     m
) {
    mp_size_t g = na - m;
    mp_size_t s = LMMP_MIN(nb, g + 1);
    mp_size_t shift = m - 1 - s;
    mp_size_t rot = nb < m ? nb : nb - m;

    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(3 * m, mp_limb_t);
    mp_ptr dpad = work + 2 * m;
    mp_ptr z = work + m;

    partial_fold_once(work, fixed, na, m);
    lmmp_copy(dpad, work + rot, m - rot);
    lmmp_copy(dpad + m - rot, work, rot);

    if (nb <= m) {
        lmmp_mul_mersenne_(z, m, dpad, m, var, nb);
        lmmp_zero(work, m - nb);
        lmmp_copy(work + m - nb, lo, nb);
    } else {
        partial_fold_once(work, var, nb, m);
        lmmp_mul_mersenne_(z, m, dpad, m, work, m);
        mp_size_t tail = nb - m;
        lmmp_copy(work, lo + tail, m - tail);
        if (lmmp_add_n_(work + m - tail, lo, lo + m, tail))
            lmmp_add_1_(work, work, m, 1);
    }

    if (lmmp_sub_n_(z, z, work, m))
        lmmp_sub_1_(z, z, m, 1);

    /* 截低位得整数下界 A，满足 0 <= H - A < 2*B^(m-1) < B^m - 1，唯一恢复卷绕次数 */
    lmmp_mul_(work, fixed + m - 1, g + 1, var + nb - s, s);
    mp_srcptr a1 = work + s + 1;
    int cmp = lmmp_cmp_(z + shift, work, s + 1);
    mp_limb_t up = cmp < 0 || (cmp == 0 && lmmp_zero_q_(z + g, shift - g) && lmmp_cmp_(z, a1, g) < 0);

    mp_limb_t borrow = lmmp_sub_nc_(z, z, a1, g, up);
    if (borrow)
        borrow = lmmp_sub_1_(z + g, z + g, m - g, borrow);
    lmmp_copy(dst, z, m);
    lmmp_copy(dst + m, a1, g);
    if (up > borrow)
        lmmp_add_1_(dst + m, dst + m, g, 1);
    else if (borrow > up)
        lmmp_sub_1_(dst + m, dst + m, g, 1);
    TEMP_FREE;
}

void lmmp_mul_hi_known_lo_(
    mp_ptr                   dst,
    mp_srcptr              fixed,
    mp_size_t                 na,
    mp_srcptr                var,
    mp_size_t                 nb,
    mp_srcptr                 lo,
    lmmp_known_lo_mode_t    mode,
    mp_size_t            repeats,
    lmmp_mul_plan_t*        plan
) {
    lmmp_param_assert(dst != NULL && fixed != NULL && var != NULL);
    lmmp_param_assert(nb > 0 && na >= nb);
    lmmp_param_assert(mode == LMMP_KNOWN_LO_ONE ? lo == NULL : lo != NULL);

    mp_size_t min_m = mode == LMMP_KNOWN_LO_NEG ? na : na + 1;
    int use_cache = plan != NULL && (*plan != NULL || lmmp_should_cache_mersenne_(min_m, repeats));

    if (use_cache) {
        mp_size_t m = *plan ? lmmp_mersenne_plan_size_(*plan) : lmmp_mersenne_size_(min_m, repeats);
        if (m >= na + nb) {
            mul_hi_full(dst, fixed, na, var, nb, lo, mode);
            return;
        }
        mp_size_t rot = mode == LMMP_KNOWN_LO_EXACT ? m - nb : 0;
        if (*plan == NULL)
            *plan = lmmp_mul_mersenne_plan_create_(m, fixed, na, rot, repeats);

        TEMP_DECL;
        if (mode == LMMP_KNOWN_LO_EXACT) {
            mp_ptr work = TALLOC_TYPE(2 * m, mp_limb_t);
            lmmp_mul_mersenne_plan_exec_(work + m, var, nb, *plan);
            mul_hi_recover_exact(dst, work + m, work, lo, na, nb, m);
        } else {
            mp_ptr v = TALLOC_TYPE(m, mp_limb_t);
            lmmp_mul_mersenne_plan_exec_(v, var, nb, *plan);
            if (mode == LMMP_KNOWN_LO_ONE)
                mul_hi_recover_one(dst, v, na, nb, m);
            else
                mul_hi_recover_neg(dst, v, lo, na, nb, m);
        }
        TEMP_FREE;
        return;
    }

    if (na < MUL_MERSENNE_DC_THRESHOLD) {
        mul_hi_full(dst, fixed, na, var, nb, lo, mode);
        return;
    }

    /* 未缓存精确模式尝试短模长加顶片下界恢复卷绕（需 na >= 9 保证 3g+3 <= na） */
    if (mode == LMMP_KNOWN_LO_EXACT && na >= 9) {
        mp_size_t shorter = lmmp_mersenne_size_(na - na / 4, 1);
        if (shorter < na) {
            mul_hi_short_exact(dst, fixed, na, var, nb, lo, shorter);
            return;
        }
    }

    mp_size_t m = lmmp_mersenne_size_(min_m, 1);
    if (m >= na + nb) {
        mul_hi_full(dst, fixed, na, var, nb, lo, mode);
        return;
    }

    TEMP_DECL;
    if (mode == LMMP_KNOWN_LO_EXACT) {
        mp_ptr work = TALLOC_TYPE(3 * m, mp_limb_t);
        mp_ptr dpad = work + 2 * m;
        lmmp_zero(dpad, m);
        lmmp_copy(dpad, fixed + nb, na - nb);
        lmmp_copy(dpad + m - nb, fixed, nb);
        lmmp_mul_mersenne_(work + m, m, var, nb, dpad, m);
        mul_hi_recover_exact(dst, work + m, work, lo, na, nb, m);
    } else {
        mp_ptr v = TALLOC_TYPE(m, mp_limb_t);
        lmmp_mul_mersenne_(v, m, fixed, na, var, nb);
        if (mode == LMMP_KNOWN_LO_ONE)
            mul_hi_recover_one(dst, v, na, nb, m);
        else
            mul_hi_recover_neg(dst, v, lo, na, nb, m);
    }
    TEMP_FREE;
}

void lmmp_mul_mid_known_lo_(
    mp_ptr     dst,
    mp_srcptr numa,
    mp_size_t   na,
    mp_srcptr numb,
    mp_size_t   nb,
    mp_srcptr   lo,
    mp_ptr      tp
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    lmmp_param_assert(nb > 0 && na > nb && na - nb <= nb);

    mp_size_t k = na - nb;
    TEMP_DECL;
    if (tp == NULL)
        tp = TALLOC_TYPE(na + nb, mp_limb_t);

    if (na < MULMID_SPLIT_THRESHOLD) {
        lmmp_mul_(tp, numa, na, numb, nb);
        lmmp_copy(dst, tp + nb, k);
    } else if (na < MULMID_MODM_THRESHOLD) {
        /* 拆乘：numa = a0 + B^nb * a1，中段 = floor(a0*numb/B^nb) + (a1*numb mod B^k) */
        lmmp_mul_n_(tp, numa, numb, nb);
        lmmp_copy(dst, tp + nb, k);
        lmmp_mullo_n_plan_(tp, numa + nb, numb, k, tp + k, 1, NULL);
        (void)lmmp_add_n_(dst, dst, tp, k);
    } else {
        mp_size_t m = lmmp_mersenne_size_(na, 1);
        if (m >= na + nb)
            m = na;
        lmmp_mul_mersenne_(tp, m, numa, na, numb, nb);
        mp_limb_t carry = (lo == NULL) ? (mp_limb_t)lmmp_zero_q_(tp, nb) : (mp_limb_t)(lmmp_cmp_(tp, lo, nb) < 0);
        lmmp_copy(dst, tp + nb, k);
        if (carry)
            (void)lmmp_sub_1_(dst, dst, k, 1);
    }
    TEMP_FREE;
}

mp_limb_t lmmp_submul_bounded_(
    mp_ptr                ap,
    mp_srcptr             dp,
    mp_size_t             dn,
    mp_srcptr             qp,
    mp_size_t             qn,
    mp_size_t        repeats,
    lmmp_mul_plan_t*    plan
) {
    lmmp_param_assert(ap != NULL && dp != NULL && qp != NULL);
    lmmp_param_assert(qn > 0 && qn <= dn);

    int use_cache = plan != NULL && (*plan != NULL || lmmp_should_cache_mersenne_(dn, repeats));
    mp_size_t mn = use_cache && *plan ? lmmp_mersenne_plan_size_(*plan)
                                    : lmmp_mersenne_size_(dn, use_cache ? repeats : 1);

    TEMP_DECL;
    if ((!use_cache && dn < MUL_MERSENNE_DC_THRESHOLD) || mn >= dn + qn || qn < MUL_TOOM22_THRESHOLD) {
        mp_ptr tp = TALLOC_TYPE(dn + qn, mp_limb_t);
        lmmp_mul_(tp, dp, dn, qp, qn);
        mp_limb_t r = ap[dn] - tp[dn];
        mp_limb_t cy = lmmp_sub_n_(ap, ap, tp, dn);
        TEMP_FREE;
        return r - cy;
    }

    mp_size_t wn = dn + qn - mn;
    mp_limb_t r0 = (mn == dn) ? (ap[0] - qp[0] * dp[0]) : 0;
    mp_ptr tp = TALLOC_TYPE(mn + 1, mp_limb_t);

    if (use_cache) {
        if (*plan == NULL)
            *plan = lmmp_mul_mersenne_plan_create_(mn, dp, dn, 0, repeats);
        lmmp_mul_mersenne_plan_exec_(tp, qp, qn, *plan);
    } else {
        lmmp_mul_mersenne_(tp, mn, qp, qn, dp, dn);
    }

    /* tp = (q*D - A_h) mod (B^mn - 1) ≡ A_l - R (mod B^mn - 1)，半归一化（零记为 B^mn - 1） */
    mp_limb_t cy = lmmp_sub_nc_(tp, tp, ap + mn, wn, 1);
    if (cy && mn > wn)
        cy = lmmp_sub_1_(tp + wn, tp + wn, mn - wn, 1);
    if (!cy)
        lmmp_inc(tp);

    mp_limb_t r;
    if (mn == dn) {
        /* 环长 mn == dn 时由低 limb r0 唯一恢复卷绕次数 t ∈ {-1, 0, ..., floor(R/B^dn)} */
        cy = lmmp_sub_n_(ap, ap, tp, dn);
        mp_limb_t t = ap[0] - cy - r0;
        if (t == LIMB_MAX) {
            lmmp_zero(ap, dn);
            r = 0;
        } else {
            mp_limb_t corr = cy + t;
            mp_limb_t bw = corr ? lmmp_sub_1_(ap, ap, dn, corr) : 0;
            r = t - bw;
        }
    } else {
        if (lmmp_cmp_(ap + dn, tp + dn, mn - dn) < 0) {
            tp[mn] = 0;
            lmmp_inc(tp);
        }
        r = ap[dn] - tp[dn];
        cy = lmmp_sub_n_(ap, ap, tp, dn);
        r -= cy;
    }
    TEMP_FREE;
    return r;
}

int lmmp_mul_signed_res_(
    mp_ptr          dst,
    mp_srcptr      numa,
    mp_size_t        na,
    mp_srcptr      numb,
    mp_size_t        nb,
    mp_size_t      nres,
    mp_size_t exp_limbs,
    int            top1
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    lmmp_param_assert(na > 0 && nb > 0 && nres > 0 && nres <= exp_limbs);
    lmmp_param_assert(top1 == 0 || top1 == 1);

    mp_size_t mn = lmmp_mersenne_size_(nres, 1);
    int cmod = na >= MULMID_MODM_THRESHOLD && nb * 4 >= na && mn <= exp_limbs && mn < na + nb;

    TEMP_DECL;
    if (cmod) {
        mp_ptr work = TALLOC_TYPE(mn + 1, mp_limb_t);
        lmmp_mul_mersenne_(work, mn, numa, na, numb, nb);
        if (top1) {
            /* + [numa,na] * B^nb mod (B^mn - 1) */
            mp_size_t fn = mn - nb;
            mp_limb_t cy;
            if (na <= fn) {
                cy = lmmp_add_n_(work + nb, work + nb, numa, na);
                if (cy && na < fn)
                    cy = lmmp_add_1_(work + nb + na, work + nb + na, fn - na, 1);
                if (cy)
                    lmmp_inc(work);
            } else {
                cy = lmmp_add_n_(work + nb, work + nb, numa, fn);
                cy = lmmp_add_nc_(work, work, numa + fn, na - fn, cy);
                if (cy && mn > na - fn)
                    cy = lmmp_add_1_(work + na - fn, work + na - fn, mn - (na - fn), 1);
                if (cy)
                    lmmp_inc(work);
            }
        }
        /* - B^exp_limbs mod (B^mn - 1) */
        mp_size_t off = exp_limbs - mn;
        work[mn] = 1;
        lmmp_dec(work + off);
        if (work[mn] == 0)
            lmmp_dec(work);
        lmmp_copy(dst, work, nres);
    } else {
        mp_ptr work = TALLOC_TYPE(LMMP_MAX(na + nb, nres), mp_limb_t);
        if (na >= nb)
            lmmp_mul_(work, numa, na, numb, nb);
        else
            lmmp_mul_(work, numb, nb, numa, na);
        if (top1)
            (void)lmmp_add_n_(work + nb, work + nb, numa, nres - nb);
        lmmp_copy(dst, work, nres);
    }
    TEMP_FREE;

    int neg = dst[nres - 1] >= LIMB_B_2;
    if (!cmod && neg)
        (void)lmmp_sub_1_(dst, dst, nres, 1);
    return neg;
}

int lmmp_sqrmul_signed_res_(
    mp_ptr          dst,
    mp_srcptr      numa,
    mp_size_t        na,
    mp_srcptr      numb,
    mp_size_t        nb,
    mp_size_t      nres,
    mp_size_t exp_limbs
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    lmmp_param_assert(na > 0 && nb > 0 && nres > 0 && nres <= exp_limbs);

    mp_size_t mn = lmmp_mersenne_size_(nres, 1);
    mp_size_t nsqr;
    int cmod;

    TEMP_DECL;
    mp_ptr xp = TALLOC_TYPE(LMMP_MAX(2 * na, mn), mp_limb_t);
    if (2 * SQR_MERSENNE_DC_THRESHOLD + mn < 2 * na - 1 && mn <= exp_limbs) {
        cmod = 1;
        lmmp_sqr_mersenne_(xp, mn, numa, na);
        nsqr = mn;
    } else {
        cmod = 0;
        lmmp_sqr_(xp, numa, na);
        nsqr = 2 * na;
        while (nsqr > 1 && xp[nsqr - 1] == 0)
            --nsqr;
    }

    mp_ptr dp = TALLOC_TYPE(LMMP_MAX(nsqr + nb, mn + 1), mp_limb_t);
    if (nb < MULMID_MODM_THRESHOLD || nb * 8 < nsqr || mn >= nsqr + nb || mn > exp_limbs) {
        if (cmod == 0)
            nsqr = LMMP_MIN(nsqr, nres);
        if (nsqr >= nb)
            lmmp_mul_(dp, xp, nsqr, numb, nb);
        else
            lmmp_mul_(dp, numb, nb, xp, nsqr);
        if (cmod == 1) {
            if (nsqr + nb > mn) {
                if (lmmp_add_(dp, dp, mn, dp + mn, nsqr + nb - mn))
                    lmmp_inc(dp);
            }
        }
    } else {
        if (nsqr > mn) {
            if (lmmp_add_(xp, xp, mn, xp + mn, nsqr - mn))
                lmmp_inc(xp);
            nsqr = mn;
        }
        lmmp_mul_mersenne_(dp, mn, xp, nsqr, numb, nb);
        cmod = 1;
    }

    if (cmod == 1) {
        dp[mn] = 1;
        lmmp_dec(dp + exp_limbs - mn);
        if (dp[mn] == 0)
            lmmp_dec(dp);
    }
    lmmp_copy(dst, dp, nres);
    TEMP_FREE;

    int neg = dst[nres - 1] >= LIMB_B_2;
    if (cmod == 0 && neg)
        (void)lmmp_sub_1_(dst, dst, nres, 1);
    return neg;
}
