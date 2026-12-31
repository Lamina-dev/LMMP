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
#include "impl/lmmp_macro.h"
#include "impl/mul_plan.h"
#include "impl/mul_ssa.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"


LMMP_VECT_CONSERVATIVE

static inline mp_size_t ssa_spec_limbs(const lmmp_ssa_spec_t* s) {
    mp_size_t nlen = s->lenw + 1;
    return nlen + ((nlen + 1) << s->k);
}

static inline void ssa_extract_shifted(
    mp_ptr       dst,
    mp_srcptr    src,
    mp_size_t offset,
    mp_size_t   bits,
    mp_size_t  shift,
    mp_size_t   lenw
) {
    /* 整位预旋转未越过 N 时，直接把输入位段写到目标偏移，省去一次模移位。
       两端非整字时先对齐再掩掉邻块；右移至多多写一个 limb，左移进位同样至多
       落在 last + 1，系数的额外 limb 保证该位置可写。 */
    mp_size_t first = shift / LIMB_BITS;
    mp_size_t last = (shift + bits - 1) / LIMB_BITS;
    mp_size_t from = offset % LIMB_BITS;
    mp_size_t to = shift % LIMB_BITS;
    mp_size_t count = (from + bits - 1) / LIMB_BITS + 1;
    src += offset / LIMB_BITS;
    lmmp_zero(dst, first);
    if (to >= from)
        dst[first + count] = lmmp_shl_(dst + first, src, count, to - from);
    else
        lmmp_shr_(dst + first, src, count, from - to);
    dst[first] &= LIMB_MAX << to;
    dst[last] &= LIMB_MAX >> (-(shift + bits) % LIMB_BITS);
    lmmp_zero(dst + last + 1, lenw - last);
}

static void ssa_extract_fermat(lmmp_ssa_ctx_t* ctx, mp_ptr* pfc, mp_srcptr src, mp_size_t sn, const lmmp_ssa_spec_t* s) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t rest = sn * LIMB_BITS;
    mp_size_t odd = (s->n_bits & (K - 1)) != 0;
    for (mp_size_t i = 0; i < K; ++i) {
        pfc[i] = (mp_ptr)(pfc + K) + i * nlen;
        if (rest > 0) {
            mp_size_t coeflen = s->M + (i == K - 1);
            coeflen = LMMP_MIN(rest, coeflen);
            rest -= coeflen;
            mp_size_t shift = i * s->n_bits >> s->k;
            if (!(i & odd) && shift + coeflen <= s->n_bits) {
                ssa_extract_shifted(pfc[i], src, s->M * i, coeflen, shift, s->lenw);
            } else {
                lmmp_ssa_extract_coef_(pfc[i], src, s->M * i, coeflen, s->lenw);
                if (i & odd)
                    lmmp_ssa_sqrt2_coef_(ctx, pfc + i, shift);
                else
                    lmmp_ssa_shl_coef_(ctx, pfc + i, shift);
            }
        } else {
            lmmp_zero(pfc[i], nlen);
        }
    }
    lmmp_ssa_fwd_(ctx, pfc, s->k, s->n_bits >> (s->k - 1));
}

static void ssa_extract_mersenne(lmmp_ssa_ctx_t* ctx, mp_ptr* pfc, mp_srcptr src, mp_size_t sn, const lmmp_ssa_spec_t* s) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t rest = sn * LIMB_BITS;
    for (mp_size_t i = 0; i < K; ++i) {
        pfc[i] = (mp_ptr)(pfc + K) + i * nlen;
        if (rest > 0) {
            mp_size_t coeflen = LMMP_MIN(rest, s->M);
            rest -= coeflen;
            lmmp_ssa_extract_coef_(pfc[i], src, s->M * i, coeflen, s->lenw);
        } else {
            lmmp_zero(pfc[i], nlen);
        }
    }
    if (s->n_bits & (K / 2 - 1))
        lmmp_ssa_mersenne_half_(ctx, pfc, s->k, 0);
    else
        lmmp_ssa_fwd_(ctx, pfc, s->k, s->n_bits >> (s->k - 1));
}

static void ssa_mul_fermat_recurse(mp_ptr* pc1, mp_ptr* pc2, mp_size_t K0, mp_size_t rn, mp_ptr scratch) {
    if (rn < SSA_MODF_THRESHOLD) {
        mp_ptr temp_mul = scratch;
        for (mp_size_t i = 0; i < K0; ++i) {
            lmmp_mul_n_(temp_mul, pc1[i], pc2[i], rn + 1);
            mp_limb_t maxc = lmmp_sub_n_(pc1[i], temp_mul, temp_mul + rn, rn) + temp_mul[rn * 2];
            pc1[i][rn] = 0;
            lmmp_inc_1(pc1[i], maxc);
        }
    } else {
        lmmp_ssa_spec_t level;
        lmmp_ssa_level_fermat_(&level, rn);
        mp_size_t k = level.k, K = (mp_size_t)1 << k;
        mp_size_t M = level.M, n_bits = level.n_bits, lenw = level.lenw;
        mp_size_t nlen = lenw + 1;
        /* 一个交换槽，随后为两组各 K 个指针和 K 个系数，下一层工作区由各点复用。 */
        mp_size_t level_limbs = ((nlen + 1) << (k + 1)) + nlen;

        lmmp_ssa_ctx_t ctx = {scratch, lenw};
        mp_ptr* pfca = (mp_ptr*)(scratch + nlen);
        for (mp_size_t i = 0; i < K; ++i)
            pfca[i] = (mp_ptr)(pfca + K) + i * nlen;
        mp_ptr* pfcb = pfca + ((nlen + 1) << k);
        for (mp_size_t i = 0; i < K; ++i)
            pfcb[i] = (mp_ptr)(pfcb + K) + i * nlen;
        mp_ptr next_scratch = scratch + level_limbs;

        for (mp_size_t j = 0; j < K0; ++j) {
            mp_ptr numa = pc1[j];
            mp_ptr numb = pc2[j];

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_ssa_extract_coef_(pfca[i], numa, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_ssa_shl_coef_(&ctx, pfca + i, i * n_bits >> k);
            }
            lmmp_ssa_fwd_(&ctx, pfca, k, n_bits >> (k - 1));

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_ssa_extract_coef_(pfcb[i], numb, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_ssa_shl_coef_(&ctx, pfcb + i, i * n_bits >> k);
            }
            lmmp_ssa_fwd_(&ctx, pfcb, k, n_bits >> (k - 1));

            ssa_mul_fermat_recurse(pfca, pfcb, K, lenw, next_scratch);

            lmmp_ssa_inv_(&ctx, pfca, k, n_bits >> (k - 1));

            lmmp_ssa_fermat_recombine_(&ctx, numa, pfca, K, k, n_bits, M, rn);
        }
    }
}

mp_size_t lmmp_ssa_pair_limbs_(const lmmp_ssa_spec_t* s, int sqr) {
    return (s->lenw + 1) + ((s->lenw + 2) << (s->k + !sqr)) + s->rec_limbs;
}

void lmmp_ssa_pair_mul_(
          mp_ptr              dst,
          mp_srcptr          numa,
          mp_size_t            na,
          mp_srcptr          numb,
          mp_size_t            nb,
    const lmmp_ssa_spec_t*      s,
          mp_ptr             work,
          int              fermat,
          int                 sqr
) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t stride = (nlen + 1) << s->k;
    lmmp_ssa_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    if (fermat)
        ssa_extract_fermat(&ctx, pfca, numa, na, s);
    else
        ssa_extract_mersenne(&ctx, pfca, numa, na, s);

    if (sqr) {
        lmmp_ssa_sqr_fermat_recurse_(pfca, K, s->lenw, work + nlen + stride);
    } else {
        mp_ptr* pfcb = pfca + stride;
        if (fermat)
            ssa_extract_fermat(&ctx, pfcb, numb, nb, s);
        else
            ssa_extract_mersenne(&ctx, pfcb, numb, nb, s);
        ssa_mul_fermat_recurse(pfca, pfcb, K, s->lenw, work + nlen + 2 * stride);
    }
    if (!fermat && (s->n_bits & (K / 2 - 1)))
        lmmp_ssa_mersenne_half_(&ctx, pfca, s->k, 1);
    else
        lmmp_ssa_inv_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    if (fermat) {
        lmmp_ssa_fermat_recombine_(&ctx, dst, pfca, K, s->k, s->n_bits, s->M, s->rn);
        if (dst[s->rn] && !lmmp_zero_q_(dst, s->rn)) {
            dst[s->rn] = 0;
            lmmp_dec(dst);
        }
    } else {
        lmmp_ssa_mersenne_recombine_(&ctx, dst, pfca, K, s->k, s->M, s->rn);
    }
}

int lmmp_ssa_mul_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_ssa_spec_t s;
    if (!lmmp_ssa_choose_single_(&s, rn, 1, 1, 0))
        return 0;
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(lmmp_ssa_pair_limbs_(&s, 0), mp_limb_t);
    lmmp_ssa_pair_mul_(dst, numa, na, numb, nb, &s, work, 1, 0);
    TEMP_FREE;
    return 1;
}

int lmmp_mul_mersenne_ssa_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_ssa_spec_t s;
    if (!lmmp_ssa_choose_single_(&s, rn, 0, 1, 0))
        return 0;
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(lmmp_ssa_pair_limbs_(&s, 0), mp_limb_t);
    lmmp_ssa_pair_mul_(dst, numa, na, numb, nb, &s, work, 0, 0);
    TEMP_FREE;
    return 1;
}

static void ssa_fermat_exec_work(
          mp_ptr                dst,
          mp_srcptr            numa,
          mp_size_t              na,
    const lmmp_ssa_spec_t*        s,
          mp_ptr*          spectrum,
          mp_ptr               work
) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t a_limbs = ssa_spec_limbs(s);

    lmmp_ssa_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    ssa_extract_fermat(&ctx, pfca, numa, na, s);
    ssa_mul_fermat_recurse(pfca, spectrum, K, s->lenw, work + a_limbs);
    lmmp_ssa_inv_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    lmmp_ssa_fermat_recombine_(&ctx, dst, pfca, K, s->k, s->n_bits, s->M, s->rn);

    if (dst[s->rn] && !lmmp_zero_q_(dst, s->rn)) {
        dst[s->rn] = 0;
        lmmp_dec(dst);
    }
}

static void ssa_mersenne_exec_work(
          mp_ptr                dst,
          mp_srcptr            numa,
          mp_size_t              na,
    const lmmp_ssa_spec_t*        s,
          mp_ptr*          spectrum,
          mp_ptr               work
) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t a_limbs = ssa_spec_limbs(s);

    lmmp_ssa_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    ssa_extract_mersenne(&ctx, pfca, numa, na, s);
    ssa_mul_fermat_recurse(pfca, spectrum, K, s->lenw, work + a_limbs);
    if (s->n_bits & (K / 2 - 1))
        lmmp_ssa_mersenne_half_(&ctx, pfca, s->k, 1);
    else
        lmmp_ssa_inv_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    lmmp_ssa_mersenne_recombine_(&ctx, dst, pfca, K, s->k, s->M, s->rn);
}

lmmp_mul_plan_t lmmp_ssa_mersenne_plan_create_(
    mp_size_t rn, mp_srcptr numb, mp_size_t nb, mp_size_t rot, mp_size_t repeats
) {
    lmmp_param_assert(rn > 0 && numb != NULL && nb > 0 && nb <= rn && rot < rn);

    lmmp_ssa_spec_t s;
    int feasible = lmmp_ssa_choose_single_(&s, rn, 0, repeats, 0);
    lmmp_assert(feasible);
    mp_size_t nlen = s.lenw + 1;
    mp_size_t spec_limbs = ssa_spec_limbs(&s);
    lmmp_ssa_plan_t* plan;
    mp_ptr base;
    lmmp_mul_plan_t handle = lmmp_ssa_plan_alloc_(LMMP_PLAN_MERSENNE, nb, rot, spec_limbs, &plan, &base);

    mp_ptr* m_spectrum = (mp_ptr*)(base + nlen);
    lmmp_ssa_ctx_t b_ctx = {base, s.lenw};

    if (rot == 0) {
        ssa_extract_mersenne(&b_ctx, m_spectrum, numb, nb, &s);
    } else {
        TEMP_DECL;
        mp_ptr rotbuf = TALLOC_TYPE(rn, mp_limb_t);
        mp_size_t fn = LMMP_MIN(nb, rn - rot);
        lmmp_zero(rotbuf, rn);
        lmmp_copy(rotbuf + rot, numb, fn);
        if (nb > fn)
            lmmp_copy(rotbuf, numb + fn, nb - fn);
        ssa_extract_mersenne(&b_ctx, m_spectrum, rotbuf, rn, &s);
        TEMP_FREE;
    }

    plan->primary = s;
    plan->secondary = (lmmp_ssa_spec_t){0};
    plan->m_spectrum = m_spectrum;
    plan->f_spectrum = NULL;
    plan->comp_lo = NULL;
    return handle;
}

void lmmp_ssa_mersenne_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, const lmmp_ssa_plan_t* plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL && na > 0);
    const lmmp_ssa_spec_t* s = &plan->primary;
    lmmp_param_assert(na <= s->rn);

    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(ssa_spec_limbs(s) + s->rec_limbs, mp_limb_t);
    ssa_mersenne_exec_work(dst, numa, na, s, plan->m_spectrum, work);
    TEMP_FREE;
}

static inline void ssa_fold_mersenne(mp_ptr dst, mp_srcptr src, mp_size_t n, mp_size_t h) {
    if (lmmp_add_(dst, src, h, src + h, n - h))
        lmmp_inc(dst);
}

static inline void ssa_fold_fermat(mp_ptr dst, mp_srcptr src, mp_size_t n, mp_size_t h) {
    dst[h] = 0;
    if (lmmp_sub_(dst, src, h, src + h, n - h))
        lmmp_inc(dst);
}

/**
 * @brief 分别计算梅森域与费马域模乘或模平方结果写入 u 与 v。
 * @param u 梅森域输出缓冲，长度至少为 h
 * @param v 费马域输出缓冲，长度至少为 h + 1
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb（sqr 取 1 时可忽略）
 * @param nb 第二个操作数的 limb 长度（sqr 取 1 时可忽略）
 * @param sm 梅森域变换规格指针
 * @param sf 费马域变换规格指针，与 sm 共享半模长 h
 * @param work 临时工作区
 * @param sqr 平方取 1，乘法取 0
 */
static void ssa_dual_mods(
          mp_ptr              u,
          mp_ptr              v,
          mp_srcptr        numa,
          mp_size_t          na,
          mp_srcptr        numb,
          mp_size_t          nb,
    const lmmp_ssa_spec_t*   sm,
    const lmmp_ssa_spec_t*   sf,
          mp_ptr           work,
          int               sqr
) {
    mp_size_t h = sm->rn;
    if (na > h)
        ssa_fold_mersenne(u, numa, na, h);
    if (!sqr && nb > h)
        ssa_fold_mersenne(u + h, numb, nb, h);
    lmmp_ssa_pair_mul_(u, na > h ? u : numa, LMMP_MIN(na, h), nb > h ? u + h : numb, LMMP_MIN(nb, h),
                       sm, work, 0, sqr);

    if (na > h)
        ssa_fold_fermat(v, numa, na, h);
    if (!sqr && nb > h)
        ssa_fold_fermat(u + h, numb, nb, h);
    lmmp_ssa_pair_mul_(v, na > h ? v : numa, na > h ? h + 1 : na, nb > h ? u + h : numb, nb > h ? h + 1 : nb,
                       sf, work, 1, sqr);
}

static inline void ssa_half_sum(mp_ptr x, mp_srcptr u, mp_srcptr v, mp_size_t h) {
    /* 两域半和 X，尚未扣除 X - V 的借位；B^h == 1 (mod B^h - 1)。 */
    mp_limb_t cy = lmmp_shr1add_nc_(x, u, v, h, v[h]) << (LIMB_BITS - 1);
    x[h - 1] += cy;
    if (x[h - 1] < cy)
        lmmp_inc(x);
}

/**
 * @brief 用双域结果 [dst,h] 与 [tp,h+1] 经 CRT 重组模 B^(2*h) - 1 的乘积低 nab limb。
 * @param dst 输入为梅森域结果 [dst,h]，输出为重组结果 [dst,nab]
 * @param tp 费马域结果 [tp,h+1]（可能被修改作借位临时区）
 * @param h 双域共享半模长（limb）
 * @param nab 需要重组的输出 limb 长度（h < nab <= 2*h）
 */
static void ssa_full_crt(mp_ptr dst, mp_ptr tp, mp_size_t h, mp_size_t nab) {
    ssa_half_sum(dst, dst, tp, h);
    mp_limb_t cy;
    if (nab == 2 * h) {
        cy = tp[h] + lmmp_sub_n_(dst + h, dst, tp, h);
        lmmp_dec_1(dst, cy);
    } else {
        cy = lmmp_sub_n_(dst + h, dst, tp, nab - h);
        cy = tp[h] + lmmp_sub_nc_(tp + nab - h, dst + nab - h, tp + nab - h, 2 * h - nab, cy);
        cy = lmmp_sub_1_(dst, dst, nab, cy);
    }
}

static inline int ssa_crt_borrow(mp_srcptr x, mp_srcptr v, mp_size_t h) {
    return v[h] || lmmp_cmp_(x, v, h) < 0;
}

/**
 * @brief 用双域结果与可选补偿低段 [lo,t] 重组低 n 个 limb 乘积。
 * @param dst 输出低半积缓冲区，长度至少为 n
 * @param u 梅森域结果 [u,h]
 * @param v 费马域结果 [v,h+1]
 * @param lo 缩短双域时的补偿低段 [lo,2*(n-h)]，未缩短时可为 NULL
 * @param n 低半积输出长度（limb）
 * @param h 双域共享半模长（limb）
 */
static void ssa_low_crt(mp_ptr dst, mp_ptr u, mp_srcptr v, mp_srcptr lo, mp_size_t n, mp_size_t h) {
    mp_ptr x = h > n ? u : dst;
    ssa_half_sum(x, u, v, h);
    if (h >= n) {
        if (ssa_crt_borrow(x, v, h))
            lmmp_sub_1_(dst, x, n, 1);
        else if (x != dst)
            lmmp_copy(dst, x, n);
        return;
    }

    /* 高半 X - V 仅低 d = n - h 个 limb 属于输出。设 e = [X < V]，L = [lo,t]。
       CRT 与补偿合计扣除 e + q，其中 q = ([x,t] - e - L) mod B^t。
       [x,t] 与 L 不等时大小关系直接决定借位；相等时 e + q 为 0 或 B^t，必须检查 e。 */
    mp_size_t d = n - h, t = 2 * d;
    int cmp = lmmp_cmp_(x, lo, t);
    int borrow = cmp < 0 || (cmp == 0 && ssa_crt_borrow(x, v, h));
    lmmp_sub_n_(dst + h, x, v, d);
    lmmp_copy(dst, lo, t);
    if (borrow)
        lmmp_sub_1_(dst + t, dst + t, n - t, 1);
}

/**
 * @brief 由模 B^(2*h) - 1 的乘积 [dst,2*h] 与低段 [lo,t] 唯一恢复完整线性乘积。
 * @param dst 输入为 [dst,2*h]，输出为完整乘积 [dst,2*h+t]
 * @param lo 精确低 t 个 limb 乘积
 * @param h 双域共享半模长（limb）
 * @param t 补偿长度 na + nb - 2*h（limb）
 */
static void ssa_recover_product(mp_ptr dst, mp_srcptr lo, mp_size_t h, mp_size_t t) {
    /* [dst,2*h] = R = P mod (B^(2*h) - 1)，t = 2*(n - h)。因 P < B^t * (B^(2*h) - 1)，
       卷绕次数 q = (R - P) mod B^t 唯一；写入高段 q 和低段 P mod B^t，再从中段扣除借位。 */
    mp_limb_t borrow = lmmp_sub_n_(dst + 2 * h, dst, lo, t);
    lmmp_copy(dst, lo, t);
    if (borrow)
        lmmp_dec(dst + t);
}

static void ssa_compensate(mp_ptr lo, mp_srcptr numa, mp_srcptr numb, mp_size_t t, mp_size_t avail);

/**
 * @brief 执行无缓存双域 SSA 全积、平方或低半积（支持缩短与外部选定方案复用）。
 * @param dst 输出结果缓冲区
 * @param numa 第一个操作数指针，长度为 na
 * @param na 第一个操作数的 limb 长度
 * @param numb 第二个操作数指针，长度为 nb
 * @param nb 第二个操作数的 limb 长度
 * @param low 低半积取 1，全积或平方取 0
 * @param tp 可选外部工作缓冲区（不足时内部申请）
 * @param tn 外部工作缓冲区 limb 容量
 * @param selected 可选预选不平衡方案，非空时直接复用其双域规格
 */
static LMMP_NOINLINE void ssa_dual(
          mp_ptr                      dst,
          mp_srcptr                  numa,
          mp_size_t                    na,
          mp_srcptr                  numb,
          mp_size_t                    nb,
          int                         low,
          mp_ptr                       tp,
          mp_size_t                    tn,
    const lmmp_ssa_unbal_plan_t* selected
) {
    int sqr = na == nb && numa == numb;
    lmmp_ssa_spec_t sm, sf;
    if (selected) {
        sm = selected->sm;
        sf = selected->sf;
    } else {
        lmmp_ssa_choose_dual_(&sm, &sf, na, nb, 1, tp == NULL, sqr);
    }
    mp_size_t h = sm.rn;
    lmmp_debug_assert(na + nb > h);
    lmmp_debug_assert(sm.rn == sf.rn);
    mp_size_t limbs = LMMP_MAX(lmmp_ssa_pair_limbs_(&sm, sqr), lmmp_ssa_pair_limbs_(&sf, sqr));
    mp_size_t need = h + 1 + limbs;
    lmmp_debug_assert(!tp || (low && tn >= h));
    TEMP_DECL;
    /* 缩短且非平方时，第二个操作数对 B^h+1 取余后还需 h+1 个 limb。 */
    mp_size_t total = need + (low ? h + (!sqr && nb > h ? h + 1 : 0) : 0);
    mp_ptr v = tp && tn >= total ? tp : TALLOC_TYPE(total, mp_limb_t);
    mp_ptr work = v + h + 1;
    mp_ptr u = low ? v + need : dst;
    ssa_dual_mods(u, v, numa, na, numb, nb, &sm, &sf, work, sqr);

    mp_size_t t = 0;
    if (na + nb > 2 * h) {
        t = na + nb - 2 * h;
        lmmp_debug_assert(t > 0 && t <= nb && t <= h / 3 && limbs >= h);
    }
    if (low) {
        if (t)
            ssa_compensate(work, numa, numb, t, limbs);
        ssa_low_crt(dst, u, v, work, na, h);
    } else {
        ssa_full_crt(dst, v, h, LMMP_MIN(na + nb, 2 * h));
        if (t) {
            ssa_compensate(v, numa, numb, t, need);
            ssa_recover_product(dst, v, h, t);
        }
    }
    TEMP_FREE;
}

/**
 * @brief 计算缩短双域所需的低 t 个 limb 补偿乘积并写入 [lo,t]。
 * @param lo 输出低段与临时工作区，总容量 avail 须至少为 3*t
 * @param numa 第一个操作数指针
 * @param numb 第二个操作数指针
 * @param t 补偿长度（limb）
 * @param avail lo 缓冲区总 limb 容量
 */
static void ssa_compensate(mp_ptr lo, mp_srcptr numa, mp_srcptr numb, mp_size_t t, mp_size_t avail) {
    /* [lo,avail] 前 t 个 limb 存低积，余下至少 2*t 个 limb 作工作区。
       短补偿走分治，几何约束 t <= 2*n/7 保证递归尺寸严格缩小。
       长补偿禁止再次缩短，仅做普通低半 CRT。 */
    lmmp_debug_assert(t > 0 && t <= avail / 3);
    if (t >= (numa == numb ? SQRLO_DC_THRESHOLD : MULLO_DC_THRESHOLD))
        ssa_dual(lo, numa, t, numb, t, 1, lo + t, avail - t, NULL);
    else if (numa == numb)
        lmmp_sqrlo_dc_(lo, numa, lo + t, t);
    else
        lmmp_mullo_dc_(lo, numa, numb, lo + t, t);
}

void lmmp_mul_ssa_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(na > 0 && nb > 0);
    lmmp_param_assert(na >= nb);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    ssa_dual(dst, numa, na, numb, nb, 0, NULL, 0, NULL);
}

void lmmp_sqr_ssa_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(dst != NULL && numa != NULL);
    ssa_dual(dst, numa, na, numa, na, 0, NULL, 0, NULL);
}

void lmmp_mullo_ssa_(mp_ptr dst, mp_srcptr numa, mp_srcptr numb, mp_size_t n) {
    lmmp_param_assert(n > 0);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    ssa_dual(dst, numa, n, numb, n, 1, NULL, 0, NULL);
}

lmmp_mul_plan_t lmmp_ssa_dual_plan_create_(
    const lmmp_ssa_spec_t*   sm,
    const lmmp_ssa_spec_t*   sf,
          mp_srcptr        numb,
          mp_size_t          nb,
          lmmp_plan_kind_t kind,
          lmmp_ssa_plan_t** payload
) {
    mp_size_t h = sm->rn;
    lmmp_debug_assert(sm->rn == sf->rn);
    mp_size_t t = nb > h ? 2 * (nb - h) : 0;
    lmmp_debug_assert(t == 0 || (t < nb && t <= h / 3));

    mp_size_t m_limbs = ssa_spec_limbs(sm);
    mp_size_t f_limbs = ssa_spec_limbs(sf);
    mp_ptr base;
    lmmp_mul_plan_t handle = lmmp_ssa_plan_alloc_(kind, nb, kind == LMMP_PLAN_MULLO ? nb : 0,
                                                 m_limbs + f_limbs + t, payload, &base);
    lmmp_ssa_plan_t* plan = *payload;

    mp_ptr* m_spectrum = (mp_ptr*)(base + sm->lenw + 1);
    lmmp_ssa_ctx_t m_ctx = {base, sm->lenw};
    mp_ptr fbase = base + m_limbs;
    mp_ptr* f_spectrum = (mp_ptr*)(fbase + sf->lenw + 1);
    lmmp_ssa_ctx_t f_ctx = {fbase, sf->lenw};

    mp_ptr comp_lo = NULL;
    if (t != 0) {
        comp_lo = fbase + f_limbs;
        lmmp_copy(comp_lo, numb, t);
        TEMP_DECL;
        mp_ptr fold = TALLOC_TYPE(h + 1, mp_limb_t);
        ssa_fold_mersenne(fold, numb, nb, h);
        ssa_extract_mersenne(&m_ctx, m_spectrum, fold, h, sm);
        ssa_fold_fermat(fold, numb, nb, h);
        ssa_extract_fermat(&f_ctx, f_spectrum, fold, h + 1, sf);
        TEMP_FREE;
    } else {
        ssa_extract_mersenne(&m_ctx, m_spectrum, numb, nb, sm);
        ssa_extract_fermat(&f_ctx, f_spectrum, numb, nb, sf);
    }

    plan->primary = *sm;
    plan->m_spectrum = m_spectrum;
    plan->secondary = *sf;
    plan->f_spectrum = f_spectrum;
    plan->comp_lo = comp_lo;
    return handle;
}

/**
 * @brief 使用预分配工作缓冲区执行一次双域全积 SSA 计划（含可选缩短补偿）。
 * @param dst 输出结果缓冲区
 * @param numa 可变操作数指针，长度为 na
 * @param na 可变操作数的 limb 长度
 * @param comp_lo 缩短补偿时被缓存操作数的低 t 个 limb，未缩短时为 NULL
 * @param t 缩短补偿长度（limb），0 表示不补偿
 * @param plan SSA 后端载荷指针
 * @param nb 被缓存操作数的原始 limb 长度
 * @param tp 临时工作缓冲区
 * @param need tp 缓冲区总 limb 容量
 */
static void ssa_full_plan_exec_work(
          mp_ptr           dst,
          mp_srcptr       numa,
          mp_size_t         na,
          mp_srcptr    comp_lo,
          mp_size_t          t,
    const lmmp_ssa_plan_t* plan,
          mp_size_t         nb,
          mp_ptr            tp,
          mp_size_t       need
) {
    const lmmp_ssa_spec_t* sm = &plan->primary;
    const lmmp_ssa_spec_t* sf = &plan->secondary;
    mp_size_t h = sm->rn;
    mp_ptr work = tp + (h + 1);

    if (na > h)
        ssa_fold_mersenne(dst, numa, na, h);
    ssa_mersenne_exec_work(dst, na > h ? dst : numa, LMMP_MIN(na, h), sm, plan->m_spectrum, work);

    if (na > h)
        ssa_fold_fermat(tp, numa, na, h);
    ssa_fermat_exec_work(tp, na > h ? tp : numa, na > h ? h + 1 : na, sf, plan->f_spectrum, work);

    ssa_full_crt(dst, tp, h, t != 0 ? 2 * h : na + nb);
    if (t != 0) {
        lmmp_debug_assert(comp_lo != NULL && need >= 3 * t);
        ssa_compensate(tp, numa, comp_lo, t, need);
        ssa_recover_product(dst, tp, h, t);
    }
}

void lmmp_ssa_full_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, const lmmp_ssa_plan_t* plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL && na > 0);
    const lmmp_ssa_spec_t* sm = &plan->primary;
    const lmmp_ssa_spec_t* sf = &plan->secondary;
    mp_size_t h = sm->rn;
    mp_size_t t = na > h ? 2 * (na - h) : 0;
    lmmp_debug_assert(t == 0 || (plan->comp_lo && t < na && t <= h / 3));

    mp_size_t m_work = ssa_spec_limbs(sm) + sm->rec_limbs;
    mp_size_t f_work = ssa_spec_limbs(sf) + sf->rec_limbs;
    mp_size_t need = (h + 1) + LMMP_MAX(m_work, f_work);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(need, mp_limb_t);
    ssa_full_plan_exec_work(dst, numa, na, plan->comp_lo, t, plan, na, tp, need);
    TEMP_FREE;
}

void lmmp_ssa_mullo_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t n, const lmmp_ssa_plan_t* plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL);
    const lmmp_ssa_spec_t* sm = &plan->primary;
    const lmmp_ssa_spec_t* sf = &plan->secondary;
    mp_size_t h = sm->rn;

    mp_size_t m_work = ssa_spec_limbs(sm) + sm->rec_limbs;
    mp_size_t f_work = ssa_spec_limbs(sf) + sf->rec_limbs;
    mp_size_t work_limbs = LMMP_MAX(m_work, f_work);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(2 * h + 1 + work_limbs, mp_limb_t);
    mp_ptr scratch = tp + h + 1 + work_limbs;
    mp_ptr work = tp + (h + 1);

    mp_size_t t = n > h ? 2 * (n - h) : 0;
    if (t != 0) {
        lmmp_debug_assert(plan->comp_lo != NULL && t < n && t <= h / 3 && work_limbs >= 3 * t);
        ssa_fold_mersenne(scratch, numa, n, h);
        ssa_mersenne_exec_work(scratch, scratch, h, sm, plan->m_spectrum, work);
        ssa_fold_fermat(tp, numa, n, h);
        ssa_fermat_exec_work(tp, tp, h + 1, sf, plan->f_spectrum, work);
        ssa_compensate(work, numa, plan->comp_lo, t, work_limbs);
    } else {
        ssa_mersenne_exec_work(scratch, numa, n, sm, plan->m_spectrum, work);
        ssa_fermat_exec_work(tp, numa, n, sf, plan->f_spectrum, work);
    }
    ssa_low_crt(dst, scratch, tp, t ? work : NULL, n, h);
    TEMP_FREE;
}

void lmmp_mul_ssa_unbalance_(
    mp_ptr    restrict  dst,
    mp_srcptr restrict numa,
    mp_size_t            na,
    mp_srcptr restrict numb,
    mp_size_t            nb
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    lmmp_param_assert(nb > 0 && na >= 3 * nb);

    lmmp_ssa_unbal_plan_t up;
    lmmp_ssa_choose_unbal_plan_(&up, na, nb);
    if (up.use_single) {
        ssa_dual(dst, numa, na, numb, nb, 0, NULL, 0, &up);
        return;
    }

    mp_size_t h = up.sm.rn;
    mp_size_t sna = up.sna;
    mp_size_t q = na / sna;
    mp_size_t r = na % sna;

    /* q == 1 且尾块走无缓存：仅执行一次主块，直接无缓存双域算完再接尾块，免建计划。 */
    if (q == 1 && up.tail_mode == LMMP_SSA_TAIL_UNCACHED) {
        TEMP_DECL;
        mp_size_t limbs = LMMP_MAX(lmmp_ssa_pair_limbs_(&up.sm, 0), lmmp_ssa_pair_limbs_(&up.sf, 0));
        mp_ptr buf = TALLOC_TYPE(nb + h + 1 + limbs, mp_limb_t);
        mp_ptr ws = buf;
        mp_ptr v = buf + nb;
        ssa_dual_mods(dst, v, numa, sna, numb, nb, &up.sm, &up.sf, v + h + 1, 0);
        ssa_full_crt(dst, v, h, 2 * h);
        dst += sna;
        numa += sna;
        lmmp_copy(ws, dst, nb);
        if (r >= nb)
            lmmp_mul_(dst, numa, r, numb, nb);
        else
            lmmp_mul_(dst, numb, nb, numa, r);
        if (lmmp_add_n_(dst, dst, ws, nb))
            lmmp_inc(dst + nb);
        TEMP_FREE;
        return;
    }

    mp_size_t m_work = ssa_spec_limbs(&up.sm) + up.sm.rec_limbs;
    mp_size_t f_work = ssa_spec_limbs(&up.sf) + up.sf.rec_limbs;
    mp_size_t need = (h + 1) + LMMP_MAX(m_work, f_work);

    TEMP_DECL;
    mp_ptr buf = TALLOC_TYPE(nb + need, mp_limb_t);
    mp_ptr ws = buf;
    mp_ptr tp = buf + nb;
    lmmp_ssa_plan_t* plan;
    lmmp_mul_plan_t handle = lmmp_ssa_dual_plan_create_(&up.sm, &up.sf, numb, nb, LMMP_PLAN_FULL, &plan);

    mp_size_t full_blocks = up.tail_mode == LMMP_SSA_TAIL_ABSORB ? q - 1 : q;
    lmmp_debug_assert(full_blocks >= 1);

    ssa_full_plan_exec_work(dst, numa, sna, NULL, 0, plan, nb, tp, need);
    dst += sna;
    numa += sna;
    lmmp_copy(ws, dst, nb);

    for (mp_size_t i = 1; i < full_blocks; ++i) {
        ssa_full_plan_exec_work(dst, numa, sna, NULL, 0, plan, nb, tp, need);
        if (lmmp_add_n_(dst, dst, ws, nb))
            lmmp_inc(dst + nb);
        dst += sna;
        numa += sna;
        lmmp_copy(ws, dst, nb);
    }

    if (up.tail_mode == LMMP_SSA_TAIL_ABSORB) {
        /* 末块拉长至 sna + r（<= 2*h），复用 plan 谱并以原 numb 低 r limb 补偿。 */
        lmmp_debug_assert(r > 0 && r <= nb && r <= h / 3);
        ssa_full_plan_exec_work(dst, numa, sna + r, numb, r, plan, nb, tp, need);
        lmmp_mul_plan_free_(handle);
    } else if (up.tail_mode == LMMP_SSA_TAIL_MERSENNE) {
        /* r + nb <= h：单梅森谱即得精确线性积，写入 tp 再拷出防越界写 dst。 */
        lmmp_debug_assert(r > 0 && r + nb <= h);
        ssa_mersenne_exec_work(tp, numa, r, &up.sm, plan->m_spectrum, tp + (h + 1));
        lmmp_copy(dst, tp, r + nb);
        lmmp_mul_plan_free_(handle);
    } else if (up.tail_mode == LMMP_SSA_TAIL_DUAL) {
        lmmp_debug_assert(r > 0 && r + nb > h && r + nb < 2 * h);
        ssa_full_plan_exec_work(dst, numa, r, NULL, 0, plan, nb, tp, need);
        lmmp_mul_plan_free_(handle);
    } else {
        lmmp_mul_plan_free_(handle);
        if (r == 0)
            lmmp_zero(dst, nb);
        else if (r >= nb)
            lmmp_mul_(dst, numa, r, numb, nb);
        else
            lmmp_mul_(dst, numb, nb, numa, r);
    }

    if (lmmp_add_n_(dst, dst, ws, nb))
        lmmp_inc(dst + nb);
    TEMP_FREE;
}
