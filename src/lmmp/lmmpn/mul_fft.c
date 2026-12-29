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
#include "impl/lmmp_macro.h"
#include "impl/mul_plan.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"

LMMP_VECT_CONSERVATIVE

/**
 * @brief 变换缓存计划内部结构
 */
struct lmmp_mul_plan_s {
    mp_hlimb_t backend; /* 底层引擎类型（lmmp_mul_backend_t） */
    mp_hlimb_t kind;    /* 计划种类（lmmp_plan_kind_t） */
    mp_size_t  nb;      /* 被缓存操作数的原始 limb 长度 */
    mp_size_t  aux;     /* MULLO 存截断长度 n；MERSENNE 存预旋转量 rot；FULL 置 0 */
    union {
        struct {
            lmmp_fft_spec_t primary;    /* MERSENNE 单域规格，或 FULL/MULLO 的梅森域规格 */
            lmmp_fft_spec_t secondary;  /* 仅 FULL/MULLO 有效：费马域规格 */
            mp_ptr*         m_spectrum; /* 梅森域变换谱指针数组 */
            mp_ptr*         f_spectrum; /* 费马域变换谱指针数组，MERSENNE 时为 NULL */
            mp_ptr          comp_lo;    /* 缩短 MULLO 计划缓存的 numb 低 t 个 limb，其余为 NULL */
        } ssa;
    } u;
};

static inline size_t ssa_plan_hdr_bytes(void) {
    const size_t mask = LMMP_MAX_ALIGN - 1;
    return (sizeof(struct lmmp_mul_plan_s) + mask) & ~mask;
}

static inline mp_size_t ssa_spec_limbs(const lmmp_fft_spec_t* s) {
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

static void ssa_extract_fermat(lmmp_fft_ctx_t* ctx, mp_ptr* pfc, mp_srcptr src, mp_size_t sn, const lmmp_fft_spec_t* s) {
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
                lmmp_fft_extract_coef_(pfc[i], src, s->M * i, coeflen, s->lenw);
                if (i & odd)
                    lmmp_fft_sqrt2_coef_(ctx, pfc + i, shift);
                else
                    lmmp_fft_shl_coef_(ctx, pfc + i, shift);
            }
        } else {
            lmmp_zero(pfc[i], nlen);
        }
    }
    lmmp_fft_(ctx, pfc, s->k, s->n_bits >> (s->k - 1));
}

static void ssa_extract_mersenne(lmmp_fft_ctx_t* ctx, mp_ptr* pfc, mp_srcptr src, mp_size_t sn, const lmmp_fft_spec_t* s) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t rest = sn * LIMB_BITS;
    for (mp_size_t i = 0; i < K; ++i) {
        pfc[i] = (mp_ptr)(pfc + K) + i * nlen;
        if (rest > 0) {
            mp_size_t coeflen = LMMP_MIN(rest, s->M);
            rest -= coeflen;
            lmmp_fft_extract_coef_(pfc[i], src, s->M * i, coeflen, s->lenw);
        } else {
            lmmp_zero(pfc[i], nlen);
        }
    }
    if (s->n_bits & (K / 2 - 1))
        lmmp_fft_mersenne_half_(ctx, pfc, s->k, 0);
    else
        lmmp_fft_(ctx, pfc, s->k, s->n_bits >> (s->k - 1));
}

static void ssa_mul_fermat_recurse(mp_ptr* pc1, mp_ptr* pc2, mp_size_t K0, mp_size_t rn, mp_ptr scratch) {
    if (rn < MUL_FFT_MODF_THRESHOLD) {
        mp_ptr temp_mul = scratch;
        for (mp_size_t i = 0; i < K0; ++i) {
            lmmp_mul_n_(temp_mul, pc1[i], pc2[i], rn + 1);
            mp_limb_t maxc = lmmp_sub_n_(pc1[i], temp_mul, temp_mul + rn, rn) + temp_mul[rn * 2];
            pc1[i][rn] = 0;
            lmmp_inc_1(pc1[i], maxc);
        }
    } else {
        lmmp_fft_spec_t level;
        lmmp_fft_level_(&level, rn, 1);
        mp_size_t k = level.k, K = (mp_size_t)1 << k;
        mp_size_t M = level.M, n_bits = level.n_bits, lenw = level.lenw;
        mp_size_t nlen = lenw + 1;
        /* 一个交换槽，随后为两组各 K 个指针和 K 个系数，下一层工作区由各点复用。 */
        mp_size_t level_limbs = ((nlen + 1) << (k + 1)) + nlen;

        lmmp_fft_ctx_t ctx = {scratch, lenw};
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
                lmmp_fft_extract_coef_(pfca[i], numa, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_fft_shl_coef_(&ctx, pfca + i, i * n_bits >> k);
            }
            lmmp_fft_(&ctx, pfca, k, n_bits >> (k - 1));

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_fft_extract_coef_(pfcb[i], numb, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_fft_shl_coef_(&ctx, pfcb + i, i * n_bits >> k);
            }
            lmmp_fft_(&ctx, pfcb, k, n_bits >> (k - 1));

            ssa_mul_fermat_recurse(pfca, pfcb, K, lenw, next_scratch);

            lmmp_ifft_(&ctx, pfca, k, n_bits >> (k - 1));

            lmmp_mul_fermat_recombine_(&ctx, numa, pfca, K, k, n_bits, M, rn);
        }
    }
}

mp_size_t lmmp_fft_pair_limbs_(const lmmp_fft_spec_t* s, int sqr) {
    return (s->lenw + 1) + ((s->lenw + 2) << (s->k + !sqr)) + s->rec_limbs;
}

void lmmp_fft_pair_mul_(
          mp_ptr              dst,
          mp_srcptr          numa,
          mp_size_t            na,
          mp_srcptr          numb,
          mp_size_t            nb,
    const lmmp_fft_spec_t*      s,
          mp_ptr             work,
          int              fermat,
          int                 sqr
) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t stride = (nlen + 1) << s->k;
    lmmp_fft_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    if (fermat)
        ssa_extract_fermat(&ctx, pfca, numa, na, s);
    else
        ssa_extract_mersenne(&ctx, pfca, numa, na, s);

    if (sqr) {
        lmmp_sqr_fermat_recurse_(pfca, K, s->lenw, work + nlen + stride);
    } else {
        mp_ptr* pfcb = pfca + stride;
        if (fermat)
            ssa_extract_fermat(&ctx, pfcb, numb, nb, s);
        else
            ssa_extract_mersenne(&ctx, pfcb, numb, nb, s);
        ssa_mul_fermat_recurse(pfca, pfcb, K, s->lenw, work + nlen + 2 * stride);
    }
    if (!fermat && (s->n_bits & (K / 2 - 1)))
        lmmp_fft_mersenne_half_(&ctx, pfca, s->k, 1);
    else
        lmmp_ifft_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    if (fermat) {
        lmmp_mul_fermat_recombine_(&ctx, dst, pfca, K, s->k, s->n_bits, s->M, s->rn);
        if (dst[s->rn] && !lmmp_zero_q_(dst, s->rn)) {
            dst[s->rn] = 0;
            lmmp_dec(dst);
        }
    } else {
        lmmp_mul_mersenne_recombine_(&ctx, dst, pfca, K, s->k, s->M, s->rn);
    }
}

void lmmp_mul_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_fft_spec_t s;
    lmmp_fft_default_(&s, rn, 1, 0);
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(lmmp_fft_pair_limbs_(&s, 0), mp_limb_t);
    lmmp_fft_pair_mul_(dst, numa, na, numb, nb, &s, work, 1, 0);
    TEMP_FREE;
}

void lmmp_mul_mersenne_fft_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_fft_spec_t s;
    if (!lmmp_fft_choose_mersenne_(&s, rn, 1, 0))
        lmmp_fft_default_(&s, rn, 0, 0);
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(lmmp_fft_pair_limbs_(&s, 0), mp_limb_t);
    lmmp_fft_pair_mul_(dst, numa, na, numb, nb, &s, work, 0, 0);
    TEMP_FREE;
}

static void ssa_fermat_exec_work(
          mp_ptr                dst,
          mp_srcptr            numa,
          mp_size_t              na,
    const lmmp_fft_spec_t*        s,
          mp_ptr*          spectrum,
          mp_ptr               work
) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t a_limbs = ssa_spec_limbs(s);

    lmmp_fft_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    ssa_extract_fermat(&ctx, pfca, numa, na, s);
    ssa_mul_fermat_recurse(pfca, spectrum, K, s->lenw, work + a_limbs);
    lmmp_ifft_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    lmmp_mul_fermat_recombine_(&ctx, dst, pfca, K, s->k, s->n_bits, s->M, s->rn);

    if (dst[s->rn] && !lmmp_zero_q_(dst, s->rn)) {
        dst[s->rn] = 0;
        lmmp_dec(dst);
    }
}

static void ssa_mersenne_exec_work(
          mp_ptr                dst,
          mp_srcptr            numa,
          mp_size_t              na,
    const lmmp_fft_spec_t*        s,
          mp_ptr*          spectrum,
          mp_ptr               work
) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t a_limbs = ssa_spec_limbs(s);

    lmmp_fft_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    ssa_extract_mersenne(&ctx, pfca, numa, na, s);
    ssa_mul_fermat_recurse(pfca, spectrum, K, s->lenw, work + a_limbs);
    if (s->n_bits & (K / 2 - 1))
        lmmp_fft_mersenne_half_(&ctx, pfca, s->k, 1);
    else
        lmmp_ifft_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    lmmp_mul_mersenne_recombine_(&ctx, dst, pfca, K, s->k, s->M, s->rn);
}

void lmmp_mul_plan_free_(lmmp_mul_plan_t plan) {
    if (plan != NULL)
        lmmp_temp_free_independent(plan);
}

lmmp_mul_plan_t lmmp_mul_mersenne_plan_create_(mp_size_t rn, mp_srcptr numb, mp_size_t nb, mp_size_t rot) {
    lmmp_param_assert(rn > 0 && numb != NULL && nb > 0 && nb <= rn && rot < rn);

    lmmp_fft_spec_t s;
    if (!lmmp_fft_choose_mersenne_(&s, rn, MP_SIZE_MAX, 0)) {
        lmmp_param_assert(lmmp_fft_next_size_(rn) == rn);
        lmmp_fft_default_(&s, rn, 0, 0);
    }
    mp_size_t nlen = s.lenw + 1;
    mp_size_t spec_limbs = ssa_spec_limbs(&s);
    size_t hdr_bytes = ssa_plan_hdr_bytes();

    mp_byte_t* raw = (mp_byte_t*)lmmp_temp_alloc_independent(
        hdr_bytes + lmmp_alloc_bytes(spec_limbs, sizeof(mp_limb_t)));
    lmmp_mul_plan_t plan = (lmmp_mul_plan_t)raw;
    mp_ptr base = (mp_ptr)(raw + hdr_bytes);

    mp_ptr* m_spectrum = (mp_ptr*)(base + nlen);
    lmmp_fft_ctx_t b_ctx = {base, s.lenw};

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

    plan->backend = LMMP_MUL_BACKEND_SSA;
    plan->kind = LMMP_PLAN_MERSENNE;
    plan->nb = nb;
    plan->aux = rot;
    plan->u.ssa.primary = s;
    plan->u.ssa.secondary = (lmmp_fft_spec_t){0};
    plan->u.ssa.m_spectrum = m_spectrum;
    plan->u.ssa.f_spectrum = NULL;
    plan->u.ssa.comp_lo = NULL;
    return plan;
}

void lmmp_mul_mersenne_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, lmmp_mul_plan_t plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL && na > 0);
    lmmp_debug_assert(plan->kind == LMMP_PLAN_MERSENNE);
    const lmmp_fft_spec_t* s = &plan->u.ssa.primary;
    lmmp_param_assert(na <= s->rn);

    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(ssa_spec_limbs(s) + s->rec_limbs, mp_limb_t);
    ssa_mersenne_exec_work(dst, numa, na, s, plan->u.ssa.m_spectrum, work);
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

static void ssa_dual_mods(
          mp_ptr              u,
          mp_ptr              v,
          mp_srcptr        numa,
          mp_size_t          na,
          mp_srcptr        numb,
          mp_size_t          nb,
    const lmmp_fft_spec_t*   sm,
    const lmmp_fft_spec_t*   sf,
          mp_ptr           work,
          int               sqr
) {
    mp_size_t h = sm->rn;
    if (na > h)
        ssa_fold_mersenne(u, numa, na, h);
    if (!sqr && nb > h)
        ssa_fold_mersenne(u + h, numb, nb, h);
    lmmp_fft_pair_mul_(u, na > h ? u : numa, LMMP_MIN(na, h), nb > h ? u + h : numb, LMMP_MIN(nb, h),
                       sm, work, 0, sqr);

    if (na > h)
        ssa_fold_fermat(v, numa, na, h);
    if (!sqr && nb > h)
        ssa_fold_fermat(u + h, numb, nb, h);
    lmmp_fft_pair_mul_(v, na > h ? v : numa, na > h ? h + 1 : na, nb > h ? u + h : numb, nb > h ? h + 1 : nb,
                       sf, work, 1, sqr);
}

static inline void ssa_half_sum(mp_ptr x, mp_srcptr u, mp_srcptr v, mp_size_t h) {
    /* 两域半和 X，尚未扣除 X - V 的借位；B^h == 1 (mod B^h - 1)。 */
    mp_limb_t cy = lmmp_shr1add_nc_(x, u, v, h, v[h]) << (LIMB_BITS - 1);
    x[h - 1] += cy;
    if (x[h - 1] < cy)
        lmmp_inc(x);
}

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

static void ssa_recover_product(mp_ptr dst, mp_srcptr lo, mp_size_t h, mp_size_t t) {
    /* [dst,2*h] = R = P mod (B^(2*h) - 1)，t = 2*(n - h)。因 P < B^t * (B^(2*h) - 1)，
       卷绕次数 q = (R - P) mod B^t 唯一；写入高段 q 和低段 P mod B^t，再从中段扣除借位。 */
    mp_limb_t borrow = lmmp_sub_n_(dst + 2 * h, dst, lo, t);
    lmmp_copy(dst, lo, t);
    if (borrow)
        lmmp_dec(dst + t);
}

static void ssa_compensate(mp_ptr lo, mp_srcptr numa, mp_srcptr numb, mp_size_t t, mp_size_t avail);

static void ssa_dual(
    mp_ptr     dst,
    mp_srcptr numa,
    mp_size_t   na,
    mp_srcptr numb,
    mp_size_t   nb,
    mp_size_t    h,
    mp_ptr      tp,
    mp_size_t   tn
) {
    int sqr = na == nb && numa == numb;
    lmmp_fft_spec_t sm, sf;
    if (h) {
        lmmp_fft_default_(&sm, h, 0, sqr);
        lmmp_fft_default_(&sf, h, 1, sqr);
    } else {
        lmmp_fft_choose_unbalance_(&sm, &sf, na, nb, sqr);
        h = sm.rn;
    }
    lmmp_debug_assert(na + nb > h);
    lmmp_debug_assert(sm.rn == sf.rn);
    mp_size_t limbs = LMMP_MAX(lmmp_fft_pair_limbs_(&sm, sqr), lmmp_fft_pair_limbs_(&sf, sqr));
    mp_size_t need = h + 1 + limbs;
    lmmp_debug_assert(!tp || (na == nb && tn >= 2 * na));
    TEMP_DECL;
    mp_ptr v = tp && tn - 2 * na >= need ? tp + 2 * na : TALLOC_TYPE(need, mp_limb_t);
    mp_ptr work = v + h + 1;
    mp_ptr u = tp ? tp : dst;
    ssa_dual_mods(u, v, numa, na, numb, nb, &sm, &sf, work, sqr);

    mp_size_t t = 0;
    if (na + nb > 2 * h) {
        t = na + nb - 2 * h;
        lmmp_debug_assert(t > 0 && t <= nb && t <= h / 3 && limbs >= h);
    }
    if (tp) {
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

static void ssa_compensate(mp_ptr lo, mp_srcptr numa, mp_srcptr numb, mp_size_t t, mp_size_t avail) {
    /* [lo,avail] 前 t 个 limb 存低积，余下至少 2*t 个 limb 作工作区。
       短补偿走分治，几何约束 t <= 2*n/7 保证递归尺寸严格缩小。
       长补偿直接指定标准半模长，仅做普通低半 CRT。 */
    lmmp_debug_assert(t > 0 && t <= avail / 3);
    if (t >= MULLO_DC_THRESHOLD || (numa == numb && t >= SQRLO_DC_THRESHOLD))
        ssa_dual(lo, numa, t, numb, t, lmmp_fft_next_size_(t), lo + t, avail - t);
    else if (numa == numb)
        lmmp_sqrlo_dc_(lo, numa, lo + t, t);
    else
        lmmp_mullo_dc_(lo, numa, numb, lo + t, t);
}

void lmmp_mul_fft_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(na > 0 && nb > 0);
    lmmp_param_assert(na >= nb);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    ssa_dual(dst, numa, na, numb, nb, 0, NULL, 0);
}

void lmmp_sqr_fft_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(dst != NULL && numa != NULL);
    ssa_dual(dst, numa, na, numa, na, 0, NULL, 0);
}

void lmmp_mullo_fft_(mp_ptr dst, mp_srcptr numa, mp_srcptr numb, mp_size_t n, mp_ptr scratch) {
    lmmp_param_assert(n > 0);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL && scratch != NULL);
    ssa_dual(dst, numa, n, numb, n, 0, scratch, 2 * n);
}

static lmmp_mul_plan_t ssa_dual_plan_create(
    const lmmp_fft_spec_t*   sm,
    const lmmp_fft_spec_t*   sf,
          mp_srcptr        numb,
          mp_size_t          nb,
          lmmp_plan_kind_t kind,
          mp_size_t         aux
) {
    mp_size_t h = sm->rn;
    lmmp_debug_assert(sm->rn == sf->rn);
    mp_size_t t = nb > h ? 2 * (nb - h) : 0;
    lmmp_debug_assert(t == 0 || (t < nb && t <= h / 3));

    mp_size_t m_limbs = ssa_spec_limbs(sm);
    mp_size_t f_limbs = ssa_spec_limbs(sf);
    size_t hdr_bytes = ssa_plan_hdr_bytes();

    mp_byte_t* raw = (mp_byte_t*)lmmp_temp_alloc_independent(
        hdr_bytes + lmmp_alloc_bytes(m_limbs + f_limbs + t, sizeof(mp_limb_t)));
    lmmp_mul_plan_t plan = (lmmp_mul_plan_t)raw;
    mp_ptr base = (mp_ptr)(raw + hdr_bytes);

    mp_ptr* m_spectrum = (mp_ptr*)(base + sm->lenw + 1);
    lmmp_fft_ctx_t m_ctx = {base, sm->lenw};
    mp_ptr fbase = base + m_limbs;
    mp_ptr* f_spectrum = (mp_ptr*)(fbase + sf->lenw + 1);
    lmmp_fft_ctx_t f_ctx = {fbase, sf->lenw};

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

    plan->backend = LMMP_MUL_BACKEND_SSA;
    plan->kind = (mp_hlimb_t)kind;
    plan->nb = nb;
    plan->aux = aux;
    plan->u.ssa.primary = *sm;
    plan->u.ssa.m_spectrum = m_spectrum;
    plan->u.ssa.secondary = *sf;
    plan->u.ssa.f_spectrum = f_spectrum;
    plan->u.ssa.comp_lo = comp_lo;
    return plan;
}

lmmp_mul_plan_t lmmp_mul_fft_plan_create_(mp_size_t h, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(h > 0 && numb != NULL && nb > 0 && nb <= h);
    lmmp_param_assert(lmmp_fft_next_size_(h) == h);
    lmmp_fft_spec_t sm, sf;
    if (!lmmp_fft_choose_fixed_(&sm, &sf, h, MP_SIZE_MAX)) {
        lmmp_fft_default_(&sm, h, 0, 0);
        lmmp_fft_default_(&sf, h, 1, 0);
    }
    return ssa_dual_plan_create(&sm, &sf, numb, nb, LMMP_PLAN_FULL, 0);
}

lmmp_mul_plan_t lmmp_mul_n_plan_create_(mp_srcptr numb, mp_size_t n) {
    lmmp_param_assert(numb != NULL && n > 0);
    lmmp_fft_spec_t sm, sf;
    lmmp_fft_choose_(&sm, &sf, n, 0);
    return ssa_dual_plan_create(&sm, &sf, numb, n, LMMP_PLAN_FULL, n);
}

static void ssa_full_plan_exec_work(
    mp_ptr              dst,
    mp_srcptr          numa,
    mp_size_t            na,
    mp_srcptr       comp_lo,
    mp_size_t             t,
    lmmp_mul_plan_t    plan,
    mp_ptr               tp,
    mp_size_t          need
) {
    const lmmp_fft_spec_t* sm = &plan->u.ssa.primary;
    const lmmp_fft_spec_t* sf = &plan->u.ssa.secondary;
    mp_size_t h = sm->rn;
    mp_ptr work = tp + (h + 1);

    if (na > h)
        ssa_fold_mersenne(dst, numa, na, h);
    ssa_mersenne_exec_work(dst, na > h ? dst : numa, LMMP_MIN(na, h), sm, plan->u.ssa.m_spectrum, work);

    if (na > h)
        ssa_fold_fermat(tp, numa, na, h);
    ssa_fermat_exec_work(tp, na > h ? tp : numa, na > h ? h + 1 : na, sf, plan->u.ssa.f_spectrum, work);

    ssa_full_crt(dst, tp, h, t != 0 ? 2 * h : na + plan->nb);
    if (t != 0) {
        lmmp_debug_assert(comp_lo != NULL && need >= 3 * t);
        ssa_compensate(tp, numa, comp_lo, t, need);
        ssa_recover_product(dst, tp, h, t);
    }
}

void lmmp_mul_fft_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, lmmp_mul_plan_t plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL && na > 0);
    lmmp_debug_assert(plan->kind == LMMP_PLAN_FULL);
    const lmmp_fft_spec_t* sm = &plan->u.ssa.primary;
    const lmmp_fft_spec_t* sf = &plan->u.ssa.secondary;
    mp_size_t h = sm->rn;
    mp_size_t t = (plan->u.ssa.comp_lo != NULL) ? 2 * (plan->nb - h) : 0;
    lmmp_param_assert(t != 0 ? (na == plan->nb && t < na && t <= h / 3)
                             : (na + plan->nb > h && na + plan->nb <= 2 * h));

    mp_size_t m_work = ssa_spec_limbs(sm) + sm->rec_limbs;
    mp_size_t f_work = ssa_spec_limbs(sf) + sf->rec_limbs;
    mp_size_t need = (h + 1) + LMMP_MAX(m_work, f_work);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(need, mp_limb_t);
    ssa_full_plan_exec_work(dst, numa, na, plan->u.ssa.comp_lo, t, plan, tp, need);
    TEMP_FREE;
}

lmmp_mul_plan_t lmmp_mullo_plan_create_(mp_srcptr numb, mp_size_t n) {
    lmmp_param_assert(numb != NULL && n > 0);
    lmmp_fft_spec_t sm, sf;
    lmmp_fft_choose_(&sm, &sf, n, 0);
    return ssa_dual_plan_create(&sm, &sf, numb, n, LMMP_PLAN_MULLO, n);
}

void lmmp_mullo_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_ptr scratch, lmmp_mul_plan_t plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && scratch != NULL && plan != NULL);
    lmmp_debug_assert(plan->kind == LMMP_PLAN_MULLO);
    const lmmp_fft_spec_t* sm = &plan->u.ssa.primary;
    const lmmp_fft_spec_t* sf = &plan->u.ssa.secondary;
    mp_size_t h = sm->rn;
    mp_size_t n = plan->aux;

    mp_size_t m_work = ssa_spec_limbs(sm) + sm->rec_limbs;
    mp_size_t f_work = ssa_spec_limbs(sf) + sf->rec_limbs;
    mp_size_t work_limbs = LMMP_MAX(m_work, f_work);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE((h + 1) + work_limbs, mp_limb_t);
    mp_ptr work = tp + (h + 1);

    mp_size_t t = n > h ? 2 * (n - h) : 0;
    if (t != 0) {
        lmmp_debug_assert(plan->u.ssa.comp_lo != NULL && t < n && t <= h / 3 && work_limbs >= 3 * t);
        ssa_fold_mersenne(scratch, numa, n, h);
        ssa_mersenne_exec_work(scratch, scratch, h, sm, plan->u.ssa.m_spectrum, work);
        ssa_fold_fermat(tp, numa, n, h);
        ssa_fermat_exec_work(tp, tp, h + 1, sf, plan->u.ssa.f_spectrum, work);
        ssa_compensate(work, numa, plan->u.ssa.comp_lo, t, work_limbs);
    } else {
        ssa_mersenne_exec_work(scratch, numa, n, sm, plan->u.ssa.m_spectrum, work);
        ssa_fermat_exec_work(tp, numa, n, sf, plan->u.ssa.f_spectrum, work);
    }
    ssa_low_crt(dst, scratch, tp, t ? work : NULL, n, h);
    TEMP_FREE;
}

void lmmp_mul_fft_unbalance_(
    mp_ptr    restrict  dst,
    mp_srcptr restrict numa,
    mp_size_t            na,
    mp_srcptr restrict numb,
    mp_size_t            nb
) {
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    lmmp_param_assert(nb > 0 && na >= 3 * nb);

    lmmp_fft_unbal_plan_t up;
    lmmp_fft_choose_unbal_plan_(&up, na, nb);
    if (up.use_single) {
        lmmp_mul_fft_(dst, numa, na, numb, nb);
        return;
    }

    mp_size_t h = up.sm.rn;
    mp_size_t sna = up.sna;
    mp_size_t q = na / sna;
    mp_size_t r = na % sna;

    /* q == 1 且尾块走无缓存：仅执行一次主块，直接无缓存双域算完再接尾块，免建计划。 */
    if (q == 1 && up.tail_mode == LMMP_FFT_TAIL_UNCACHED) {
        TEMP_DECL;
        mp_size_t limbs = LMMP_MAX(lmmp_fft_pair_limbs_(&up.sm, 0), lmmp_fft_pair_limbs_(&up.sf, 0));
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
    lmmp_mul_plan_t plan = ssa_dual_plan_create(&up.sm, &up.sf, numb, nb, LMMP_PLAN_FULL, 0);

    mp_size_t full_blocks = up.tail_mode == LMMP_FFT_TAIL_ABSORB ? q - 1 : q;
    lmmp_debug_assert(full_blocks >= 1);

    ssa_full_plan_exec_work(dst, numa, sna, NULL, 0, plan, tp, need);
    dst += sna;
    numa += sna;
    lmmp_copy(ws, dst, nb);

    for (mp_size_t i = 1; i < full_blocks; ++i) {
        ssa_full_plan_exec_work(dst, numa, sna, NULL, 0, plan, tp, need);
        if (lmmp_add_n_(dst, dst, ws, nb))
            lmmp_inc(dst + nb);
        dst += sna;
        numa += sna;
        lmmp_copy(ws, dst, nb);
    }

    if (up.tail_mode == LMMP_FFT_TAIL_ABSORB) {
        /* 末块拉长至 sna + r（<= 2*h），复用 plan 谱并以原 numb 低 r limb 补偿。 */
        lmmp_debug_assert(r > 0 && r <= nb && r <= h / 3);
        ssa_full_plan_exec_work(dst, numa, sna + r, numb, r, plan, tp, need);
        lmmp_mul_plan_free_(plan);
    } else if (up.tail_mode == LMMP_FFT_TAIL_MERSENNE) {
        /* r + nb <= h：单梅森谱即得精确线性积，写入 tp 再拷出防越界写 dst。 */
        lmmp_debug_assert(r > 0 && r + nb <= h);
        ssa_mersenne_exec_work(tp, numa, r, &up.sm, plan->u.ssa.m_spectrum, tp + (h + 1));
        lmmp_copy(dst, tp, r + nb);
        lmmp_mul_plan_free_(plan);
    } else if (up.tail_mode == LMMP_FFT_TAIL_DUAL) {
        lmmp_debug_assert(r > 0 && r + nb > h && r + nb < 2 * h);
        ssa_full_plan_exec_work(dst, numa, r, NULL, 0, plan, tp, need);
        lmmp_mul_plan_free_(plan);
    } else {
        lmmp_mul_plan_free_(plan);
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
