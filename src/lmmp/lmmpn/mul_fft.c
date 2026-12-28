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

/*
FIXME: 整理ssa的逻辑，部分函数需要补写注释
*/

LMMP_VECT_CONSERVATIVE

typedef struct {
    mp_size_t rn;        /* 模阶（limb） */
    mp_size_t k;         /* FFT 层数，K = 1 << k */
    mp_size_t M;         /* 每块比特数 = (rn * LIMB_BITS) >> k */
    mp_size_t n_bits;    /* 扩展系数比特长 n */
    mp_size_t lenw;      /* = n_bits / LIMB_BITS，nlen = lenw + 1 */
    mp_size_t rec_limbs; /* 点乘或平方递归工作区 limb 总数 */
    mp_ptr*   pfcb;      /* 指向同一独立块内的 K 个只读变换谱指针表 */
} lmmp_ssa_spec_t;

struct lmmp_mul_plan_s {
    mp_hlimb_t backend; /* lmmp_mul_backend_t */
    mp_hlimb_t kind;    /* lmmp_plan_kind_t */
    mp_size_t  nb;      /* 被缓存操作数原始 limb 长度 */
    mp_size_t  aux;     /* MULLO 存截断长度 n；MERSENNE 存预旋转量 rot */
    union {
        struct {
            lmmp_ssa_spec_t primary;   /* MERSENNE 单域，或 FULL/MULLO 的梅森域 */
            lmmp_ssa_spec_t secondary; /* 仅 FULL/MULLO 有效：费马域 */
            mp_ptr          comp_lo;   /* 缩短 MULLO 计划缓存的 numb 低 t limb，其余为 NULL */
        } ssa;
    } u;
};

static inline size_t lmmp_mul_plan_hdr_bytes_(void) {
    const size_t mask = LMMP_MAX_ALIGN - 1;
    return (sizeof(struct lmmp_mul_plan_s) + mask) & ~mask;
}

static inline mp_size_t ssa_spec_limbs_(const lmmp_ssa_spec_t* s) {
    mp_size_t nlen = s->lenw + 1;
    return nlen + ((nlen + 1) << s->k);
}

static void ssa_fermat_spec_init_(lmmp_ssa_spec_t* s, mp_size_t rn, int sqr) {
    mp_size_t N = rn * LIMB_BITS;
    mp_size_t k = lmmp_fft_best_k_(rn);
    mp_size_t K = ((mp_size_t)1) << k;
    lmmp_debug_assert(!(N & (K - 1)));
    mp_size_t M = N >> k;
    mp_size_t n = 2 * M + k + 2;
    n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
    n = (((n - 1) >> k) + 1) << k;

    s->rn = rn;
    s->k = k;
    s->M = M;
    s->n_bits = n;
    s->lenw = n / LIMB_BITS;
    s->rec_limbs = lmmp_fft_recurse_limbs_(s->lenw, !sqr);
    s->pfcb = NULL;
}

static void ssa_mersenne_spec_init_(lmmp_ssa_spec_t* s, mp_size_t rn, int sqr) {
    mp_size_t N = rn * LIMB_BITS;
    mp_size_t k = lmmp_fft_best_k_(rn);
    mp_size_t K = ((mp_size_t)1) << k;
    lmmp_debug_assert(!(N & (K - 1)));
    mp_size_t M = N >> k;
    mp_size_t n = 2 * M + k;
    n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
    n = (((n - 1) >> (k - 1)) + 1) << (k - 1);

    s->rn = rn;
    s->k = k;
    s->M = M;
    s->n_bits = n;
    s->lenw = n / LIMB_BITS;
    s->rec_limbs = lmmp_fft_recurse_limbs_(s->lenw, !sqr);
    s->pfcb = NULL;
}

static void ssa_extract_fermat_(lmmp_fft_ctx_t* ctx, mp_ptr* pfc, mp_srcptr src, mp_size_t sn,
                                const lmmp_ssa_spec_t* s) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t rest = sn * LIMB_BITS;
    for (mp_size_t i = 0; i < K; ++i) {
        pfc[i] = (mp_ptr)(pfc + K) + i * nlen;
        if (rest > 0) {
            mp_size_t coeflen = s->M + (i == K - 1);
            coeflen = LMMP_MIN(rest, coeflen);
            rest -= coeflen;
            lmmp_fft_extract_coef_(pfc[i], src, s->M * i, coeflen, s->lenw);
            if (i > 0)
                lmmp_fft_shl_coef_(ctx, pfc + i, i * s->n_bits >> s->k);
        } else {
            lmmp_zero(pfc[i], nlen);
        }
    }
    lmmp_fft_(ctx, pfc, s->k, s->n_bits >> (s->k - 1));
}

static void ssa_extract_mersenne_(lmmp_fft_ctx_t* ctx, mp_ptr* pfc, mp_srcptr src, mp_size_t sn,
                                  const lmmp_ssa_spec_t* s) {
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
    lmmp_fft_(ctx, pfc, s->k, s->n_bits >> (s->k - 1));
}

/**
 * @brief 费马变换乘法递归函数（单块分段线性游标）
 * @param pc1 第一操作数 FFT 系数指针数组
 * @param pc2 第二操作数 FFT 系数指针数组
 * @param K0 当前层 FFT 块数
 * @param rn 当前层系数 limb 长度
 * @param scratch 预分配的线性临时工作区起点
 */
static void lmmp_mul_fermat_recurse_(mp_ptr* pc1, mp_ptr* pc2, mp_size_t K0, mp_size_t rn, mp_ptr scratch) {
    if (rn < MUL_FFT_MODF_THRESHOLD) {
        mp_ptr temp_mul = scratch;
        for (mp_size_t i = 0; i < K0; ++i) {
            lmmp_mul_n_(temp_mul, pc1[i], pc2[i], rn + 1);
            mp_limb_t maxc = lmmp_sub_n_(pc1[i], temp_mul, temp_mul + rn, rn) + temp_mul[rn * 2];
            pc1[i][rn] = 0;
            lmmp_inc_1(pc1[i], maxc);
        }
    } else {
        mp_size_t N = rn * LIMB_BITS;
        mp_size_t k = lmmp_fft_best_k_(rn);
        mp_size_t K = ((mp_size_t)1) << k;
        lmmp_debug_assert(!(N & (K - 1)));
        mp_size_t M = N >> k;
        mp_size_t n = 2 * M + k + 2;

        n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
        n = (((n - 1) >> k) + 1) << k;

        mp_size_t lenw = n / LIMB_BITS;
        mp_size_t nlen = lenw + 1;
        mp_size_t level_limbs = (((nlen + 1) << (k + 1)) + nlen);

        lmmp_fft_ctx_t ctx;
        ctx.temp_coef = scratch;
        ctx.lenw = lenw;

        mp_ptr* pfca = (mp_ptr*)(scratch + nlen);
        for (mp_size_t i = 0; i < K; ++i) pfca[i] = (mp_ptr)(pfca + K) + i * nlen;
        mp_ptr* pfcb = pfca + ((nlen + 1) << k);
        for (mp_size_t i = 0; i < K; ++i) pfcb[i] = (mp_ptr)(pfcb + K) + i * nlen;
        mp_ptr next_scratch = scratch + level_limbs;

        for (mp_size_t j = 0; j < K0; ++j) {
            mp_ptr numa = pc1[j];
            mp_ptr numb = pc2[j];

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_fft_extract_coef_(pfca[i], numa, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_fft_shl_coef_(&ctx, pfca + i, i * n >> k);
            }
            lmmp_fft_(&ctx, pfca, k, n >> (k - 1));

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_fft_extract_coef_(pfcb[i], numb, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_fft_shl_coef_(&ctx, pfcb + i, i * n >> k);
            }
            lmmp_fft_(&ctx, pfcb, k, n >> (k - 1));

            lmmp_mul_fermat_recurse_(pfca, pfcb, K, lenw, next_scratch);

            lmmp_ifft_(&ctx, pfca, k, n >> (k - 1));

            lmmp_mul_fermat_recombine_(&ctx, numa, pfca, K, k, n, M, rn);
        }
    }
}

/* 平方从顶层到递归点乘都只保留一个变换谱。 */
static inline mp_size_t ssa_pair_limbs_(const lmmp_ssa_spec_t* s, int sqr) {
    return (s->lenw + 1) + ((s->lenw + 2) << (s->k + !sqr)) + s->rec_limbs;
}

/* 输入提取完毕后才写 dst，允许 dst 与任一输入同址。 */
static void ssa_pair_mul_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb,
                          const lmmp_ssa_spec_t* s, mp_ptr work, int fermat, int sqr) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t stride = (nlen + 1) << s->k;
    lmmp_fft_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    if (fermat)
        ssa_extract_fermat_(&ctx, pfca, numa, na, s);
    else
        ssa_extract_mersenne_(&ctx, pfca, numa, na, s);

    if (sqr) {
        lmmp_sqr_fermat_recurse_(pfca, K, s->lenw, work + nlen + stride);
    } else {
        mp_ptr* pfcb = pfca + stride;
        if (fermat)
            ssa_extract_fermat_(&ctx, pfcb, numb, nb, s);
        else
            ssa_extract_mersenne_(&ctx, pfcb, numb, nb, s);
        lmmp_mul_fermat_recurse_(pfca, pfcb, K, s->lenw, work + nlen + 2 * stride);
    }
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
    lmmp_ssa_spec_t s;
    ssa_fermat_spec_init_(&s, rn, 0);
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(ssa_pair_limbs_(&s, 0), mp_limb_t);
    ssa_pair_mul_(dst, numa, na, numb, nb, &s, work, 1, 0);
    TEMP_FREE;
}

void lmmp_mul_mersenne_fft_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_ssa_spec_t s;
    ssa_mersenne_spec_init_(&s, rn, 0);
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(ssa_pair_limbs_(&s, 0), mp_limb_t);
    ssa_pair_mul_(dst, numa, na, numb, nb, &s, work, 0, 0);
    TEMP_FREE;
}

static void ssa_fermat_exec_work_(mp_ptr dst, mp_srcptr numa, mp_size_t na, const lmmp_ssa_spec_t* s, mp_ptr work) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t a_limbs = ssa_spec_limbs_(s);

    lmmp_fft_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    ssa_extract_fermat_(&ctx, pfca, numa, na, s);
    lmmp_mul_fermat_recurse_(pfca, s->pfcb, K, s->lenw, work + a_limbs);
    lmmp_ifft_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    lmmp_mul_fermat_recombine_(&ctx, dst, pfca, K, s->k, s->n_bits, s->M, s->rn);

    if (dst[s->rn] && !lmmp_zero_q_(dst, s->rn)) {
        dst[s->rn] = 0;
        lmmp_dec(dst);
    }
}

static void ssa_mersenne_exec_work_(mp_ptr dst, mp_srcptr numa, mp_size_t na, const lmmp_ssa_spec_t* s, mp_ptr work) {
    mp_size_t K = ((mp_size_t)1) << s->k;
    mp_size_t nlen = s->lenw + 1;
    mp_size_t a_limbs = ssa_spec_limbs_(s);

    lmmp_fft_ctx_t ctx = {work, s->lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);

    ssa_extract_mersenne_(&ctx, pfca, numa, na, s);
    lmmp_mul_fermat_recurse_(pfca, s->pfcb, K, s->lenw, work + a_limbs);
    lmmp_ifft_(&ctx, pfca, s->k, s->n_bits >> (s->k - 1));
    lmmp_mul_mersenne_recombine_(&ctx, dst, pfca, K, s->k, s->M, s->rn);
}

void lmmp_mul_plan_free_(lmmp_mul_plan_t plan) {
    if (plan != NULL)
        lmmp_temp_free_independent(plan);
}

lmmp_mul_plan_t lmmp_mul_mersenne_plan_create_(mp_size_t rn, mp_srcptr numb, mp_size_t nb, mp_size_t rot) {
    lmmp_param_assert(rn > 0 && numb != NULL && nb > 0 && nb <= rn && rot < rn);
    lmmp_param_assert(lmmp_fft_next_size_(rn) == rn);

    lmmp_ssa_spec_t s;
    ssa_mersenne_spec_init_(&s, rn, 0);
    mp_size_t nlen = s.lenw + 1;
    mp_size_t spec_limbs = ssa_spec_limbs_(&s);
    size_t hdr_bytes = lmmp_mul_plan_hdr_bytes_();

    mp_byte_t* raw = (mp_byte_t*)lmmp_temp_alloc_independent(
        hdr_bytes + lmmp_alloc_bytes(spec_limbs, sizeof(mp_limb_t)));
    lmmp_mul_plan_t plan = (lmmp_mul_plan_t)raw;
    mp_ptr base = (mp_ptr)(raw + hdr_bytes);

    s.pfcb = (mp_ptr*)(base + nlen);
    lmmp_fft_ctx_t b_ctx = {base, s.lenw};

    if (rot == 0) {
        ssa_extract_mersenne_(&b_ctx, s.pfcb, numb, nb, &s);
    } else {
        TEMP_DECL;
        mp_ptr rotbuf = TALLOC_TYPE(rn, mp_limb_t);
        mp_size_t fn = LMMP_MIN(nb, rn - rot);
        lmmp_zero(rotbuf, rn);
        lmmp_copy(rotbuf + rot, numb, fn);
        if (nb > fn)
            lmmp_copy(rotbuf, numb + fn, nb - fn);
        ssa_extract_mersenne_(&b_ctx, s.pfcb, rotbuf, rn, &s);
        TEMP_FREE;
    }

    plan->backend = LMMP_MUL_BACKEND_SSA;
    plan->kind = LMMP_PLAN_MERSENNE;
    plan->nb = nb;
    plan->aux = rot;
    plan->u.ssa.primary = s;
    return plan;
}

void lmmp_mul_mersenne_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, lmmp_mul_plan_t plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL && na > 0);
    lmmp_debug_assert(plan->kind == LMMP_PLAN_MERSENNE);
    const lmmp_ssa_spec_t* s = &plan->u.ssa.primary;
    lmmp_param_assert(na <= s->rn);

    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(ssa_spec_limbs_(s) + s->rec_limbs, mp_limb_t);
    ssa_mersenne_exec_work_(dst, numa, na, s, work);
    TEMP_FREE;
}

/*
    令 K = 2^k。对齐到 j*K bit 时，费马域最多容纳 M = j*K/2 - ceil((k+2)/2) bit，
    此时梅森域也落在同一档。半模长 h = M*K/64 = j*period - guard (limb)。
    只尝试当前 k 和 k-1，且各自只取严格小于 n 的最大候选。
*/
mp_size_t lmmp_mul_fft_half_size_(mp_size_t n) {
    /* 补偿走 mullo_dc_ 时，其内部全乘比该阈值小，不能再选短模长。
       平方补偿也受此限制，更长的补偿直接指定标准半模长。 */
    if (n < MULLO_DC_THRESHOLD)
        return lmmp_fft_next_size_(n);

    mp_size_t k0 = lmmp_fft_best_k_(n);
    for (mp_size_t k = k0; k >= LOG2_LIMB_BITS && k + 1 >= k0; --k) {
        mp_size_t step = (mp_size_t)1 << (k - LOG2_LIMB_BITS);
        mp_size_t period = step << (k - 1);
        mp_size_t guard = ((k + 3) >> 1) * step;
        mp_size_t d = ((n - 1 + guard) & (period - 1)) + 1;
        /* 暂只取对齐区间的前半段。d <= n/7 保证 3t <= h，其中 t=2d，h=n-d。 */
        if (d <= period / 2 && d <= n / 7 && lmmp_fft_best_k_(n - d) == k)
            return n - d;
    }
    return lmmp_fft_next_size_(n);
}

static inline void ssa_fold_mersenne_(mp_ptr dst, mp_srcptr src, mp_size_t n, mp_size_t h) {
    if (lmmp_add_(dst, src, h, src + h, n - h))
        lmmp_inc(dst);
}

static inline void ssa_fold_fermat_(mp_ptr dst, mp_srcptr src, mp_size_t n, mp_size_t h) {
    dst[h] = 0;
    if (lmmp_sub_(dst, src, h, src + h, n - h))
        lmmp_inc(dst);
}

/* 两域复用 work。短模长乘法另用 [u+h,h+1] 依次保存第二个输入的两个余数。 */
static void lmmp_mul_fft_mods_(mp_ptr u, mp_ptr v, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb,
                               const lmmp_ssa_spec_t* sm, const lmmp_ssa_spec_t* sf, mp_ptr work, int sqr) {
    mp_size_t h = sm->rn;
    if (na > h)
        ssa_fold_mersenne_(u, numa, na, h);
    if (!sqr && nb > h)
        ssa_fold_mersenne_(u + h, numb, nb, h);
    ssa_pair_mul_(u, na > h ? u : numa, LMMP_MIN(na, h), nb > h ? u + h : numb, LMMP_MIN(nb, h),
                  sm, work, 0, sqr);

    if (na > h)
        ssa_fold_fermat_(v, numa, na, h);
    if (!sqr && nb > h)
        ssa_fold_fermat_(u + h, numb, nb, h);
    ssa_pair_mul_(v, na > h ? v : numa, na > h ? h + 1 : na, nb > h ? u + h : numb, nb > h ? h + 1 : nb,
                  sf, work, 1, sqr);
}

/* 两域半和 X，尚未扣除 X-V 的借位。B^h 在梅森域中等于 1。 */
static inline void ssa_half_sum_(mp_ptr x, mp_srcptr u, mp_srcptr v, mp_size_t h) {
    mp_limb_t cy = lmmp_shr1add_nc_(x, u, v, h, v[h]) << (LIMB_BITS - 1);
    x[h - 1] += cy;
    if (x[h - 1] < cy)
        lmmp_inc(x);
}

/**
 * @brief 从双域残差重构 [dst,nab]。短模长时 nab = 2*hn，结果是模 B^(2hn)-1 的余数。
 */
static void lmmp_mul_fft_crt_(mp_ptr dst, mp_ptr tp, mp_size_t hn, mp_size_t nab) {
    ssa_half_sum_(dst, dst, tp, hn);
    mp_limb_t cy;
    if (nab == 2 * hn) {
        cy = tp[hn] + lmmp_sub_n_(dst + hn, dst, tp, hn);
        lmmp_dec_1(dst, cy);
    } else {
        cy = lmmp_sub_n_(dst + hn, dst, tp, nab - hn);
        cy = tp[hn] + lmmp_sub_nc_(tp + nab - hn, dst + nab - hn, tp + nab - hn, 2 * hn - nab, cy);
        cy = lmmp_sub_1_(dst, dst, nab, cy);
    }
}

static inline int ssa_crt_borrow_(mp_srcptr x, mp_srcptr v, mp_size_t h) {
    return v[h] || lmmp_cmp_(x, v, h) < 0;
}

/* h > n 时用 u 保留完整的 X 以比较借位，其余情况直接写 dst。 */
static void ssa_low_crt_(mp_ptr dst, mp_ptr u, mp_srcptr v, mp_srcptr lo, mp_size_t n, mp_size_t h) {
    mp_ptr x = h > n ? u : dst;
    ssa_half_sum_(x, u, v, h);
    if (h >= n) {
        if (ssa_crt_borrow_(x, v, h))
            lmmp_sub_1_(dst, x, n, 1);
        else if (x != dst)
            lmmp_copy(dst, x, n);
        return;
    }

    /*
        高半 X-V 只有低 d=n-h 个 limb 属于输出。设 e=[X<V]，L=[lo,t]。
        CRT 和补偿合计扣除 e+q，其中 q=([x,t]-e-L) mod B^t。
        [x,t] 与 L 不等时大小关系直接决定借位；相等时 e+q 为 0 或 B^t，必须检查 e。
        先取出高半低段，再用 L 覆盖 [x,t]，借位只在剩余输出内传播。
    */
    mp_size_t d = n - h, t = 2 * d;
    int cmp = lmmp_cmp_(x, lo, t);
    int borrow = cmp < 0 || (cmp == 0 && ssa_crt_borrow_(x, v, h));
    lmmp_sub_n_(dst + h, x, v, d);
    lmmp_copy(dst, lo, t);
    if (borrow)
        lmmp_sub_1_(dst + t, dst + t, n - t, 1);
}

/*
    [dst,2h] = R = P mod (B^(2h)-1)，t = 2(n-h)。因 P <= (B^n-1)^2 < B^t (B^(2h)-1)，
    卷绕次数 q = (R-P) mod B^t 唯一。写入高段 q、低段 P mod B^t，再从中段扣除借位。
    借位非零时 q 必非零，传播不会越过 [dst,2n]。
*/
static void ssa_recover_product_(mp_ptr dst, mp_srcptr lo, mp_size_t h, mp_size_t t) {
    mp_limb_t borrow = lmmp_sub_n_(dst + 2 * h, dst, lo, t);
    lmmp_copy(dst, lo, t);
    if (borrow)
        lmmp_dec(dst + t);
}

static void ssa_compensate_(mp_ptr lo, mp_srcptr numa, mp_srcptr numb, mp_size_t t, mp_size_t avail);

/*
    h 由调用方指定。全积用 dst 存梅森余数，低半积用 [scratch,2*na]，允许 dst == scratch。
    仅补偿调用能提供更长的 scratch，尾部足够时同时容纳费马余数和两域共用的工作区。
*/
static void ssa_dual_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb,
                      mp_size_t h, mp_ptr scratch, mp_size_t scratch_limbs) {
    int sqr = na == nb && numa == numb;
    lmmp_ssa_spec_t sm, sf;
    ssa_mersenne_spec_init_(&sm, h, sqr);
    ssa_fermat_spec_init_(&sf, h, sqr);
    mp_size_t limbs = LMMP_MAX(ssa_pair_limbs_(&sm, sqr), ssa_pair_limbs_(&sf, sqr));
    mp_size_t need = h + 1 + limbs;
    lmmp_debug_assert(!scratch || (na == nb && scratch_limbs >= 2 * na));
    TEMP_DECL;
    mp_ptr v = scratch && scratch_limbs - 2 * na >= need ? scratch + 2 * na : TALLOC_TYPE(need, mp_limb_t);
    mp_ptr work = v + h + 1;
    mp_ptr u = scratch ? scratch : dst;
    lmmp_mul_fft_mods_(u, v, numa, na, numb, nb, &sm, &sf, work, sqr);

    mp_size_t t = 0;
    if (nb > h) {
        lmmp_debug_assert(na == nb && sm.lenw == sf.lenw);
        t = 2 * (na - h);
        lmmp_debug_assert(t > 0 && t < na && t <= h / 3 && limbs >= h);
    }
    if (scratch) {
        /* 低半积仍需 u 和 v，在覆盖输入前用空闲的 work 算完补偿。 */
        if (t)
            ssa_compensate_(work, numa, numb, t, limbs);
        ssa_low_crt_(dst, u, v, work, na, h);
    } else {
        lmmp_mul_fft_crt_(dst, v, h, LMMP_MIN(na + nb, 2 * h));
        if (t) {
            /* 全积 CRT 后可连同 v 一起复用。 */
            ssa_compensate_(v, numa, numb, t, need);
            ssa_recover_product_(dst, v, h, t);
        }
    }
    TEMP_FREE;
}

/* [lo,avail] 前 t 个 limb 放低积，余下至少 2t 个 limb 作工作区。
   分治低平方还会调用 mullo_dc_ 计算交叉项，故两种分治都要求
   t < MULLO_DC_THRESHOLD，保证内部全乘、平方不能再缩短。
   长补偿直接指定标准半模长，只做普通低半 CRT。 */
static void ssa_compensate_(mp_ptr lo, mp_srcptr numa, mp_srcptr numb, mp_size_t t, mp_size_t avail) {
    lmmp_debug_assert(t > 0 && t <= avail / 3);
    if (t >= MULLO_DC_THRESHOLD || (numa == numb && t >= SQRLO_DC_THRESHOLD))
        ssa_dual_(lo, numa, t, numb, t, lmmp_fft_next_size_(t), lo + t, avail - t);
    else if (numa == numb)
        lmmp_sqrlo_dc_(lo, numa, lo + t, t);
    else
        lmmp_mullo_dc_(lo, numa, numb, lo + t, t);
}

void lmmp_mul_fft_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(na > 0 && nb > 0);
    lmmp_param_assert(na >= nb);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL);
    mp_size_t h = na == nb ? lmmp_mul_fft_half_size_(na) : lmmp_fft_next_size_((na + nb + 1) >> 1);
    lmmp_assert(na + nb > h);
    ssa_dual_(dst, numa, na, numb, nb, h, NULL, 0);
}

void lmmp_sqr_fft_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(dst != NULL && numa != NULL);
    ssa_dual_(dst, numa, na, numa, na, lmmp_mul_fft_half_size_(na), NULL, 0);
}

void lmmp_mullo_fft_(mp_ptr dst, mp_srcptr numa, mp_srcptr numb, mp_size_t n, mp_ptr scratch) {
    lmmp_param_assert(n > 0);
    lmmp_param_assert(dst != NULL && numa != NULL && numb != NULL && scratch != NULL);
    ssa_dual_(dst, numa, n, numb, n, lmmp_mul_fft_half_size_(n), scratch, 2 * n);
}

static lmmp_mul_plan_t ssa_dual_plan_create_(mp_size_t hn, mp_srcptr numb, mp_size_t nb,
                                             lmmp_plan_kind_t kind, mp_size_t aux) {
    mp_size_t t = nb > hn ? 2 * (nb - hn) : 0;
    lmmp_debug_assert(t == 0 || (kind == LMMP_PLAN_MULLO && t < nb && t <= hn / 3));

    lmmp_ssa_spec_t sm, sf;
    ssa_mersenne_spec_init_(&sm, hn, 0);
    ssa_fermat_spec_init_(&sf, hn, 0);
    mp_size_t m_limbs = ssa_spec_limbs_(&sm);
    mp_size_t f_limbs = ssa_spec_limbs_(&sf);
    size_t hdr_bytes = lmmp_mul_plan_hdr_bytes_();

    mp_byte_t* raw = (mp_byte_t*)lmmp_temp_alloc_independent(
        hdr_bytes + lmmp_alloc_bytes(m_limbs + f_limbs + t, sizeof(mp_limb_t)));
    lmmp_mul_plan_t plan = (lmmp_mul_plan_t)raw;
    mp_ptr base = (mp_ptr)(raw + hdr_bytes);

    sm.pfcb = (mp_ptr*)(base + sm.lenw + 1);
    lmmp_fft_ctx_t m_ctx = {base, sm.lenw};
    mp_ptr fbase = base + m_limbs;
    sf.pfcb = (mp_ptr*)(fbase + sf.lenw + 1);
    lmmp_fft_ctx_t f_ctx = {fbase, sf.lenw};

    mp_ptr comp_lo = NULL;
    if (t != 0) {
        comp_lo = fbase + f_limbs;
        lmmp_copy(comp_lo, numb, t);
        TEMP_DECL;
        mp_ptr fold = TALLOC_TYPE(hn + 1, mp_limb_t);
        ssa_fold_mersenne_(fold, numb, nb, hn);
        ssa_extract_mersenne_(&m_ctx, sm.pfcb, fold, hn, &sm);
        ssa_fold_fermat_(fold, numb, nb, hn);
        ssa_extract_fermat_(&f_ctx, sf.pfcb, fold, hn + 1, &sf);
        TEMP_FREE;
    } else {
        ssa_extract_mersenne_(&m_ctx, sm.pfcb, numb, nb, &sm);
        ssa_extract_fermat_(&f_ctx, sf.pfcb, numb, nb, &sf);
    }

    plan->backend = LMMP_MUL_BACKEND_SSA;
    plan->kind = (mp_hlimb_t)kind;
    plan->nb = nb;
    plan->aux = aux;
    plan->u.ssa.primary = sm;
    plan->u.ssa.secondary = sf;
    plan->u.ssa.comp_lo = comp_lo;
    return plan;
}

lmmp_mul_plan_t lmmp_mul_fft_plan_create_(mp_size_t hn, mp_srcptr numb, mp_size_t nb) {
    lmmp_param_assert(hn > 0 && numb != NULL && nb > 0 && nb <= hn);
    lmmp_param_assert(lmmp_fft_next_size_(hn) == hn);
    return ssa_dual_plan_create_(hn, numb, nb, LMMP_PLAN_FULL, 0);
}

void lmmp_mul_fft_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_size_t na, lmmp_mul_plan_t plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && plan != NULL && na > 0);
    lmmp_debug_assert(plan->kind == LMMP_PLAN_FULL);
    const lmmp_ssa_spec_t* sm = &plan->u.ssa.primary;
    const lmmp_ssa_spec_t* sf = &plan->u.ssa.secondary;
    mp_size_t hn = sm->rn;
    lmmp_param_assert(na + plan->nb > hn && na + plan->nb <= 2 * hn);

    mp_size_t m_work = ssa_spec_limbs_(sm) + sm->rec_limbs;
    mp_size_t f_work = ssa_spec_limbs_(sf) + sf->rec_limbs;

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE((hn + 1) + LMMP_MAX(m_work, f_work), mp_limb_t);
    mp_ptr work = tp + (hn + 1);

    mp_srcptr amodm = numa;
    mp_size_t nam = na;
    if (na > hn) {
        if (lmmp_add_(dst, numa, hn, numa + hn, na - hn))
            lmmp_inc(dst);
        amodm = dst;
        nam = hn;
    }
    ssa_mersenne_exec_work_(dst, amodm, nam, sm, work);

    mp_srcptr amodp = numa;
    mp_size_t nap = na;
    if (na > hn) {
        tp[hn] = 0;
        if (lmmp_sub_(tp, numa, hn, numa + hn, na - hn))
            lmmp_inc(tp);
        amodp = tp;
        nap = hn + 1;
    }
    ssa_fermat_exec_work_(tp, amodp, nap, sf, work);

    lmmp_mul_fft_crt_(dst, tp, hn, na + plan->nb);
    TEMP_FREE;
}

lmmp_mul_plan_t lmmp_mullo_plan_create_(mp_srcptr numb, mp_size_t n) {
    lmmp_param_assert(numb != NULL && n > 0);
    mp_size_t hn = lmmp_mul_fft_half_size_(n);
    return ssa_dual_plan_create_(hn, numb, n, LMMP_PLAN_MULLO, n);
}

void lmmp_mullo_plan_exec_(mp_ptr dst, mp_srcptr numa, mp_ptr scratch, lmmp_mul_plan_t plan) {
    lmmp_param_assert(dst != NULL && numa != NULL && scratch != NULL && plan != NULL);
    lmmp_debug_assert(plan->kind == LMMP_PLAN_MULLO);
    const lmmp_ssa_spec_t* sm = &plan->u.ssa.primary;
    const lmmp_ssa_spec_t* sf = &plan->u.ssa.secondary;
    mp_size_t hn = sm->rn;
    mp_size_t n = plan->aux;

    mp_size_t m_work = ssa_spec_limbs_(sm) + sm->rec_limbs;
    mp_size_t f_work = ssa_spec_limbs_(sf) + sf->rec_limbs;
    mp_size_t work_limbs = LMMP_MAX(m_work, f_work);

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE((hn + 1) + work_limbs, mp_limb_t);
    mp_ptr work = tp + (hn + 1);

    mp_size_t t = n > hn ? 2 * (n - hn) : 0;
    if (t != 0) {
        lmmp_debug_assert(plan->u.ssa.comp_lo != NULL && t < n && t <= hn / 3 && work_limbs >= 3 * t);
        ssa_fold_mersenne_(scratch, numa, n, hn);
        ssa_mersenne_exec_work_(scratch, scratch, hn, sm, work);
        ssa_fold_fermat_(tp, numa, n, hn);
        ssa_fermat_exec_work_(tp, tp, hn + 1, sf, work);
        ssa_compensate_(work, numa, plan->u.ssa.comp_lo, t, work_limbs);
    } else {
        ssa_mersenne_exec_work_(scratch, numa, n, sm, work);
        ssa_fermat_exec_work_(tp, numa, n, sf, work);
    }
    ssa_low_crt_(dst, scratch, tp, t ? work : NULL, n, hn);
    TEMP_FREE;
}

void lmmp_mul_fft_unbalance_(
    mp_ptr    restrict  dst,
    mp_srcptr restrict numa,
    mp_size_t            na,
    mp_srcptr restrict numb,
    mp_size_t            nb
) {
    lmmp_param_assert(na >= 3 * nb);
    mp_size_t sna = 3 * nb;
    mp_size_t hn = lmmp_fft_next_size_((sna + nb + 1) >> 1);
    sna = (hn << 1) - 1 - nb;
    if (na < 2 * sna) {
        lmmp_mul_fft_(dst, numa, na, numb, nb);
        return;
    }

    TEMP_DECL;
    mp_ptr restrict ws = TALLOC_TYPE(nb, mp_limb_t);
    lmmp_mul_plan_t plan = lmmp_mul_fft_plan_create_(hn, numb, nb);
    lmmp_mul_fft_plan_exec_(dst, numa, sna, plan);
    dst += sna;
    numa += sna;
    na -= sna;
    lmmp_copy(ws, dst, nb);
    while (na >= sna) {
        lmmp_mul_fft_plan_exec_(dst, numa, sna, plan);
        if (lmmp_add_n_(dst, dst, ws, nb))
            lmmp_inc(dst + nb);
        dst += sna;
        numa += sna;
        na -= sna;
        lmmp_copy(ws, dst, nb);
    }
    lmmp_mul_plan_free_(plan);
    // remaining na < sna
    if (na >= nb)
        lmmp_mul_(dst, numa, na, numb, nb);
    else if (na > 0)
        lmmp_mul_(dst, numb, nb, numa, na);
    else  // na == 0
        lmmp_zero(dst, nb);
    if (lmmp_add_n_(dst, dst, ws, nb))
        lmmp_inc(dst + nb);
    TEMP_FREE;
}
