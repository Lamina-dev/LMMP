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

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/params.h"

/*
Tune target: SQRT_NEWTON_MODM_THRESHOLD。
Dispatch: 牛顿迭代各层按阈值选择普通平方、普通乘法或对应的梅森实现。
Forced paths: 先比较每层合法方案，再用完整入口与现值配对。
Equivalence: 对照路径使用相同输入。
Scoring: 完整入口比值按形状等权平均。
Oracle: 检查层内余数与牛顿结果。
*/

/* SQRT_NEWTON_MODM_THRESHOLD：lmmp_invsqrt_newton_ 每层残差链的两个决策（ir^2
   用梅森平方还是普通平方、ir^2*an 用梅森乘法还是普通乘法）共用的阈值。阈值在
   每层内部读取且带形状守卫（naz>=T、naz*8>=nsqr、mn<nsqr+naz），经完整函数无法
   干净强制，整函数耗时对它的依赖又只有百分之几 ⟹ 分两级测量。

   A 层内直测（提炼分派）：按真实尺寸栈逐层构造操作数（ir 顶 limb 为 1、an 取
   被开方数最高 naz 个 limb），把该层的两个决策提炼成显式阈值的方案
   (p1,p2)=(ir^2 梅森?, ir^2*an 梅森?)，复刻 lmmp_invsqrt_newton_ 的执行。候选 T
   在一层内只会落到至多 4 种方案，每种可达方案与全普通基线配对测量一次；任意
   候选的 T 相关代价即各层方案耗时之和（mul_n 与线性步与 T 无关）。每种方案先过
   残差恒等式：dp 与 ir^2*an 的全积模 B^nres 或模 B^mn-1 一致。

   B 整函数配对 deployed 扫描：lmmp_invsqrt_newton_ 绑定候选 T 与绑定现值交替
   计时，读数是相对现值的比值（候选等于现值的一对即 A/A 噪声底）；每个候选的
   输出过逆平方根恒等式 a*ir^2 <= B^(2ns+na) < a*(ir+2)^2（ir ∈ {I-1, I}，
   I = floor(sqrt(B^(2ns+na)/a))）。推荐值取 B 的平均比值
   argmin，A 给出机理分解与预测作交叉诊断。梅森乘法内部的各阈值保持默认。 */
enum {
    SHAPE_COUNT = 8,
    NR_MIN = 8,                              /* 只测 nr 不小于此值的层 */
    MAX_NS = 32768,
    MAX_NA = 2048,
    MAX_LAYERS = 32,
    PLAN_COUNT = 4,                          /* (p1,p2) 四种方案，索引 0 为全普通基线 */
    CAND_STEP = 32,                          /* T 候选 0..1024 步 32 */
    CAND_GRID = 1024 / CAND_STEP + 1,
    CAND_MAX = CAND_GRID + 3,                /* 另加 1280、现值、NEVER */
    NEVER_T = 1 << 20,
    MAX_MN = 4 * (MAX_NA + MAX_NS / 2 + 4)   /* mersenne_next_size(nres) 的宽松上界 */
};
static const mp_size_t shape_na[SHAPE_COUNT] = {16, 16, 16, 128, 64, 512, 256, 2048};
static const mp_size_t shape_ns[SHAPE_COUNT] = {512, 1024, 2048, 2048, 8192, 8192, 32768, 32768};

typedef struct {
    int p1, p2; /* 1=梅森 */
} layer_plan;

typedef struct {
    mp_ptr ir, an, xp, dp, sq, ref, fold;
    mp_size_t nr, naz, mn, nres;
    layer_plan plan;
} layer_context;

typedef struct {
    mp_ptr dstis, numa, sq, p, u, v, q;
    mp_size_t na, ns, bind;
} whole_context;

/* 镜像 lmmp_invsqrt_newton_ 的两个决策（阈值 t 显式传入） */
static layer_plan plan_layer(mp_size_t nr, mp_size_t naz, mp_size_t t) {
    const mp_size_t mn = lmmp_mersenne_next_size_(naz + nr + 1);
    layer_plan plan;
    plan.p1 = !(2 * t + mn >= 2 * nr + 1);
    const mp_size_t nsqr = plan.p1 ? mn : 2 * nr + 1;
    plan.p2 = !(naz < t || naz * 8 < nsqr || mn >= nsqr + naz);
    return plan;
}

static int plan_index(layer_plan plan) {
    return (plan.p1 << 1) | plan.p2;
}

/* 复刻 lmmp_invsqrt_newton_ 单层的 ir^2 与 ir^2*an 两步 */
static void run_layer(const layer_context* c) {
    const mp_size_t nr = c->nr, naz = c->naz, mn = c->mn;
    mp_ptr xp = c->xp, dp = c->dp;
    mp_size_t nsqr;
    int cmod;
    if (!c->plan.p1) {
        cmod = 0;
        lmmp_sqr_(xp, c->ir, nr + 1);
        nsqr = 2 * nr + 1;
    } else {
        cmod = 1;
        lmmp_sqr_mersenne_(xp, mn, c->ir, nr + 1);
        nsqr = mn;
    }
    if (!c->plan.p2) {
        if (cmod == 0)
            nsqr = LMMP_MIN(nsqr, c->nres);
        lmmp_mul_(dp, xp, nsqr, c->an, naz);
        if (cmod == 1) {
            if (lmmp_add_(dp, dp, mn, dp + mn, naz))
                lmmp_inc(dp);
        }
    } else {
        if (nsqr > mn) {  // cmod==0
            if (lmmp_add_(xp, xp, mn, xp + mn, nsqr - mn))
                lmmp_inc(xp);
            nsqr = mn;
        }
        lmmp_mul_mersenne_(dp, mn, xp, nsqr, c->an, naz);
    }
}

static void bind_noop(void* opaque) {
    (void)opaque;
}

static void reset_layer(void* opaque) {
    const layer_context* c = opaque;
    lmmp_zero(c->xp, 2 * c->nr + 1 > c->mn ? 2 * c->nr + 1 : c->mn);
    lmmp_zero(c->dp, c->mn);
}

static mp_limb_t call_layer(void* opaque) {
    const layer_context* c = opaque;
    run_layer(c);
    return c->dp[0] ^ c->dp[c->mn - 1];
}

/* 残差恒等式：dp 与 ir^2*an 的全积在各自表示（模 B^nres 或模 B^mn-1）下一致 */
static int check_layer(layer_context* c) {
    const mp_size_t nr = c->nr, naz = c->naz, mn = c->mn, l = 2 * nr + 1 + naz;
    lmmp_sqr_(c->sq, c->ir, nr + 1);
    lmmp_mul_(c->ref, c->sq, 2 * nr + 1, c->an, naz);
    reset_layer(c);
    run_layer(c);
    if (!(c->plan.p1 || c->plan.p2))
        return lmmp_cmp_(c->dp, c->ref, c->nres) == 0;
    lmmp_copy(c->fold, c->ref, mn);
    if (lmmp_add_(c->fold, c->fold, mn, c->ref + mn, l - mn))
        lmmp_inc(c->fold);
    return lmmp_cmp_(c->dp, c->fold, mn) == 0;
}

static void bind_whole(void* opaque) {
    whole_context* c = opaque;
    lmmp_tune_SQRT_NEWTON_MODM_THRESHOLD = c->bind;
}

static void reset_whole(void* opaque) {
    whole_context* c = opaque;
    lmmp_zero(c->dstis, c->ns + 1);
}

static mp_limb_t call_whole(void* opaque) {
    whole_context* c = opaque;
    lmmp_invsqrt_newton_(c->dstis, c->ns, c->numa, c->na);
    return c->dstis[0] ^ c->dstis[c->ns];
}

/* [x,len] 与 K=B^big 的精确比较：返回 -1/0/1（x<K / x==K / x>K）。
   K 仅 [big] 位为 1、其余为 0，故高于 big 的 limb 非零即 x>K，
   [big] 位 >1 亦 x>K，==1 时由低位 limb 是否全零定相等或大于 */
static int cmp_pow2_(mp_srcptr x, mp_size_t len, mp_size_t big) {
    for (mp_size_t i = big + 1; i < len; ++i)
        if (x[i] != 0)
            return 1;
    if (x[big] > 1)
        return 1;
    if (x[big] == 1) {
        for (mp_size_t i = 0; i < big; ++i)
            if (x[i] != 0)
                return 1;
        return 0;
    }
    return -1;
}

/* 逆平方根恒等式：a*ir^2 <= K=B^(2ns+na) < a*(ir+2)^2，按完整 limb 值比较，
   接受 ir ∈ {I-1, I}（I = floor(sqrt(K/a))），拒绝 I+1（下界失败）与 I-2（上界失败）。
   I=floor(sqrt(K/a)) 保证 a*(I+1)^2 > K 恒严格成立，故 ir=I-1 时 a*(ir+2)^2=a*(I+1)^2 > K，
   ir=I 时 a*(ir+2)^2=a*(I+2)^2 > K，上界 ir+2 对两个契约值都通过 */
static int check_invsqrt(const whole_context* c) {
    const mp_size_t na = c->na, ns = c->ns, big = 2 * ns + na;
    lmmp_sqr_(c->sq, c->dstis, ns + 1);                   /* ir^2，[0,2ns+2) */
    lmmp_mul_(c->p, c->sq, 2 * ns + 2, c->numa, na);      /* a*ir^2，[0,big+2) */
    if (cmp_pow2_(c->p, big + 2, big) > 0)
        return 0;  /* a*ir^2 > K */
    /* ir2 = ir+2，经精确平方与乘法得 q = a*(ir+2)^2 */
    lmmp_copy(c->v, c->dstis, ns + 1);
    lmmp_add_1_(c->v, c->v, ns + 1, 1);
    c->v[ns + 1] = lmmp_add_1_(c->v, c->v, ns + 1, 1);
    lmmp_sqr_(c->u, c->v, ns + 2);                        /* (ir+2)^2，[0,2ns+4) */
    if (na >= 2 * ns + 4)
        lmmp_mul_(c->q, c->numa, na, c->u, 2 * ns + 4);
    else
        lmmp_mul_(c->q, c->u, 2 * ns + 4, c->numa, na);   /* [0,big+4) */
    return cmp_pow2_(c->q, big + 4, big) > 0;  /* 须 a*(ir+2)^2 > K */
}

typedef struct {
    mp_ptr storage;
    mp_ptr numa, ir, an, xp, dp, fold, sq, ref, dstis, p, u, v, q;
    mp_size_t cand[CAND_MAX];
    int cand_count, cur_index;
    mp_size_t saved_t;
    double stage_a[SHAPE_COUNT][CAND_MAX];
    double ratio_b[SHAPE_COUNT][CAND_MAX];
    double whole_cur_us[SHAPE_COUNT];
    double whole_cur_ratio[SHAPE_COUNT];
    int whole_stable[SHAPE_COUNT][CAND_MAX];
    unsigned stable_points, unstable_points, layer_points;
    bool threshold_saved;
} tune_state;

static void build_candidates(tune_state* state) {
    state->saved_t = lmmp_tune_SQRT_NEWTON_MODM_THRESHOLD;
    state->cand_count = 0;
    for (int i = 0; i < CAND_GRID; ++i)
        state->cand[state->cand_count++] = (mp_size_t)i * CAND_STEP;
    const mp_size_t extra[3] = {1280, NEVER_T, state->saved_t};
    for (int e = 0; e < 3; ++e) {
        int at = state->cand_count;
        while (at > 0 && state->cand[at - 1] > extra[e]) --at;
        if (at > 0 && state->cand[at - 1] == extra[e]) continue;
        for (int i = state->cand_count; i > at; --i) state->cand[i] = state->cand[i - 1];
        state->cand[at] = extra[e];
        ++state->cand_count;
    }
    state->cur_index = -1;
    for (int t = 0; t < state->cand_count; ++t)
        if (state->cand[t] == state->saved_t) state->cur_index = t;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    build_candidates(state);
    /* 段长：numa、ir [nr+1]、an [naz]、xp/dp/fold [mn]、sq [max(2nr+2, 2ns+2)]、ref [2nr+1+naz]、
       dstis [ns+1]、p [big+2]、u [(ir+2)^2，2ns+4]、v [ir+2，ns+2]、q [big+4] */
    state->storage = alloc_limbs(MAX_NA + 4 + (MAX_NS / 2 + 4) + (MAX_NA + 4) + 3 * (MAX_MN + 8) +
                                 (2 * MAX_NS + 8) + (2 * MAX_NS + MAX_NA + 8) + (MAX_NS + 4) +
                                 4 * (2 * MAX_NS + MAX_NA + 8));
    if (state->storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->ir = state->numa + MAX_NA + 4;
    state->an = state->ir + MAX_NS / 2 + 4;
    state->xp = state->an + MAX_NA + 4;
    state->dp = state->xp + MAX_MN + 8;
    state->fold = state->dp + MAX_MN + 8;
    state->sq = state->fold + MAX_MN + 8;
    state->ref = state->sq + 2 * MAX_NS + 8;
    state->dstis = state->ref + 2 * MAX_NS + MAX_NA + 8;
    state->p = state->dstis + MAX_NS + 4;
    state->u = state->p + 2 * MAX_NS + MAX_NA + 8;
    state->v = state->u + 2 * MAX_NS + MAX_NA + 8;
    state->q = state->v + 2 * MAX_NS + MAX_NA + 8;
    state->threshold_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->threshold_saved) lmmp_tune_SQRT_NEWTON_MODM_THRESHOLD = state->saved_t;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_one_layer(const lmmp_tune_options* options, int s, mp_size_t na, mp_size_t ns,
                             const layer_context* ctx, const mp_size_t* cand, int cand_count,
                             double* stage_a, unsigned* stable_points, unsigned* unstable_points) {
    int plan_of[CAND_MAX], seen[PLAN_COUNT] = {0}, order[PLAN_COUNT], plans = 0;
    for (int t = 0; t < cand_count; ++t) {
        plan_of[t] = plan_index(plan_layer(ctx->nr, ctx->naz, cand[t]));
        if (!seen[plan_of[t]]) {
            seen[plan_of[t]] = 1;
            order[plans++] = plan_of[t];
        }
    }
    if (plans == 1) return EXIT_SUCCESS; /* 该层全部候选同走全普通，与 T 无关 */

    double plan_ratio[PLAN_COUNT] = {0}, base_sum = 0.0;
    int base_pairs = 0;
    layer_context base_ctx = *ctx;
    for (int k = 0; k < plans; ++k) {
        layer_context plan_ctx = *ctx;
        plan_ctx.plan.p1 = (order[k] >> 1) & 1;
        plan_ctx.plan.p2 = order[k] & 1;
        if (!check_layer(&plan_ctx)) {
            fprintf(stderr, "layer residue mismatch at shape=%d nr=%llu naz=%llu plan=(%d,%d)\n", s,
                    (unsigned long long)ctx->nr, (unsigned long long)ctx->naz, plan_ctx.plan.p1, plan_ctx.plan.p2);
            return EXIT_FAILURE;
        }
        if (order[k] == 0) continue;
        lmmp_tune_bench base_bench = {.bind = bind_noop, .reset = reset_layer, .call = call_layer, .context = &base_ctx};
        lmmp_tune_bench plan_bench = {.bind = bind_noop, .reset = reset_layer, .call = call_layer, .context = &plan_ctx};
        double base_us, base_mad, us, mad;
        unsigned retries;
        bool stable;
        if (!lmmp_tune_measure_pair(&base_bench, &plan_bench, options, &base_us, &base_mad, &us, &mad, &retries, &stable)) {
            fprintf(stderr, "layer measurement failed at shape=%d nr=%llu\n", s, (unsigned long long)ctx->nr);
            return EXIT_FAILURE;
        }
        if (stable) ++*stable_points;
        else ++*unstable_points;
        plan_ratio[order[k]] = us / base_us;
        base_sum += base_us;
        ++base_pairs;
    }
    /* 基线绝对耗时取各配对基线的均值，方案耗时 = 基线均值 × 配对比值 */
    const double base_us = base_sum / base_pairs;
    double plan_us[PLAN_COUNT];
    plan_us[0] = base_us;
    for (int idx = 1; idx < PLAN_COUNT; ++idx)
        plan_us[idx] = seen[idx] ? base_us * plan_ratio[idx] : 0.0;
    lmmp_tune_verbosef(options, "# layer shape=%d na=%llu ns=%llu nr=%llu naz=%llu mn=%llu base_us=%.6f", s,
                       (unsigned long long)na, (unsigned long long)ns, (unsigned long long)ctx->nr,
                       (unsigned long long)ctx->naz, (unsigned long long)ctx->mn, base_us);
    for (int idx = 1; idx < PLAN_COUNT; ++idx)
        if (seen[idx]) lmmp_tune_verbosef(options, " p%d%d_us=%.6f", (idx >> 1) & 1, idx & 1, plan_us[idx]);
    lmmp_tune_verbosef(options, "\n");
    for (int t = 0; t < cand_count; ++t) stage_a[t] += plan_us[plan_of[t]];
    return EXIT_SUCCESS;
}

static int measure_layers(const lmmp_tune_options* options, int s, mp_ptr numa, mp_size_t na,
                          mp_size_t ns, const mp_size_t* sizes, int count, const layer_context* workspace,
                          const mp_size_t* cand, int cand_count, double* stage_a,
                          unsigned* stable_points, unsigned* unstable_points) {
    for (int i = count - 1; i >= 0; --i) {
        const mp_size_t nr = i == count - 1 ? 2 : sizes[i + 1], na_layer = sizes[i];
        if (nr < NR_MIN) continue;
        const mp_size_t naz = na_layer < na ? na_layer : na, nres = naz + nr + 1;
        layer_context ctx = *workspace;
        ctx.an = numa + na - naz;
        ctx.nr = nr;
        ctx.naz = naz;
        ctx.mn = lmmp_mersenne_next_size_(nres);
        ctx.nres = nres;
        fill_random(ctx.ir, nr, (mp_limb_t)(options->seed + 31 * s + nr + naz));
        ctx.ir[nr] = 1;
        if (measure_one_layer(options, s, na, ns, &ctx, cand, cand_count, stage_a, stable_points, unstable_points) !=
            EXIT_SUCCESS)
            return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

/* 完整入口的复用须核对每一层，包括层内计时省略的小尺寸。 */
static int find_equivalent(const mp_size_t* sizes, int count, mp_size_t na, const mp_size_t* cand, int cand_count,
                           int trial, const bool* reusable) {
    for (int representative = 0; representative < cand_count; ++representative) {
        if (!reusable[representative])
            continue;
        bool same = true;
        for (int i = 0; i < count && same; ++i) {
            const mp_size_t nr = i + 1 < count ? sizes[i + 1] : 2;
            const mp_size_t naz = LMMP_MIN(na, sizes[i]);
            same = plan_index(plan_layer(nr, naz, cand[trial])) ==
                   plan_index(plan_layer(nr, naz, cand[representative]));
        }
        if (same)
            return representative;
    }
    return -1;
}

static int measure_whole(const lmmp_tune_options* options, lmmp_tune_progress* progress, int s,
                         const whole_context* workspace, const mp_size_t* sizes, int count, const mp_size_t* cand,
                         int cand_count, int cur_index, double* ratio_b, int* whole_stable,
                         double* whole_cur_us, double* whole_cur_ratio,
                         unsigned* stable_points, unsigned* unstable_points) {
    whole_context w = *workspace;
    const mp_size_t saved_t = cand[cur_index], na = w.na, ns = w.ns;
    bool reusable[CAND_MAX] = {false};
    for (int i = -1; i < cand_count; ++i) {
        if (i == cur_index)
            continue;
        const int t = i < 0 ? cur_index : i;
        const int prior = options->full_grid ? -1 :
            find_equivalent(sizes, count, na, cand, cand_count, t, reusable);
        if (prior >= 0) {
            ratio_b[t] = ratio_b[prior];
            whole_stable[t] = whole_stable[prior];
            lmmp_tune_verbosef(options, "equivalent shape=%d candidate=%llu measured_as=%llu\n",
                               s, (unsigned long long)cand[t], (unsigned long long)cand[prior]);
            continue;
        }
        w.bind = cand[t];
        bind_whole(&w);
        reset_whole(&w);
        call_whole(&w);
        const int ok = check_invsqrt(&w);
        lmmp_tune_SQRT_NEWTON_MODM_THRESHOLD = saved_t;
        if (!ok) {
            fprintf(stderr, "invsqrt identity mismatch at shape=%d T=%llu\n", s, (unsigned long long)cand[t]);
            return EXIT_FAILURE;
        }
        whole_context cur_ctx = w, cand_ctx = w;
        cur_ctx.bind = saved_t;
        lmmp_tune_bench cur_bench = {
            .bind = bind_whole, .reset = reset_whole, .call = call_whole, .context = &cur_ctx};
        lmmp_tune_bench cand_bench = {
            .bind = bind_whole, .reset = reset_whole, .call = call_whole, .context = &cand_ctx};
        double cur_us, cur_mad, c_us, c_mad;
        unsigned retries;
        bool stable;
        if (!lmmp_tune_measure_pair(&cur_bench, &cand_bench, options, &cur_us, &cur_mad, &c_us, &c_mad, &retries,
                                    &stable)) {
            fprintf(stderr, "whole measurement failed at shape=%d T=%llu\n", s, (unsigned long long)cand[t]);
            return EXIT_FAILURE;
        }
        lmmp_tune_SQRT_NEWTON_MODM_THRESHOLD = saved_t;
        if (stable)
            ++*stable_points;
        else
            ++*unstable_points;
        ratio_b[t] = c_us / cur_us;
        whole_stable[t] = stable;
        reusable[t] = stable;
        if (t == cur_index) {
            *whole_cur_us = cur_us;
            *whole_cur_ratio = stable ? ratio_b[t] : NAN;
        }
        lmmp_tune_progress_step(progress, "shape=%d T=%llu%s", s, (unsigned long long)cand[t],
                                stable ? "" : " unstable");
        lmmp_tune_verbosef(options, "B %d %llu %llu %llu %.6f %.6f %.6f %.6f %.6f %u %u\n", s, (unsigned long long)na,
               (unsigned long long)ns, (unsigned long long)cand[t], cur_us, cur_mad, c_us, c_mad, c_us / cur_us,
               retries, stable);
    }
    /* 先前不稳定的候选仍可使用后来取得的稳定等价读数。 */
    if (!options->full_grid) {
        for (int t = 0; t < cand_count; ++t) {
            if (whole_stable[t])
                continue;
            const int prior = find_equivalent(sizes, count, na, cand, cand_count, t, reusable);
            if (prior < 0)
                continue;
            ratio_b[t] = ratio_b[prior];
            whole_stable[t] = true;
            lmmp_tune_verbosef(options, "recovered shape=%d candidate=%llu measured_as=%llu\n",
                               s, (unsigned long long)cand[t], (unsigned long long)cand[prior]);
        }
    }
    return EXIT_SUCCESS;
}

static void report_results(const lmmp_tune_options* options, const mp_size_t* cand, int cand_count, int cur_index,
                           double stage_a[][CAND_MAX], double ratio_b[][CAND_MAX],
                           int whole_stable[][CAND_MAX], const double* whole_cur_us, const double* whole_cur_ratio,
                           unsigned stable_points, unsigned unstable_points, unsigned grid_points) {
    const mp_size_t saved_t = cand[cur_index];
    /* 汇总：B 的平均比值（相对现值的 deployed 超出）与 A 的平均预测比值 */
    double mean_ratio[CAND_MAX], mean_pred[CAND_MAX];
    int best = -1, best_pred = 0;
    int comparable[CAND_MAX];
    for (int t = 0; t < cand_count; ++t) {
        mean_ratio[t] = 0.0;
        mean_pred[t] = 0.0;
        comparable[t] = 1;
        for (int s = 0; s < SHAPE_COUNT; ++s) {
            comparable[t] &= whole_stable[s][t];
            mean_ratio[t] += ratio_b[s][t] / SHAPE_COUNT;
            mean_pred[t] += (stage_a[s][cur_index] > 0 ? stage_a[s][t] / stage_a[s][cur_index] : 1.0) / SHAPE_COUNT;
        }
        if (comparable[t] && (best < 0 || mean_ratio[t] < mean_ratio[best]))
            best = t;
        if (mean_pred[t] < mean_pred[best_pred])
            best_pred = t;
    }
    if (unstable_points > 0)
        lmmp_tune_verbosef(options, "# note: %u unstable measurement(s) excluded from scoring\n", unstable_points);
    lmmp_tune_verbosef(options, "# aa_noise_floor: shape na ns cur_us ratio_at_current\n");
    for (int s = 0; s < SHAPE_COUNT; ++s) {
        int bt = 0;
        for (int t = 1; t < cand_count; ++t)
            if (ratio_b[s][t] < ratio_b[s][bt])
                bt = t;
        lmmp_tune_verbosef(options, "# aa shape=%d na=%llu ns=%llu cur_us=%.6f aa_ratio=%.6f best_T=%llu best_ratio=%.6f "
               "pred_rel_at_best=%.6f\n",
               s, (unsigned long long)shape_na[s], (unsigned long long)shape_ns[s], whole_cur_us[s],
               whole_cur_ratio[s], (unsigned long long)cand[bt], ratio_b[s][bt],
               stage_a[s][cur_index] > 0 ? stage_a[s][bt] / stage_a[s][cur_index] : 1.0);
    }
    if (best < 0) {
        const lmmp_tune_result_1d report = {
            .reason = "no candidate has stable readings on all shapes",
            .stable_points = stable_points, .total_points = stable_points + unstable_points,
            .grid_points = grid_points,
        };
        lmmp_tune_print_result_1d(&report);
        return;
    }
    const double aa_deviation = lmmp_tune_aa_deviation(whole_cur_ratio, SHAPE_COUNT);
    const double flat_margin = fmax(0.005, aa_deviation);
    const double flat_limit = mean_ratio[best] + flat_margin;
    int flat_low = best, flat_high = best;
    while (flat_low > 0 && comparable[flat_low - 1] && mean_ratio[flat_low - 1] <= flat_limit)
        --flat_low;
    while (flat_high + 1 < cand_count && comparable[flat_high + 1] && mean_ratio[flat_high + 1] <= flat_limit)
        ++flat_high;
    for (int t = 0; t < cand_count; ++t)
        lmmp_tune_verbosef(options, "# badness candidate=%llu deployed_ratio=%.6f predicted_rel=%.6f\n", (unsigned long long)cand[t],
               mean_ratio[t], mean_pred[t]);
    lmmp_tune_verbosef(options, "# recommended=%llu deployed_ratio=%.6f\n", (unsigned long long)cand[best], mean_ratio[best]);
    lmmp_tune_verbosef(options, "# flat_range=%llu..%llu\n", (unsigned long long)cand[flat_low], (unsigned long long)cand[flat_high]);
    lmmp_tune_verbosef(options, "# predicted_best=%llu predicted_rel=%.6f\n", (unsigned long long)cand[best_pred], mean_pred[best_pred]);
    lmmp_tune_verbosef(options, "# current=%llu deployed_ratio=%.6f predicted_rel=%.6f\n", (unsigned long long)saved_t,
           mean_ratio[cur_index], mean_pred[cur_index]);
    lmmp_tune_verbosef(options, "# never=%llu deployed_ratio=%.6f\n", (unsigned long long)NEVER_T,
           mean_ratio[cand_count - 1]);
    lmmp_tune_verbosef(options, "# stable=%u unstable=%u\n", stable_points, unstable_points);
    char flat_metric[100];
    snprintf(flat_metric, sizeof(flat_metric), "within %.2f pp, observed A/A deviation %.2f pp",
             100.0 * flat_margin, 100.0 * aa_deviation);
    const lmmp_tune_result_1d report = {
        .name = "SQRT_NEWTON_MODM_THRESHOLD", .recommended = (double)cand[best], .current = (double)saved_t,
        .flat_low = (double)cand[flat_low], .flat_high = (double)cand[flat_high],
        .flat_metric = flat_metric, .stable_points = stable_points,
        .total_points = stable_points + unstable_points, .grid_points = grid_points,
        .at_boundary = best == 0 || best == cand_count - 1,
        .available = true,
    };
    lmmp_tune_print_result_1d(&report);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# stageA: # layer shape na ns nr naz mn base_us p10_us p01_us p11_us (p1=ir^2 mersenne, p2=ir^2*an mersenne)\n");
    lmmp_tune_verbosef(options, "# stageB: B shape na ns T cur_us cur_mad cand_us cand_mad ratio retries stable\n");

    const layer_context layer_ws = {
        .ir = state->ir, .xp = state->xp, .dp = state->dp, .sq = state->sq, .ref = state->ref, .fold = state->fold,
    };
    for (int s = 0; s < SHAPE_COUNT; ++s) {
        const mp_size_t na = shape_na[s], ns = shape_ns[s];
        fill_random(state->numa, na, (mp_limb_t)(options->seed + 97 * s + na + ns));
        mp_size_t sizes[MAX_LAYERS];
        int count = 0;
        for (mp_size_t n = ns; n > 2 && count < MAX_LAYERS; n = (n >> 1) + 1) sizes[count++] = n;
        for (int t = 0; t < state->cand_count; ++t) {
            state->stage_a[s][t] = 0.0;
            state->ratio_b[s][t] = 1.0;
            state->whole_stable[s][t] = 0;
        }
        state->whole_cur_us[s] = 0.0;
        state->whole_cur_ratio[s] = NAN;

        const unsigned before_layers = state->stable_points + state->unstable_points;
        if (measure_layers(options, s, state->numa, na, ns, sizes, count, &layer_ws, state->cand, state->cand_count,
                           state->stage_a[s], &state->stable_points, &state->unstable_points) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        state->layer_points += state->stable_points + state->unstable_points - before_layers;

        whole_context w = {.dstis = state->dstis, .numa = state->numa, .sq = state->sq, .p = state->p,
                           .u = state->u, .v = state->v, .q = state->q, .na = na, .ns = ns, .bind = 0};
        if (measure_whole(options, progress, s, &w, sizes, count, state->cand, state->cand_count, state->cur_index,
                          state->ratio_b[s], state->whole_stable[s], &state->whole_cur_us[s],
                          &state->whole_cur_ratio[s], &state->stable_points, &state->unstable_points) != EXIT_SUCCESS)
            return EXIT_FAILURE;
    }

    lmmp_tune_progress_finish(progress);
    report_results(options, state->cand, state->cand_count, state->cur_index, state->stage_a, state->ratio_b,
                   state->whole_stable, state->whole_cur_us, state->whole_cur_ratio, state->stable_points,
                   state->unstable_points, state->layer_points + SHAPE_COUNT * (unsigned)state->cand_count);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"SQRT_NEWTON_MODM_THRESHOLD", (double)SQRT_NEWTON_MODM_THRESHOLD,
         (double)lmmp_tune_SQRT_NEWTON_MODM_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_sqrt_modm", .consumer = "Per-layer residual chain in lmmp_invsqrt_newton_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "0..1024 step 32, plus 1280, current and never",
        .inputs = "8 (na,ns) shapes (na=16..2048, ns=512..32768); layer scan + whole-entry pairs",
        .adaptive = true,
        .limitation = "equivalent recursive plans share timing; use --full-grid to measure each candidate",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
