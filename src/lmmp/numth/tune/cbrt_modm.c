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

#include "impl/lmmp_macro.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/params.h"

/*
Tune target: CBRT_NEWTON_MODM_THRESHOLD。
Dispatch: 牛顿迭代各层按阈值选择精确截断链或梅森链。
Forced paths: 先比较每层合法方案，再用完整入口与现值配对。
Equivalence: 对照路径使用相同输入。
Scoring: 完整入口比值按形状等权平均。
Oracle: 检查层内余数与牛顿结果。
*/

/* CBRT_NEWTON_MODM_THRESHOLD：lmmp_invcbrt_newton_ 每层残差链的阈值。层内先由
   cmod 判别条件（mn+2T < 3nr+2 且 mn <= naz+3nr）决定整条链走梅森模乘还是精确截断，
   梅森链内 ir^2 与 ir^2*an 两个决策再受 T 与形状守卫约束，ir^2*an*ir 恒走梅森。
   阈值在每层内部读取且带形状守卫，经完整函数无法干净强制 ⟹ 分两级测量。

   A 层内直测（提炼分派）：按真实尺寸栈逐层构造操作数（ir 顶 limb 为 1、an 取
   被开方数最高 naz 个 limb），把该层的决策提炼成显式阈值的方案：0=精确截断链，
   1..4=梅森链 (p1,p2)=(ir^2 梅森?, ir^2*an 梅森?)，并复刻 lmmp_invcbrt_newton_
   的执行。候选 T 在一层内只会落到至多 5 种方案，每种可达方案与精确链基线配对
   测量一次；任意候选的 T 相关代价即各层方案耗时之和（dip 精确乘与线性步与 T
   无关）。每种方案先过残差恒等式：dp 与 an*ir^3 全积模 B^nres 或模 B^mn-1 一致。

   B 整函数配对 deployed 扫描：lmmp_invcbrt_newton_ 绑定候选 T 与绑定现值交替
   计时，读数是相对现值的比值（候选等于现值的一对即 A/A 噪声底）；每个候选的
   输出过逆立方根恒等式 a*ir^3 <= B^(3ns+na) < a*(ir+2)^3（ir ∈ {I-1, I}，
   I = floor(cbrt(B^(3ns+na)/a))）。推荐值取 B 在全体形状均稳定的候选上的
   平均比值 argmin，A 给出机理分解与预测作交叉诊断。梅森乘法内部的各阈值保持默认。 */
enum {
    SHAPE_COUNT = 8,
    NR_MIN = 8,                              /* 只测 nr 不小于此值的层 */
    MAX_NS = 32768,
    MAX_NA = 768,
    MAX_LAYERS = 32,
    PLAN_COUNT = 5,                          /* 0=精确链；1..4=梅森链 (p1,p2) */
    CAND_STEP = 32,                          /* T 候选 0..1024 步 32 */
    CAND_GRID = 1024 / CAND_STEP + 1,
    CAND_MAX = CAND_GRID + 3,                /* 另加 1280、现值、NEVER */
    NEVER_T = 1 << 20,
    MAX_MN = 4 * (MAX_NA + MAX_NS + 16),     /* mersenne_next_size(nres) 的宽松上界 */
    MAX_N = 3 * MAX_NS + MAX_NA              /* 逆立方根恒等式的位幂指数 */
};
static const mp_size_t shape_na[SHAPE_COUNT] = {12, 12, 12, 48, 48, 192, 192, 768};
static const mp_size_t shape_ns[SHAPE_COUNT] = {512, 1024, 2048, 2048, 8192, 8192, 32768, 32768};

typedef struct {
    int cmod; /* 1=梅森链 */
    int p1, p2; /* 1=梅森 */
} layer_plan;

typedef struct {
    mp_ptr ir, an, t2, w1, dp, sq, wr, ref, fold;
    mp_size_t nr, naz, mn, nres;
    layer_plan plan;
} layer_context;

typedef struct {
    mp_ptr dstis, numa, sq, cube, cube1, ir1, p, q;
    mp_size_t na, ns, bind;
} whole_context;

/* 镜像 lmmp_invcbrt_newton_ 的层内决策（阈值 t 显式传入） */
static layer_plan plan_layer(mp_size_t nr, mp_size_t naz, mp_size_t t) {
    const mp_size_t mn = lmmp_mersenne_next_size_(naz + 2 * nr + 2);
    layer_plan plan = {0, 0, 0};
    if (!(mn + 2 * t < 3 * nr + 2 && mn <= naz + 3 * nr))
        return plan;  // 精确截断链
    plan.cmod = 1;
    plan.p1 = !(2 * t + mn >= 2 * nr + 1);
    const mp_size_t nsqr = plan.p1 ? mn : 2 * nr + 2;
    plan.p2 = !(naz < t || naz * 8 < nsqr || mn >= nsqr + naz);
    return plan;
}

static int plan_index(layer_plan plan) {
    return plan.cmod ? 1 + ((plan.p1 << 1) | plan.p2) : 0;
}

static layer_plan plan_from_index(int idx) {
    layer_plan plan = {0, 0, 0};
    if (idx > 0) {
        plan.cmod = 1;
        plan.p1 = ((idx - 1) >> 1) & 1;
        plan.p2 = (idx - 1) & 1;
    }
    return plan;
}

/* 复刻 lmmp_invcbrt_newton_ 单层残差链：dp = an*ir^3 的模表示 */
static void run_layer(const layer_context* c) {
    const mp_size_t nr = c->nr, naz = c->naz, mn = c->mn, nres = c->nres;
    mp_size_t nsqr;
    if (!c->plan.cmod) {
        /* ---- 精确截断链：低 nres limb ---- */
        lmmp_sqr_(c->t2, c->ir, nr + 1);
        lmmp_mul_(c->w1, c->t2, 2 * nr + 2, c->an, naz);
        lmmp_mul_(c->dp, c->w1, nres, c->ir, nr + 1);
        return;
    }
    /* ---- 梅森链 ---- */
    if (!c->plan.p1) {
        lmmp_sqr_(c->t2, c->ir, nr + 1);
        nsqr = 2 * nr + 2;
    } else {
        lmmp_sqr_mersenne_(c->t2, mn, c->ir, nr + 1);
        nsqr = mn;
    }
    if (!c->plan.p2) {
        lmmp_mul_(c->w1, c->t2, nsqr, c->an, naz);
        if (nsqr + naz > mn) {
            if (lmmp_add_(c->w1, c->w1, mn, c->w1 + mn, nsqr + naz - mn))
                lmmp_inc(c->w1);
        }
    } else {
        lmmp_mul_mersenne_(c->w1, mn, c->t2, nsqr, c->an, naz);
    }
    lmmp_mul_mersenne_(c->dp, mn, c->w1, mn, c->ir, nr + 1);
}

static void bind_noop(void* opaque) {
    (void)opaque;
}

static void reset_layer(void* opaque) {
    const layer_context* c = opaque;
    lmmp_zero(c->t2, 2 * c->nr + 2 > c->mn ? 2 * c->nr + 2 : c->mn);
    lmmp_zero(c->w1, c->mn + c->naz);
    lmmp_zero(c->dp, c->plan.cmod ? c->mn : c->nres + c->nr + 1);
}

static mp_limb_t call_layer(void* opaque) {
    const layer_context* c = opaque;
    run_layer(c);
    return c->dp[0] ^ c->dp[c->nres - 1];
}

/* 残差恒等式：dp 与 an*ir^3 的全积在各自表示（模 B^nres 或模 B^mn-1）下一致 */
static int check_layer(layer_context* c) {
    const mp_size_t nr = c->nr, naz = c->naz, mn = c->mn, nres = c->nres, l = nres + nr + 1;
    lmmp_sqr_(c->sq, c->ir, nr + 1);
    lmmp_mul_(c->wr, c->sq, 2 * nr + 2, c->an, naz); /* an*ir^2，[0,nres) */
    lmmp_mul_(c->ref, c->wr, nres, c->ir, nr + 1);    /* an*ir^3，[0,l) */
    reset_layer(c);
    run_layer(c);
    if (!c->plan.cmod)
        return lmmp_cmp_(c->dp, c->ref, nres) == 0;
    lmmp_copy(c->fold, c->ref, mn);
    if (lmmp_add_(c->fold, c->fold, mn, c->ref + mn, l - mn))
        lmmp_inc(c->fold);
    return lmmp_cmp_(c->dp, c->fold, mn) == 0;
}

static void bind_whole(void* opaque) {
    whole_context* c = opaque;
    lmmp_tune_CBRT_NEWTON_MODM_THRESHOLD = c->bind;
}

static void reset_whole(void* opaque) {
    whole_context* c = opaque;
    lmmp_zero(c->dstis, c->ns + 1);
}

static mp_limb_t call_whole(void* opaque) {
    whole_context* c = opaque;
    lmmp_invcbrt_newton_(c->dstis, c->ns, c->numa, c->na);
    return c->dstis[0] ^ c->dstis[c->ns];
}

/* x^3：[sq,2len] = x^2，[cube,3len] = x^2*x */
static void cube_of(mp_ptr cube, mp_ptr sq, const mp_ptr x, mp_size_t len) {
    lmmp_sqr_(sq, x, len);
    lmmp_mul_(cube, sq, 2 * len, x, len);
}

/* 逆立方根恒等式：a*ir^3 <= K=B^(3ns+na) < a*(ir+2)^3，接受 ir ∈ {I-1, I}，
   拒绝 I+1（下界失败）与 I-2（上界失败） */
static int check_invcbrt(const whole_context* c) {
    const mp_size_t na = c->na, ns = c->ns, big = 3 * ns + na;
    cube_of(c->cube, c->sq, c->dstis, ns + 1);
    lmmp_mul_(c->p, c->cube, 3 * ns + 3, c->numa, na); /* a*ir^3，[0,big+3) */
    for (mp_size_t i = big; i < big + 3; ++i)
        if (c->p[i] != 0)
            return 0;
    lmmp_copy(c->ir1, c->dstis, ns + 1);
    lmmp_add_1_(c->ir1, c->ir1, ns + 1, 1);
    c->ir1[ns + 1] = lmmp_add_1_(c->ir1, c->ir1, ns + 1, 1); /* ir+2 */
    cube_of(c->cube1, c->sq, c->ir1, ns + 2);
    lmmp_mul_(c->q, c->cube1, 3 * ns + 6, c->numa, na); /* a*(ir+2)^3，[0,big+6) */
    for (mp_size_t i = big; i < big + 6; ++i)
        if (c->q[i] != 0)
            return 1;
    return 0;
}

typedef struct {
    mp_ptr storage;
    mp_ptr numa, ir, an, t2, fold, w1, dp, ref, sq, wr, dstis, cube, cube1, ir1, p, q;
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
    state->saved_t = lmmp_tune_CBRT_NEWTON_MODM_THRESHOLD;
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
    /* 段长：numa、ir [nr+1]、an [naz]、t2/fold [mn]、w1 [mn+naz]、dp/ref [mn]、sq [max(2nr+2,2ns+4)]、
       wr [nres]、dstis [ns+1]、cube/cube1 [3ns+6]、ir1 [ns+2]、p [big+3]、q [big+6] */
    LMMP_STATIC_ASSERT(MAX_MN + 8 > MAX_NA + 3 * (MAX_NS / 2 + 1) + 8, "dp segment must cover the exact chain");
    state->storage = alloc_limbs(MAX_NA + 4 + (MAX_NS / 2 + 4) + (MAX_NA + 4) + 4 * (MAX_MN + 8) +
                                 (MAX_MN + MAX_NA + 8) + (2 * MAX_NS + 8) + (MAX_NA + MAX_NS + 8) + (MAX_NS + 4) +
                                 2 * (3 * MAX_NS + 16) + (MAX_NS + 4) + (MAX_N + 8) + (MAX_N + 12));
    if (state->storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->ir = state->numa + MAX_NA + 4;
    state->an = state->ir + MAX_NS / 2 + 4;
    state->t2 = state->an + MAX_NA + 4;
    state->fold = state->t2 + MAX_MN + 8;
    state->w1 = state->fold + MAX_MN + 8;
    state->dp = state->w1 + MAX_MN + MAX_NA + 8;
    state->ref = state->dp + MAX_MN + 8;
    state->sq = state->ref + MAX_MN + 8;
    state->wr = state->sq + 2 * MAX_NS + 8;
    state->dstis = state->wr + MAX_NA + MAX_NS + 8;
    state->cube = state->dstis + MAX_NS + 4;
    state->cube1 = state->cube + 3 * MAX_NS + 16;
    state->ir1 = state->cube1 + 3 * MAX_NS + 16;
    state->p = state->ir1 + MAX_NS + 4;
    state->q = state->p + MAX_N + 8;
    state->threshold_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->threshold_saved) lmmp_tune_CBRT_NEWTON_MODM_THRESHOLD = state->saved_t;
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
    if (plans == 1) return EXIT_SUCCESS; /* 该层全部候选同走精确链，与 T 无关 */

    double plan_ratio[PLAN_COUNT] = {0}, base_sum = 0.0;
    int base_pairs = 0;
    layer_context base_ctx = *ctx;
    for (int k = 0; k < plans; ++k) {
        layer_context plan_ctx = *ctx;
        plan_ctx.plan = plan_from_index(order[k]);
        if (!check_layer(&plan_ctx)) {
            fprintf(stderr, "layer residue mismatch at shape=%d nr=%llu naz=%llu plan=%d\n", s,
                    (unsigned long long)ctx->nr, (unsigned long long)ctx->naz, order[k]);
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
    lmmp_tune_verbosef(options, "# layer shape=%d na=%llu ns=%llu nr=%llu naz=%llu mn=%llu exact_us=%.6f", s,
                       (unsigned long long)na, (unsigned long long)ns, (unsigned long long)ctx->nr,
                       (unsigned long long)ctx->naz, (unsigned long long)ctx->mn, base_us);
    for (int idx = 1; idx < PLAN_COUNT; ++idx)
        if (seen[idx]) lmmp_tune_verbosef(options, " m%d%d_us=%.6f", (idx - 1) >> 1, (idx - 1) & 1, plan_us[idx]);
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
        const mp_size_t naz = na_layer < na ? na_layer : na, nres = naz + 2 * nr + 2;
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
        const int ok = check_invcbrt(&w);
        lmmp_tune_CBRT_NEWTON_MODM_THRESHOLD = saved_t;
        if (!ok) {
            fprintf(stderr, "invcbrt identity mismatch at shape=%d T=%llu\n", s, (unsigned long long)cand[t]);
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
        lmmp_tune_CBRT_NEWTON_MODM_THRESHOLD = saved_t;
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

static void log_diagnostics(const lmmp_tune_options* options, const tune_state* state,
                            const double* mean_ratio, const double* mean_pred, const int* comparable, int best_pred) {
    if (options->verbose == NULL) return;
    if (state->unstable_points > 0)
        lmmp_tune_verbosef(options, "# note: %u unstable measurement(s) kept for diagnostics, excluded from recommendation\n",
                           state->unstable_points);
    lmmp_tune_verbosef(options, "# aa_noise_floor: shape na ns cur_us ratio_at_current best_T best_ratio predicted_rel_at_best\n");
    for (int s = 0; s < SHAPE_COUNT; ++s) {
        int bt = 0;
        for (int t = 1; t < state->cand_count; ++t)
            if (state->ratio_b[s][t] < state->ratio_b[s][bt]) bt = t;
        lmmp_tune_verbosef(options, "# aa shape=%d na=%llu ns=%llu cur_us=%.6f aa_ratio=%.6f best_T=%llu best_ratio=%.6f "
                           "pred_rel_at_best=%.6f\n",
                           s, (unsigned long long)shape_na[s], (unsigned long long)shape_ns[s], state->whole_cur_us[s],
                           state->whole_cur_ratio[s], (unsigned long long)state->cand[bt], state->ratio_b[s][bt],
                           state->stage_a[s][state->cur_index] > 0
                               ? state->stage_a[s][bt] / state->stage_a[s][state->cur_index]
                               : 1.0);
    }
    for (int t = 0; t < state->cand_count; ++t)
        lmmp_tune_verbosef(options, "# badness candidate=%llu deployed_ratio=%.6f predicted_rel=%.6f comparable=%d\n",
                           (unsigned long long)state->cand[t], mean_ratio[t], mean_pred[t], comparable[t]);
    lmmp_tune_verbosef(options, "# predicted_best=%llu predicted_rel=%.6f\n",
                       (unsigned long long)state->cand[best_pred], mean_pred[best_pred]);
    lmmp_tune_verbosef(options, "# stable=%u unstable=%u\n", state->stable_points, state->unstable_points);
}

static void report_results(const lmmp_tune_options* options, const tune_state* state, unsigned grid_points) {
    double mean_ratio[CAND_MAX], mean_pred[CAND_MAX];
    int comparable[CAND_MAX];
    int best = -1, best_pred = 0;
    for (int t = 0; t < state->cand_count; ++t) {
        mean_ratio[t] = 0.0;
        mean_pred[t] = 0.0;
        comparable[t] = 1;
        for (int s = 0; s < SHAPE_COUNT; ++s) {
            if (!state->whole_stable[s][t]) comparable[t] = 0;
            mean_ratio[t] += state->ratio_b[s][t] / SHAPE_COUNT;
            mean_pred[t] += (state->stage_a[s][state->cur_index] > 0
                                 ? state->stage_a[s][t] / state->stage_a[s][state->cur_index]
                                 : 1.0) /
                            SHAPE_COUNT;
        }
        if (comparable[t] && (best < 0 || mean_ratio[t] < mean_ratio[best])) best = t;
        if (mean_pred[t] < mean_pred[best_pred]) best_pred = t;
    }
    log_diagnostics(options, state, mean_ratio, mean_pred, comparable, best_pred);
    if (best < 0) {
        const lmmp_tune_result_1d report = {
            .reason = "no candidate has stable readings on all shapes",
            .stable_points = state->stable_points, .total_points = state->stable_points + state->unstable_points,
            .grid_points = grid_points,
        };
        lmmp_tune_print_result_1d(&report);
        return;
    }
    const double aa_deviation = lmmp_tune_aa_deviation(state->whole_cur_ratio, SHAPE_COUNT);
    const double flat_margin = fmax(0.005, aa_deviation);
    const double flat_limit = mean_ratio[best] + flat_margin;
    int flat_low = best, flat_high = best;
    while (flat_low > 0 && comparable[flat_low - 1] && mean_ratio[flat_low - 1] <= flat_limit) --flat_low;
    while (flat_high + 1 < state->cand_count && comparable[flat_high + 1] && mean_ratio[flat_high + 1] <= flat_limit)
        ++flat_high;
    lmmp_tune_verbosef(options, "# recommended=%llu deployed_ratio=%.6f\n", (unsigned long long)state->cand[best],
                       mean_ratio[best]);
    lmmp_tune_verbosef(options, "# flat_range=%llu..%llu\n", (unsigned long long)state->cand[flat_low],
                       (unsigned long long)state->cand[flat_high]);
    lmmp_tune_verbosef(options, "# current=%llu deployed_ratio=%.6f predicted_rel=%.6f\n",
                       (unsigned long long)state->saved_t, mean_ratio[state->cur_index], mean_pred[state->cur_index]);
    lmmp_tune_verbosef(options, "# never=%llu deployed_ratio=%.6f\n", (unsigned long long)NEVER_T,
                       mean_ratio[state->cand_count - 1]);
    char flat_metric[100];
    snprintf(flat_metric, sizeof(flat_metric), "within %.2f pp, observed A/A deviation %.2f pp",
             100.0 * flat_margin, 100.0 * aa_deviation);
    const lmmp_tune_result_1d report = {
        .name = "CBRT_NEWTON_MODM_THRESHOLD", .recommended = (double)state->cand[best],
        .current = (double)state->saved_t, .flat_low = (double)state->cand[flat_low],
        .flat_high = (double)state->cand[flat_high], .flat_metric = flat_metric,
        .stable_points = state->stable_points, .total_points = state->stable_points + state->unstable_points,
        .grid_points = grid_points, .at_boundary = best == 0 || best == state->cand_count - 1, .available = true,
    };
    lmmp_tune_print_result_1d(&report);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# stageA: # layer shape na ns nr naz mn exact_us m00_us m01_us m10_us m11_us (mersenne chain; p1=ir^2 mersenne, "
                       "p2=ir^2*an mersenne)\n");
    lmmp_tune_verbosef(options, "# stageB: B shape na ns T cur_us cur_mad cand_us cand_mad ratio retries stable\n");

    const layer_context layer_ws = {.ir = state->ir, .t2 = state->t2, .w1 = state->w1, .dp = state->dp,
                                    .sq = state->sq, .wr = state->wr, .ref = state->ref, .fold = state->fold};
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

        whole_context w = {.dstis = state->dstis, .numa = state->numa, .sq = state->sq, .cube = state->cube,
                           .cube1 = state->cube1, .ir1 = state->ir1, .p = state->p, .q = state->q,
                           .na = na, .ns = ns, .bind = 0};
        if (measure_whole(options, progress, s, &w, sizes, count, state->cand, state->cand_count, state->cur_index,
                          state->ratio_b[s], state->whole_stable[s], &state->whole_cur_us[s],
                          &state->whole_cur_ratio[s], &state->stable_points, &state->unstable_points) != EXIT_SUCCESS)
            return EXIT_FAILURE;
    }

    lmmp_tune_progress_finish(progress);
    report_results(options, state, state->layer_points + SHAPE_COUNT * (unsigned)state->cand_count);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"CBRT_NEWTON_MODM_THRESHOLD", (double)CBRT_NEWTON_MODM_THRESHOLD,
         (double)lmmp_tune_CBRT_NEWTON_MODM_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_cbrt_modm", .consumer = "Per-layer residual chain in lmmp_invcbrt_newton_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "0..1024 step 32, plus 1280, current and never",
        .inputs = "8 (na,ns) shapes (na=12..768, ns=512..32768); layer scan + whole-entry pairs",
        .adaptive = true,
        .limitation = "equivalent recursive plans share timing; use --full-grid to measure each candidate",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
