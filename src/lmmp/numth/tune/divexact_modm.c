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

#include <stdio.h>
#include <stdlib.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/simple.h"
#include "tune/params.h"

/*
Tune target: DIVEXACT_MERSENNE_THRESHOLD, DIVEXACT_MERSENNE_CACHE_THRESHOLD。
Dispatch: 精确除法的块循环按除数长度选择普通、梅森或带缓存的乘积。
Forced paths: 在同一完整入口绑定三档，每次调用内的块使用固定除数长度。
Equivalence: 对照路径使用相同输入。
Scoring: 在同一组点比较有序候选对。
Oracle: 验证强制路径所得商。
*/

/* divexact mu 主循环分块乘积 dp×qp 的三档算法（部分乘积，宽度 ~dn+1）：
   A=plain 直乘（dn<DIVEXACT_MERSENNE_THRESHOLD 且 dn<DIVEXACT_MERSENNE_CACHE_THRESHOLD）
   B=梅森分发不缓存（DIVEXACT_MERSENNE_THRESHOLD<=dn<DIVEXACT_MERSENNE_CACHE_THRESHOLD，
     m=mersenne_next_size(dn+1)）
   C=fft 缓存（dn>=DIVEXACT_MERSENNE_CACHE_THRESHOLD，m=fft_next_size(dn+1)，
     预旋转 D' 变换跨块复用）
   档位在 lmmp_divexact_mu_run_ 入口读一次、无自递归 ⟹ 绑定全网格干净、
   sub_n=0。部分乘积宽度 m>=dn+1，经 Hensel 已知低段恢复高 dn limb（推导见
   numth/divexact.c 的 mu_run_ 头注释），B/C 可行性无条件。每点直调
   lmmp_divexact_unbalance_，使两种形状均进入 mu 主循环
   （根分派可能对近平衡形状使用双向求商；
   binvert(dinv) 与块内 mullo 三路共同、对称计时）；输入构造与 oracle 同
   tune_numth_divexact。评分：DIVEXACT_MERSENNE 轴配 DIVEXACT_MERSENNE_CACHE
   默认、后者轴配前者默认各一维 + 按部署选择式
   dn>=c ? C : (dn>=m ? B : A) 求两阈值的二维联合 argmin。
   MULLO_DC_THRESHOLD（决定 use_lcache 的 in >= 阈值条件）不绑定：网格 in<=3dn/4+1<默认值 ⟹ mullo
   缓存恒不启用，与部署默认一致；MUL/SQR_MERSENNE_* 等内部阈值不绑定。 */
enum {
    MIN_DN = 128, MAX_DN = 4096, STEP_DN = 64, SHAPE_COUNT = 2,
    MRS_CAND_MIN = 64, MRS_CAND_MAX = 4096, MRS_CAND_STEP = 64,
    CACHE_CAND_MIN = 64, CACHE_CAND_MAX = 4096, CACHE_CAND_STEP = 64,
    MAX_NN = 4 * MAX_DN,
    MAX_POINTS = SHAPE_COUNT * ((MAX_DN - MIN_DN) / STEP_DN + 1)
};

typedef struct {
    mp_ptr dst;
    mp_srcptr np;
    mp_srcptr dp;
    mp_size_t nn;
    mp_size_t dn;
    mp_size_t bind_mrs;
    mp_size_t bind_cache;
} measure_context;

static void bind_thresholds(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_DIVEXACT_MERSENNE_THRESHOLD = context->bind_mrs;
    lmmp_tune_DIVEXACT_MERSENNE_CACHE_THRESHOLD = context->bind_cache;
}

static void reset_output(void* opaque) {
    measure_context* context = opaque;
    lmmp_zero(context->dst, context->nn - context->dn + 2);
}

static mp_limb_t call_entry(void* opaque) {
    measure_context* context = opaque;
    lmmp_divexact_unbalance_(context->dst, context->np, context->nn, context->dp, context->dn, NULL);
    return context->dst[0] ^ context->dst[context->nn - context->dn] ^ context->np[0];
}

/* 按绑定强制走不平衡路径，再与构造商 q 对拍 */
static int check_rung(measure_context* context, mp_srcptr q, mp_size_t qa, mp_size_t bind_mrs, mp_size_t bind_cache) {
    context->bind_mrs = bind_mrs;
    context->bind_cache = bind_cache;
    bind_thresholds(context);
    lmmp_zero(context->dst, context->nn - context->dn + 2);
    call_entry(context);
    return lmmp_cmp_(context->dst, q, qa) == 0 && context->dst[qa] == 0;
}

enum { SIZE_COUNT = (MAX_DN - MIN_DN) / STEP_DN + 1 };

typedef struct {
    mp_ptr storage;
    mp_ptr np_orig, q_ref, d_buf, dst;
    mp_size_t dn_grid[SIZE_COUNT];
    mp_size_t saved_mrs, saved_cache;
    bool thresholds_saved;
} tune_state;

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t stride = MAX_NN + 4;
    state->storage = alloc_limbs(3 * stride + MAX_DN + 4);
    if (state->storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->np_orig = state->storage;        /* [0, nn) 构造被除数 d*q */
    state->q_ref = state->storage + stride; /* [0, qa) 构造商 */
    state->d_buf = state->storage + 2 * stride;
    state->dst = state->d_buf + MAX_DN + 4;
    for (unsigned i = 0; i < SIZE_COUNT; ++i) state->dn_grid[i] = MIN_DN + (mp_size_t)i * STEP_DN;
    state->saved_mrs = lmmp_tune_DIVEXACT_MERSENNE_THRESHOLD;
    state->saved_cache = lmmp_tune_DIVEXACT_MERSENNE_CACHE_THRESHOLD;
    state->thresholds_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->thresholds_saved) {
        lmmp_tune_DIVEXACT_MERSENNE_THRESHOLD = state->saved_mrs;
        lmmp_tune_DIVEXACT_MERSENNE_CACHE_THRESHOLD = state->saved_cache;
    }
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_ladder(void* opaque, const lmmp_tune_options* options, mp_size_t dn, unsigned shape,
                          lmmp_tune_ladder_point* point) {
    tune_state* state = opaque;
    mp_ptr np_orig = state->np_orig;
    mp_ptr q_ref = state->q_ref;
    mp_ptr d_buf = state->d_buf;
    mp_ptr dst = state->dst;
    const mp_size_t nn = shape == 0 ? 2 * dn : 4 * dn;
    const mp_size_t qn = nn - dn + 1;
    const mp_size_t qa = qn - 1;
    const mp_size_t blocks = (qn - 1) / dn + 1;
    const mp_size_t in = (qn - 1) / blocks + 1;

    fill_random(q_ref, qa, (mp_limb_t)(options->seed + 8 * nn + dn));
    fill_random(d_buf, dn, (mp_limb_t)(options->seed + 8 * nn + dn + 1));
    d_buf[0] |= 1;
    if (qa >= dn)
        lmmp_mul_(np_orig, q_ref, qa, d_buf, dn);
    else
        lmmp_mul_(np_orig, d_buf, dn, q_ref, qa);

    measure_context ctx = {
        .dst = dst, .np = np_orig, .dp = d_buf, .nn = nn, .dn = dn,
        .bind_mrs = state->saved_mrs, .bind_cache = state->saved_cache};
    /* A=(dn+1,dn+1) B=(dn,dn+1) C=(dn,dn)：镜像 ms_mode 选择式强制档位 */
    const mp_size_t rung_mrs[3] = {dn + 1, dn, dn};
    const mp_size_t rung_cache[3] = {dn + 1, dn + 1, dn};
    /* 正确性：三档结果与构造商全等 */
    for (int rung = 0; rung < 3; ++rung) {
        if (!check_rung(&ctx, q_ref, qa, rung_mrs[rung], rung_cache[rung])) {
            fprintf(stderr, "rung result mismatch at dn=%llu shape=%u rung=%d\n", (unsigned long long)dn,
                    shape, rung);
            return EXIT_FAILURE;
        }
    }

    double* us = point->us;
    double mad[3];
    unsigned retries = 0;
    int all_stable = 1;
    lmmp_tune_bench bench = {
        .bind = bind_thresholds, .reset = reset_output, .call = call_entry, .context = &ctx};
    for (int rung = 0; rung < 3; ++rung) {
        ctx.bind_mrs = rung_mrs[rung];
        ctx.bind_cache = rung_cache[rung];
        unsigned r;
        if (!lmmp_tune_measure(&bench, options, &us[rung], &mad[rung], &r)) {
            fprintf(stderr, "measurement failed at dn=%llu shape=%u rung=%d\n", (unsigned long long)dn,
                    shape, rung);
            return EXIT_FAILURE;
        }
        if (r > retries)
            retries = r;
        if (mad[rung] > options->mad_limit)
            all_stable = 0;
    }
    lmmp_tune_verbosef(options, "%llu %llu %llu %llu %.6f %.6f %.6f %.6f %.6f %.6f %u %d\n", (unsigned long long)dn,
           (unsigned long long)nn, (unsigned long long)in, (unsigned long long)blocks, us[0], mad[0], us[1],
           mad[1], us[2], mad[2], retries, all_stable);

    point->stable = all_stable != 0;
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    const lmmp_tune_ladder_spec scan = {
        .sizes = state->dn_grid, .size_count = SIZE_COUNT, .shape_count = SHAPE_COUNT,
        .modm = {"DIVEXACT_MERSENNE_THRESHOLD", MRS_CAND_MIN, MRS_CAND_MAX,
                 MRS_CAND_STEP, state->saved_mrs},
        .cache = {"DIVEXACT_MERSENNE_CACHE_THRESHOLD", CACHE_CAND_MIN, CACHE_CAND_MAX,
                  CACHE_CAND_STEP, state->saved_cache},
        .cache_first = true, .measure = measure_ladder,
    };
    return lmmp_tune_run_ladder(&scan, options, progress, state);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"DIVEXACT_MERSENNE_THRESHOLD", (double)DIVEXACT_MERSENNE_THRESHOLD,
         (double)lmmp_tune_DIVEXACT_MERSENNE_THRESHOLD, false, false},
        {"DIVEXACT_MERSENNE_CACHE_THRESHOLD", (double)DIVEXACT_MERSENNE_CACHE_THRESHOLD,
         (double)lmmp_tune_DIVEXACT_MERSENNE_CACHE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_divexact_modm", .consumer = "Block product in lmmp_divexact_mu_run_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "MERSENNE 64..4096 step 64; CACHE 64..4096 step 64",
        .inputs = "dn=128..4096 step 64; nn=2*dn and nn=4*dn",
        .total_points = SHAPE_COUNT * SIZE_COUNT,
        .adaptive = true,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
