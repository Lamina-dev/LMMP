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
Tune target: BINVERT_UNBALANCE_MODM_THRESHOLD, BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD。
Dispatch: 不平衡模逆在块更新中按短操作数长度选择普通乘积、梅森乘积或带缓存的梅森乘积。
Forced paths: 在完整入口绑定三档，固定 na 使所有块走同一档。
Equivalence: 对照路径使用相同输入。
Scoring: 在同一组点比较有序候选对。
Oracle: 低位乘积验证模逆恒等式。
*/

/* binvert unbalance 主循环 k 更新的三档梯子（梯级尺寸恒为 na；判序与生产分派一致，
   MODM 先判：na<BINVERT_UNBALANCE_MODM_THRESHOLD 时 CACHE 不参与）：
   A=plain 直乘（na<BINVERT_UNBALANCE_MODM_THRESHOLD）
   B=梅森分发不缓存（na>=BINVERT_UNBALANCE_MODM_THRESHOLD 且
     na<BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD，m=mersenne_next_size((2na+1)>>1)）
   C=fft 缓存（na>=BINVERT_UNBALANCE_MODM_THRESHOLD 且
     na>=BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD，m=fft_next_size((2na+1)>>1)，
     预旋转 D' 变换跨块复用）
   档位在循环体内按 na 读取，一次调用内所有块同尺寸、无自递归 ⟹ 绑定全网格
   干净、sub_n=0。每点经完整 lmmp_binvert_ 入口三路测量（根分派绑
   BINVERT_UNBALANCE_SLOPE_THRESHOLD=1 固定走 unbalance）；binvert_n_dc_(na)
   前缀与 binvert_mulhi_ 每调用恰一次、三路对称共同计时；分块乘积的 mullo 走
   MULLO_DC_THRESHOLD（不绑定），网格 na<=2048<默认值 ⟹ 恒走 mullo_dc_，
   与部署一致。输入奇底数 [numa,na]，oracle=恒等式 a*x == 1 (mod B^n)。
   评分：MODM 轴配 CACHE 默认、CACHE 轴配 MODM 默认各一维 + 按部署选择式
   na<m ? A : (na>=c ? C : B) 求两阈值的二维联合 argmin。 */
enum {
    MIN_NA = 8, MAX_NA = 2048,
    /* 网格三段：8..256 步 8（A|B 边界细扫）、272..1024 步 16、1088..2048 步 32 */
    SEG1_LO = 8, SEG1_HI = 256, SEG1_STEP = 8,
    SEG2_LO = 272, SEG2_HI = 1024, SEG2_STEP = 16,
    SEG3_LO = 1088, SEG3_HI = 2048, SEG3_STEP = 32,
    SHAPE_COUNT = 2,
    MAX_SHAPE_K = 6, /* 最大形状 n=6na */
    MODM_CAND_MIN = 8, MODM_CAND_MAX = 512, MODM_CAND_STEP = 8,
    CACHE_CAND_MIN = 256, CACHE_CAND_MAX = 2048, CACHE_CAND_STEP = 32,
    MAX_N = MAX_SHAPE_K * MAX_NA,
    MAX_POINTS = SHAPE_COUNT * ((SEG1_HI - SEG1_LO) / SEG1_STEP + 1 + (SEG2_HI - SEG2_LO) / SEG2_STEP + 1 +
                                (SEG3_HI - SEG3_LO) / SEG3_STEP + 1)
};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na;
    mp_size_t n;
    mp_size_t bind_modm;
    mp_size_t bind_cache;
} measure_context;

static void bind_thresholds(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = 1;
    lmmp_tune_BINVERT_UNBALANCE_MODM_THRESHOLD = context->bind_modm;
    lmmp_tune_BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD = context->bind_cache;
}

static void reset_output(void* opaque) {
    measure_context* context = opaque;
    lmmp_zero(context->dst, context->n);
}

static mp_limb_t call_entry(void* opaque) {
    measure_context* context = opaque;
    lmmp_binvert_(context->dst, context->numa, context->na, context->n);
    return context->dst[0] ^ context->dst[context->n - 1];
}

/* 恒等式 oracle：a 补零到 n 后与 x 全乘，a*x == 1 (mod B^n) */
static int check_inverse(mp_srcptr numa, mp_size_t na, mp_srcptr x, mp_size_t n, mp_ptr pad, mp_ptr prod) {
    lmmp_copy(pad, numa, na);
    lmmp_zero(pad + na, n - na);
    lmmp_mul_(prod, pad, n, x, n);
    if (prod[0] != 1)
        return 0;
    for (mp_size_t i = 1; i < n; ++i)
        if (prod[i] != 0)
            return 0;
    return 1;
}

/* 按绑定强制跑完整入口并做恒等式校验 */
static int check_rung(measure_context* context, mp_size_t bind_modm, mp_size_t bind_cache, mp_ptr pad, mp_ptr prod) {
    context->bind_modm = bind_modm;
    context->bind_cache = bind_cache;
    bind_thresholds(context);
    lmmp_zero(context->dst, context->n);
    lmmp_binvert_(context->dst, context->numa, context->na, context->n);
    return check_inverse(context->numa, context->na, context->dst, context->n, pad, prod);
}

typedef struct {
    mp_ptr storage;
    mp_ptr numa, dst, pad, prod;
    mp_size_t na_grid[MAX_POINTS];
    unsigned na_count;
    mp_size_t saved_modm, saved_cache, saved_slope;
    bool thresholds_saved;
} tune_state;

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->na_count = 0;
    for (mp_size_t na = SEG1_LO; na <= SEG1_HI; na += SEG1_STEP) state->na_grid[state->na_count++] = na;
    for (mp_size_t na = SEG2_LO; na <= SEG2_HI; na += SEG2_STEP) state->na_grid[state->na_count++] = na;
    for (mp_size_t na = SEG3_LO; na <= SEG3_HI; na += SEG3_STEP) state->na_grid[state->na_count++] = na;

    state->storage = alloc_limbs(MAX_NA + 4 + 3 * (MAX_N + 4) + 2 * MAX_N + 4);
    if (state->storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->numa = state->storage;        /* [0, na) 奇底数 */
    state->dst = state->storage + MAX_NA + 4; /* [0, n) 逆元 */
    state->pad = state->dst + MAX_N + 4; /* 恒等式校验：底数补零到 n */
    state->prod = state->pad + MAX_N + 4; /* 恒等式校验：全积 2n */
    state->saved_modm = lmmp_tune_BINVERT_UNBALANCE_MODM_THRESHOLD;
    state->saved_cache = lmmp_tune_BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD;
    state->saved_slope = lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD;
    state->thresholds_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->thresholds_saved) {
        lmmp_tune_BINVERT_UNBALANCE_MODM_THRESHOLD = state->saved_modm;
        lmmp_tune_BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD = state->saved_cache;
        lmmp_tune_BINVERT_UNBALANCE_SLOPE_THRESHOLD = state->saved_slope;
    }
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_ladder(void* opaque, const lmmp_tune_options* options, mp_size_t na, unsigned shape,
                          lmmp_tune_ladder_point* point) {
    tune_state* state = opaque;
    mp_ptr numa = state->numa;
    mp_ptr dst = state->dst;
    mp_ptr pad = state->pad;
    mp_ptr prod = state->prod;
    const mp_size_t n = shape == 0 ? 3 * na : 6 * na;
    const mp_size_t blocks = n / na - 2; /* 循环块数（n=k*na 时 k-2 块，另有末块 mullo） */

    fill_random(numa, na, (mp_limb_t)(options->seed + 8 * n + na));
    numa[0] |= 1;

    measure_context ctx = {
        .dst = dst, .numa = numa, .na = na, .n = n,
        .bind_modm = state->saved_modm, .bind_cache = state->saved_cache};
    /* A=(na+1,na+1) B=(na,na+1) C=(na,na)：镜像 k 更新选择式强制档位 */
    const mp_size_t rung_modm[3] = {na + 1, na, na};
    const mp_size_t rung_cache[3] = {na + 1, na + 1, na};
    /* 正确性：三档均满足 a*x == 1 (mod B^n) */
    for (int rung = 0; rung < 3; ++rung) {
        if (!check_rung(&ctx, rung_modm[rung], rung_cache[rung], pad, prod)) {
            fprintf(stderr, "inverse identity mismatch at na=%llu shape=%u rung=%d\n",
                    (unsigned long long)na, shape, rung);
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
        ctx.bind_modm = rung_modm[rung];
        ctx.bind_cache = rung_cache[rung];
        unsigned r;
        if (!lmmp_tune_measure(&bench, options, &us[rung], &mad[rung], &r)) {
            fprintf(stderr, "measurement failed at na=%llu shape=%u rung=%d\n", (unsigned long long)na,
                    shape, rung);
            return EXIT_FAILURE;
        }
        if (r > retries)
            retries = r;
        if (mad[rung] > options->mad_limit)
            all_stable = 0;
    }
    lmmp_tune_verbosef(options, "%llu %llu %llu %.6f %.6f %.6f %.6f %.6f %.6f %u %d\n", (unsigned long long)na,
           (unsigned long long)n, (unsigned long long)blocks, us[0], mad[0], us[1], mad[1], us[2], mad[2],
           retries, all_stable);

    point->stable = all_stable != 0;
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    const lmmp_tune_ladder_spec scan = {
        .sizes = state->na_grid, .size_count = state->na_count, .shape_count = SHAPE_COUNT,
        .modm = {"BINVERT_UNBALANCE_MODM_THRESHOLD", MODM_CAND_MIN, MODM_CAND_MAX,
                 MODM_CAND_STEP, state->saved_modm},
        .cache = {"BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD", CACHE_CAND_MIN, CACHE_CAND_MAX,
                  CACHE_CAND_STEP, state->saved_cache},
        .cache_first = false, .measure = measure_ladder,
    };
    return lmmp_tune_run_ladder(&scan, options, progress, state);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"BINVERT_UNBALANCE_MODM_THRESHOLD", (double)BINVERT_UNBALANCE_MODM_THRESHOLD,
         (double)lmmp_tune_BINVERT_UNBALANCE_MODM_THRESHOLD, false, false},
        {"BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD", (double)BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD,
         (double)lmmp_tune_BINVERT_UNBALANCE_MODM_CACHE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_binvert_modm", .consumer = "Block update in lmmp_binvert_unbalance_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "MODM 8..512 step 8; CACHE 256..2048 step 32",
        .inputs = "na=8..256 step 8, 272..1024 step 16, 1088..2048 step 32; n=3*na and n=6*na",
        .total_points = SHAPE_COUNT * ((SEG1_HI - SEG1_LO) / SEG1_STEP + (SEG2_HI - SEG2_LO) / SEG2_STEP +
                                       (SEG3_HI - SEG3_LO) / SEG3_STEP + 3),
        .adaptive = true,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
