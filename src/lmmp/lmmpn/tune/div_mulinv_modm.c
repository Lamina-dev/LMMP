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
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/params.h"

/*
Tune target: DIV_MULINV_MODM_THRESHOLD, DIV_MULINV_MODM_CACHE_THRESHOLD。
Dispatch: 块循环按除数长度选择普通乘积、梅森乘积或带缓存的梅森乘积。
Forced paths: 在块循环内绑定三档路径，保留预逆和分派契约。
Equivalence: 对照路径使用相同输入。
Scoring: 两轴分别计分，另一轴保持现值。
Oracle: 三档商和余数与现值路径相符。
*/

/* mulinv 块循环余数更新的三档梯子：
   A=plain 直乘（nb<MODM_T || mn>=nb+ni）
   B=梅森分发不缓存（MODM_T<=nb<CACHE_T，mn=mersenne_next_size(nb+1)）
   C=fft 缓存（nb>=CACHE_T，mn=fft_next_size(nb+1)）
   每点直调 div_mulinv_ 三次，逐路绑 (MODM_T,CACHE_T) 强制档位：
   A=(nb+1,默认)、B=(nb,nb+1)、C=(nb,nb)；mn>=nb+ni 时 B/C 退化 A，记可行性。
   评分按部署选择式逐候选选曲线：MODM 候选配 CACHE 默认、CACHE 候选配 MODM 默认。
   形状组：nq=4nb（ni=nb 四块）与 na=2nb（ni≈nb/2 两块，to_str/截断真实形状）。
   部署可达性：div.c 进 mulinv 的条件是 nb>=L 且 na>=2N；to_str/to_decimal 预计算逆元的条件是 np>=L。
   现值 L=CACHE=427 ⟹ nb<427 的 B 档与 MODM 低档不可达，推荐须与 L 联动解读。
   prediv 三路共同、排除计时；MUL_FFT/MERSENNE_* 不绑定。 */
enum {
    MIN_NB = 128, MAX_NB = 2048, STEP_NB = 64,
    MODM_CAND_MIN = 16, MODM_CAND_MAX = 512, MODM_CAND_STEP = 16,
    CACHE_CAND_MIN = 128, CACHE_CAND_MAX = 2048, CACHE_CAND_STEP = 64,
    MAX_NA = 5 * MAX_NB
};

typedef struct {
    mp_ptr dstq;
    mp_ptr numa;   /* 被除数副本池基址，容量 LMMP_TUNE_BATCH_COPIES*na */
    mp_ptr cursor; /* 批内下一份被除数 */
    mp_srcptr numa_orig;
    mp_srcptr numb;
    mp_ptr invappr;
    mp_size_t na;
    mp_size_t nb;
    mp_size_t ni;
    mp_size_t bind_modm;
    mp_size_t bind_cache;
} measure_context;

static void bind_thresholds(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_DIV_MULINV_MODM_THRESHOLD = context->bind_modm;
    lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = context->bind_cache;
}

/* mulinv 破坏被除数：每段计时前铺 count 份副本，每次调用从原始被除数出发 */
static void reset_batch(void* opaque, mp_size_t count) {
    measure_context* context = opaque;
    for (mp_size_t i = 0; i < count; ++i)
        lmmp_copy(context->numa + i * context->na, context->numa_orig, context->na);
    context->cursor = context->numa;
}

static mp_ptr take_dividend(measure_context* context) {
    mp_ptr numa = context->cursor;
    context->cursor += context->na;
    return numa;
}

static mp_limb_t call_mulinv(void* opaque) {
    measure_context* context = opaque;
    mp_ptr numa = take_dividend(context);
    mp_limb_t qh = lmmp_div_mulinv_(context->dstq, numa, context->na, context->numb, context->nb, context->invappr,
                                    context->ni);
    return qh ^ context->dstq[0] ^ numa[0];
}

typedef struct {
    mp_ptr storage, anchor;
    mp_ptr numa_orig, numb, numa_work, q_out, invappr, q_ref, r_ref;
    double modm_scores[MODM_CAND_MAX + 1];
    unsigned long modm_counts[MODM_CAND_MAX + 1];
    double cache_scores[CACHE_CAND_MAX + 1];
    unsigned long cache_counts[CACHE_CAND_MAX + 1];
    mp_size_t saved_modm, saved_cache;
    unsigned stable_points, unstable_points;
    bool thresholds_saved;
} tune_state;

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t stride = MAX_NA + 4;
    const mp_size_t pool_stride = LMMP_TUNE_BATCH_COPIES * MAX_NA;
    state->storage = alloc_limbs(5 * stride + pool_stride + MAX_NB);
    state->anchor = alloc_limbs(MAX_NA + 8);
    if (state->storage == NULL || state->anchor == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->numa_orig = state->storage;
    state->numb = state->numa_orig + stride;
    state->numa_work = state->numb + stride;
    state->q_out = state->numa_work + pool_stride;
    state->invappr = state->q_out + stride;
    state->q_ref = state->invappr + stride; /* A 档商副本，互比基准 */
    state->r_ref = state->q_ref + stride;   /* A 档余数副本，互比基准 */
    state->saved_modm = lmmp_tune_DIV_MULINV_MODM_THRESHOLD;
    state->saved_cache = lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD;
    state->thresholds_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->thresholds_saved) {
        lmmp_tune_DIV_MULINV_MODM_THRESHOLD = state->saved_modm;
        lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = state->saved_cache;
    }
    if (state->anchor != NULL) lmmp_free(state->anchor);
    if (state->storage != NULL) lmmp_free(state->storage);
}

/* 正确性：三档商余数全等（A 为基准）+ 公共 div_s_ 锚点 */
static int check_rungs(tune_state* state, mp_size_t na, mp_size_t nb, mp_size_t nq, mp_size_t ni, int shape) {
    lmmp_copy(state->numa_work, state->numa_orig, na);
    lmmp_tune_DIV_MULINV_MODM_THRESHOLD = nb + 1;
    mp_limb_t qh_a = lmmp_div_mulinv_(state->q_out, state->numa_work, na, state->numb, nb, state->invappr, ni);
    lmmp_tune_DIV_MULINV_MODM_THRESHOLD = state->saved_modm;
    lmmp_copy(state->q_ref, state->q_out, nq);
    lmmp_copy(state->r_ref, state->numa_work, nb);
    for (int rung = 1; rung < 3; ++rung) {
        lmmp_copy(state->numa_work, state->numa_orig, na);
        lmmp_tune_DIV_MULINV_MODM_THRESHOLD = nb;
        lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = rung == 2 ? nb : nb + 1;
        mp_limb_t qh_x = lmmp_div_mulinv_(state->q_out, state->numa_work, na, state->numb, nb, state->invappr, ni);
        lmmp_tune_DIV_MULINV_MODM_THRESHOLD = state->saved_modm;
        lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = state->saved_cache;
        if (qh_x != qh_a || lmmp_cmp_(state->q_out, state->q_ref, nq) != 0 ||
            lmmp_cmp_(state->numa_work, state->r_ref, nb) != 0) {
            fprintf(stderr, "rung result mismatch at nb=%llu shape=%d rung=%d\n", (unsigned long long)nb, shape, rung);
            return EXIT_FAILURE;
        }
    }
    lmmp_copy(state->anchor, state->numa_orig, na);
    mp_limb_t qh_s = lmmp_div_s_(state->q_out, state->anchor, na, state->numb, nb);
    if (qh_s != qh_a || lmmp_cmp_(state->q_out, state->q_ref, nq) != 0 ||
        lmmp_cmp_(state->anchor, state->r_ref, nb) != 0) {
        fprintf(stderr, "anchor mismatch at nb=%llu shape=%d\n", (unsigned long long)nb, shape);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

static void score_point(tune_state* state, mp_size_t nb, const double* us, int b_feasible, int c_feasible) {
    /* MODM 评分：候选 m 配默认 CACHE=c0；nb<m→A；mn>=nb+ni→A；否则 nb>=c0→C 余 B */
    for (int m = MODM_CAND_MIN; m <= MODM_CAND_MAX; m += MODM_CAND_STEP) {
        double pick;
        if (nb < (mp_size_t)m || !b_feasible)
            pick = us[0];
        else if (nb >= state->saved_cache)
            pick = c_feasible ? us[2] : us[0];
        else
            pick = us[1];
        state->modm_scores[m] += pick;
        ++state->modm_counts[m];
    }
    /* CACHE 评分：候选 c 配默认 MODM=m0；nb<m0→A；nb>=c 且 fft 可行→C；否则梅森可行→B 余 A */
    for (int c = CACHE_CAND_MIN; c <= CACHE_CAND_MAX; c += CACHE_CAND_STEP) {
        double pick;
        if (nb < state->saved_modm)
            pick = us[0];
        else if (nb >= (mp_size_t)c)
            pick = c_feasible ? us[2] : us[0];
        else
            pick = b_feasible ? us[1] : us[0];
        state->cache_scores[c] += pick;
        ++state->cache_counts[c];
    }
}

static int measure_point(tune_state* state, const lmmp_tune_options* options, mp_size_t nb, int shape) {
    mp_size_t na = shape == 0 ? 5 * nb : 2 * nb;
    mp_size_t nq = na - nb;
    mp_size_t ni = lmmp_div_inv_size_(nq, nb);
    fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 8 * nb + shape));
    lmmp_inv_prediv_(state->invappr, state->numb, nb, ni); /* 三路共同，排除计时 */

    int b_feasible = lmmp_mersenne_next_size_(nb + 1) < nb + ni;
    int c_feasible = lmmp_fft_next_size_(nb + 1) < nb + ni;
    if (check_rungs(state, na, nb, nq, ni, shape) != EXIT_SUCCESS)
        return EXIT_FAILURE;

    measure_context ctx = {.dstq = state->q_out, .numa = state->numa_work, .cursor = state->numa_work,
                           .numa_orig = state->numa_orig, .numb = state->numb, .invappr = state->invappr,
                           .na = na, .nb = nb, .ni = ni,
                           .bind_modm = state->saved_modm, .bind_cache = state->saved_cache};
    lmmp_tune_bench bench = {
        .bind = bind_thresholds, .reset_batch = reset_batch, .call = call_mulinv, .context = &ctx};
    double us[3], mad[3];
    unsigned retries = 0;
    int all_stable = 1;
    for (int rung = 0; rung < 3; ++rung) {
        ctx.bind_modm = rung == 0 ? nb + 1 : nb;
        ctx.bind_cache = rung == 2 ? nb : (rung == 1 ? nb + 1 : state->saved_cache);
        unsigned r;
        if (!lmmp_tune_measure(&bench, options, &us[rung], &mad[rung], &r)) {
            fprintf(stderr, "measurement failed at nb=%llu shape=%d rung=%d\n", (unsigned long long)nb, shape, rung);
            return EXIT_FAILURE;
        }
        if (r > retries) retries = r;
        if (mad[rung] > options->mad_limit) all_stable = 0;
    }
    if (!b_feasible) us[1] = us[0];
    if (!c_feasible) us[2] = us[0];
    if (all_stable) ++state->stable_points;
    else ++state->unstable_points;
    lmmp_tune_verbosef(options, "%llu %llu %llu %.6f %.6f %.6f %.6f %.6f %.6f %d %d %u %d\n", (unsigned long long)nb,
                       (unsigned long long)nq, (unsigned long long)ni, us[0], mad[0], us[1], mad[1], us[2], mad[2],
                       b_feasible, c_feasible, retries, all_stable);
    score_point(state, nb, us, b_feasible, c_feasible);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options) {
    const unsigned total = state->stable_points + state->unstable_points;
    if (options->verbose != NULL) {
        for (int m = MODM_CAND_MIN; m <= MODM_CAND_MAX; m += MODM_CAND_STEP)
            if (state->modm_counts[m] != 0)
                lmmp_tune_verbosef(options, "candidate modm=%d mean_us=%.6f points=%lu\n", m,
                                   state->modm_scores[m] / (double)state->modm_counts[m], state->modm_counts[m]);
        for (int c = CACHE_CAND_MIN; c <= CACHE_CAND_MAX; c += CACHE_CAND_STEP)
            if (state->cache_counts[c] != 0)
                lmmp_tune_verbosef(options, "candidate cache=%d mean_us=%.6f points=%lu\n", c,
                                   state->cache_scores[c] / (double)state->cache_counts[c], state->cache_counts[c]);
    }
    if (state->stable_points == 0) {
        lmmp_tune_print_unavailable("no stable measurement points", 0, total);
        return;
    }
    const lmmp_tune_result_1d modm = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_MODM_THRESHOLD", state->modm_scores, state->modm_counts, MODM_CAND_MIN, MODM_CAND_MAX,
        MODM_CAND_STEP, (int)state->saved_modm, state->stable_points, total);
    const lmmp_tune_result_1d cache = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_MODM_CACHE_THRESHOLD", state->cache_scores, state->cache_counts, CACHE_CAND_MIN, CACHE_CAND_MAX,
        CACHE_CAND_STEP, (int)state->saved_cache, state->stable_points, total);
    const lmmp_tune_result_pair pair = {
        .name_x = modm.name, .name_y = cache.name, .recommended_x = modm.recommended,
        .recommended_y = cache.recommended, .current_x = modm.current, .current_y = cache.current,
        .flat_x_low = modm.flat_low, .flat_x_high = modm.flat_high,
        .flat_y_low = cache.flat_low, .flat_y_high = cache.flat_high,
        .flat_metric = "axis scans with other threshold at current (average time <= best * 1.01)",
        .at_x_boundary = modm.at_boundary, .at_y_boundary = cache.at_boundary, .available = true,
        .stable_points = state->stable_points, .total_points = total,
    };
    lmmp_tune_print_result_pair(&pair);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# rungs: A=plain B=mersenne-dispatch C=fft-cache; per-point forced binding, prediv excluded\n");
    lmmp_tune_verbosef(options, "# deployment reachability: nb>=L=%llu (div.c/to_str gate); B rung and low MODM unreachable below L\n",
                       (unsigned long long)lmmp_tune_DIV_MULINV_L_THRESHOLD);
    lmmp_tune_verbosef(options, "# scoring: MODM candidates paired with default CACHE=%llu; CACHE candidates with default MODM=%llu\n",
                       (unsigned long long)state->saved_cache, (unsigned long long)state->saved_modm);
    lmmp_tune_verbosef(options, "# nb nq ni a_us a_mad b_us b_mad c_us c_mad b_feasible c_feasible retries stable\n");

    for (mp_size_t nb = MIN_NB; nb <= MAX_NB; nb += STEP_NB) {
        fill_random(state->numb, nb, (mp_limb_t)(options->seed + 8 * nb + 1));
        for (int shape = 0; shape < 2; ++shape) {
            if (measure_point(state, options, nb, shape) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            lmmp_tune_progress_step(progress, "nb=%llu shape=%d", (unsigned long long)nb, shape);
        }
    }
    lmmp_tune_progress_finish(progress);
    finish_tuning(state, options);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"DIV_MULINV_MODM_THRESHOLD", (double)DIV_MULINV_MODM_THRESHOLD, (double)lmmp_tune_DIV_MULINV_MODM_THRESHOLD, false, false},
        {"DIV_MULINV_MODM_CACHE_THRESHOLD", (double)DIV_MULINV_MODM_CACHE_THRESHOLD, (double)lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_div_mulinv_modm", .consumer = "Block-loop remainder in div_mulinv_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "MODM 16..512 step 16; CACHE 128..2048 step 64",
        .inputs = "nb=128..2048 step 64; shapes na=5*nb and na=2*nb",
        .limitation = "axis recommendations use the other threshold at its current value; check division reachability",
        .total_points = 2 * ((MAX_NB - MIN_NB) / STEP_NB + 1),
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
