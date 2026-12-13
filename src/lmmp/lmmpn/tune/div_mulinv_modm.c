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
#include "tune/params.h"
#include "tune/runner.h"

/*
Tune target: DIV_MULINV_MODM_THRESHOLD, DIV_MULINV_MODM_CACHE_THRESHOLD, DIV_MULINV_MUL_CACHE_THRESHOLD。
Dispatch: div_mulinv_ 块循环中，估商积按 ni 选择普通乘法或 FFT 缓存，余数更新按 nb 选择普通乘积、梅森分发或梅森 FFT 缓存。
Forced paths: 第一阶段在块循环余数更新处绑定三档路径；第二阶段在估商积处配对绑定普通乘法与 FFT 缓存。
Equivalence: 对照路径使用相同输入。
Scoring: 各轴在其余阈值保持现值条件下分别按稳定点均值评分。
Oracle: 各路商和余数均与 lmmp_div_s_ 完整入口相符。
*/

/*
mulinv 块循环内含两组可调分派：
1. 余数更新（固定 MUL_CACHE 为现值，扫描 nb=128..3072）：
   A=普通乘积（nb<MODM_T || mn>=nb+ni），B=梅森分发（MODM_T<=nb<CACHE_T，mn=mersenne_next_size(nb)），
   C=梅森 FFT 缓存（nb>=CACHE_T，mn=fft_next_size(nb)）。
2. 估商积（固定 MODM 与 MODM_CACHE 为现值，扫描 ni=256..3584，形状 na=5*ni 与 3*ni）：
   low=lmmp_mul_n_（MUL_CACHE=ni+1），high=lmmp_mul_fft_cache_（MUL_CACHE=ni）。
prediv 均排除计时；部署时需满足 nb>=DIV_MULINV_L_THRESHOLD。
*/
enum {
    MODM_MIN_NB = 128, MODM_MAX_NB = 3072, MODM_STEP_NB = 64,
    MODM_CAND_MIN = 16, MODM_CAND_MAX = 512, MODM_CAND_STEP = 16,
    CACHE_CAND_MIN = 128, CACHE_CAND_MAX = 3072, CACHE_CAND_STEP = 64,
    MUL_MIN_NI = 256, MUL_MAX_NI = 3584, MUL_STEP_NI = 128,
    MUL_CAND_MIN = 256, MUL_CAND_MAX = 3584, MUL_CAND_STEP = 128,
    MAX_NB = MUL_MAX_NI,
    MAX_NA = 5 * MUL_MAX_NI,
    MODM_POINTS = 2 * ((MODM_MAX_NB - MODM_MIN_NB) / MODM_STEP_NB + 1),
    MUL_POINTS = 2 * ((MUL_MAX_NI - MUL_MIN_NI) / MUL_STEP_NI + 1),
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
    mp_size_t bind_mul_cache;
} measure_context;

static void bind_thresholds(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_DIV_MULINV_MODM_THRESHOLD = context->bind_modm;
    lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = context->bind_cache;
    lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD = context->bind_mul_cache;
}

/* mulinv 破坏被除数：每段计时前铺 count 份副本，每次调用从原始被除数出发 */
static void reset_batch(void* opaque, mp_size_t count) {
    measure_context* context = opaque;
    for (mp_size_t i = 0; i < count; ++i)
        lmmp_copy(context->numa + i * context->na, context->numa_orig, context->na);
    context->cursor = context->numa;
}

static mp_limb_t call_mulinv(void* opaque) {
    measure_context* context = opaque;
    mp_ptr numa = context->cursor;
    context->cursor += context->na;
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
    double mul_scores[MUL_CAND_MAX + 1];
    unsigned long mul_counts[MUL_CAND_MAX + 1];
    mp_size_t saved_modm, saved_cache, saved_mul_cache;
    unsigned modm_stable, modm_unstable;
    unsigned mul_stable, mul_unstable;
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
    state->q_ref = state->invappr + stride;
    state->r_ref = state->q_ref + stride;
    state->saved_modm = lmmp_tune_DIV_MULINV_MODM_THRESHOLD;
    state->saved_cache = lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD;
    state->saved_mul_cache = lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD;
    state->thresholds_saved = true;
    return EXIT_SUCCESS;
}

static void restore_thresholds(const tune_state* state) {
    lmmp_tune_DIV_MULINV_MODM_THRESHOLD = state->saved_modm;
    lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = state->saved_cache;
    lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD = state->saved_mul_cache;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->thresholds_saved) restore_thresholds(state);
    if (state->anchor != NULL) lmmp_free(state->anchor);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int check_against_anchor(tune_state* state, mp_size_t na, mp_size_t nb, mp_size_t nq, mp_limb_t qh_got) {
    lmmp_copy(state->q_ref, state->q_out, nq);
    lmmp_copy(state->r_ref, state->numa_work, nb);
    lmmp_copy(state->anchor, state->numa_orig, na);
    mp_limb_t qh_s = lmmp_div_s_(state->q_out, state->anchor, na, state->numb, nb);
    if (qh_s != qh_got || lmmp_cmp_(state->q_out, state->q_ref, nq) != 0 ||
        lmmp_cmp_(state->anchor, state->r_ref, nb) != 0)
        return EXIT_FAILURE;
    return EXIT_SUCCESS;
}

/* 第一阶段正确性：三档商余数全等 + 公共 div_s_ 锚点 */
static int check_rungs(tune_state* state, mp_size_t na, mp_size_t nb, mp_size_t nq, mp_size_t ni, int shape) {
    lmmp_copy(state->numa_work, state->numa_orig, na);
    lmmp_tune_DIV_MULINV_MODM_THRESHOLD = nb + 1;
    mp_limb_t qh_a = lmmp_div_mulinv_(state->q_out, state->numa_work, na, state->numb, nb, state->invappr, ni);
    restore_thresholds(state);
    if (check_against_anchor(state, na, nb, nq, qh_a) != EXIT_SUCCESS) {
        fprintf(stderr, "anchor mismatch at nb=%llu shape=%d\n", (unsigned long long)nb, shape);
        return EXIT_FAILURE;
    }
    for (int rung = 1; rung < 3; ++rung) {
        lmmp_copy(state->numa_work, state->numa_orig, na);
        lmmp_tune_DIV_MULINV_MODM_THRESHOLD = nb;
        lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD = rung == 2 ? nb : nb + 1;
        mp_limb_t qh_x = lmmp_div_mulinv_(state->q_out, state->numa_work, na, state->numb, nb, state->invappr, ni);
        restore_thresholds(state);
        if (qh_x != qh_a || lmmp_cmp_(state->q_out, state->q_ref, nq) != 0 ||
            lmmp_cmp_(state->numa_work, state->r_ref, nb) != 0) {
            fprintf(stderr, "rung result mismatch at nb=%llu shape=%d rung=%d\n", (unsigned long long)nb, shape, rung);
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}

/* 第二阶段正确性：估商两路商余数全等 + 公共 div_s_ 锚点 */
static int check_mul_pair(tune_state* state, mp_size_t na, mp_size_t nb, mp_size_t nq, mp_size_t ni, int shape) {
    lmmp_copy(state->numa_work, state->numa_orig, na);
    lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD = ni + 1;
    mp_limb_t qh_lo = lmmp_div_mulinv_(state->q_out, state->numa_work, na, state->numb, nb, state->invappr, ni);
    restore_thresholds(state);
    if (check_against_anchor(state, na, nb, nq, qh_lo) != EXIT_SUCCESS) {
        fprintf(stderr, "mul-cache anchor mismatch at ni=%llu shape=%d\n", (unsigned long long)ni, shape);
        return EXIT_FAILURE;
    }
    lmmp_copy(state->numa_work, state->numa_orig, na);
    lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD = ni;
    mp_limb_t qh_hi = lmmp_div_mulinv_(state->q_out, state->numa_work, na, state->numb, nb, state->invappr, ni);
    restore_thresholds(state);
    if (qh_hi != qh_lo || lmmp_cmp_(state->q_out, state->q_ref, nq) != 0 ||
        lmmp_cmp_(state->numa_work, state->r_ref, nb) != 0) {
        fprintf(stderr, "mul-cache pair mismatch at ni=%llu shape=%d\n", (unsigned long long)ni, shape);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

static void score_modm_point(tune_state* state, mp_size_t nb, const double* us, int b_feasible, int c_feasible) {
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

static int measure_modm_point(tune_state* state, const lmmp_tune_options* options, mp_size_t nb, int shape) {
    mp_size_t na = shape == 0 ? 5 * nb : 2 * nb;
    mp_size_t nq = na - nb;
    mp_size_t ni = lmmp_div_inv_size_(nq, nb);
    fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 8 * nb + shape));
    lmmp_inv_prediv_(state->invappr, state->numb, nb, ni);

    int b_feasible = lmmp_mersenne_next_size_(nb) < nb + ni;
    int c_feasible = lmmp_fft_next_size_(nb) < nb + ni;
    if (check_rungs(state, na, nb, nq, ni, shape) != EXIT_SUCCESS)
        return EXIT_FAILURE;

    measure_context ctx = {.dstq = state->q_out, .numa = state->numa_work, .cursor = state->numa_work,
                           .numa_orig = state->numa_orig, .numb = state->numb, .invappr = state->invappr,
                           .na = na, .nb = nb, .ni = ni,
                           .bind_modm = state->saved_modm, .bind_cache = state->saved_cache,
                           .bind_mul_cache = state->saved_mul_cache};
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
    if (all_stable) ++state->modm_stable;
    else ++state->modm_unstable;
    lmmp_tune_verbosef(options, "modm %llu %llu %llu %.6f %.6f %.6f %.6f %.6f %.6f %d %d %u %d\n",
                       (unsigned long long)nb, (unsigned long long)nq, (unsigned long long)ni, us[0], mad[0], us[1],
                       mad[1], us[2], mad[2], b_feasible, c_feasible, retries, all_stable);
    if (all_stable)
        score_modm_point(state, nb, us, b_feasible, c_feasible);
    return EXIT_SUCCESS;
}

static int measure_mul_point(tune_state* state, const lmmp_tune_options* options, mp_size_t ni, int shape) {
    mp_size_t nb = ni;
    mp_size_t na = shape == 0 ? 5 * ni : 3 * ni;
    mp_size_t nq = na - nb;
    fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 16 * ni + shape + 7));
    lmmp_inv_prediv_(state->invappr, state->numb, nb, ni);
    if (check_mul_pair(state, na, nb, nq, ni, shape) != EXIT_SUCCESS)
        return EXIT_FAILURE;

    measure_context low_ctx = {.dstq = state->q_out, .numa = state->numa_work, .cursor = state->numa_work,
                               .numa_orig = state->numa_orig, .numb = state->numb, .invappr = state->invappr,
                               .na = na, .nb = nb, .ni = ni,
                               .bind_modm = state->saved_modm, .bind_cache = state->saved_cache,
                               .bind_mul_cache = ni + 1};
    measure_context high_ctx = low_ctx;
    high_ctx.bind_mul_cache = ni;
    lmmp_tune_bench low_bench = {
        .bind = bind_thresholds, .reset_batch = reset_batch, .call = call_mulinv, .context = &low_ctx};
    lmmp_tune_bench high_bench = {
        .bind = bind_thresholds, .reset_batch = reset_batch, .call = call_mulinv, .context = &high_ctx};
    double low_us, low_mad, high_us, high_mad;
    unsigned retries;
    bool stable;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, &low_us, &low_mad, &high_us, &high_mad, &retries,
                                &stable)) {
        fprintf(stderr, "mul-cache measurement failed at ni=%llu shape=%d\n", (unsigned long long)ni, shape);
        return EXIT_FAILURE;
    }
    if (stable) ++state->mul_stable;
    else ++state->mul_unstable;
    lmmp_tune_verbosef(options, "mul %llu %llu %llu %.6f %.6f %.6f %.6f %u %d\n", (unsigned long long)nb,
                       (unsigned long long)nq, (unsigned long long)ni, low_us, low_mad, high_us, high_mad, retries,
                       stable ? 1 : 0);
    if (stable) {
        for (int c = MUL_CAND_MIN; c <= MUL_CAND_MAX; c += MUL_CAND_STEP) {
            state->mul_scores[c] += ni >= (mp_size_t)c ? high_us : low_us;
            ++state->mul_counts[c];
        }
    }
    return EXIT_SUCCESS;
}

static void log_candidates(const tune_state* state, const lmmp_tune_options* options) {
    if (options->verbose == NULL) return;
    for (int m = MODM_CAND_MIN; m <= MODM_CAND_MAX; m += MODM_CAND_STEP)
        if (state->modm_counts[m] != 0)
            lmmp_tune_verbosef(options, "candidate modm=%d mean_us=%.6f points=%lu\n", m,
                               state->modm_scores[m] / (double)state->modm_counts[m], state->modm_counts[m]);
    for (int c = CACHE_CAND_MIN; c <= CACHE_CAND_MAX; c += CACHE_CAND_STEP)
        if (state->cache_counts[c] != 0)
            lmmp_tune_verbosef(options, "candidate cache=%d mean_us=%.6f points=%lu\n", c,
                               state->cache_scores[c] / (double)state->cache_counts[c], state->cache_counts[c]);
    for (int c = MUL_CAND_MIN; c <= MUL_CAND_MAX; c += MUL_CAND_STEP)
        if (state->mul_counts[c] != 0)
            lmmp_tune_verbosef(options, "candidate mul_cache=%d mean_us=%.6f points=%lu\n", c,
                               state->mul_scores[c] / (double)state->mul_counts[c], state->mul_counts[c]);
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options) {
    const unsigned modm_total = state->modm_stable + state->modm_unstable;
    const unsigned mul_total = state->mul_stable + state->mul_unstable;
    log_candidates(state, options);
    if (state->modm_stable == 0 && state->mul_stable == 0) {
        lmmp_tune_print_unavailable("no stable measurement points", 0, modm_total + mul_total);
        return;
    }
    const lmmp_tune_result_1d modm = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_MODM_THRESHOLD", state->modm_scores, state->modm_counts, MODM_CAND_MIN, MODM_CAND_MAX,
        MODM_CAND_STEP, (int)state->saved_modm, state->modm_stable, modm_total);
    const lmmp_tune_result_1d cache = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_MODM_CACHE_THRESHOLD", state->cache_scores, state->cache_counts, CACHE_CAND_MIN, CACHE_CAND_MAX,
        CACHE_CAND_STEP, (int)state->saved_cache, state->modm_stable, modm_total);
    const lmmp_tune_result_1d mul = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_MUL_CACHE_THRESHOLD", state->mul_scores, state->mul_counts, MUL_CAND_MIN, MUL_CAND_MAX,
        MUL_CAND_STEP, (int)state->saved_mul_cache, state->mul_stable, mul_total);
    char modm_line[192], cache_line[192], mul_line[192];
    lmmp_tune_format_int_axis(modm_line, sizeof(modm_line), &modm, cache.name, state->saved_cache);
    lmmp_tune_format_int_axis(cache_line, sizeof(cache_line), &cache, modm.name, state->saved_modm);
    if (!mul.available || state->mul_stable == 0)
        snprintf(mul_line, sizeof(mul_line), "%s unavailable (%u/%u stable)", mul.name, state->mul_stable, mul_total);
    else
        snprintf(mul_line, sizeof(mul_line), "recommended %s = %.0f (current %.0f, flat %.0f..%.0f, %u/%u stable%s)",
                 mul.name, mul.recommended, mul.current, mul.flat_low, mul.flat_high, mul.stable_points,
                 mul.total_points, mul.at_boundary ? ", grid edge" : "");
    const char* const details[] = {"metric       axis average time <= best * 1.01", modm_line, cache_line, mul_line};
    const lmmp_tune_result_text report = {
        .details = details, .detail_count = ARRAY_SIZE(details),
        .available = (modm.available && state->modm_stable != 0) || (mul.available && state->mul_stable != 0),
    };
    lmmp_tune_print_result_text(&report);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# phase=modm: A=plain B=mersenne-dispatch C=fft-cache (prediv excluded)\n");
    lmmp_tune_verbosef(options, "# deployment reachability: nb>=L=%llu\n",
                       (unsigned long long)lmmp_tune_DIV_MULINV_L_THRESHOLD);
    for (mp_size_t nb = MODM_MIN_NB; nb <= MODM_MAX_NB; nb += MODM_STEP_NB) {
        fill_random(state->numb, nb, (mp_limb_t)(options->seed + 8 * nb + 1));
        for (int shape = 0; shape < 2; ++shape) {
            if (measure_modm_point(state, options, nb, shape) != EXIT_SUCCESS) return EXIT_FAILURE;
            lmmp_tune_progress_step(progress, "modm nb=%llu shape=%d", (unsigned long long)nb, shape);
        }
    }
    lmmp_tune_verbosef(options, "# phase=mul_cache: low=mul_n high=mul_fft_cache (MODM=%llu CACHE=%llu)\n",
                       (unsigned long long)state->saved_modm, (unsigned long long)state->saved_cache);
    for (mp_size_t ni = MUL_MIN_NI; ni <= MUL_MAX_NI; ni += MUL_STEP_NI) {
        fill_random(state->numb, ni, (mp_limb_t)(options->seed + 16 * ni + 3));
        for (int shape = 0; shape < 2; ++shape) {
            if (measure_mul_point(state, options, ni, shape) != EXIT_SUCCESS) return EXIT_FAILURE;
            lmmp_tune_progress_step(progress, "mul ni=%llu shape=%d", (unsigned long long)ni, shape);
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
        {"DIV_MULINV_MUL_CACHE_THRESHOLD", (double)DIV_MULINV_MUL_CACHE_THRESHOLD, (double)lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_div_mulinv_modm", .consumer = "Block-loop quotient and remainder in div_mulinv_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "MODM 16..512 step 16; CACHE 128..3072 step 64; MUL_CACHE 256..3584 step 128",
        .inputs = "MODM: nb=128..3072 step 64 (na=5nb,2nb); MUL_CACHE: ni=256..3584 step 128 (nb=ni, na=5ni,3ni)",
        .limitation = "each axis keeps other thresholds at current values; check division reachability",
        .total_points = MODM_POINTS + MUL_POINTS,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
