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
Tune target: DIV_MULINV_L_THRESHOLD, DIV_MULINV_N_THRESHOLD。
Dispatch: 除法与进制转换按除数长度和工作规模选择是否使用预逆。
Forced paths: 比较直接除法和含预逆准备的除法。
Equivalence: 对照路径使用相同输入。
Scoring: 分别扫描两个轴，再按部署条件选取两路耗时复核推荐组合。
Oracle: 两种商与余数和完整入口相符。
*/

/* divide ↔ mulinv 切换阈值（两个阈值互相影响，设计稿 §4.3）：部署条件
   nb < DIV_MULINV_L_THRESHOLD || na < 2*DIV_MULINV_N_THRESHOLD 走 divide。
   L 扫描固定 N=1（na<2 恒假）隔离 nb 条件；N 扫描固定 L=6（nb>=64 恒假）隔离 na 条件，
   形状保 na>=2nb（divide 契约）。两路直调内核：low=divide_（DIV_DIVIDE 默认），
   high=inv_prediv_+div_mulinv_（prediv 计入，与部署同形）。mulinv 内部
   MODM/CACHE/MUL_SSA 均不绑定、沿默认梯子，无同阈值递归，sub_n=0。
   末尾对 (L_rec,N_rec) 与现值做联合复核。截断分支（lmmp_div_ 内只比较 nq 与 DIV_MULINV_N_THRESHOLD，
   不看 DIV_MULINV_L_THRESHOLD）不在本程序测量域，输出注记。 */
enum {
    L_MIN_NB = 64, L_MAX_NB = 1024, L_STEP_NB = 64,      /* L 扫描：nq=4nb */
    L_CAND_MIN = 64, L_CAND_MAX = 1024, L_CAND_STEP = 32,
    N_NB = 768, N_MIN_NQ = 768, N_MAX_NQ = 6144, N_STEP_NQ = 256, /* N 扫描：nb 固定 */
    N_CAND_MIN = 768, N_CAND_MAX = 3456, N_CAND_STEP = 128,
    L_SCAN_FIXED_N = 1, N_SCAN_FIXED_L = 6,
    MAX_NA = N_NB + N_MAX_NQ,
    JOINT_MAX_NB = L_CAND_MAX, JOINT_MAX_NA = 2 * N_CAND_MAX,
};

static const struct {
    mp_size_t nb, na;
} joint_grid[] = {
    {256, 768}, {256, 1280}, {256, 2304},
    {512, 1536}, {512, 2560}, {512, 4608},
    {768, 2304}, {768, 3840}, {768, 6912},
    {JOINT_MAX_NB, JOINT_MAX_NA},
};

typedef struct {
    unsigned stable_points;
    bool upper_stable;
} joint_recheck;

typedef struct {
    mp_ptr dstq;
    mp_ptr numa;   /* 被除数副本池基址，容量 LMMP_TUNE_BATCH_COPIES*na */
    mp_ptr cursor; /* 批内下一份被除数 */
    mp_srcptr numa_orig;
    mp_srcptr numb;
    mp_size_t na;
    mp_size_t nb;
    mp_size_t ni;
    mp_limb_t inv21;
    mp_ptr invappr;
    mp_ptr prediv_src; /* numb+nb-ni 起 ni+1 limb 的副本（prediv 输入） */
    mp_size_t bind_l;
    mp_size_t bind_n;
} measure_context;

static void bind_thresholds(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_DIV_MULINV_L_THRESHOLD = context->bind_l;
    lmmp_tune_DIV_MULINV_N_THRESHOLD = context->bind_n;
}

/* 两路都破坏被除数：每段计时前铺 count 份副本，每次调用从原始被除数出发 */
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

static mp_limb_t call_divide(void* opaque) {
    measure_context* context = opaque;
    mp_ptr numa = take_dividend(context);
    mp_limb_t qh = lmmp_div_divide_(context->dstq, numa, context->na, context->numb, context->nb, context->inv21);
    return qh ^ context->dstq[0] ^ numa[0];
}

static mp_limb_t call_mulinv(void* opaque) {
    measure_context* context = opaque;
    mp_ptr numa = take_dividend(context);
    lmmp_inv_prediv_(context->invappr, context->numb, context->nb, context->ni);
    mp_limb_t qh = lmmp_div_mulinv_(context->dstq, numa, context->na, context->numb, context->nb, context->invappr,
                                    context->ni);
    return qh ^ context->dstq[0] ^ numa[0];
}

static int check_pair(measure_context* low, measure_context* high) {
    lmmp_copy(low->numa, low->numa_orig, low->na);
    lmmp_copy(high->numa, high->numa_orig, high->na);
    mp_limb_t qh_low = lmmp_div_divide_(low->dstq, low->numa, low->na, low->numb, low->nb, low->inv21);
    lmmp_inv_prediv_(high->invappr, high->numb, high->nb, high->ni);
    mp_limb_t qh_high = lmmp_div_mulinv_(high->dstq, high->numa, high->na, high->numb, high->nb, high->invappr,
                                         high->ni);
    return qh_low == qh_high && lmmp_cmp_(low->dstq, high->dstq, low->na - low->nb) == 0 &&
           lmmp_cmp_(low->numa, high->numa, low->nb) == 0;
}

/* 锚点：与公共 div_s_（归一化分派，独立路径）的商余数全等。
   q_ref 为参考商缓冲，scratch 存原始被除数副本（算后为参考余数）。 */
static int check_anchor(mp_srcptr numa_orig, mp_size_t na, mp_srcptr numb, mp_size_t nb, mp_limb_t qh,
                        mp_srcptr q, mp_srcptr r, mp_ptr q_ref, mp_ptr scratch) {
    mp_size_t nq = na - nb;
    lmmp_copy(scratch, numa_orig, na);
    mp_limb_t qh_s = lmmp_div_s_(q_ref, scratch, na, numb, nb);
    return qh == qh_s && lmmp_cmp_(q, q_ref, nq) == 0 && lmmp_cmp_(r, scratch, nb) == 0;
}

typedef struct {
    mp_ptr storage, anchor;
    mp_ptr numa_orig, numb, numa_low, q_low, numa_high, q_high, invappr;
    double l_scores[L_CAND_MAX + 1];
    unsigned long l_counts[L_CAND_MAX + 1];
    double n_scores[N_CAND_MAX + 1];
    unsigned long n_counts[N_CAND_MAX + 1];
    mp_size_t saved_l, saved_n;
    unsigned l_stable, l_unstable, n_stable, n_unstable;
    bool thresholds_saved;
} tune_state;

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t stride = MAX_NA + 4;
    const mp_size_t pool_stride = LMMP_TUNE_BATCH_COPIES * MAX_NA;
    state->storage = alloc_limbs(5 * stride + 2 * pool_stride);
    state->anchor = alloc_limbs(MAX_NA + 8);
    if (state->storage == NULL || state->anchor == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->numa_orig = state->storage;
    state->numb = state->numa_orig + stride;
    state->numa_low = state->numb + stride;
    state->q_low = state->numa_low + pool_stride;
    state->numa_high = state->q_low + stride;
    state->q_high = state->numa_high + pool_stride;
    state->invappr = state->q_high + stride;
    state->saved_l = lmmp_tune_DIV_MULINV_L_THRESHOLD;
    state->saved_n = lmmp_tune_DIV_MULINV_N_THRESHOLD;
    state->thresholds_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->thresholds_saved) {
        lmmp_tune_DIV_MULINV_L_THRESHOLD = state->saved_l;
        lmmp_tune_DIV_MULINV_N_THRESHOLD = state->saved_n;
    }
    if (state->anchor != NULL) lmmp_free(state->anchor);
    if (state->storage != NULL) lmmp_free(state->storage);
}

/* 单形状测量：返回 0 成功；耗时经 low_us、high_us 出参返回 */
static int measure_shape(tune_state* state, mp_size_t na, mp_size_t nb, const lmmp_tune_options* options,
                         mp_size_t bind_l, mp_size_t bind_n, double* low_us, double* high_us, unsigned* stable_out) {
    mp_size_t nq = na - nb;
    mp_size_t ni = lmmp_div_inv_size_(nq, nb);
    mp_limb_t inv21 = lmmp_inv_2_1_(state->numb[nb - 1], state->numb[nb - 2]);
    measure_context low_context = {.dstq = state->q_low,
                                   .numa = state->numa_low,
                                   .cursor = state->numa_low,
                                   .numa_orig = state->numa_orig,
                                   .numb = state->numb,
                                   .na = na,
                                   .nb = nb,
                                   .ni = ni,
                                   .inv21 = inv21,
                                   .invappr = state->invappr,
                                   .bind_l = bind_l,
                                   .bind_n = bind_n};
    measure_context high_context = low_context;
    high_context.dstq = state->q_high;
    high_context.numa = state->numa_high;
    high_context.cursor = state->numa_high;
    if (!check_pair(&low_context, &high_context)) {
        fprintf(stderr, "mulinv result mismatch at na=%llu nb=%llu\n", (unsigned long long)na,
                (unsigned long long)nb);
        return -1;
    }
    lmmp_copy(state->numa_low, state->numa_orig, na);
    mp_limb_t qh = lmmp_div_divide_(state->q_low, state->numa_low, na, state->numb, nb, inv21);
    if (!check_anchor(state->numa_orig, na, state->numb, nb, qh, state->q_low, state->numa_low, state->q_high,
                      state->anchor)) {
        fprintf(stderr, "mulinv anchor mismatch na=%llu nb=%llu\n", (unsigned long long)na,
                (unsigned long long)nb);
        return -1;
    }
    lmmp_tune_bench low_bench = {
        .bind = bind_thresholds, .reset_batch = reset_batch, .call = call_divide, .context = &low_context};
    lmmp_tune_bench high_bench = {
        .bind = bind_thresholds, .reset_batch = reset_batch, .call = call_mulinv, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    bool stable;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                &stable)) {
        fprintf(stderr, "measurement failed at na=%llu nb=%llu\n", (unsigned long long)na, (unsigned long long)nb);
        return -1;
    }
    *stable_out = stable;
    lmmp_tune_verbosef(options, "%llu %llu %.6f %.6f %.6f %.6f %u %u\n", (unsigned long long)nb, (unsigned long long)nq,
                       *low_us, low_mad, *high_us, high_mad, retries, stable);
    return 0;
}

static int verify_pair(tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress,
                       mp_size_t l_rec, mp_size_t n_rec, joint_recheck* recheck) {
    for (unsigned s = 0; s < ARRAY_SIZE(joint_grid); ++s) {
        const mp_size_t nb = joint_grid[s].nb, na = joint_grid[s].na, nq = na - nb;
        fill_random(state->numb, nb, (mp_limb_t)(options->seed + 16 * nb + 5));
        fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 16 * nb + nq / nb));
        /* 部署选择：nb<L || na<2N → divide，否则 mulinv */
        const bool rec_mulinv = nb >= l_rec && na >= 2 * n_rec;
        const bool cur_mulinv = nb >= state->saved_l && na >= 2 * state->saved_n;
        double low_us, high_us;
        unsigned stable;
        if (measure_shape(state, na, nb, options, state->saved_l, state->saved_n, &low_us, &high_us, &stable) != 0)
            return EXIT_FAILURE;
        recheck->stable_points += stable;
        if (nb == JOINT_MAX_NB) recheck->upper_stable = stable != 0;
        lmmp_tune_progress_step(progress, "joint nb=%llu nq=%llu", (unsigned long long)nb, (unsigned long long)nq);
        const double rec_us = rec_mulinv ? high_us : low_us;
        const double cur_us = cur_mulinv ? high_us : low_us;
        lmmp_tune_verbosef(options, "# joint %llu %llu %.6f %.6f %.6f stable=%u rec_mulinv=%d\n", (unsigned long long)nb,
                           (unsigned long long)nq, rec_us, cur_us, rec_us / cur_us, stable, rec_mulinv ? 1 : 0);
    }
    return EXIT_SUCCESS;
}

static int scan_l_axis(tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    lmmp_tune_verbosef(options, "# phase=L_scan nb nq low_us low_mad high_us high_mad retries stable\n");
    for (mp_size_t nb = L_MIN_NB; nb <= L_MAX_NB; nb += L_STEP_NB) {
        mp_size_t na = 5 * nb;
        fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 8 * nb));
        fill_random(state->numb, nb, (mp_limb_t)(options->seed + 8 * nb + 1));
        double low_us, high_us;
        unsigned stable;
        if (measure_shape(state, na, nb, options, state->saved_l, L_SCAN_FIXED_N, &low_us, &high_us, &stable) != 0)
            return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "L scan nb=%llu", (unsigned long long)nb);
        if (stable) ++state->l_stable;
        else ++state->l_unstable;
        for (int c = L_CAND_MIN; c <= L_CAND_MAX; c += L_CAND_STEP) {
            state->l_scores[c] += nb >= (mp_size_t)c ? high_us : low_us;
            ++state->l_counts[c];
        }
    }
    return EXIT_SUCCESS;
}

static int scan_n_axis(tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    lmmp_tune_verbosef(options, "# phase=N_scan nb nq low_us low_mad high_us high_mad retries stable\n");
    fill_random(state->numb, N_NB, (mp_limb_t)(options->seed + 0x9e3779b97f4a7c15ULL));
    for (mp_size_t nq = N_MIN_NQ; nq <= N_MAX_NQ; nq += N_STEP_NQ) {
        mp_size_t na = N_NB + nq;
        fill_random(state->numa_orig, na, (mp_limb_t)(options->seed + 8 * nq + 3));
        double low_us, high_us;
        unsigned stable;
        if (measure_shape(state, na, N_NB, options, N_SCAN_FIXED_L, state->saved_n, &low_us, &high_us, &stable) != 0)
            return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "N scan nq=%llu", (unsigned long long)nq);
        if (stable) ++state->n_stable;
        else ++state->n_unstable;
        for (int c = N_CAND_MIN; c <= N_CAND_MAX; c += N_CAND_STEP) {
            state->n_scores[c] += na >= 2 * (mp_size_t)c ? high_us : low_us;
            ++state->n_counts[c];
        }
    }
    return EXIT_SUCCESS;
}

static void report_outcome(const lmmp_tune_result_1d* l, const lmmp_tune_result_1d* n, const joint_recheck* recheck) {
    char l_line[192], n_line[192], joint_line[160], canonical[160];
    lmmp_tune_format_int_axis(l_line, sizeof(l_line), l, n->name, L_SCAN_FIXED_N);
    lmmp_tune_format_int_axis(n_line, sizeof(n_line), n, l->name, N_SCAN_FIXED_L);
    const char* joint_detail = "joint recheck skipped (requires stable measurements on both axes)";
    const char* joint_recommendation = NULL;
    if (l->available && n->available) {
        snprintf(joint_line, sizeof(joint_line), "joint recheck %u/%zu stable; preinverse point nb=%d na=%d %s",
                 recheck->stable_points, ARRAY_SIZE(joint_grid), JOINT_MAX_NB, JOINT_MAX_NA,
                 recheck->upper_stable ? "stable" : "unstable");
        snprintf(canonical, sizeof(canonical), "recommended joint (%s,%s) = (%.0f, %.0f)",
                 l->name, n->name, l->recommended, n->recommended);
        joint_detail = joint_line;
        joint_recommendation = canonical;
    }
    const char* const details[] = {"metric       axis average time <= best * 1.01", l_line, n_line, joint_detail};
    const lmmp_tune_result_text report = {
        .details = details, .detail_count = ARRAY_SIZE(details), .canonical = joint_recommendation,
        .available = l->available || n->available, .reason = "no stable axis measurements",
    };
    lmmp_tune_print_result_text(&report);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# low=divide_ direct (DIV_DIVIDE default=%llu); high=inv_prediv_+div_mulinv_ (prediv timed)\n",
                       (unsigned long long)lmmp_tune_DIV_DIVIDE_THRESHOLD);
    lmmp_tune_verbosef(options, "# MODM/CACHE/MUL_SSA unbound (default ladder); truncated branch of lmmp_div_ not covered here\n");
    if (scan_l_axis(state, options, progress) != EXIT_SUCCESS ||
        scan_n_axis(state, options, progress) != EXIT_SUCCESS)
        return EXIT_FAILURE;

    lmmp_tune_result_1d l = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_L_THRESHOLD", state->l_scores, state->l_counts, L_CAND_MIN, L_CAND_MAX, L_CAND_STEP,
        (int)state->saved_l, state->l_stable, state->l_stable + state->l_unstable);
    lmmp_tune_result_1d n = lmmp_tune_compute_result_1d_step(
        "DIV_MULINV_N_THRESHOLD", state->n_scores, state->n_counts, N_CAND_MIN, N_CAND_MAX, N_CAND_STEP,
        (int)state->saved_n, state->n_stable, state->n_stable + state->n_unstable);
    l.available = l.available && state->l_stable != 0;
    n.available = n.available && state->n_stable != 0;
    joint_recheck recheck = {0};
    if (l.available && n.available) {
        if (verify_pair(state, options, progress, (mp_size_t)l.recommended, (mp_size_t)n.recommended, &recheck)
            != EXIT_SUCCESS)
            return EXIT_FAILURE;
    } else {
        lmmp_tune_progress_sync_total(progress);
    }
    lmmp_tune_progress_finish(progress);
    report_outcome(&l, &n, &recheck);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"DIV_MULINV_L_THRESHOLD", (double)DIV_MULINV_L_THRESHOLD, (double)lmmp_tune_DIV_MULINV_L_THRESHOLD, false, false},
        {"DIV_MULINV_N_THRESHOLD", (double)DIV_MULINV_N_THRESHOLD, (double)lmmp_tune_DIV_MULINV_N_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_div_mulinv", .consumer = "Division and string conversion preinverse dispatch",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "L 64..1024 step 32; N 768..3456 step 128",
        .inputs = "L: nb=64..1024 step 64 (nq=4*nb); N: nb=768, nq=768..6144 step 256; joint nb=256,512,768,1024",
        .total_points = (L_MAX_NB - L_MIN_NB) / L_STEP_NB + (N_MAX_NQ - N_MIN_NQ) / N_STEP_NQ + 2 + ARRAY_SIZE(joint_grid),
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
