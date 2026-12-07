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
Tune target: INV_MODM_THRESHOLD。
Dispatch: 逆元牛顿迭代按阈值选择余量乘积的实现。
Forced paths: 在完整递归入口中绑定候选阈值。
Equivalence: 对照路径使用相同输入。
Scoring: 按相同输入计入各候选的耗时。
Oracle: 用逆元的乘积恒等式验证。
*/

/* 牛顿步残差积 plain ↔ 梅森分派阈值：INV_MODM_THRESHOLD 在 newton_ 每步内部
   （na<T || mn>=na+nr → plain mul，否则 mul_mersenne_ 分发 dc/fft），不是
   根分派，无法用低/高曲线复用评分 → 全 deployed 扫描：逐 (根 na, 候选 T)
   绑 T 直调完整 newton_ 实测。INV_NEWTON 的默认值固定了梯子深度；
   MUL_MERSENNE_* 不绑定、沿默认分发梯子。
   另测 T=极大（全 plain）/T=极小（全 mersenne）两条参考曲线。
   恒等式锚点 a*(in+B^na) ∈ [B^2na-2a, B^2na)。 */
enum { MIN_N = 32, MAX_N = 512, STEP_N = 32, CANDIDATE_MIN = 16, CANDIDATE_MAX = 256, CANDIDATE_STEP = 16 };

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na;
    mp_size_t bind_threshold;
} measure_context;

static void bind_threshold(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_INV_MODM_THRESHOLD = context->bind_threshold;
}

static void reset_output(void* opaque) {
    measure_context* context = opaque;
    lmmp_zero(context->dst, context->na);
}

static mp_limb_t call_newton(void* opaque) {
    measure_context* context = opaque;
    lmmp_invappr_newton_(context->dst, context->numa, context->na);
    return context->dst[0] ^ context->dst[context->na - 1];
}

/* 恒等式锚点：in = floor((B^2na-1)/a) - B^na + [0|-1]。
   上界：p = a*(in+B^na) <= B^2na-1；精确性：库除法算 q=floor((B^2na-1)/a)，
   要求 in == q-B^na 或 q-B^na-1。scratch 需 6na+8 limb。 */
static int check_identity(mp_srcptr numa, mp_size_t na, mp_srcptr in, mp_ptr scratch) {
    lmmp_mul_(scratch, numa, na, in, na);
    lmmp_add_n_(scratch + na, scratch + na, numa, na);
    mp_limb_t cy = lmmp_add_1_(scratch, scratch, 2 * na, 1);
    if (cy)
        return 0;
    lmmp_sub_1_(scratch, scratch, 2 * na, 1);
    mp_ptr N = scratch + 2 * na;
    for (mp_size_t i = 0; i < 2 * na; ++i) N[i] = LIMB_MAX;
    N[2 * na] = 0;
    mp_ptr q = scratch + 4 * na + 2;
    mp_ptr r = scratch + 5 * na + 3;
    lmmp_div_(q, r, N, 2 * na + 1, numa, na);
    /* q = B^na + in + [0|1]（na+1 limb，顶 limb ∈ {1,2}）。
       契约只允许 in 低估 1，in > q_low 直接拒绝，in < q_low 须恰为 q_low-1 */
    if (q[na] != 1 && q[na] != 2)
        return 0;
    int c = lmmp_cmp_(in, q, na);
    if (c == 0)
        return 1;
    if (c > 0)
        return 0;
    mp_size_t i = 0;
    while (i < na && q[i] == 0)
        ++i;
    if (i == na || q[i] - 1 != in[i])
        return 0;
    for (mp_size_t j = i + 1; j < na; ++j)
        if (q[j] != in[j])
            return 0;
    for (mp_size_t j = 0; j < i; ++j)
        if (in[j] != LIMB_MAX)
            return 0;
    return 1;
}

typedef struct {
    mp_ptr storage;
    mp_ptr numa, out, ref, scratch;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_points, unstable_points;
    bool threshold_saved;
} tune_state;

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t stride = MAX_N + 4;
    state->storage = alloc_limbs(3 * stride + 6 * MAX_N + 16);
    if (state->storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->out = state->numa + stride;
    state->ref = state->out + stride;
    state->scratch = state->ref + stride;
    state->saved_threshold = lmmp_tune_INV_MODM_THRESHOLD;
    state->threshold_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->threshold_saved) lmmp_tune_INV_MODM_THRESHOLD = state->saved_threshold;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_size(tune_state* state, const lmmp_tune_options* options, mp_size_t n) {
    fill_random(state->numa, n, (mp_limb_t)(options->seed + 4 * n));
    lmmp_tune_INV_MODM_THRESHOLD = state->saved_threshold;
    lmmp_invappr_newton_(state->ref, state->numa, n);
    if (!check_identity(state->numa, n, state->ref, state->scratch)) {
        fprintf(stderr, "inv identity mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    /* 参考曲线：全 plain（T=MAX_N+1）与全 mersenne（T=1） */
    for (int pass = 0; pass < 2; ++pass) {
        measure_context ctx = {.dst = state->out, .numa = state->numa, .na = n,
                               .bind_threshold = pass == 0 ? MAX_N + 1 : 1};
        lmmp_tune_bench bench = {.bind = bind_threshold, .reset = reset_output, .call = call_newton, .context = &ctx};
        double us, mad;
        unsigned retries;
        if (!lmmp_tune_measure(&bench, options, &us, &mad, &retries)) {
            fprintf(stderr, "reference measurement failed at n=%llu pass=%d\n", (unsigned long long)n, pass);
            return EXIT_FAILURE;
        }
        lmmp_tune_verbosef(options, "# ref n=%llu %s us=%.6f mad=%.6f retries=%u\n", (unsigned long long)n,
                           pass == 0 ? "all_plain" : "all_mersenne", us, mad, retries);
    }
    for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; candidate += CANDIDATE_STEP) {
        measure_context ctx = {.dst = state->out, .numa = state->numa, .na = n,
                               .bind_threshold = (mp_size_t)candidate};
        lmmp_tune_INV_MODM_THRESHOLD = (mp_size_t)candidate;
        lmmp_invappr_newton_(state->out, state->numa, n);
        lmmp_tune_INV_MODM_THRESHOLD = state->saved_threshold;
        if (!check_identity(state->numa, n, state->out, state->scratch)) {
            fprintf(stderr, "candidate identity mismatch at n=%llu T=%d\n", (unsigned long long)n, candidate);
            return EXIT_FAILURE;
        }
        lmmp_tune_bench bench = {.bind = bind_threshold, .reset = reset_output, .call = call_newton, .context = &ctx};
        double us, mad;
        unsigned retries;
        if (!lmmp_tune_measure(&bench, options, &us, &mad, &retries)) {
            fprintf(stderr, "measurement failed at n=%llu T=%d\n", (unsigned long long)n, candidate);
            return EXIT_FAILURE;
        }
        int stable = mad <= options->mad_limit;
        if (stable) ++state->stable_points;
        else ++state->unstable_points;
        lmmp_tune_verbosef(options, "%llu %d %.6f %.6f %u %d\n", (unsigned long long)n, candidate, us, mad, retries,
                           stable);
        state->scores[candidate] += us;
        ++state->counts[candidate];
    }
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# candidate_range=%d..%d step=%d input=root na %d..%d step=%d\n", CANDIDATE_MIN,
                       CANDIDATE_MAX, CANDIDATE_STEP, MIN_N, MAX_N, STEP_N);
    lmmp_tune_verbosef(options, "# full deployed scan: threshold gates every Newton step, no root-only curve reuse\n");
    lmmp_tune_verbosef(options, "# INV_NEWTON=%llu pins ladder depth; MUL_MERSENNE_* unbound (default dispatch)\n",
                       (unsigned long long)lmmp_tune_INV_NEWTON_THRESHOLD);
    lmmp_tune_verbosef(options, "# n candidate us mad retries stable\n");

    for (mp_size_t n = MIN_N; n <= MAX_N; n += STEP_N) {
        if (measure_size(state, options, n) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "na=%llu", (unsigned long long)n);
    }
    lmmp_tune_progress_finish(progress);
    lmmp_tune_report_scores(options, "INV_MODM_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN, CANDIDATE_MAX,
                            CANDIDATE_STEP, (int)state->saved_threshold, state->stable_points,
                            state->stable_points + state->unstable_points, NULL, NULL);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"INV_MODM_THRESHOLD", (double)INV_MODM_THRESHOLD, (double)lmmp_tune_INV_MODM_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_inv_modm", .consumer = "Residual product in invappr_newton_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "16..256 step 16",
        .inputs = "Root na=32..512 step 32",
        .total_points = (MAX_N - MIN_N) / STEP_N + 1,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
