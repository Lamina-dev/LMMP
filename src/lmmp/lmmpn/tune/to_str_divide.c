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

#include "impl/lmmp_macro.h"
#include "impl/str_conv.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: TO_STR_DIVIDE_THRESHOLD。
Dispatch: 进制转换按输入长度选择普通法或分治法。
Forced paths: 只改变根层分派时复用配对读数，影响子问题的候选经完整入口实测。
Equivalence: 对照路径使用相同输入。
Scoring: 按输入网格平均所选路径耗时。
Oracle: 转换结果逐位比较，并检查往返转换。
*/

/* limb→字符串 递归阈值：TO_STR_DIVIDE_THRESHOLD 在 lmmp_to_str_divide_ 每层以该节点
   na 判 basecase。节点先沿幂表下降（numa<p 时同长度换低一层幂），到首个可整除层
   分裂为商 nq≈na-(np+zeros) 与余数 nr<=np+zeros，较大子问题 ≈na/2。低路直调
   basecase（只读输入）；高路绑 T=na 只影响 na>=T 的节点（含同长度下降链），
   恰好代表候选 (sub_n,na]；T<=sub_n 的候选让子问题再入分治，逐候选绑 T 直调
   divide_ 顶部 deployed 实测。divide_ 破坏 numa：高路/deployed 走分段批处理
   计时（每份副本只调用一次）。幂表用全局十进制幂表（归一化+预逆元），与
   to_decimal_ 部署同构；to_str_ 任意基数的逐调用幂表同为减半几何，近似等价。
   TO_STR_BASEPOW_THRESHOLD 的判别不在递归内，保持默认。
   部署约束：候选须 >=3（powers[0] 永不可达的前提）且 <= TO_STR_BASEPOW+1
   （basecase 栈数组按 BASEPOW 定长，DIVIDE 超过它会在生产构建越界）。 */
enum {
    MIN_N = 4, MAX_N = 256, STEP_N = 4, CANDIDATE_MIN = 3, CANDIDATE_MAX = MAX_N, CANDIDATE_STEP = 4,
    CANDIDATE_LAST = CANDIDATE_MIN + (CANDIDATE_MAX - CANDIDATE_MIN) / CANDIDATE_STEP * CANDIDATE_STEP
};
LMMP_STATIC_ASSERT(MAX_N <= TO_STR_BASEPOW_TUNE_STACK_MAX, "grid must fit the basecase stack buffer");

typedef struct {
    mp_byte_t* dst;         /* 输出数字缓冲 */
    mp_srcptr numa;         /* low 路：原始输入直读 */
    mp_ptr pool;            /* high/deployed 路：输入副本池基址 */
    mp_ptr cursor;          /* 批内下一份输入 */
    mp_ptr buf;             /* 工作区：numa 副本 + 递归 tpq */
    mp_size_t pool_stride;
    mp_basepow_t* pows;     /* 全局幂表（归一化，含 invp） */
    int ctop;
    mp_size_t na;
    mp_size_t bind_threshold;
} measure_context;

static void bind_threshold(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_TO_STR_DIVIDE_THRESHOLD = context->bind_threshold;
}

static void reset_low(void* opaque) {
    measure_context* context = opaque;
    context->dst[0] = 0;
}

/* divide_ 破坏输入：每段计时前铺 count 份副本，每次调用从原始输入出发 */
static void reset_batch(void* opaque, mp_size_t count) {
    measure_context* context = opaque;
    for (mp_size_t i = 0; i < count; ++i)
        lmmp_copy(context->pool + i * context->pool_stride, context->numa, context->na);
    context->cursor = context->pool;
}

static mp_limb_t call_basecase(void* opaque) {
    measure_context* context = opaque;
    mp_size_t digits = lmmp_to_str_basecase_(context->dst, context->numa, context->na, DEC_BASE, '0');
    return (mp_limb_t)digits ^ context->dst[0] ^ context->dst[digits - 1];
}

static mp_limb_t call_divide(void* opaque) {
    measure_context* context = opaque;
    lmmp_copy(context->buf, context->cursor, context->na);
    context->cursor += context->pool_stride;
    mp_size_t digits =
        lmmp_to_str_divide_(context->dst, context->buf, context->na, context->pows + context->ctop,
                            context->buf + context->na + 1, '0');
    return (mp_limb_t)digits ^ context->dst[0] ^ context->dst[digits - 1];
}

/* 双路互比：数字串长度与逐字节相等（high 绑 T=na 强制根层分治）；
   成功时返回位数（high 路缓冲内容保留供往返锚点复用），失配返回 -1 */
static mp_size_t check_pair(measure_context* low, measure_context* high) {
    mp_size_t saved = lmmp_tune_TO_STR_DIVIDE_THRESHOLD;
    mp_size_t digits_low = lmmp_to_str_basecase_(low->dst, low->numa, low->na, DEC_BASE, '0');
    lmmp_copy(high->buf, high->numa, high->na);
    lmmp_tune_TO_STR_DIVIDE_THRESHOLD = high->bind_threshold;
    mp_size_t digits_high = lmmp_to_str_divide_(high->dst, high->buf, high->na, high->pows + high->ctop,
                                                high->buf + high->na + 1, '0');
    lmmp_tune_TO_STR_DIVIDE_THRESHOLD = saved;
    if (digits_low != digits_high)
        return (mp_size_t)-1;
    for (mp_size_t i = 0; i < digits_low; ++i)
        if (low->dst[i] != high->dst[i])
            return (mp_size_t)-1;
    return digits_low;
}

/* 往返锚点：用对侧 from_decimal_ 转回 limb，须与原输入全等 */
static int check_roundtrip(mp_srcptr numa, mp_size_t na, const mp_byte_t* digits, mp_size_t ndigits, mp_ptr back) {
    mp_size_t limbs = lmmp_from_decimal_(back, (const char*)digits, ndigits);
    if (limbs != na || lmmp_cmp_(back, numa, na) != 0)
        return 0;
    return 1;
}

/* 候选按步长稀疏，公共 recommend 的逐整数遍历不适用，自行汇总。
   选择域封顶 saved_basepow_bound()：basecase 栈数组 tp[1+TO_STR_BASEPOW_THRESHOLD]
   以 na<=TO_STR_BASEPOW 为界，divide 递归以 na<T 调 basecase ⟹ 安全 T<=BASEPOW+1；
   超限候选仍参与测量与 badness 诊断输出，只是不进入推荐与平坦带 */
static mp_size_t saved_basepow_bound(void) {
    return lmmp_tune_TO_STR_BASEPOW_THRESHOLD + 1;
}

static int measure_deployed(const lmmp_tune_options* options, const measure_context* high, mp_size_t sub_n,
                            double* scores, unsigned long* counts, unsigned* unstable_deployed) {
    for (int candidate = CANDIDATE_MIN; candidate <= (int)sub_n && candidate <= CANDIDATE_MAX;
         candidate += CANDIDATE_STEP) {
        measure_context dep_context = *high;
        dep_context.bind_threshold = (mp_size_t)candidate;
        lmmp_tune_bench dep_bench = {
            .bind = bind_threshold, .reset_batch = reset_batch, .call = call_divide, .context = &dep_context};
        double dep_us, dep_mad;
        unsigned dep_retries;
        if (!lmmp_tune_measure(&dep_bench, options, &dep_us, &dep_mad, &dep_retries)) {
            fprintf(stderr, "deployed measurement failed at na=%llu T=%d\n", (unsigned long long)high->na, candidate);
            return EXIT_FAILURE;
        }
        /* 与配对测量同一规则：重试耗尽仍超限的样本保留计分，但计入不稳定并在汇总中提示 */
        if (dep_mad > options->mad_limit)
            ++*unstable_deployed;
        scores[candidate] += dep_us;
        ++counts[candidate];
        lmmp_tune_verbosef(options, "# deployed na=%llu T=%d us=%.6f mad=%.6f retries=%u\n", (unsigned long long)high->na, candidate, dep_us,
               dep_mad, dep_retries);
    }
    return EXIT_SUCCESS;
}

typedef struct {
    mp_ptr storage, anchor;
    mp_byte_t* digits_low;
    mp_byte_t* digits_high;
    mp_size_t digitspl, pool_stride;
    double scores[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_threshold;
    unsigned stable_points, unstable_points, unstable_deployed;
    bool threshold_saved;
} tune_state;

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->digitspl = lmmp_bases_table[DEC_BASE - 2].digits_in_limb;
    const mp_size_t max_digits = MAX_N * LIMB_BITS / 3 + 16; /* 位数上界（log10(2)<1/3） */
    const mp_size_t work_size = 4 * MAX_N + 64;              /* numa 副本 + 各层商空间（约 2n） */
    state->pool_stride = MAX_N + 2;
    state->storage = alloc_limbs(2 * (MAX_N + 4) + work_size + LMMP_TUNE_BATCH_COPIES * state->pool_stride);
    state->digits_low = lmmp_alloc(max_digits);
    state->digits_high = lmmp_alloc(max_digits);
    state->anchor = alloc_limbs(MAX_N + 4);
    if (state->storage == NULL || state->digits_low == NULL || state->digits_high == NULL || state->anchor == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    state->saved_threshold = lmmp_tune_TO_STR_DIVIDE_THRESHOLD;
    state->threshold_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->threshold_saved) lmmp_tune_TO_STR_DIVIDE_THRESHOLD = state->saved_threshold;
    if (state->digits_low != NULL) lmmp_free(state->digits_low);
    if (state->digits_high != NULL) lmmp_free(state->digits_high);
    if (state->anchor != NULL) lmmp_free(state->anchor);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_size(tune_state* state, const lmmp_tune_options* options, mp_size_t na) {
    mp_ptr numa_orig = state->storage;
    fill_random(numa_orig, na, options->seed + 2 * na);

    /* 幂表层次（镜像 to_decimal_） */
    mp_size_t digits = lmmp_to_str_len_(numa_orig, na, DEC_BASE);
    mp_size_t grps = (digits - 1) / state->digitspl + 1;
    int ctop;
    mp_basepow_t* pows = lmmp_dec_pow_table_(grps, &ctop);

    /* sub_n：从顶层降到首个可整除层，较大子问题规模（adjust<=1 计入上界） */
    int k = ctop;
    while (k > 1 && na + 1 <= pows[k].np + pows[k].zeros) --k;
    mp_size_t nr = pows[k].np + pows[k].zeros;
    mp_size_t sub_n = nr > na + 1 - nr ? nr : na + 1 - nr;

    mp_ptr pool = numa_orig + MAX_N + 4;
    mp_ptr buf = pool + LMMP_TUNE_BATCH_COPIES * state->pool_stride;
    measure_context low_context = {.dst = state->digits_low, .numa = numa_orig,
                                   .pool_stride = state->pool_stride, .pows = pows, .ctop = ctop,
                                   .na = na, .bind_threshold = state->saved_threshold};
    measure_context high_context = {.dst = state->digits_high, .numa = numa_orig,
                                    .pool = pool, .cursor = pool, .buf = buf,
                                    .pool_stride = state->pool_stride, .pows = pows, .ctop = ctop,
                                    .na = na, .bind_threshold = na};
    mp_size_t digits_cnt = check_pair(&low_context, &high_context);
    if (digits_cnt == (mp_size_t)-1) {
        fprintf(stderr, "to_str divide pair mismatch at na=%llu\n", (unsigned long long)na);
        return EXIT_FAILURE;
    }
    if (!check_roundtrip(numa_orig, na, state->digits_high, digits_cnt, state->anchor)) {
        fprintf(stderr, "to_str roundtrip mismatch at na=%llu\n", (unsigned long long)na);
        return EXIT_FAILURE;
    }

    lmmp_tune_bench low_bench = {
        .bind = bind_threshold, .reset = reset_low, .call = call_basecase, .context = &low_context};
    lmmp_tune_bench high_bench = {
        .bind = bind_threshold, .reset_batch = reset_batch, .call = call_divide, .context = &high_context};
    double low_us, low_mad, high_us, high_mad;
    unsigned retries;
    bool stable;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, &low_us, &low_mad, &high_us, &high_mad,
                                &retries, &stable)) {
        fprintf(stderr, "measurement failed at na=%llu\n", (unsigned long long)na);
        return EXIT_FAILURE;
    }
    if (stable) ++state->stable_points;
    else ++state->unstable_points;
    lmmp_tune_verbosef(options, "%llu %.6f %.6f %.6f %.6f %u %u %llu\n", (unsigned long long)na, low_us, low_mad,
                       high_us, high_mad, retries, stable, (unsigned long long)sub_n);
    for (int c = CANDIDATE_MIN; c <= CANDIDATE_MAX; c += CANDIDATE_STEP) {
        if ((mp_size_t)c <= sub_n) continue;
        state->scores[c] += na >= (mp_size_t)c ? high_us : low_us;
        ++state->counts[c];
    }
    return measure_deployed(options, &high_context, sub_n, state->scores, state->counts, &state->unstable_deployed);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_verbosef(options, "# high=to_str_divide_ with T=na (root-only incl. same-length power descent); T<=sub_n candidates measured deployed\n");
    lmmp_tune_verbosef(options, "# na low_us low_mad high_us high_mad retries stable sub_n\n");

    for (mp_size_t na = MIN_N; na <= MAX_N; na += STEP_N) {
        if (measure_size(state, options, na) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "na=%llu", (unsigned long long)na);
    }
    lmmp_tune_progress_finish(progress);
    lmmp_tune_verbosef(options, "unstable deployed samples=%u\n", state->unstable_deployed);
    char deployment_quality[64];
    snprintf(deployment_quality, sizeof(deployment_quality), "quality      %u unstable deployed timing samples",
             state->unstable_deployed);
    const int select_max = (int)LMMP_MIN(saved_basepow_bound(), (mp_size_t)CANDIDATE_MAX);
    lmmp_tune_report_scores(options, "TO_STR_DIVIDE_THRESHOLD", state->scores, state->counts, CANDIDATE_MIN,
                            select_max, CANDIDATE_STEP, (int)state->saved_threshold, state->stable_points,
                            state->stable_points + state->unstable_points, "root path", deployment_quality);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"TO_STR_DIVIDE_THRESHOLD", (double)TO_STR_DIVIDE_THRESHOLD, (double)lmmp_tune_TO_STR_DIVIDE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_to_str_divide", .consumer = "Recursive to_str_ and to_decimal_ dispatch",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "3..255 step 4, bounded by TO_STR_BASEPOW_THRESHOLD + 1",
        .inputs = "na=4..256 step 4; root pairing and deployed child scan",
        .total_points = (MAX_N - MIN_N) / STEP_N + 1,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
