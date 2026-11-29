/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation, either version 3 of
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
#include "tune/common.h"
#include "tune/kernels.h"
#include "tune/params.h"
#include "tune/report.h"

/* 候选下界=分派地板：mul_ 档2 的 toom42 分支靠档1 nb<MUL_TOOM22_THRESHOLD 兜住
   toom42 契约要求 nb>=20，阈值低于 20 会让 (35,19) 类形状违约（Release UB）。
   若将来要支持更小的平衡乘法阈值，须先把该耦合与不平衡分派条件分离。
   扫描起点 5：toom22 契约 2*nb>na+4 在平衡形状上要求 n>=5。 */
enum { MIN_N = 5, MAX_N = 48, CANDIDATE_MIN = 20, CANDIDATE_MAX = MAX_N + 4 };

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t n;
    mp_size_t threshold;
} measure_context;

/* 两路均直调算法内核，不依赖运行时分派选路；每个测量批次前把阈值恢复为默认值，
   保证递归子问题沿真实部署梯子分派（只强制根层）。 */
static void bind_default(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_MUL_TOOM22_THRESHOLD = context->threshold;
}

static void reset_output(void* opaque) {
    measure_context* context = opaque;
    lmmp_zero(context->dst, 2 * context->n);
}

static mp_limb_t fingerprint(mp_srcptr p, mp_size_t n) {
    return p[0] + p[n - 1];
}

/* 递归阈值只强制根层（设计稿 §4.2）：低路直调 hard 分派（n<=19 查表、其余 basecase），
   高路直调 toom22 内核，两路的子问题都沿默认运行时阈值分派。若用 T=n 经完整入口强制
   高路，子问题会被同一边界值压回 basecase（如 n=48 的子问题 24 本应再入 toom22），
   系统性抬高 high 耗时、把交叉点假性推高。
   子问题经宏首分支按同一边界值（MUL_TOOM22_THRESHOLD）分派，根层两级子乘规模为
   ceil(n/2)（v0/vm1）与 floor(n/2)（vinf）：候选 T 与默认阈值分居任一级两侧时，
   部署子路径（递归↔hard）与测量路径不同，此类候选逐个按 T 绑定实测部署路径；
   更深层节点 <=MAX_N/4=12 恒低于候选与默认阈值下界 20，两级判据即全路径等价。 */
static mp_limb_t call_mul_low(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_mul_hard_n_(context->dst, context->numa, context->numb, context->n);
    return fingerprint(context->dst, 2 * context->n);
}

static mp_limb_t call_mul_high(void* opaque) {
    measure_context* context = opaque;
    lmmp_mul_toom22_(context->dst, context->numa, context->n, context->numb, context->n);
    return fingerprint(context->dst, 2 * context->n);
}

static void print_info(void) {
    printf("program=tune_lmmpn_mul_toom22\n");
    printf("parameter=MUL_TOOM22_THRESHOLD\n");
    printf("binding_mode=runtime-branch\n");
    printf("default=%llu\n", (unsigned long long)MUL_TOOM22_THRESHOLD);
    printf("current=%llu\n", (unsigned long long)lmmp_tune_MUL_TOOM22_THRESHOLD);
    printf("candidate_range=%d..%d\n", CANDIDATE_MIN, CANDIDATE_MAX);
    printf("input_range=%d..%d\n", MIN_N, MAX_N);
    lmmp_tune_print_env();
}

int main(int argc, char** argv) {
    lmmp_tune_options options;
    lmmp_tune_options_init(&options);
    if (!lmmp_tune_parse(argc, argv, &options))
        return EXIT_FAILURE;
    if (options.action == LMMP_TUNE_HELP) {
        lmmp_tune_usage("tune_lmmpn_mul_toom22");
        return EXIT_SUCCESS;
    }

    lmmp_set_abort_fn(lmmp_tune_abort);
    lmmp_global_init();
    if (options.action == LMMP_TUNE_INFO) {
        print_info();
        lmmp_global_deinit();
        return EXIT_SUCCESS;
    }
    if (options.action == LMMP_TUNE_CURRENT) {
        lmmp_tune_print_current("MUL_TOOM22_THRESHOLD", (unsigned long long)MUL_TOOM22_THRESHOLD,
                                (unsigned long long)lmmp_tune_MUL_TOOM22_THRESHOLD);
        lmmp_global_deinit();
        return EXIT_SUCCESS;
    }

    const mp_size_t input_stride = MAX_N + 4;
    const mp_size_t output_stride = 2 * input_stride + 4;
    mp_ptr storage = alloc_limbs(2 * input_stride + 2 * output_stride);
    if (storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        lmmp_global_deinit();
        return EXIT_FAILURE;
    }
    mp_ptr numa = storage;
    mp_ptr numb = storage + input_stride;
    mp_ptr low = storage + 2 * input_stride;
    mp_ptr high = low + output_stride;
    double scores[CANDIDATE_MAX + 1] = {0};
    unsigned long counts[CANDIDATE_MAX + 1] = {0};
    const mp_size_t saved_threshold = lmmp_tune_MUL_TOOM22_THRESHOLD;
    unsigned stable_inputs = 0, unstable_inputs = 0;

    const lmmp_tune_param_value parameter = {
        .name = "MUL_TOOM22_THRESHOLD",
        .default_value = (double)MUL_TOOM22_THRESHOLD,
        .current_value = (double)saved_threshold,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mul_toom22",
        .binding_mode = "runtime-branch",
        .consumer = "balanced multiplication root dispatch; hard/basecase versus toom22",
        .params = &parameter,
        .param_count = 1,
        .candidates = "20..52 step 1",
        .inputs = "balanced n=5..48 step 1 (44 points)",
        .total_points = MAX_N - MIN_N + 1,
    };
    lmmp_tune_progress progress;
    if (!lmmp_tune_run_begin(&options, &spec, &progress)) {
        lmmp_free(storage);
        lmmp_global_deinit();
        return EXIT_FAILURE;
    }

    int result = EXIT_SUCCESS;
    for (mp_size_t n = MIN_N; n <= MAX_N; ++n) {
        fill_random(numa, n, (mp_limb_t)(options.seed + 4 * n));
        fill_random(numb, n, (mp_limb_t)(options.seed + 4 * n + 1));

        measure_context low_context = {.dst = low, .numa = numa, .numb = numb, .n = n, .threshold = saved_threshold};
        measure_context high_context = {.dst = high, .numa = numa, .numb = numb, .n = n, .threshold = saved_threshold};
        lmmp_tune_mul_hard_n_(low, numa, numb, n);
        lmmp_mul_toom22_(high, numa, n, numb, n);
        if (lmmp_cmp_(low, high, 2 * n) != 0) {
            fprintf(stderr, "mul result mismatch at n=%llu\n", (unsigned long long)n);
            result = EXIT_FAILURE;
            break;
        }

        lmmp_tune_bench low_bench = {
            .bind = bind_default, .reset = reset_output, .call = call_mul_low, .context = &low_context};
        lmmp_tune_bench high_bench = {
            .bind = bind_default, .reset = reset_output, .call = call_mul_high, .context = &high_context};
        double low_us, low_mad, high_us, high_mad;
        unsigned retries;
        bool stable;
        if (!lmmp_tune_measure_pair(&low_bench, &high_bench, &options, &low_us, &low_mad, &high_us, &high_mad,
                                    &retries, &stable)) {
            fprintf(stderr, "measurement failed at n=%llu\n", (unsigned long long)n);
            result = EXIT_FAILURE;
            break;
        }
        lmmp_tune_verbosef(&options,
                           "point n=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f retries=%u stable=%d\n",
                           (unsigned long long)n, low_us, low_mad, high_us, high_mad, retries, stable);
        if (!stable) {
            ++unstable_inputs;
            lmmp_tune_progress_step(&progress, "n=%llu unstable", (unsigned long long)n);
            continue;
        }

        /* 每个候选先在同一行内算出应选路径的耗时；任一路不稳定就整行不计分，
           保证所有候选使用同一组稳定输入。 */
        double row_us[CANDIDATE_MAX + 1] = {0};
        bool row_ready[CANDIDATE_MAX + 1] = {false};
        const mp_size_t sub_n = n - (n >> 1);
        const mp_size_t deploy_max = n < (mp_size_t)CANDIDATE_MAX ? n : (mp_size_t)CANDIDATE_MAX;
        mp_size_t deploy_lo, deploy_hi;
        if (sub_n < saved_threshold) {
            for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
                if ((mp_size_t)candidate > sub_n) {
                    row_us[candidate] = n >= (mp_size_t)candidate ? high_us : low_us;
                    row_ready[candidate] = true;
                }
            }
            deploy_lo = CANDIDATE_MIN;
            deploy_hi = sub_n < deploy_max ? sub_n : deploy_max;
        } else {
            for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
                if ((mp_size_t)candidate > n) {
                    row_us[candidate] = low_us;
                    row_ready[candidate] = true;
                } else if ((mp_size_t)candidate <= (n >> 1)) {
                    row_us[candidate] = high_us;
                    row_ready[candidate] = true;
                }
            }
            deploy_lo = (n >> 1) + 1;
            deploy_hi = deploy_max;
        }

        bool row_stable = true;
        for (mp_size_t candidate = deploy_lo; candidate <= deploy_hi; ++candidate) {
            measure_context deploy_context = {.dst = high, .numa = numa, .numb = numb, .n = n,
                                              .threshold = candidate};
            lmmp_tune_MUL_TOOM22_THRESHOLD = candidate;
            lmmp_mul_toom22_(high, numa, n, numb, n);
            lmmp_tune_MUL_TOOM22_THRESHOLD = saved_threshold;
            if (lmmp_cmp_(low, high, 2 * n) != 0) {
                fprintf(stderr, "mul deployed mismatch at n=%llu candidate=%llu\n", (unsigned long long)n,
                        (unsigned long long)candidate);
                result = EXIT_FAILURE;
                break;
            }
            lmmp_tune_bench deploy_bench = {
                .bind = bind_default, .reset = reset_output, .call = call_mul_high, .context = &deploy_context};
            double dep_us, dep_mad;
            unsigned dep_retries;
            if (!lmmp_tune_measure(&deploy_bench, &options, &dep_us, &dep_mad, &dep_retries)) {
                fprintf(stderr, "deployed measurement failed at n=%llu candidate=%llu\n", (unsigned long long)n,
                        (unsigned long long)candidate);
                result = EXIT_FAILURE;
                break;
            }
            const bool dep_stable = dep_mad <= options.mad_limit;
            lmmp_tune_verbosef(
                &options,
                "deployed n=%llu candidate=%llu us=%.6f mad=%.6f retries=%u stable=%d\n",
                (unsigned long long)n, (unsigned long long)candidate, dep_us, dep_mad, dep_retries, dep_stable);
            if (!dep_stable) {
                row_stable = false;
                break;
            }
            row_us[candidate] = dep_us;
            row_ready[candidate] = true;
        }
        if (result != EXIT_SUCCESS)
            break;
        if (!row_stable) {
            ++unstable_inputs;
            lmmp_tune_progress_step(&progress, "n=%llu unstable", (unsigned long long)n);
            continue;
        }
        for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate) {
            if (!row_ready[candidate]) {
                fprintf(stderr, "internal error: candidate %d was not measured at n=%llu\n", candidate,
                        (unsigned long long)n);
                result = EXIT_FAILURE;
                break;
            }
            scores[candidate] += row_us[candidate];
            ++counts[candidate];
        }
        if (result != EXIT_SUCCESS)
            break;
        ++stable_inputs;
        lmmp_tune_progress_step(&progress, "n=%llu", (unsigned long long)n);
    }

    if (result == EXIT_SUCCESS) {
        for (int candidate = CANDIDATE_MIN; candidate <= CANDIDATE_MAX; ++candidate)
            if (counts[candidate] != 0)
                lmmp_tune_verbosef(&options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                                   scores[candidate] / (double)counts[candidate], counts[candidate]);
        lmmp_tune_verbosef(&options, "summary stable_inputs=%u unstable_inputs=%u\n", stable_inputs, unstable_inputs);
        lmmp_tune_progress_finish(&progress);
        lmmp_tune_result_1d recommendation =
            lmmp_tune_compute_result_1d("MUL_TOOM22_THRESHOLD", scores, counts, CANDIDATE_MIN, CANDIDATE_MAX,
                                        (int)saved_threshold, stable_inputs, spec.total_points);
        lmmp_tune_print_result_1d(&recommendation);
    }

    lmmp_tune_run_end(&options, &progress);
    lmmp_tune_MUL_TOOM22_THRESHOLD = saved_threshold;
    lmmp_free(storage);
    lmmp_global_deinit();
    return result;
}
