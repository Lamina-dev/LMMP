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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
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
#include <string.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/kernels.h"
#include "tune/params.h"

/*
Tune target: CBRT_INVNEWTON_EXP_SCALE, CBRT_INVNEWTON_MIN_ROOT。
Dispatch: 立方根入口按输入长和根长选择分治路径或牛顿路径。
Forced paths: 用完整立方根入口分别强制两路，并用分支计数确认。
Equivalence: 对照路径使用相同输入。
Scoring: 在同一组稳定点按相对较快路径的损失联合计分。
Oracle: 验证取整契约与两路结果。
*/

/* CBRT_INVNEWTON_EXP_SCALE（下称 A0）与 CBRT_INVNEWTON_MIN_ROOT（下称 C）是 lmmp_cbrt_ 根分派的
   double 阈值：!dstr 且 na/A0 + ln(C) <= ln(ns) 时走牛顿逆立方根（high），否则走 knorm +
   lmmp_cbrt_divide_（low）；ns = (na+2)/3+nf+1 是根长 limb 数，分界线 ns = C*exp(na/A0)。
   分派只读一次、两条分支内部都不再读这两个阈值 ⟹ 部署路径恒等于两条分支之一，强制绑定干净。

   测量：网格 na 列 x ns 档位行，每点两条分支各经完整入口 lmmp_cbrt_ 强制测一遍（恒走 newton：
   A0 极大且 C 极小；恒走 divide：C 极大），逐点配对。两路的 FFT 取整相位随 ns 不同，单点比值
   带确定的锯齿；每点的 ns 在档位上叠加种子派生的抖动（幅度不超过档位的 1/16），不同种子的
   轮次落到不同相位，跨轮合并即得平滑趋势。强制是否生效由 tune 库的分支计数
   lmmp_tune_cbrt_newton_hits 核对：强制 newton 的一次调用计数须恰增 1、强制 divide 须不增，
   计时期间累计计数须等于 high 路的调用次数（low 路每次调用都须走 divide）。
   oracle：low 过 floor 恒等式 s^3 <= numa*B^(3nf) < (s+1)^3，high 属于 {s, s+1}。
   不满足 lmmp_cbrt_newton_ 契约（nf >= 2 且 3*nf >= 2*na2+3，na2 = 3*ceil(na/3) 为归一化长度）
   的点不能强制 newton，不入网格。
   MAD 超限且重试耗尽的不稳定点读数不可靠，逐行打印但不入评分与交叉点。

   评分（部署选择式）：候选 (A0,C) 在每个网格点按分派式选路，累加所选路径耗时相对较快路径的
   相对超出后取平均，二维 argmin 为推荐值，另报平坦带。对照口径：逐列比值（newton/divide）
   保序回归后插值的实测交叉点，及其对 ln(ns) = ln(C) + na/A0 的最小二乘拟合。
   候选须对一切 na >= 1 给出分界根长 >= na+4（lmmp_cbrt_newton_ 契约的充分条件），否则拒绝。
   CBRT_NEWTON_MODM_THRESHOLD 与梅森乘法内部的各阈值保持默认。 */
enum {
    NA_COUNT = 24,
    NS_LEVELS = 24,      /* ns 档位表取 1500*2^(k/4) 的整数值 */
    NS_TOP_LEVEL = NS_LEVELS - 1,
    CAND_MAX = 32,       /* 每个参数的候选数上限（含并入的现值） */
    MAX_NA = 1024,
    MAX_NS = 85771,      /* 最高档位加最大抖动，缓冲区按此分配 */
    MAX_ROOT = MAX_NS + 2,
    DEFAULT_MAX_NS = 48000,
    JITTER_DIV = 16,     /* ns 抖动幅度不超过档位的 1/JITTER_DIV */
    A0_MIN = 90,         /* 默认候选 A0 = 90..168 步 6 */
    A0_MAX = 168,
    A0_STEP = 6,
    C_MIN = 2770,        /* 默认候选 C = 2770..4170 步 100 */
    C_MAX = 4170,
    C_STEP = 100
};
static const mp_size_t na_values[NA_COUNT] = {1,  2,  3,  4,  6,   8,   11,  16,  24,  32,  48,  64,
                                              96, 128, 160, 192, 224, 256, 288, 320, 352, 384, 448, 512};
static const mp_size_t ns_levels[NS_LEVELS] = {1500,  1784,  2121,  2523,  3000,  3568,  4243,  5045,
                                               6000,  7135,  8485,  10091, 12000, 14270, 16971, 20182,
                                               24000, 28541, 33941, 40363, 48000, 57082, 67882, 80726};

typedef struct {
    double a0[CAND_MAX], c[CAND_MAX];
    unsigned a0_count, c_count;
    char candidate_description[2 * CAND_MAX * 24 + 64];
    char input_description[112];
    mp_size_t max_ns;
} cli_context;

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na, nf, nR;
    mp_limb_t calls;
} bench_context;

typedef struct {
    mp_ptr dst_low, dst_high, numa;
    mp_ptr sq, cb, t, big, sa, sb;
} buffers;

typedef struct {
    mp_size_t na, ns;
    double low_us, high_us, ln_ns;
} point;

/* 强制绑定的极值：A0 极大且 C 极小 ⟹ na/A0 + ln(C) << ln(ns) 恒走 newton；C 极大 ⟹ ns < C 恒走 divide */
static void bind_divide(void* opaque) {
    (void)opaque;
    lmmp_tune_CBRT_INVNEWTON_EXP_SCALE = 1.0;
    lmmp_tune_CBRT_INVNEWTON_MIN_ROOT = 1e300;
}

static void bind_newton(void* opaque) {
    (void)opaque;
    lmmp_tune_CBRT_INVNEWTON_EXP_SCALE = 1e300;
    lmmp_tune_CBRT_INVNEWTON_MIN_ROOT = 1e-300;
}

static void reset_output(void* opaque) {
    bench_context* context = opaque;
    lmmp_zero(context->dst, context->nR);
}

static mp_limb_t call_entry(void* opaque) {
    bench_context* context = opaque;
    ++context->calls;
    lmmp_cbrt_(context->dst, NULL, context->numa, context->na, context->nf);
    return context->dst[0] ^ context->dst[context->nR - 1];
}

/* floor 恒等式：s^3 <= numa*B^(3nf) < (s+1)^3（s 取归一化长度） */
static int check_floor(const buffers* b, mp_srcptr s, mp_size_t nR, mp_srcptr numa, mp_size_t na, mp_size_t nf) {
    mp_size_t rn = nR;
    while (rn > 0 && s[rn - 1] == 0) --rn;
    if (rn == 0)
        return 0;
    mp_size_t nl = na + 3 * nf;
    mp_size_t l = 3 * rn + 2 > nl ? 3 * rn + 2 : nl;
    mp_limb_t cy;
    lmmp_sqr_(b->sq, s, rn);
    lmmp_mul_(b->cb, b->sq, 2 * rn, s, rn);
    lmmp_zero(b->t, 3 * rn + 3);
    lmmp_copy(b->t, b->cb, 3 * rn);
    cy = lmmp_addmul_1_(b->t, b->sq, 2 * rn, 3);
    cy = lmmp_add_1_(b->t + 2 * rn, b->t + 2 * rn, rn + 1, cy);
    cy = lmmp_addmul_1_(b->t, s, rn, 3);
    lmmp_add_1_(b->t + rn, b->t + rn, 2 * rn + 2, cy);
    lmmp_add_1_(b->t, b->t, 3 * rn + 2, 1);
    lmmp_zero(b->big, l);
    lmmp_copy(b->big + 3 * nf, numa, na);
    lmmp_zero(b->sa, l);
    lmmp_zero(b->sb, l);
    lmmp_copy(b->sa, b->cb, 3 * rn);
    lmmp_copy(b->sb, b->big, l);
    if (lmmp_cmp_(b->sa, b->sb, l) > 0)
        return 0;
    lmmp_zero(b->sa, l);
    lmmp_zero(b->sb, l);
    lmmp_copy(b->sa, b->big, l);
    lmmp_copy(b->sb, b->t, 3 * rn + 2);
    return lmmp_cmp_(b->sa, b->sb, l) < 0;
}

/* high 属于 {low, low+1} */
static int check_rounded(const buffers* b, mp_srcptr high, mp_srcptr low, mp_size_t nR) {
    if (lmmp_cmp_(high, low, nR) == 0)
        return 1;
    lmmp_copy(b->t, low, nR);
    lmmp_add_1_(b->t, b->t, nR, 1);
    return lmmp_cmp_(high, b->t, nR) == 0;
}

/* 候选须对一切 na >= 1 给出分界根长 C*exp(na/A0) >= na+4（lmmp_cbrt_newton_ 对归一化长度
   3*ceil(na/3) 的契约 3*nf >= 2*na2+3 的充分条件）：
   phi(na) = ln(C) + na/A0 - ln(na+4) 是 na 的凸函数，A0 >= 5 时最小点在 na = A0-4，否则在 na = 1 */
static bool contract_safe(double a0, double c) {
    const double phi_min = a0 >= 5.0 ? log(c) + 1.0 - 4.0 / a0 - log(a0) : log(c) + 1.0 / a0 - log(5.0);
    return phi_min >= 0.0;
}

static bool parse_option(void* opaque, const char* option, const char* value) {
    cli_context* cli = opaque;
    if (strcmp(option, "--exp-scale") == 0 || strcmp(option, "--min-root") == 0) {
        const bool is_scale = option[2] == 'e';
        double* list = is_scale ? cli->a0 : cli->c;
        unsigned* count = is_scale ? &cli->a0_count : &cli->c_count;
        if (!lmmp_tune_parse_doubles(value, list, CAND_MAX - 1, count)) {
            fprintf(stderr, "%s requires 1..%d comma separated positive numbers\n", option, CAND_MAX - 1);
            return false;
        }
        return true;
    }
    if (strcmp(option, "--max-ns") == 0) {
        char* end;
        cli->max_ns = strtoull(value, &end, 10);
        if (end == value || *end != '\0' || cli->max_ns == 0 || cli->max_ns > MAX_NS) {
            fprintf(stderr, "--max-ns requires an integer in [1,%d]\n", MAX_NS);
            return false;
        }
        return true;
    }
    fprintf(stderr, "unknown option '%s'\n", option);
    return false;
}

/* 种子、列、档位派生的抖动量（SplitMix 末级混合） */
static mp_limb_t point_jitter(mp_limb_t seed, int col, int level) {
    mp_limb_t x = seed ^ (0x9e3779b97f4a7c15ull * (mp_limb_t)(col + 1)) ^
                  (0xd1b54a32d192ed03ull * (mp_limb_t)(level + 1));
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ull;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

/* 逐列保序回归（比值随 ns 不增）后插值的实测交叉点：返回 1 表示网格内存在交叉，*cross 为插值的 ns；
   0 表示 newton 在全部行更快（交叉在网格下方）；-1 表示网格内无交叉（含该列无行） */
static int column_crossing(const mp_size_t* ns, const double* ratio, int count, double* cross) {
    double mean[NS_LEVELS], fit[NS_LEVELS];
    int length[NS_LEVELS], top = 0;
    *cross = 0.0;
    if (count == 0)
        return -1;
    for (int i = 0; i < count; ++i) {
        mean[top] = ratio[i];
        length[top] = 1;
        ++top;
        /* 前一块均值小于当前块即违反不增，合并 */
        while (top > 1 && mean[top - 2] < mean[top - 1]) {
            const int size = length[top - 2] + length[top - 1];
            mean[top - 2] = (mean[top - 2] * length[top - 2] + mean[top - 1] * length[top - 1]) / size;
            length[top - 2] = size;
            --top;
        }
    }
    for (int i = 0, block = 0; i < count; ++i) {
        fit[i] = mean[block];
        if (--length[block] == 0)
            ++block;
    }
    if (fit[0] < 1.0)
        return 0;
    for (int i = 0; i + 1 < count; ++i) {
        if (fit[i] >= 1.0 && fit[i + 1] < 1.0) {
            const double t = (fit[i] - 1.0) / (fit[i] - fit[i + 1]);
            *cross = exp(log((double)ns[i]) + t * (log((double)ns[i + 1]) - log((double)ns[i])));
            return 1;
        }
    }
    return -1;
}

/* 最小二乘直线 y = intercept + slope*x；斜率须为正 */
static bool lsq_line(const double* x, const double* y, int count, double* slope, double* intercept) {
    double mean_x = 0.0, mean_y = 0.0, sxx = 0.0, sxy = 0.0;
    if (count < 2)
        return false;
    for (int i = 0; i < count; ++i) {
        mean_x += x[i];
        mean_y += y[i];
    }
    mean_x /= count;
    mean_y /= count;
    for (int i = 0; i < count; ++i) {
        sxx += (x[i] - mean_x) * (x[i] - mean_x);
        sxy += (x[i] - mean_x) * (y[i] - mean_y);
    }
    if (sxx == 0.0 || sxy <= 0.0)
        return false;
    *slope = sxy / sxx;
    *intercept = mean_y - *slope * mean_x;
    return true;
}

/* 任意 (A0,C) 在全部网格点上的平均相对超出 */
static double pair_excess_of(const point* points, unsigned point_count, double a0, double c) {
    double sum = 0.0;
    const double ln_c = log(c);
    if (point_count == 0)
        return NAN;
    for (unsigned i = 0; i < point_count; ++i) {
        const double low = points[i].low_us, high = points[i].high_us;
        const double faster = low < high ? low : high;
        sum += ((double)points[i].na / a0 + ln_c <= points[i].ln_ns ? high : low) / faster - 1.0;
    }
    return sum / point_count;
}

/* (A0,C) 相对实测交叉点的 ln(ns) 残差均方根 */
static double pair_cross_rms(const mp_size_t* cross_na, const double* cross_ln_ns, int cross_count, double a0,
                             double c) {
    double sum = 0.0;
    if (cross_count == 0)
        return NAN;
    for (int i = 0; i < cross_count; ++i) {
        const double resid = cross_ln_ns[i] - (log(c) + (double)cross_na[i] / a0);
        sum += resid * resid;
    }
    return sqrt(sum / cross_count);
}

typedef struct {
    cli_context cli;
    mp_ptr storage;
    buffers b;
    double scores[CAND_MAX * CAND_MAX];
    unsigned long counts[CAND_MAX * CAND_MAX];
    point points[NA_COUNT * NS_LEVELS];
    double column_ratio[NA_COUNT][NS_LEVELS]; /* 逐列各档位 newton/divide；0 表示该档未测 */
    mp_size_t column_ns[NA_COUNT][NS_LEVELS]; /* 各档位实际测量的 ns（含抖动） */
    double ln_c[CAND_MAX];
    unsigned point_count, stable_points, unstable_points;
    double saved_scale, saved_root;
    bool thresholds_saved;
} tune_state;

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    cli_context* cli = &state->cli;
    /* 候选表：命令行给定或表定等差，升序并入现值 */
    if (cli->a0_count == 0)
        for (int a0 = A0_MIN; a0 <= A0_MAX; a0 += A0_STEP) cli->a0[cli->a0_count++] = a0;
    if (cli->c_count == 0)
        for (int c = C_MIN; c <= C_MAX; c += C_STEP) cli->c[cli->c_count++] = c;
    if (!lmmp_tune_add_double(cli->a0, &cli->a0_count, CAND_MAX, lmmp_tune_CBRT_INVNEWTON_EXP_SCALE) ||
        !lmmp_tune_add_double(cli->c, &cli->c_count, CAND_MAX, lmmp_tune_CBRT_INVNEWTON_MIN_ROOT)) {
        fprintf(stderr, "candidate list full while merging the current value\n");
        return EXIT_FAILURE;
    }
    for (unsigned x = 0; x < cli->a0_count; ++x)
        for (unsigned y = 0; y < cli->c_count; ++y)
            if (!contract_safe(cli->a0[x], cli->c[y])) {
                fprintf(stderr, "candidate (%.10g,%.10g) violates the newton contract: C*exp(na/A0) < na+4\n",
                        cli->a0[x], cli->c[y]);
                return EXIT_FAILURE;
            }
    char* text = cli->candidate_description;
    size_t available = sizeof(cli->candidate_description);
    const double* const lists[] = {cli->a0, cli->c};
    const unsigned counts[] = {cli->a0_count, cli->c_count};
    const char* const names[] = {"exp-scale", "min-root"};
    for (unsigned axis = 0; axis < ARRAY_SIZE(lists); ++axis) {
        int written = snprintf(text, available, "%s%s=", axis != 0 ? " " : "", names[axis]);
        if (written < 0 || (size_t)written >= available)
            return EXIT_FAILURE;
        text += written;
        available -= (size_t)written;
        for (unsigned i = 0; i < counts[axis]; ++i) {
            written = snprintf(text, available, "%s%.10g", i != 0 ? "," : "", lists[axis][i]);
            if (written < 0 || (size_t)written >= available)
                return EXIT_FAILURE;
            text += written;
            available -= (size_t)written;
        }
    }
    snprintf(cli->input_description, sizeof(cli->input_description),
             "%d na columns and %d geometric ns levels, jittered ns <= %llu",
             NA_COUNT, NS_LEVELS, (unsigned long long)cli->max_ns);
    return EXIT_SUCCESS;
}

static int measure_point(buffers* b, const lmmp_tune_options* options, int col, int level,
                         mp_size_t na, mp_size_t nf, mp_size_t ns, mp_size_t nR,
                         double* low_us, double* high_us, bool* stable) {
    const double saved_scale = lmmp_tune_CBRT_INVNEWTON_EXP_SCALE;
    const double saved_root = lmmp_tune_CBRT_INVNEWTON_MIN_ROOT;
    fill_random(b->numa, na, (mp_limb_t)(options->seed + 8 * nf + na));
    if ((col + level) % 3 == 1)
        b->numa[na - 1] >>= 2;
    else if ((col + level) % 3 == 2)
        b->numa[na - 1] >>= 32;
    if (b->numa[na - 1] == 0)
        b->numa[na - 1] = 1;

    /* 强制路径核对 + oracle：每路各经入口调一次，分支计数须与强制意图一致 */
    lmmp_tune_cbrt_newton_hits = 0;
    bind_divide(NULL);
    lmmp_zero(b->dst_low, nR);
    lmmp_cbrt_(b->dst_low, NULL, b->numa, na, nf);
    const mp_limb_t divide_hits = lmmp_tune_cbrt_newton_hits;
    lmmp_tune_cbrt_newton_hits = 0;
    bind_newton(NULL);
    lmmp_zero(b->dst_high, nR);
    lmmp_cbrt_(b->dst_high, NULL, b->numa, na, nf);
    const mp_limb_t newton_hits = lmmp_tune_cbrt_newton_hits;
    const bool forced_ok = divide_hits == 0 && newton_hits == 1;
    const bool oracle_ok = forced_ok && check_floor(b, b->dst_low, nR, b->numa, na, nf) &&
                           check_rounded(b, b->dst_high, b->dst_low, nR);
    lmmp_tune_CBRT_INVNEWTON_EXP_SCALE = saved_scale;
    lmmp_tune_CBRT_INVNEWTON_MIN_ROOT = saved_root;
    if (!oracle_ok) {
        fprintf(stderr, "cbrt dispatch mismatch at na=%llu nf=%llu: divide/newton hits %llu/%llu\n",
                (unsigned long long)na, (unsigned long long)nf, (unsigned long long)divide_hits,
                (unsigned long long)newton_hits);
        return EXIT_FAILURE;
    }

    bench_context low_ctx = {
        .dst = b->dst_low, .numa = b->numa, .na = na, .nf = nf, .nR = nR, .calls = 0};
    bench_context high_ctx = {
        .dst = b->dst_high, .numa = b->numa, .na = na, .nf = nf, .nR = nR, .calls = 0};
    lmmp_tune_bench low_bench = {
        .bind = bind_divide, .reset = reset_output, .call = call_entry, .context = &low_ctx};
    lmmp_tune_bench high_bench = {
        .bind = bind_newton, .reset = reset_output, .call = call_entry, .context = &high_ctx};
    double low_mad, high_mad;
    unsigned retries;
    lmmp_tune_cbrt_newton_hits = 0;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad,
                                &retries, stable)) {
        fprintf(stderr, "measurement failed at na=%llu nf=%llu\n", (unsigned long long)na,
                (unsigned long long)nf);
        return EXIT_FAILURE;
    }
    /* 计时期间：high 路每次调用计数增 1，low 路每次调用不增 */
    const bool path_ok = lmmp_tune_cbrt_newton_hits == high_ctx.calls;
    lmmp_tune_CBRT_INVNEWTON_EXP_SCALE = saved_scale;
    lmmp_tune_CBRT_INVNEWTON_MIN_ROOT = saved_root;
    if (!path_ok) {
        fprintf(stderr, "timed path mismatch at na=%llu nf=%llu: newton hits %llu, high calls %llu\n",
                (unsigned long long)na, (unsigned long long)nf,
                (unsigned long long)lmmp_tune_cbrt_newton_hits, (unsigned long long)high_ctx.calls);
        return EXIT_FAILURE;
    }

    lmmp_tune_verbosef(options, "%llu %llu %llu %.6f %.6f %.6f %.6f %.6f %u %u\n", (unsigned long long)na, (unsigned long long)nf,
           (unsigned long long)ns, *low_us, low_mad, *high_us, high_mad, *high_us / *low_us, retries, *stable);
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t l_oracle = 3 * MAX_ROOT + MAX_NA + 8;
    state->storage =
        alloc_limbs(MAX_NA + 2 * (MAX_ROOT + 2) + (2 * MAX_ROOT + 4) + 2 * (3 * MAX_ROOT + 8) + 3 * l_oracle);
    if (state->storage == NULL) {
        fprintf(stderr, "cannot allocate tune buffers\n");
        return EXIT_FAILURE;
    }
    buffers* b = &state->b;
    b->numa = state->storage;
    b->dst_low = state->storage + MAX_NA;
    b->dst_high = b->dst_low + MAX_ROOT + 2;
    b->sq = b->dst_high + MAX_ROOT + 2;
    b->cb = b->sq + 2 * MAX_ROOT + 4;
    b->t = b->cb + 3 * MAX_ROOT + 8;
    b->big = b->t + 3 * MAX_ROOT + 8;
    b->sa = b->big + l_oracle;
    b->sb = b->sa + l_oracle;
    for (unsigned y = 0; y < state->cli.c_count; ++y) state->ln_c[y] = log(state->cli.c[y]);
    state->saved_scale = lmmp_tune_CBRT_INVNEWTON_EXP_SCALE;
    state->saved_root = lmmp_tune_CBRT_INVNEWTON_MIN_ROOT;
    state->thresholds_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->thresholds_saved) {
        lmmp_tune_CBRT_INVNEWTON_EXP_SCALE = state->saved_scale;
        lmmp_tune_CBRT_INVNEWTON_MIN_ROOT = state->saved_root;
    }
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int collect_crossings(const lmmp_tune_options* options, const tune_state* state,
                             mp_size_t* cross_na, double* cross_ln_ns) {
    int cross_count = 0;
    for (int col = 0; col < NA_COUNT; ++col) {
        mp_size_t ns_list[NS_LEVELS];
        double ratio_list[NS_LEVELS];
        int count = 0;
        for (int level = 0; level < NS_LEVELS; ++level) {
            if (state->column_ratio[col][level] == 0.0) continue;
            ns_list[count] = state->column_ns[col][level];
            ratio_list[count] = state->column_ratio[col][level];
            ++count;
        }
        double cross = 0.0;
        const int kind = column_crossing(ns_list, ratio_list, count, &cross);
        if (kind == 1) {
            lmmp_tune_verbosef(options, "# crossover na=%llu ns_cross=%.0f rows=%d ns=%llu..%llu\n",
                               (unsigned long long)na_values[col], cross, count, (unsigned long long)ns_list[0],
                               (unsigned long long)ns_list[count - 1]);
            cross_na[cross_count] = na_values[col];
            cross_ln_ns[cross_count] = log(cross);
            ++cross_count;
        } else if (kind == 0) {
            lmmp_tune_verbosef(options, "# crossover na=%llu below-grid: newton faster on all %d rows, bottom_ratio=%.4f\n",
                               (unsigned long long)na_values[col], count, ratio_list[0]);
        } else if (count > 0) {
            lmmp_tune_verbosef(options, "# crossover na=%llu none-within-grid: newton not faster on all %d rows, top_ratio=%.4f\n",
                               (unsigned long long)na_values[col], count, ratio_list[count - 1]);
        } else {
            lmmp_tune_verbosef(options, "# crossover na=%llu no rows\n", (unsigned long long)na_values[col]);
        }
    }
    return cross_count;
}

static void log_fit(const lmmp_tune_options* options, const tune_state* state) {
    if (options->verbose == NULL) return;
    const cli_context* cli = &state->cli;
    for (unsigned x = 0; x < cli->a0_count; ++x)
        for (unsigned y = 0; y < cli->c_count; ++y) {
            const unsigned index = x * cli->c_count + y;
            if (state->counts[index] != 0)
                lmmp_tune_verbosef(options, "candidate exp_scale=%.10g min_root=%.10g mean_loss=%.8f points=%lu\n",
                                   cli->a0[x], cli->c[y], state->scores[index] / (double)state->counts[index],
                                   state->counts[index]);
        }
    mp_size_t cross_na[NA_COUNT];
    double cross_ln_ns[NA_COUNT];
    const int cross_count = collect_crossings(options, state, cross_na, cross_ln_ns);
    double x[NA_COUNT], slope = 0.0, intercept = 0.0;
    for (int i = 0; i < cross_count; ++i) x[i] = (double)cross_na[i];
    const bool fitted = lsq_line(x, cross_ln_ns, cross_count, &slope, &intercept);
    const double lsq_a0 = fitted ? 1.0 / slope : NAN, lsq_c = fitted ? exp(intercept) : NAN;
    if (fitted)
        lmmp_tune_verbosef(options, "# lsq_fit ln(ns_cross) = ln(C) + na/A0 over %d columns: CBRT_INVNEWTON_EXP_SCALE=%.10g "
                           "CBRT_INVNEWTON_MIN_ROOT=%.10g ln_ns_rms=%.4f\n",
                           cross_count, lsq_a0, lsq_c, pair_cross_rms(cross_na, cross_ln_ns, cross_count, lsq_a0, lsq_c));
    else
        lmmp_tune_verbosef(options, "# lsq_fit withheld: only %d column(s) with a crossing inside the grid\n", cross_count);

    const lmmp_tune_pair_pick best = lmmp_tune_pair_argmin(state->scores, state->counts, cli->a0_count, cli->c_count);
    lmmp_tune_verbosef(options, "# compare (mean_excess over %u grid points, ln_ns_rms over %d measured crossings):\n",
                       state->point_count, cross_count);
    lmmp_tune_verbosef(options, "# compare current   a0=%.10g c=%.10g mean_excess=%.6f ln_ns_rms=%.4f\n",
                       state->saved_scale, state->saved_root,
                       pair_excess_of(state->points, state->point_count, state->saved_scale, state->saved_root),
                       pair_cross_rms(cross_na, cross_ln_ns, cross_count, state->saved_scale, state->saved_root));
    if (fitted)
        lmmp_tune_verbosef(options, "# compare lsq_fit   a0=%.10g c=%.10g mean_excess=%.6f ln_ns_rms=%.4f\n", lsq_a0, lsq_c,
                           pair_excess_of(state->points, state->point_count, lsq_a0, lsq_c),
                           pair_cross_rms(cross_na, cross_ln_ns, cross_count, lsq_a0, lsq_c));
    if (!isnan(best.excess)) {
        lmmp_tune_verbosef(options, "# compare argmin    a0=%.10g c=%.10g mean_excess=%.6f ln_ns_rms=%.4f\n",
                           cli->a0[best.x], cli->c[best.y], best.excess,
                           pair_cross_rms(cross_na, cross_ln_ns, cross_count, cli->a0[best.x], cli->c[best.y]));
        if (best.x == 0 || best.x + 1 == cli->a0_count)
            lmmp_tune_verbosef(options, "# note: argmin at the candidate edge of CBRT_INVNEWTON_EXP_SCALE (%.10g)\n",
                               cli->a0[best.x]);
        if (best.y == 0 || best.y + 1 == cli->c_count)
            lmmp_tune_verbosef(options, "# note: argmin at the candidate edge of CBRT_INVNEWTON_MIN_ROOT (%.10g)\n",
                               cli->c[best.y]);
    }
}

static void score_point(tune_state* state, int col, int level, mp_size_t na, mp_size_t ns,
                        double low_us, double high_us) {
    const cli_context* cli = &state->cli;
    state->column_ratio[col][level] = high_us / low_us;
    state->column_ns[col][level] = ns;
    const double faster = low_us < high_us ? low_us : high_us;
    const double excess_low = low_us / faster - 1.0, excess_high = high_us / faster - 1.0;
    const double ln_ns = log((double)ns);
    state->points[state->point_count++] = (point){na, ns, low_us, high_us, ln_ns};
    for (unsigned x = 0; x < cli->a0_count; ++x)
        for (unsigned y = 0; y < cli->c_count; ++y) {
            const double excess = (double)na / cli->a0[x] + state->ln_c[y] <= ln_ns ? excess_high : excess_low;
            state->scores[x * cli->c_count + y] += excess;
            ++state->counts[x * cli->c_count + y];
        }
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    const cli_context* cli = &state->cli;
    lmmp_tune_verbosef(options, "# low=divide arm high=newton arm, both forced through the full lmmp_cbrt_ entry\n");
    lmmp_tune_verbosef(options, "# max_ns=%llu\n", (unsigned long long)cli->max_ns);
    lmmp_tune_verbosef(options, "# na nf ns divide_us divide_mad newton_us newton_mad ratio retries stable\n");

    for (int col = 0; col < NA_COUNT; ++col) {
        const mp_size_t na = na_values[col];
        int low_level = 0, high_level = NS_TOP_LEVEL;
        while (low_level < NS_LEVELS &&
               (double)ns_levels[low_level] < cli->c[0] * exp((double)na / cli->a0[cli->a0_count - 1]))
            ++low_level;
        while (high_level >= 0 && (double)ns_levels[high_level] > cli->c[cli->c_count - 1] * exp((double)na / cli->a0[0]))
            --high_level;
        if (low_level >= NS_LEVELS) {
            lmmp_tune_verbosef(options, "# column na=%llu skipped: candidate boundaries above the ns ladder\n",
                               (unsigned long long)na);
            continue;
        }
        const int from = low_level > 0 ? low_level - 1 : 0;
        const int to = high_level < NS_TOP_LEVEL ? high_level + 1 : NS_TOP_LEVEL;
        for (int level = from; level <= to; ++level) {
            const mp_size_t level_ns = ns_levels[level], span = level_ns / JITTER_DIV;
            const mp_size_t ns = level_ns + point_jitter(options->seed, col, level) % (2 * span + 1) - span;
            const mp_size_t nf = ns - 1 - (na + 2) / 3, nl = na + 3 * nf, nR = (nl + 2) / 3 + 1;
            if (ns > cli->max_ns || nf < 2 || 3 * nf < 2 * ((na + 2) / 3 * 3) + 3) continue;
            double low_us, high_us;
            bool stable;
            if (measure_point(&state->b, options, col, level, na, nf, ns, nR, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            lmmp_tune_progress_step(progress, "na=%llu ns=%llu%s", (unsigned long long)na,
                                    (unsigned long long)ns, stable ? "" : " unstable");
            if (!stable) {
                ++state->unstable_points;
                continue;
            }
            ++state->stable_points;
            score_point(state, col, level, na, ns, low_us, high_us);
        }
    }
    lmmp_tune_progress_finish(progress);
    log_fit(options, state);
    const lmmp_tune_result_pair report = lmmp_tune_compute_result_pair(
        "CBRT_INVNEWTON_EXP_SCALE", "CBRT_INVNEWTON_MIN_ROOT", state->scores, state->counts, cli->a0, cli->a0_count,
        cli->c, cli->c_count, state->saved_scale, state->saved_root, true, true, state->stable_points,
        state->stable_points + state->unstable_points);
    lmmp_tune_print_result_pair(&report);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    static tune_state state;
    memset(&state, 0, sizeof(state));
    state.cli.max_ns = DEFAULT_MAX_NS;
    static const char* const help[] = {
        "  --exp-scale LIST  CBRT_INVNEWTON_EXP_SCALE candidates, comma separated",
        "  --min-root LIST   CBRT_INVNEWTON_MIN_ROOT candidates, comma separated",
        "  --max-ns NS       cap on actual ns (including jitter)",
    };
    const lmmp_tune_param_value parameters[] = {
        {"CBRT_INVNEWTON_EXP_SCALE", (double)CBRT_INVNEWTON_EXP_SCALE, (double)lmmp_tune_CBRT_INVNEWTON_EXP_SCALE, true, false},
        {"CBRT_INVNEWTON_MIN_ROOT", (double)CBRT_INVNEWTON_MIN_ROOT, (double)lmmp_tune_CBRT_INVNEWTON_MIN_ROOT, true, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_cbrt_dispatch", .consumer = "Root dispatch in lmmp_cbrt_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = state.cli.candidate_description,
        .inputs = state.cli.input_description,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = parse_option, .option_context = &state.cli,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
