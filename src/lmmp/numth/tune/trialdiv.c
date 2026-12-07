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
#include <stdlib.h>

#include "impl/longlong.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: TRIALDIV_PREINV_THRESHOLD, TRIALDIV_K8_THRESHOLD。
Dispatch: 试除取余按被除数长度选择预逆、四路或八路约减。
Forced paths: 直接调用预逆、四路和八路约减并配对计时。
Equivalence: 对照路径使用相同输入。
Scoring: 联合选择在同一网格上相对损失最小的有序阈值。
Oracle: 与单 limb 除数取余对拍。
*/

enum { PREINV, CHUNK4, CHUNK8, PATH_COUNT, MAX_N = 512 };

static const char* const program = "tune_numth_trialdiv";
static const char* const preinv_name = "TRIALDIV_PREINV_THRESHOLD";
static const char* const k8_name = "TRIALDIV_K8_THRESHOLD";
/* 首个完整试除块的素数乘积。 */
static const mp_limb_t divisor = UINT64_C(0x173d59deed7e07);

typedef struct {
    mp_ptr np;
    mp_size_t nn;
    mp_limb_t inv, k, dinv, r2, base;
} trialdiv_context;

typedef struct {
    double excess[PATH_COUNT];
} trialdiv_score;

typedef struct {
    double rel[PATH_COUNT]; /* 相对 chunk-4 的耗时比值 */
    bool measured, stable;
} trialdiv_point;

typedef struct {
    mp_limb_t np[MAX_N];
    trialdiv_context ctx;
    lmmp_tune_bench bench[PATH_COUNT];
    const lmmp_tune_options* options;
    lmmp_tune_progress* progress;
    trialdiv_point points[MAX_N];
    unsigned measured, stable;
} trialdiv_scan;

static void no_setup(void* opaque) {
    (void)opaque;
}

static mp_limb_t call_preinv(void* opaque) {
    const trialdiv_context* ctx = opaque;
    return lmmp_mod_preinv_1_(ctx->np, ctx->nn, divisor, ctx->inv, ctx->k);
}

static mp_limb_t call_chunk4(void* opaque) {
    const trialdiv_context* ctx = opaque;
    return lmmp_mod_4chunk_1_(ctx->np, ctx->nn, divisor, ctx->dinv, ctx->r2, ctx->base);
}

static mp_limb_t call_chunk8(void* opaque) {
    const trialdiv_context* ctx = opaque;
    return lmmp_mod_8chunk_1_(ctx->np, ctx->nn, divisor, ctx->dinv, ctx->r2, ctx->base);
}

/* prefix[n] 包含 [1,n] 中各路的相对超出之和。两个阈值所在的尺寸均计入后一档。 */
static double joint_cost(const trialdiv_score* prefix, int preinv, int k8) {
    return prefix[preinv - 1].excess[PREINV] +
           (prefix[k8 - 1].excess[CHUNK4] - prefix[preinv - 1].excess[CHUNK4]) +
           (prefix[MAX_N].excess[CHUNK8] - prefix[k8 - 1].excess[CHUNK8]);
}

static void recommend(const lmmp_tune_options* options, const trialdiv_score* prefix, unsigned scored,
                      double current_cost, unsigned stable_measured, unsigned total_measured) {
    int best_preinv = 2, best_k8 = 3;
    double best = INFINITY;
    for (int preinv = 2; preinv < MAX_N; ++preinv) {
        for (int k8 = preinv + 1; k8 <= MAX_N; ++k8) {
            double cost = joint_cost(prefix, preinv, k8) / scored;
            if (cost < best) {
                best = cost;
                best_preinv = preinv;
                best_k8 = k8;
            }
        }
    }

    int preinv_min = MAX_N, preinv_max = 0, k8_min = MAX_N, k8_max = 0;
    for (int preinv = 2; preinv < MAX_N; ++preinv) {
        for (int k8 = preinv + 1; k8 <= MAX_N; ++k8) {
            if (joint_cost(prefix, preinv, k8) / scored > best + 0.001) continue;
            if (preinv < preinv_min) preinv_min = preinv;
            if (preinv > preinv_max) preinv_max = preinv;
            if (k8 < k8_min) k8_min = k8;
            if (k8 > k8_max) k8_max = k8;
        }
    }

    lmmp_tune_verbosef(options, "# mean_excess=%.4f%% current_mean_excess=%.4f%%\n", 100 * best, 100 * current_cost / scored);
    lmmp_tune_verbosef(options, "# within_0.1pp_axis_ranges: %s=%d..%d %s=%d..%d\n",
                       preinv_name, preinv_min, preinv_max, k8_name, k8_min, k8_max);
    char canonical[128], flat[100], current[64];
    snprintf(canonical, sizeof(canonical), "recommended joint (%s,%s) = (%d,%d)",
             preinv_name, k8_name, best_preinv, best_k8);
    snprintf(flat, sizeof(flat), "flat range   preinv=%d..%d k8=%d..%d (within 0.10 pp, all near-optimal pairs)",
             preinv_min, preinv_max, k8_min, k8_max);
    snprintf(current, sizeof(current), "current      (%d, %d)", TRIALDIV_PREINV_THRESHOLD, TRIALDIV_K8_THRESHOLD);
    const char* const details[] = {flat, current};
    const lmmp_tune_result_text report = {
        .details = details, .detail_count = ARRAY_SIZE(details), .canonical = canonical,
        .stable_points = stable_measured, .total_points = total_measured, .grid_points = MAX_N, .available = true,
    };
    lmmp_tune_print_result_text(&report);
}

static int measure_point(void* opaque, unsigned index) {
    trialdiv_scan* scan = opaque;
    const int n = (int)index + 1;
    scan->ctx.nn = (mp_size_t)n;
    fill_random(scan->np, (mp_size_t)n, scan->options->seed ^ (mp_limb_t)n);
    mp_limb_t expected = lmmp_mod_1_(scan->np, (mp_size_t)n, divisor);
    if (call_preinv(&scan->ctx) != expected || call_chunk4(&scan->ctx) != expected ||
        call_chunk8(&scan->ctx) != expected) {
        fprintf(stderr, "trialdiv remainder mismatch at nn=%d\n", n);
        return EXIT_FAILURE;
    }

    double preinv, chunk4_low, chunk4_high, chunk8, low_mad, high_mad;
    unsigned retries;
    bool low_stable, high_stable;
    if (!lmmp_tune_measure_pair(&scan->bench[PREINV], &scan->bench[CHUNK4], scan->options,
                                &preinv, &low_mad, &chunk4_low, &high_mad, &retries, &low_stable) ||
        !lmmp_tune_measure_pair(&scan->bench[CHUNK4], &scan->bench[CHUNK8], scan->options,
                                &chunk4_high, &low_mad, &chunk8, &high_mad, &retries, &high_stable)) {
        fprintf(stderr, "trialdiv measurement failed at nn=%d\n", n);
        return EXIT_FAILURE;
    }
    const bool stable = low_stable && high_stable;
    trialdiv_point* point = &scan->points[index];
    point->measured = true;
    point->stable = stable;
    point->rel[PREINV] = preinv / chunk4_low;
    point->rel[CHUNK4] = 1.0;
    point->rel[CHUNK8] = chunk8 / chunk4_high;
    ++scan->measured;
    scan->stable += stable;
    lmmp_tune_verbosef(scan->options, "%d,%.8f,%.8f,%.8f,%.8f,%d\n", n, preinv, chunk4_low, chunk4_high, chunk8, stable);
    lmmp_tune_progress_step(scan->progress, "nn=%d%s", n, stable ? "" : " unstable");
    return EXIT_SUCCESS;
}

static int clear_winner(const trialdiv_point* point, double margin) {
    if (!point->stable) return -1;
    int best = 0;
    for (int path = 1; path < PATH_COUNT; ++path)
        if (point->rel[path] < point->rel[best]) best = path;
    for (int path = 0; path < PATH_COUNT; ++path)
        if (path != best && point->rel[path] <= (1.0 + margin) * point->rel[best]) return -1;
    return best;
}

static bool interval_settled(const void* opaque, unsigned left, unsigned mid, unsigned right) {
    const trialdiv_scan* scan = opaque;
    const double margin = fmax(0.03, scan->options->mad_limit);
    const int winner = clear_winner(&scan->points[mid], margin);
    return winner >= 0 && clear_winner(&scan->points[left], margin) == winner &&
           clear_winner(&scan->points[right], margin) == winner;
}

static unsigned score_grid(const trialdiv_scan* scan, trialdiv_score* prefix, double* current_cost) {
    unsigned scored = 0, left = 0, right = 0;
    *current_cost = 0.0;
    for (unsigned index = 0; index < MAX_N; ++index) {
        const int n = (int)index + 1;
        prefix[n] = prefix[n - 1];
        double cost[PATH_COUNT];
        if (scan->points[index].measured) {
            left = index;
            if (!scan->points[index].stable) continue;
            for (int path = 0; path < PATH_COUNT; ++path) cost[path] = scan->points[index].rel[path];
        } else {
            if (right <= left) {
                right = left + 1;
                while (!scan->points[right].measured) ++right;
            }
            const double fraction = (double)(index - left) / (double)(right - left);
            for (int path = 0; path < PATH_COUNT; ++path)
                cost[path] = scan->points[left].rel[path] +
                             fraction * (scan->points[right].rel[path] - scan->points[left].rel[path]);
        }
        double fastest = fmin(cost[PREINV], fmin(cost[CHUNK4], cost[CHUNK8]));
        for (int path = 0; path < PATH_COUNT; ++path) {
            cost[path] = cost[path] / fastest - 1.0;
            prefix[n].excess[path] += cost[path];
        }
        int current_path = n < TRIALDIV_PREINV_THRESHOLD ? PREINV : n < TRIALDIV_K8_THRESHOLD ? CHUNK4 : CHUNK8;
        *current_cost += cost[current_path];
        ++scored;
    }
    return scored;
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 1.0;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    (void)opaque;
    trialdiv_scan scan = {.options = options, .progress = progress};
    scan.ctx = (trialdiv_context){.np = scan.np, .k = lmmp_leading_zeros_(divisor)};
    mp_limb_t normalized = divisor << scan.ctx.k;
    scan.ctx.inv = lmmp_inv_1_(normalized);
    scan.ctx.dinv = lmmp_binvert_ulong_(divisor);
    scan.ctx.r2 = _bpow_preinv_(normalized, scan.ctx.k, 2, scan.ctx.inv);
    scan.ctx.base = _bpow_preinv_(normalized, scan.ctx.k, 1, scan.ctx.inv);
    scan.bench[PREINV] = (lmmp_tune_bench){.bind = no_setup, .reset = no_setup, .call = call_preinv, .context = &scan.ctx};
    scan.bench[CHUNK4] = (lmmp_tune_bench){.bind = no_setup, .reset = no_setup, .call = call_chunk4, .context = &scan.ctx};
    scan.bench[CHUNK8] = (lmmp_tune_bench){.bind = no_setup, .reset = no_setup, .call = call_chunk8, .context = &scan.ctx};

    lmmp_tune_verbosef(options, "nn,preinv_us,chunk4_vs_preinv_us,chunk4_vs_chunk8_us,chunk8_us,stable\n");
    if (lmmp_tune_sample_grid(MAX_N, options->full_grid, &scan, measure_point, interval_settled) != EXIT_SUCCESS)
        return EXIT_FAILURE;

    trialdiv_score prefix[MAX_N + 1] = {0};
    double current_cost = 0.0;
    const unsigned scored = score_grid(&scan, prefix, &current_cost);
    lmmp_tune_verbosef(options, "# stable_points=%u/%u grid=%d scored=%u\n", scan.stable, scan.measured, MAX_N, scored);
    lmmp_tune_progress_finish(progress);
    if (scored == 0) {
        const lmmp_tune_result_text report = {
            .reason = "no stable trial division measurements",
            .stable_points = scan.stable, .total_points = scan.measured, .grid_points = MAX_N,
        };
        lmmp_tune_print_result_text(&report);
        return EXIT_FAILURE;
    }
    recommend(options, prefix, scored, current_cost, scan.stable, scan.measured);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    const lmmp_tune_param_value parameters[] = {
        {"TRIALDIV_PREINV_THRESHOLD", (double)TRIALDIV_PREINV_THRESHOLD, (double)TRIALDIV_PREINV_THRESHOLD, false, false},
        {"TRIALDIV_K8_THRESHOLD", (double)TRIALDIV_K8_THRESHOLD, (double)TRIALDIV_K8_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "Trial division modular reduction",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "2 <= PREINV < K8 <= 512",
        .inputs = "nn=1..512; divisor=0x173d59deed7e07",
        .total_points = MAX_N,
        .adaptive = true,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning,
        .configure_options = configure_options,
    };
    return lmmp_tune_main(argc, argv, &app, NULL);
}
