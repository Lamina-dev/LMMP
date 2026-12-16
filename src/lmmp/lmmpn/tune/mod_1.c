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

#if 0
// 占位：mod_1_* 尚未接入
#include <math.h>
#include <stdlib.h>

#include "impl/longlong.h"
#include "impl/mod_1.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/runner.h"
#include "tune/simple.h"

/*
Tune target: MOD_1_1P_THRESHOLD, MOD_1S_2P_THRESHOLD, MOD_1S_4P_THRESHOLD, MOD_1_4P_THRESHOLD,
             MOD_1_CHUNK_THRESHOLD, MOD_1_SMALL_CHUNK_THRESHOLD。
Dispatch: lmmp_mod_1_ 按除数高位零位数与被除数长度分派至 preinv_1/1p/2p/4p/4p_full/8chunk。
Forced paths: 各分派域直接调用含预计算初始化开销的完整执行体配对计时。
Equivalence: 同一域下各候选路径作用于完全相同的随机被除数数组。
Scoring: 在线性插值网格上对每档独立寻找最小平均相对超额损耗的切换阈值。
Oracle: 与 lmmp_div_1_(NULL, ...) 精确参考余数逐点对拍。
*/

enum { MAX_N = 1024 };

static const char* const program = "tune_lmmpn_mod_1";
static const mp_limb_t div_msb63 = UINT64_C(0x9e3779b97f4a7c15);
static const mp_limb_t div_mid62 = UINT64_C(0x5555555555555555);
static const mp_limb_t div_lt60 = UINT64_C(0x173d59deed7e07);

typedef struct {
    mp_limb_t a[MAX_N];
    mp_size_t n;
    mp_limb_t x;
} mod1_ctx;

typedef mp_limb_t (*mod1_exec_fn)(void* opaque);

static void noop_cb(void* opaque) {
    (void)opaque;
}

static mp_limb_t run_preinv(void* opaque) {
    const mod1_ctx* c = opaque;
    int k = 0;
    mp_limb_t d;
    clz_shl_u64(d, c->x, k);
    return lmmp_mod_preinv_1_(c->a, c->n, c->x, lmmp_inv_1_(d), (mp_limb_t)k);
}

static mp_limb_t run_1p(void* opaque) {
    const mod1_ctx* c = opaque;
    mp_limb_t cps[LMMP_MOD_1_1P_CPS_SIZE];
    lmmp_mod_1_1p_cps_(cps, c->x);
    return lmmp_mod_1_1p_(c->a, c->n, c->x, cps);
}

static mp_limb_t run_2p(void* opaque) {
    const mod1_ctx* c = opaque;
    mp_limb_t cps[LMMP_MOD_1S_2P_CPS_SIZE];
    lmmp_mod_1s_2p_cps_(cps, c->x);
    return lmmp_mod_1s_2p_(c->a, c->n, c->x, cps);
}

static mp_limb_t run_4p(void* opaque) {
    const mod1_ctx* c = opaque;
    mp_limb_t cps[LMMP_MOD_1S_4P_CPS_SIZE];
    lmmp_mod_1s_4p_cps_(cps, c->x);
    return lmmp_mod_1s_4p_(c->a, c->n, c->x, cps);
}

static mp_limb_t run_4p_full(void* opaque) {
    const mod1_ctx* c = opaque;
    mp_limb_t cps[LMMP_MOD_1_4P_CPS_SIZE];
    lmmp_mod_1_4p_cps_(cps, c->x);
    return lmmp_mod_1_4p_(c->a, c->n, c->x, cps);
}

static mp_limb_t run_8p(void* opaque) {
    const mod1_ctx* c = opaque;
    mp_limb_t cps[LMMP_MOD_1S_8P_CPS_SIZE];
    lmmp_mod_1s_8p_cps_(cps, c->x);
    return lmmp_mod_1s_8p_(c->a, c->n, c->x, cps);
}

static mp_limb_t run_chunk(void* opaque) {
    const mod1_ctx* c = opaque;
    return lmmp_mod_1_chunk_(c->a, c->n, c->x);
}

static void fill_rand(mp_ptr ap, mp_size_t n, mp_limb_t seed) {
    mp_limb_t s = seed ? seed : UINT64_C(0x13579bdf02468ace);
    for (mp_size_t i = 0; i < n; ++i) {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        ap[i] = s;
    }
    ap[n - 1] |= LIMB_B_2;
}

typedef struct {
    mod1_exec_fn fn;
    const char* name;
} path_spec;

static int find_crossover(mod1_ctx* ctx, const lmmp_tune_options* opts, const char* label,
                          mp_limb_t x, const path_spec* paths, int k, int min_n, int max_n,
                          int* best_t) {
    static const int ns_grid[] = {
        2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 20, 24, 32, 48, 64, 80, 96, 112,
        128, 160, 192, 256, 320, 384, 512, 640, 768, 896, 1024
    };
    double times[32][4] = {0};
    ctx->x = x;
    int gn = 0;
    for (size_t gi = 0; gi < ARRAY_SIZE(ns_grid); ++gi) {
        int n = ns_grid[gi];
        if (n < min_n || n > max_n) continue;
        ctx->n = n;
        fill_rand(ctx->a, n, opts->seed ^ (mp_limb_t)n ^ x);
        mp_limb_t exp = lmmp_div_1_(NULL, ctx->a, n, x);
        lmmp_tune_bench b[4];
        for (int p = 0; p < k; ++p) {
            b[p] = (lmmp_tune_bench){.bind = noop_cb, .reset = noop_cb, .call = paths[p].fn, .context = ctx};
            if (paths[p].fn(ctx) != exp) {
                fprintf(stderr, "mod_1 mismatch %s n=%d path=%s\n", label, n, paths[p].name);
                return EXIT_FAILURE;
            }
        }
        double base_t = 0.0, dummy_mad = 0.0;
        unsigned retries = 0;
        bool ok = false;
        times[gn][0] = 1.0;
        for (int p = 1; p < k; ++p) {
            double t0, tp;
            if (!lmmp_tune_measure_pair(&b[0], &b[p], opts, &t0, &dummy_mad, &tp, &dummy_mad, &retries, &ok))
                return EXIT_FAILURE;
            if (p == 1) base_t = t0;
            else if (t0 > 0) tp *= (base_t / t0);
            times[gn][p] = tp / base_t;
        }
        lmmp_tune_verbosef(opts, "%s,%d", label, n);
        for (int p = 0; p < k; ++p) lmmp_tune_verbosef(opts, ",%.4f", times[gn][p]);
        lmmp_tune_verbosef(opts, "\n");
        ++gn;
    }
    int cut = 1;
    for (int p = 1; p < k; ++p) {
        best_t[p] = max_n + 1;
        for (int gi = cut; gi < gn; ++gi) {
            int n = 0;
            for (size_t idx = 0, c = 0; idx < ARRAY_SIZE(ns_grid); ++idx) {
                if (ns_grid[idx] >= min_n && ns_grid[idx] <= max_n && (int)(c++) == gi) {
                    n = ns_grid[idx];
                    break;
                }
            }
            double min_prev = times[gi][0];
            for (int q = 1; q < p; ++q) {
                if (times[gi][q] < min_prev) min_prev = times[gi][q];
            }
            double min_next = (gi + 1 < gn) ? times[gi + 1][0] : min_prev;
            for (int q = 1; q < p && gi + 1 < gn; ++q) {
                if (times[gi + 1][q] < min_next) min_next = times[gi + 1][q];
            }
            if (times[gi][p] < min_prev && (gi + 1 >= gn || times[gi + 1][p] < min_next)) {
                best_t[p] = n;
                cut = gi;
                break;
            }
        }
    }
    return EXIT_SUCCESS;
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.8;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    (void)opaque;
    mod1_ctx ctx;
    const path_spec msb_p[] = {
        {run_preinv, "preinv"}, {run_1p, "1p"}, {run_4p_full, "4p_full"}, {run_chunk, "chunk"}
    };
    const path_spec mid_p[] = {{run_preinv, "preinv"}, {run_2p, "2p"}, {run_chunk, "chunk"}};
    const path_spec lt60_p[] = {
        {run_preinv, "preinv"}, {run_4p, "4p"}, {run_8p, "8p"}, {run_chunk, "chunk"}
    };
    int msb_t[4] = {0}, mid_t[4] = {0}, lt60_t[4] = {0};

    lmmp_tune_progress_step(progress, "msb63");
    if (find_crossover(&ctx, options, "msb63", div_msb63, msb_p, 4, 2, MAX_N, msb_t) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    lmmp_tune_progress_step(progress, "mid62");
    if (find_crossover(&ctx, options, "mid62", div_mid62, mid_p, 3, 2, MAX_N, mid_t) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    lmmp_tune_progress_step(progress, "lt60");
    if (find_crossover(&ctx, options, "lt60", div_lt60, lt60_p, 4, 2, MAX_N, lt60_t) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    lmmp_tune_progress_finish(progress);

    char canonical[256], cur[256], extra[128];
    snprintf(canonical, sizeof(canonical),
             "recommended 1P=%d 2P=%d S4P=%d 4P_FULL=%d CHUNK=%d SMALL_CHUNK=%d",
             msb_t[1], mid_t[1], lt60_t[1], msb_t[2], msb_t[3], lt60_t[3]);
    snprintf(cur, sizeof(cur),
             "current     1P=%d 2P=%d S4P=%d 4P_FULL=%d CHUNK=%d SMALL_CHUNK=%d",
             MOD_1_1P_THRESHOLD, MOD_1S_2P_THRESHOLD, MOD_1S_4P_THRESHOLD,
             MOD_1_4P_THRESHOLD, MOD_1_CHUNK_THRESHOLD, MOD_1_SMALL_CHUNK_THRESHOLD);
    snprintf(extra, sizeof(extra), "8p_vs_4p lt60 crossover = %d", lt60_t[2]);
    const char* const details[] = {cur, extra};
    const lmmp_tune_result_text report = {
        .details = details, .detail_count = ARRAY_SIZE(details), .canonical = canonical,
        .stable_points = 3, .total_points = 3, .grid_points = 3, .available = true,
    };
    lmmp_tune_print_result_text(&report);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    const lmmp_tune_param_value parameters[] = {
        {"MOD_1_1P_THRESHOLD", (double)MOD_1_1P_THRESHOLD, (double)MOD_1_1P_THRESHOLD, false, false},
        {"MOD_1S_2P_THRESHOLD", (double)MOD_1S_2P_THRESHOLD, (double)MOD_1S_2P_THRESHOLD, false, false},
        {"MOD_1S_4P_THRESHOLD", (double)MOD_1S_4P_THRESHOLD, (double)MOD_1S_4P_THRESHOLD, false, false},
        {"MOD_1_4P_THRESHOLD", (double)MOD_1_4P_THRESHOLD, (double)MOD_1_4P_THRESHOLD, false, false},
        {"MOD_1_CHUNK_THRESHOLD", (double)MOD_1_CHUNK_THRESHOLD, (double)MOD_1_CHUNK_THRESHOLD, false, false},
        {"MOD_1_SMALL_CHUNK_THRESHOLD", (double)MOD_1_SMALL_CHUNK_THRESHOLD, (double)MOD_1_SMALL_CHUNK_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "lmmp_mod_1_ multi-limb single-limb remainder",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "n=2..1024 across msb63/mid62/lt60",
        .inputs = "na=2..1024; div_msb63/div_mid62/div_lt60",
        .total_points = 3,
        .adaptive = false,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning, .configure_options = configure_options};
    return lmmp_tune_main(argc, argv, &app, NULL);
}
#else
int main(void) { return 0; }
#endif
