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
Tune target: MOD_1_PRE_4P_THRESHOLD, MOD_1_PRE_CHUNK_THRESHOLD。
Dispatch: 预计算表就绪后（如 trialdiv_blk），按被除数长度选择 preinv_1、4 路 mod_1s_4p 或 8-chunk。
Forced paths: 直接调用 lmmp_mod_preinv_1_、lmmp_mod_1s_4p_（及对照 mod_1s_8p_）与 lmmp_mod_8chunk_1_ 配对计时。
Equivalence: 同一 trialdiv 块预计算数据与相同被除数数组。
Scoring: 在网格上计算最小相对超额损失的联合切换阈值对。
Oracle: 与 lmmp_div_1_(NULL, ...) 精确余数逐点对拍。
*/

enum { PREINV, M4P, CHUNK8, M8P, PATH_COUNT = 4, MAX_N = 512 };

static const char* const program = "tune_lmmpn_mod_1_pre";
static const mp_limb_t divisor = UINT64_C(0x173d59deed7e07);

typedef struct {
    mp_ptr np;
    mp_size_t nn;
    mp_limb_t cps[LMMP_MOD_1S_8P_CPS_SIZE];
    mp_limb_t dinv;
} pre_ctx;

typedef struct {
    double excess[3];
} pre_score;

typedef struct {
    double rel[PATH_COUNT];
    bool measured, stable;
} pre_point;

typedef struct {
    mp_limb_t np[MAX_N];
    pre_ctx ctx;
    lmmp_tune_bench bench[PATH_COUNT];
    const lmmp_tune_options* options;
    lmmp_tune_progress* progress;
    pre_point points[MAX_N];
    unsigned measured, stable;
} pre_scan;

static void noop_cb(void* opaque) {
    (void)opaque;
}

static mp_limb_t call_preinv(void* opaque) {
    const pre_ctx* c = opaque;
    return lmmp_mod_preinv_1_(c->np, c->nn, divisor, c->cps[0], c->cps[1]);
}

static mp_limb_t call_m4p(void* opaque) {
    const pre_ctx* c = opaque;
    return lmmp_mod_1s_4p_(c->np, c->nn, divisor, c->cps);
}

static mp_limb_t call_chunk8(void* opaque) {
    const pre_ctx* c = opaque;
    return lmmp_mod_8chunk_1_(c->np, c->nn, divisor, c->dinv, c->cps[3], c->cps[2]);
}

static mp_limb_t call_m8p(void* opaque) {
    const pre_ctx* c = opaque;
    return lmmp_mod_1s_8p_(c->np, c->nn, divisor, c->cps);
}

static void fill_rand(mp_ptr ap, mp_size_t n, mp_limb_t seed) {
    mp_limb_t s = seed ? seed : UINT64_C(0x9e3779b97f4a7c15);
    for (mp_size_t i = 0; i < n; ++i) {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        ap[i] = s;
    }
    ap[n - 1] |= LIMB_B_2;
}

static int measure_point(void* opaque, unsigned index) {
    pre_scan* scan = opaque;
    const int n = (int)index + 1;
    scan->ctx.nn = n;
    fill_rand(scan->np, n, scan->options->seed ^ (mp_limb_t)n);
    mp_limb_t exp = lmmp_div_1_(NULL, scan->np, n, divisor);
    if (call_preinv(&scan->ctx) != exp || call_m4p(&scan->ctx) != exp ||
        call_chunk8(&scan->ctx) != exp || call_m8p(&scan->ctx) != exp) {
        fprintf(stderr, "mod_1_pre mismatch at nn=%d\n", n);
        return EXIT_FAILURE;
    }
    double pre = 0, m4_1 = 0, m4_2 = 0, c8 = 0, m4_3 = 0, m8 = 0, mad = 0;
    unsigned r1 = 0, r2 = 0, r3 = 0;
    bool s1 = false, s2 = false, s3 = false;
    if (!lmmp_tune_measure_pair(&scan->bench[PREINV], &scan->bench[M4P], scan->options, &pre, &mad, &m4_1, &mad, &r1, &s1) ||
        !lmmp_tune_measure_pair(&scan->bench[M4P], &scan->bench[CHUNK8], scan->options, &m4_2, &mad, &c8, &mad, &r2, &s2) ||
        !lmmp_tune_measure_pair(&scan->bench[M4P], &scan->bench[M8P], scan->options, &m4_3, &mad, &m8, &mad, &r3, &s3)) {
        return EXIT_FAILURE;
    }
    bool stable = s1 && s2 && s3;
    pre_point* pt = &scan->points[index];
    pt->measured = true;
    pt->stable = stable;
    pt->rel[PREINV] = pre / m4_1;
    pt->rel[M4P] = 1.0;
    pt->rel[CHUNK8] = c8 / m4_2;
    pt->rel[M8P] = m8 / m4_3;
    ++scan->measured;
    scan->stable += stable;
    lmmp_tune_verbosef(scan->options, "%d,%.4f,%.4f,%.4f,%.4f,%d\n",
                       n, pt->rel[PREINV], 1.0, pt->rel[CHUNK8], pt->rel[M8P], stable);
    lmmp_tune_progress_step(scan->progress, "nn=%d", n);
    return EXIT_SUCCESS;
}

static bool interval_settled(const void* opaque, unsigned left, unsigned mid, unsigned right) {
    const pre_scan* scan = opaque;
    const double m = fmax(0.03, scan->options->mad_limit);
    int win[3] = {-1, -1, -1};
    unsigned idx[3] = {left, mid, right};
    for (int k = 0; k < 3; ++k) {
        const pre_point* pt = &scan->points[idx[k]];
        if (!pt->stable) return false;
        int b = 0;
        for (int p = 1; p < 3; ++p) if (pt->rel[p] < pt->rel[b]) b = p;
        for (int p = 0; p < 3; ++p) if (p != b && pt->rel[p] <= (1.0 + m) * pt->rel[b]) return false;
        win[k] = b;
    }
    return win[0] >= 0 && win[0] == win[1] && win[1] == win[2];
}

static void score_and_report(const pre_scan* scan) {
    pre_score pref[MAX_N + 1] = {0};
    unsigned scored = 0, left = 0, right = 0;
    double cur_cost = 0.0;
    for (unsigned idx = 0; idx < MAX_N; ++idx) {
        const int n = (int)idx + 1;
        pref[n] = pref[n - 1];
        double c[3];
        if (scan->points[idx].measured) {
            left = idx;
            if (!scan->points[idx].stable) continue;
            for (int p = 0; p < 3; ++p) c[p] = scan->points[idx].rel[p];
        } else {
            if (right <= left) {
                right = left + 1;
                while (right < MAX_N && !scan->points[right].measured) ++right;
            }
            if (right >= MAX_N) continue;
            double f = (double)(idx - left) / (double)(right - left);
            for (int p = 0; p < 3; ++p)
                c[p] = scan->points[left].rel[p] + f * (scan->points[right].rel[p] - scan->points[left].rel[p]);
        }
        double fast = fmin(c[PREINV], fmin(c[M4P], c[CHUNK8]));
        for (int p = 0; p < 3; ++p) pref[n].excess[p] += c[p] / fast - 1.0;
        int curp = n < MOD_1_PRE_4P_THRESHOLD ? PREINV : n < MOD_1_PRE_CHUNK_THRESHOLD ? M4P : CHUNK8;
        cur_cost += c[curp] / fast - 1.0;
        ++scored;
    }
    int best_p4 = 2, best_ck = MAX_N;
    double best = INFINITY;
    for (int p4 = 2; p4 < MAX_N; ++p4) {
        for (int ck = p4 + 1; ck <= MAX_N + 1; ++ck) {
            int ckend = ck > MAX_N ? MAX_N : ck - 1;
            double cost = (pref[p4 - 1].excess[PREINV] +
                           (pref[ckend].excess[M4P] - pref[p4 - 1].excess[M4P]) +
                           (pref[MAX_N].excess[CHUNK8] - pref[ckend].excess[CHUNK8])) / scored;
            if (cost < best) { best = cost; best_p4 = p4; best_ck = ck; }
        }
    }
    char can[128], cur[96];
    snprintf(can, sizeof(can), "recommended (MOD_1_PRE_4P, MOD_1_PRE_CHUNK) = (%d, %d)", best_p4, best_ck);
    snprintf(cur, sizeof(cur), "current     (%d, %d) cur_excess=%.4f%% best=%.4f%%",
             MOD_1_PRE_4P_THRESHOLD, MOD_1_PRE_CHUNK_THRESHOLD, 100.0 * cur_cost / scored, 100.0 * best);
    const char* const details[] = {cur};
    const lmmp_tune_result_text report = {
        .details = details, .detail_count = ARRAY_SIZE(details), .canonical = can,
        .stable_points = scan->stable, .total_points = scan->measured, .grid_points = MAX_N, .available = true,
    };
    lmmp_tune_print_result_text(&report);
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.8;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    (void)opaque;
    pre_scan scan = {.options = options, .progress = progress};
    scan.ctx.np = scan.np;
    lmmp_mod_1s_8p_cps_(scan.ctx.cps, divisor);
    scan.ctx.dinv = _lmmp_binvert_1_inline_(divisor);
    mp_limb_t (*fns[PATH_COUNT])(void*) = {call_preinv, call_m4p, call_chunk8, call_m8p};
    for (int p = 0; p < PATH_COUNT; ++p)
        scan.bench[p] = (lmmp_tune_bench){.bind = noop_cb, .reset = noop_cb, .call = fns[p], .context = &scan.ctx};
    lmmp_tune_verbosef(options, "nn,preinv_rel,4p_rel,chunk8_rel,8p_rel,stable\n");
    if (lmmp_tune_sample_grid(MAX_N, options->full_grid, &scan, measure_point, interval_settled) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    lmmp_tune_progress_finish(progress);
    score_and_report(&scan);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    const lmmp_tune_param_value parameters[] = {
        {"MOD_1_PRE_4P_THRESHOLD", (double)MOD_1_PRE_4P_THRESHOLD, (double)MOD_1_PRE_4P_THRESHOLD, false, false},
        {"MOD_1_PRE_CHUNK_THRESHOLD", (double)MOD_1_PRE_CHUNK_THRESHOLD, (double)MOD_1_PRE_CHUNK_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "trialdiv_blk precomputed mod_1",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "2 <= PRE_4P < PRE_CHUNK <= 513",
        .inputs = "nn=1..512; divisor=0x173d59deed7e07",
        .total_points = MAX_N, .adaptive = true,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning, .configure_options = configure_options};
    return lmmp_tune_main(argc, argv, &app, NULL);
}
#else
int main(void) { return 0; }
#endif
