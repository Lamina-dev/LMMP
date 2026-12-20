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

#ifndef LMMP_MOD_1_SCAN_H
#define LMMP_MOD_1_SCAN_H

#include <math.h>
#include <stdlib.h>

#include "impl/mod_1.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"

/* 普通入口与已建表入口共用同一网格。切换点可重合，表示跳过中间一档。
   最后一个候选表示在整个测量范围内不切换。 */
enum { MOD_MAX = 4096, BANDS = 3, MAX_PATHS = 4 };
static const int lengths[] = {
    2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 24, 28, 32, 36, 39, 40, 41, 42, 43, 44,
    45, 46, 47, 48, 49, 50, 51, 52, 56, 60, 63, 64, 65, 66, 69, 72, 75, 78, 80, 81, 84, 87,
    88, 90, 93, 96, 99, 102, 112, 117, 127, 128, 135, 144, 153, 160, 171, 182, 192, 205, 211,
    224, 231, 240, 250, 256, 267, 280, 293, 310, 320, 335, 353, 370, 384, 397, 414, 433, 448, 471, 512,
    533, 640, 707, 768, 821, 896, 975, 1024, 1203, 1280, 1536, 1798, 2048, 2545, 3072, 3589, MOD_MAX, MOD_MAX + 1
};
enum { MOD_POINTS = ARRAY_SIZE(lengths) - 1 };

typedef struct {
    const char* name;
    mp_limb_t divisor;
    int paths;
    mp_size_t* threshold[MAX_PATHS - 1];
} mod_band;

typedef struct {
    mp_limb_t a[MOD_MAX], q[MOD_MAX], t[MOD_MAX];
    mp_limb_t cps[LMMP_MOD_1S_8P_CPS_SIZE], x, dinv;
    mp_size_t n;
    const mod_band* band;
    bool cached;
} mod_input;

typedef struct {
    mod_input* in;
    int index;
} mod_path;

typedef struct {
    double sum[MAX_PATHS][MOD_POINTS + 1];
} mod_cost;

typedef struct {
    int cut[MAX_PATHS - 1];
    double cost;
} mod_choice;

static void bind_path(void* opaque) {
    const mod_path* p = opaque;
    const mod_band* b = p->in->band;
    for (int i = 0; i < b->paths - 1; ++i)
        *b->threshold[i] = i < p->index ? 2 : MOD_MAX + 1;
}

static void reset_path(void* opaque) {
    (void)opaque;
}

static mp_limb_t run_public(void* opaque) {
    const mod_input* in = ((mod_path*)opaque)->in;
    return lmmp_mod_1_(in->a, in->n, in->x);
}

static mp_limb_t run_cached(void* opaque) {
    const mod_input* in = ((mod_path*)opaque)->in;
    return lmmp_mod_1_pre_4p_blk_(in->a, in->n, in->x, in->cps, in->dinv);
}

static mp_limb_t run_8p(void* opaque) {
    const mod_input* in = ((mod_path*)opaque)->in;
    mp_limb_t cps[LMMP_MOD_1S_8P_CPS_SIZE];
    lmmp_mod_1s_8p_cps_(cps, in->x);
    return lmmp_mod_1s_8p_(in->a, in->n, in->x, cps);
}

static bool prepare_point(mod_input* in, mp_limb_t seed, mp_limb_t* expected) {
    seed ^= in->n ^ in->x;
    if (!seed) seed = 1;
    for (mp_size_t i = 0; i < in->n; ++i) {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        in->a[i] = seed;
    }
    in->a[in->n - 1] |= LIMB_B_2;
    *expected = lmmp_div_1_(in->q, in->a, in->n, in->x);
    mp_limb_t hi = lmmp_mul_1_(in->t, in->q, in->n, in->x);
    mp_limb_t cy = lmmp_add_1_(in->t, in->t, in->n, *expected);
    return *expected < in->x && !hi && !cy && lmmp_cmp_(in->t, in->a, in->n) == 0;
}

static bool measure_point(mod_input* in, const lmmp_tune_options* opts, double* costs, bool* stable) {
    mp_limb_t expected;
    if (!prepare_point(in, opts->seed, &expected)) return false;
    mod_path path[MAX_PATHS];
    lmmp_tune_bench bench[MAX_PATHS];
    const int k = in->band->paths;
    // 小除数额外计时纯 C 八路，只作诊断，不参加分派评分。
    const int count = k + (!in->cached && k < MAX_PATHS && in->x < LIMB_B_8);
    for (int p = 0; p < count; ++p) {
        path[p] = (mod_path){in, p};
        bench[p] = (lmmp_tune_bench){
            .bind = bind_path, .reset = reset_path, .context = &path[p],
            .call = p == k ? run_8p : in->cached ? run_cached : run_public,
        };
        bind_path(&path[p]);
        if (bench[p].call(&path[p]) != expected) {
            fprintf(stderr, "mod_1 mismatch: %s n=%llu path=%d\n", in->band->name, (unsigned long long)in->n, p);
            return false;
        }
    }
    // 中间一档与其余各档交替计时，避免短输入或大输入的单链耗时影响配对精度。
    double rel[MAX_PATHS] = {0, 1.0};
    *stable = true;
    for (int p = 0; p < count; ++p) {
        if (p == 1) continue;
        double ref, val, mad0, mad1;
        unsigned retries;
        bool ok;
        if (!lmmp_tune_measure_pair(&bench[1], &bench[p], opts, &ref, &mad0, &val, &mad1, &retries, &ok) ||
            ref <= 0 || val <= 0) return false;
        rel[p] = val / ref;
        if (p < k) *stable &= ok;
        lmmp_tune_verbosef(opts, "%s,%llu,%llu,%s%d,%.8f,%.8f,%.6f,%d\n", in->band->name,
                           (unsigned long long)in->x, (unsigned long long)in->n, p == k ? "diag" : "",
                           p, ref, val, rel[p], ok);
    }
    double best = rel[0];
    for (int p = 1; p < k; ++p) best = fmin(best, rel[p]);
    for (int p = 0; p < k; ++p) costs[p] += rel[p] / best - 1;
    return true;
}

static bool scan_band(mod_input* in, mod_cost* cost, lmmp_tune_options* opts,
                      lmmp_tune_progress* progress, unsigned* stable) {
    const mod_band* b = in->band;
    if (in->cached) {
        lmmp_mod_1_4p_cps_(in->cps, b->divisor);
        in->dinv = lmmp_binvert_ulong_(b->divisor);
    }
    for (int i = 0; i < MOD_POINTS; ++i) {
        in->n = lengths[i];
        double row[MAX_PATHS] = {0};
        for (int parity = 0; parity < (in->cached ? 1 : 2); ++parity) {
            in->x = b->divisor + parity;
            bool ok;
            if (!measure_point(in, opts, row, &ok)) return false;
            *stable += ok;
            lmmp_tune_progress_step(progress, "%s n=%d", b->name, lengths[i]);
        }
        for (int p = 0; p < b->paths; ++p) cost->sum[p][i + 1] = cost->sum[p][i] + row[p];
    }
    return true;
}

/* 固定第一处切换点，前缀和给出每个连续区间的代价。三档时令最后一段为空。 */
static mod_choice best_after(const mod_cost* cost, int paths, int first) {
    mod_choice best = {.cost = INFINITY};
    for (int j = first; j <= MOD_POINTS; ++j) {
        double v = cost->sum[0][first] + cost->sum[1][j] - cost->sum[1][first];
        for (int k = paths == 3 ? MOD_POINTS : j; k <= MOD_POINTS; ++k) {
            double total = v + cost->sum[2][k] - cost->sum[2][j] + cost->sum[3][MOD_POINTS] - cost->sum[3][k];
            if (total < best.cost) best = (mod_choice){{lengths[first], lengths[j], lengths[k]}, total};
        }
    }
    return best;
}

static void score_bands(const mod_band* bands, const mod_cost* costs, bool cached, mod_choice* chosen) {
    double best = INFINITY;
    for (int b = 0; b < BANDS; ++b) chosen[b].cost = INFINITY;
    for (int i = 0; i <= MOD_POINTS; ++i) {
        mod_choice row[BANDS];
        double total = 0;
        for (int b = 0; b < BANDS; ++b) {
            row[b] = best_after(&costs[b], bands[b].paths, i);
            total += row[b].cost;
            if (!cached && row[b].cost < chosen[b].cost) chosen[b] = row[b];
        }
        if (cached && total < best) {
            best = total;
            for (int b = 0; b < BANDS; ++b) chosen[b] = row[b];
        }
    }
}

static int scan_mod_1(const mod_band* bands, bool cached, lmmp_tune_options* opts,
                      lmmp_tune_progress* progress, mod_choice* chosen) {
    mod_cost costs[BANDS] = {0};
    mod_input in = {.cached = cached};
    unsigned stable = 0;
    lmmp_tune_verbosef(opts, "band,divisor,n,path,reference_us,path_us,relative,stable\n");
    for (int b = 0; b < BANDS; ++b) {
        in.band = &bands[b];
        mp_size_t saved[MAX_PATHS - 1];
        for (int p = 0; p < bands[b].paths - 1; ++p) saved[p] = *bands[b].threshold[p];
        bool ok = scan_band(&in, &costs[b], opts, progress, &stable);
        for (int p = 0; p < bands[b].paths - 1; ++p) *bands[b].threshold[p] = saved[p];
        if (!ok) return EXIT_FAILURE;
    }
    lmmp_tune_progress_finish(progress);
    const unsigned total = MOD_POINTS * BANDS * (cached ? 1 : 2);
    if (stable < total) {
        lmmp_tune_print_unavailable("unstable measurements", stable, total);
        return EXIT_SUCCESS;
    }
    score_bands(bands, costs, cached, chosen);
    char text[256];
    if (cached) {
        snprintf(text, sizeof(text), "recommended PRE_4P=%d PRE_SMALL_CHUNK=%d PRE_MID_CHUNK=%d PRE_CHUNK=%d",
                 chosen[0].cut[0], chosen[0].cut[1], chosen[1].cut[1], chosen[2].cut[1]);
    } else {
        snprintf(text, sizeof(text), "recommended S4P=%d SMALL_CHUNK=%d S2P=%d MID_4P=%d MID_CHUNK=%d "
                 "1P=%d 4P=%d CHUNK=%d", chosen[0].cut[0], chosen[0].cut[1], chosen[1].cut[0], chosen[1].cut[1],
                 chosen[1].cut[2], chosen[2].cut[0], chosen[2].cut[1], chosen[2].cut[2]);
    }
    const lmmp_tune_result_text report = {
        .canonical = text, .stable_points = stable, .total_points = total, .grid_points = total, .available = true,
    };
    lmmp_tune_print_result_text(&report);
    return EXIT_SUCCESS;
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.8;
}

#endif
