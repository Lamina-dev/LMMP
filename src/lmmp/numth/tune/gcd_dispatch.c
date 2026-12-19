/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  This library is free software: you can redistribute it and/or modify it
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

#include "mparam.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/tune/gcd_tune.h"
#include "tune/runner.h"

/*
Tune target: GCD_HGCD_THRESHOLD, GCDEXT_HGCD_THRESHOLD。
Dispatch: 普通与扩展最大公约数按各自的分派规模选择 Lehmer 或 HGCD。
Forced paths: 直接比较两路，实现以分派规模对齐。
Equivalence: 对照路径使用相同输入。
Scoring: 汇总各形状稳定点的相对损失。
Oracle: 校验两路与公开入口的结果。
*/

enum { GCD, GCDEXT, ENTRY_COUNT };
enum { BALANCED, NEAR_BALANCED, UNEVEN, SHAPE_COUNT };
enum { MIN_N = 24, MAX_N = 2048 };

static const char program[] = "tune_numth_gcd_dispatch";
static const char* const parameter[] = {"GCD_HGCD_THRESHOLD", "GCDEXT_HGCD_THRESHOLD"};
static const char* const entry_name[] = {"gcd", "gcdext"};
static const char* const shape_name[] = {"equal", "5:4", "2:1"};

typedef struct {
    mp_ptr g, s, t;
    mp_size_t gn;
    mp_ssize_t sn, tn;
} gcd_result;

typedef struct {
    mp_srcptr u, v;
    mp_size_t un, vn;
    gcd_result result;
    int entry;
    bool hgcd;
} gcd_bench;

typedef struct {
    int n, entry, shape;
    double ratios[GCD_TUNE_MAX_ROUNDS];
} point;

static void run_gcd(gcd_bench* ctx) {
    gcd_result* r = &ctx->result;
    if (ctx->entry == GCD) {
        r->gn = ctx->hgcd ? lmmp_gcd_hgcd_(r->g, ctx->u, ctx->un, ctx->v, ctx->vn)
                         : lmmp_gcd_lehmer_(r->g, ctx->u, ctx->un, ctx->v, ctx->vn);
    } else {
        r->gn = ctx->hgcd ? lmmp_gcdext_hgcd_(r->g, r->s, &r->sn, r->t, &r->tn, ctx->u, ctx->un, ctx->v, ctx->vn)
                         : lmmp_gcdext_lehmer_(r->g, r->s, &r->sn, r->t, &r->tn, ctx->u, ctx->un, ctx->v, ctx->vn);
    }
}

static mp_limb_t call_gcd(void* opaque) {
    gcd_bench* ctx = opaque;
    run_gcd(ctx);
    const gcd_result* r = &ctx->result;
    return ctx->entry == GCD ? r->gn ^ r->g[0] : r->gn ^ r->g[0] ^ (mp_limb_t)r->sn ^ (mp_limb_t)r->tn;
}

static mp_size_t magnitude(mp_ssize_t n) {
    return n < 0 ? (mp_size_t)-n : (mp_size_t)n;
}

static bool same_result(const gcd_result* a, const gcd_result* b, int entry) {
    return a->gn == b->gn && a->gn > 0 && lmmp_cmp_(a->g, b->g, a->gn) == 0 &&
           (entry == GCD ||
            (a->sn == b->sn && a->tn == b->tn &&
             (!a->sn || lmmp_cmp_(a->s, b->s, magnitude(a->sn)) == 0) &&
             (!a->tn || lmmp_cmp_(a->t, b->t, magnitude(a->tn)) == 0)));
}

static bool check_paths(gcd_bench* low, gcd_bench* high, gcd_result* public_result) {
    run_gcd(low);
    run_gcd(high);
    if (!same_result(&low->result, &high->result, low->entry))
        return false;

    if (low->entry == GCD) {
        public_result->gn = lmmp_gcd_(public_result->g, low->u, low->un, low->v, low->vn);
    } else {
        public_result->gn = lmmp_gcdext_(public_result->g, public_result->s, &public_result->sn, public_result->t,
                                         &public_result->tn, low->u, low->un, low->v, low->vn);
    }
    return same_result(&low->result, public_result, low->entry);
}

static bool run_point(point* row, unsigned round, bool measure, const lmmp_tune_options* options) {
    mp_size_t un = row->n, vn = row->n;
    if (row->entry == GCD)
        vn = row->shape == UNEVEN ? un / 2 : row->shape == NEAR_BALANCED ? 4 * un / 5 : un;
    else
        un = row->shape == UNEVEN ? 2 * vn : row->shape == NEAR_BALANCED ? (5 * vn + 3) / 4 : vn;

    mp_ptr u = alloc_limbs(4 * un + 7 * vn);
    mp_ptr v = u + un, output = v + vn;
    mp_size_t stride = un + 2 * vn;
    mp_limb_t seed = options->seed + ((mp_limb_t)round << 32) + (mp_limb_t)row->n * 16 + 2 * row->shape;
    fill_random(u, un, seed);
    fill_random(v, vn, seed + 1);
    gcd_bench low = {.u = u, .v = v, .un = un, .vn = vn, .entry = row->entry,
                     .result = {.g = output, .s = output + vn, .t = output + 2 * vn}};
    gcd_bench high = low;
    high.hgcd = true;
    high.result = (gcd_result){.g = output + stride, .s = output + stride + vn, .t = output + stride + 2 * vn};
    gcd_result actual = {.g = output + 2 * stride, .s = output + 2 * stride + vn, .t = output + 2 * stride + 2 * vn};
    bool ok = check_paths(&low, &high, &actual);
    if (ok && measure) {
        gcd_tune_pair pair;
        ok = gcd_tune_measure(call_gcd, &low, &high, options, &pair, &row->ratios[round]);
        if (ok)
            lmmp_tune_verbosef(options, "%u %s %s %d %llu %llu %.6f %.6f %.6f %.4f %.4f %u %d\n", round + 1, entry_name[row->entry],
                   shape_name[row->shape], row->n, (unsigned long long)un, (unsigned long long)vn,
                   pair.low_us, pair.high_us, row->ratios[round], pair.low_mad, pair.high_mad, pair.retries, pair.stable);
    }
    if (!ok)
        fprintf(stderr, "%s check or measurement failed at %llu x %llu limb\n", entry_name[row->entry],
                (unsigned long long)un, (unsigned long long)vn);
    lmmp_free(u);
    return ok;
}

static void recommend(const lmmp_tune_options* options, const point* rows, unsigned count, unsigned rounds, int entry, int shape) {
    double loss[MAX_N + 2] = {0};
    int current = entry == GCD ? GCD_HGCD_THRESHOLD : GCDEXT_HGCD_THRESHOLD;
    unsigned points = 0, total = 0;
    for (unsigned i = 0; i < count; ++i) {
        const point* row = &rows[i];
        if (row->entry != entry || (shape != SHAPE_COUNT && row->shape != shape))
            continue;
        ++total;
        double ratio = gcd_tune_median(row->ratios, rounds);
        if (ratio <= 0)
            continue;
        double fastest = LMMP_MIN(1., ratio);
        for (int candidate = MIN_N; candidate <= MAX_N + 1; ++candidate)
            loss[candidate] += (row->n >= candidate ? ratio : 1.) / fastest - 1.;
        ++points;
    }

    const char* entry_label = entry_name[entry];
    const char* shape_label = shape == SHAPE_COUNT ? "all" : shape_name[shape];
    if (!points) {
        lmmp_tune_verbosef(options, "entry=%s shape=%s no stable points\n", entry_label, shape_label);
        if (shape == SHAPE_COUNT)
            lmmp_tune_print_unavailable("no stable GCD measurements", points, total);
        return;
    }

    int best = MIN_N;
    for (int candidate = MIN_N; candidate <= MAX_N + 1; ++candidate) {
        loss[candidate] *= 100. / points;
        if (loss[candidate] < loss[best])
            best = candidate;
    }
    int first = best, last = best;
    while (first > MIN_N && loss[first - 1] <= loss[best] + 0.1) --first;
    while (last < MAX_N + 1 && loss[last + 1] <= loss[best] + 0.1) ++last;
    lmmp_tune_verbosef(options, "# entry=%s shape=%s points=%u best=%d loss_pct=%.5f within_0.1pp=%d..%d current=%d current_loss_pct=%.5f\n",
           entry_label, shape_label, points, best, loss[best], first, last, current, loss[current]);
    if (shape == SHAPE_COUNT) {
        const lmmp_tune_result_1d report = {
            .name = parameter[entry], .recommended = best, .current = current,
            .flat_low = first, .flat_high = last, .flat_metric = "average loss <= best + 0.10 pp",
            .stable_points = points, .total_points = total, .at_boundary = best == MIN_N || best == MAX_N + 1,
            .available = true,
        };
        lmmp_tune_print_result_1d(&report);
    }
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.25;
    options->max_retry = 1;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    const unsigned rounds = *(const unsigned*)opaque;
    if (GCD_HGCD_THRESHOLD < MIN_N || GCD_HGCD_THRESHOLD > MAX_N + 1 ||
        GCDEXT_HGCD_THRESHOLD < MIN_N || GCDEXT_HGCD_THRESHOLD > MAX_N + 1) {
        fputs("GCD or extended GCD threshold is outside the candidate grid\n", stderr);
        return EXIT_FAILURE;
    }

    point* rows = lmmp_alloc((MAX_N - MIN_N + 1) * SHAPE_COUNT * ENTRY_COUNT * sizeof(*rows));
    unsigned count = 0;
    for (int n = MIN_N; n <= MAX_N; ++n) {
        int step = n < 128 ? 8 : n <= 512 ? 16 : n <= 1024 ? 32 : 64;
        if (n % step != 0 && abs(n - GCD_HGCD_THRESHOLD) > 1 && abs(n - GCDEXT_HGCD_THRESHOLD) > 1)
            continue;
        for (int entry = GCD; entry < ENTRY_COUNT; ++entry)
            for (int shape = BALANCED; shape < SHAPE_COUNT; ++shape)
                rows[count++] = (point){.n = n, .entry = entry, .shape = shape};
    }
    lmmp_tune_verbosef(options,
                       "# round entry shape n un vn lehmer_us hgcd_us hgcd_over_lehmer lehmer_mad hgcd_mad retries stable\n");

    lmmp_tune_progress_begin(progress, "GCD shapes and rounds", count * LMMP_MAX(1U, rounds));
    bool ok = true;
    for (unsigned round = 0; round < LMMP_MAX(1U, rounds) && ok; ++round)
        for (unsigned i = 0; i < count && ok; ++i) {
            ok = run_point(&rows[i], round, rounds != 0, options);
            if (ok) lmmp_tune_progress_step(progress, "round=%u n=%d", round + 1, rows[i].n);
        }
    lmmp_tune_progress_finish(progress);
    if (ok) {
        lmmp_tune_verbosef(options, "# checks_passed=%u\n", count * LMMP_MAX(1U, rounds));
        if (rounds) {
            for (int entry = GCD; entry < ENTRY_COUNT; ++entry)
                for (int shape = BALANCED; shape <= SHAPE_COUNT; ++shape)
                    recommend(options, rows, count, rounds, entry, shape);
        } else {
            lmmp_tune_print_unavailable("correctness checks passed in --rounds 0 mode", 0, 0);
        }
    }
    lmmp_free(rows);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char** argv) {
    unsigned rounds = 5;
    static const char* const help[] = {"  --rounds N        odd scan count, default 5; 0 checks results only"};
    const lmmp_tune_param_value parameters[] = {
        {"GCD_HGCD_THRESHOLD", (double)GCD_HGCD_THRESHOLD, (double)GCD_HGCD_THRESHOLD, false, false},
        {"GCDEXT_HGCD_THRESHOLD", (double)GCDEXT_HGCD_THRESHOLD, (double)GCDEXT_HGCD_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "GCD and extended GCD Lehmer/HGCD dispatch",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "24..2049 step 1",
        .inputs = "24..2048 limb segmented grid and current +/-1; equal, 5:4, 2:1",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning,
        .configure_options = configure_options,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = gcd_tune_parse_rounds, .option_context = &rounds,
    };
    return lmmp_tune_main(argc, argv, &app, &rounds);
}
