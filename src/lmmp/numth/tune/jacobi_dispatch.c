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
Tune target: JACOBI_HGCD_THRESHOLD。
Dispatch: lmmp_jacobi_ 按较短输入长度选择 Lehmer 或 HGCD。
Forced paths: 直接比较 lmmp_jacobi_lehmer_ 与 lmmp_jacobi_hgcd_，以 min(an, bn) 对齐。
Equivalence: 对照路径使用相同输入。
Scoring: 汇总各形状稳定点的相对损失。
Oracle: 校验两路与公开入口 lmmp_jacobi_ 的结果。
*/

enum { EQUAL, NEAR_BAL_AB, NEAR_BAL_BA, UNEVEN_AB, UNEVEN_BA, SHAPE_COUNT };
enum { MIN_N = 64, MAX_N = 2048 };

static const char program[] = "tune_numth_jacobi_dispatch";
static const char parameter[] = "JACOBI_HGCD_THRESHOLD";
static const char* const shape_name[] = {"equal", "5:4", "4:5", "2:1", "1:2"};

typedef struct {
    mp_srcptr a, b;
    mp_size_t an, bn;
    int result;
    bool hgcd;
} jacobi_bench;

typedef struct {
    int n, shape;
    double ratios[GCD_TUNE_MAX_ROUNDS];
} point;

static int run_jacobi(jacobi_bench* ctx) {
    ctx->result = ctx->hgcd ? lmmp_jacobi_hgcd_(ctx->a, ctx->an, ctx->b, ctx->bn)
                            : lmmp_jacobi_lehmer_(ctx->a, ctx->an, ctx->b, ctx->bn);
    return ctx->result;
}

static mp_limb_t call_jacobi(void* opaque) {
    return (mp_limb_t)(run_jacobi((jacobi_bench*)opaque) + 2);
}

static bool check_paths(jacobi_bench* low, jacobi_bench* high) {
    int rl = run_jacobi(low);
    int rh = run_jacobi(high);
    int rp = lmmp_jacobi_(low->a, low->an, low->b, low->bn);
    return rl == rh && rl == rp;
}

static bool run_point(point* row, unsigned round, bool measure, const lmmp_tune_options* options) {
    mp_size_t min_n = (mp_size_t)row->n;
    mp_size_t an = min_n, bn = min_n;
    if (row->shape == NEAR_BAL_AB) an = (5 * min_n + 3) / 4;
    else if (row->shape == NEAR_BAL_BA) bn = (5 * min_n + 3) / 4;
    else if (row->shape == UNEVEN_AB) an = 2 * min_n;
    else if (row->shape == UNEVEN_BA) bn = 2 * min_n;

    mp_ptr a = alloc_limbs(an + bn);
    mp_ptr b = a + an;
    mp_limb_t seed = options->seed + ((mp_limb_t)round << 32) + (mp_limb_t)row->n * 16 + 2 * (mp_limb_t)row->shape;
    fill_random(a, an, seed);
    fill_random(b, bn, seed + 1);
    if (a[an - 1] == 0) a[an - 1] = 1;
    if (b[bn - 1] == 0) b[bn - 1] = 1;
    b[0] |= 1;

    jacobi_bench low = {.a = a, .b = b, .an = an, .bn = bn, .hgcd = false};
    jacobi_bench high = {.a = a, .b = b, .an = an, .bn = bn, .hgcd = true};
    bool ok = check_paths(&low, &high);
    if (ok && measure) {
        gcd_tune_pair pair;
        ok = gcd_tune_measure(call_jacobi, &low, &high, options, &pair, &row->ratios[round]);
        if (ok) {
            lmmp_tune_verbosef(options, "%u %s %d %llu %llu %.6f %.6f %.6f %.4f %.4f %u %d\n",
                               round + 1, shape_name[row->shape], row->n,
                               (unsigned long long)an, (unsigned long long)bn,
                               pair.low_us, pair.high_us, row->ratios[round],
                               pair.low_mad, pair.high_mad, pair.retries, pair.stable);
        }
    }
    if (!ok) {
        fprintf(stderr, "jacobi check or measurement failed at %llu x %llu limb\n",
                (unsigned long long)an, (unsigned long long)bn);
    }
    lmmp_free(a);
    return ok;
}

static void recommend(const lmmp_tune_options* options, const point* rows, unsigned count, unsigned rounds, int shape) {
    double loss[MAX_N + 2] = {0};
    unsigned points = 0;
    for (unsigned i = 0; i < count; ++i) {
        const point* row = &rows[i];
        if (shape != SHAPE_COUNT && row->shape != shape) continue;
        double ratio = gcd_tune_median(row->ratios, rounds);
        if (ratio <= 0) continue;
        double fastest = LMMP_MIN(1., ratio);
        for (int candidate = MIN_N; candidate <= MAX_N + 1; ++candidate) {
            loss[candidate] += (row->n >= candidate ? ratio : 1.) / fastest - 1.;
        }
        ++points;
    }

    const char* shape_label = shape == SHAPE_COUNT ? "all" : shape_name[shape];
    if (!points) {
        lmmp_tune_verbosef(options, "shape=%s no stable points\n", shape_label);
        if (shape == SHAPE_COUNT)
            lmmp_tune_print_unavailable("no stable Jacobi measurements", points, count);
        return;
    }

    int best = MIN_N;
    for (int candidate = MIN_N; candidate <= MAX_N + 1; ++candidate) {
        loss[candidate] *= 100. / points;
        if (loss[candidate] < loss[best]) best = candidate;
    }
    int first = best, last = best;
    while (first > MIN_N && loss[first - 1] <= loss[best] + 0.1) --first;
    while (last < MAX_N + 1 && loss[last + 1] <= loss[best] + 0.1) ++last;
    lmmp_tune_verbosef(options, "# shape=%s points=%u best=%d loss_pct=%.5f within_0.1pp=%d..%d current=%d current_loss_pct=%.5f\n",
                       shape_label, points, best, loss[best], first, last, JACOBI_HGCD_THRESHOLD, loss[JACOBI_HGCD_THRESHOLD]);
    if (shape == SHAPE_COUNT) {
        const lmmp_tune_result_1d report = {
            .name = parameter, .recommended = best, .current = JACOBI_HGCD_THRESHOLD,
            .flat_low = first, .flat_high = last, .flat_metric = "average loss <= best + 0.10 pp",
            .stable_points = points, .total_points = count, .at_boundary = best == MIN_N || best == MAX_N + 1,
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
    if (JACOBI_HGCD_THRESHOLD < MIN_N || JACOBI_HGCD_THRESHOLD > MAX_N + 1) {
        fputs("JACOBI_HGCD_THRESHOLD is outside the candidate grid\n", stderr);
        return EXIT_FAILURE;
    }

    point* rows = lmmp_alloc((MAX_N - MIN_N + 1) * SHAPE_COUNT * sizeof(*rows));
    unsigned count = 0;
    for (int n = MIN_N; n <= MAX_N; ++n) {
        int step = n <= 256 ? 16 : n <= 1024 ? 32 : 64;
        if (n % step != 0 && abs(n - JACOBI_HGCD_THRESHOLD) > 1) continue;
        for (int shape = EQUAL; shape < SHAPE_COUNT; ++shape) {
            rows[count++] = (point){.n = n, .shape = shape};
        }
    }
    lmmp_tune_verbosef(options,
                       "# round shape n an bn lehmer_us hgcd_us hgcd_over_lehmer lehmer_mad hgcd_mad retries stable\n");

    lmmp_tune_progress_begin(progress, "Jacobi shapes and rounds", count * LMMP_MAX(1U, rounds));
    bool ok = true;
    for (unsigned round = 0; round < LMMP_MAX(1U, rounds) && ok; ++round) {
        for (unsigned i = 0; i < count && ok; ++i) {
            ok = run_point(&rows[i], round, rounds != 0, options);
            if (ok) lmmp_tune_progress_step(progress, "round=%u n=%d", round + 1, rows[i].n);
        }
    }
    lmmp_tune_progress_finish(progress);
    if (ok) {
        lmmp_tune_verbosef(options, "# checks_passed=%u\n", count * LMMP_MAX(1U, rounds));
        if (rounds) {
            for (int shape = EQUAL; shape <= SHAPE_COUNT; ++shape)
                recommend(options, rows, count, rounds, shape);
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
        {"JACOBI_HGCD_THRESHOLD", (double)JACOBI_HGCD_THRESHOLD, (double)JACOBI_HGCD_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "Jacobi Lehmer/HGCD dispatch",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "64..2049 step 1",
        .inputs = "64..2048 limb segmented grid and current +/-1; equal, 5:4, 4:5, 2:1, 1:2",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning,
        .configure_options = configure_options,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = gcd_tune_parse_rounds, .option_context = &rounds,
    };
    return lmmp_tune_main(argc, argv, &app, &rounds);
}
