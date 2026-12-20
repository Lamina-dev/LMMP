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
#include "impl/inlines.h"
#include "impl/mul_cache.h"
#include "numth/gcd.h"
#include "numth/tune/gcd_tune.h"
#include "tune/runner.h"

/*
Tune target: HGCD_MODMUL_THRESHOLD, HGCD_MODMUL_CACHE_THRESHOLD。
Dispatch: HGCD 的两次矩阵应用各按应用前的规模选择路径。
Forced paths: 直接比较普通、梅森及缓存方案，并按矩阵应用前的规模分组。
Equivalence: 对照路径使用相同输入。
Scoring: 联合计算稳定点上各分派方案的损失。
Oracle: 逐点核对两路矩阵应用的结果。
*/

enum { ADJUST, MERSENNE, CACHE, PATH_COUNT };
enum { FIRST, SECOND, STAGE_COUNT };
enum { MIN_N = 45, MAX_N = 16384, CACHE_MIN = 256 };

static const char program[] = "tune_numth_hgcd_modmul";
static const char low_parameter[] = "HGCD_MODMUL_THRESHOLD";
static const char cache_parameter[] = "HGCD_MODMUL_CACHE_THRESHOLD";

typedef struct {
    lmmp_hgcd_matrix_t matrix;
    lmmp_hgcd_scratch_t scratch;
    mp_ptr a, b, ha, hb, matrix_buf, out_a, out_b, ref_a, ref_b;
    mp_size_t n, p, hn;
    int det;
} hgcd_input;

typedef struct {
    hgcd_input* input;
    int path;
} hgcd_bench;

typedef struct {
    int n, stage;
    double adjust_ratios[GCD_TUNE_MAX_ROUNDS], cache_ratios[GCD_TUNE_MAX_ROUNDS];
} point;

static mp_size_t apply(hgcd_input* in, int path, mp_ptr a, mp_ptr b, mp_size_t* bn) {
    if (path == ADJUST)
        return lmmp_hgcd_adjust_(&in->matrix, in->det, a, b, bn, in->ha, in->hb, in->hn,
                                in->a, in->b, in->n, in->p, in->scratch);
    return lmmp_hgcd_apply_mod_(&in->matrix, in->det, a, b, bn, in->a, in->b, in->n, path == CACHE, in->scratch);
}

static mp_limb_t call_apply(void* opaque) {
    hgcd_bench* bench = opaque;
    hgcd_input* in = bench->input;
    mp_size_t bn = 0;
    mp_size_t n = apply(in, bench->path, in->out_a, in->out_b, &bn);
    return n ? n ^ bn ^ in->out_a[0] ^ in->out_b[0] : 0;
}

static bool reduce_high(hgcd_input* in, mp_size_t n, mp_size_t p) {
    mp_size_t high_n = n - p;
    if (lmmp_zero_q_(in->b + p, high_n) || lmmp_cmp_(in->a + p, in->b + p, high_n) <= 0)
        return false;

    in->n = n;
    in->p = p;
    lmmp_copy(in->ha, in->a + p, high_n);
    lmmp_copy(in->hb, in->b + p, high_n);
    lmmp_gcd_matrix_init_buf_(&in->matrix, in->matrix_buf, high_n + 2);
    in->hn = lmmp_hgcd_core_(&in->matrix, in->ha, in->hb, high_n, in->scratch, &in->det, 0);
    return in->hn > 0;
}

static bool accepted(const hgcd_input* in, mp_size_t n, mp_size_t bn) {
    return n > 0 && n < in->n && bn > lmmp_gcd_matrix_maxlen_(&in->matrix);
}

/* 近似模式在阶段 B 复合矩阵后直接返回，数对停在阶段 B 开始前。
   用此数对复现精确模式的阶段 B，包含生产递归核的阶段 A 和桥接步进。 */
static bool prepare(hgcd_input* in, int target, int stage, mp_limb_t seed) {
    int parent = stage == FIRST ? target : LMMP_MAX(HGCD_RECURSE_THRESHOLD + 1, (4 * (target - 1) + 2) / 3);
    for (unsigned attempt = 0; attempt < 12; ++attempt) {
        mp_size_t root = parent + (stage == SECOND ? attempt / 4 : 0);
        fill_random(in->a, root, seed + 2 * attempt);
        fill_random(in->b, root, seed + 2 * attempt + 1);
        if (lmmp_cmp_(in->a, in->b, root) < 0)
            LMMP_SWAP(in->a, in->b, mp_ptr);

        mp_size_t p = root / 2;
        if (stage == SECOND) {
            int det = 1;
            lmmp_gcd_matrix_init_buf_(&in->matrix, in->matrix_buf, root + 2);
            mp_size_t n = lmmp_hgcd_core_(&in->matrix, in->a, in->b, root, in->scratch, &det, 1);
            mp_size_t floor = root / 2 + 2;
            if (n != (mp_size_t)target || n > 3 * root / 4 + 1 || n <= floor + 2)
                continue;
            p = 2 * floor - n + 1;
        }

        /* 修补路径需要精确高位数对。三条路径在同一矩阵与原数对上对拍和计时。 */
        if (reduce_high(in, target, p)) {
            mp_size_t bn = 0;
            mp_size_t n = apply(in, ADJUST, in->ref_a, in->ref_b, &bn);
            if (accepted(in, n, bn))
                return true;
        }
    }
    return false;
}

static bool check_paths(hgcd_input* in, mp_size_t* mersenne_n, mp_size_t* cache_n) {
    const lmmp_hgcd_matrix_t* m = &in->matrix;
    mp_size_t bound = lmmp_hgcd_bound_(in->n, lmmp_gcd_norm_(in->b, in->n), m->n[0][0], m->n[0][1],
                                      m->n[1][0], m->n[1][1]);
    *mersenne_n = lmmp_mersenne_next_size_(bound + 1);
    *cache_n = lmmp_fft_next_size_(bound + 1);

    mp_size_t ref_bn = 0;
    mp_size_t ref_n = lmmp_hgcd_adjust_(&in->matrix, in->det, in->ref_a, in->ref_b, &ref_bn, in->ha, in->hb,
                                       in->hn, in->a, in->b, in->n, in->p, in->scratch);
    if (!accepted(in, ref_n, ref_bn))
        return false;
    for (int path = ADJUST; path < PATH_COUNT; ++path) {
        if (path == CACHE && in->n < CACHE_MIN)
            continue;
        mp_size_t bn = 0;
        mp_size_t n = apply(in, path, in->out_a, in->out_b, &bn);
        if (n != ref_n || bn != ref_bn || lmmp_cmp_(in->out_a, in->ref_a, n) ||
            lmmp_cmp_(in->out_b, in->ref_b, n)) {
            fprintf(stderr, "matrix application mismatch: path=%d n=%llu p=%llu mod_lengths=%llu,%llu\n",
                    path, (unsigned long long)in->n, (unsigned long long)in->p,
                    (unsigned long long)*mersenne_n, (unsigned long long)*cache_n);
            return false;
        }
    }
    return true;
}

static bool measure_paths(hgcd_input* in, int path, point* row, unsigned round, mp_size_t mod_n,
                          const lmmp_tune_options* options) {
    hgcd_bench mersenne = {in, MERSENNE}, other = {in, path};
    double* ratio = path == ADJUST ? &row->adjust_ratios[round] : &row->cache_ratios[round];
    gcd_tune_pair pair;
    if (!gcd_tune_measure(call_apply, &mersenne, &other, options, &pair, ratio))
        return false;

    lmmp_tune_verbosef(options, "%u %c %d %llu %llu %llu %s %llu %.6f %.6f %.6f %.4f %.4f %u %d\n", round + 1,
           row->stage == FIRST ? 'A' : 'B', row->n, (unsigned long long)in->p,
           (unsigned long long)lmmp_gcd_matrix_maxlen_(&in->matrix), (unsigned long long)lmmp_gcd_norm_(in->b, in->n),
           path == ADJUST ? "adjust" : "cache", (unsigned long long)mod_n, pair.low_us, pair.high_us, *ratio,
           pair.low_mad, pair.high_mad, pair.retries, pair.stable);
    return true;
}

static bool run_point(point* row, unsigned round, bool measure, const lmmp_tune_options* options,
                      unsigned* checked, unsigned* skipped) {
    mp_size_t cap = (4 * (mp_size_t)row->n + 2) / 3 + 8;
    /* 阶段 B 的最小父尺寸可再重试加 2，矩阵元素还需预留 2 limb。 */
    cap = LMMP_MAX(cap, HGCD_RECURSE_THRESHOLD + 5);
    mp_size_t scratch_n = lmmp_hgcd_scratch_size_(cap);
    mp_ptr storage = alloc_limbs(12 * cap + scratch_n);
    hgcd_input in = {.a = storage, .b = storage + cap, .ha = storage + 2 * cap, .hb = storage + 3 * cap,
                     .out_a = storage + 4 * cap, .out_b = storage + 5 * cap,
                     .ref_a = storage + 6 * cap, .ref_b = storage + 7 * cap, .matrix_buf = storage + 8 * cap,
                     .scratch = {storage + 12 * cap, scratch_n}};
    mp_limb_t seed = options->seed + ((mp_limb_t)round << 32) + 64 * (mp_limb_t)row->n + 32 * row->stage;
    bool ok = true;
    if (prepare(&in, row->n, row->stage, seed)) {
        mp_size_t mersenne_n, cache_n;
        ok = check_paths(&in, &mersenne_n, &cache_n);
        if (ok && measure)
            ok = measure_paths(&in, ADJUST, row, round, mersenne_n, options) &&
                 (row->n < CACHE_MIN || measure_paths(&in, CACHE, row, round, cache_n, options));
        *checked += ok;
    } else {
        ++*skipped;
        if (row->stage == FIRST)
            ok = false;
    }
    if (!ok)
        fprintf(stderr, "hgcd check or measurement failed at stage %c n=%d\n",
                row->stage == FIRST ? 'A' : 'B', row->n);
    lmmp_free(storage);
    return ok;
}

/* 得到分派在两个阈值处的损失差。每对候选的评分为两项之和。 */
static double low_cost(double loss[][MAX_N + 2], unsigned n) {
    return loss[ADJUST][n] - loss[MERSENNE][n];
}

static double cache_cost(double loss[][MAX_N + 2], unsigned n) {
    return loss[MERSENNE][n] + loss[CACHE][MAX_N + 1] - loss[CACHE][n];
}

static void report_hgcd_stage(const lmmp_tune_options* options, double loss[][MAX_N + 2], unsigned count,
                              unsigned points, unsigned cache_points, int stage, unsigned best_low,
                              unsigned best_cache, double best, unsigned low_min, unsigned low_max,
                              unsigned cache_min, unsigned cache_max) {
    const char* label = stage == FIRST ? "A" : stage == SECOND ? "B" : "joint";
    const double scale = 100. / points;
    const double current = (low_cost(loss, HGCD_MODMUL_THRESHOLD) + cache_cost(loss, HGCD_MODMUL_CACHE_THRESHOLD)) * scale;
    const double adjust_only = loss[ADJUST][MAX_N + 1] * scale;
    const double current_low = (low_cost(loss, HGCD_MODMUL_THRESHOLD) + cache_cost(loss, MAX_N + 1)) * scale;
    unsigned best_fixed_cache = LMMP_MAX(HGCD_MODMUL_THRESHOLD, CACHE_MIN);
    for (unsigned cache = best_fixed_cache + 1; cache <= MAX_N + 1; ++cache)
        if (cache_cost(loss, cache) < cache_cost(loss, best_fixed_cache)) best_fixed_cache = cache;
    const double fixed_pair = (low_cost(loss, HGCD_MODMUL_THRESHOLD) + cache_cost(loss, best_fixed_cache)) * scale;
    lmmp_tune_verbosef(options, "# stage=%s points=%u cache_points=%u best=%u,%u loss_pct=%.5f within_0.1pp_low=%u..%u "
                       "within_0.1pp_cache=%u..%u current=%u,%u current_loss_pct=%.5f\n",
                       label, points, cache_points, best_low, best_cache, best, low_min, low_max, cache_min, cache_max,
                       HGCD_MODMUL_THRESHOLD, HGCD_MODMUL_CACHE_THRESHOLD, current);
    lmmp_tune_verbosef(options, "# stage=%s adjust_only_loss_pct=%.5f current_low_no_cache_loss_pct=%.5f "
                       "current_low_best_cache=%u current_low_best_cache_loss_pct=%.5f\n",
                       label, adjust_only, current_low, best_fixed_cache, fixed_pair);
    if (stage == STAGE_COUNT) {
        char canonical[144], flat[120], losses[96];
        snprintf(canonical, sizeof(canonical), "recommended joint (%s,%s) = (%u,%u)",
                 low_parameter, cache_parameter, best_low, best_cache);
        snprintf(flat, sizeof(flat), "flat range   low=%u..%u cache=%u..%u (within 0.10 pp, all near-optimal pairs)",
                 low_min, low_max, cache_min, cache_max);
        snprintf(losses, sizeof(losses), "loss         %.5f%% recommended, %.5f%% current", best, current);
        const char* const details[] = {flat, losses};
        const lmmp_tune_result_text report = {
            .details = details, .detail_count = ARRAY_SIZE(details), .canonical = canonical,
            .stable_points = points, .total_points = count, .available = true,
        };
        lmmp_tune_print_result_text(&report);
    }
}

static void recommend(const lmmp_tune_options* options, const point* rows, unsigned count, unsigned rounds, int stage) {
    double (*loss)[MAX_N + 2] = lmmp_alloc(PATH_COUNT * sizeof(*loss));
    memset(loss, 0, PATH_COUNT * sizeof(*loss));
    unsigned points = 0, cache_points = 0;
    for (unsigned i = 0; i < count; ++i) {
        const point* row = &rows[i];
        if (stage != STAGE_COUNT && row->stage != stage) continue;
        double adjust = gcd_tune_median(row->adjust_ratios, rounds);
        double cache = gcd_tune_median(row->cache_ratios, rounds);
        if (adjust <= 0 || (row->n >= CACHE_MIN && cache <= 0)) continue;
        double fastest = LMMP_MIN(1., adjust);
        if (cache > 0) fastest = LMMP_MIN(fastest, cache);
        unsigned k = row->n + 1;
        loss[ADJUST][k] += adjust / fastest - 1.;
        loss[MERSENNE][k] += 1. / fastest - 1.;
        if (cache > 0) {
            loss[CACHE][k] += cache / fastest - 1.;
            ++cache_points;
        }
        ++points;
    }

    const char* label = stage == FIRST ? "A" : stage == SECOND ? "B" : "joint";
    if (!points || !cache_points) {
        lmmp_tune_verbosef(options, "stage=%s insufficient stable points\n", label);
        if (stage == STAGE_COUNT)
            lmmp_tune_print_unavailable("insufficient stable HGCD measurements, including cache", points, count);
        lmmp_free(loss);
        return;
    }
    for (int path = ADJUST; path < PATH_COUNT; ++path)
        for (int n = 1; n <= MAX_N + 1; ++n) loss[path][n] += loss[path][n - 1];
    double scale = 100. / points;
    unsigned best_low = MIN_N, best_cache = CACHE_MIN, prefix_low = MIN_N;
    double best = INFINITY;
    for (unsigned cache = MIN_N; cache <= MAX_N + 1; ++cache) {
        if (low_cost(loss, cache) < low_cost(loss, prefix_low)) prefix_low = cache;
        if (cache < CACHE_MIN) continue;
        double candidate = (low_cost(loss, prefix_low) + cache_cost(loss, cache)) * scale;
        if (candidate < best) {
            best = candidate;
            best_low = prefix_low;
            best_cache = cache;
        }
    }

    unsigned low_min = best_low, low_max = best_low, cache_min = best_cache, cache_max = best_cache;
    double suffix_cache = INFINITY, prefix_cost = INFINITY;
    for (unsigned low = MAX_N + 1; low >= MIN_N; --low) {
        if (low >= CACHE_MIN) suffix_cache = LMMP_MIN(suffix_cache, cache_cost(loss, low));
        if ((low_cost(loss, low) + suffix_cache) * scale <= best + 0.1) {
            low_min = LMMP_MIN(low_min, low);
            low_max = LMMP_MAX(low_max, low);
        }
    }
    for (unsigned cache = MIN_N; cache <= MAX_N + 1; ++cache) {
        prefix_cost = LMMP_MIN(prefix_cost, low_cost(loss, cache));
        if (cache >= CACHE_MIN && (prefix_cost + cache_cost(loss, cache)) * scale <= best + 0.1) {
            cache_min = LMMP_MIN(cache_min, cache);
            cache_max = LMMP_MAX(cache_max, cache);
        }
    }
    report_hgcd_stage(options, loss, count, points, cache_points, stage, best_low, best_cache, best,
                      low_min, low_max, cache_min, cache_max);
    lmmp_free(loss);
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.20;
    options->max_retry = 1;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    const unsigned rounds = *(const unsigned*)opaque;
    if (HGCD_MODMUL_THRESHOLD < MIN_N || HGCD_MODMUL_THRESHOLD > MAX_N + 1 ||
        HGCD_MODMUL_CACHE_THRESHOLD < CACHE_MIN || HGCD_MODMUL_CACHE_THRESHOLD > MAX_N + 1 ||
        HGCD_MODMUL_THRESHOLD > HGCD_MODMUL_CACHE_THRESHOLD) {
        fputs("current HGCD thresholds are outside the ordered candidate grid\n", stderr);
        return EXIT_FAILURE;
    }

    point* rows = lmmp_alloc((MAX_N - MIN_N + 1) * STAGE_COUNT * sizeof(*rows));
    unsigned count = 0;
    for (int n = MIN_N; n <= MAX_N; ++n) {
        int step = n <= 144 ? 1 : n <= 320 ? 4 : n <= 768 ? 8 : n <= 1536 ? 32 : n <= 6144 ? 64 : 256;
        if (n % step != 0 && abs(n - HGCD_MODMUL_THRESHOLD) > 1 && abs(n - HGCD_MODMUL_CACHE_THRESHOLD) > 1)
            continue;
        if (n > HGCD_RECURSE_THRESHOLD)
            rows[count++] = (point){.n = n, .stage = FIRST};
        rows[count++] = (point){.n = n, .stage = SECOND};
    }
    lmmp_tune_verbosef(options,
                       "# round stage n p matrix_n bn path modulus_n mersenne_us path_us path_over_mersenne "
                       "mersenne_mad path_mad retries stable\n");
    lmmp_tune_progress_begin(progress, "HGCD stages and rounds", count * LMMP_MAX(1U, rounds));
    bool ok = true;
    for (unsigned round = 0; round < LMMP_MAX(1U, rounds) && ok; ++round) {
        unsigned checked = 0, skipped = 0;
        for (unsigned i = 0; i < count && ok; ++i) {
            ok = run_point(&rows[i], round, rounds != 0, options, &checked, &skipped);
            if (ok) lmmp_tune_progress_step(progress, "round=%u n=%d", round + 1, rows[i].n);
        }
        lmmp_tune_verbosef(options, "# round=%u checks_passed=%u stage_B_skipped=%u\n", round + 1, checked, skipped);
    }
    lmmp_tune_progress_finish(progress);
    if (ok && rounds)
        for (int stage = FIRST; stage <= STAGE_COUNT; ++stage)
            recommend(options, rows, count, rounds, stage);
    if (ok && !rounds)
        lmmp_tune_print_unavailable("correctness checks passed in --rounds 0 mode", 0, 0);
    lmmp_free(rows);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char** argv) {
    unsigned rounds = 5;
    static const char* const help[] = {"  --rounds N        odd scan count, default 5; 0 checks results only"};
    const lmmp_tune_param_value parameters[] = {
        {"HGCD_MODMUL_THRESHOLD", (double)HGCD_MODMUL_THRESHOLD, (double)HGCD_MODMUL_THRESHOLD, false, false},
        {"HGCD_MODMUL_CACHE_THRESHOLD", (double)HGCD_MODMUL_CACHE_THRESHOLD, (double)HGCD_MODMUL_CACHE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "First and second HGCD matrix application",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "45..16385 and 256..16385, step 1; low <= cache",
        .inputs = "45..16384 limb segmented grid and current boundaries +/-1",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning,
        .configure_options = configure_options,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = gcd_tune_parse_rounds, .option_context = &rounds,
    };
    return lmmp_tune_main(argc, argv, &app, &rounds);
}
