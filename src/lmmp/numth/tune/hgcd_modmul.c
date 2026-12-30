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

#include "impl/inlines.h"
#include "impl/mul_plan.h"
#include "mparam.h"
#include "lmmp/numth.h"
#include "tune/params.h"
#include "numth/gcd.h"
#include "numth/tune/gcd_tune.h"
#include "tune/runner.h"

/*
Tune target: HGCD_MODMUL_THRESHOLD.
Dispatch: 达到阈值时改用近似高位递归与梅森模乘。
Forced paths: entry 在所有递归层绑定候选值，local 仅强制当前合并方式。
Equivalence: 完整入口共用输入，局部比较共用切分位置，子递归沿用现值。
Scoring: 完整入口在共同稳定点等权平均候选与现值的耗时比，局部比较按相对损失评分。
Oracle: 完整入口核对最终结果和贝祖系数，局部比较分别用矩阵反算原输入。
*/

enum { ADJUST, MODMUL, PATH_COUNT };
enum { FIRST, SECOND, STAGE_COUNT };
enum { MIN_N = 45, MAX_N = 16384 };

static const char program[] = "tune_numth_hgcd_modmul";
static const char low_parameter[] = "HGCD_MODMUL_THRESHOLD";

typedef struct {
    lmmp_hgcd_matrix_t matrix;
    lmmp_hgcd_scratch_t scratch;
    mp_ptr a, b, ha, hb, matrix_buf, out_a, out_b;
    mp_size_t n, p;
} hgcd_input;

typedef struct {
    hgcd_input* input;
    int path;
} hgcd_bench;

typedef struct {
    int n, stage;
    double adjust_ratios[GCD_TUNE_MAX_ROUNDS];
} point;

static mp_size_t apply(hgcd_input* in, int path, mp_ptr a, mp_ptr b, mp_size_t* bn) {
    /* 每次重建子递归状态，仅模乘允许省去精确修补。 */
    mp_size_t high_n = in->n - in->p;
    lmmp_copy(in->ha, in->a + in->p, high_n);
    lmmp_copy(in->hb, in->b + in->p, high_n);
    lmmp_gcd_matrix_init_buf_(&in->matrix, in->matrix_buf, high_n + 2);
    int det;
    mp_size_t hn = lmmp_hgcd_core_(&in->matrix, in->ha, in->hb, high_n, in->scratch, &det, path == MODMUL);
    if (!hn)
        return 0;
    if (path == ADJUST)
        return lmmp_hgcd_adjust_(&in->matrix, det, a, b, bn, in->ha, in->hb, hn,
                                 in->a, in->b, in->n, in->p, in->scratch);
    return lmmp_hgcd_apply_mod_(&in->matrix, det, a, b, bn, in->a, in->b, in->n, in->scratch);
}

static mp_limb_t call_apply(void* opaque) {
    hgcd_bench* bench = opaque;
    hgcd_input* in = bench->input;
    mp_size_t bn = 0;
    mp_size_t n = apply(in, bench->path, in->out_a, in->out_b, &bn);
    return n ? n ^ bn ^ in->out_a[0] ^ in->out_b[0] : 0;
}

static bool accepted(const hgcd_input* in, mp_size_t n, mp_size_t bn) {
    return n > 0 && n < in->n && bn > lmmp_gcd_matrix_maxlen_(&in->matrix);
}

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
        in->n = target;
        in->p = p;
        mp_size_t high_n = in->n - p;
        if (!lmmp_zero_q_(in->b + p, high_n) && lmmp_cmp_(in->a + p, in->b + p, high_n) > 0) {
            mp_size_t bn = 0;
            mp_size_t n = apply(in, ADJUST, in->out_a, in->out_b, &bn);
            if (accepted(in, n, bn))
                return true;
        }
    }
    return false;
}

/* 近似递归可能提前结束，两条路径分别用各自矩阵反算原输入。 */
static bool reconstructs(const hgcd_input* in, mp_srcptr a, mp_srcptr b, mp_size_t n) {
    lmmp_hgcd_scratch_t sc = in->scratch;
    mp_size_t len = n + lmmp_gcd_matrix_maxlen_(&in->matrix);
    if (len < in->n)
        len = in->n;
    mp_ptr x = lmmp_hgcd_salloc_(&sc, len);
    mp_ptr y = lmmp_hgcd_salloc_(&sc, len);
    for (unsigned i = 0; i < 2; ++i) {
        mp_size_t u = in->matrix.n[i][0], v = in->matrix.n[i][1];
        lmmp_zero(x, len);
        lmmp_zero(y, len);
        if (u)
            lmmp_gcd_mul_(x, a, n, in->matrix.m[i][0], u);
        if (v)
            lmmp_gcd_mul_(y, b, n, in->matrix.m[i][1], v);
        if (lmmp_add_n_(x, x, y, len) || lmmp_cmp_(x, i ? in->b : in->a, in->n) ||
            (len > in->n && !lmmp_zero_q_(x + in->n, len - in->n)))
            return false;
    }
    return true;
}

static bool check_paths(hgcd_input* in) {
    for (int path = ADJUST; path < PATH_COUNT; ++path) {
        mp_size_t bn = 0;
        mp_size_t n = apply(in, path, in->out_a, in->out_b, &bn);
        if (!accepted(in, n, bn) || lmmp_gcd_norm_(in->out_b, n) != bn ||
            !(in->out_a[n - 1] | in->out_b[n - 1]) || !reconstructs(in, in->out_a, in->out_b, n)) {
            fprintf(stderr, "HGCD reduction failed: path=%d n=%llu p=%llu\n", path,
                    (unsigned long long)in->n, (unsigned long long)in->p);
            return false;
        }
    }
    return true;
}

static bool run_point(point* row, unsigned round, bool measure, const lmmp_tune_options* options,
                      unsigned* checked, unsigned* skipped) {
    mp_size_t cap = (4 * (mp_size_t)row->n + 2) / 3 + 8;
    cap = LMMP_MAX(cap, HGCD_RECURSE_THRESHOLD + 5);
    mp_size_t scratch_n = lmmp_hgcd_scratch_size_(cap);
    mp_ptr storage = alloc_limbs(10 * cap + scratch_n);
    hgcd_input in = {.a = storage, .b = storage + cap, .ha = storage + 2 * cap, .hb = storage + 3 * cap,
                     .out_a = storage + 4 * cap, .out_b = storage + 5 * cap,
                     .matrix_buf = storage + 6 * cap,
                     .scratch = {storage + 10 * cap, scratch_n}};
    mp_limb_t seed = options->seed + ((mp_limb_t)round << 32) + 64 * (mp_limb_t)row->n + 32 * row->stage;
    bool ok = true;
    if (prepare(&in, row->n, row->stage, seed)) {
        ok = check_paths(&in);
        if (ok && measure) {
            hgcd_bench modmul = {&in, MODMUL}, adjust = {&in, ADJUST};
            gcd_tune_pair pair;
            ok = gcd_tune_measure(call_apply, &modmul, &adjust, options, &pair, &row->adjust_ratios[round]);
            if (ok) {
                lmmp_tune_verbosef(options, "%u %c %d %.6f %.6f %.6f %.4f %.4f %u %d\n", round + 1,
                                   row->stage == FIRST ? 'A' : 'B', row->n, pair.low_us, pair.high_us,
                                   row->adjust_ratios[round], pair.low_mad, pair.high_mad, pair.retries, pair.stable);
            }
        }
        *checked += ok;
    } else {
        ++*skipped;
        if (row->stage == FIRST)
            ok = false;
    }
    lmmp_free(storage);
    return ok;
}

static void recommend(const lmmp_tune_options* options, const point* rows, unsigned count, unsigned rounds) {
    double (*loss)[MAX_N + 2] = lmmp_alloc(PATH_COUNT * sizeof(*loss));
    memset(loss, 0, PATH_COUNT * sizeof(*loss));
    unsigned points = 0;
    for (unsigned i = 0; i < count; ++i) {
        double adjust = gcd_tune_median(rows[i].adjust_ratios, rounds);
        if (adjust <= 0)
            continue;
        double fastest = LMMP_MIN(1., adjust);
        unsigned k = (unsigned)rows[i].n + 1;
        loss[ADJUST][k] += adjust / fastest - 1.;
        loss[MODMUL][k] += 1. / fastest - 1.;
        ++points;
    }
    if (!points) {
        lmmp_tune_print_unavailable("insufficient stable HGCD measurements", 0, count);
        lmmp_free(loss);
        return;
    }
    for (int path = 0; path < PATH_COUNT; ++path)
        for (int n = 1; n <= MAX_N + 1; ++n) loss[path][n] += loss[path][n - 1];
    double scale = 100. / points;
    unsigned best_t = MIN_N;
    double best = INFINITY;
    for (unsigned t = MIN_N; t <= MAX_N + 1; ++t) {
        double c = (loss[ADJUST][t] + (loss[MODMUL][MAX_N + 1] - loss[MODMUL][t])) * scale;
        if (c < best) {
            best = c;
            best_t = t;
        }
    }
    double current = (loss[ADJUST][HGCD_MODMUL_THRESHOLD] +
                      (loss[MODMUL][MAX_N + 1] - loss[MODMUL][HGCD_MODMUL_THRESHOLD])) * scale;
    lmmp_tune_verbosef(options, "# best=%u loss_pct=%.5f current=%u current_loss_pct=%.5f\n",
                       best_t, best, (unsigned)HGCD_MODMUL_THRESHOLD, current);
    char canonical[120], losses[96];
    snprintf(canonical, sizeof(canonical), "recommended %s = %u", low_parameter, best_t);
    snprintf(losses, sizeof(losses), "loss         %.5f%% recommended, %.5f%% current", best, current);
    const char* const details[] = {losses};
    const lmmp_tune_result_text report = {
        .details = details, .detail_count = ARRAY_SIZE(details), .canonical = canonical,
        .stable_points = points, .total_points = count, .available = true,
    };
    lmmp_tune_print_result_text(&report);
    lmmp_free(loss);
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.20;
    options->max_retry = 1;
}

static int run_local(lmmp_tune_options* options, lmmp_tune_progress* progress, unsigned rounds) {
    point* rows = lmmp_alloc((MAX_N - MIN_N + 1) * STAGE_COUNT * sizeof(*rows));
    unsigned count = 0;
    for (int n = MIN_N; n <= MAX_N; ++n) {
        int step = n <= 144 ? 1 : n <= 320 ? 4 : n <= 768 ? 8 : n <= 1536 ? 32 : n <= 6144 ? 64 : 256;
        if (n % step != 0 && abs(n - HGCD_MODMUL_THRESHOLD) > 1)
            continue;
        if (n > HGCD_RECURSE_THRESHOLD)
            rows[count++] = (point){.n = n, .stage = FIRST};
        rows[count++] = (point){.n = n, .stage = SECOND};
    }
    lmmp_tune_verbosef(options, "# round stage n approx_modmul_us exact_adjust_us adjust_over_modmul mad_l mad_h retries stable\n");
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
        recommend(options, rows, count, rounds);
    if (ok && !rounds)
        lmmp_tune_print_unavailable("correctness checks passed in --rounds 0 mode", 0, 0);
    lmmp_free(rows);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

typedef struct {
    unsigned rounds;
    bool local;
    mp_size_t saved;
    lmmp_tune_run_spec* spec;
} scan_state;

static bool parse_scan(void* opaque, const char* option, const char* value) {
    scan_state* state = opaque;
    if (!strcmp(option, "--mode")) {
        state->local = !strcmp(value, "local");
        return state->local || !strcmp(value, "entry");
    }
    return gcd_tune_parse_rounds(&state->rounds, option, value);
}

static int metadata(void* opaque) {
    scan_state* state = opaque;
    if (!state->local) {
        state->spec->consumer = "GCD, extended GCD and Jacobi, all HGCD recursion levels";
        state->spec->candidates = "current plus 2049,2305,3073,4353,5121,6145,8449,12289,15873";
        state->spec->inputs = "2304..16384 limb, equal and selected 5:4, 2:1 pairs";
    }
    return EXIT_SUCCESS;
}

static void restore(void* opaque) {
    const scan_state* state = opaque;
    lmmp_tune_HGCD_MODMUL_THRESHOLD = state->saved;
}

enum { GCD, EXT, JACOBI, ENTRIES };
static const char* const names[] = {"gcd", "gcdext", "jacobi"};
static const unsigned sizes[] = {2304, 2305, 2306, 2560, 3072, 4096, 5120, 6144, 8192, 8449, 12288, 16384};
static const unsigned thresholds[] = {2049, 2305, 3073, 4353, 5121, 6145, 8449, 12289, 15873};
enum { MAX_CHOICES = ARRAY_SIZE(thresholds) + 1 };

typedef struct {
    mp_size_t threshold, n, m, gn;
    mp_ssize_t sn, tn;
    mp_ptr a, b, g, s, t;
    int entry, symbol;
} entry_call;

static void bind_entry(void* opaque) {
    const entry_call* c = opaque;
    lmmp_tune_HGCD_MODMUL_THRESHOLD = c->threshold;
}

static mp_limb_t call_entry(void* opaque) {
    entry_call* c = opaque;
    if (c->entry == JACOBI) {
        c->symbol = lmmp_jacobi_(c->a, c->n, c->b, c->m);
        return (mp_limb_t)c->symbol;
    }
    if (c->entry == GCD)
        c->gn = lmmp_gcd_(c->g, c->a, c->n, c->b, c->m);
    else
        c->gn = lmmp_gcdext_(c->g, c->s, &c->sn, c->t, &c->tn, c->a, c->n, c->b, c->m);
    return c->gn ^ c->g[0];
}

static bool same_entry(const entry_call* a, const entry_call* b) {
    if (a->entry == JACOBI)
        return a->symbol == b->symbol;
    if (!a->gn || a->gn != b->gn || lmmp_cmp_(a->g, b->g, a->gn))
        return false;
    if (a->entry == GCD)
        return true;
    mp_size_t sn = (mp_size_t)(a->sn < 0 ? -a->sn : a->sn);
    mp_size_t tn = (mp_size_t)(a->tn < 0 ? -a->tn : a->tn);
    return a->sn == b->sn && a->tn == b->tn &&
           (!sn || !lmmp_cmp_(a->s, b->s, sn)) && (!tn || !lmmp_cmp_(a->t, b->t, tn));
}

typedef struct {
    unsigned n, m, entry;
    double ratios[MAX_CHOICES][GCD_TUNE_MAX_ROUNDS];
} entry_point;

static bool measure_entry(const lmmp_tune_options* options, entry_point* row, unsigned round,
                          const mp_size_t* choices, unsigned count, bool measure) {
    const mp_size_t stride = row->n + 2;
    mp_ptr buf = alloc_limbs(8 * stride);
    entry_call base = {.threshold = choices[0], .entry = row->entry, .n = row->n, .m = row->m,
                       .a = buf, .b = buf + stride, .g = buf + 2 * stride,
                       .s = buf + 3 * stride, .t = buf + 4 * stride};
    entry_call test = base;
    test.g += 3 * stride;
    test.s += 3 * stride;
    test.t += 3 * stride;
    mp_limb_t seed = options->seed + ((mp_limb_t)round << 32) + 65536 * base.n + 2 * base.m;
    fill_random(base.a, base.n, seed);
    fill_random(base.b, base.m, seed + 1);
    base.b[0] |= 1;
    if (!base.a[base.n - 1]) base.a[base.n - 1] = 1;
    if (!base.b[base.m - 1]) base.b[base.m - 1] = 1;
    bind_entry(&base);
    call_entry(&base);
    row->ratios[0][round] = 1.;
    bool ok = true;
    for (unsigned j = 0; j < count - 1; ++j) {
        unsigned k = 1 + (j + round + row->entry) % (count - 1);
        test.threshold = choices[k];
        /* 两个阈值均大于原输入长度，所有递归层的分派相同。 */
        if (base.n < LMMP_MIN(base.threshold, test.threshold)) {
            row->ratios[k][round] = 1.;
            continue;
        }
        bind_entry(&test);
        call_entry(&test);
        ok = same_entry(&base, &test);
        if (!ok)
            break;
        if (!measure)
            continue;
        gcd_tune_pair pair;
        double* ratio = &row->ratios[k][round];
        ok = gcd_tune_measure_bound(bind_entry, call_entry, &base, &test, options, &pair, ratio);
        if (!ok)
            break;
        lmmp_tune_verbosef(options, "%u %s %u %u %llu %.6f %.6f %.7f %d\n", round + 1,
                           names[row->entry], row->n, row->m, (unsigned long long)test.threshold,
                           pair.low_us, pair.high_us, *ratio, pair.stable);
    }
    if (!ok)
        fprintf(stderr, "%s %u x %u threshold %llu check or measurement failed\n",
                names[row->entry], row->n, row->m, (unsigned long long)test.threshold);
    lmmp_free(buf);
    return ok;
}

static void score_entries(const lmmp_tune_options* options, const entry_point* rows, unsigned points,
                          const mp_size_t* choices, unsigned count, unsigned rounds) {
    double sums[MAX_CHOICES] = {0};
    unsigned stable = 0;
    for (unsigned i = 0; i < points; ++i) {
        double ratio[MAX_CHOICES];
        unsigned k = 0;
        for (; k < count; ++k) {
            ratio[k] = gcd_tune_median(rows[i].ratios[k], rounds);
            if (ratio[k] <= 0)
                break;
        }
        if (k != count)
            continue;
        ++stable;
        for (k = 0; k < count; ++k)
            sums[k] += ratio[k];
    }
    if (!stable) {
        lmmp_tune_print_unavailable("no common stable entry points", 0, points);
        return;
    }
    char lines[MAX_CHOICES][96];
    const char* details[MAX_CHOICES];
    unsigned best = 0;
    for (unsigned k = 0; k < count; ++k) {
        lmmp_tune_verbosef(options, "# threshold=%llu mean_over_current=%.7f\n",
                           (unsigned long long)choices[k], sums[k] / stable);
        snprintf(lines[k], sizeof(lines[k]), "threshold %5llu   mean candidate/current %.6f%s",
                 (unsigned long long)choices[k], sums[k] / stable, k ? "" : " (current)");
        details[k] = lines[k];
        if (sums[k] < sums[best])
            best = k;
    }
    char canonical[120];
    snprintf(canonical, sizeof(canonical), "recommended %s = %llu", low_parameter, (unsigned long long)choices[best]);
    const lmmp_tune_result_text result = {.details = details, .detail_count = count,
        .canonical = canonical, .stable_points = stable, .total_points = points, .available = true};
    lmmp_tune_print_result_text(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    const scan_state* state = opaque;
    if (state->local)
        return run_local(options, progress, state->rounds);
    mp_size_t choices[MAX_CHOICES] = {state->saved};
    unsigned count = 1, points = 0;
    for (unsigned i = 0; i < ARRAY_SIZE(thresholds); ++i)
        if (thresholds[i] != state->saved)
            choices[count++] = thresholds[i];
    entry_point rows[ARRAY_SIZE(sizes) * 3 * ENTRIES] = {0};
    for (unsigned i = 0; i < ARRAY_SIZE(sizes); ++i) {
        unsigned n = sizes[i];
        unsigned shapes = (n == 3072 || n == 5120 || n == 8192 || n == 12288) ? 3 : 1;
        for (unsigned s = 0; s < shapes; ++s)
            for (unsigned e = 0; e < ENTRIES; ++e)
                rows[points++] = (entry_point){.n = n, .m = s == 0 ? n : s == 1 ? n * 4 / 5 : n / 2, .entry = e};
    }
    lmmp_tune_verbosef(options, "# round entry n m threshold current_us candidate_us ratio stable\n");
    unsigned passes = LMMP_MAX(1U, state->rounds);
    lmmp_tune_progress_begin(progress, "HGCD public entries", points * passes);
    bool ok = true;
    for (unsigned r = 0; r < passes && ok; ++r)
        for (unsigned i = 0; i < points && ok; ++i) {
            ok = measure_entry(options, &rows[i], r, choices, count, state->rounds != 0);
            lmmp_tune_progress_step(progress, "round=%u %s n=%u", r + 1, names[rows[i].entry], rows[i].n);
        }
    lmmp_tune_progress_finish(progress);
    if (ok && state->rounds)
        score_entries(options, rows, points, choices, count, state->rounds);
    if (ok && !state->rounds)
        lmmp_tune_print_unavailable("public entry checks passed", 0, 0);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char** argv) {
    static const char* const help[] = {"  --mode entry|local   public entries (default) or local merges",
                                       "  --rounds N        odd scan count, default 5; 0 checks results only"};
    const lmmp_tune_param_value parameters[] = {
        {"HGCD_MODMUL_THRESHOLD", (double)HGCD_MODMUL_THRESHOLD, (double)lmmp_tune_HGCD_MODMUL_THRESHOLD, false, false},
    };
    lmmp_tune_run_spec spec = {
        .program = program, .consumer = "First and second HGCD high reduction plus matrix application",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "45..16385 step 1",
        .inputs = "45..16384 limb segmented grid and current boundary +/-1",
    };
    scan_state state = {.rounds = 5, .saved = lmmp_tune_HGCD_MODMUL_THRESHOLD, .spec = &spec};
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning, .prepare_metadata = metadata, .cleanup = restore,
        .configure_options = configure_options,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = parse_scan, .option_context = &state,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
