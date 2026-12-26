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

#include "impl/fft_ssa.h"
#include "impl/inlines.h"
#include "impl/mul_plan.h"
#include "mparam.h"
#include "numth/gcd.h"
#include "numth/tune/gcd_tune.h"
#include "tune/runner.h"

/*
Tune target: HGCD_MODMUL_THRESHOLD.
Dispatch: HGCD matrix application uses lmmp_hgcd_adjust_ below the threshold
and lmmp_hgcd_apply_mod_ (which internally picks cache via repeats=2) at or above it.
Forced paths: directly compare adjust vs apply_mod on identical prepared inputs.
Equivalence: both paths use the same matrix and operand pair.
Scoring: minimize mean relative excess loss over stable points.
Oracle: exact limb-by-limb match between adjust and apply_mod results.
*/

enum { ADJUST, MODMUL, PATH_COUNT };
enum { FIRST, SECOND, STAGE_COUNT };
enum { MIN_N = 45, MAX_N = 16384 };

static const char program[] = "tune_numth_hgcd_modmul";
static const char low_parameter[] = "HGCD_MODMUL_THRESHOLD";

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
    double adjust_ratios[GCD_TUNE_MAX_ROUNDS];
} point;

static mp_size_t apply(hgcd_input* in, int path, mp_ptr a, mp_ptr b, mp_size_t* bn) {
    if (path == ADJUST)
        return lmmp_hgcd_adjust_(&in->matrix, in->det, a, b, bn, in->ha, in->hb, in->hn,
                                 in->a, in->b, in->n, in->p, in->scratch);
    return lmmp_hgcd_apply_mod_(&in->matrix, in->det, a, b, bn, in->a, in->b, in->n, in->scratch);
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
        if (reduce_high(in, target, p)) {
            mp_size_t bn = 0;
            mp_size_t n = apply(in, ADJUST, in->ref_a, in->ref_b, &bn);
            if (accepted(in, n, bn))
                return true;
        }
    }
    return false;
}

static bool check_paths(hgcd_input* in) {
    mp_size_t ref_bn = 0;
    mp_size_t ref_n = apply(in, ADJUST, in->ref_a, in->ref_b, &ref_bn);
    if (!accepted(in, ref_n, ref_bn))
        return false;
    mp_size_t bn = 0;
    mp_size_t n = apply(in, MODMUL, in->out_a, in->out_b, &bn);
    if (n != ref_n || bn != ref_bn || lmmp_cmp_(in->out_a, in->ref_a, n) ||
        lmmp_cmp_(in->out_b, in->ref_b, n)) {
        fprintf(stderr, "matrix application mismatch: n=%llu p=%llu\n",
                (unsigned long long)in->n, (unsigned long long)in->p);
        return false;
    }
    return true;
}

static bool run_point(point* row, unsigned round, bool measure, const lmmp_tune_options* options,
                      unsigned* checked, unsigned* skipped) {
    mp_size_t cap = (4 * (mp_size_t)row->n + 2) / 3 + 8;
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

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    const unsigned rounds = *(const unsigned*)opaque;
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
    lmmp_tune_verbosef(options, "# round stage n modmul_us adjust_us adjust_over_modmul mad_l mad_h retries stable\n");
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

int main(int argc, char** argv) {
    unsigned rounds = 5;
    static const char* const help[] = {"  --rounds N        odd scan count, default 5; 0 checks results only"};
    const lmmp_tune_param_value parameters[] = {
        {"HGCD_MODMUL_THRESHOLD", (double)HGCD_MODMUL_THRESHOLD, (double)HGCD_MODMUL_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "First and second HGCD matrix application",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "45..16385 step 1",
        .inputs = "45..16384 limb segmented grid and current boundary +/-1",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning,
        .configure_options = configure_options,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = gcd_tune_parse_rounds, .option_context = &rounds,
    };
    return lmmp_tune_main(argc, argv, &app, &rounds);
}
