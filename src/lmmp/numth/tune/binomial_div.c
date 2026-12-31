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

#include "combin_tune.h"
#include "tune/runner.h"


/*
Tune target: BINOMIAL_DIV_K_THRESHOLD in K * nPr_n > 128 * fac_n.
Dispatch: lmmp_odd_nCr_uint_ (rn >= BINOMIAL_RN_BASECASE_THRESHOLD) chooses exact division
of odd nPr by odd r! when K * nPr_n > 128 * fac_n, otherwise prime-factor decomposition.
Forced paths: bind K=256 for div and K=0 for factor through lmmp_nCr_.
Equivalence: BINOMIAL_DIV_K_THRESHOLD is read once at entry and never re-read inside sub-paths.
Scoring: per-column unbiased adaptive bracket search in effective slope K_eff = 128*fac_n/nPr_n,
PAVA crossing localization, symmetric half-integer sampling around measured K*(n), and
column-normalized mean excess loss over dynamic integer K candidates.
Oracle: both forced paths must agree in length and limbs, hit counters match, canaries intact.
*/

enum {
    MAX_COLUMNS = 12,
    MAX_COL_POINTS = 24,
    MAX_SEED_RETRIES = 6,
    MAX_K_CAND = 257,
    MAX_R_CAP = 65536
};

static const mp_hlimb_t n_grid[MAX_COLUMNS] = {65536,  98304,  131072,  196608,  262144,  393216,
                                         524288, 786432, 1048576, 1572864, 2097152, 4194304};
static const double sym_k_offsets[] = {-12.0, -6.0, -4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 12.0};

typedef struct {
    mp_hlimb_t r;
    mp_size_t npr_n;
    mp_size_t fac_n;
    double keff;
    combin_tune_times times;
} binom_point;

typedef struct {
    mp_hlimb_t n;
    mp_hlimb_t r_low;
    mp_hlimb_t r_high;
    binom_point pts[MAX_COL_POINTS];
    unsigned count;
    unsigned stable;
    double cross_k;
    bool has_cross;
} binom_col;

typedef struct {
    binomial_tune_options current;
    lmmp_tune_param_value parameters[2];
    unsigned stable;
    unsigned unstable;
    unsigned attempted;
} tune_state;

static double point_keff(mp_size_t npr_n, mp_size_t fac_n) {
    return 128.0 * (double)fac_n / (double)npr_n;
}

static mp_hlimb_t r_for_keff(mp_hlimb_t n, mp_hlimb_t low, mp_hlimb_t high, double target_k) {
    while (low < high) {
        const mp_hlimb_t mid = low + (high - low) / 2;
        mp_size_t npr_n, fac_n;
        binomial_div_lengths(n, mid, &npr_n, &fac_n);
        if (128.0 * (double)fac_n < target_k * (double)npr_n)
            low = mid + 1;
        else
            high = mid;
    }
    return low;
}

static double log_ratio(const binom_point* pt) {
    return log(pt->times.low_us / pt->times.high_us);
}

static bool has_close_keff(const binom_col* col, double target_k, double tol) {
    for (unsigned i = 0; i < col->count; ++i)
        if (col->pts[i].times.stable && fabs(col->pts[i].keff - target_k) <= tol) return true;
    return false;
}

static bool measure_at(tune_state* st,
                       binom_col* col,
                       mp_hlimb_t r,
                       const lmmp_tune_options* options,
                       lmmp_tune_progress* progress,
                       unsigned* out_idx) {
    if (out_idx != NULL) *out_idx = MAX_COL_POINTS;
    if (r < col->r_low) r = col->r_low;
    if (r > col->r_high) r = col->r_high;
    unsigned pos = 0;
    while (pos < col->count && col->pts[pos].r < r) ++pos;
    if (pos < col->count && col->pts[pos].r == r) {
        if (out_idx != NULL) *out_idx = pos;
        return true;
    }
    if (col->count >= MAX_COL_POINTS) return true;
    const combin_tune_input input = combin_input(true, col->n, r);
    if (input.rn < st->current.rn_threshold) return true;
    mp_size_t npr_n, fac_n;
    binomial_div_lengths(col->n, r, &npr_n, &fac_n);
    const combin_tune_binding div_b = {LMMP_TUNE_NCR_DIV, st->current.rn_threshold, 256};
    const combin_tune_binding fac_b = {LMMP_TUNE_NCR_FACTOR, st->current.rn_threshold, 0};
    binom_point pt = {.r = r, .npr_n = npr_n, .fac_n = fac_n, .keff = point_keff(npr_n, fac_n)};
    if (!combin_measure("div_factor", binomial_entry(), &input, div_b, fac_b, options, &pt.times)) return false;
    ++st->attempted;
    if (pt.times.stable) {
        ++st->stable;
        ++col->stable;
    } else {
        ++st->unstable;
    }
    lmmp_tune_verbosef(options, "keff n=%u r=%u nPr_n=%llu fac_n=%llu keff=%.4f ratio=%.6f stable=%d\n", col->n, r,
                       (unsigned long long)npr_n, (unsigned long long)fac_n, pt.keff,
                       pt.times.low_us / pt.times.high_us, pt.times.stable ? 1 : 0);
    memmove(col->pts + pos + 1, col->pts + pos, (col->count - pos) * sizeof(pt));
    col->pts[pos] = pt;
    ++col->count;
    if (out_idx != NULL) *out_idx = pos;
    lmmp_tune_progress_step(progress, "n=%u r=%u K_eff=%.1f", col->n, r, pt.keff);
    return true;
}

/* 对列内稳定点的 ln(div_us / factor_us) 做保序回归（PAVA），插值零点对应的等效 K*。 */
static bool pava_crossing_k(const binom_col* col, unsigned* lo_i, unsigned* hi_i, double* cross_k) {
    unsigned idx_map[MAX_COL_POINTS];
    double y[MAX_COL_POINTS];
    unsigned m = 0;
    for (unsigned i = 0; i < col->count; ++i) {
        if (!col->pts[i].times.stable) continue;
        idx_map[m] = i;
        y[m] = log_ratio(&col->pts[i]);
        ++m;
    }
    if (m < 2) return false;
    double val[MAX_COL_POINTS];
    unsigned cnt[MAX_COL_POINTS];
    unsigned nb = 0;
    for (unsigned i = 0; i < m; ++i) {
        val[nb] = y[i];
        cnt[nb] = 1;
        ++nb;
        while (nb >= 2 && val[nb - 2] > val[nb - 1]) {
            const unsigned tot = cnt[nb - 2] + cnt[nb - 1];
            val[nb - 2] = (val[nb - 2] * cnt[nb - 2] + val[nb - 1] * cnt[nb - 1]) / (double)tot;
            cnt[nb - 2] = tot;
            --nb;
        }
    }
    double fit[MAX_COL_POINTS];
    unsigned p = 0;
    for (unsigned b = 0; b < nb; ++b)
        for (unsigned k = 0; k < cnt[b]; ++k) fit[p++] = val[b];
    if (fit[0] >= 0.0 || fit[m - 1] <= 0.0) return false;
    unsigned k = 0;
    while (k + 1 < m && fit[k + 1] <= 0.0) ++k;
    if (k + 1 >= m) return false;
    const double a = fit[k], b = fit[k + 1];
    const double frac = (b > a) ? (-a / (b - a)) : 0.5;
    const binom_point* plo = &col->pts[idx_map[k]];
    const binom_point* phi = &col->pts[idx_map[k + 1]];
    *lo_i = idx_map[k];
    *hi_i = idx_map[k + 1];
    *cross_k = plo->keff + frac * (phi->keff - plo->keff);
    return true;
}

static bool bracket_column(tune_state* st,
                           binom_col* col,
                           double seed_k,
                           const lmmp_tune_options* options,
                           lmmp_tune_progress* progress) {
    unsigned idx;
    mp_hlimb_t cur_r = r_for_keff(col->n, col->r_low, col->r_high, seed_k);
    if (!measure_at(st, col, cur_r, options, progress, &idx)) return false;
    if (idx == MAX_COL_POINTS || !col->pts[idx].times.stable) {
        mp_hlimb_t lo = cur_r, hi = cur_r;
        const mp_hlimb_t lower = r_for_keff(col->n, col->r_low, col->r_high, seed_k - 1.5);
        const mp_hlimb_t upper = r_for_keff(col->n, col->r_low, col->r_high, seed_k + 1.5);
        const mp_hlimb_t down = LMMP_MAX(1u, cur_r - lower);
        const mp_hlimb_t up = LMMP_MAX(1u, upper - cur_r);
        for (unsigned attempt = 0; attempt < MAX_SEED_RETRIES && (lo > col->r_low || hi < col->r_high); ++attempt) {
            if (hi < col->r_high && (lo == col->r_low || attempt % 2 == 0)) {
                hi += LMMP_MIN(up, col->r_high - hi);
                cur_r = hi;
            } else {
                lo -= LMMP_MIN(down, lo - col->r_low);
                cur_r = lo;
            }
            if (!measure_at(st, col, cur_r, options, progress, &idx)) return false;
            if (idx != MAX_COL_POINTS && col->pts[idx].times.stable) break;
        }
    }
    if (idx == MAX_COL_POINTS || !col->pts[idx].times.stable) return true;
    double cur_k = col->pts[idx].keff;
    const bool go_up = log_ratio(&col->pts[idx]) < 0.0;
    for (unsigned step = 0; step < 10; ++step) {
        cur_k += go_up ? 10.0 : -10.0;
        if (cur_k < 4.0) cur_k = 4.0;
        if (cur_k > 126.0) cur_k = 126.0;
        const mp_hlimb_t next_r = r_for_keff(col->n, col->r_low, col->r_high, cur_k);
        if (next_r == cur_r) break;
        cur_r = next_r;
        if (!measure_at(st, col, cur_r, options, progress, &idx)) return false;
        if (idx != MAX_COL_POINTS && col->pts[idx].times.stable && (log_ratio(&col->pts[idx]) >= 0.0) == go_up) break;
    }
    return true;
}

static bool measure_column(tune_state* st,
                           binom_col* col,
                           double prev_k,
                           const lmmp_tune_options* options,
                           lmmp_tune_progress* progress) {
    const double seed_k = prev_k > 0.0 ? prev_k : 64.0;
    if (!bracket_column(st, col, seed_k, options, progress)) return false;
    unsigned lo_i = 0, hi_i = 0;
    double cross_k = 0.0;
    for (unsigned iter = 0; iter < 3 && pava_crossing_k(col, &lo_i, &hi_i, &cross_k); ++iter) {
        const binom_point* plo = &col->pts[lo_i];
        const binom_point* phi = &col->pts[hi_i];
        if (phi->r <= plo->r + 1 || phi->keff - plo->keff <= 1.0) break;
        mp_hlimb_t mid_r = r_for_keff(col->n, plo->r, phi->r, cross_k);
        if (mid_r <= plo->r || mid_r >= phi->r) mid_r = plo->r + (phi->r - plo->r) / 2;
        if (!measure_at(st, col, mid_r, options, progress, NULL)) return false;
    }
    bool has_cross = pava_crossing_k(col, &lo_i, &hi_i, &cross_k);
    if (has_cross) {
        const double center_half = floor(cross_k) + 0.5;
        for (unsigned j = 0; j < ARRAY_SIZE(sym_k_offsets); ++j) {
            const double target_k = center_half + sym_k_offsets[j];
            if (target_k < 4.0 || target_k > 126.0 || has_close_keff(col, target_k, 0.42)) continue;
            const mp_hlimb_t r = r_for_keff(col->n, col->r_low, col->r_high, target_k);
            if (!measure_at(st, col, r, options, progress, NULL)) return false;
        }
        has_cross = pava_crossing_k(col, &lo_i, &hi_i, &cross_k);
    }
    col->has_cross = has_cross;
    char crossing[32] = "none";
    if (has_cross) {
        col->cross_k = cross_k;
        snprintf(crossing, sizeof(crossing), "%.3f", cross_k);
    }
    lmmp_tune_verbosef(options, "crossing n=%u resolved=%d cross_K=%s points=%u stable=%u\n", col->n,
                       has_cross ? 1 : 0, crossing, col->count, col->stable);
    return true;
}

static double eval_col_loss(const binom_col* col, unsigned k) {
    double sum = 0.0;
    unsigned n = 0;
    for (unsigned j = 0; j < col->count; ++j) {
        const binom_point* pt = &col->pts[j];
        if (!pt->times.stable) continue;
        sum += combin_loss(pt->times, (mp_size_t)k * pt->npr_n > 128 * pt->fac_n);
        ++n;
    }
    return n != 0 ? sum / (double)n : 0.0;
}

static void report_outcome(const tune_state* st,
                           const binom_col* cols,
                           unsigned col_count,
                           const lmmp_tune_options* options) {
    if (st->stable == 0) {
        const lmmp_tune_result_1d empty = {
            .name = "BINOMIAL_DIV_K_THRESHOLD", .available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_1d(&empty);
        return;
    }
    double min_ck = 128.0, max_ck = 1.0, sum_ck = 0.0;
    unsigned n_ck = 0;
    for (unsigned i = 0; i < col_count; ++i) {
        if (!cols[i].has_cross) continue;
        if (cols[i].cross_k < min_ck) min_ck = cols[i].cross_k;
        if (cols[i].cross_k > max_ck) max_ck = cols[i].cross_k;
        sum_ck += cols[i].cross_k;
        ++n_ck;
    }
    const unsigned cur_k = (unsigned)st->current.div_k;
    unsigned first_k = n_ck != 0 ? (unsigned)fmax(1.0, floor(min_ck) - 16.0) : 16u;
    unsigned last_k = n_ck != 0 ? (unsigned)fmin(255.0, ceil(max_ck) + 16.0) : 128u;
    if (cur_k < first_k) first_k = cur_k;
    if (cur_k > last_k && cur_k < MAX_K_CAND) last_k = cur_k;

    double scores[MAX_K_CAND] = {0};
    unsigned long counts[MAX_K_CAND] = {0};
    for (unsigned i = 0; i < col_count; ++i) {
        if (cols[i].stable == 0) continue;
        for (unsigned k = first_k; k <= last_k; ++k) {
            scores[k] += eval_col_loss(&cols[i], k);
            ++counts[k];
        }
    }
    for (unsigned k = first_k; k <= last_k; ++k) {
        if (counts[k] != 0)
            lmmp_tune_verbosef(options, "score K=%u loss_pct=%.6f cols=%lu\n", k,
                               100.0 * scores[k] / (double)counts[k], counts[k]);
    }
    const lmmp_tune_result_1d res = lmmp_tune_compute_result_1d_absolute(
        "BINOMIAL_DIV_K_THRESHOLD", scores, counts, (int)first_k, (int)last_k, (int)cur_k, st->stable, st->attempted,
        0.0025, "average loss <= best + 0.25 pp");
    if (n_ck != 0)
        lmmp_tune_verbosef(options, "crossing_summary cols=%u/%u mean_K=%.3f range_K=%.3f..%.3f best=%d cur=%u\n", n_ck,
                           col_count, sum_ck / (double)n_ck, min_ck, max_ck, (int)res.recommended, cur_k);
    lmmp_tune_print_result_1d(&res);
}

static void configure_options(lmmp_tune_options* options, void* context) {
    (void)context;
    options->samples = 5;
    options->min_ms = 3.0;
    options->max_retry = 2;
}

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    state->parameters[0] = (lmmp_tune_param_value){.name = "BINOMIAL_DIV_K_THRESHOLD",
                                                   .default_value = (double)BINOMIAL_DIV_K_THRESHOLD,
                                                   .current_value = (double)state->current.div_k};
    state->parameters[1] = (lmmp_tune_param_value){.name = "BINOMIAL_RN_BASECASE_THRESHOLD",
                                                   .default_value = (double)BINOMIAL_RN_BASECASE_THRESHOLD,
                                                   .current_value = (double)state->current.rn_threshold,
                                                   .fixed = true};
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context) {
    tune_state* st = context;
    binom_col cols[MAX_COLUMNS] = {0};
    double prev_k = 0.0;
    for (unsigned i = 0; i < MAX_COLUMNS; ++i) {
        const mp_hlimb_t n = n_grid[i];
        const mp_hlimb_t high = n / 2 < MAX_R_CAP ? n / 2 : MAX_R_CAP;
        const mp_hlimb_t low = binomial_r_for_rn(n, 4, high, st->current.rn_threshold);
        cols[i].n = n;
        cols[i].r_low = low;
        cols[i].r_high = high;
        if (low >= high) continue;
        if (!measure_column(st, &cols[i], prev_k, options, progress)) return EXIT_FAILURE;
        if (cols[i].has_cross) prev_k = cols[i].cross_k;
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u attempted=%u\n", st->stable, st->unstable,
                       st->attempted);
    lmmp_tune_progress_sync_total(progress);
    lmmp_tune_progress_finish(progress);
    report_outcome(st, cols, MAX_COLUMNS, options);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    state.current = binomial_current();
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_binomial_div",
        .binding_mode = "runtime-branch",
        .consumer = "binomial div versus factor dispatch",
        .params = state.parameters,
        .param_count = ARRAY_SIZE(state.parameters),
        .candidates = "adaptive integer range around measured K*(n) crossings (step 1)",
        .inputs = "12 n values in 65536..4194304 (adaptive r around K_eff crossing)",
        .total_points = 0,
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; both gates are read once at entry",
        "search=unbiased adaptive K_eff bracket + PAVA crossing + half-integer symmetric sampling",
        "oracle=forced paths, hit counters, and canaries match",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .configure_options = configure_options,
        .option_fn = binomial_option,
        .option_context = &state.current,
        .prepare_metadata = prepare_metadata,
        .run = run_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
