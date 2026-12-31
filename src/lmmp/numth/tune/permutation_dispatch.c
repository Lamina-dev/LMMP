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
Tune target: PERMUTATION_USHORT_K_THRESHOLD, PERMUTATION_USHORT_B_THRESHOLD (n <= 65535)
and PERMUTATION_UINT_K_THRESHOLD, PERMUTATION_UINT_B_THRESHOLD (n > 65535) in n + B > r * K.
Dispatch: lmmp_odd_nPr_ushort_ (n > 4095, r > 10) and lmmp_odd_nPr_uint_ (r > 10) compare
n + B > r * K once at entry to select product accumulation or prime-factor decomposition.
Forced paths: bind (K=0, B=0) for product and (K=n+1, B=0) for factor through lmmp_nPr_.
Equivalence: thresholds are read once at entry and never re-read inside either sub-path.
Scoring: per-column unbiased adaptive bracket search + PAVA crossing + symmetric evaluation
around measured crossings; relative-error WLS reference fit; column-normalized mean excess
loss over a regular 2D (K, B) grid.
Oracle: both forced paths must agree in length and limbs, hit counters match, canaries intact.
*/

enum {
    GROUP_USHORT = 0,
    GROUP_UINT = 1,
    GROUP_ALL = 2,
    MAX_COLUMNS = 12,
    MAX_COLUMN_POINTS = 24,
    MAX_CAND = 31,
    MIN_R = 11,
    MIN_UINT_MAX_N = 131072,
    DEFAULT_UINT_MAX_N = 8388608,
    LIMIT_UINT_MAX_N = 67108864,
    MAX_CAP_LIMBS = 500000
};

static const mp_hlimb_t short_n_grid[] = {4096, 5377, 7060, 9269, 12169, 15976, 20975, 27538, 36154, 47466, 65535};
static const double eval_scales[] = {0.50, 0.72, 0.90, 1.12, 1.38, 2.00};

typedef struct {
    const char* group;
    const char* k_name;
    const char* b_name;
    mp_size_t default_k;
    mp_size_t default_b;
    combin_tune_entry entry;
    mp_hlimb_t n_list[MAX_COLUMNS];
    unsigned col_count;
} perm_group;

typedef struct {
    mp_hlimb_t n;
    mp_hlimb_t r;
    combin_tune_times times;
} perm_point;

typedef struct {
    perm_point points[MAX_COLUMN_POINTS];
    unsigned count;
    unsigned stable;
    double crossing;
    bool has_crossing;
} perm_column;

typedef struct {
    double fit_k;
    double fit_b;
    double rel_rmse;
    unsigned crossings;
    bool has_fit;
    double k_cand[MAX_CAND];
    double b_cand[MAX_CAND];
    unsigned k_count;
    unsigned b_count;
    double scores[MAX_CAND * MAX_CAND];
    unsigned long counts[MAX_CAND * MAX_CAND];
    double best_loss;
    double cur_loss;
    lmmp_tune_result_pair pair;
} group_outcome;

typedef struct {
    int group_mode;
    mp_hlimb_t uint_max_n;
    lmmp_tune_run_spec* spec;
    lmmp_tune_param_value params[4];
    unsigned param_count;
    char inputs_desc[96];
    perm_group groups[2];
    unsigned group_count;
    mp_size_t saved_sk, saved_sb, saved_ik, saved_ib;
} tune_state;

/* 确定性轻度抖动（[-6%, +6%]），仅用于评分补点打散周期相位。 */
static double point_jitter(mp_hlimb_t n, unsigned idx, unsigned long long seed) {
    mp_limb_t x = ((mp_limb_t)seed ^ (mp_limb_t)n) + 0x9e3779b97f4a7c15ULL * (idx + 1);
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return ((int)((x ^ (x >> 31)) % 121) - 60) / 1000.0;
}

static mp_hlimb_t clamp_r(mp_hlimb_t n, double v) {
    if (v <= (double)MIN_R) return MIN_R;
    if (v >= (double)n) return n;
    return (mp_hlimb_t)(v + 0.5);
}

static mp_hlimb_t max_safe_r(mp_hlimb_t n) {
    mp_hlimb_t lo = MIN_R;
    mp_hlimb_t hi = n;
    if (combin_input(false, n, hi).capacity <= MAX_CAP_LIMBS) return hi;
    while (lo < hi) {
        const mp_hlimb_t mid = lo + (hi - lo + 1) / 2;
        if (combin_input(false, n, mid).capacity <= MAX_CAP_LIMBS)
            lo = mid;
        else
            hi = mid - 1;
    }
    return lo;
}

static double log_ratio(const perm_point* p) {
    return log(p->times.low_us / p->times.high_us);
}

static bool has_nearby_stable(const perm_column* col, mp_hlimb_t r) {
    for (unsigned i = 0; i < col->count; ++i) {
        if (!col->points[i].times.stable) continue;
        const double ratio = (double)r / (double)col->points[i].r;
        if (ratio >= 0.92 && ratio <= 1.08) return true;
    }
    return false;
}

static bool measure_at(const perm_group* g,
                       mp_hlimb_t n,
                       mp_hlimb_t r,
                       const lmmp_tune_options* options,
                       lmmp_tune_progress* progress,
                       perm_column* col,
                       unsigned* out_idx) {
    unsigned pos = 0;
    while (pos < col->count && col->points[pos].r < r) ++pos;
    if (pos < col->count && col->points[pos].r == r) {
        if (out_idx != NULL) *out_idx = pos;
        return true;
    }
    if (col->count >= MAX_COLUMN_POINTS) return true;
    const combin_tune_input input = combin_input(false, n, r);
    const combin_tune_binding prod = {LMMP_TUNE_NPR_PRODUCT, 0, 0};
    const combin_tune_binding fac = {LMMP_TUNE_NPR_FACTOR, (mp_size_t)n + 1, 0};
    perm_point pt = {.n = n, .r = r};
    if (!combin_measure(g->group, g->entry, &input, prod, fac, options, &pt.times)) return false;
    memmove(col->points + pos + 1, col->points + pos, (col->count - pos) * sizeof(pt));
    col->points[pos] = pt;
    ++col->count;
    if (pt.times.stable) ++col->stable;
    if (out_idx != NULL) *out_idx = pos;
    lmmp_tune_progress_step(progress, "%s n=%u r=%u", g->group, n, r);
    return true;
}

/* 对列内稳定点的对数比值做保序回归（PAVA），并在零点处插值交叉位置。 */
static bool pava_crossing(const perm_column* col, mp_hlimb_t* lo_r, mp_hlimb_t* hi_r, double* cross_r) {
    mp_hlimb_t rs[MAX_COLUMN_POINTS];
    double y[MAX_COLUMN_POINTS];
    unsigned m = 0;
    for (unsigned i = 0; i < col->count; ++i) {
        if (!col->points[i].times.stable) continue;
        rs[m] = col->points[i].r;
        y[m] = log_ratio(&col->points[i]);
        ++m;
    }
    if (m < 2) return false;
    double val[MAX_COLUMN_POINTS];
    unsigned cnt[MAX_COLUMN_POINTS];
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
    double fit[MAX_COLUMN_POINTS];
    unsigned idx = 0;
    for (unsigned b = 0; b < nb; ++b)
        for (unsigned k = 0; k < cnt[b]; ++k) fit[idx++] = val[b];
    if (fit[0] >= 0.0 || fit[m - 1] <= 0.0) return false;
    unsigned k = 0;
    while (k + 1 < m && fit[k + 1] <= 0.0) ++k;
    if (k + 1 >= m) return false;
    const double a = fit[k], b = fit[k + 1];
    const double frac = (b > a) ? (-a / (b - a)) : 0.5;
    *lo_r = rs[k];
    *hi_r = rs[k + 1];
    *cross_r = (double)rs[k] * pow((double)rs[k + 1] / (double)rs[k], frac);
    return true;
}

static bool bracket_column(const perm_group* g,
                           mp_hlimb_t n,
                           mp_hlimb_t r_cap,
                           mp_hlimb_t r0,
                           const lmmp_tune_options* options,
                           lmmp_tune_progress* progress,
                           perm_column* col) {
    unsigned idx = 0;
    mp_hlimb_t cur = r0 > r_cap ? r_cap : r0;
    if (!measure_at(g, n, cur, options, progress, col, &idx)) return false;
    if (!col->points[idx].times.stable && cur < r_cap) {
        const mp_hlimb_t alt = clamp_r(r_cap, (double)cur * 1.1);
        if (!measure_at(g, n, alt, options, progress, col, &idx)) return false;
    }
    if (!col->points[idx].times.stable) return true;
    const bool go_up = log_ratio(&col->points[idx]) < 0.0;
    for (unsigned step = 0; step < 10; ++step) {
        const mp_hlimb_t next = go_up ? clamp_r(r_cap, (double)cur * 2.0) : clamp_r(r_cap, (double)cur * 0.5);
        if (next == cur) break;
        cur = next;
        if (!measure_at(g, n, cur, options, progress, col, &idx)) return false;
        if (col->points[idx].times.stable && (log_ratio(&col->points[idx]) >= 0.0) == go_up) break;
    }
    return true;
}

static bool measure_column(const perm_group* g,
                           mp_hlimb_t n,
                           mp_hlimb_t prev_n,
                           double prev_cross,
                           const lmmp_tune_options* options,
                           lmmp_tune_progress* progress,
                           perm_column* col) {
    const mp_hlimb_t r_cap = max_safe_r(n);
    const double seed_r = prev_cross > 0.0 ? prev_cross * ((double)n / (double)prev_n) : sqrt((double)MIN_R * (double)n);
    const mp_hlimb_t r0 = clamp_r(r_cap, seed_r);
    if (!bracket_column(g, n, r_cap, r0, options, progress, col)) return false;
    mp_hlimb_t lo = 0, hi = 0;
    double cross = 0.0;
    for (unsigned iter = 0; iter < 2 && pava_crossing(col, &lo, &hi, &cross); ++iter) {
        if (hi <= lo + 1 || (double)hi / (double)lo <= 1.28) break;
        mp_hlimb_t mid = clamp_r(r_cap, cross);
        if (mid <= lo || mid >= hi) mid = lo + (hi - lo) / 2;
        if (!measure_at(g, n, mid, options, progress, col, NULL)) return false;
    }
    bool has_crossing = pava_crossing(col, &lo, &hi, &cross);
    if (has_crossing) {
        for (unsigned j = 0; j < ARRAY_SIZE(eval_scales); ++j) {
            const double scaled = cross * eval_scales[j] * (1.0 + point_jitter(n, j, options->seed));
            const mp_hlimb_t r = clamp_r(r_cap, scaled);
            if (!has_nearby_stable(col, r) && !measure_at(g, n, r, options, progress, col, NULL)) return false;
        }
        has_crossing = pava_crossing(col, &lo, &hi, &cross);
    }
    col->has_crossing = has_crossing;
    char crossing[32] = "none";
    if (has_crossing) {
        col->crossing = cross;
        snprintf(crossing, sizeof(crossing), "%.2f", cross);
    }
    lmmp_tune_verbosef(options, "crossing group=%s n=%u r_cap=%u resolved=%d r=%s points=%u stable=%u\n", g->group, n,
                        r_cap, has_crossing ? 1 : 0, crossing, col->count, col->stable);
    return true;
}

/* 相对误差加权最小二乘：最小化 sum(((alpha*n + beta - r*) / r*)^2)，alpha = 1/K, beta = B/K。 */
static void fit_relative_line(const perm_group* g, const perm_column* cols, group_outcome* out) {
    double suu = 0.0, suv = 0.0, svv = 0.0, su = 0.0, sv = 0.0;
    unsigned m = 0;
    for (unsigned i = 0; i < g->col_count; ++i) {
        if (!cols[i].has_crossing) continue;
        const double u = (double)g->n_list[i] / cols[i].crossing;
        const double v = 1.0 / cols[i].crossing;
        suu += u * u;
        suv += u * v;
        svv += v * v;
        su += u;
        sv += v;
        ++m;
    }
    out->crossings = m;
    if (m < 2) return;
    const double det = suu * svv - suv * suv;
    double alpha = 0.0, beta = 0.0;
    if (det > 1e-18) {
        alpha = (su * svv - sv * suv) / det;
        beta = (suu * sv - suv * su) / det;
    }
    if (alpha <= 0.0) return;
    if (beta < 0.0) {
        beta = 0.0;
        alpha = su / suu;
        if (alpha <= 0.0) return;
    }
    out->fit_k = 1.0 / alpha;
    out->fit_b = beta / alpha;
    double sq = 0.0;
    for (unsigned i = 0; i < g->col_count; ++i) {
        if (!cols[i].has_crossing) continue;
        const double pred = ((double)g->n_list[i] + out->fit_b) / out->fit_k;
        const double err = pred / cols[i].crossing - 1.0;
        sq += err * err;
    }
    out->rel_rmse = sqrt(sq / (double)m);
    out->has_fit = true;
}

static void add_int_candidate(double* arr, unsigned* count, double value) {
    const double rounded = floor(value + 0.5);
    if (!(rounded >= 0.0 && rounded < 0x1p64) || *count >= MAX_CAND) return;
    unsigned pos = 0;
    while (pos < *count && arr[pos] < rounded) ++pos;
    if (pos < *count && arr[pos] == rounded) return;
    memmove(arr + pos + 1, arr + pos, (*count - pos) * sizeof(*arr));
    arr[pos] = rounded;
    ++(*count);
}

static double nice_step(double span, unsigned target_bins) {
    if (span <= 0.0) return 1.0;
    const double raw = span / (double)target_bins;
    const double base = pow(10.0, floor(log10(raw)));
    const double norm = raw / base;
    if (norm <= 1.0) return base;
    if (norm <= 2.0) return 2.0 * base;
    if (norm <= 5.0) return 5.0 * base;
    return 10.0 * base;
}

static void build_coarse_candidates(const perm_group* g, group_outcome* out) {
    const double cur_k = (double)*g->entry.first;
    const double cur_b = (double)*g->entry.second;
    const double k_lo = fmax(1.0, floor(out->fit_k * 0.50));
    const double k_hi = ceil(out->fit_k * 1.80);
    const double k_step = fmax(1.0, nice_step(k_hi - k_lo, 24));
    for (double k = k_lo; k <= k_hi + 0.5 && out->k_count < MAX_CAND - 2; k += k_step)
        add_int_candidate(out->k_cand, &out->k_count, k);
    add_int_candidate(out->k_cand, &out->k_count, fmax(1.0, out->fit_k));
    add_int_candidate(out->k_cand, &out->k_count, cur_k);

    const double b_span = fmax(out->fit_b * 2.5, 0.15 * (double)g->n_list[0] * out->fit_k);
    const double b_step = nice_step(b_span, 24);
    add_int_candidate(out->b_cand, &out->b_count, 0.0);
    for (double b = b_step; b <= b_span + 0.5 && out->b_count < MAX_CAND - 2; b += b_step)
        add_int_candidate(out->b_cand, &out->b_count, b);
    add_int_candidate(out->b_cand, &out->b_count, out->fit_b);
    add_int_candidate(out->b_cand, &out->b_count, cur_b);
}

static void build_fine_candidates(const perm_group* g, double center_k, double center_b, group_outcome* out) {
    out->k_count = 0;
    out->b_count = 0;
    const double k_half = fmax(8.0, ceil(center_k * 0.35));
    const double k_lo = fmax(1.0, floor(center_k - k_half));
    const double k_hi = ceil(center_k + k_half);
    const double k_step = fmax(1.0, nice_step(k_hi - k_lo, 26));
    for (double k = k_lo; k <= k_hi + 0.5 && out->k_count < MAX_CAND - 2; k += k_step)
        add_int_candidate(out->k_cand, &out->k_count, k);
    add_int_candidate(out->k_cand, &out->k_count, fmax(1.0, center_k));
    add_int_candidate(out->k_cand, &out->k_count, (double)*g->entry.first);

    const double b_half = fmax(center_b * 0.50, 0.08 * (double)g->n_list[0] * center_k);
    const double b_lo = fmax(0.0, floor(center_b - b_half));
    const double b_hi = ceil(center_b + b_half);
    const double b_step = fmax(1.0, nice_step(b_hi - b_lo, 26));
    if (b_lo == 0.0) add_int_candidate(out->b_cand, &out->b_count, 0.0);
    const double b_start = floor(b_lo / b_step) * b_step;
    for (double b = b_start; b <= b_hi + 0.5 && out->b_count < MAX_CAND - 2; b += b_step)
        if (b >= b_lo) add_int_candidate(out->b_cand, &out->b_count, b);
    add_int_candidate(out->b_cand, &out->b_count, center_b);
    add_int_candidate(out->b_cand, &out->b_count, (double)*g->entry.second);
}

static double eval_column_loss(const perm_column* col, mp_size_t k, mp_size_t b) {
    double sum = 0.0;
    unsigned n = 0;
    for (unsigned j = 0; j < col->count; ++j) {
        const perm_point* pt = &col->points[j];
        if (!pt->times.stable) continue;
        sum += combin_loss(pt->times, (mp_size_t)pt->n + b > (mp_size_t)pt->r * k);
        ++n;
    }
    return n != 0 ? sum / (double)n : 0.0;
}

static void evaluate_grid(const perm_group* g, const perm_column* cols, group_outcome* out) {
    memset(out->scores, 0, sizeof(out->scores));
    memset(out->counts, 0, sizeof(out->counts));
    for (unsigned i = 0; i < g->col_count; ++i) {
        if (cols[i].stable == 0) continue;
        for (unsigned x = 0; x < out->k_count; ++x) {
            for (unsigned y = 0; y < out->b_count; ++y) {
                const unsigned cell = x * out->b_count + y;
                out->scores[cell] += eval_column_loss(&cols[i], (mp_size_t)out->k_cand[x], (mp_size_t)out->b_cand[y]);
                ++out->counts[cell];
            }
        }
    }
}

static void score_group(const perm_group* g,
                        const perm_column* cols,
                        const lmmp_tune_options* options,
                        group_outcome* out) {
    unsigned stable_pts = 0, total_pts = 0;
    for (unsigned i = 0; i < g->col_count; ++i) {
        stable_pts += cols[i].stable;
        total_pts += cols[i].count;
    }
    fit_relative_line(g, cols, out);
    if (!out->has_fit) {
        out->pair = (lmmp_tune_result_pair){.name_x = g->k_name,
                                            .name_y = g->b_name,
                                            .available = false,
                                            .reason = "insufficient crossings for positive slope",
                                            .stable_points = stable_pts,
                                            .total_points = total_pts};
        return;
    }
    build_coarse_candidates(g, out);
    evaluate_grid(g, cols, out);
    const lmmp_tune_pair_pick coarse_pick =
        lmmp_tune_pair_argmin(out->scores, out->counts, out->k_count, out->b_count);
    build_fine_candidates(g, out->k_cand[coarse_pick.x], out->b_cand[coarse_pick.y], out);
    evaluate_grid(g, cols, out);
    out->pair = lmmp_tune_compute_result_pair(g->k_name, g->b_name, out->scores, out->counts, out->k_cand, out->k_count,
                                              out->b_cand, out->b_count, (double)*g->entry.first,
                                              (double)*g->entry.second, false, false, stable_pts, total_pts);
    const mp_size_t cur_k = *g->entry.first, cur_b = *g->entry.second;
    const mp_size_t rec_k = (mp_size_t)out->pair.recommended_x, rec_b = (mp_size_t)out->pair.recommended_y;
    unsigned valid_cols = 0;
    double cur_sum = 0.0, rec_sum = 0.0;
    for (unsigned i = 0; i < g->col_count; ++i) {
        if (cols[i].stable == 0) continue;
        cur_sum += eval_column_loss(&cols[i], cur_k, cur_b);
        rec_sum += eval_column_loss(&cols[i], rec_k, rec_b);
        ++valid_cols;
    }
    out->cur_loss = valid_cols != 0 ? cur_sum / (double)valid_cols : 0.0;
    out->best_loss = valid_cols != 0 ? rec_sum / (double)valid_cols : 0.0;
    lmmp_tune_verbosef(options,
                       "fit group=%s crossings=%u/%u fit_K=%.4f fit_B=%.1f rel_rmse=%.4f rec=(%.0f,%.0f) "
                       "cur_loss_pct=%.4f best_loss_pct=%.4f\n",
                       g->group, out->crossings, g->col_count, out->fit_k, out->fit_b, out->rel_rmse,
                       out->pair.recommended_x, out->pair.recommended_y, 100.0 * out->cur_loss, 100.0 * out->best_loss);
}

static void log_column_comparison(const perm_group* g,
                                  const perm_column* cols,
                                  const group_outcome* out,
                                  const lmmp_tune_options* options) {
    if (!out->pair.available) return;
    const double rk = out->pair.recommended_x, rb = out->pair.recommended_y;
    const double ck = (double)*g->entry.first, cb = (double)*g->entry.second;
    for (unsigned i = 0; i < g->col_count; ++i) {
        if (!cols[i].has_crossing) continue;
        const double n = (double)g->n_list[i];
        const double rec_r = (n + rb) / rk;
        const double cur_r = (n + cb) / ck;
        lmmp_tune_verbosef(options, "col group=%s n=%u cross_r=%.1f rec_r=%.1f rec_err=%.3f cur_r=%.1f cur_err=%.3f\n",
                           g->group, g->n_list[i], cols[i].crossing, rec_r, rec_r / cols[i].crossing - 1.0, cur_r,
                           cur_r / cols[i].crossing - 1.0);
    }
}

static void build_uint_grid(perm_group* g, mp_hlimb_t max_n) {
    const double lo = 65536.0;
    const double ratio = (double)max_n / lo;
    unsigned count = 0;
    for (unsigned i = 0; i < MAX_COLUMNS; ++i) {
        const mp_hlimb_t n = i == 0 ? 65536u
                              : (i + 1 == MAX_COLUMNS ? max_n : (mp_hlimb_t)(lo * pow(ratio, (double)i / (MAX_COLUMNS - 1)) + 0.5));
        if (count == 0 || n > g->n_list[count - 1]) g->n_list[count++] = n;
    }
    g->col_count = count;
}

static void configure_options(lmmp_tune_options* options, void* context) {
    (void)context;
    options->samples = 5;
    options->min_ms = 5.0;
    options->max_retry = 2;
}

static bool parse_option(void* opaque, const char* option, const char* value) {
    tune_state* st = opaque;
    if (strcmp(option, "--group") == 0) {
        if (value == NULL) {
            fputs("--group requires ushort, uint, or all\n", stderr);
            return false;
        }
        if (strcmp(value, "ushort") == 0)
            st->group_mode = GROUP_USHORT;
        else if (strcmp(value, "uint") == 0)
            st->group_mode = GROUP_UINT;
        else if (strcmp(value, "all") == 0)
            st->group_mode = GROUP_ALL;
        else {
            fprintf(stderr, "invalid --group '%s' (expected ushort, uint, or all)\n", value);
            return false;
        }
        return true;
    }
    if (strcmp(option, "--max-n") == 0) {
        if (value == NULL) {
            fputs("--max-n requires an integer\n", stderr);
            return false;
        }
        errno = 0;
        char* end;
        unsigned long v = strtoul(value, &end, 10);
        if (errno != 0 || *value < '0' || *value > '9' || *end != '\0' || v < MIN_UINT_MAX_N || v > LIMIT_UINT_MAX_N) {
            fprintf(stderr, "--max-n requires an integer in [%u,%u]\n", (unsigned)MIN_UINT_MAX_N,
                    (unsigned)LIMIT_UINT_MAX_N);
            return false;
        }
        st->uint_max_n = (mp_hlimb_t)v;
        return true;
    }
    fprintf(stderr, "unknown option '%s'\n", option);
    return false;
}

static int prepare_metadata(void* opaque) {
    tune_state* st = opaque;
    st->group_count = 0;
    st->param_count = 0;
    if (st->group_mode == GROUP_USHORT || st->group_mode == GROUP_ALL) {
        perm_group* g = &st->groups[st->group_count++];
        *g = (perm_group){.group = "ushort",
                          .k_name = "PERMUTATION_USHORT_K_THRESHOLD",
                          .b_name = "PERMUTATION_USHORT_B_THRESHOLD",
                          .default_k = PERMUTATION_USHORT_K_THRESHOLD,
                          .default_b = PERMUTATION_USHORT_B_THRESHOLD,
                          .entry = {false, &lmmp_tune_PERMUTATION_USHORT_K_THRESHOLD, &lmmp_tune_PERMUTATION_USHORT_B_THRESHOLD},
                          .col_count = ARRAY_SIZE(short_n_grid)};
        memcpy(g->n_list, short_n_grid, sizeof(short_n_grid));
        st->params[st->param_count++] = (lmmp_tune_param_value){g->k_name, (double)g->default_k, (double)*g->entry.first, false, false};
        st->params[st->param_count++] = (lmmp_tune_param_value){g->b_name, (double)g->default_b, (double)*g->entry.second, false, false};
    }
    if (st->group_mode == GROUP_UINT || st->group_mode == GROUP_ALL) {
        perm_group* g = &st->groups[st->group_count++];
        *g = (perm_group){.group = "uint",
                          .k_name = "PERMUTATION_UINT_K_THRESHOLD",
                          .b_name = "PERMUTATION_UINT_B_THRESHOLD",
                          .default_k = PERMUTATION_UINT_K_THRESHOLD,
                          .default_b = PERMUTATION_UINT_B_THRESHOLD,
                          .entry = {false, &lmmp_tune_PERMUTATION_UINT_K_THRESHOLD, &lmmp_tune_PERMUTATION_UINT_B_THRESHOLD}};
        build_uint_grid(g, st->uint_max_n);
        st->params[st->param_count++] = (lmmp_tune_param_value){g->k_name, (double)g->default_k, (double)*g->entry.first, false, false};
        st->params[st->param_count++] = (lmmp_tune_param_value){g->b_name, (double)g->default_b, (double)*g->entry.second, false, false};
    }
    if (st->group_mode == GROUP_USHORT)
        snprintf(st->inputs_desc, sizeof(st->inputs_desc), "ushort: %u n in 4096..65535 (adaptive r)",
                 st->groups[0].col_count);
    else if (st->group_mode == GROUP_UINT)
        snprintf(st->inputs_desc, sizeof(st->inputs_desc), "uint: %u n in 65536..%u (adaptive r)",
                 st->groups[0].col_count, st->uint_max_n);
    else
        snprintf(st->inputs_desc, sizeof(st->inputs_desc), "ushort 4096..65535 + uint 65536..%u (adaptive r)",
                 st->uint_max_n);
    if (st->spec != NULL) st->spec->param_count = st->param_count;
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* st = opaque;
    st->saved_sk = lmmp_tune_PERMUTATION_USHORT_K_THRESHOLD;
    st->saved_sb = lmmp_tune_PERMUTATION_USHORT_B_THRESHOLD;
    st->saved_ik = lmmp_tune_PERMUTATION_UINT_K_THRESHOLD;
    st->saved_ib = lmmp_tune_PERMUTATION_UINT_B_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* st = opaque;
    if (st->saved_sk != 0) lmmp_tune_PERMUTATION_USHORT_K_THRESHOLD = st->saved_sk;
    lmmp_tune_PERMUTATION_USHORT_B_THRESHOLD = st->saved_sb;
    if (st->saved_ik != 0) lmmp_tune_PERMUTATION_UINT_K_THRESHOLD = st->saved_ik;
    lmmp_tune_PERMUTATION_UINT_B_THRESHOLD = st->saved_ib;
}

static bool report_all_groups(const tune_state* st, const group_outcome* outcomes) {
    char lines[6][160];
    const char* details[6];
    unsigned d = 0;
    unsigned stable_sum = 0, total_sum = 0;
    bool all_ok = true;
    for (unsigned gi = 0; gi < st->group_count; ++gi) {
        const perm_group* g = &st->groups[gi];
        const group_outcome* o = &outcomes[gi];
        stable_sum += o->pair.stable_points;
        total_sum += o->pair.total_points;
        if (!o->pair.available) {
            all_ok = false;
            snprintf(lines[d], sizeof(lines[d]), "%s  unavailable (%s)", g->group,
                     o->pair.reason != NULL ? o->pair.reason : "insufficient crossings");
            details[d] = lines[d];
            ++d;
            continue;
        }
        snprintf(lines[d], sizeof(lines[d]),
                 "%s  rec=(%.0f, %.0f)  fit=(%.2f, %.0f, rmse=%.1f%%)  loss=%.3f%% (cur=%.3f%%)",
                 g->group, o->pair.recommended_x, o->pair.recommended_y, o->fit_k, o->fit_b, 100.0 * o->rel_rmse,
                 100.0 * o->best_loss, 100.0 * o->cur_loss);
        details[d] = lines[d];
        ++d;
        snprintf(lines[d], sizeof(lines[d]), "%s  flat K=%.0f..%.0f  flat B=%.0f..%.0f (%s)", g->group,
                 o->pair.flat_x_low, o->pair.flat_x_high, o->pair.flat_y_low, o->pair.flat_y_high,
                 o->pair.flat_metric);
        details[d] = lines[d];
        ++d;
    }
    char canonical[256];
    snprintf(canonical, sizeof(canonical),
             "recommended joint (%s,%s) = (%.0f, %.0f); (%s,%s) = (%.0f, %.0f)",
             st->groups[0].k_name, st->groups[0].b_name, outcomes[0].pair.recommended_x, outcomes[0].pair.recommended_y,
             st->groups[1].k_name, st->groups[1].b_name, outcomes[1].pair.recommended_x, outcomes[1].pair.recommended_y);
    const lmmp_tune_result_text res = {.details = details,
                                       .detail_count = d,
                                       .canonical = canonical,
                                       .available = all_ok,
                                       .reason = all_ok ? NULL : "one or more groups unavailable",
                                       .stable_points = stable_sum,
                                       .total_points = total_sum,
                                       .quality_scope = "all groups"};
    lmmp_tune_print_result_text(&res);
    return all_ok;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context) {
    tune_state* st = context;
    group_outcome outcomes[2] = {0};
    for (unsigned gi = 0; gi < st->group_count; ++gi) {
        const perm_group* g = &st->groups[gi];
        perm_column cols[MAX_COLUMNS] = {0};
        mp_hlimb_t prev_n = 0;
        double prev_cross = 0.0;
        for (unsigned i = 0; i < g->col_count; ++i) {
            if (!measure_column(g, g->n_list[i], prev_n, prev_cross, options, progress, &cols[i]))
                return EXIT_FAILURE;
            if (cols[i].has_crossing) {
                prev_n = g->n_list[i];
                prev_cross = cols[i].crossing;
            }
        }
        score_group(g, cols, options, &outcomes[gi]);
        log_column_comparison(g, cols, &outcomes[gi], options);
    }
    lmmp_tune_progress_sync_total(progress);
    lmmp_tune_progress_finish(progress);
    if (st->group_count == 1) {
        lmmp_tune_print_result_pair(&outcomes[0].pair);
        return outcomes[0].pair.available ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    return report_all_groups(st, outcomes) ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char** argv) {
    static const char* const extra_help[] = {
        "  --group NAME      select ushort, uint, or all (default all)",
        "  --max-n N         upper n bound for uint group in [131072,67108864] (default 8388608)",
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; n + B > r * K is read once at entry",
        "search=unbiased log-scale bracket + PAVA crossing + symmetric evaluation around crossing",
        "oracle=forced paths, hit counters, and canaries match",
    };
    tune_state state = {.group_mode = GROUP_ALL, .uint_max_n = DEFAULT_UINT_MAX_N};
    lmmp_tune_run_spec spec = {
        .program = "tune_numth_permutation_dispatch",
        .binding_mode = "runtime-branch",
        .consumer = "permutation product versus prime-factor dispatch",
        .params = state.params,
        .candidates = "adaptive 2D regular grid around relative-error WLS fit (plus current)",
        .inputs = state.inputs_desc,
        .total_points = 0,
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_help = extra_help,
        .extra_help_count = ARRAY_SIZE(extra_help),
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .configure_options = configure_options,
        .option_fn = parse_option,
        .option_context = &state,
        .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    state.spec = &spec;
    return lmmp_tune_main(argc, argv, &app, &state);
}
