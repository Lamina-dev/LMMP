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

#include <math.h>
#include <stdlib.h>

#include "tune/simple.h"


enum { COARSE_SPAN = 8, MIN_ADAPTIVE_POINTS = 24 };

static int refine_grid(void* context, int (*measure)(void*, unsigned),
                       bool (*settled)(const void*, unsigned, unsigned, unsigned), unsigned left, unsigned right) {
    if (right - left <= 1)
        return EXIT_SUCCESS;
    const unsigned mid = left + (right - left) / 2;
    if (measure(context, mid) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    if (settled(context, left, mid, right))
        return EXIT_SUCCESS;
    if (refine_grid(context, measure, settled, left, mid) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    return refine_grid(context, measure, settled, mid, right);
}

int lmmp_tune_sample_grid(unsigned count, bool full_grid, void* context,
                          int (*measure)(void*, unsigned),
                          bool (*settled)(const void*, unsigned, unsigned, unsigned)) {
    if (count == 0)
        return EXIT_SUCCESS;
    const unsigned step = full_grid || count < MIN_ADAPTIVE_POINTS ? 1 : COARSE_SPAN;
    const unsigned last = count - 1;
    for (unsigned index = 0;; index += LMMP_MIN(step, last - index)) {
        if (measure(context, index) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        if (index == last)
            break;
    }
    if (step == 1)
        return EXIT_SUCCESS;
    for (unsigned left = 0; left < last;) {
        const unsigned right = left + LMMP_MIN(step, last - left);
        if (refine_grid(context, measure, settled, left, right) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        left = right;
    }
    return EXIT_SUCCESS;
}

typedef struct {
    double low_us, high_us;
    bool measured, stable;
} grid_point;

typedef struct {
    const lmmp_tune_simple_1d* spec;
    const lmmp_tune_options* options;
    lmmp_tune_progress* progress;
    void* context;
    grid_point* points;
    unsigned measured, stable;
} simple_scan;

static int measure_grid_point(void* opaque, unsigned index) {
    simple_scan* scan = opaque;
    const lmmp_tune_simple_1d* spec = scan->spec;
    const mp_size_t n = spec->min_n + index * spec->step_n;
    grid_point* point = &scan->points[index];
    if (spec->measure_point(scan->context, scan->options, n, &point->low_us, &point->high_us, &point->stable) !=
        EXIT_SUCCESS)
        return EXIT_FAILURE;
    point->measured = true;
    ++scan->measured;
    scan->stable += point->stable;
    lmmp_tune_progress_step(scan->progress, "n=%llu%s", (unsigned long long)n, point->stable ? "" : " unstable");
    return EXIT_SUCCESS;
}

static int clear_winner(const grid_point* point, double margin) {
    if (!point->stable)
        return 0;
    if (point->low_us > (1.0 + margin) * point->high_us)
        return 1;
    if (point->high_us > (1.0 + margin) * point->low_us)
        return -1;
    return 0;
}

static bool grid_interval_settled(const void* opaque, unsigned left, unsigned mid, unsigned right) {
    const simple_scan* scan = opaque;
    const double margin = fmax(0.03, scan->options->mad_limit);
    const int winner = clear_winner(&scan->points[mid], margin);
    return winner != 0 && clear_winner(&scan->points[left], margin) == winner &&
           clear_winner(&scan->points[right], margin) == winner;
}

static void score_grid(const simple_scan* scan, unsigned count, double* scores, unsigned long* counts) {
    const lmmp_tune_simple_1d* spec = scan->spec;
    const grid_point* points = scan->points;
    unsigned left = 0, right = 0;
    for (unsigned index = 0; index < count; ++index) {
        double low_us, high_us;
        if (points[index].measured) {
            left = index;
            if (!points[index].stable)
                continue;
            low_us = points[index].low_us;
            high_us = points[index].high_us;
        } else {
            /* 只有胜负明确且一致的区间允许插值，计分仍按原网格等权。 */
            if (right <= left) {
                right = left + 1;
                while (!points[right].measured)
                    ++right;
            }
            const double fraction = (double)(index - left) / (right - left);
            low_us = points[left].low_us + fraction * (points[right].low_us - points[left].low_us);
            high_us = points[left].high_us + fraction * (points[right].high_us - points[left].high_us);
        }
        lmmp_tune_score_point_step(scores, counts, spec->candidate_min, spec->candidate_max, spec->candidate_step,
                                   spec->min_n + index * spec->step_n, 0, low_us, high_us);
    }
}

int lmmp_tune_run_simple_1d(const lmmp_tune_simple_1d* spec,
                            lmmp_tune_options* options,
                            lmmp_tune_progress* progress,
                            void* context,
                            double* scores,
                            unsigned long* counts) {
    const unsigned count = (unsigned)((spec->max_n - spec->min_n) / spec->step_n + 1);
    grid_point* points = calloc(count, sizeof(*points));
    if (points == NULL) {
        fputs("cannot allocate tune grid\n", stderr);
        return EXIT_FAILURE;
    }
    simple_scan scan = {.spec = spec, .options = options, .progress = progress, .context = context, .points = points};
    const int status = lmmp_tune_sample_grid(count, options->full_grid, &scan, measure_grid_point, grid_interval_settled);
    if (status == EXIT_SUCCESS)
        score_grid(&scan, count, scores, counts);
    free(points);
    if (status != EXIT_SUCCESS)
        return status;
    const int step = spec->candidate_step > 0 ? spec->candidate_step : 1;
    for (int candidate = spec->candidate_min; candidate <= spec->candidate_max; candidate += step) {
        if (counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f scored_grid_points=%lu\n", candidate,
                               scores[candidate] / (double)counts[candidate], counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u measured=%u grid=%u\n", scan.stable,
                       scan.measured - scan.stable, scan.measured, count);
    lmmp_tune_progress_finish(progress);
    lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        spec->parameter, scores, counts, spec->candidate_min, spec->candidate_max, step, spec->current,
        scan.stable, scan.measured);
    result.grid_points = count;
    lmmp_tune_print_result_1d(&result);
    return EXIT_SUCCESS;
}

typedef struct {
    const lmmp_tune_ladder_spec* spec;
    const lmmp_tune_options* options;
    lmmp_tune_progress* progress;
    void* context;
    lmmp_tune_ladder_point* points;
    unsigned active_shape;
    unsigned measured, stable;
} ladder_scan;

static int measure_ladder_point(void* opaque, unsigned index) {
    ladder_scan* scan = opaque;
    const lmmp_tune_ladder_spec* spec = scan->spec;
    const unsigned shape = scan->active_shape;
    lmmp_tune_ladder_point* point = &scan->points[index * spec->shape_count + shape];
    if (spec->measure(scan->context, scan->options, spec->sizes[index], shape, point) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    point->measured = true;
    ++scan->measured;
    scan->stable += point->stable;
    lmmp_tune_progress_step(scan->progress, "size=%llu shape=%u%s",
                            (unsigned long long)spec->sizes[index], shape, point->stable ? "" : " unstable");
    return EXIT_SUCCESS;
}

static int ladder_winner(const lmmp_tune_ladder_point* point, double margin) {
    if (!point->stable)
        return -1;
    int best = 0;
    for (int rung = 1; rung < LMMP_TUNE_LADDER_RUNGS; ++rung)
        if (point->us[rung] < point->us[best]) best = rung;
    for (int rung = 0; rung < LMMP_TUNE_LADDER_RUNGS; ++rung)
        if (rung != best && point->us[rung] <= (1.0 + margin) * point->us[best])
            return -1;
    return best;
}

static bool ladder_shape_settled(const void* opaque, unsigned left, unsigned mid, unsigned right) {
    const ladder_scan* scan = opaque;
    const unsigned shapes = scan->spec->shape_count;
    const unsigned shape = scan->active_shape;
    const double margin = fmax(0.03, scan->options->mad_limit);
    const int winner = ladder_winner(&scan->points[mid * shapes + shape], margin);
    return winner >= 0 &&
           ladder_winner(&scan->points[left * shapes + shape], margin) == winner &&
           ladder_winner(&scan->points[right * shapes + shape], margin) == winner;
}

static void interpolate_ladder(ladder_scan* scan) {
    const lmmp_tune_ladder_spec* spec = scan->spec;
    const unsigned shapes = spec->shape_count;
    for (unsigned shape = 0; shape < shapes; ++shape) {
        unsigned left = 0, right = 0;
        for (unsigned i = 0; i < spec->size_count; ++i) {
            lmmp_tune_ladder_point* point = &scan->points[i * shapes + shape];
            if (point->measured) {
                left = i;
                continue;
            }
            if (right <= left) {
                right = left + 1;
                while (!scan->points[right * shapes + shape].measured) ++right;
            }
            const double fraction = (double)(spec->sizes[i] - spec->sizes[left]) /
                                    (double)(spec->sizes[right] - spec->sizes[left]);
            const double* low = scan->points[left * shapes + shape].us;
            const double* high = scan->points[right * shapes + shape].us;
            for (int rung = 0; rung < LMMP_TUNE_LADDER_RUNGS; ++rung)
                point->us[rung] = low[rung] + fraction * (high[rung] - low[rung]);
            point->stable = true;
        }
    }
}

static int selected_rung(bool cache_first, mp_size_t n, mp_size_t modm, mp_size_t cache) {
    if (cache_first && n >= cache) return 2;
    if (n < modm) return 0;
    return n >= cache ? 2 : 1;
}

static void score_ladder(const ladder_scan* scan, const double* xs, unsigned nx, const double* ys, unsigned ny,
                         double* scores, unsigned long* counts) {
    const lmmp_tune_ladder_spec* spec = scan->spec;
    double baseline = 0.0;
    unsigned long used = 0;
    for (unsigned i = 0; i < spec->size_count; ++i) {
        for (unsigned shape = 0; shape < spec->shape_count; ++shape) {
            const lmmp_tune_ladder_point* point = &scan->points[i * spec->shape_count + shape];
            if (!point->stable) continue;
            baseline += fmin(point->us[0], fmin(point->us[1], point->us[2]));
            ++used;
            for (unsigned x = 0; x < nx; ++x)
                for (unsigned y = 0; y < ny; ++y) {
                    const int rung = selected_rung(spec->cache_first, spec->sizes[i], (mp_size_t)xs[x], (mp_size_t)ys[y]);
                    scores[x * ny + y] += point->us[rung];
                }
        }
    }
    for (unsigned k = 0; k < nx * ny; ++k) {
        counts[k] = used;
        scores[k] = baseline > 0 ? (scores[k] / baseline - 1.0) * (double)used : 0.0;
    }
}

static int report_ladder(const ladder_scan* scan) {
    const lmmp_tune_ladder_spec* spec = scan->spec;
    const lmmp_tune_ladder_axis* x = &spec->modm;
    const lmmp_tune_ladder_axis* y = &spec->cache;
    const unsigned nx = (unsigned)((x->max - x->min) / x->step + 1);
    const unsigned ny = (unsigned)((y->max - y->min) / y->step + 1);
    double* axes = malloc((nx + ny) * sizeof(*axes));
    double* scores = calloc(nx * ny, sizeof(*scores));
    unsigned long* counts = calloc(nx * ny, sizeof(*counts));
    int status = EXIT_FAILURE;
    if (axes != NULL && scores != NULL && counts != NULL) {
        double* ys = axes + nx;
        for (unsigned i = 0; i < nx; ++i) axes[i] = x->min + (double)i * x->step;
        for (unsigned i = 0; i < ny; ++i) ys[i] = y->min + (double)i * y->step;
        score_ladder(scan, axes, nx, ys, ny, scores, counts);
        if (scan->options->verbose != NULL) {
            for (unsigned ix = 0; ix < nx; ++ix)
                for (unsigned iy = 0; iy < ny; ++iy) {
                    const unsigned k = ix * ny + iy;
                    if (counts[k] != 0)
                        lmmp_tune_verbosef(scan->options, "candidate modm=%.0f cache=%.0f loss=%.8f points=%lu\n",
                                           axes[ix], ys[iy], scores[k] / (double)counts[k], counts[k]);
                }
            lmmp_tune_verbosef(scan->options, "summary stable=%u unstable=%u measured=%u grid=%u\n", scan->stable,
                               scan->measured - scan->stable, scan->measured, spec->size_count * spec->shape_count);
        }
        lmmp_tune_result_pair result = lmmp_tune_compute_result_pair(
            x->name, y->name, scores, counts, axes, nx, ys, ny, (double)x->current, (double)y->current,
            false, false, scan->stable, scan->measured);
        result.grid_points = spec->size_count * spec->shape_count;
        result.flat_metric = "total loss vs fastest paths <= best + 1.00 pp";
        lmmp_tune_print_result_pair(&result);
        status = EXIT_SUCCESS;
    } else {
        fputs("cannot allocate tune score grid\n", stderr);
    }
    free(counts);
    free(scores);
    free(axes);
    return status;
}

int lmmp_tune_run_ladder(const lmmp_tune_ladder_spec* spec, const lmmp_tune_options* options,
                         lmmp_tune_progress* progress, void* context) {
    const unsigned count = spec->size_count * spec->shape_count;
    lmmp_tune_ladder_point* points = calloc(count, sizeof(*points));
    if (points == NULL) {
        fputs("cannot allocate tune grid\n", stderr);
        return EXIT_FAILURE;
    }
    ladder_scan scan = {.spec = spec, .options = options, .progress = progress, .context = context, .points = points};
    int status = EXIT_SUCCESS;
    for (unsigned shape = 0; shape < spec->shape_count && status == EXIT_SUCCESS; ++shape) {
        scan.active_shape = shape;
        status = lmmp_tune_sample_grid(spec->size_count, options->full_grid, &scan, measure_ladder_point,
                                       ladder_shape_settled);
    }
    lmmp_tune_progress_finish(progress);
    if (status == EXIT_SUCCESS) {
        interpolate_ladder(&scan);
        status = report_ladder(&scan);
    }
    free(points);
    return status;
}
