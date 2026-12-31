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
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#if defined(LMMP_WINDOWS)
#include <io.h>
#else
#include <unistd.h>
#endif

#include "support/perf.h"
#include "tune/report.h"


#if defined(LMMP_WINDOWS)
#define lmmp_tune_isatty_(fd) _isatty(fd)
#else
#define lmmp_tune_isatty_(fd) isatty(fd)
#endif

static const char* const separator =
    "--------------------------------------------------------------------------------";

static void print_value_(bool is_double, double value) {
    if (is_double)
        printf("%.10g", value);
    else
        printf("%.0f", value);
}

// 阈值存入 double 时 MP_SIZE_MAX 会被舍入为 2^64，报告中保留禁用标记。
static void print_param_value_(FILE* out, bool is_double, double value) {
    if (!is_double && value == (double)((mp_size_t)-1))
        fprintf(out, "%llu", (unsigned long long)((mp_size_t)-1));
    else
        fprintf(out, is_double ? "%.10g" : "%.0f", value);
}

void lmmp_tune_print_param_values(FILE* out, const lmmp_tune_param_value* param) {
    fputs(" default=", out);
    print_param_value_(out, param->is_double, param->default_value);
    fputs(" current=", out);
    print_param_value_(out, param->is_double, param->current_value);
}

static void print_param_(FILE* out, const lmmp_tune_param_value* param, bool verbose) {
    fprintf(out, verbose ? "# parameter %s" : "  %-36s", param->name);
    lmmp_tune_print_param_values(out, param);
    if (param->fixed) fputs(verbose ? " fixed" : " (fixed)", out);
    fputc('\n', out);
}

static void progress_render_(lmmp_tune_progress* progress, const char* detail, bool final) {
    if (!progress->enabled)
        return;
    const unsigned total = progress->total;
    if (total == 0) {
        fprintf(stderr, "progress   %u points", progress->done);
        if (detail != NULL) fprintf(stderr, "  %s", detail);
        fputc('\n', stderr);
        fflush(stderr);
        return;
    }
    const unsigned done = progress->done > total ? total : progress->done;
    const unsigned percent = (unsigned)(100.0 * done / total + 0.5);
    if (progress->tty) {
        const int width = 28;
        const int fill = (int)((double)width * done / total);
        putc('\r', stderr);
        fputs("[", stderr);
        for (int i = 0; i < width; ++i) putc(i < fill ? '#' : '-', stderr);
        fprintf(stderr, "] %3u%% %u/%u", percent, done, total);
        if (detail != NULL) fprintf(stderr, "  %s", detail);
        if (final) fputc('\n', stderr);
        fflush(stderr);
        return;
    }
    /* 非终端输出按 10% 一档，避免重定向到日志时刷屏。 */
    const unsigned decile = percent / 10;
    if (!final && (decile == progress->last_decile || percent >= 100))
        return;
    progress->last_decile = decile;
    fprintf(stderr, "progress %3u%% (%u/%u)", percent, done, total);
    if (detail != NULL) fprintf(stderr, "  %s", detail);
    fputc('\n', stderr);
    fflush(stderr);
}

bool lmmp_tune_run_begin(lmmp_tune_options* options, const lmmp_tune_run_spec* spec, lmmp_tune_progress* progress) {
    memset(progress, 0, sizeof(*progress));
    progress->enabled = !options->no_progress;
    progress->tty = progress->enabled && lmmp_tune_isatty_(2);
    progress->total = spec->total_points;

    printf("== LMMP tune: %s ==\n", spec->program);
    printf("binding      %s\n", spec->binding_mode != NULL ? spec->binding_mode : "runtime-branch");
    if (spec->consumer != NULL) printf("consumer     %s\n", spec->consumer);
    for (unsigned i = 0; i < spec->param_count; ++i) print_param_(stdout, &spec->params[i], false);
    if (spec->candidates != NULL) printf("candidates   %s\n", spec->candidates);
    if (spec->inputs != NULL) printf("inputs       %s\n", spec->inputs);
    if (spec->limitation != NULL) printf("limitation   %s\n", spec->limitation);
    printf("sampling     %u samples, >= %.3g ms, MAD <= %.3g%%, retries <= %u, seed=%llu\n", options->samples,
           options->min_ms, 100.0 * options->mad_limit, options->max_retry, options->seed);
    if (spec->adaptive) {
        printf("grid         %s", options->full_grid ? "full" : "adaptive");
        if (spec->total_points != 0) printf(" (up to %u points)", spec->total_points);
        putchar('\n');
    }
    if (options->verbose_path != NULL) printf("verbose      %s\n", options->verbose_path);
    lmmp_tune_print_env(stdout, "");
    putchar('\n');
    fflush(stdout);

    if (options->verbose_path != NULL) {
        options->verbose = fopen(options->verbose_path, "w");
        if (options->verbose == NULL) {
            fprintf(stderr, "cannot open verbose output '%s'\n", options->verbose_path);
            return false;
        }
        fprintf(options->verbose, "# program=%s\n", spec->program);
        fprintf(options->verbose, "# binding_mode=%s\n",
                spec->binding_mode != NULL ? spec->binding_mode : "runtime-branch");
        for (unsigned i = 0; i < spec->param_count; ++i) {
            print_param_(options->verbose, &spec->params[i], true);
        }
        if (spec->candidates != NULL) fprintf(options->verbose, "# candidates %s\n", spec->candidates);
        if (spec->inputs != NULL) fprintf(options->verbose, "# inputs %s\n", spec->inputs);
        if (spec->limitation != NULL) fprintf(options->verbose, "# limitation %s\n", spec->limitation);
        fprintf(options->verbose, "# sampling samples=%u min_ms=%.6g mad_limit=%.6g max_retry=%u seed=%llu\n",
                options->samples, options->min_ms, options->mad_limit, options->max_retry, options->seed);
        if (spec->adaptive) {
            fprintf(options->verbose, "# grid %s", options->full_grid ? "full" : "adaptive");
            if (spec->total_points != 0) fprintf(options->verbose, " (up to %u points)", spec->total_points);
            fputc('\n', options->verbose);
        }
        lmmp_tune_print_env(options->verbose, "# ");
        fflush(options->verbose);
    }

    lmmp_tune_progress_begin(progress, NULL, spec->adaptive && !options->full_grid ? 0 : spec->total_points);
    return true;
}

void lmmp_tune_run_end(lmmp_tune_options* options, lmmp_tune_progress* progress) {
    lmmp_tune_progress_finish(progress);
    if (options->verbose != NULL) {
        fclose(options->verbose);
        options->verbose = NULL;
    }
}

void lmmp_tune_verbosef(const lmmp_tune_options* options, const char* format, ...) {
    if (options->verbose == NULL)
        return;
    va_list args;
    va_start(args, format);
    vfprintf(options->verbose, format, args);
    va_end(args);
    fflush(options->verbose);
}

void lmmp_tune_progress_begin(lmmp_tune_progress* progress, const char* label, unsigned total) {
    progress->total = total;
    progress->done = 0;
    progress->last_decile = 0;
    progress->start_time = bench_clock();
    progress->last_update = progress->start_time;
    progress->finished = false;
    if (!progress->enabled)
        return;
    if (total == 0) {
        progress_render_(progress, label, false);
    } else if (progress->tty) {
        if (label != NULL)
            fprintf(stderr, "%s\n", label);
        progress_render_(progress, label != NULL ? NULL : "starting", false);
    } else {
        fprintf(stderr, "progress   0%% (0/%u)", total);
        if (label != NULL) fprintf(stderr, "  %s", label);
        fputc('\n', stderr);
        fflush(stderr);
    }
}

void lmmp_tune_progress_step(lmmp_tune_progress* progress, const char* detail_format, ...) {
    if (!progress->enabled || progress->finished)
        return;
    char detail[160];
    detail[0] = '\0';
    if (detail_format != NULL) {
        va_list args;
        va_start(args, detail_format);
        vsnprintf(detail, sizeof(detail), detail_format, args);
        va_end(args);
    }
    ++progress->done;
    const double now = bench_clock();
    const bool final = progress->total != 0 && progress->done >= progress->total;
    const double interval = progress->total == 0 ? 1.0 : 0.10;
    if ((progress->tty || progress->total == 0) && !final && now - progress->last_update < interval)
        return;
    progress->last_update = now;
    progress_render_(progress, detail[0] != '\0' ? detail : NULL, final);
    if (final) progress->finished = true;
}

void lmmp_tune_progress_finish(lmmp_tune_progress* progress) {
    if (!progress->enabled || progress->finished)
        return;
    if (progress->total == 0 || progress->done >= progress->total) {
        progress_render_(progress, "done", true);
    } else {
        progress_render_(progress, "stopped", true);
    }
    progress->finished = true;
}

static lmmp_tune_result_1d compute_result_1d_(const char* name,
                                                     const double* scores,
                                                     const unsigned long* counts,
                                                     int candidate_min,
                                                     int candidate_max,
                                                     int candidate_step,
                                                     int current,
                                                     unsigned stable_points,
                                                     unsigned total_points,
                                                     double scale,
                                                     double tolerance,
                                                     const char* flat_metric) {
    if (candidate_step <= 0) candidate_step = 1;
    lmmp_tune_result_1d result = {.name = name,
                                  .current = (double)current,
                                  .is_double = false,
                                  .stable_points = stable_points,
                                  .total_points = total_points,
                                  .flat_metric = flat_metric};
    int best = candidate_min;
    int last = candidate_min;
    bool found = false;
    for (int candidate = candidate_min; candidate <= candidate_max; candidate += candidate_step) {
        last = candidate;
        if (counts[candidate] == 0) continue;
        if (!found || scores[candidate] / (double)counts[candidate] < scores[best] / (double)counts[best]) {
            best = candidate;
            found = true;
        }
    }
    if (!found) {
        result.available = false;
        result.reason = "no stable measurement points";
        return result;
    }
    result.available = true;
    result.recommended = (double)best;
    const double best_avg = scores[best] / (double)counts[best];
    const double limit = best_avg * scale + tolerance;
    int low = best;
    int high = best;
    while (low - candidate_step >= candidate_min) {
        const int candidate = low - candidate_step;
        if (counts[candidate] == 0 || scores[candidate] / (double)counts[candidate] > limit) break;
        low = candidate;
    }
    while (high + candidate_step <= last) {
        const int candidate = high + candidate_step;
        if (counts[candidate] == 0 || scores[candidate] / (double)counts[candidate] > limit) break;
        high = candidate;
    }
    result.flat_low = (double)low;
    result.flat_high = (double)high;
    result.at_boundary = best == candidate_min || best == last;
    return result;
}

lmmp_tune_result_1d lmmp_tune_compute_result_1d_step(const char* name,
                                                     const double* scores,
                                                     const unsigned long* counts,
                                                     int candidate_min,
                                                     int candidate_max,
                                                     int candidate_step,
                                                     int current,
                                                     unsigned stable_points,
                                                     unsigned total_points) {
    return compute_result_1d_(name, scores, counts, candidate_min, candidate_max, candidate_step, current,
                              stable_points, total_points, 1.01, 0.0, "average time <= best * 1.01");
}

lmmp_tune_result_1d lmmp_tune_compute_result_1d_absolute(const char* name,
                                                       const double* scores,
                                                       const unsigned long* counts,
                                                       int candidate_min,
                                                       int candidate_max,
                                                       int current,
                                                       unsigned stable_points,
                                                       unsigned total_points,
                                                       double tolerance,
                                                       const char* flat_metric) {
    return compute_result_1d_(name, scores, counts, candidate_min, candidate_max, 1, current,
                              stable_points, total_points, 1.0, tolerance, flat_metric);
}

lmmp_tune_result_1d lmmp_tune_compute_result_1d(const char* name,
                                                const double* scores,
                                                const unsigned long* counts,
                                                int candidate_min,
                                                int candidate_max,
                                                int current,
                                                unsigned stable_points,
                                                unsigned total_points) {
    return lmmp_tune_compute_result_1d_step(name, scores, counts, candidate_min, candidate_max, 1, current,
                                            stable_points, total_points);
}

static double pair_score_(const double* scores, const unsigned long* counts, unsigned y_count, unsigned x, unsigned y) {
    return scores[x * y_count + y] / (double)counts[x * y_count + y];
}

static bool pair_has_point_(const unsigned long* counts, unsigned y_count, unsigned x, unsigned y) {
    return counts[x * y_count + y] != 0;
}

lmmp_tune_result_pair lmmp_tune_compute_result_pair(const char* name_x,
                                                    const char* name_y,
                                                    const double* scores,
                                                    const unsigned long* counts,
                                                    const double* candidates_x,
                                                    unsigned x_count,
                                                    const double* candidates_y,
                                                    unsigned y_count,
                                                    double current_x,
                                                    double current_y,
                                                    bool x_is_double,
                                                    bool y_is_double,
                                                    unsigned stable_points,
                                                    unsigned total_points) {
    lmmp_tune_result_pair result = {.name_x = name_x,
                                    .name_y = name_y,
                                    .current_x = current_x,
                                    .current_y = current_y,
                                    .x_is_double = x_is_double,
                                    .y_is_double = y_is_double,
                                    .stable_points = stable_points,
                                    .total_points = total_points,
                                    .flat_metric = "average loss <= best + 1.00 pp"};
    bool found = false;
    unsigned best_x = 0, best_y = 0;
    for (unsigned x = 0; x < x_count; ++x) {
        for (unsigned y = 0; y < y_count; ++y) {
            if (!pair_has_point_(counts, y_count, x, y))
                continue;
            if (!found || pair_score_(scores, counts, y_count, x, y) <
                               pair_score_(scores, counts, y_count, best_x, best_y)) {
                best_x = x;
                best_y = y;
                found = true;
            }
        }
    }
    if (!found) {
        result.available = false;
        result.reason = "no stable measurement points";
        return result;
    }
    result.available = true;
    result.recommended_x = candidates_x[best_x];
    result.recommended_y = candidates_y[best_y];
    result.flat_x_low = result.recommended_x;
    result.flat_x_high = result.recommended_x;
    result.flat_y_low = result.recommended_y;
    result.flat_y_high = result.recommended_y;
    const double limit = pair_score_(scores, counts, y_count, best_x, best_y) + 0.01;
    while ((int)best_x > 0 && pair_has_point_(counts, y_count, best_x - 1, best_y) &&
           pair_score_(scores, counts, y_count, best_x - 1, best_y) <= limit) {
        result.flat_x_low = candidates_x[--best_x];
    }
    best_x = 0;
    while (best_x < x_count && candidates_x[best_x] != result.recommended_x) ++best_x;
    while (best_x + 1 < x_count && pair_has_point_(counts, y_count, best_x + 1, best_y) &&
           pair_score_(scores, counts, y_count, best_x + 1, best_y) <= limit) {
        result.flat_x_high = candidates_x[++best_x];
    }
    unsigned sliced_x = 0;
    while (sliced_x < x_count && candidates_x[sliced_x] != result.recommended_x) ++sliced_x;
    unsigned sliced_y = 0;
    while (sliced_y < y_count && candidates_y[sliced_y] != result.recommended_y) ++sliced_y;
    while ((int)sliced_y > 0 && pair_has_point_(counts, y_count, sliced_x, sliced_y - 1) &&
           pair_score_(scores, counts, y_count, sliced_x, sliced_y - 1) <= limit) {
        result.flat_y_low = candidates_y[--sliced_y];
    }
    sliced_y = 0;
    while (sliced_y < y_count && candidates_y[sliced_y] != result.recommended_y) ++sliced_y;
    while (sliced_y + 1 < y_count && pair_has_point_(counts, y_count, sliced_x, sliced_y + 1) &&
           pair_score_(scores, counts, y_count, sliced_x, sliced_y + 1) <= limit) {
        result.flat_y_high = candidates_y[++sliced_y];
    }
    result.at_x_boundary = result.recommended_x == candidates_x[0] || result.recommended_x == candidates_x[x_count - 1];
    result.at_y_boundary = result.recommended_y == candidates_y[0] || result.recommended_y == candidates_y[y_count - 1];
    return result;
}

static void print_1d_quality_(const lmmp_tune_result_1d* result) {
    printf("quality      %u/%u stable", result->stable_points, result->total_points);
    if (result->quality_scope != NULL) printf(" (%s)", result->quality_scope);
    putchar('\n');
    if (result->quality_detail != NULL) puts(result->quality_detail);
    if (result->grid_points != 0)
        printf("coverage     %u/%u grid points measured\n", result->total_points, result->grid_points);
}

void lmmp_tune_print_result_1d(const lmmp_tune_result_1d* result) {
    printf("%s\nRESULT\n", separator);
    if (!result->available) {
        printf("no recommendation\nreason       %s\n", result->reason != NULL ? result->reason : "unavailable");
        print_1d_quality_(result);
        return;
    }
    printf("recommended  ");
    print_value_(result->is_double, result->recommended);
    putchar('\n');
    printf("flat range   ");
    print_value_(result->is_double, result->flat_low);
    printf("..");
    print_value_(result->is_double, result->flat_high);
    printf(" (%s)\n", result->flat_metric != NULL ? result->flat_metric : "flat band");
    printf("current      ");
    print_value_(result->is_double, result->current);
    putchar('\n');
    print_1d_quality_(result);
    if (result->at_boundary)
        printf("warning      recommended value is at a candidate-grid edge; verify the supported range\n");
    printf("recommended %s = ", result->name);
    print_value_(result->is_double, result->recommended);
    putchar('\n');
}

void lmmp_tune_report_scores(const lmmp_tune_options* options, const char* name,
                            const double* scores, const unsigned long* counts, int min, int max,
                            int step, int current, unsigned stable, unsigned total,
                            const char* quality_scope, const char* quality_detail) {
    if (step <= 0) step = 1;
    if (options->verbose != NULL)
        for (int candidate = min; candidate <= max; candidate += step)
            if (counts[candidate] != 0)
                lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                                   scores[candidate] / (double)counts[candidate], counts[candidate]);
    lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(name, scores, counts, min, max, step, current,
                                                              stable, total);
    if (stable == 0) {
        result.available = false;
        result.reason = "no stable measurement points";
    }
    result.quality_scope = quality_scope;
    result.quality_detail = quality_detail;
    lmmp_tune_print_result_1d(&result);
}

void lmmp_tune_format_int_axis(char* line, size_t size, const lmmp_tune_result_1d* axis,
                              const char* fixed_name, mp_size_t fixed_value) {
    if (!axis->available) {
        snprintf(line, size, "%s unavailable at %s=%llu (%u/%u stable)", axis->name, fixed_name,
                 (unsigned long long)fixed_value, axis->stable_points, axis->total_points);
        return;
    }
    snprintf(line, size, "recommended %s = %.0f at %s=%llu (current %.0f, flat %.0f..%.0f, %u/%u stable%s)",
             axis->name, axis->recommended, fixed_name, (unsigned long long)fixed_value,
             axis->current, axis->flat_low, axis->flat_high, axis->stable_points, axis->total_points,
             axis->at_boundary ? ", grid edge" : "");
}

void lmmp_tune_print_result_pair(const lmmp_tune_result_pair* result) {
    printf("%s\nRESULT\n", separator);
    if (!result->available) {
        printf("no recommendation\nreason       %s\n", result->reason != NULL ? result->reason : "unavailable");
        printf("quality      %u/%u stable\n", result->stable_points, result->total_points);
        if (result->grid_points != 0)
            printf("coverage     %u/%u grid points measured\n", result->total_points, result->grid_points);
        return;
    }
    printf("recommended  (");
    print_value_(result->x_is_double, result->recommended_x);
    printf(", ");
    print_value_(result->y_is_double, result->recommended_y);
    printf(")\nflat x range ");
    print_value_(result->x_is_double, result->flat_x_low);
    printf("..");
    print_value_(result->x_is_double, result->flat_x_high);
    printf(" at %s=", result->name_y);
    print_value_(result->y_is_double, result->recommended_y);
    printf("\nflat y range ");
    print_value_(result->y_is_double, result->flat_y_low);
    printf("..");
    print_value_(result->y_is_double, result->flat_y_high);
    printf(" at %s=", result->name_x);
    print_value_(result->x_is_double, result->recommended_x);
    printf("\nmetric       %s\n", result->flat_metric != NULL ? result->flat_metric : "flat band");
    printf("current      (");
    print_value_(result->x_is_double, result->current_x);
    printf(", ");
    print_value_(result->y_is_double, result->current_y);
    printf(")\nquality      %u/%u stable\n", result->stable_points, result->total_points);
    if (result->grid_points != 0)
        printf("coverage     %u/%u grid points measured\n", result->total_points, result->grid_points);
    if (result->at_x_boundary || result->at_y_boundary)
        printf("warning      recommended value is at a candidate-grid edge; verify the supported range\n");
    printf("recommended joint (%s,%s) = (", result->name_x, result->name_y);
    print_value_(result->x_is_double, result->recommended_x);
    printf(", ");
    print_value_(result->y_is_double, result->recommended_y);
    printf(")\n");
}

void lmmp_tune_print_result_text(const lmmp_tune_result_text* result) {
    printf("%s\nRESULT\n", separator);
    if (!result->available)
        printf("no recommendation\nreason       %s\n", result->reason != NULL ? result->reason : "unavailable");
    for (unsigned i = 0; i < result->detail_count; ++i) printf("%s\n", result->details[i]);
    if (result->total_points != 0) {
        printf("quality      %u/%u stable", result->stable_points, result->total_points);
        if (result->quality_scope != NULL) printf(" (%s)", result->quality_scope);
        putchar('\n');
    }
    if (result->grid_points != 0)
        printf("coverage     %u/%u grid points measured\n", result->total_points, result->grid_points);
    if (result->available && result->canonical != NULL) printf("%s\n", result->canonical);
}

void lmmp_tune_print_unavailable(const char* reason, unsigned stable_points, unsigned total_points) {
    const lmmp_tune_result_text result = {
        .reason = reason, .stable_points = stable_points, .total_points = total_points,
    };
    lmmp_tune_print_result_text(&result);
}

double lmmp_tune_aa_deviation(const double* ratios, unsigned count) {
    double sum = 0.0;
    unsigned stable = 0;
    for (unsigned i = 0; i < count; ++i) {
        if (!isfinite(ratios[i])) continue;
        sum += fabs(ratios[i] - 1.0);
        ++stable;
    }
    return stable != 0 ? sum / stable : 0.0;
}

void lmmp_tune_progress_sync_total(lmmp_tune_progress* progress) {
    if (progress->done != 0) progress->total = progress->done;
}
