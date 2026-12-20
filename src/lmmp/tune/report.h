/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation, either version 3 of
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

#ifndef LMMP_TUNE_REPORT_H
#define LMMP_TUNE_REPORT_H

#include <stdbool.h>
#include <stdio.h>

#include "tune/common.h"

/** @brief 一个会被 tune 程序报告的阈值及其默认值、现值。 */
typedef struct {
    const char* name;
    double default_value;
    double current_value;
    bool is_double;
    bool fixed;
} lmmp_tune_param_value;

/**
 * @brief 输出阈值的默认值与现值，保留 MP_SIZE_MAX 的精确十进制表示
 */
void lmmp_tune_print_param_values(FILE* out, const lmmp_tune_param_value* param);

/** @brief 一次 tune 运行的固定元数据；运行头、进度和最终结果共用。 */
typedef struct {
    const char* program;
    const char* binding_mode;
    const char* consumer;
    const lmmp_tune_param_value* params;
    unsigned param_count;
    const char* candidates;
    const char* inputs;
    unsigned total_points;
    const char* limitation;
    bool adaptive;
} lmmp_tune_run_spec;

/** @brief 终端进度状态；由公共层维护，程序只需在完成一个测量点时前进一步。 */
typedef struct {
    bool enabled;
    bool tty;
    bool finished;
    unsigned total;
    unsigned done;
    unsigned last_decile;
    double start_time;
    double last_update;
} lmmp_tune_progress;

/** @brief 一维阈值的最终推荐结果。所有字段由调用方填写，公共层只负责打印。 */
typedef struct {
    const char* name;
    double recommended;
    double current;
    double flat_low;
    double flat_high;
    bool is_double;
    const char* flat_metric;
    unsigned stable_points;
    unsigned total_points;
    bool at_boundary;
    bool available;
    const char* reason;
    unsigned grid_points;
    const char* quality_scope;
    const char* quality_detail;
} lmmp_tune_result_1d;

/** @brief 二维阈值的最终推荐结果；两个轴各自给出过最优点的平坦区间。 */
typedef struct {
    const char* name_x;
    const char* name_y;
    double recommended_x;
    double recommended_y;
    double current_x;
    double current_y;
    double flat_x_low;
    double flat_x_high;
    double flat_y_low;
    double flat_y_high;
    bool x_is_double;
    bool y_is_double;
    const char* flat_metric;
    unsigned stable_points;
    unsigned total_points;
    bool at_x_boundary;
    bool at_y_boundary;
    bool available;
    const char* reason;
    unsigned grid_points;
} lmmp_tune_result_pair;

/** @brief 多维、多组或多阶段 tune 的文本结果；用于无法归约成一维/二维结果的情况。 */
typedef struct {
    const char* const* details;
    unsigned detail_count;
    const char* canonical;
    bool available;
    const char* reason;
    unsigned stable_points;
    unsigned total_points;
    const char* quality_scope;
    unsigned grid_points;
} lmmp_tune_result_text;

/** @brief 打印运行头，打开 --verbose 指定的文件并启动进度。返回 false 表示文件打不开。 */
bool lmmp_tune_run_begin(lmmp_tune_options* options, const lmmp_tune_run_spec* spec, lmmp_tune_progress* progress);

/** @brief 结束一次运行：结束进度并关闭 --verbose 文件。可安全重复调用。 */
void lmmp_tune_run_end(lmmp_tune_options* options, lmmp_tune_progress* progress);

/** @brief 写一条 --verbose 明细；未指定 verbose 文件时什么都不做。 */
void lmmp_tune_verbosef(const lmmp_tune_options* options, const char* format, ...);

/** @brief 重新开始一个进度阶段。total 为 0 时只显示已完成的点数。 */
void lmmp_tune_progress_begin(lmmp_tune_progress* progress, const char* label, unsigned total);

/** @brief 完成一个测量点并刷新进度；detail 可为 NULL。 */
void lmmp_tune_progress_step(lmmp_tune_progress* progress, const char* detail_format, ...);

/** @brief 结束当前进度阶段；重复调用无副作用。 */
void lmmp_tune_progress_finish(lmmp_tune_progress* progress);

/** @brief 把已完成点数设为进度总数；用于循环含跳点时先同步再结束。 */
void lmmp_tune_progress_sync_total(lmmp_tune_progress* progress);

/** @brief 从累计评分计算稀疏步长的一维推荐值和平坦带；不打印任何内容。 */
lmmp_tune_result_1d lmmp_tune_compute_result_1d_step(const char* name,
                                                     const double* scores,
                                                     const unsigned long* counts,
                                                     int candidate_min,
                                                     int candidate_max,
                                                     int candidate_step,
                                                     int current,
                                                     unsigned stable_points,
                                                     unsigned total_points);

/** @brief 从累计评分计算一维推荐值和平坦带；不打印任何内容。 */
lmmp_tune_result_1d lmmp_tune_compute_result_1d(const char* name,
                                                const double* scores,
                                                const unsigned long* counts,
                                                int candidate_min,
                                                int candidate_max,
                                                int current,
                                                unsigned stable_points,
                                                unsigned total_points);

/** @brief 从累计评分计算一维推荐值，平坦区间采用与平均评分同单位的绝对容差。 */
lmmp_tune_result_1d lmmp_tune_compute_result_1d_absolute(const char* name,
                                                       const double* scores,
                                                       const unsigned long* counts,
                                                       int candidate_min,
                                                       int candidate_max,
                                                       int current,
                                                       unsigned stable_points,
                                                       unsigned total_points,
                                                       double tolerance,
                                                       const char* flat_metric);

/** @brief 从二维累计评分计算联合推荐值和两条轴切片；不打印任何内容。 */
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
                                                    unsigned total_points);

/** @brief 打印一维最终结果；固定推荐行始终写 stdout。 */
void lmmp_tune_print_result_1d(const lmmp_tune_result_1d* result);

/** @brief 把候选耗时记入诊断日志，并在 stdout 报告一维推荐结果。 */
void lmmp_tune_report_scores(const lmmp_tune_options* options, const char* name,
                            const double* scores, const unsigned long* counts, int min, int max,
                            int step, int current, unsigned stable, unsigned total,
                            const char* quality_scope, const char* quality_detail);

/** @brief 格式化整数阈值的单轴结果，注明另一阈值的固定值。 */
void lmmp_tune_format_int_axis(char* line, size_t size, const lmmp_tune_result_1d* axis,
                              const char* fixed_name, mp_size_t fixed_value);

/** @brief 打印二维最终结果；固定推荐行始终写 stdout。 */
void lmmp_tune_print_result_pair(const lmmp_tune_result_pair* result);

/** @brief 打印文本结果；canonical 可为空，非空时作为最后一行。 */
void lmmp_tune_print_result_text(const lmmp_tune_result_text* result);

/** @brief 报告未取得推荐值的原因和实际测量点数。 */
void lmmp_tune_print_unavailable(const char* reason, unsigned stable_points, unsigned total_points);

/** @brief 对同一路径配对的稳定比值取离 1 的平均绝对差。无稳定读数时返回 0。 */
double lmmp_tune_aa_deviation(const double* ratios, unsigned count);

#endif
