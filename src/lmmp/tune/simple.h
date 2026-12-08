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

#ifndef LMMP_TUNE_SIMPLE_H
#define LMMP_TUNE_SIMPLE_H

#include "tune/common.h"
#include "tune/report.h"

/** @brief 一维阈值只门控根层、无需 deployed 扫描时的公共测量循环参数。 */
typedef struct {
    const char* parameter;
    mp_size_t min_n, max_n, step_n;
    int candidate_min, candidate_max, candidate_step, current;
    int (*measure_point)(void* context, const lmmp_tune_options* options, mp_size_t n, double* low_us,
                         double* high_us, bool* stable);
} lmmp_tune_simple_1d;

/**
 * @brief 测量网格两端和等距粗测点，并递归加密尚无法判断的区间。
 *
 * measure 记录一个网格点。settled 仅在三个点均已测量后调用；返回 true 允许省略区间内的其余点。
 */
int lmmp_tune_sample_grid(unsigned count, bool full_grid, void* context,
                          int (*measure)(void* context, unsigned index),
                          bool (*settled)(const void* context, unsigned left, unsigned mid, unsigned right));

enum { LMMP_TUNE_LADDER_RUNGS = 3 };

typedef struct {
    double us[LMMP_TUNE_LADDER_RUNGS];
    bool measured, stable;
} lmmp_tune_ladder_point;

typedef struct {
    const char* name;
    int min, max, step;
    mp_size_t current;
} lmmp_tune_ladder_axis;

typedef struct {
    const mp_size_t* sizes;
    unsigned size_count, shape_count;
    lmmp_tune_ladder_axis modm, cache;
    bool cache_first;
    int (*measure)(void* context, const lmmp_tune_options* options, mp_size_t size, unsigned shape,
                   lmmp_tune_ladder_point* point);
} lmmp_tune_ladder_spec;

/** @brief 对两阈值三档分派的每种形状独立判断是否要加密，再联合计分。 */
int lmmp_tune_run_ladder(const lmmp_tune_ladder_spec* spec, const lmmp_tune_options* options,
                         lmmp_tune_progress* progress, void* context);

/** @brief 自适应测量一维网格，按原等距网格计分并报告实际测量点数。 */
int lmmp_tune_run_simple_1d(const lmmp_tune_simple_1d* spec,
                            lmmp_tune_options* options,
                            lmmp_tune_progress* progress,
                            void* context,
                            double* scores,
                            unsigned long* counts);

#endif
