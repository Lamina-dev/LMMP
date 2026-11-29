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
    unsigned long point_count;
    int (*measure_point)(void* context, const lmmp_tune_options* options, mp_size_t n, double* low_us,
                         double* high_us, bool* stable);
} lmmp_tune_simple_1d;

/** @brief 跑完整一维网格、剔除不稳定点、计分并输出最终推荐结果。 */
int lmmp_tune_run_simple_1d(const lmmp_tune_simple_1d* spec,
                            lmmp_tune_options* options,
                            lmmp_tune_progress* progress,
                            void* context,
                            double* scores,
                            unsigned long* counts);

#endif
