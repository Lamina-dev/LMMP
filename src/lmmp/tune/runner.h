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

#ifndef LMMP_TUNE_RUNNER_H
#define LMMP_TUNE_RUNNER_H

#include "tune/common.h"
#include "tune/report.h"

/** @brief tune 程序的固定动作和生命周期回调。所有回调均可为 NULL。 */
typedef struct {
    const lmmp_tune_run_spec* spec;
    const char* const* extra_help;
    unsigned extra_help_count;
    const char* const* extra_info;
    unsigned extra_info_count;
    /** @brief 在公共默认值之后、命令行解析之前调整默认选项。 */
    void (*configure_options)(lmmp_tune_options* options, void* context);
    /** @brief 程序私有命令行选项；交给 lmmp_tune_parse_ex。 */
    lmmp_tune_option_fn option_fn;
    void* option_context;
    /** @brief 在解析选项后、输出元数据前计算有效值和网格规模。 */
    void (*prepare_metadata)(void* context);
    /** @brief 仅 run 动作调用；分配缓冲、保存阈值和准备候选表。 */
    int (*prepare)(void* context);
    /** @brief 执行测量并输出最终结果。 */
    int (*run)(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context);
    /** @brief 释放 prepare 申请的资源并恢复阈值；必须能处理部分初始化的状态。 */
    void (*cleanup)(void* context);
} lmmp_tune_app;

/** @brief 统一处理 --help/--info/--current、参数解析、global init 和 run 生命周期。 */
int lmmp_tune_main(int argc, char** argv, const lmmp_tune_app* app, void* context);

#endif
