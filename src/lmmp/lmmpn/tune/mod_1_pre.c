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

#include "mod_1_scan.h"
#include "tune/runner.h"


/*
Tune target: MOD_1_PRE_4P_THRESHOLD, MOD_1_PRE_SMALL_CHUNK_THRESHOLD,
             MOD_1_PRE_MID_CHUNK_THRESHOLD, MOD_1_PRE_CHUNK_THRESHOLD.
Dispatch: 已建表的奇除数按范围分别走四路、两路、单路，三档共用短输入阈值。
Forced paths: 依次将各切换点设为 2 或 4097，强制入口选择指定路径。
Equivalence: 使用同一份预计算表，不计建表开销。
Scoring: 各长度等权，最小化相对逐点最快路径的平均额外耗时。
Oracle: 用非空商缓冲区调用 lmmp_div_1_ 并检查 q*x+r 等于原数且 r < x。
*/

static int run_tuning(lmmp_tune_options* opts, lmmp_tune_progress* progress, void* opaque) {
    (void)opaque;
    const mod_band bands[BANDS] = {
        {"small", 0x173d59deed7e07ull, 3,
         {&lmmp_tune_MOD_1_PRE_4P_THRESHOLD, &lmmp_tune_MOD_1_PRE_SMALL_CHUNK_THRESHOLD}},
        {"mid", 0x5555555555555555ull, 3,
         {&lmmp_tune_MOD_1_PRE_4P_THRESHOLD, &lmmp_tune_MOD_1_PRE_MID_CHUNK_THRESHOLD}},
        {"large", 0x9e3779b97f4a7c15ull, 3,
         {&lmmp_tune_MOD_1_PRE_4P_THRESHOLD, &lmmp_tune_MOD_1_PRE_CHUNK_THRESHOLD}},
    };
    mod_choice chosen[BANDS];
    return scan_mod_1(bands, true, opts, progress, chosen);
}

int main(int argc, char** argv) {
    const lmmp_tune_param_value parameters[] = {
        {"MOD_1_PRE_4P_THRESHOLD", MOD_1_PRE_4P_THRESHOLD, MOD_1_PRE_4P_THRESHOLD, false, false},
        {"MOD_1_PRE_SMALL_CHUNK_THRESHOLD", (double)MOD_1_PRE_SMALL_CHUNK_THRESHOLD, (double)MOD_1_PRE_SMALL_CHUNK_THRESHOLD, false, false},
        {"MOD_1_PRE_MID_CHUNK_THRESHOLD", MOD_1_PRE_MID_CHUNK_THRESHOLD, MOD_1_PRE_MID_CHUNK_THRESHOLD, false, false},
        {"MOD_1_PRE_CHUNK_THRESHOLD", MOD_1_PRE_CHUNK_THRESHOLD, MOD_1_PRE_CHUNK_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mod_1_pre",
        .consumer = "lmmp_mod_1_pre_4p_blk_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "ordered grid cuts from 2 to 4096, 4097 skips the final path",
        .inputs = "three cached odd divisors; n=2..4096",
        .total_points = MOD_POINTS * BANDS,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning, .configure_options = configure_options};
    return lmmp_tune_main(argc, argv, &app, NULL);
}
