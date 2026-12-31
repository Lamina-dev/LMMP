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
Tune target: MOD_1S_4P_THRESHOLD, MOD_1_SMALL_CHUNK_THRESHOLD,
             MOD_1S_2P_THRESHOLD, MOD_1_MID_4P_THRESHOLD,
             MOD_1_MID_CHUNK_THRESHOLD, MOD_1_1P_THRESHOLD,
             MOD_1_4P_THRESHOLD, MOD_1_CHUNK_THRESHOLD.
Dispatch: 按除数范围选择单路、两路或四路。中间与最高两档均比较全范围四路。
Forced paths: 依次将各切换点设为 2 或 4097，强制入口选择指定路径。
Equivalence: 每次调用均计入建表开销，奇偶除数等权。
Scoring: 各长度等权，最小化相对逐点最快路径的平均额外耗时。
Oracle: 用非空商缓冲区调用 lmmp_div_1_ 并检查 q*x+r 等于原数且 r < x。
*/

static int run_tuning(lmmp_tune_options* opts, lmmp_tune_progress* progress, void* opaque) {
    (void)opaque;
    const mod_band bands[BANDS] = {
        {"small", 0x173d59deed7e07ull, 3,
         {&lmmp_tune_MOD_1S_4P_THRESHOLD, &lmmp_tune_MOD_1_SMALL_CHUNK_THRESHOLD}},
        {"mid", 0x5555555555555555ull, 4,
         {&lmmp_tune_MOD_1S_2P_THRESHOLD, &lmmp_tune_MOD_1_MID_4P_THRESHOLD, &lmmp_tune_MOD_1_MID_CHUNK_THRESHOLD}},
        {"large", 0x9e3779b97f4a7c15ull, 4,
         {&lmmp_tune_MOD_1_1P_THRESHOLD, &lmmp_tune_MOD_1_4P_THRESHOLD, &lmmp_tune_MOD_1_CHUNK_THRESHOLD}},
    };
    mod_choice chosen[BANDS];
    return scan_mod_1(bands, false, opts, progress, chosen);
}

int main(int argc, char** argv) {
    const lmmp_tune_param_value parameters[] = {
        {"MOD_1S_4P_THRESHOLD", MOD_1S_4P_THRESHOLD, MOD_1S_4P_THRESHOLD, false, false},
        {"MOD_1_SMALL_CHUNK_THRESHOLD", (double)MOD_1_SMALL_CHUNK_THRESHOLD, (double)MOD_1_SMALL_CHUNK_THRESHOLD, false, false},
        {"MOD_1S_2P_THRESHOLD", MOD_1S_2P_THRESHOLD, MOD_1S_2P_THRESHOLD, false, false},
        {"MOD_1_MID_4P_THRESHOLD", MOD_1_MID_4P_THRESHOLD, MOD_1_MID_4P_THRESHOLD, false, false},
        {"MOD_1_MID_CHUNK_THRESHOLD", MOD_1_MID_CHUNK_THRESHOLD, MOD_1_MID_CHUNK_THRESHOLD, false, false},
        {"MOD_1_1P_THRESHOLD", MOD_1_1P_THRESHOLD, MOD_1_1P_THRESHOLD, false, false},
        {"MOD_1_4P_THRESHOLD", MOD_1_4P_THRESHOLD, MOD_1_4P_THRESHOLD, false, false},
        {"MOD_1_CHUNK_THRESHOLD", MOD_1_CHUNK_THRESHOLD, MOD_1_CHUNK_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mod_1",
        .consumer = "lmmp_mod_1_",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "ordered grid cuts from 2 to 4096, 4097 skips the final path",
        .inputs = "three divisor ranges, odd and even; n=2..4096",
        .total_points = MOD_POINTS * BANDS * 2,
    };
    const lmmp_tune_app app = {.spec = &spec, .run = run_tuning, .configure_options = configure_options};
    return lmmp_tune_main(argc, argv, &app, NULL);
}
