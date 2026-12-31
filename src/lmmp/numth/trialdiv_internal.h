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

#ifndef __LMMP_NUMTH_TRIALDIV_INTERNAL_H__
#define __LMMP_NUMTH_TRIALDIV_INTERNAL_H__

#include "impl/lmmp_macro.h"
#include "impl/mod_1.h"
#include "impl/trialdiv.h"


/* 进程共享：块内全部字段在建块时一次算齐，已开放的块永不改写。 */
typedef struct trialdiv_blk {
    mp_limb_t t;                            // 素数块积，也即除数
    mp_limb_t cps[LMMP_MOD_1S_4P_CPS_SIZE]; // inv, k, B^1..B^5 mod t
    mp_limb_t dinv;                         // t*dinv==1 mod B
    mp_qlimb_t p0;                          // 块首素数在 prime_short_table 的下标
    mp_qlimb_t pn;                          // 块内素数个数
} trialdiv_blk;

/**
 * @brief 确保试除块表与 64 位 GM 表至少覆盖 <= N 所在完整块，返回可用块数
 * @param cnt 目标素数计数（含素数 2，即 lmmp_prime_cnt16_(N)）
 * @param blks_out 输出只读块表首地址
 * @param gm_out 输出只读 64 位 GM 表首地址
 * @warning cnt > 1, cnt <= PRIME_SHORT_TABLE_SIZE, blks_out != NULL, gm_out != NULL
 * @return 覆盖 [1, cnt) 所需的前缀块数 un（un >= 1）
 */
LMMP_IMPL mp_qlimb_t lmmp_trialdiv_prepare_blocks_(
    mp_qlimb_t cnt, const trialdiv_blk** blks_out, const trialdiv_gm64** gm_out
);

#endif /* __LMMP_NUMTH_TRIALDIV_INTERNAL_H__ */
