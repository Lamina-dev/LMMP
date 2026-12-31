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

#ifndef __LMMP_NUMTH_PERFPOW_INTERNAL_H__
#define __LMMP_NUMTH_PERFPOW_INTERNAL_H__

#include "impl/lmmp_macro.h"
#include "lmmp/numth.h"
#include "numth/trialdiv_internal.h"

static inline mp_limb_t perfpow_pow_u64(mp_limb_t base, mp_limb_t exp) {
    mp_limb_t res = 1;
    mp_limb_t b = base;
    while (exp > 0) {
        if (exp & 1)
            res *= b;
        exp >>= 1;
        if (exp != 0)
            b *= b;
    }
    return res;
}

static inline mp_size_t perfpow_trim(mp_srcptr p, mp_size_t n) {
    while (n > 0 && p[n - 1] == 0)
        --n;
    return n;
}

/*
    原数等于已剥离的各素数幂之积乘以 [cur,cn]^k。
    g == 0 表示幂次无限制，否则下一次提取的指数必须整除 g。
*/
typedef struct {
    mp_ptr cur;
    mp_size_t cn;
    mp_limb_t k;
    mp_limb_t g;
} perfpow_state;

#define PERFPOW_HARVEST_MAX_BLKS 32

/* 仅当 count > 0 时，前 count 个块的余数才对应当前 [cur,cn]。 */
typedef struct {
    const trialdiv_blk* blks;
    mp_limb_t rem[PERFPOW_HARVEST_MAX_BLKS];
    mp_qlimb_t count;
    mp_limb_t last_p;
} perfpow_residues;

/**
 * @brief 求单个 64 位无符号整数的最大完美幂次（内部接口）
 * @param root 底数输出指针（可为 NULL；仅当返回值 > 1 时写入）
 * @param x 输入整数
 * @warning x>1
 * @return 若 x = root^k（k >= 2 最大），返回 k；否则返回 1 且不修改 *root
 */
LMMP_IMPL mp_limb_t lmmp_perfpow_root_ulong_(mp_limb_t* root, mp_limb_t x);

/**
 * @brief 求 2 limb 整数 lo + hi*B 的最大完美幂次（内部接口）
 * @param root 底数输出指针（可为 NULL；k >= 2 时底数必 < B，仅当返回值 > 1 时写入）
 * @param lo 低位 limb
 * @param hi 高位 limb
 * @warning hi>0
 * @return 若 [lo|hi] = root^k（k >= 2 最大），返回 k；否则返回 1 且不修改 *root
 */
LMMP_IMPL mp_limb_t lmmp_perfpow_root_2_(mp_limb_t* root, mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 逐个检验奇素数指数，命中后更新余因子和已提取的幂次。
 * @param s 当前状态，要求 cn >= 3，cur 为奇数，g 为 0 或大于 1 的奇数
 * @param root 根缓冲区，容量至少 (cn+1)/2 limb，传 NULL 时只判定并在命中后立即返回
 * @param residues 试除时保存的块余数
 * @param bound 已排除的素因子上界
 */
LMMP_IMPL void lmmp_perfpow_odd_(perfpow_state* s, mp_ptr root, const perfpow_residues* residues, mp_limb_t bound);

#endif /* __LMMP_NUMTH_PERFPOW_INTERNAL_H__ */
