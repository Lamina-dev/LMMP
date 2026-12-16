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

#ifndef __LMMP_MOD_1_H__
#define __LMMP_MOD_1_H__

#include "lmmp/lmmpn.h"

/**
 * 统一预计算表 cps[] 布局（p 路版本）：
 *   cps[0] = lmmp_inv_1_(x << k)
 *   cps[1] = k = lmmp_leading_zeros_(x)
 *   cps[2] = B^1 mod x
 *   cps[3] = B^2 mod x
 *   ...
 *   cps[p + 1] = B^p mod x
 */
#define LMMP_MOD_1_1P_CPS_SIZE 4
#define LMMP_MOD_1S_2P_CPS_SIZE 5
#define LMMP_MOD_1S_4P_CPS_SIZE 7
#define LMMP_MOD_1_4P_CPS_SIZE 8
#define LMMP_MOD_1S_8P_CPS_SIZE 11

/**
 * @brief 预计算单路 B^2 步进取模表（cps[0..3]）
 */
void lmmp_mod_1_1p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算 2 路取模表（cps[0..4]，要求 x < B/2）
 */
void lmmp_mod_1s_2p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算 4 路取模表（cps[0..6]，要求 x <= LIMB_MAX/4）
 */
void lmmp_mod_1s_4p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算全范围 4 路取模表（cps[0..7]，支持任意 1 <= x < B）
 */
void lmmp_mod_1_4p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算 8 路取模表（cps[0..10]，要求 x <= LIMB_MAX/8）
 */
void lmmp_mod_1s_8p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 单路预备 B^2 步进单 limb 取余 [numa,na] mod x
 * @warning na >= 2, x > 0, cps 由 lmmp_mod_1_1p_cps_ 初始化
 */
mp_limb_t lmmp_mod_1_1p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 2 路并行单 limb 取余 [numa,na] mod x
 * @warning na >= 1, 0 < x <= LIMB_MAX/2, cps 由 lmmp_mod_1s_2p_cps_ 初始化
 */
mp_limb_t lmmp_mod_1s_2p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 4 路并行单 limb 取余 [numa,na] mod x
 * @warning na >= 1, 0 < x <= LIMB_MAX/4, cps 由 lmmp_mod_1s_4p_cps_ 初始化
 */
mp_limb_t lmmp_mod_1s_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 全范围 4 路并行单 limb 取余 [numa,na] mod x（支持 MSB(x)=1 的全 64 位除数）
 * @warning na >= 1, x > 0, cps 由 lmmp_mod_1_4p_cps_ 初始化
 */
mp_limb_t lmmp_mod_1_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 8 路并行单 limb 取余 [numa,na] mod x
 * @warning na >= 1, 0 < x <= LIMB_MAX/8, cps 由 lmmp_mod_1s_8p_cps_ 初始化
 */
mp_limb_t lmmp_mod_1s_8p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

#if 0
// 占位：待 trialdiv 接入时恢复
/**
 * @brief 基于已预计算 cps（至少包含 B^1..B^5 与 dinv=cps[7]）的块除数快速取余入口（供 trialdiv 等复用缓存场景使用）
 * @warning na > 0, x > 0（当走 8-chunk 时须 x 为奇数）, cps[0..6] 为 B^1..B^5 预计算，cps[7] 为 x^-1 mod B
 */
mp_limb_t lmmp_mod_1_pre_4p_blk_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);
#endif

#endif /* __LMMP_MOD_1_H__ */
