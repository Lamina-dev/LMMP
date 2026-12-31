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

#include "impl/lmmp_macro.h"
#include "lmmp/lmmpn.h"

/**
 * 统一预计算表 cps[] 布局（p 路版本）：
 *   cps[0] = lmmp_inv_1_(x << k)
 *   cps[1] = k = lmmp_leading_zeros_(x)
 *   cps[2] = B^1 mod x
 *   cps[3] = B^2 mod x
 *   ...
 *   最后一项为 B^(p+1) mod x，全范围四路另需 B^6 mod x
 */
#define LMMP_MOD_1_1P_CPS_SIZE 4
#define LMMP_MOD_1S_2P_CPS_SIZE 5
#define LMMP_MOD_1S_4P_CPS_SIZE 7
#define LMMP_MOD_1_4P_CPS_SIZE 8
#define LMMP_MOD_1S_8P_CPS_SIZE 11

/**
 * @brief 预计算单路 B^2 步进取余所需的预计算表，存入 [cps, LMMP_MOD_1_1P_CPS_SIZE]
 * @param cps 输出预计算表缓冲区，长度至少为 LMMP_MOD_1_1P_CPS_SIZE（4）个 limb，
 *            依次写入 bi、k、B^1 mod x、B^2 mod x
 * @param x 除数（单个 limb）
 * @warning cps!=NULL, x>0
 */
LMMP_IMPL void lmmp_mod_1_1p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算 2 路并行取余所需的预计算表，存入 [cps, LMMP_MOD_1S_2P_CPS_SIZE]
 * @param cps 输出预计算表缓冲区，长度至少为 LMMP_MOD_1S_2P_CPS_SIZE（5）个 limb，
 *            依次写入 bi、k、B^1 mod x 至 B^3 mod x
 * @param x 除数（单个 limb）
 * @warning cps!=NULL, 0<x<B/2
 */
LMMP_IMPL void lmmp_mod_1s_2p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算受限 4 路并行取余所需的预计算表，存入 [cps, LMMP_MOD_1S_4P_CPS_SIZE]
 * @param cps 输出预计算表缓冲区，长度至少为 LMMP_MOD_1S_4P_CPS_SIZE（7）个 limb，
 *            依次写入 bi、k、B^1 mod x 至 B^5 mod x
 * @param x 除数（单个 limb）
 * @warning cps!=NULL, 0<x<B/4
 */
LMMP_IMPL void lmmp_mod_1s_4p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算全范围 4 路并行取余所需的预计算表，存入 [cps, LMMP_MOD_1_4P_CPS_SIZE]
 * @param cps 输出预计算表缓冲区，长度至少为 LMMP_MOD_1_4P_CPS_SIZE（8）个 limb，
 *            依次写入 bi、k、B^1 mod x 至 B^6 mod x
 * @param x 除数（单个 limb）
 * @warning cps!=NULL, x>0
 */
LMMP_IMPL void lmmp_mod_1_4p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 预计算受限 8 路并行取余所需的预计算表，存入 [cps, LMMP_MOD_1S_8P_CPS_SIZE]
 * @param cps 输出预计算表缓冲区，长度至少为 LMMP_MOD_1S_8P_CPS_SIZE（11）个 limb，
 *            依次写入 bi、k、B^1 mod x 至 B^9 mod x
 * @param x 除数（单个 limb）
 * @warning cps!=NULL, 0<x<B/8
 */
LMMP_IMPL void lmmp_mod_1s_8p_cps_(mp_ptr cps, mp_limb_t x);

/**
 * @brief 使用预计算表按单路 B^2 步进计算单 limb 取余 [numa,na] mod x
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 除数（单个 limb）
 * @param cps 预计算表 [cps, LMMP_MOD_1_1P_CPS_SIZE]，由 lmmp_mod_1_1p_cps_
 *            （或更长但前 4 项布局相同的预计算表）初始化
 * @warning numa!=NULL, na>=2, x>0, cps!=NULL
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1_1p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 使用预计算表按 2 路并行步进计算单 limb 取余 [numa,na] mod x
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 除数（单个 limb）
 * @param cps 预计算表 [cps, LMMP_MOD_1S_2P_CPS_SIZE]，由 lmmp_mod_1s_2p_cps_
 *            （或更长但前 5 项布局相同的预计算表）初始化
 * @warning numa!=NULL, na>0, 0<x<B/2, cps!=NULL
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1s_2p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 使用预计算表按受限 4 路并行步进计算单 limb 取余 [numa,na] mod x
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 除数（单个 limb）
 * @param cps 预计算表 [cps, LMMP_MOD_1S_4P_CPS_SIZE]，由 lmmp_mod_1s_4p_cps_
 *            （或更长但前 7 项布局相同的预计算表）初始化
 * @warning numa!=NULL, na>0, 0<x<B/4, cps!=NULL
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1s_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 使用预计算表按全范围 4 路并行步进计算单 limb 取余 [numa,na] mod x，支持 MSB(x)=1 的全 64 位除数
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 除数（单个 limb）
 * @param cps 预计算表 [cps, LMMP_MOD_1_4P_CPS_SIZE]，由 lmmp_mod_1_4p_cps_ 初始化
 * @warning numa!=NULL, na>0, x>0, cps!=NULL
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 使用预计算表按受限 8 路并行步进计算单 limb 取余 [numa,na] mod x
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 除数（单个 limb）
 * @param cps 预计算表 [cps, LMMP_MOD_1S_8P_CPS_SIZE]，由 lmmp_mod_1s_8p_cps_ 初始化
 * @warning numa!=NULL, na>0, 0<x<B/8, cps!=NULL
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1s_8p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);

/**
 * @brief 8 条链并行的取模：r = [numa,na] mod d。[numa,na] 去掉最低 na mod 8 个 limb 后
 *        分成连续的 8 段，每段用一条互不依赖的链各自累加，最后按各段位置加权合并
 * @param numa 被除数（长度为 na 个limb）
 * @param na 被除数的 limb 长度
 * @param d 除数（单个 limb）
 * @param dinv 除数的逆元（d*dinv==1 mod 2^64）
 * @param r2 蒙域预处理（r2=B^2 mod d）
 * @param base 蒙域预处理（base=B mod d）
 * @warning na>0, numa!=NULL, d%2==1, d*dinv==1 mod 2^64, r2=B^2 mod d, base=B mod d
 * @return [numa,na] mod d
 */
LMMP_IMPL mp_limb_t lmmp_mod_8chunk_1_(mp_srcptr numa, mp_size_t na, mp_limb_t d, mp_limb_t dinv,
                             mp_limb_t r2, mp_limb_t base);

/**
 * @brief 对任意单 limb 除数计算 [numa,na] mod x，剥离 2 的幂因子后对奇数部分走 8 条链并行内核
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 除数（单个 limb）
 * @warning numa!=NULL, na>0, x>0
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1_chunk_(mp_srcptr numa, mp_size_t na, mp_limb_t x);

/**
 * @brief 面向块试除预计算表的单 limb 取余分派入口，计算 [numa,na] mod x
 * @param numa 被除数（长度为 na 个 limb）
 * @param na 被除数的 limb 长度
 * @param x 奇除数（单个 limb）
 * @param cps 预计算表 [cps, LMMP_MOD_1S_4P_CPS_SIZE]，依次存放 bi、k 及 B^1 mod x 至 B^5 mod x
 * @param dinv 除数模 B 的逆元（x * dinv == 1 mod B）
 * @warning numa!=NULL, na>0, x%2==1, cps!=NULL, x*dinv==1 mod B
 * @note 按 na 与 x 的值域分派至 lmmp_mod_preinv_1_、lmmp_mod_1s_4p_、lmmp_mod_1s_2p_、
 *       lmmp_mod_1_1p_ 或 lmmp_mod_8chunk_1_，无需额外存储全范围 4 路所需的 B^6 mod x
 * @return [numa,na] mod x
 */
LMMP_IMPL mp_limb_t lmmp_mod_1_pre_4p_blk_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps, mp_limb_t dinv);

#endif /* __LMMP_MOD_1_H__ */
