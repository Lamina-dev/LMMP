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

#ifndef LMMP_TUNE_KERNELS_H
#define LMMP_TUNE_KERNELS_H

#include <stdbool.h>

#include "lmmp/lmmp.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 硬编码平衡乘法分派的调优薄包装 [dst,2n] = [numa,n] * [numb,n]
 * @warning 0 < n, sep(dst,[numa|numb]); n <= LMMP_MUL_HARD_MAX_N 查表直调, 其余回落 mul_basecase
 * @note hard 函数表是数据符号, Windows 下不随 DLL 自动导出, 故在 tune 库内封装供程序直调真实低路。
 */
LMMP_API void lmmp_tune_mul_hard_n_(mp_ptr dst, mp_srcptr numa, mp_srcptr numb, mp_size_t n);

/**
 * @brief 硬编码平衡平方分派的调优薄包装 [dst,2n] = [numa,n]^2
 * @warning 0 < n, sep(dst,numa); n <= LMMP_MUL_HARD_MAX_N 查表直调, 其余回落 sqr_basecase
 * @note 同 lmmp_tune_mul_hard_n_。
 */
LMMP_API void lmmp_tune_sqr_hard_n_(mp_ptr dst, mp_srcptr numa, mp_size_t n);

/** @brief 记录 lmmp_divexact_1_ 最近一次调用是否走 residue 分支。 */
LMMP_API extern bool lmmp_tune_divexact_1_used_residue;

/** @brief lmmp_divexact_divide_ 进入梅森乘法分支的累计次数。 */
LMMP_API extern mp_limb_t lmmp_tune_divexact_divide_modm_hits;

/** @brief lmmp_cbrt_ 进入牛顿分支的累计次数（仅 tune 构建导出）。 */
LMMP_API extern mp_limb_t lmmp_tune_cbrt_newton_hits;

typedef enum {
    LMMP_TUNE_NPR_PRODUCT,
    LMMP_TUNE_NPR_FACTOR,
    LMMP_TUNE_NCR_BASECASE,
    LMMP_TUNE_NCR_DIV,
    LMMP_TUNE_NCR_FACTOR,
    LMMP_TUNE_COMBIN_PATHS
} lmmp_tune_combin_path;

/** @brief 排列数和组合数各被测分支的累计次数（仅 tune 构建导出）。 */
LMMP_API extern mp_limb_t lmmp_tune_combin_hits[LMMP_TUNE_COMBIN_PATHS];

/**
 * @brief binvert 平衡牛顿单层拆乘档的调优薄封装：给定低半逆元 [dst,h]，产出高半 [dst+h,k]
 * @warning n>=5, sep(dst,[numa|tp]); [dst,h] 须为 [numa,h] 模 B^h 的逆元; numa 只读
 * @note 复用 lmmp_binvert_n_dc_ 的拆乘档，供逐节点直测；tp 需 2h+3k 个 limb。
 */
LMMP_API void lmmp_tune_bn_split_(mp_ptr dst, mp_srcptr numa, mp_size_t n, mp_ptr tp);

/**
 * @brief binvert 平衡牛顿单层全积档的调优薄封装：给定低半逆元 [dst,h]，产出高半 [dst+h,k]
 * @warning n>=5, sep(dst,[numa|tp]); [dst,h] 须为 [numa,h] 模 B^h 的逆元; numa 只读
 * @note 复用 lmmp_binvert_n_dc_ 的全积档；tp 需 n+h+2k 个 limb。
 */
LMMP_API void lmmp_tune_bn_full_(mp_ptr dst, mp_srcptr numa, mp_size_t n, mp_ptr tp);

/**
 * @brief binvert 平衡牛顿单层梅森档的调优薄封装：给定低半逆元 [dst,h]，产出高半 [dst+h,k]
 * @warning n>=5, sep(dst,[numa|tp]); [dst,h] 须为 [numa,h] 模 B^h 的逆元; numa 只读
 * @note 复用 lmmp_binvert_n_dc_ 的梅森档；tp 需 n+h+2k 个 limb。
 */
LMMP_API void lmmp_tune_bn_modm_(mp_ptr dst, mp_srcptr numa, mp_size_t n, mp_ptr tp);

#ifdef __cplusplus
}
#endif

#endif
