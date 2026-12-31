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

#ifndef __LMMP_TUNE_KERNELS_H__
#define __LMMP_TUNE_KERNELS_H__

#include <stdbool.h>

#include "impl/lmmp_macro.h"
#include "lmmp/lmmp.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 硬编码平衡乘法分派的调优薄包装 [dst,2n] = [numa,n] * [numb,n]
 * @warning 0 < n, sep(dst,[numa|numb]); n <= LMMP_MUL_HARD_MAX_N 查表直调, 其余回落 mul_basecase
 * @note 调优程序通过此入口调用库内的定长乘法内联分派。
 */
LMMP_IMPL void lmmp_tune_mul_hard_n_(mp_ptr dst, mp_srcptr numa, mp_srcptr numb, mp_size_t n);

/**
 * @brief 硬编码平衡平方分派的调优薄包装 [dst,2n] = [numa,n]^2
 * @warning 0 < n, sep(dst,numa); n <= LMMP_MUL_HARD_MAX_N 查表直调, 其余回落 sqr_basecase
 * @note 同 lmmp_tune_mul_hard_n_。
 */
LMMP_IMPL void lmmp_tune_sqr_hard_n_(mp_ptr dst, mp_srcptr numa, mp_size_t n);

/**
 * @brief 记录 lmmp_divexact_1_ 最近一次调用是否走 residue 分支。
 */
LMMP_IMPL extern bool lmmp_tune_divexact_1_used_residue;

typedef enum {
    LMMP_TUNE_NPR_PRODUCT,
    LMMP_TUNE_NPR_FACTOR,
    LMMP_TUNE_NCR_BASECASE,
    LMMP_TUNE_NCR_DIV,
    LMMP_TUNE_NCR_FACTOR,
    LMMP_TUNE_CBRT_NEWTON,
    LMMP_TUNE_PATH_COUNT
} lmmp_tune_path_t;

/**
 * @brief 各算法实际进入被测分支的累计次数。
 */
LMMP_IMPL extern mp_limb_t lmmp_tune_hits[LMMP_TUNE_PATH_COUNT];

#ifdef LMMP_TUNE
    #define LMMP_TUNE_HIT(path) (++lmmp_tune_hits[LMMP_TUNE_##path])
    #define LMMP_TUNE_RECORD(name, value) (lmmp_tune_##name = (value))
#endif

#ifdef __cplusplus
}
#endif

#endif
