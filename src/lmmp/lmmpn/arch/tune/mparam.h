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

#ifndef LMMP_LMMPN_TUNE_MPARAM_H
#define LMMP_LMMPN_TUNE_MPARAM_H

#include "tune/params.h"

#if defined(LMMP_TUNE) && !defined(LMMP_TUNE_PARAMS_SOURCE)
#undef MUL_TOOM22_THRESHOLD
#define MUL_TOOM22_THRESHOLD lmmp_tune_MUL_TOOM22_THRESHOLD
#undef SQR_TOOM22_THRESHOLD
#define SQR_TOOM22_THRESHOLD lmmp_tune_SQR_TOOM22_THRESHOLD
#undef MULLO_BASECASE_THRESHOLD
#define MULLO_BASECASE_THRESHOLD lmmp_tune_MULLO_BASECASE_THRESHOLD
#undef SQRLO_BASECASE_THRESHOLD
#define SQRLO_BASECASE_THRESHOLD lmmp_tune_SQRLO_BASECASE_THRESHOLD
#undef MULLO_DC_THRESHOLD
#define MULLO_DC_THRESHOLD lmmp_tune_MULLO_DC_THRESHOLD
#undef SQRLO_DC_THRESHOLD
#define SQRLO_DC_THRESHOLD lmmp_tune_SQRLO_DC_THRESHOLD
#undef MUL_FFT_THRESHOLD
#define MUL_FFT_THRESHOLD lmmp_tune_MUL_FFT_THRESHOLD
#undef SQR_FFT_THRESHOLD
#define SQR_FFT_THRESHOLD lmmp_tune_SQR_FFT_THRESHOLD
#undef DIV_DIVIDE_THRESHOLD
#define DIV_DIVIDE_THRESHOLD lmmp_tune_DIV_DIVIDE_THRESHOLD
#undef DIV_MULINV_L_THRESHOLD
#define DIV_MULINV_L_THRESHOLD lmmp_tune_DIV_MULINV_L_THRESHOLD
#undef DIV_MULINV_N_THRESHOLD
#define DIV_MULINV_N_THRESHOLD lmmp_tune_DIV_MULINV_N_THRESHOLD
#undef INV_NEWTON_THRESHOLD
#define INV_NEWTON_THRESHOLD lmmp_tune_INV_NEWTON_THRESHOLD
#undef INV_MODM_THRESHOLD
#define INV_MODM_THRESHOLD lmmp_tune_INV_MODM_THRESHOLD
#undef DIV_MULINV_MUL_CACHE_THRESHOLD
#define DIV_MULINV_MUL_CACHE_THRESHOLD lmmp_tune_DIV_MULINV_MUL_CACHE_THRESHOLD
#undef DIV_MULINV_MODM_CACHE_THRESHOLD
#define DIV_MULINV_MODM_CACHE_THRESHOLD lmmp_tune_DIV_MULINV_MODM_CACHE_THRESHOLD
#undef DIV_MULINV_MODM_THRESHOLD
#define DIV_MULINV_MODM_THRESHOLD lmmp_tune_DIV_MULINV_MODM_THRESHOLD
#undef MUL_MERSENNE_DC_THRESHOLD
#define MUL_MERSENNE_DC_THRESHOLD lmmp_tune_MUL_MERSENNE_DC_THRESHOLD
#undef SQR_MERSENNE_DC_THRESHOLD
#define SQR_MERSENNE_DC_THRESHOLD lmmp_tune_SQR_MERSENNE_DC_THRESHOLD
#undef MUL_MERSENNE_FERMAT_THRESHOLD
#define MUL_MERSENNE_FERMAT_THRESHOLD lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD
#undef SQR_MERSENNE_FERMAT_THRESHOLD
#define SQR_MERSENNE_FERMAT_THRESHOLD lmmp_tune_SQR_MERSENNE_FERMAT_THRESHOLD
#undef MUL_MERSENNE_FFT_THRESHOLD
#define MUL_MERSENNE_FFT_THRESHOLD lmmp_tune_MUL_MERSENNE_FFT_THRESHOLD
#undef SQR_MERSENNE_FFT_THRESHOLD
#define SQR_MERSENNE_FFT_THRESHOLD lmmp_tune_SQR_MERSENNE_FFT_THRESHOLD
#undef FROM_STR_BASEPOW_THRESHOLD
#define FROM_STR_BASEPOW_THRESHOLD lmmp_tune_FROM_STR_BASEPOW_THRESHOLD
#undef FROM_STR_DIVIDE_THRESHOLD
#define FROM_STR_DIVIDE_THRESHOLD lmmp_tune_FROM_STR_DIVIDE_THRESHOLD
#undef TO_STR_BASEPOW_THRESHOLD
#define TO_STR_BASEPOW_THRESHOLD lmmp_tune_TO_STR_BASEPOW_THRESHOLD
#undef TO_STR_DIVIDE_THRESHOLD
#define TO_STR_DIVIDE_THRESHOLD lmmp_tune_TO_STR_DIVIDE_THRESHOLD

/* TO_STR_BASEPOW_THRESHOLD 的编译期回退：to_str_basecase_ 的栈数组在生产构建
   以该阈值为长度（1+30 limb），tune 构建中宏绑定为运行时变量、不能作数组长度，
   改用覆盖 tune 测量域上界的常量。生产语义不变；tune 测得的 basecase 耗时含
   更大栈帧的结构差异。tune 程序网格必须保持 MAX_N <= 该值。 */
#define TO_STR_BASEPOW_TUNE_STACK_MAX 1024
#endif

#endif
