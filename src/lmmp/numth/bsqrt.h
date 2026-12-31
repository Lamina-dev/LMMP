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

#ifndef __LMMP_NUMTH_BSQRT_H__
#define __LMMP_NUMTH_BSQRT_H__

#include <stdbool.h>

#include "impl/lmmp_macro.h"
#include "lmmp/lmmp.h"

/**
 * @brief 逐列求奇数的 2-adic 平方根，选符号后以全平方验证
 * @param x 根输出，长度为 n/2+1 limb，失败时内容未指定
 * @param np 输入整数，长度为 n limb
 * @param n 输入的 limb 长度，令 m = ceil(n/2)
 * @param tp 工作缓冲区，长度至少为 2*m limb
 * @warning n>=3, np[n-1]>0, np[0] mod 8 == 1, sep(x,[np|tp]), sep(tp,np)
 * @return 完全平方返回 true，此时根的高位补零
 */
LMMP_IMPL bool lmmp_bsqrt_basecase_(mp_ptr x, mp_srcptr np, mp_size_t n, mp_ptr tp);

/**
 * @brief 同时提升奇数的 2-adic 平方根与逆元，选符号后以梅森模平方验证
 * @param x 根输出，长度为 n/2+1 limb，失败时内容未指定
 * @param np 输入整数，长度为 n limb
 * @param n 输入的 limb 长度，令 m = ceil(n/2)
 * @param tp 工作缓冲区，长度至少为 2*s+2 limb
 * @param s 梅森模长，通常取 lmmp_mersenne_size_(m, 1)
 * @warning n>=3, np[n-1]>0, np[0] mod 8 == 1, s>=m, sep(x,[np|tp]), sep(tp,np)
 * @return 完全平方返回 true，此时根的高位补零
 */
LMMP_IMPL bool lmmp_bsqrt_(mp_ptr x, mp_srcptr np, mp_size_t n, mp_ptr tp, mp_size_t s);

#endif
