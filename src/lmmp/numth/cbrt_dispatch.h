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

#ifndef LMMP_NUMTH_CBRT_DISPATCH_H
#define LMMP_NUMTH_CBRT_DISPATCH_H

#include <stdbool.h>

#include "lmmp/numth.h"

/**
 * @brief 估算立方根牛顿分支的根长阈值 C * 2^(na / (A0 * ln 2))
 * @param na 被开方数整数部分 limb 数
 * @param exp_scale 指数尺度参数 A0（对应 CBRT_INVNEWTON_EXP_SCALE）
 * @param min_root 最小根长参数 C（对应 CBRT_INVNEWTON_MIN_ROOT）
 * @note 将指数拆为 2^k * 2^f（f 在 [0, 1)），并用 1 + f - 0.34*f*(1 - f) 近似 2^f，
 *       消除对 math.h 中 log/exp 的运行时调用；相对误差控制在正负 0.27% 以内。
 * @return 分界根长 limb 阈值；当 x >= 64 时阈值已超出 64 位长度范围，返回 1e300 令上层走分治
 */
static inline double lmmp_cbrt_newton_threshold_(mp_size_t na, double exp_scale, double min_root) {
    // 1 / ln(2) = 1.4426950408889634
    const double x = (double)na * (1.4426950408889634 / exp_scale);
    if (x >= 64.0)
        return 1e300;
    const mp_hlimb_t k = (mp_hlimb_t)x;
    const double f = x - (double)k;
    const double pow2_f = 1.0 + f - 0.34 * f * (1.0 - f);
    return min_root * (double)(1ULL << k) * pow2_f;
}

/**
 * @brief 判断无余数立方根在 (na, ns) 处是否分派到牛顿逆立方根路径
 * @param na 被开方数整数部分 limb 数
 * @param ns 根总 limb 数 (na + 2) / 3 + nf + 1
 * @param exp_scale 指数尺度参数 A0
 * @param min_root 最小根长参数 C
 * @note 同时校验 lmmp_cbrt_newton_ 对归一化长度 na2 = 3*ceil(na/3) 的前置条件
 *       3*nf >= 2*na2+3（等价于 ns >= na2+2 且 na > 0），防止近似阈值向下偏差
 *       放行不安全候选；不满足时返回 false，由上层走分治路径。
 * @return 满足前置条件与分派阈值返回 true，否则返回 false
 */
static inline bool lmmp_cbrt_use_newton_(mp_size_t na, mp_size_t ns, double exp_scale, double min_root) {
    if (na == 0)
        return false;
    const double dns = (double)ns;
    if (dns < min_root)
        return false;
    const mp_size_t na2 = ((na - 1) / 3 + 1) * 3;
    if (ns < na2 + 2)
        return false;
    return dns >= lmmp_cbrt_newton_threshold_(na, exp_scale, min_root);
}

#endif
