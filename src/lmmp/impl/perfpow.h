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

#ifndef __LMMP_PERFPOW_H__
#define __LMMP_PERFPOW_H__

#include "impl/lmmp_macro.h"
#include <stdbool.h>

#include "lmmp/numth.h"

#define LMMP_PERFPOW_TRIAL_NONE ((mp_hlimb_t)0)
#define LMMP_PERFPOW_TRIAL_AUTO ((mp_hlimb_t)0xFFFFFFFFu)

/**
 * @brief 多 limb 完美幂核心判定与最大幂次提取（库内部入口）
 * @param dst 底数输出指针（容量至少 (n+1)/2 个 limb；可为 NULL，仅当 find_max 为 true 且返回值 > 0 时写入）
 * @param dn 底数实际 limb 长度输出指针（dst != NULL 时不得为 NULL；返回值为 0 时不修改）
 * @param p 待判定整数指针（长度为 n 个 limb）
 * @param n 待判定整数的 limb 长度
 * @param trial_limit 仅 n >= 3 时生效。0 禁用试除，LMMP_PERFPOW_TRIAL_AUTO 自动选取，
 *                    其余值最多取 65535。试除按完整块处理，可能超过请求值。
 * @param sieved_bound 调用方按契约保证已排除的最大素因子上界（0 表示无已知下界）
 * @param find_max true 表示求最大幂次（及可选底数）；false 表示命中任意幂次即短路返回
 * @warning p!=NULL, n>0, p[n-1]>0, (n>1 || p[0]>1), (dst==NULL || (find_max && dn!=NULL)),
 *          eqsep(dst,p),
 *          若 sieved_bound > 0 则 [p,n] 不得含不超过 sieved_bound 的素因子
 * @note find_max 为 false 时，返回非 0 仅保证 [p,n] 是该幂次的整数幂，不保证幂次最大。
 * @return 若为完美幂返回幂次 k >= 2（find_max 为 true 时保证最大），否则返回 0 且不修改 dst 与 *dn
 */
LMMP_IMPL mp_limb_t lmmp_perfpow_n_core_(
    mp_ptr dst, mp_size_t* dn,
    mp_srcptr p, mp_size_t n,
    mp_hlimb_t trial_limit,
    mp_limb_t sieved_bound,
    bool find_max
);

#endif /* __LMMP_PERFPOW_H__ */
