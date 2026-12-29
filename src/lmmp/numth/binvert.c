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

#include "impl/inlines.h"
#include "impl/mul_plan.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"

/**
 * @brief 计算 [dst,n] = [xp,n]*[ap,n] div B^n
 * @param dst 结果指针
 * @param tp 需要 max(2*n, lmmp_mersenne_size_(2*n, 1)) 个 limb
 * @warning [xp,n] * [ap,n] mod B^n == 1
 */
static inline void binvert_mulhi_(mp_ptr dst, mp_srcptr xp, mp_srcptr ap, mp_size_t n) {
    lmmp_mul_hi_known_lo_(dst, ap, n, xp, n, NULL, LMMP_KNOWN_LO_ONE, 1, NULL);
}

/*
balanced:
    a := [numa,2*n]
 we neead to find x such that x * a == 1 mod B^2n
 we know that   a == a_lo + a_hi * B^n
       and   x_lo == a_lo ^ -1 mod B^n
 means x_lo * a_lo == 1 + k * B^n and k < B^n

 x = x_lo * (2 - a * x_lo)  mod B^2n
   = x_lo * (2 - a_lo * x_lo - a_hi * x_lo * B^n)  mod B^2n
   = x_lo * (1 - k * B^n - a_hi * x_lo * B^n)  mod B^2n
   = x_lo - (k * x_lo + a_hi * x_lo^2) * B^n  mod B^2n
-----------------------------------------------------------------------------
unbalanced:
    a := [numa,na]
 我们需要求x，使得x * a == 1 mod B^n ，同时n远远大于na
 我们可以求出 x0 = a ^ -1 mod B^na，这是一个平衡的逆元
 接下来，我们使用线性递推法来求，我们以na个limb为基本处理单元
 假定现在已经求出 t 个，即 Xt = X0 + X1*B^na + X2*B^2na +... + X{t-1}*B^(t-1)*na
 且满足 a*Xt == 1 mod B^t*na
 可以写成 a*Xt = 1 + k * B^t*na, k < B^na
 我们需要求出下一个 p，使得X{t+1} = X{t} + p*B^na
 我们代入 a*X{t+1} = 1 mod B^(t+1)*na
 可以得到
        1 + k * B^t*na + a*p*B^t*na = 1 mod B^(t+1)*na
                            k + a*p = 0 mod B^na
                                  p = -k * a^-1 mod B^na
 此时，我们已经有了新的X{t+1}，我们需要更新 k 为 k'
 我们需要 k' 满足
      a*X{t+1} = 1 + k' * B^(t+1)*na, k' < B^na
     k' * B^na = k + a*p
            k' = (k + a*p) / B^na
*/


/*
牛顿迭代只需要 A*xlo 的中段 [h,n)，低 h limb 恒为 1，是废段。按 n 分三档取中段：
- 小尺寸全积：tp 布局 prod [0,n+h) + scratch [n+h,n+h+2k)，共 n+h+2k。
- 中档拆乘：A = A0 + B^h*A1，
  中段 = (floor(A0*xlo/B^h) + A1*xlo) mod B^k。
  全积只算 A0*xlo（2h limb），A1*xlo 只取低 k limb，省掉高半乘积的废段。
  tp 布局：prod [0,2h) + lo [2h,2h+k) + scratch [2h+k,2h+3k)，共 2h+3k。
  低半积长度 k <= h，直接把 xlo 当 k limb 操作数传入（mullo 只读前 k limb，
  高位不参与），无需截断拷贝。当层用量不超过原全积布局 n+h+2k。
- 大尺寸梅森：P = A*xlo < B^(n+h)，取 m >= n，T = floor(P/B^m) <= B^h-2，
  折叠项 1+T < B^h 不进位到 [h,n)，余数中段即所求。m > n 时余数必非零直接取；
  m == n 时余数规范为零当且仅当 A 全 1 且 xlo 全 1（此时真中段全 1），对余数
  做 m limb 有界减 1：非零时只动低 h 段，零时回绕成全 1、中段恰为真值。
  tp 布局：余数 [0,m) + scratch [m,m+2k)，共 m+2k。
三档当层用量均不超过 n+h+2k（梅森模长取整达到全积长度时改用 n），与原布局相同，
调用方仍按 5*(n+1)/2 供给；递归子调用复用 tp 前段。
*/

static inline void binvert_negate_high_(mp_ptr xhi, mp_size_t k) {
    /* 高段为零时，取反加一的进位须停在 k limb 处。 */
    lmmp_not_(xhi, xhi, k);
    (void)lmmp_add_1_(xhi, xhi, k, 1);
}

void lmmp_binvert_n_dc_(mp_ptr restrict dst, mp_srcptr restrict numa, mp_size_t n, mp_ptr restrict tp) {
    lmmp_param_assert(dst != NULL && tp != NULL);
    lmmp_param_assert(numa != NULL && n > 0);
    lmmp_param_assert(numa[0] % 2 == 1);
    if (n == 1) {
        dst[0] = lmmp_binvert_ulong_(numa[0]);
    } else if (n == 2) {
        lmmp_binvert_2_(dst, numa);
    } else if (n == 3) {
        lmmp_binvert_3_(dst, numa);
    } else if (n == 4) {
        lmmp_binvert_4_(dst, numa);
    } else {
        mp_size_t h = (n + 1) / 2;
        mp_size_t k = n - h;
        lmmp_binvert_n_dc_(dst, numa, h, tp);
        lmmp_mul_mid_known_lo_(tp, numa, n, dst, h, NULL, tp + k);
        lmmp_mullo_n_plan_(dst + h, dst, tp, k, tp + k, 1, NULL);
        binvert_negate_high_(dst + h, k);
    }
}

void lmmp_binvert_unbalance_(mp_ptr restrict dst, mp_srcptr restrict numa, mp_size_t na, mp_size_t n, mp_ptr restrict tp) {
    lmmp_param_assert(dst != NULL && numa != NULL && tp != NULL);
    lmmp_param_assert(numa[0] % 2 == 1);
    lmmp_param_assert(n > na && na > 0);

#define a_binvert (tp)             // [tp,              na]
#define k         (tp + 1 * na)    // [tp+na,           na]
#define scratch   (tp + 2 * na)    // [tp+2*na, 5*(na+1)/2]

    lmmp_binvert_n_dc_(a_binvert, numa, na, scratch);
    lmmp_copy(dst, a_binvert, na);
    binvert_mulhi_(k, a_binvert, numa, na);

    // a_binvert 低位不可能为0，故加一不会进位
    lmmp_debug_assert(a_binvert[0] != 0);
    lmmp_not_(a_binvert, a_binvert, na);
    a_binvert[0] += 1;

    mp_size_t hi_repeats = (n - 1) / na - 1;
    mp_size_t lo_repeats = n / na - 1;
    lmmp_mul_plan_t mplan = NULL;
    lmmp_mul_plan_t hplan = NULL;
    mp_size_t i = na;
    for (; i < n - na; i += na) {
        lmmp_mullo_n_plan_(dst + i, k, a_binvert, na, scratch, lo_repeats, &mplan);
        lmmp_mul_hi_known_lo_(scratch, numa, na, dst + i, na, k, LMMP_KNOWN_LO_NEG, hi_repeats, &hplan);
        lmmp_copy(k, scratch, na);
    }

    if (n - i == na)
        lmmp_mullo_n_plan_(dst + i, k, a_binvert, na, scratch, lo_repeats, &mplan);
    else
        lmmp_mullo_n_plan_(dst + i, a_binvert, k, n - i, scratch, 1, NULL);
    lmmp_mul_plan_free_(mplan);
    lmmp_mul_plan_free_(hplan);
#undef a_binvert
#undef k
#undef scratch
}

void lmmp_binvert_(mp_ptr restrict dst, mp_srcptr restrict numa, mp_size_t na, mp_size_t n) {
    lmmp_param_assert(dst != NULL && numa != NULL);
    lmmp_param_assert(na > 0 && n >= na);
    lmmp_param_assert(numa[0] % 2 == 1);
    TEMP_DECL;
    if (n == na) {
        mp_ptr restrict tp = TALLOC_TYPE(5 * (n + 1) / 2, mp_limb_t);
        lmmp_binvert_n_dc_(dst, numa, na, tp);
    } else if (na == 1) {
        lmmp_binvert_unbalance_1_(dst, numa[0], n);
    } else if (na == 2) {
        lmmp_binvert_unbalance_2_(dst, numa, n);
    } else if (256 * n >= na * BINVERT_UNBALANCE_SLOPE_THRESHOLD) {
        mp_ptr restrict tp = TALLOC_TYPE((9 * n + 5) / 2, mp_limb_t);
        lmmp_binvert_unbalance_(dst, numa, na, n, tp);
    } else {
        mp_ptr restrict ap = TALLOC_TYPE(n, mp_limb_t);
        mp_ptr restrict tp = TALLOC_TYPE((5 * n + 5) / 2, mp_limb_t);
        lmmp_copy(ap, numa, na);
        lmmp_zero(ap + na, n - na);
        lmmp_binvert_n_dc_(dst, ap, n, tp);
    }
    TEMP_FREE;
}
