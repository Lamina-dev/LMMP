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

#include "bsqrt.h"
#include "impl/fft_ssa.h"
#include "impl/inlines.h"
#include "impl/mul_plan.h"
#include "lmmp/lmmpn.h"

/**
 * @brief 从 [np,2] 求 x^2 ≡ N (mod 2B)、x ≡ 1 (mod 4) 的根，返回其模 B 逆元
 * @warning np[0] mod 8 == 1, sep(x,np)
 */
static inline mp_limb_t bsqrt_seed(mp_ptr x, mp_srcptr np) {
    /*
        e = Nu^2 - 1，更新后误差为 e^2(e-3)/4，精度依次为 3、4、6、10、18、34、66 bit。
        单 limb 右移丢失的只是商的最高位，故 u 和 Nu 的低 63 bit 正确。
        翻转 x 的最高位恰好翻转 x^2 的第 65 位，逆元也须同时翻转。
    */
    mp_limb_t u = 1;
    for (unsigned i = 0; i < 6; ++i)
        u -= u * ((np[0] * u * u - 1) >> 1);
    mp_limb_t r = np[0] * u;
    mp_limb_t fix = (np[1] ^ _u128high((u128)r * r)) << 63;
    *x = r ^ fix;
    u ^= fix;
#if LMMP_DEBUG_ASSERT_CHECK == 1
    u128 a = ((u128)np[1] << 64) | np[0];
    u128 v = 1;
    for (unsigned i = 0; i < 6; ++i)
        v -= v * ((a * v * v - 1) >> 1);
    mp_limb_t expected = (mp_limb_t)(a * v);
    lmmp_debug_assert(u == (mp_limb_t)v && *x == expected);
#endif
    return u;
}

/*
    取模 2B^m 时，奇数平方根在模 B^m 下只剩 ±x。若有整数根，
    它在高半区当且仅当 N >= B^(2m)/4。x 为奇数，取补的进位止于最低 limb。
*/
static inline void bsqrt_sign(mp_ptr x, mp_size_t m, mp_srcptr np, mp_size_t n) {
    bool high = n == 2 * m && np[n - 1] >= ((mp_limb_t)1 << 62);
    if ((x[m - 1] >> 63) != high) {
        x[0] = 0 - x[0];
        lmmp_not_(x + 1, x + 1, m - 1);
    }
    if (n == 2 * m)
        x[m] = 0;
}

bool lmmp_bsqrt_basecase_(mp_ptr x, mp_srcptr np, mp_size_t n, mp_ptr tp) {
    lmmp_param_assert(x != NULL && np != NULL && tp != NULL && n >= 3);
    lmmp_param_assert(np[n - 1] != 0 && (np[0] & 7) == 1);
    mp_size_t m = (n + 1) / 2;
    mp_limb_t u = bsqrt_seed(x, np);
    u128 carry = (u128)x[0] * x[0] >> 65;
    /*
        逐列比较 floor(x^2/2) 与 floor(N/2)。非对角项只计一次，
        x[i]^2 的最低位落在第 2i-1 列的最高位。第 1 列须先解出 x[1] 的
        奇偶性，再同时修正 x[1] 和列和。high 记录跨过 B^2 的次数。
    */
    for (mp_size_t k = 1; k < m; ++k) {
        u128 sum = carry;
        mp_limb_t high = 0;
        if ((k & 1) == 0)
            sum += (u128)x[k / 2] * x[k / 2] >> 1;
        else if (k > 1)
            sum += x[(k + 1) / 2] << 63;

        for (mp_size_t i = 1; 2 * i < k; ++i) {
            u128 prod = (u128)x[i] * x[k - i];
            sum += prod;
            high += sum < prod;
        }
        mp_limb_t col = (np[k] >> 1) | (np[k + 1] << 63);
        mp_limb_t digit = (col - _u128low(sum)) * u;
        if (k == 1) {
            mp_limb_t bit = digit << 63;
            digit ^= bit;
            sum += bit;
        }
        x[k] = digit;
        u128 prod = (u128)x[0] * digit;
        sum += prod;
        high += sum < prod;
        carry = (sum >> 64) + ((u128)high << 64);
    }
    bsqrt_sign(x, m, np, n);
    lmmp_sqr_(tp, x, m);
    return (n == 2 * m || tp[n] == 0) && lmmp_cmp_(tp, np, n) == 0;
}

#if LMMP_DEBUG_ASSERT_CHECK == 1
static void bsqrt_check(mp_srcptr x, mp_srcptr inv, mp_srcptr np, mp_size_t p, mp_ptr tp) {
    lmmp_sqr_(tp, x, p);
    int cmp = lmmp_cmp_(tp, np, p);
    lmmp_debug_assert(cmp == 0 && ((tp[p] ^ np[p]) & 1) == 0 && (x[0] & 3) == 1);
    if (inv != NULL) {
        lmmp_mul_n_(tp, x, inv, p);
        bool zero = p == 1 || lmmp_zero_q_(tp + 1, p - 1);
        lmmp_debug_assert(tp[0] == 1 && zero);
    }
}
#endif

/**
 * @brief 已知 x^2 ≡ N (mod 2B^m)，在另一互素模数 B^s-1 下精确验算
 * @warning m=ceil(n/2), s>=m, sep([tp,2*s],[x|np])
 * @note 两模数之积大于 B^(2m)，而 x^2 和 N 均小于 B^(2m)。
 */
static bool bsqrt_verify(mp_srcptr x, mp_size_t m, mp_srcptr np, mp_size_t n, mp_ptr tp, mp_size_t s) {
    mp_ptr folded = tp + s;
    lmmp_sqr_mersenne_(tp, s, x, m);
    if (n > s) {
        if (lmmp_add_(folded, np, s, np + s, n - s))
            (void)lmmp_add_1_(folded, folded, s, 1);
    } else {
        lmmp_copy(folded, np, n);
        lmmp_zero(folded + n, s - n);
    }
    if (lmmp_cmp_(tp, folded, s) == 0)
        return true;
    /* 两个不同的代表元只能是全 0 和全 1。 */
    if (tp[0] == 0 && folded[0] == LIMB_MAX) {
        lmmp_not_(folded, folded, s);
    } else if (tp[0] == LIMB_MAX && folded[0] == 0) {
        lmmp_not_(tp, tp, s);
    } else {
        return false;
    }
    return lmmp_zero_q_(tp, s) && lmmp_zero_q_(folded, s);
}

bool lmmp_bsqrt_(mp_ptr x, mp_srcptr np, mp_size_t n, mp_ptr tp, mp_size_t s) {
    lmmp_param_assert(x != NULL && np != NULL && tp != NULL && n >= 3);
    lmmp_param_assert(np[n - 1] != 0 && (np[0] & 7) == 1);
    mp_size_t m = (n + 1) / 2;
    lmmp_param_assert(s >= m);
    mp_size_t sizes[LIMB_BITS], count = 0;
    for (mp_size_t q = m; q > 1; q = (q + 1) / 2)
        sizes[count++] = q;

    /*
        最大旧精度 a = ceil(m/2)。逆元、残差、部分积工作缓冲区分别占 a、a、2a。
        更新逆元时 q <= a，故中积所需的 q+p <= 2a。终验复用前 2s limb。
    */
    mp_size_t a = (m + 1) / 2;
    mp_ptr inv = tp, tmp = inv + a, scratch = tmp + a;
    inv[0] = bsqrt_seed(x, np);
    mp_size_t p = 1;
    while (count != 0) {
        mp_size_t q = sizes[--count];
        mp_size_t h = q - p;
        lmmp_debug_assert(h > 0 && h <= p);
#if LMMP_DEBUG_ASSERT_CHECK == 1
        bsqrt_check(x, inv, np, p, scratch);
#endif
        /*
            x^2 ≡ N (mod 2B^p)，xu ≡ 1 (mod B^p)。
            E = (N-x^2)/(2B^p) mod B^h。减后右移已将借位放在最高位，
            再异或 N 与 x^2 在第 q 个 limb 的奇偶差即得额外一位。
        */
        lmmp_sqr_hi_known_lo_(tmp, x, p, np, scratch);
        mp_limb_t extra = np[q] ^ (h < p ? tmp[h] : 0);
        lmmp_shr1sub_n_(tmp, np + p, tmp, h);
        tmp[h - 1] ^= extra << 63;

        /* x' = x+B^p z。整倍增时 B^p z^2/2 还贡献 z 的最低位。 */
        lmmp_mul_plan_t plan = NULL;
        if (h == 1)
            x[p] = tmp[0] * inv[0];
        else
            lmmp_mullo_n_plan_(x + p, tmp, inv, h, scratch, q < m ? 2 : 1, q < m ? &plan : NULL);
        if (h == p)
            x[q - 1] ^= x[p] << 63;
        if (q == m)
            break;

        /* x'u 的低 p limb 已知为 1，故 u' 的新高段为 -u floor(x'u/B^p) mod B^h。 */
        lmmp_mul_mid_known_lo_(tmp, x, q, inv, p, NULL, scratch);
        if (h == 1) {
            inv[p] = 0 - inv[0] * tmp[0];
        } else {
            lmmp_mullo_n_plan_(inv + p, tmp, inv, h, scratch, 2, &plan);
            lmmp_not_(inv + p, inv + p, h);
            (void)lmmp_add_1_(inv + p, inv + p, h, 1);
        }
        lmmp_mul_plan_free_(plan);
        p = q;
    }
#if LMMP_DEBUG_ASSERT_CHECK == 1
    bsqrt_check(x, NULL, np, m, tp);
#endif
    bsqrt_sign(x, m, np, n);
    return bsqrt_verify(x, m, np, n, tp, s);
}
