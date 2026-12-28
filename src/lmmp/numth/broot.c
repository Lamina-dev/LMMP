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

#include "impl/divexact.h"
#include "impl/inlines.h"
#include "impl/longlong.h"
#include "impl/mul_plan.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"


/**
 * @brief 计算 base^exp mod B
 * @param base 底数
 * @param exp 指数
 * @return base^exp mod B
 */
static inline mp_limb_t broot_pow_u64(mp_limb_t base, mp_limb_t exp) {
    mp_limb_t res = 1;
    mp_limb_t b = base;
    while (exp > 0) {
        if (exp & 1)
            res *= b;
        exp >>= 1;
        if (exp != 0)
            b *= b;
    }
    return res;
}

/**
 * @brief 计算 base^exp mod B^2
 * @param base 128 位底数
 * @param exp 指数
 * @return base^exp mod B^2
 */
static inline u128 broot_pow_u128(u128 base, mp_limb_t exp) {
    u128 res = 1;
    u128 b = base;
    while (exp > 0) {
        if (exp & 1)
            res = _umul128to128_(_u128high(res), _u128low(res), _u128high(b), _u128low(b));
        exp >>= 1;
        if (exp != 0)
            b = _umul128to128_(_u128high(b), _u128low(b), _u128high(b), _u128low(b));
    }
    return res;
}

/**
 * @brief 求单 limb 2-adic 逆根 y0^(-1/k) mod B
 * @param y0 奇数输入
 * @param k 奇数指数
 * @param kinv k 模 B 的逆元
 * @warning k>=3, k*kinv==1 (mod B)
 * @note 初值 x=y0 满足 y0*x^k==1 (mod 8)，五步牛顿迭代即可覆盖 64 bit。
 *       大指数利用 lambda(2^64)=2^62，将幂指数约化为 -kinv mod 2^62。
 * @return 满足 y0*x^k==1 (mod B) 的 x
 */
static inline mp_limb_t brootinv_1(mp_limb_t y0, mp_limb_t k, mp_limb_t kinv) {
    if (k > (mp_limb_t)0xFFFFULL) {
        mp_limb_t d = (0 - kinv) & (((mp_limb_t)1 << 62) - 1);
        return broot_pow_u64(y0, d);
    }
    mp_limb_t x = y0;
    for (int i = 0; i < 5; ++i) {
        mp_limb_t xk = (k == 3) ? (x * x * x) : broot_pow_u64(x, k);
        x -= kinv * x * (y0 * xk - 1);
    }
#if LMMP_DEBUG_ASSERT_CHECK == 1
    mp_limb_t xk = broot_pow_u64(x, k);
    lmmp_debug_assert(y0 * xk == 1);
#endif
    return x;
}

/**
 * @brief 将单 limb 逆根提升至模 B^2
 * @param dst 输出逆根，长度为 2 limb
 * @param y 输入奇数，长度为 2 limb
 * @param k 奇数指数
 * @param kinv k 模 B 的逆元
 * @warning k>=3, k*kinv==1 (mod B), sep(dst,y)
 * @note 记 [y,2]*x0^k == 1+w*B (mod B^2)，则逆根的高 limb 为 -kinv*x0*w mod B。
 */
static inline void brootinv_2(mp_ptr dst, mp_srcptr y, mp_limb_t k, mp_limb_t kinv) {
    mp_limb_t x0 = brootinv_1(y[0], k, kinv);
    u128 t;
    if (k == 3) {
        u128 sq = (u128)x0 * x0;
        t = _umul128to128_(_u128high(sq), _u128low(sq), 0, x0);
    } else {
        t = broot_pow_u128((u128)x0, k);
    }
    u128 u = _umul128to128_(y[1], y[0], _u128high(t), _u128low(t));
    lmmp_debug_assert(_u128low(u) == 1);
    mp_limb_t w = _u128high(u);
    dst[0] = x0;
    dst[1] = 0 - (w * x0 * kinv);
}

/**
 * @brief 计算 [dst,n] = [np,n]*d^(-1) mod B^n
 * @param dst 输出模商，长度为 n limb
 * @param np 被除数，长度为 n limb
 * @param n 操作数的 limb 长度
 * @param d 奇除数
 * @param dinv d 模 B 的逆元
 * @warning n>0, d*dinv==1 (mod B), eqsep(dst,np)
 * @note 允许末 limb 产生借位，无需 d 整除 [np,n]。
 */
static inline void broot_div_mod_bn(mp_ptr dst, mp_srcptr np, mp_size_t n, mp_limb_t d, mp_limb_t dinv) {
    if (n >= DIVEXACT_RESIDUE_THRESHOLD) {
        const mp_limb_t dinv_hi = -_umul64to64hi_(d, dinv) * dinv;
        lmmp_divexact_residue_odd_1_(dst, np, n, d, dinv, dinv_hi);
        return;
    }
    (void)divexact_odd_1_basecase(dst, np, n, d, dinv);
}

/**
 * @brief 按 SQRLO_DC_THRESHOLD 选择分治或 FFT 路径计算 [dst,n] = [a,n]^2 mod B^n
 * @param dst 输出低半平方，长度为 n limb
 * @param a 输入操作数，长度为 n limb
 * @param n 操作数 limb 长度
 * @param scratch 临时工作缓冲区
 */
static inline void broot_sqrlo(mp_ptr dst, mp_srcptr a, mp_size_t n, mp_ptr scratch) {
    if (n < SQRLO_DC_THRESHOLD)
        lmmp_sqrlo_dc_(dst, a, scratch, n);
    else
        lmmp_mullo_fft_(dst, a, a, n, scratch);
}

void lmmp_brootinv_(mp_ptr restrict dst, mp_srcptr restrict y, mp_size_t n, mp_limb_t k) {
    lmmp_param_assert(dst != NULL && y != NULL);
    lmmp_param_assert(n > 0);
    lmmp_param_assert((y[0] & 1) == 1);
    lmmp_param_assert(k >= 3 && (k & 1) == 1);

    const mp_limb_t kinv = lmmp_binvert_ulong_(k);
    if (n == 1) {
        dst[0] = brootinv_1(y[0], k, kinv);
        return;
    }
    if (n == 2) {
        brootinv_2(dst, y, k, kinv);
        return;
    }

    mp_size_t sizes[64];
    int ns = 0;
    for (mp_size_t s = n; s > 2; s = (s + 1) / 2)
        sizes[ns++] = s;

    brootinv_2(dst, y, k, kinv);
    mp_size_t p = 2;

    TEMP_DECL;
    mp_ptr restrict t = TALLOC_TYPE(4 * n, mp_limb_t);
    mp_ptr restrict u = t + n;
    mp_ptr restrict scratch = u + n;

    for (int idx = ns - 1; idx >= 0; --idx) {
        mp_size_t q = sizes[idx];
        mp_size_t h = q - p;
        lmmp_debug_assert(h >= 1 && h <= p);

        lmmp_zero(dst + p, h);

        /* [t,q] = [dst,q]^k mod B^q */
        if (k == 3) {
            broot_sqrlo(u, dst, q, scratch);
            lmmp_mullo_n_plan_(t, u, dst, q, scratch, 1, NULL);
        } else {
            lmmp_powlo_(t, dst, q, &k, 1);
        }

        /* [u,q] = [y,q] * [t,q] mod B^q，低 p limb 恒为 1 */
        lmmp_mullo_n_plan_(u, y, t, q, scratch, 1, NULL);
#if LMMP_DEBUG_ASSERT_CHECK == 1
        bool high_zero = lmmp_zero_q_(u + 1, p - 1);
        lmmp_debug_assert(u[0] == 1 && high_zero);
#endif

        /* [t,h] = [u+p,h] * [dst,h] * k^(-1) mod B^h */
        if (h == 1) {
            t[0] = u[p] * dst[0] * kinv;
            dst[p] = 0 - t[0];
        } else {
            lmmp_mullo_n_plan_(t, u + p, dst, h, scratch, 1, NULL);
            broot_div_mod_bn(t, t, h, k, kinv);
            /* dst + p 原为零，减去 [t,h] 等价于模 B^h 取补 */
            lmmp_not_(dst + p, t, h);
            (void)lmmp_add_1_(dst + p, dst + p, h, 1);
        }

        p = q;
    }

    TEMP_FREE;
}
