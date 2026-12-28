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

#include <math.h>

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"


/**
 * @brief 判定 base^exp <= n
 * @warning exp>=5, base>=2
 */
static inline bool nthroot_pow_le_u64(mp_limb_t base, unsigned exp, mp_limb_t n) {
    mp_limb_t res = 1;
    mp_limb_t b = base;
    for (;;) {
        if (exp & 1U) {
            u128 p = (u128)res * b;
            if ((mp_limb_t)(p >> 64) != 0 || (mp_limb_t)p > n)
                return false;
            res = (mp_limb_t)p;
        }
        exp >>= 1;
        if (exp == 0)
            return true;
        u128 sq = (u128)b * b;
        if ((mp_limb_t)(sq >> 64) != 0)
            return false;
        b = (mp_limb_t)sq;
    }
}

static inline double nthroot_bits_to_double(mp_limb_t bits) {
    union {
        mp_limb_t u;
        double d;
    } v = {.u = bits};
    return v.d;
}

/**
 * @brief 估计单 limb 整数的实数 root 次根
 * @param n 被开方数
 * @param bl n 的最高置位下标，从 0 起算
 * @param root 根指数
 * @warning 5<=root<=31, n>=2^root, bl==floor(log2(n))
 * @note 将 n 归一化为 m*2^e，m 位于 [sqrt(2)/2, sqrt(2))。
 *       用五次切比雪夫多项式估计 log2(m)，最大误差 1.65e-5。
 *       将 (e+log2(m))/root 拆成整数 qi 与小数 f，f 位于 [-0.5,0.5]。
 *       用四次切比雪夫多项式估计 2^f，最大误差 2.77e-6，再乘以 2^qi。
 * @return 绝对误差小于 0.034 的实数初值，靠近整数时由调用方验幂修正
 */
static inline double nthroot_est_u64(mp_limb_t n, unsigned bl, unsigned root) {
    mp_limb_t norm = n << (63U - bl);
    bool ge_sqrt2 = norm >= (mp_limb_t)0xB504F333F9DE6484ULL;
    unsigned e = bl + (unsigned)ge_sqrt2;
    mp_limb_t exp_bits = ge_sqrt2 ? (mp_limb_t)0x3FE0000000000000ULL
                                  : (mp_limb_t)0x3FF0000000000000ULL;
    double m = nthroot_bits_to_double(exp_bits | ((norm << 1) >> 12));
    double u = m - 1.0;
    double u2 = u * u;
    double log2_m = (-6.3080527959447075e-06 + 1.4425176082209812 * u)
                  + u2 * ((-0.72021413421837044 + 0.48822569555232936 * u)
                  + u2 * (-0.3936896830253101  + 0.24327277823433333 * u));

    double y = ((double)e + log2_m) / (double)root;
    unsigned qi = (unsigned)(int)(y + 0.5);
    double f = y - (double)qi;
    double f2 = f * f;
    double p2 = (1.0 + 0.69312104520342699 * f)
              + f2 * ((0.24022349038020335 + 0.055921975842256264 * f)
              + f2 * 0.0096663685153874686);

    double scale = nthroot_bits_to_double((mp_limb_t)(1023U + qi) << 52);
    return p2 * scale;
}

mp_limb_t lmmp_nthroot_ulong_(mp_limb_t n, mp_limb_t root) {
    if (n == 0 || root == 0)
        return 0;
    if (n == 1 || root == 1)
        return n;
    if (root == 2)
        return lmmp_sqrt_ulong_(n);
    if (root == 3)
        return lmmp_cbrt_ulong_(n);
    if (root == 4) {
        mp_limb_t s = lmmp_sqrt_ulong_(n);
        return (mp_limb_t)(mp_slimb_t)sqrt((double)(mp_slimb_t)s);
    }
    if (root == 8) {
        mp_limb_t s = lmmp_sqrt_ulong_(n);
        s = (mp_limb_t)(mp_slimb_t)sqrt((double)(mp_slimb_t)s);
        return (mp_limb_t)(mp_slimb_t)sqrt((double)(mp_slimb_t)s);
    }

    if (root >= LIMB_BITS)
        return 1;
    unsigned bl = (unsigned)(LIMB_BITS - 1 - lmmp_leading_zeros_(n));
    if (bl < (unsigned)root)
        return 1;
    /* 2^root <= n < 2^64 < 3^41，故 root >= 41 时结果恒为 2 */
    if (root >= 41)
        return 2;
    /* 4^32 = 2^64 > n，故 32 <= root <= 40 时结果仅可能为 2 或 3 */
    if (root >= 32)
        return nthroot_pow_le_u64(3, (unsigned)root, n) ? 3 : 2;

    double est = nthroot_est_u64(n, bl, (unsigned)root);
    mp_limb_t r = (mp_limb_t)(mp_slimb_t)est;
    double frac = est - (double)(mp_slimb_t)r;

    /* |est - n^(1/root)| < 0.034，小数部分落在 [0.1, 0.9] 时 r 必为精确 floor */
    if (frac >= 0.1 && frac <= 0.9)
        return r;

    if (r < 2)
        r = 2;
    if (nthroot_pow_le_u64(r + 1, (unsigned)root, n)) {
        do {
            ++r;
        } while (nthroot_pow_le_u64(r + 1, (unsigned)root, n));
    } else {
        while (!nthroot_pow_le_u64(r, (unsigned)root, n))
            --r;
    }
    return r;
}
