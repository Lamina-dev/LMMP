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
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"


/**
 * @brief 若 [np,nn] 能被 [dp,dn] 整除，商写入 [qp,rn]（rn为返回值），不能整除返回 0
 * @param qp 商，需要 nn-dn+1 个 limb
 * @param rp 余数，需要 dn 个 limb
 * @param np 非零被除数，返回时保存除尽该因子后的商
 * @param nn 输入被除数的 limb 长度，输出商的实际长度
 * @param dp 因子指针
 * @param dn 因子的 limb 长度
 * @return 返回 0 表示不能被整除，返回值大于 0 时，表示商的长度
 */
static mp_size_t try_div(mp_ptr qp, mp_ptr rp, mp_srcptr np, mp_size_t nn, mp_srcptr dp, mp_size_t dn) {
    if (nn < dn || (nn == dn && lmmp_cmp_(np, dp, dn) < 0))
        return 0;
    lmmp_div_(qp, rp, np, nn, dp, dn);
    if (!lmmp_zero_q_(rp, dn))
        return 0;
    mp_size_t qn = nn - dn + 1;
    return qn - (qp[qn - 1] == 0);
}

/**
 * @brief 通过逐次平方和逆序试除，就地剥离因子 [dp,dn]
 * @param np 非零被除数，返回时保存除尽该因子后的商
 * @param nn 输入被除数的 limb 长度，输出商的实际长度
 * @param dp 因子指针
 * @param dn 因子的 limb 长度
 * @warning np[*nn-1]!=0, dp[dn-1]!=0, [dp,dn]>1
 * @note 依次剥离 d, d^2, d^4, ...。首次失败后剩余重数小于该级幂次，从前一级回扫。
 * @return 剥离的因子个数
 */
static mp_size_t remove_powers(mp_ptr np, mp_size_t* nn, mp_srcptr dp, mp_size_t dn) {
    mp_srcptr powers[LIMB_BITS];
    mp_size_t lengths[LIMB_BITS];
    mp_ptr cur = np;
    mp_size_t n = *nn, count = 0;
    TEMP_DECL;
    mp_ptr qp = TALLOC_TYPE(2 * n, mp_limb_t);
    mp_ptr rp = qp + n;

    unsigned i = 0;
    while (dn <= n) {
        mp_size_t qn = try_div(qp, rp, cur, n, dp, dn);
        if (qn == 0)
            break;
        n = qn;
        LMMP_SWAP(qp, cur, mp_ptr);
        count += (mp_size_t)1 << i;
        powers[i] = dp;
        lengths[i++] = dn;
        /* d^2 至少有 2*dn-1 个 limb。 */
        if (n < 2 * dn - 1 || i == LIMB_BITS)
            break;
        mp_ptr sq = TALLOC_TYPE(2 * dn, mp_limb_t);
        lmmp_sqr_(sq, dp, dn);
        dn = 2 * dn - (sq[2 * dn - 1] == 0);
        dp = sq;
    }
    while (i > 0) {
        --i;
        mp_size_t qn = try_div(qp, rp, cur, n, powers[i], lengths[i]);
        if (qn != 0) {
            n = qn;
            LMMP_SWAP(qp, cur, mp_ptr);
            count += (mp_size_t)1 << i;
        }
    }
    if (cur != np)
        lmmp_copy(np, cur, n);
    *nn = n;
    TEMP_FREE;
    return count;
}

/**
 * @brief 就地剥离 [np,n] 中尽可能多的 2 的整幂因子 d
 * @param np 被除数指针，成功时写入商
 * @param nn 长度输出指针，成功时写入商的实际长度
 * @param n 去高位零后的被除数 limb 长度
 * @param d 2 的整幂除数，要求 d>1
 * @return 剥离的因子个数
 */
static mp_size_t remove_pow2(mp_ptr np, mp_size_t* nn, mp_size_t n, mp_limb_t d) {
    mp_size_t zeros = 0;
    while (np[zeros] == 0)
        ++zeros;
    unsigned bits = (unsigned)lmmp_tailing_zeros_(d);
    mp_size_t count = (zeros * LIMB_BITS + lmmp_tailing_zeros_(np[zeros])) / bits;
    if (count == 0)
        return 0;
    mp_size_t skip = count * bits / LIMB_BITS;
    unsigned shift = (unsigned)(count * bits % LIMB_BITS);
    n -= skip;
    if (skip != 0)
        lmmp_copy(np, np + skip, n);
    if (shift != 0)
        lmmp_shr_(np, np, n, shift);
    *nn = n - (np[n - 1] == 0);
    return count;
}

/**
 * @brief 就地将 [np,n] 精确除以单 limb 因子 d（奇数走 divexact_1_，偶数走 div_1_）
 * @param np 被除数指针，写入商
 * @param n 被除数的 limb 长度
 * @param d 单 limb 因子，要求整除 [np,n]
 * @return 去除前导零后的商 limb 长度
 */
static mp_size_t remove_exact_1(mp_ptr np, mp_size_t n, mp_limb_t d) {
    if (d & 1)
        lmmp_divexact_1_(np, np, n, d, lmmp_binvert_ulong_(d));
    else
        lmmp_div_1_(np, np, n, d);
    return n - (np[n - 1] == 0);
}

/**
 * @brief 求单 limb 可容纳的最大整幂 d^m
 * @param d 单 limb 因子，要求 d>1 且非 2 的整幂
 * @param bound floor(LIMB_MAX / d)
 * @param m 输出幂次 m
 * @return 单 limb 块除数 d^m
 */
static inline mp_limb_t remove_block_power(mp_limb_t d, mp_limb_t bound, mp_size_t* m) {
    mp_limb_t block = d;
    mp_size_t k = 1;
    while (block <= MP_HLIMB_MAX) {
        block *= block;
        k *= 2;
    }
    while (block <= bound) {
        block *= d;
        ++k;
    }
    *m = k;
    return block;
}

mp_size_t lmmp_remove_1_(mp_ptr np, mp_size_t* restrict nn, mp_limb_t d) {
    lmmp_param_assert(np != NULL && nn != NULL && *nn > 0 && d > 1);
    mp_size_t n = *nn;
    while (n > 0 && np[n - 1] == 0)
        --n;
    if (n == 0 || (n == 1 && np[0] < d))
        return 0;
    if ((d & (d - 1)) == 0)
        return remove_pow2(np, nn, n, d);

    mp_limb_t bound = LIMB_MAX / d;
    mp_limb_t r = np[0];
    mp_size_t count = 0;
    if (n > 1) {
        mp_size_t m;
        mp_limb_t block = remove_block_power(d, bound, &m);
        /* 非零余数与原数含有相同个数的因子 d。连续命中两块后才分配多 limb 工作区。 */
        r = lmmp_mod_1_(np, n, block);
        if (r == 0) {
            n = remove_exact_1(np, n, block);
            count = m;
            r = lmmp_mod_1_(np, n, block);
            if (r == 0) {
                count += m * remove_powers(np, &n, &block, 1);
                r = lmmp_mod_1_(np, n, block);
            }
        }
    }

    lmmp_debug_assert(r != 0);
    mp_limb_t tail = 1;
    if (d & 1) {
        /* r * inv 落在合法商的范围内，当且仅当 d 整除 r。 */
        mp_limb_t inv = lmmp_binvert_ulong_(d);
        while (r * inv <= bound) {
            r *= inv;
            tail *= d;
            ++count;
        }
    } else {
        while (r % d == 0) {
            r /= d;
            tail *= d;
            ++count;
        }
    }
    if (tail != 1)
        n = remove_exact_1(np, n, tail);
    if (count != 0)
        *nn = n;
    return count;
}

mp_size_t lmmp_remove_(mp_ptr np, mp_size_t* restrict nn, mp_srcptr dp, mp_size_t dn) {
    lmmp_param_assert(np != NULL && nn != NULL && *nn > 0);
    lmmp_param_assert(dp != NULL && dn > 0);
    while (dn > 1 && dp[dn - 1] == 0)
        --dn;
    if (dn == 1)
        return lmmp_remove_1_(np, nn, dp[0]);

    mp_size_t n = *nn;
    while (n > 0 && np[n - 1] == 0)
        --n;
    if (n < dn)
        return 0;
    mp_size_t count = remove_powers(np, &n, dp, dn);
    if (count != 0)
        *nn = n;
    return count;
}
