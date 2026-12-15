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

#include "numth/ele_mul.h"
#include "impl/inlines.h"
#include "impl/longlong.h"
#include "mparam.h"
#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"


#define MUL(dst, ap, an, bp, bn)        \
    if (an >= bn)                       \
        lmmp_mul_(dst, ap, an, bp, bn); \
    else                                \
        lmmp_mul_(dst, bp, bn, ap, an)

// 无分支，_c_为0时可能导致越界写入高位0
#define mul_1(dst, rn, v)                             \
    do {                                              \
        mp_limb_t _c_ = lmmp_mul_1_(dst, dst, rn, v); \
        dst[rn] = _c_;                                \
        rn += _c_ > 0;                                \
    } while (0)

mp_size_t lmmp_factorial_size_(mp_hlimb_t n, mp_bitcnt_t* restrict bits) {
    mp_size_t rn;
    if (n < 20) {
        rn = 64;
    } else {
        // n!的位数为ceil(log2(n!))，log2(n!) = lgamma(n+1)/ln2
        const double ln2 = 0.69314718055994531;
        rn = (mp_size_t)ceil(lgamma((double)n + 1) / ln2);
    }
    rn = (rn + LIMB_BITS - 1) / LIMB_BITS + 2;  // more two limbs
    *bits = n - lmmp_limb_popcnt_(n);
    return rn;
}

/*
     N                      N/2                              N
    +--+                /  +--+                  \ 2     /  +--+                     \
    |  |  P_i ^ (e_i) = |  |  | P_i ^ (e_i / 2)  |    *  |  |  |  P_i ^ ( e_i mod 2) |
    |  |                \  |  |                  /       \  |  |                     /
    i=0                    i=0                              i=0
*/

mp_size_t lmmp_factors_mul_(mp_ptr restrict dst, mp_size_t rn, fac_ptr restrict fac, mp_hlimb_t nfactors) {
    lmmp_param_assert(dst != NULL && fac != NULL);
    lmmp_param_assert(rn > 0 && nfactors > 0);
    if (nfactors <= FACTORS_MUL_N_THRESHOLD) {
        // 绝大多数情况下，大的质因数的指数都很小，所以这里只需要考虑小的质因数。
        dst[0] = 1;
        rn = 1;
        mp_limb_t t = 1;
        for (mp_hlimb_t i = 0; i < nfactors; i++) {
            mp_hlimb_t f = fac[i].f;
            mp_hlimb_t j = fac[i].j;
            lmmp_debug_assert(j != 0 && f <= MP_QLIMB_MAX);
#define MAX_T 0xffffffffffff
            for (mp_hlimb_t e = 0; e < j; e++) {
                t *= f;
                if (t > MAX_T) {
                    mul_1(dst, rn, t);
                    t = 1;
                }
            }
        }
        if (t != 1) {
            mul_1(dst, rn, t);
        }
#undef MAX_T
        return rn;
    } else {
        TEMP_DECL;
        mp_hlimb_t new_nfactors = 0;
        mp_limb_t* restrict limbs = TALLOC_TYPE(nfactors / 2 + 1, mp_limb_t);
        mp_limb_t t = 1;
        mp_size_t limbn = 0;
        for (mp_hlimb_t i = 0; i < nfactors; ++i) {
            mp_hlimb_t f = fac[i].f;
            mp_hlimb_t j = fac[i].j;
            if (j > 1) {
                fac[new_nfactors].f = f;
                fac[new_nfactors++].j = j >> 1;
            }
            if (j & 1) {
                t *= f;
                if (t > MP_HLIMB_MAX) {
                    limbs[limbn++] = t;
                    t = 1;
                }
            }
        }
        if (t != 1) {
            limbs[limbn++] = t;
        }

        mp_ptr restrict mp = TALLOC_TYPE(limbn * 2, mp_limb_t);
        mp_size_t mpn = 0;

        if (new_nfactors > 0) {
            if (limbn > 0) {
                mpn = lmmp_elem_mul_ulong_(mp, limbs, limbn, mp + limbn);
                lmmp_debug_assert(rn >= mpn);
                mp_size_t tn = ((rn - mpn) >> 1) + 1;
                // 这里根据mpn的大小估计剩余因子乘积的长度，额外分配两倍的tn，以进行平方。
                mp_ptr restrict tp = TALLOC_TYPE(3 * tn + 3, mp_limb_t);
                tn = lmmp_factors_mul_(tp, tn, fac, new_nfactors);

                mp_ptr restrict tp2 = tp + tn + 1;
                lmmp_sqr_(tp2, tp, tn);
                tn <<= 1;
                tn -= tp2[tn - 1] == 0;
                MUL(dst, tp2, tn, mp, mpn);
                rn = tn + mpn;
                rn -= dst[rn - 1] == 0;
            } else {
                mp_size_t tn = (rn >> 1) + 1;
                mp_ptr restrict tp = TALLOC_TYPE(tn, mp_limb_t);
                tn = lmmp_factors_mul_(tp, tn, fac, new_nfactors);
                lmmp_sqr_(dst, tp, tn);
                rn = tn << 1;
                rn -= dst[rn - 1] == 0;
            }
        } else {
            lmmp_debug_assert(limbn > 0);
            // 这里不能直接乘入dst，因为dst的大小可能小于limbn，导致溢出
            if (rn >= limbn) {
                rn = lmmp_elem_mul_ulong_(dst, limbs, limbn, mp);
            } else {
                rn = lmmp_elem_mul_ulong_(mp, limbs, limbn, mp + limbn);
                lmmp_copy(dst, mp, rn);
            }
        }
        TEMP_FREE;
        return rn;
    }
}

static inline mp_hlimb_t count_exp(mp_hlimb_t n, mp_hlimb_t p, mp_limb_t inv) {
    mp_hlimb_t e = 0;
    while (n >= p) {
        _udiv32by32_q_preinv(n, n, inv);
        e += n;
    }
    return e;
}

/*
    当 p > sqrt(n) 时，p^2 > n，勒让德公式仅剩一次项。
    对任一非零商 q = floor(x / p)，在区间 [p, floor(x / q)] 内商恒定；
    取 n、a、b 三项右端点的最小值，即得该段素数共用的指数与右端点。
*/
static inline mp_hlimb_t ratio_seg(mp_hlimb_t n, mp_hlimb_t a, mp_hlimb_t b, mp_hlimb_t p, mp_hlimb_t* restrict end) {
    mp_hlimb_t q = n / p;
    mp_hlimb_t r = n / q;
    mp_hlimb_t e = q;
    if (p <= a) {
        mp_hlimb_t qa = a / p;
        mp_hlimb_t ra = a / qa;
        if (ra < r)
            r = ra;
        e -= qa;
    }
    if (p <= b) {
        mp_hlimb_t qb = b / p;
        mp_hlimb_t rb = b / qb;
        if (rb < r)
            r = rb;
        e -= qb;
    }
    *end = r;
    return e;
}

mp_qlimb_t lmmp_factors_ratio_ushort_(fac_ptr restrict fac, mp_qlimb_t primen, mp_qlimb_t n, mp_qlimb_t a, mp_qlimb_t b) {
    lmmp_param_assert(fac != NULL);
    lmmp_param_assert((mp_hlimb_t)a + b <= (mp_hlimb_t)n);

    mp_hlimb_t root = (mp_hlimb_t)lmmp_sqrt_ulong_(n);
    mp_qlimb_t nfactors = 0;
    mp_qlimb_t i = 1;

    // 小素数段（p <= sqrt(n)）：保留预逆取商链处理高次幂
    for (; i < primen; ++i) {
        mp_hlimb_t p = prime_short_table[i];
        if (p > root)
            break;
        mp_limb_t inv = LIMB_MAX / p + 1;
        mp_hlimb_t e = count_exp(n, p, inv) - count_exp(a, p, inv) - count_exp(b, p, inv);
        if (e > 0) {
            fac[nfactors].f = p;
            fac[nfactors++].j = e;
        }
    }

    // 大素数段（p > sqrt(n)）：按整除商分段批量填指数
    mp_hlimb_t end = 0;
    mp_hlimb_t e = 0;
    while (i < primen) {
        mp_hlimb_t p = prime_short_table[i];
        if (p > end)
            e = ratio_seg(n, a, b, p, &end);
        if (e > 0) {
            do {
                fac[nfactors].f = prime_short_table[i];
                fac[nfactors++].j = e;
                ++i;
            } while (i < primen && prime_short_table[i] <= end);
        } else {
            if (prime_short_table[primen - 1] <= end)
                break;
            do {
                ++i;
            } while (prime_short_table[i] <= end);
        }
    }
    return nfactors;
}

mp_hlimb_t lmmp_factors_ratio_(fac_ptr restrict fac, mp_hlimb_t n, mp_hlimb_t a, mp_hlimb_t b) {
    lmmp_param_assert(fac != NULL);
    lmmp_param_assert(n > MP_QLIMB_MAX);
    lmmp_param_assert((mp_limb_t)a + b <= (mp_limb_t)n);

    lmmp_prime_int_table_init_(n);
    mp_hlimb_t root = (mp_hlimb_t)lmmp_sqrt_ulong_(n);
    mp_hlimb_t nfactors = 0;
    mp_hlimb_t end = 0;
    mp_hlimb_t e = 0;

    prime_cache_t cache;
    lmmp_prime_cache_init_(&cache, n);
    while (cache.is_end == 0) {
        lmmp_prime_cache_next_(&cache);
        const mp_hlimb_t* pp = cache.pp;
        mp_hlimb_t cnt = cache.size;
        mp_hlimb_t i = 0;

        // 小素数段（p <= sqrt(n)）：保留预逆取商链处理高次幂
        for (; i < cnt && pp[i] <= root; ++i) {
            mp_hlimb_t p = pp[i];
            mp_limb_t inv = LIMB_MAX / p + 1;
            mp_hlimb_t exp = count_exp(n, p, inv) - count_exp(a, p, inv) - count_exp(b, p, inv);
            if (exp > 0) {
                fac[nfactors].f = p;
                fac[nfactors++].j = exp;
            }
        }

        // 大素数段（p > sqrt(n)）：按整除商分段，跨批次延续 [end, e]
        while (i < cnt) {
            mp_hlimb_t p = pp[i];
            if (p > end)
                e = ratio_seg(n, a, b, p, &end);
            if (e > 0) {
                do {
                    fac[nfactors].f = pp[i];
                    fac[nfactors++].j = e;
                    ++i;
                } while (i < cnt && pp[i] <= end);
            } else {
                if (pp[cnt - 1] <= end)
                    break;
                do {
                    ++i;
                } while (pp[i] <= end);
            }
        }
    }
    lmmp_prime_cache_free_(&cache);
    return nfactors;
}

mp_size_t lmmp_odd_factorial_uint_(mp_ptr restrict dst, mp_size_t rn, mp_hlimb_t n) {
    lmmp_param_assert(dst != NULL);
    lmmp_param_assert(rn > 0);
    lmmp_param_assert(n > MP_QLIMB_MAX);

    TEMP_DECL;
    fac_ptr restrict fac = TALLOC_TYPE(lmmp_prime_size_(n), fac_t);
    mp_hlimb_t nfactors = lmmp_factors_ratio_(fac, n, 0, 0);

    rn = lmmp_factors_mul_(dst, rn, fac, nfactors);

    TEMP_FREE;
    return rn;
}

mp_size_t lmmp_factorial_(mp_ptr restrict dst, mp_bitcnt_t bits, mp_size_t rn, mp_hlimb_t n) {
    lmmp_param_assert(dst != NULL);
    mp_size_t shw = bits / LIMB_BITS;
    lmmp_param_assert(rn > shw);
    bits %= LIMB_BITS;
    lmmp_zero(dst, shw);

    if (n <= NPR_SHORT_LIMIT)
        rn = lmmp_odd_nPr_ushort_(dst + shw, rn - shw, (mp_qlimb_t)n, (mp_qlimb_t)n);
    else
        rn = lmmp_odd_factorial_uint_(dst + shw, rn - shw, n);

    if (bits > 0) {
        dst[shw + rn] = lmmp_shl_(dst + shw, dst + shw, rn, bits);
        rn += shw + 1;
        rn -= dst[rn - 1] == 0;
    } else {
        rn += shw;
    }
    return rn;
}
