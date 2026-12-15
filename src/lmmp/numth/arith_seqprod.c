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
#include "mparam.h"
#include "impl/tmp_alloc.h"
#include "impl/longlong.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"


mp_size_t lmmp_arith_seqprod_size_(mp_hlimb_t x, mp_hlimb_t n, mp_hlimb_t m) {
    lmmp_param_assert(x > 0);
    lmmp_param_assert(n > 0);
    lmmp_param_assert(m > 1);
    /*
    P = x(x+m)...(x+nm) = m^(n+1) * gamma(x/m+n+1)/gamma(x/m)
    log2(P) = [(n+1)ln(m) + lgamma(x/m+n+1) - lgamma(x/m)] / ln2
    由 x+n*m <= 2^32-1 的约束，lgamma参数不超过2^31，估计误差远小于1bit。
    位数 = floor(log2(P))+1，故取floor+1。
    */
    const double ln2 = 0.69314718055994531;
    double a = (double)x / (double)m;
    double lp = ((double)(n + 1) * log((double)m) + lgamma(a + (double)(n + 1)) - lgamma(a)) / ln2;
    mp_size_t rn1 = (((uint64_t)floor(lp) + 1) + LIMB_BITS - 1) / LIMB_BITS + 2;
    // 共有n+1个数，每个数的位数最多为uint，一个limb最多可以容纳两个uint乘积
    // 奇部积至多 ceil((n+1)/2) limb，shl 进位无条件写 dst[shw+bn] 需再留 1 limb
    mp_size_t rn2 = (n + 1) / 2 + 2;
    return LMMP_MIN(rn1, rn2);
}

static inline mp_size_t _odd_pow_(mp_ptr restrict dst, mp_size_t rn, mp_hlimb_t base, mp_limb_t exp) {
    if (base <= 0xf)
        return lmmp_u4_pow_1_(dst, rn, (mp_byte_t)base, exp);
    else if (base <= MP_BYTE_MAX)
        return lmmp_u8_pow_1_(dst, rn, (mp_byte_t)base, exp);
    else if (base <= MP_QLIMB_MAX)
        return lmmp_u16_pow_1_(dst, rn, (mp_qlimb_t)base, exp);
    else
        return lmmp_u32_pow_1_(dst, rn, base, exp);
}

static inline mp_size_t _odd_nPr_(mp_ptr restrict dst, mp_size_t rn, mp_limb_t n, mp_limb_t r) {
    if (n <= NPR_SHORT_LIMIT) {
        return lmmp_odd_nPr_ushort_(dst, rn, (mp_qlimb_t)n, (mp_qlimb_t)r);
    } else {
        return lmmp_odd_nPr_uint_(dst, rn, (mp_hlimb_t)n, (mp_hlimb_t)r);
    }
}

/*
当x=p*m时，
x(x+m)...(x+n*m) = p*m * (p+1)*m * ... * (p+n)*m
                 = m^(n+1) * p(p+1)...(p+n)
分别计算幂和组合数，然后相乘
*/
static inline mp_size_t pow_nPr_(mp_ptr restrict dst, mp_size_t rn, mp_hlimb_t x, mp_hlimb_t n, mp_hlimb_t m) {
    TEMP_DECL;
    mp_hlimb_t p = x / m;

    mp_bitcnt_t bits;
    mp_size_t tn = lmmp_nPr_size_(p + n, n + 1, &bits);
    tn -= bits / LIMB_BITS;
    mp_ptr restrict tp = TALLOC_TYPE(tn, mp_limb_t);
    tn = _odd_nPr_(tp, tn, p + n, n + 1);

    mp_size_t tz = lmmp_tailing_zeros_(m);
    m >>= tz;
    mp_size_t mpown = lmmp_pow_1_size_(m, n + 1);
    mp_ptr restrict mpow = TALLOC_TYPE(mpown, mp_limb_t);
    mpown = _odd_pow_(mpow, mpown, m, n + 1);

    bits += tz * (n + 1);
    mp_size_t shw = bits / LIMB_BITS;
    bits %= LIMB_BITS;

    lmmp_zero(dst, shw);
    if (tn >= mpown)
        lmmp_mul_(dst + shw, tp, tn, mpow, mpown);
    else
        lmmp_mul_(dst + shw, mpow, mpown, tp, tn);

    rn = tn + mpown;
    rn -= dst[shw + rn - 1] == 0 ? 1 : 0;
    if (bits > 0) {
        dst[shw + rn] = lmmp_shl_(dst + shw, dst + shw, rn, bits);
        rn += shw + 1;
        rn -= dst[rn - 1] == 0 ? 1 : 0;
    } else {
        rn += shw;
    }
    TEMP_FREE;
    return rn;
}

mp_size_t lmmp_arith_seqprod_(mp_ptr restrict dst, mp_size_t rn, mp_hlimb_t x, mp_hlimb_t n, mp_hlimb_t m) {
    lmmp_param_assert(dst != NULL);
    lmmp_param_assert(rn >= 1);
    lmmp_param_assert(x >= 1);
    lmmp_param_assert(n >= 1);
    lmmp_param_assert(m > 1);

    if (x % m == 0) {
        return pow_nPr_(dst, rn, x, n, m);
    }

    mp_bitcnt_t bits = 0;
    while ((x & 1) == 0 && (m & 1) == 0) {
        x >>= 1;
        m >>= 1;
        bits++;
    }
    bits *= n + 1;

    TEMP_DECL;
    mp_limb_t* restrict limbs = TALLOC_TYPE((n + 1) / 2 + 1, mp_limb_t);
    mp_size_t limbn = 0;
    mp_limb_t t = 1, s, v;
    mp_bitcnt_t cnt;
    for (mp_hlimb_t i = 0; i <= n; i++) {
        s = x + i * m;
        ctz_shr_u64(v, s, cnt);
        t *= v;
        bits += cnt;
        if (t > MP_HLIMB_MAX) {
            limbs[limbn++] = t;
            t = 1;
        }
    }
    ctz_shr_u64(v, t, cnt);
    bits += cnt;
    if (v != 1) {
        limbs[limbn++] = v;
    }
    mp_size_t shw = bits / LIMB_BITS;
    bits %= LIMB_BITS;
    mp_ptr restrict b = TALLOC_TYPE(limbn * 2, mp_limb_t);
    mp_size_t bn = lmmp_elem_mul_ulong_(b, limbs, limbn, b + limbn);
    lmmp_zero(dst, shw);
    dst[shw + bn] = lmmp_shl_(dst + shw, b, bn, bits);  // bits=0 时函数内拷贝且返回 0
    rn = bn + shw + 1;
    rn -= dst[rn - 1] == 0 ? 1 : 0;
    TEMP_FREE;
    return rn;
}
