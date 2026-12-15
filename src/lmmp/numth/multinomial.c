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


static inline mp_size_t fac_size_lower(mp_hlimb_t n) {
    if (n < 20) {
        return 0;
    } else {
        // log2(n!) = lgamma(n+1)/ln2，下界取floor
        const double ln2 = 0.69314718055994531;
        return (mp_size_t)floor(lgamma((double)n + 1) / ln2);
    }
}

static inline mp_size_t fac_size_bigger(mp_hlimb_t n) {
    if (n < 20) {
        return 64;
    } else {
        // log2(n!) = lgamma(n+1)/ln2，上界取ceil
        const double ln2 = 0.69314718055994531;
        return (mp_size_t)ceil(lgamma((double)n + 1) / ln2);
    }
}

mp_size_t lmmp_multinomial_size_(const mp_hlimb_t* r, mp_hlimb_t m, mp_limb_t* restrict n) {
    mp_limb_t n_ret = 0;
    mp_hlimb_t i = 0;
    for (; i < m; ++i) n_ret += r[i];

    lmmp_param_assert(n_ret <= MP_HLIMB_MAX);
    lmmp_param_assert(n_ret > 0);
    *n = n_ret;
    mp_size_t rn = fac_size_bigger(n_ret);

    for (i = 0; i < m; ++i) {
        rn -= fac_size_lower(r[i]);
    }
    rn = (rn + LIMB_BITS - 1) / LIMB_BITS;
    return rn + 2;
}

static inline mp_hlimb_t count_factors(fac_ptr fac, mp_hlimb_t nfactors, mp_hlimb_t n, const mp_hlimb_t* r, mp_hlimb_t m, mp_hlimb_t p) {
    mp_hlimb_t pn = n;
    mp_hlimb_t e = 0;
    mp_limb_t inv = LIMB_MAX / p + 1;
    while (pn > 0) {
        _udiv32by32_q_preinv(pn, pn, inv);
        e += pn;
    }
    for (mp_hlimb_t i = 0; i < m; ++i) {
        pn = r[i];
        while (pn > 0) {
            _udiv32by32_q_preinv(pn, pn, inv);
            e -= pn;
        }
    }
    if (e > 0) {
        fac[nfactors].f = p;
        fac[nfactors++].j = e;
    }
    return nfactors;
}

static inline mp_hlimb_t factor_size_int(mp_size_t rn, mp_hlimb_t n) {
    /*
     使用类似组合数的思路来估计缓冲区大小。
    */
    mp_limb_t approx1 = rn * 8;
    lmmp_debug_assert(rn * 8 <= MP_HLIMB_MAX);
    mp_limb_t approx2 = lmmp_prime_size_(n);
    return approx1 < approx2 ? approx1 : approx2;
}

static inline mp_qlimb_t factor_size_short(mp_size_t rn) {
    mp_qlimb_t approx1 = rn * 8;
    lmmp_debug_assert(rn * 8 <= MP_QLIMB_MAX);
    return approx1;
}

static mp_size_t lmmp_odd_multinomial_ushort_(
          mp_ptr    restrict dst,
          mp_size_t           rn,
          mp_hlimb_t                 n,
    const mp_hlimb_t*     restrict   r,
          mp_hlimb_t                 m
) {
    if (n < ODD_FACTORIAL_SIZE) {
        lmmp_odd_nPr_ushort_(dst, rn, (mp_qlimb_t)n, (mp_qlimb_t)n);
        mp_limb_t t = 0;
        for (mp_hlimb_t i = 0; i < m; ++i) {
            lmmp_odd_nPr_ushort_(&t, 1, (mp_qlimb_t)r[i], (mp_qlimb_t)r[i]);
            dst[0] /= t;
        }
        return 1;
    } else {
        TEMP_DECL;
        mp_qlimb_t primen = lmmp_prime_cnt16_(n);
        mp_qlimb_t nfactors = factor_size_short(rn);
        nfactors = primen < nfactors ? primen : nfactors;
        fac_ptr restrict fac = TALLOC_TYPE(nfactors, fac_t);
        nfactors = 0;
        for (mp_qlimb_t i = 1; i < primen; ++i) {
            mp_qlimb_t p = prime_short_table[i];
            nfactors = count_factors(fac, nfactors, n, r, m, p);
        }

        rn = lmmp_factors_mul_ushort_(dst, rn, fac, nfactors);

        TEMP_FREE;
        return rn;
    }
}

static mp_size_t lmmp_odd_multinomial_uint_(mp_ptr restrict dst, mp_size_t rn, mp_hlimb_t n, const mp_hlimb_t* restrict r, mp_hlimb_t m) {
    lmmp_prime_int_table_init_(n);
    TEMP_DECL;
    mp_hlimb_t nfactors = factor_size_int(rn, n);
    fac_ptr restrict fac = TALLOC_TYPE(nfactors, fac_t);

    nfactors = 0;
    prime_cache_t cache;
    lmmp_prime_cache_init_(&cache, n);
    while (cache.is_end == 0) {
        lmmp_prime_cache_next_(&cache);
        for (mp_hlimb_t i = 0; i < cache.size; ++i) {
            nfactors = count_factors(fac, nfactors, n, r, m, cache.pp[i]);
        }
    }
    lmmp_prime_cache_free_(&cache);

    rn = lmmp_factors_mul_(dst, rn, fac, nfactors);

    TEMP_FREE;
    return rn;
}

#define MULTINOMIAL_SHORT_LIMIT (0xffff)
#define MULTINOMIAL_INT_LIMIT (0xffffffff)

mp_size_t lmmp_multinomial_(mp_ptr restrict dst, mp_size_t rn, mp_hlimb_t n, const mp_hlimb_t* restrict r, mp_hlimb_t m) {
    mp_size_t shl = n - lmmp_limb_popcnt_(n);
    for (mp_hlimb_t j = 0; j < m; ++j) {
        shl += lmmp_limb_popcnt_(r[j]);
        shl -= r[j];
    }
    mp_size_t shw = shl / LIMB_BITS;
    shl %= LIMB_BITS;
    lmmp_zero(dst, shw);
    if (n <= MULTINOMIAL_SHORT_LIMIT) {
        rn = lmmp_odd_multinomial_ushort_(dst + shw, rn - shw, n, r, m);
    } else {
        rn = lmmp_odd_multinomial_uint_(dst + shw, rn - shw, n, r, m);
    }

    if (shl > 0) {
        dst[shw + rn] = lmmp_shl_(dst + shw, dst + shw, rn, shl);
        rn += shw + 1;
        rn -= dst[rn - 1] == 0 ? 1 : 0;
    } else {
        rn += shw;
    }
    return rn;
}
