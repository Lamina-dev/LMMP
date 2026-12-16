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

#include <stdalign.h>

#include "impl/inlines.h"
#include "impl/longlong.h"
#include "impl/prime_table.h"
#include "impl/trialdiv.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "prime/is_prime.h"
#include "prime/prime_ctx.h"


/* dinv = ceil(2^64/n)。t < 2^64，商至多高估 1，只有回绕时 r >= n。 */
static inline mp_limb_t urem32_preinv(mp_limb_t t, mp_limb_t n, mp_limb_t dinv) {
    mp_limb_t q = _umul64to64hi_(t, dinv);
    mp_limb_t r = t - q * n;
    if (r >= n) r += n;
    return r;
}

static void powmod2b_u32(mp_hlimb_t b, mp_hlimb_t d, int ebits, mp_hlimb_t n, mp_limb_t dinv, mp_hlimb_t* py2, mp_hlimb_t* pyb) {
    /* mr32 的最大值为 17，b^7 可以用 32 bit 精确表示。 */
    mp_hlimb_t w[8];
    w[0] = 1;
    w[1] = b;
    w[2] = b * b;
    w[3] = w[2] * b;
    w[4] = w[2] * w[2];
    w[5] = w[4] * b;
    w[6] = w[3] * w[3];
    w[7] = w[6] * b;
    /* 首窗至多 6 位，2^top 可直接表示。后续各窗并行推进两条幂链。 */
    int bit = ebits > 6 ? ebits - 6 : 0;
    mp_hlimb_t top = d >> bit;
    mp_limb_t x2 = urem32_preinv((mp_limb_t)1 << top, n, dinv);
    mp_limb_t xb = w[top >> 3];
    xb = urem32_preinv(xb * xb, n, dinv);
    xb = urem32_preinv(xb * xb, n, dinv);
    xb = urem32_preinv(xb * xb, n, dinv);
    xb = urem32_preinv(xb * w[top & 7], n, dinv);
    while (bit >= 3) {
        bit -= 3;
        mp_hlimb_t k = (d >> bit) & 7;
        for (int j = 0; j < 3; ++j) {
            x2 = urem32_preinv(x2 * x2, n, dinv);
            xb = urem32_preinv(xb * xb, n, dinv);
        }
        x2 = urem32_preinv(x2 << k, n, dinv);
        xb = urem32_preinv(xb * w[k], n, dinv);
    }
    while (bit-- > 0) {
        x2 = urem32_preinv(x2 * x2, n, dinv);
        xb = urem32_preinv(xb * xb, n, dinv);
        mp_hlimb_t k = (d >> bit) & 1;
        x2 <<= k;
        if (x2 >= n) x2 -= n;
        if (k) xb = urem32_preinv(xb * b, n, dinv);
    }
    *py2 = (mp_hlimb_t)x2;
    *pyb = (mp_hlimb_t)xb;
}

static int sprp_check_u32(mp_hlimb_t y, mp_limb_t t, mp_hlimb_t n, mp_limb_t dinv) {
    if (y == 1 || y == n - 1)
        return 1;
    for (t--; t > 0; t--) {
        mp_limb_t v = y;
        v = urem32_preinv(v * v, n, dinv);
        y = (mp_hlimb_t)v;
        if (y == n - 1) return 1;
        if (y == 1) return 0;
    }
    return 0;
}

/* 对齐，使得此表正好在一条缓存行中 */
alignas(64) static const unsigned char mr32[] = {
    5, 5, 11, 5, 7, 13, 5, 7, 11, 3, 3, 11,
    11, 15, 7, 5, 13, 11, 5, 7, 5, 5, 13, 3,
    7, 7, 15, 15, 11, 3, 5, 11, 13, 7, 5, 17,
    13, 5, 11, 7, 3, 5, 11, 15, 13, 15, 3, 3,
    7, 3, 7, 3, 7, 3, 15, 15, 5, 3, 13, 11,
    5, 3, 5, 5,
};

LMMP_STATIC_ASSERT(sizeof(mr32) == 64, "mr32 must match >> 26");

LMMP_NOINLINE bool lmmp_is_prime_uint_notrial_(mp_hlimb_t n) {
    lmmp_param_assert(n > 2);
    lmmp_param_assert(n % 2 == 1);

    mp_hlimb_t base = mr32[(n * 0x7DF1E311u) >> 26];
    mp_limb_t dinv = LIMB_MAX / n + 1;
    mp_limb_t d;
    mp_limb_t t;
    ctz_shr_u64(d, n - 1, t);
    int ebits = lmmp_limb_bits_(d);

    mp_hlimb_t y2, yb;
    powmod2b_u32(base, (mp_hlimb_t)d, ebits, n, dinv, &y2, &yb);
    if (!sprp_check_u32(y2, t, n, dinv))
        return false;
    return sprp_check_u32(yb, t, n, dinv);
}

bool lmmp_is_prime_uint_(mp_hlimb_t n) {
    if (n == 2)
        return true;
    if (n % 2 == 0 || n <= 1)
        return false;
    int judge = lmmp_is_prime_table_(n);
    if (judge == 0) {
        return false;
    } else if (judge == 1) {
        return true;
    }

    if (trial_div35711(n))
        return false;

    return lmmp_is_prime_uint_notrial_(n);
}

bool lmmp_is_prime_uint_ctx_(mp_hlimb_t n, lmmp_prime_ctx_t* ctx) {
    prime_ctx_enter_1_(ctx, (mp_limb_t)n);
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return false;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return true;
    }

    if (n == 2) {
        prime_ctx_record_proven_(ctx, false);
        return true;
    }
    if (n % 2 == 0 || n <= 1) {
        prime_ctx_record_composite_(ctx);
        return false;
    }

    int judge = lmmp_is_prime_table_(n);
    if (judge == 0) {
        prime_ctx_record_composite_(ctx);
        return false;
    } else if (judge == 1) {
        prime_ctx_record_proven_(ctx, false);
        return true;
    }

    if (prime_ctx_effective_sieved_(ctx) < 11) {
        if (trial_div35711(n)) {
            prime_ctx_record_composite_(ctx);
            return false;
        }
        prime_ctx_record_sieved_verified_(ctx, 11);
    }

    bool ok = lmmp_is_prime_uint_notrial_(n);
    if (ok)
        prime_ctx_record_proven_(ctx, false);
    else
        prime_ctx_record_composite_(ctx);
    return ok;
}
