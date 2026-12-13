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
#include "numth/is_prime.h"


/* dinv = ceil(2^64/n)。t < 2^64，商至多高估 1，只有回绕时 r >= n。 */
static inline ulong urem32_preinv(ulong t, ulong n, ulong dinv) {
    ulong q = _umul64to64hi_(t, dinv);
    ulong r = t - q * n;
    if (r >= n) r += n;
    return r;
}

static void powmod2b_u32(uint b, uint d, int ebits, uint n, ulong dinv, uint* py2, uint* pyb) {
    /* mr32 的最大值为 17，b^7 可以用 32 bit 精确表示。 */
    uint w[8];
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
    uint top = d >> bit;
    ulong x2 = urem32_preinv((ulong)1 << top, n, dinv);
    ulong xb = w[top >> 3];
    xb = urem32_preinv(xb * xb, n, dinv);
    xb = urem32_preinv(xb * xb, n, dinv);
    xb = urem32_preinv(xb * xb, n, dinv);
    xb = urem32_preinv(xb * w[top & 7], n, dinv);
    while (bit >= 3) {
        bit -= 3;
        uint k = (d >> bit) & 7;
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
        uint k = (d >> bit) & 1;
        x2 <<= k;
        if (x2 >= n) x2 -= n;
        if (k) xb = urem32_preinv(xb * b, n, dinv);
    }
    *py2 = (uint)x2;
    *pyb = (uint)xb;
}

static int sprp_check_u32(uint y, ulong t, uint n, ulong dinv) {
    if (y == 1 || y == n - 1)
        return 1;
    for (t--; t > 0; t--) {
        ulong v = y;
        v = urem32_preinv(v * v, n, dinv);
        y = (uint)v;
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

LMMP_NOINLINE bool lmmp_is_prime_uint_notrial_(uint n) {
    lmmp_param_assert(n > 2);
    lmmp_param_assert(n % 2 == 1);

    uint base = mr32[(n * 0x7DF1E311u) >> 26];
    ulong dinv = MP_ULONG_MAX / n + 1;
    ulong d;
    ulong t;
    ctz_shr_u64(d, n - 1, t);
    int ebits = lmmp_limb_bits_(d);

    uint y2, yb;
    powmod2b_u32(base, (uint)d, ebits, n, dinv, &y2, &yb);
    if (!sprp_check_u32(y2, t, n, dinv))
        return false;
    return sprp_check_u32(yb, t, n, dinv);
}

bool lmmp_is_prime_uint_(uint n) {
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
