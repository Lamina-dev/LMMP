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

/*
    ssa/ssa_inv 蝶形数据面融合内核的纯 C 实现。
    顺序流式访问，每 limb 恰好读写一次，不做 PART_SIZE 分块。
    差链补码化同 add_n_sub_n_: d = a + ~t + k, k0 = 1 - b, 借位 = 1 - k。
*/

#include "add_n_sub_n.h"
#include "impl/longlong.h"
#include "impl/mul_ssa.h"


mp_limb_t lmmp_ssa_ibfy_fused_(
    mp_ptr    numc,
    mp_ptr    numa,
    mp_ptr    numb,
    mp_size_t lenw,
    mp_size_t    w,
    mp_size_t  shr
) {
    const unsigned rshr = LIMB_BITS - shr;
    mp_limb_t acy = 0, bcy = 0;
    mp_limb_t cur = numb[0];

    /* 扫描 1: numc[lenw-w+i] = numa[lenw-w+i] + t, numa[lenw-w+i] -= t */
    {
        mp_limb_t ca = bcy, k = 1 - acy;
        for (mp_size_t i = 0; i < w; ++i) {
            mp_limb_t nx = (i + 1 < w) ? numb[i + 1] : numb[w];
            mp_limb_t t = (cur >> shr) | (nx << rshr);
            cur = nx;
            mp_limb_t a = numa[lenw - w + i];

            u128 s = (u128)a + t + ca;
            u128 d = (u128)a + ~t + k;
            numc[lenw - w + i] = (mp_limb_t)s;
            numa[lenw - w + i] = (mp_limb_t)d;
            ca = (mp_limb_t)(s >> LIMB_BITS);
            k = (mp_limb_t)(d >> LIMB_BITS);
        }
        bcy = ca;
        acy = 1 - k;
    }

    /* 扫描 2: numc[i] = numa[i] - t', numa[i] += t' */
    cur = numb[w];
    {
        mp_limb_t ca = acy, k = 1 - bcy;
        for (mp_size_t i = 0; i < lenw - w; ++i) {
            mp_limb_t nx = (i + 1 < lenw - w) ? numb[w + i + 1] : numb[lenw];
            mp_limb_t t = (cur >> shr) | (nx << rshr);
            cur = nx;
            mp_limb_t a = numa[i];

            u128 s = (u128)a + t + ca;
            u128 d = (u128)a + ~t + k;
            numa[i] = (mp_limb_t)s;
            numc[i] = (mp_limb_t)d;
            ca = (mp_limb_t)(s >> LIMB_BITS);
            k = (mp_limb_t)(d >> LIMB_BITS);
        }
        acy = ca;
        bcy = 1 - k;
    }

    return (acy << 1) | bcy;
}

void lmmp_ssa_bfy_fused_(
    mp_ptr     numc,
    mp_ptr     numa,
    mp_ptr     numb,
    mp_size_t  lenw,
    mp_size_t     w,
    mp_size_t   shl,
    mp_limb_t*  out
) {
    const unsigned rshl = LIMB_BITS - shl;
    mp_limb_t ca = 0, b = 0, prev = 0;

    /* 扫描 1: numc[w+j] = (numa[j] - numb[j]) << shl, numa[j] += numb[j] */
    for (mp_size_t j = 0; j < lenw - w; ++j) {
        mp_limb_t x = numa[j], y = numb[j];

        mp_limb_t u = x - y;
        mp_limb_t d = u - b;
        b = (u > x) + (d > u);

        u128 s = (u128)x + y + ca;
        numa[j] = (mp_limb_t)s;
        ca = (mp_limb_t)(s >> LIMB_BITS);

        numc[w + j] = (d << shl) | (prev >> rshl);
        prev = d;
    }

    {
        mp_limb_t shlcy = prev >> rshl;
        mp_limb_t adj = b << shl;
        out[0] = (shlcy >= adj) ? shlcy - adj : 0;
        out[1] = (shlcy >= adj) ? 0 : adj - shlcy;
    }
    b = 0;
    prev = 0;

    /* 扫描 2: numc[j] = (numb[lenw-w+j] - numa[lenw-w+j]) << shl, numa[lenw-w+j] += numb[lenw-w+j] */
    for (mp_size_t j = 0; j < w; ++j) {
        mp_limb_t x = numb[lenw - w + j], y = numa[lenw - w + j];

        mp_limb_t u = x - y;
        mp_limb_t d = u - b;
        b = (u > x) + (d > u);

        u128 s = (u128)x + y + ca;
        numa[lenw - w + j] = (mp_limb_t)s;
        ca = (mp_limb_t)(s >> LIMB_BITS);

        numc[j] = (d << shl) | (prev >> rshl);
        prev = d;
    }

    out[2] = prev >> rshl;
    out[3] = (ca << 1) | b;
}

mp_limb_t lmmp_ssa_bfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t lenw, mp_size_t w) {
    mp_size_t m = lenw - w;
    mp_limb_t first = add_n_sub_nc(numa, numc + w, numa, numb, m, 0, 0);
    /* 第二段反向相减，只延续加法进位。 */
    mp_limb_t last = add_n_sub_nc(numa + m, numc, numb + m, numa + m, w, first >> 1, 0);
    return ((first & 1) << 2) | last;
}

mp_limb_t lmmp_ssa_ibfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t lenw, mp_size_t w) {
    mp_size_t m = lenw - w;
    mp_limb_t first = add_n_sub_nc(numc + m, numa + m, numa + m, numb, w, 0, 0);
    /* 高段借位进入低段加法，高段进位进入低段减法。 */
    return add_n_sub_nc(numa, numc, numa, numb + w, m, first & 1, first >> 1);
}
