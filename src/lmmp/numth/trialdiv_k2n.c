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
#include "impl/prime_table.h"
#include "impl/redc.h"
#include "lmmp/numth.h"
#include "numth/trialdiv_internal.h"


static inline mp_limb_t trialdiv_k2n_finish_(
    mp_limb_t r, const trialdiv_blk* b, mp_limb_t k0, mp_limb_t k1, int sign
) {
    const mp_limb_t t = b->t, dinv = b->dinv;
    mp_limb_t rem = mont1_redc((u128)r * k0, t, dinv);
    if (k1) {
        mp_limb_t r_next = mont1_mul(r, b->cps[3], t, dinv);
        mp_limb_t rem1 = mont1_redc((u128)r_next * k1, t, dinv);
        mp_limb_t diff = t - rem1;
        rem = (rem >= diff) ? (rem - diff) : (rem + rem1);
    }
    if (sign > 0) return (rem + 1 == t) ? 0 : (rem + 1);
    return (rem == 0) ? (t - 1) : (rem - 1);
}

static inline mp_limb_t trialdiv_k2n_blk_rem_(
    const trialdiv_blk* b, mp_bitcnt_t w, int wbits, mp_limb_t k0, mp_limb_t k1, int sign
) {
    const mp_limb_t t = b->t, dinv = b->dinv;
    mp_limb_t r;
    if (w == 0) {
        r = b->cps[2];
    } else {
        r = b->cps[3]; /* w 最高位为 1 -> 蒙域下的 B^1 */
        for (int bit = wbits - 2; bit >= 0; bit--) {
            r = mont1_mul(r, r, t, dinv);
            if ((w >> bit) & 1) r = mont1_mul(r, b->cps[3], t, dinv);
        }
    }
    return trialdiv_k2n_finish_(r, b, k0, k1, sign);
}

static inline bool trialdiv_blk_hit_(mp_limb_t rem, const trialdiv_blk* b, const trialdiv_gm64* gm) {
    if (rem == 0) return true;
    mp_limb_t hit = 0;
    for (mp_qlimb_t j = b->p0, e = (mp_qlimb_t)(b->p0 + b->pn); j < e; ++j)
        hit |= (mp_limb_t)(rem * gm[j].inv <= gm[j].bound);
    return hit != 0;
}

bool lmmp_trialdiv_k2n_pm1_(mp_limb_t k, mp_bitcnt_t n, int sign, mp_qlimb_t N) {
    lmmp_param_assert(k > 0 && n > 0 && (sign == 1 || sign == -1));

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1) return false;

    if (n >= 4) {
        static const mp_byte_t pow2_mod5[4] = {1, 2, 4, 3};
        mp_hlimb_t r3 = (mp_hlimb_t)(((k % 3) * ((n & 1) ? 2u : 1u) + (sign > 0 ? 1u : 2u)) % 3);
        if (r3 == 0) return true;
        mp_hlimb_t r5 = (mp_hlimb_t)(((k % 5) * pow2_mod5[n & 3] + (sign > 0 ? 1u : 4u)) % 5);
        if (r5 == 0) return true;
    }

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    mp_qlimb_t un = lmmp_trialdiv_prepare_blocks_(cnt, &blks, &gm);

    mp_bitcnt_t w = n >> 6;
    mp_bitcnt_t s = n & 63;
    mp_limb_t k0 = k << s;
    mp_limb_t k1 = s ? (k >> (64 - s)) : 0;
    int wbits = w ? (int)lmmp_limb_bits_(w) : 0;

    mp_qlimb_t i = 0;
    if (w >= 20) {
        for (; i + 1 < un; i += 2) {
            const trialdiv_blk* b0 = &blks[i];
            const trialdiv_blk* b1 = &blks[i + 1];
            const mp_limb_t t0 = b0->t, dinv0 = b0->dinv;
            const mp_limb_t t1 = b1->t, dinv1 = b1->dinv;
            mp_limb_t r0 = b0->cps[3];
            mp_limb_t r1 = b1->cps[3];
            for (int bit = wbits - 2; bit >= 0; bit--) {
                r0 = mont1_mul(r0, r0, t0, dinv0);
                r1 = mont1_mul(r1, r1, t1, dinv1);
                if ((w >> bit) & 1) {
                    r0 = mont1_mul(r0, b0->cps[3], t0, dinv0);
                    r1 = mont1_mul(r1, b1->cps[3], t1, dinv1);
                }
            }
            mp_limb_t rem0 = trialdiv_k2n_finish_(r0, b0, k0, k1, sign);
            mp_limb_t rem1 = trialdiv_k2n_finish_(r1, b1, k0, k1, sign);
            if (trialdiv_blk_hit_(rem0, b0, gm) || trialdiv_blk_hit_(rem1, b1, gm)) return true;
        }
    }
    for (; i < un; ++i) {
        mp_limb_t rem = trialdiv_k2n_blk_rem_(&blks[i], w, wbits, k0, k1, sign);
        if (trialdiv_blk_hit_(rem, &blks[i], gm)) return true;
    }
    return false;
}
