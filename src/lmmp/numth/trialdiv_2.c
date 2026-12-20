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

#include "impl/prime_table.h"
#include "impl/redc.h"
#include "lmmp/numth.h"
#include "numth/trialdiv_internal.h"


bool lmmp_trialdiv_2_range_(mp_limb_t lo, mp_limb_t hi, mp_qlimb_t start_pi, mp_qlimb_t N) {
    lmmp_param_assert(hi > 0);
    lmmp_param_assert(start_pi >= 1);

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1 || start_pi >= cnt) return false;

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    mp_qlimb_t un = lmmp_trialdiv_prepare_blocks_(cnt, &blks, &gm);

    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &blks[i];
        mp_qlimb_t e = (mp_qlimb_t)(b->p0 + b->pn);
        if (e <= start_pi) continue;
        mp_qlimb_t j = b->p0 >= start_pi ? b->p0 : start_pi;
        /* 两次单 limb 蒙域约减算出 r ≡ n * B^(-2) (mod t)，与 t 互素故 p|r ⟺ p|n */
        mp_limb_t r0 = mont1_redc((u128)lo, b->t, b->dinv);
        mp_limb_t r = mont1_redc((u128)hi + r0, b->t, b->dinv);
        mp_limb_t hit = 0;
        for (; j < e; ++j)
            hit |= (mp_limb_t)(r * gm[j].inv <= gm[j].bound);
        if (hit) return true;
    }
    return false;
}

void lmmp_trialdiv_2_extract_(mp_ptr restrict q, mp_ptr restrict F, mp_qlimb_t N) {
    lmmp_param_assert(q != NULL && F != NULL);
    lmmp_param_assert((q[0] | q[1]) != 0 && (q[0] & 1) == 1);

    mp_limb_t q0 = q[0], q1 = q[1];
    mp_limb_t f0 = F[0], f1 = F[1];
    if (f1 > q1 || (f1 == q1 && f0 >= q0)) return;

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1) return;

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    mp_qlimb_t un = lmmp_trialdiv_prepare_blocks_(cnt, &blks, &gm);

    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &blks[i];
        mp_limb_t r = mont1_redc((u128)q0, b->t, b->dinv);
        if (q1 != 0) r = mont1_redc((u128)q1 + r, b->t, b->dinv);

        mp_qlimb_t j = b->p0, e = (mp_qlimb_t)(b->p0 + b->pn);
        mp_limb_t hit = 0;
        for (mp_qlimb_t k = j; k < e; ++k)
            hit |= (mp_limb_t)(r * gm[k].inv <= gm[k].bound);
        if (!hit) continue;

        /* 块内已除尽前面素数后，其余素数与前面素数互素，故块初余数 r 对余下素数仍保持整除性 */
        for (; j < e; ++j) {
            if (r * gm[j].inv > gm[j].bound) continue;
            mp_limb_t p = prime_short_table[j];
            mp_limb_t inv = gm[j].inv;
            mp_limb_t bound = gm[j].bound;
            for (;;) {
                if (q1 == 0) {
                    mp_limb_t x0 = q0 * inv;
                    if (x0 > bound) break;
                    q0 = x0;
                } else {
                    mp_limb_t x0 = q0 * inv;
                    mp_limb_t c0 = (mp_limb_t)(((u128)x0 * p) >> 64);
                    if (q1 < c0) break;
                    mp_limb_t x1 = (q1 - c0) * inv;
                    if (x1 > bound) break;
                    q0 = x0;
                    q1 = x1;
                }
                u128 f = (((u128)f1 << 64) | f0) * p;
                f0 = (mp_limb_t)f;
                f1 = (mp_limb_t)(f >> 64);
            }
            if (f1 > q1 || (f1 == q1 && f0 >= q0)) {
                q[0] = q0;
                q[1] = q1;
                F[0] = f0;
                F[1] = f1;
                return;
            }
        }
    }
    q[0] = q0;
    q[1] = q1;
    F[0] = f0;
    F[1] = f1;
}
