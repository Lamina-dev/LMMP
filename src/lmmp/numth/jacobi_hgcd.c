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

#include "mparam.h"
#include "impl/jacobi.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/gcd.h"

int lmmp_jacobi_hgcd_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
    lmmp_param_assert(ap != NULL && bp != NULL);
    lmmp_param_assert(an > 0 && bn > 0);
    lmmp_param_assert(ap[an - 1] != 0 && bp[bn - 1] != 0);
    lmmp_param_assert((bp[0] & 1) == 1);
    lmmp_param_assert(bn > 1 || bp[0] > 1);

    if (bn == 1) return (an == 1) ? lmmp_jacobi_11_(ap[0], bp[0]) : lmmp_jacobi_1_(ap, an, bp[0]);
    if (bn == 2) {
        return (an == 1) ? lmmp_jacobi_1n_(ap[0], bp, 2)
             : (an == 2) ? lmmp_jacobi_22_(ap, bp)
                         : lmmp_jacobi_2_(ap, an, bp);
    }
    if (an == 1) return lmmp_jacobi_1n_(ap[0], bp, bn);
    if (an == 2) return lmmp_jacobi_2n_(ap, bp, bn);

    mp_srcptr cur_a = ap, cur_b = bp;
    mp_size_t na = an, nb = bn;
    int sign = 0;
    mp_ptr pre0 = NULL;

    if (an >= 2 * bn || bn >= 2 * an) {
        mp_size_t stride = LMMP_MIN(an, bn) + 1;
        pre0 = TEMP_INDEPENDENT_TYPE(2 * stride, mp_limb_t);
        mp_ptr pre1 = pre0 + stride;
        int res = 0;
        if (lmmp_jacobi_prereduce_(&cur_a, &na, &cur_b, &nb, pre0, pre1, &sign, &res)) {
            lmmp_temp_free_independent(pre0);
            return res;
        }
    }

    mp_size_t cap = LMMP_MAX(na, nb) + 1;
    TEMP_DECL;
    mp_ptr wa = TALLOC_TYPE(2 * cap, mp_limb_t);
    mp_ptr wb = wa + cap;
    lmmp_copy(wa, cur_a, na);
    lmmp_copy(wb, cur_b, nb);
    lmmp_temp_free_independent(pre0);

    unsigned int jbits = lmmp_jacobi_bits_init_(wa[0], wb[0]) | (unsigned int)((sign & 2) << 3);
    if (na < nb) {
        LMMP_SWAP(wa, wb, mp_ptr);
        LMMP_SWAP(na, nb, mp_size_t);
        jbits = lmmp_jacobi_bits_swap_(jbits);
    } else if (na == nb) {
        int cmp = lmmp_cmp_(wa, wb, na);
        if (cmp == 0) {
            TEMP_FREE;
            return 0;
        }
        if (cmp < 0) {
            LMMP_SWAP(wa, wb, mp_ptr);
            jbits = lmmp_jacobi_bits_swap_(jbits);
        }
    }

    lmmp_zero(wb + nb, na - nb);
    mp_size_t cur = na;

    if (cur > HGCD_RECURSE_THRESHOLD) {
        lmmp_temp_marker_t scratch = {0};
        mp_size_t scsz = lmmp_hgcd_scratch_size_(cur);
        mp_ptr scbuf = lmmp_temp_alloc(&scratch, lmmp_alloc_bytes(scsz + 4 * (cur + 2), sizeof(mp_limb_t)));
        lmmp_hgcd_scratch_t sc = {scbuf, scsz, 0};
        mp_ptr mbuf = scbuf + scsz;

        do {
            lmmp_hgcd_matrix_t M;
            lmmp_gcd_matrix_init_buf_(&M, mbuf, cur + 2);
            int dtop = 1;
            mp_size_t nn = lmmp_hgcd_core_j_(&M, wa, wb, cur, &sc, &dtop, 0, &jbits);
            if (nn == 0 || nn >= cur) {
                break;
            }
            cur = nn;
            if (lmmp_zero_q_(wb, cur)) {
                break;
            }
            if (lmmp_cmp_(wa, wb, cur) < 0) {
                LMMP_SWAP(wa, wb, mp_ptr);
                jbits = lmmp_jacobi_bits_swap_(jbits);
            }
            lmmp_jacobi_bits_check_(jbits, wa[0], wb[0]);
        } while (cur >= JACOBI_HGCD_THRESHOLD && cur > HGCD_RECURSE_THRESHOLD);
        lmmp_temp_release(&scratch);
    }

    mp_size_t ra = lmmp_gcd_norm_(wa, cur);
    mp_size_t rb = lmmp_gcd_norm_(wb, cur);
    int res;
    if (rb <= 2) {
        res = lmmp_jacobi_finish_(wa, ra, wb, rb, jbits);
    } else {
        res = lmmp_jacobi_lehmer_core_(wa, ra, wb, rb, jbits);
    }
    TEMP_FREE;
    return res;
}
