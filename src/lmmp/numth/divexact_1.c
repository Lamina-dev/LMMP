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

#include <stdbool.h>

#include "impl/divexact.h"
#include "lmmp/numth.h"
#include "mparam.h"

#if defined(LMMP_TUNE)
#include "tune/kernels.h"
#endif

void lmmp_divexact_1_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_limb_t d, mp_limb_t dinv) {
    lmmp_param_assert(d % 2 == 1);
    lmmp_param_assert(dinv * d == 1);
    lmmp_param_assert(nn > 0);
    lmmp_debug_assert(dst != NULL && np != NULL);
    const bool use_residue = nn >= DIVEXACT_RESIDUE_THRESHOLD;
#if defined(LMMP_TUNE)
    lmmp_tune_divexact_1_used_residue = use_residue;
#endif
    if (use_residue) {
        /* 将 d*dinv = 1 + hi*B 提升为 d*[dinv_hi|dinv] = 1 (mod B^2)。 */
        const mp_limb_t dinv_hi = -_umul64to64hi_(d, dinv) * dinv;
        lmmp_divexact_residue_odd_1_(dst, np, nn, d, dinv, dinv_hi);
        return;
    }

    mp_limb_t c = 0;
    mp_limb_t l, s, lo, hi, q;
    mp_size_t i;
    for (i = 0; i < nn - 1; i++) {
        s = np[i];
        l = s - c;
        c = l > s;
        q = l * dinv;
        dst[i] = q;
        _umul64to128_(q, d, &lo, &hi);
        c += hi;
    }
    s = np[i];
    l = s - c;
    c = l > s;
    q = l * dinv;
    dst[i] = q;
    lmmp_debug_assert(c == 0);
}
