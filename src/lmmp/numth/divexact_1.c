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
#include "impl/lmmp_macro.h"
#include "lmmp/numth.h"
#include "mparam.h"

#if defined(LMMP_TUNE)
#include "tune/kernels.h"
#endif

#define BINVERT_SELF_CHECK(d, lo, hi) \
    LMMP_STATIC_ASSERT((u128)(d) * (((u128)(hi) << 64) | (u128)(lo)) == 1, #d ": inverse must satisfy d*inv == 1 mod B^2")

BINVERT_SELF_CHECK(3,                          BINVERT_3,             BINVERT_3_HI            );
BINVERT_SELF_CHECK(9,                          BINVERT_9,             BINVERT_9_HI            );
BINVERT_SELF_CHECK(15,                         BINVERT_15,            BINVERT_15_HI           );
BINVERT_SELF_CHECK(255,                        BINVERT_255,           BINVERT_255_HI          );
BINVERT_SELF_CHECK(2835,                       BINVERT_2835,          BINVERT_2835_HI         );
BINVERT_SELF_CHECK(42525,                      BINVERT_42525,         BINVERT_42525_HI        );
BINVERT_SELF_CHECK((mp_limb_t)255 * 182712915, BINVERT_255x182712915, BINVERT_255x182712915_HI);
BINVERT_SELF_CHECK((mp_limb_t)255 * 188513325, BINVERT_255x188513325, BINVERT_255x188513325_HI);
#undef BINVERT_SELF_CHECK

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
