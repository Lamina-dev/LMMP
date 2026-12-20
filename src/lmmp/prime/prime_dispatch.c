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

#include "prime/is_prime.h"

int lmmp_prob_prime_(mp_srcptr np, mp_size_t nn) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 0);
    if (nn > 1) lmmp_param_assert(np[nn - 1] > 0);

    if (nn == 1) {
        return lmmp_is_prime_ulong_(np[0]) ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    if (nn == 2) {
        return lmmp_prob_prime_2_(np[0], np[1], NULL);
    }
    return lmmp_prob_prime_n_(np, nn, NULL);
}

int lmmp_prove_prime_(mp_srcptr np, mp_size_t nn) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 0);
    if (nn > 1) lmmp_param_assert(np[nn - 1] > 0);

    if (nn == 1) {
        return lmmp_is_prime_ulong_(np[0]) ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    if (nn == 2) {
        if ((np[0] & 1) == 0) {
            return LMMP_PRIME_COMPOSITE;
        }
        return lmmp_is_prime_2_(np[0], np[1], NULL) ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    return lmmp_prove_prime_n_(np, nn, NULL);
}
