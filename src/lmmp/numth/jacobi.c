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
#include "lmmp/numth.h"

int lmmp_jacobi_(mp_srcptr ap, mp_size_t an, mp_srcptr bp, mp_size_t bn) {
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

    mp_size_t min_n = (an < bn) ? an : bn;
    if (min_n >= JACOBI_HGCD_THRESHOLD) {
        return lmmp_jacobi_hgcd_(ap, an, bp, bn);
    }
    return lmmp_jacobi_lehmer_(ap, an, bp, bn);
}
