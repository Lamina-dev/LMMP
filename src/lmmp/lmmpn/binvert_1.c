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
#include "impl/trialdiv.h"


/* from https://arxiv.org/abs/2204.04342 */

const mp_byte_t lmmp_binv_tab_[128] = {
    1,   171, 205, 183, 57,  163, 197, 239, 241, 27,  61,  167, 41,  19,  53,  223, 225, 139, 173, 151, 25,  131,
    165, 207, 209, 251, 29,  135, 9,   243, 21,  191, 193, 107, 141, 119, 249, 99,  133, 175, 177, 219, 253, 103,
    233, 211, 245, 159, 161, 75,  109, 87,  217, 67,  101, 143, 145, 187, 221, 71,  201, 179, 213, 127, 129, 43,
    77,  55,  185, 35,  69,  111, 113, 155, 189, 39,  169, 147, 181, 95,  97,  11,  45,  23,  153, 3,   37,  79,
    81,  123, 157, 7,   137, 115, 149, 63,  65,  235, 13,  247, 121, 227, 5,   47,  49,  91,  125, 231, 105, 83,
    117, 31,  33,  203, 237, 215, 89,  195, 229, 15,  17,  59,  93,  199, 73,  51,  85,  255};

void lmmp_binvert_ulong_x8_(mp_ptr dst, mp_srcptr src) {
    lmmp_param_assert(dst != NULL && src != NULL);
    mp_limb_t x0 = src[0], x1 = src[1], x2 = src[2], x3 = src[3];
    mp_limb_t x4 = src[4], x5 = src[5], x6 = src[6], x7 = src[7];
    lmmp_param_assert(((x0 & x1 & x2 & x3 & x4 & x5 & x6 & x7) & 1) == 1);

    mp_limb_t p01 = x0 * x1, p23 = x2 * x3, p45 = x4 * x5, p67 = x6 * x7;
    mp_limb_t p03 = p01 * p23, p47 = p45 * p67;
    mp_limb_t tot = p03 * p47;

    mp_limb_t inv = lmmp_binvert_1_inline_(tot);

    mp_limb_t i03 = inv * p47, i47 = inv * p03;
    mp_limb_t i01 = i03 * p23, i23 = i03 * p01;
    mp_limb_t i45 = i47 * p67, i67 = i47 * p45;

    dst[0] = i01 * x1;
    dst[1] = i01 * x0;
    dst[2] = i23 * x3;
    dst[3] = i23 * x2;
    dst[4] = i45 * x5;
    dst[5] = i45 * x4;
    dst[6] = i67 * x7;
    dst[7] = i67 * x6;
}
