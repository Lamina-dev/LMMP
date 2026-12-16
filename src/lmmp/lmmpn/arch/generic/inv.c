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

#include <mparam.h>

#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"


/* 归一化 9 位查表初值：round(0x80000 / (i + 1/2))，i = 256..511 */
static const mp_qlimb_t inv_1_tab[256] = {
    0x07fd, 0x07f5, 0x07ed, 0x07e5, 0x07dd, 0x07d5, 0x07ce, 0x07c6,
    0x07bf, 0x07b7, 0x07b0, 0x07a8, 0x07a1, 0x079a, 0x0792, 0x078b,
    0x0784, 0x077d, 0x0776, 0x076f, 0x0768, 0x0761, 0x075b, 0x0754,
    0x074d, 0x0747, 0x0740, 0x0739, 0x0733, 0x072c, 0x0726, 0x0720,
    0x0719, 0x0713, 0x070d, 0x0707, 0x0700, 0x06fa, 0x06f4, 0x06ee,
    0x06e8, 0x06e2, 0x06dc, 0x06d6, 0x06d1, 0x06cb, 0x06c5, 0x06bf,
    0x06ba, 0x06b4, 0x06ae, 0x06a9, 0x06a3, 0x069e, 0x0698, 0x0693,
    0x068d, 0x0688, 0x0683, 0x067d, 0x0678, 0x0673, 0x066e, 0x0669,
    0x0664, 0x065e, 0x0659, 0x0654, 0x064f, 0x064a, 0x0645, 0x0640,
    0x063c, 0x0637, 0x0632, 0x062d, 0x0628, 0x0624, 0x061f, 0x061a,
    0x0616, 0x0611, 0x060c, 0x0608, 0x0603, 0x05ff, 0x05fa, 0x05f6,
    0x05f1, 0x05ed, 0x05e9, 0x05e4, 0x05e0, 0x05dc, 0x05d7, 0x05d3,
    0x05cf, 0x05cb, 0x05c6, 0x05c2, 0x05be, 0x05ba, 0x05b6, 0x05b2,
    0x05ae, 0x05aa, 0x05a6, 0x05a2, 0x059e, 0x059a, 0x0596, 0x0592,
    0x058e, 0x058a, 0x0586, 0x0583, 0x057f, 0x057b, 0x0577, 0x0574,
    0x0570, 0x056c, 0x0568, 0x0565, 0x0561, 0x055e, 0x055a, 0x0556,
    0x0553, 0x054f, 0x054c, 0x0548, 0x0545, 0x0541, 0x053e, 0x053a,
    0x0537, 0x0534, 0x0530, 0x052d, 0x052a, 0x0526, 0x0523, 0x0520,
    0x051c, 0x0519, 0x0516, 0x0513, 0x050f, 0x050c, 0x0509, 0x0506,
    0x0503, 0x0500, 0x04fc, 0x04f9, 0x04f6, 0x04f3, 0x04f0, 0x04ed,
    0x04ea, 0x04e7, 0x04e4, 0x04e1, 0x04de, 0x04db, 0x04d8, 0x04d5,
    0x04d2, 0x04cf, 0x04cc, 0x04ca, 0x04c7, 0x04c4, 0x04c1, 0x04be,
    0x04bb, 0x04b9, 0x04b6, 0x04b3, 0x04b0, 0x04ad, 0x04ab, 0x04a8,
    0x04a5, 0x04a3, 0x04a0, 0x049d, 0x049b, 0x0498, 0x0495, 0x0493,
    0x0490, 0x048d, 0x048b, 0x0488, 0x0486, 0x0483, 0x0481, 0x047e,
    0x047c, 0x0479, 0x0477, 0x0474, 0x0472, 0x046f, 0x046d, 0x046a,
    0x0468, 0x0465, 0x0463, 0x0461, 0x045e, 0x045c, 0x0459, 0x0457,
    0x0455, 0x0452, 0x0450, 0x044e, 0x044b, 0x0449, 0x0447, 0x0444,
    0x0442, 0x0440, 0x043e, 0x043b, 0x0439, 0x0437, 0x0435, 0x0432,
    0x0430, 0x042e, 0x042c, 0x042a, 0x0428, 0x0425, 0x0423, 0x0421,
    0x041f, 0x041d, 0x041b, 0x0419, 0x0417, 0x0414, 0x0412, 0x0410,
    0x040e, 0x040c, 0x040a, 0x0408, 0x0406, 0x0404, 0x0402, 0x0400
};

LMMP_STATIC_ASSERT(sizeof(inv_1_tab) / sizeof(inv_1_tab[0]) == 256, "inv_1_tab must have 256 entries");

/* Moller-Granlund 算法 2：算 floor((B^2 - 1) / d) - B，要求 d >= B / 2。 */
static inline mp_limb_t inv_1_core(mp_limb_t d) {
    mp_limb_t d40 = (d >> 24) + 1;
    mp_limb_t v0 = inv_1_tab[(d >> 55) - 256];
    mp_limb_t v1 = (v0 << 11) - 1 - ((v0 * v0 * d40) >> 40);
    mp_limb_t v2 = (v1 << 13) + (((v1 << 60) - v1 * v1 * d40) >> 47);
    mp_limb_t d0 = d & 1;
    mp_limb_t d63 = (d >> 1) + d0;
    mp_limb_t t = (d0 ? (v2 >> 1) : 0) - v2 * d63;
    mp_limb_t v3 = (v2 << 31) + ((mp_limb_t)(((u128)t * v2) >> 64) >> 1);
    u128 p = (u128)v3 * d + d;
    return v3 - ((mp_limb_t)(p >> 64) + d);
}

mp_limb_t lmmp_inv_1_(mp_limb_t x) {
    lmmp_param_assert(x >= LIMB_B_2);
    return inv_1_core(x);
}

mp_limb_t lmmp_inv_2_1_(mp_limb_t xh, mp_limb_t xl) {
    lmmp_param_assert(xh >= LIMB_B_2);
    mp_limb_t m = inv_1_core(xh);

    if (xl > 0) {
        /* rem = -1 - m * xh (mod B)，故 ~rem = m * xh */
        mp_limb_t r = m * xh;
        r += xl;
        if (r < xl) {
            m--;
            if (r >= xh) {
                m--;
                r -= xh;
            }
            r -= xh;
        }
        mp_limb_t tl, th;
        _umul64to128_(xl, m, &tl, &th);
        r += th;
        if (r < th) {
            m--;
            m -= ((r > xh) | ((r == xh) & (tl > xl)));
        }
    }

    return m;
}

void lmmp_inv_1_x8_(mp_ptr dst, mp_srcptr src) {
    lmmp_param_assert(dst != NULL && src != NULL);
    for (int b = 0; b < 8; b += 4) {
        mp_limb_t m0 = src[b + 0], m1 = src[b + 1], m2 = src[b + 2], m3 = src[b + 3];
        lmmp_param_assert(m0 >= LIMB_B_2 && m1 >= LIMB_B_2 && m2 >= LIMB_B_2 && m3 >= LIMB_B_2);

        mp_limb_t d40_0 = (m0 >> 24) + 1, d40_1 = (m1 >> 24) + 1;
        mp_limb_t d40_2 = (m2 >> 24) + 1, d40_3 = (m3 >> 24) + 1;
        mp_limb_t v0_0 = inv_1_tab[(m0 >> 55) - 256], v0_1 = inv_1_tab[(m1 >> 55) - 256];
        mp_limb_t v0_2 = inv_1_tab[(m2 >> 55) - 256], v0_3 = inv_1_tab[(m3 >> 55) - 256];

        mp_limb_t v1_0 = (v0_0 << 11) - 1 - ((v0_0 * v0_0 * d40_0) >> 40);
        mp_limb_t v1_1 = (v0_1 << 11) - 1 - ((v0_1 * v0_1 * d40_1) >> 40);
        mp_limb_t v1_2 = (v0_2 << 11) - 1 - ((v0_2 * v0_2 * d40_2) >> 40);
        mp_limb_t v1_3 = (v0_3 << 11) - 1 - ((v0_3 * v0_3 * d40_3) >> 40);

        mp_limb_t v2_0 = (v1_0 << 13) + (((v1_0 << 60) - v1_0 * v1_0 * d40_0) >> 47);
        mp_limb_t v2_1 = (v1_1 << 13) + (((v1_1 << 60) - v1_1 * v1_1 * d40_1) >> 47);
        mp_limb_t v2_2 = (v1_2 << 13) + (((v1_2 << 60) - v1_2 * v1_2 * d40_2) >> 47);
        mp_limb_t v2_3 = (v1_3 << 13) + (((v1_3 << 60) - v1_3 * v1_3 * d40_3) >> 47);

        mp_limb_t t0 = ((m0 & 1) ? (v2_0 >> 1) : 0) - v2_0 * ((m0 >> 1) + (m0 & 1));
        mp_limb_t t1 = ((m1 & 1) ? (v2_1 >> 1) : 0) - v2_1 * ((m1 >> 1) + (m1 & 1));
        mp_limb_t t2 = ((m2 & 1) ? (v2_2 >> 1) : 0) - v2_2 * ((m2 >> 1) + (m2 & 1));
        mp_limb_t t3 = ((m3 & 1) ? (v2_3 >> 1) : 0) - v2_3 * ((m3 >> 1) + (m3 & 1));

        mp_limb_t v3_0 = (v2_0 << 31) + ((mp_limb_t)(((u128)t0 * v2_0) >> 64) >> 1);
        mp_limb_t v3_1 = (v2_1 << 31) + ((mp_limb_t)(((u128)t1 * v2_1) >> 64) >> 1);
        mp_limb_t v3_2 = (v2_2 << 31) + ((mp_limb_t)(((u128)t2 * v2_2) >> 64) >> 1);
        mp_limb_t v3_3 = (v2_3 << 31) + ((mp_limb_t)(((u128)t3 * v2_3) >> 64) >> 1);

        u128 p0 = (u128)v3_0 * m0 + m0;
        u128 p1 = (u128)v3_1 * m1 + m1;
        u128 p2 = (u128)v3_2 * m2 + m2;
        u128 p3 = (u128)v3_3 * m3 + m3;

        dst[b + 0] = v3_0 - ((mp_limb_t)(p0 >> 64) + m0);
        dst[b + 1] = v3_1 - ((mp_limb_t)(p1 >> 64) + m1);
        dst[b + 2] = v3_2 - ((mp_limb_t)(p2 >> 64) + m2);
        dst[b + 3] = v3_3 - ((mp_limb_t)(p3 >> 64) + m3);
    }
}
