//  Copyright (C) 2026 HJimmyK (Jericho Knox)
//
//  This file is part of LMMP.
//
//  LMMP is free software: you can redistribute it and/or modify it
//  under the terms of the GNU Lesser General Public License as
//  published by the Free Software Foundation; either version 3 of
//  the License, or (at your option) any later version.
//
//  This library is distributed in the hope that it will be useful,
//  but WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU Lesser General Public License for more details.
//
//  You should have received a copy of the GNU Lesser General Public
//  License along with this library; if not, see
//  <https://www.gnu.org/licenses/>.
//
//  SPDX-License-Identifier: LGPL-3.0-or-later

//
// mp_limb_t lmmp_mod_1s_2p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);
//
//   numa=x0, na=x1, x=x2, cps=x3
//   cps: [bi, k, B1, B2, B3]

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_mod_1s_2p_
// ======================================
.globl ASM_GSYM(lmmp_mod_1s_2p_)
.p2align 2
ASM_GSYM(lmmp_mod_1s_2p_):
    cmp     x1, #1
    b.ne    L2p_ge2
    ldr     x5, [x0]
    udiv    x4, x5, x2
    msub    x0, x4, x2, x5
    ret

L2p_ge2:
    add     x4, x0, x1, lsl #3      // &numa[na]
    ldp     x5, x6, [x3, #16]       // B1, B2
    ldr     x7, [x3, #32]           // B3
    tbnz    x1, #0, L2p_odd

    ldp     x8, x9, [x4, #-16]!     // rl, rh
    subs    x1, x1, #2
    b.eq    L2p_end
    b       L2p_loop

L2p_odd:
    ldp     x10, x11, [x4, #-24]!   // a0, a1
    ldr     x12, [x4, #16]          // a2
    mul     x8, x11, x5
    umulh   x9, x11, x5
    adds    x8, x8, x10
    adc     x9, x9, xzr
    mul     x13, x12, x6
    umulh   x14, x12, x6
    adds    x8, x8, x13
    adc     x9, x9, x14
    subs    x1, x1, #3
    b.eq    L2p_end

    .p2align 4
L2p_loop:
    ldp     x10, x11, [x4, #-16]!   // a0, a1
    mul     x12, x11, x5            // lo(a1 * B1)
    umulh   x13, x11, x5            // hi(a1 * B1)
    mul     x14, x8, x6             // lo(rl * B2)
    umulh   x15, x8, x6             // hi(rl * B2)
    mul     x16, x9, x7             // lo(rh * B3)
    umulh   x17, x9, x7             // hi(rh * B3)
    adds    x12, x12, x10           // + a0
    adc     x13, x13, xzr
    adds    x14, x14, x16
    adc     x15, x15, x17
    adds    x8, x12, x14            // rl
    adc     x9, x13, x15            // rh
    subs    x1, x1, #2
    b.ne    L2p_loop

L2p_end:
    mul     x6, x9, x5
    umulh   x7, x9, x5
    adds    x5, x6, x8
    adc     x6, x7, xzr             // [x6:x5] = rh * B1 + rl
    ldr     x7, [x3, #8]            // k >= 1
    sub     x9, xzr, x7             // 64 - k
    lsl     x6, x6, x7
    lsr     x10, x5, x9
    orr     x6, x6, x10             // nh
    lsl     x5, x5, x7              // nl
    lsl     x2, x2, x7              // d = x << k

    ldr     x8, [x3]                // bi
    add     x9, x6, #1              // nh + 1
    mul     x10, x6, x8             // lo(nh * bi)
    umulh   x11, x6, x8             // hi(nh * bi)
    adds    x10, x10, x5            // ql
    adc     x11, x11, x9            // qh
    msub    x5, x11, x2, x5         // r = nl - qh * d
    cmp     x10, x5
    add     x9, x5, x2
    csel    x5, x9, x5, lo          // if (ql < r) r += d
    subs    x9, x5, x2
    csel    x5, x9, x5, hs          // if (r >= d) r -= d
    lsr     x0, x5, x7              // return r >> k
    ret
