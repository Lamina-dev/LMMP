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
// mp_limb_t lmmp_mod_1s_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);
//
//   numa=x0, na=x1, x=x2, cps=x3
//   cps: [bi, k, B1, B2, B3, B4, B5]

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_mod_1s_4p_
// ======================================
.globl ASM_GSYM(lmmp_mod_1s_4p_)
.p2align 2
ASM_GSYM(lmmp_mod_1s_4p_):
    cmp     x1, #1
    b.ne    L4p_ge2
    ldr     x5, [x0]
    udiv    x4, x5, x2
    msub    x0, x4, x2, x5
    ret

L4p_ge2:
    add     x4, x0, x1, lsl #3      // &numa[na]
    ldp     x5, x6, [x3, #16]       // B1, B2
    ldp     x7, x8, [x3, #32]       // B3, B4
    ldr     x9, [x3, #48]           // B5

    and     x12, x1, #3
    cbz     x12, L4p_head0
    cmp     x12, #2
    b.lo    L4p_head1
    b.eq    L4p_head2

    // na & 3 == 3
    ldp     x12, x13, [x4, #-24]!   // a0, a1
    ldr     x14, [x4, #16]          // a2
    mul     x10, x13, x5
    umulh   x11, x13, x5
    adds    x10, x10, x12
    adc     x11, x11, xzr
    mul     x12, x14, x6
    umulh   x13, x14, x6
    adds    x10, x10, x12
    adc     x11, x11, x13
    subs    x1, x1, #3
    b.eq    L4p_end
    b       L4p_loop

L4p_head0:
    ldp     x12, x13, [x4, #-32]!   // a0, a1
    ldp     x14, x15, [x4, #16]     // a2, a3
    mul     x10, x13, x5
    umulh   x11, x13, x5
    adds    x10, x10, x12
    adc     x11, x11, xzr
    mul     x12, x14, x6
    umulh   x13, x14, x6
    adds    x10, x10, x12
    adc     x11, x11, x13
    mul     x12, x15, x7
    umulh   x13, x15, x7
    adds    x10, x10, x12
    adc     x11, x11, x13
    subs    x1, x1, #4
    b.eq    L4p_end
    b       L4p_loop

L4p_head1:
    ldr     x10, [x4, #-8]!
    mov     x11, #0
    sub     x1, x1, #1
    b       L4p_loop

L4p_head2:
    ldp     x10, x11, [x4, #-16]!
    subs    x1, x1, #2
    b.eq    L4p_end

    .p2align 4
L4p_loop:
    ldp     x12, x13, [x4, #-32]!   // a0, a1
    ldp     x14, x15, [x4, #16]     // a2, a3
    mul     x16, x13, x5            // lo(a1 * B1)
    umulh   x17, x13, x5            // hi(a1 * B1)
    adds    x16, x16, x12           // + a0
    adc     x17, x17, xzr
    mul     x12, x14, x6            // lo(a2 * B2)
    umulh   x13, x14, x6            // hi(a2 * B2)
    adds    x16, x16, x12
    adc     x17, x17, x13
    mul     x12, x15, x7            // lo(a3 * B3)
    umulh   x13, x15, x7            // hi(a3 * B3)
    mul     x14, x10, x8            // lo(rl * B4)
    umulh   x15, x10, x8            // hi(rl * B4)
    mul     x0, x11, x9             // lo(rh * B5)
    umulh   x11, x11, x9            // hi(rh * B5)
    adds    x16, x16, x12
    adc     x17, x17, x13
    adds    x14, x14, x0
    adc     x15, x15, x11
    adds    x10, x16, x14           // rl
    adc     x11, x17, x15           // rh
    subs    x1, x1, #4
    b.ne    L4p_loop

L4p_end:
    mul     x6, x11, x5
    umulh   x7, x11, x5
    adds    x5, x6, x10
    adc     x6, x7, xzr             // [x6:x5] = rh * B1 + rl
    ldr     x7, [x3, #8]            // k >= 2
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
