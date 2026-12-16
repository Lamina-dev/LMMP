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
// mp_limb_t lmmp_mod_1_4p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);
//
//   numa=x0, na=x1, x=x2, cps=x3
//   cps: [bi, k, B1, B2, B3, B4, B5, B6]

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_mod_1_4p_
// ======================================
.globl ASM_GSYM(lmmp_mod_1_4p_)
.p2align 2
ASM_GSYM(lmmp_mod_1_4p_):
    cmp     x1, #1
    b.ne    L4pf_ge2
    ldr     x5, [x0]
    udiv    x4, x5, x2
    msub    x0, x4, x2, x5
    ret

L4pf_ge2:
    stp     x19, x20, [sp, #-16]!
    add     x4, x0, x1, lsl #3      // &numa[na]
    ldp     x5, x6, [x3, #16]       // B1, B2
    ldp     x7, x8, [x3, #32]       // B3, B4
    ldp     x9, x19, [x3, #48]      // B5, B6

    and     x13, x1, #3
    cbz     x13, L4pf_head0
    cmp     x13, #2
    b.lo    L4pf_head1
    b.eq    L4pf_head2

    // na & 3 == 3
    ldp     x13, x14, [x4, #-24]!   // a0, a1
    ldr     x15, [x4, #16]          // a2
    mul     x10, x14, x5
    umulh   x11, x14, x5
    adds    x10, x10, x13
    adc     x11, x11, xzr
    mul     x13, x15, x6
    umulh   x14, x15, x6
    adds    x10, x10, x13
    adcs    x11, x11, x14
    cset    x12, cs
    subs    x1, x1, #3
    b.eq    L4pf_end
    b       L4pf_loop

L4pf_head0:
    ldp     x13, x14, [x4, #-32]!   // a0, a1
    ldp     x15, x16, [x4, #16]     // a2, a3
    mul     x10, x14, x5
    umulh   x11, x14, x5
    adds    x10, x10, x13
    adc     x11, x11, xzr
    mul     x13, x15, x6
    umulh   x14, x15, x6
    adds    x10, x10, x13
    adcs    x11, x11, x14
    cset    x12, cs
    mul     x13, x16, x7
    umulh   x14, x16, x7
    adds    x10, x10, x13
    adcs    x11, x11, x14
    adc     x12, x12, xzr
    subs    x1, x1, #4
    b.eq    L4pf_end
    b       L4pf_loop

L4pf_head1:
    ldr     x10, [x4, #-8]!
    mov     x11, #0
    mov     x12, #0
    sub     x1, x1, #1
    b       L4pf_loop

L4pf_head2:
    ldp     x10, x11, [x4, #-16]!
    mov     x12, #0
    subs    x1, x1, #2
    b.eq    L4pf_end

    .p2align 4
L4pf_loop:
    ldp     x13, x14, [x4, #-32]!   // a0, a1
    ldp     x15, x16, [x4, #16]     // a2, a3
    mul     x0, x14, x5             // lo(a1 * B1)
    umulh   x17, x14, x5            // hi(a1 * B1)
    adds    x0, x0, x13             // + a0
    adc     x17, x17, xzr
    mul     x13, x15, x6            // lo(a2 * B2)
    umulh   x14, x15, x6            // hi(a2 * B2)
    adds    x0, x0, x13
    adcs    x17, x17, x14
    cset    x20, cs
    mul     x13, x16, x7            // lo(a3 * B3)
    umulh   x14, x16, x7            // hi(a3 * B3)
    adds    x0, x0, x13
    adcs    x17, x17, x14
    adc     x20, x20, xzr

    mul     x13, x10, x8            // lo(r0 * B4)
    umulh   x14, x10, x8            // hi(r0 * B4)
    mul     x15, x11, x9            // lo(r1 * B5)
    umulh   x16, x11, x9            // hi(r1 * B5)
    mul     x10, x12, x19           // lo(r2 * B6)
    umulh   x11, x12, x19           // hi(r2 * B6)

    adds    x0, x0, x13
    adcs    x17, x17, x14
    adc     x20, x20, xzr
    adds    x10, x10, x15
    adcs    x11, x11, x16
    cset    x15, cs
    adds    x10, x0, x10            // new r0
    adcs    x11, x17, x11           // new r1
    adc     x12, x20, x15           // new r2
    subs    x1, x1, #4
    b.ne    L4pf_loop

L4pf_end:
    mul     x13, x11, x5            // lo(r1 * B1)
    umulh   x14, x11, x5            // hi(r1 * B1)
    adds    x13, x13, x10           // + r0
    adc     x14, x14, xzr
    mul     x15, x12, x6            // lo(r2 * B2)
    umulh   x16, x12, x6            // hi(r2 * B2)
    adds    x10, x13, x15
    adcs    x11, x14, x16
    b.cc    L4pf_norm
    adds    x10, x10, x6
    adcs    x11, x11, xzr
    b.cc    L4pf_norm
    adds    x10, x10, x6
    adc     x11, x11, xzr

L4pf_norm:
    ldr     x7, [x3, #8]            // k
    cbz     x7, L4pf_k0
    sub     x9, xzr, x7             // 64 - k
    lsl     x11, x11, x7
    lsr     x13, x10, x9
    orr     x11, x11, x13           // nh
    lsl     x10, x10, x7            // nl
    lsl     x2, x2, x7              // d = x << k

L4pf_k0:
    subs    x13, x11, x2
    csel    x11, x13, x11, hs       // if (nh >= d) nh -= d

    ldr     x8, [x3]                // bi
    add     x9, x11, #1             // nh + 1
    mul     x12, x11, x8            // lo(nh * bi)
    umulh   x13, x11, x8            // hi(nh * bi)
    adds    x12, x12, x10           // ql
    adc     x13, x13, x9            // qh
    msub    x10, x13, x2, x10       // r = nl - qh * d
    cmp     x12, x10
    add     x9, x10, x2
    csel    x10, x9, x10, lo        // if (ql < r) r += d
    subs    x9, x10, x2
    csel    x10, x9, x10, hs        // if (r >= d) r -= d
    lsr     x0, x10, x7             // return r >> k
    ldp     x19, x20, [sp], #16
    ret
