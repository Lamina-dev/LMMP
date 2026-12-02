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
// void lmmp_divexact_residue_odd_1_(mp_ptr dst, mp_srcptr numa, mp_size_t na,
//                                   mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi);
// void lmmp_divexact_residue_1_(mp_ptr dst, mp_srcptr numa, mp_size_t na,
//                               mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi, unsigned shr);
//
//   dst=x0, numa=x1, na=x2, d=x3, dinv=x4, dinv_hi=x5, shr=w6

#include "lmmp_asm.h"

.text

// x10:x11 = ([x9:x8]-x7)*d^(-1) mod B^2.
.macro QUOTIENT
    umulh   x10, x8, x4
    mul     x11, x8, x4
    mul     x12, x9, x4
    madd    x10, x8, x5, x10
    add     x10, x10, x12                // x10:x11 = [x9:x8]*d^(-1) mod B^2
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x5, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
.endm

// ======================================
// lmmp_divexact_residue_odd_1_
// ======================================
.globl ASM_GSYM(lmmp_divexact_residue_odd_1_)
.p2align 2
ASM_GSYM(lmmp_divexact_residue_odd_1_):
    mov     x7, xzr
    subs    x2, x2, #4
    b.lo    Lodd_tail

.p2align 4
Lodd_loop:
    ldp     x8, x9, [x1], #16
    QUOTIENT
    mul     x12, x10, x3
    umulh   x7, x10, x3
    cmp     x9, x12
    cinc    x7, x7, lo
    stp     x11, x10, [x0], #16

    ldp     x8, x9, [x1], #16
    QUOTIENT
    mul     x12, x10, x3
    umulh   x7, x10, x3
    cmp     x9, x12
    cinc    x7, x7, lo
    stp     x11, x10, [x0], #16
    subs    x2, x2, #4
    b.hs    Lodd_loop

Lodd_tail:
    tbz     w2, #1, Lodd_one
    ldp     x8, x9, [x1], #16
    QUOTIENT
    stp     x11, x10, [x0], #16
    tbz     w2, #0, Lodd_done
    mul     x12, x10, x3
    umulh   x7, x10, x3
    cmp     x9, x12
    cinc    x7, x7, lo
Lodd_one:
    tbz     w2, #0, Lodd_done
    ldr     x8, [x1]
    sub     x8, x8, x7
    mul     x8, x8, x4
    str     x8, [x0]
Lodd_done:
    ret

// ======================================
// lmmp_divexact_residue_1_
// ======================================
.globl ASM_GSYM(lmmp_divexact_residue_1_)
.p2align 2
ASM_GSYM(lmmp_divexact_residue_1_):
    neg     w14, w6
    ldr     x15, [x1], #8
    mov     x7, xzr
    subs    x2, x2, #5
    b.lo    Lshift_tail

.p2align 4
Lshift_loop:
    ldp     x16, x17, [x1], #16
    lsr     x8, x15, x6
    lsl     x9, x16, x14
    orr     x8, x8, x9
    lsr     x9, x16, x6
    lsl     x16, x17, x14
    orr     x9, x9, x16
    mov     x15, x17
    QUOTIENT
    mul     x12, x10, x3
    umulh   x7, x10, x3
    cmp     x9, x12
    cinc    x7, x7, lo
    stp     x11, x10, [x0], #16

    ldp     x16, x17, [x1], #16
    lsr     x8, x15, x6
    lsl     x9, x16, x14
    orr     x8, x8, x9
    lsr     x9, x16, x6
    lsl     x16, x17, x14
    orr     x9, x9, x16
    mov     x15, x17
    QUOTIENT
    mul     x12, x10, x3
    umulh   x7, x10, x3
    cmp     x9, x12
    cinc    x7, x7, lo
    stp     x11, x10, [x0], #16
    subs    x2, x2, #4
    b.hs    Lshift_loop

Lshift_tail:
    add     x2, x2, #5
    cmp     x2, #2
    b.lo    Lshift_one
    b.eq    Lshift_two
    ldp     x16, x17, [x1], #16
    lsr     x8, x15, x6
    lsl     x9, x16, x14
    orr     x8, x8, x9
    lsr     x9, x16, x6
    lsl     x16, x17, x14
    orr     x9, x9, x16
    mov     x15, x17
    QUOTIENT
    mul     x12, x10, x3
    umulh   x7, x10, x3
    cmp     x9, x12
    cinc    x7, x7, lo
    stp     x11, x10, [x0], #16
    tbnz    w2, #0, Lshift_one
Lshift_two:
    ldr     x16, [x1]
    lsr     x8, x15, x6
    lsl     x9, x16, x14
    orr     x8, x8, x9
    lsr     x9, x16, x6
    QUOTIENT
    stp     x11, x10, [x0]
    ret
Lshift_one:
    lsr     x8, x15, x6
    sub     x8, x8, x7
    mul     x8, x8, x4
    str     x8, [x0]
    ret

#ifdef __ELF__
.section .note.GNU-stack,"",%progbits
#endif
