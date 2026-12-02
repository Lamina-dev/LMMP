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
// void lmmp_divexact_by3_(mp_ptr dst, mp_srcptr numa, mp_size_t na);
// void lmmp_divexact_by9_(mp_ptr dst, mp_srcptr numa, mp_size_t na);
// void lmmp_divexact_by15_(mp_ptr dst, mp_srcptr numa, mp_size_t na);
//
//   dst=x0, numa=x1, na=x2

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_divexact_by3_
// ======================================
.globl ASM_GSYM(lmmp_divexact_by3_)
.p2align 2
ASM_GSYM(lmmp_divexact_by3_):
    mov     x3, #0xAAAAAAAAAAAAAAAA
    mov     x4, #0xAAAAAAAAAAAAAAAA
    movk    x4, #0xAAAB
    adr     x5, Lby3_table
    add     x17, x5, #56
    add     x15, x5, #112
    mov     w6, #4
    mov     w16, #3
    subs    x2, x2, #2
    b.lo    Lby3_tail

.p2align 4
Lby3_loop:
    ldp     x8, x9, [x1], #16
    umulh   x10, x8, x4
    mul     x11, x8, x4
    umulh   x12, x9, x4
    mul     x13, x9, x4
    madd    x13, x8, x3, x13
    add     x13, x13, x10                // x13:x11 = [numa,2]*d^(-1) mod B^2

    lsr     x10, x10, #1
    lsr     x12, x12, #1
    msub    x8, x10, x16, x8             // s0 mod 3
    msub    x9, x12, x16, x9             // s1 mod 3
    add     w8, w8, w9
    ldr     x9, [x5, x6, lsl #3]
    ldr     x14, [x17, x6, lsl #3]
    ldr     x6, [x15, x6, lsl #3]        // 4 + c
    sub     w6, w6, w8
    subs    x11, x11, x9
    sbc     x13, x13, x14
    stp     x11, x13, [x0], #16
    subs    x2, x2, #2
    b.hs    Lby3_loop

Lby3_tail:
    tbz     w2, #0, Lby3_done
    ldr     x8, [x1]
    ldr     x9, [x5, x6, lsl #3]
    mul     x8, x8, x4
    sub     x8, x8, x9
    str     x8, [x0]
Lby3_done:
    ret

// x10:x11 = [numa,2]*d^(-1) mod B^2.
.macro PAIR_PRODUCT
    ldp     x8, x9, [x1], #16
    umulh   x10, x8, x4
    mul     x11, x8, x4
    mul     x12, x9, x4
    madd    x10, x8, x3, x10
    add     x10, x10, x12
.endm

// ======================================
// lmmp_divexact_by9_
// ======================================
.globl ASM_GSYM(lmmp_divexact_by9_)
.p2align 2
ASM_GSYM(lmmp_divexact_by9_):
    movz    x3, #0x38E3, lsl #48
    movk    x3, #0x8E38, lsl #32
    movk    x3, #0xE38E, lsl #16
    movk    x3, #0x38E3
    movz    x4, #0x8E38, lsl #48
    movk    x4, #0xE38E, lsl #32
    movk    x4, #0x38E3, lsl #16
    movk    x4, #0x8E39
    mov     w5, #9
    mov     x7, xzr
    subs    x2, x2, #4
    b.lo    Lby9_tail

.p2align 4
Lby9_loop:
    PAIR_PRODUCT
    mul     x12, x10, x5
    umulh   x14, x10, x5
    cmp     x9, x12
    cinc    x14, x14, lo                 // carry with c=0
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    // c' = (x14 - 2*c) mod 9; 8 == -1 (mod 9).
    sub     w15, w14, w7, lsl #1
    add     w15, w15, #18
    and     w7, w15, #7
    subs    w7, w7, w15, lsr #3
    add     w15, w7, #9
    csel    w7, w7, w15, hs
    stp     x11, x10, [x0], #16

    PAIR_PRODUCT
    mul     x12, x10, x5
    umulh   x14, x10, x5
    cmp     x9, x12
    cinc    x14, x14, lo                 // carry with c=0
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    // c' = (x14 - 2*c) mod 9; 8 == -1 (mod 9).
    sub     w15, w14, w7, lsl #1
    add     w15, w15, #18
    and     w7, w15, #7
    subs    w7, w7, w15, lsr #3
    add     w15, w7, #9
    csel    w7, w7, w15, hs
    stp     x11, x10, [x0], #16
    subs    x2, x2, #4
    b.hs    Lby9_loop

Lby9_tail:
    tbz     w2, #1, Lby9_one
    tbz     w2, #0, Lby9_two
    PAIR_PRODUCT
    mul     x12, x10, x5
    umulh   x14, x10, x5
    cmp     x9, x12
    cinc    x14, x14, lo                 // carry with c=0
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    // c' = (x14 - 2*c) mod 9; 8 == -1 (mod 9).
    sub     w15, w14, w7, lsl #1
    add     w15, w15, #18
    and     w7, w15, #7
    subs    w7, w7, w15, lsr #3
    add     w15, w7, #9
    csel    w7, w7, w15, hs
    stp     x11, x10, [x0], #16
Lby9_one:
    tbz     w2, #0, Lby9_done
    ldr     x8, [x1]
    sub     x8, x8, x7
    mul     x8, x8, x4
    str     x8, [x0]
Lby9_done:
    ret
Lby9_two:
    PAIR_PRODUCT
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    stp     x11, x10, [x0], #16
    ret

// ======================================
// lmmp_divexact_by15_
// ======================================
.globl ASM_GSYM(lmmp_divexact_by15_)
.p2align 2
ASM_GSYM(lmmp_divexact_by15_):
    mov     x3, #0xEEEEEEEEEEEEEEEE
    mov     x4, #0xEEEEEEEEEEEEEEEE
    movk    x4, #0xEEEF
    mov     w5, #15
    mov     x7, xzr
    subs    x2, x2, #4
    b.lo    Lby15_tail

.p2align 4
Lby15_loop:
    PAIR_PRODUCT
    mul     x12, x10, x5
    umulh   x14, x10, x5
    cmp     x9, x12
    cinc    x14, x14, lo                 // carry with c=0
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    // c' = (x14 + c) mod 15.
    add     w15, w14, w7
    subs    w7, w15, #15
    csel    w7, w7, w15, hs
    stp     x11, x10, [x0], #16

    PAIR_PRODUCT
    mul     x12, x10, x5
    umulh   x14, x10, x5
    cmp     x9, x12
    cinc    x14, x14, lo                 // carry with c=0
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    // c' = (x14 + c) mod 15.
    add     w15, w14, w7
    subs    w7, w15, #15
    csel    w7, w7, w15, hs
    stp     x11, x10, [x0], #16
    subs    x2, x2, #4
    b.hs    Lby15_loop

Lby15_tail:
    tbz     w2, #1, Lby15_one
    tbz     w2, #0, Lby15_two
    PAIR_PRODUCT
    mul     x12, x10, x5
    umulh   x14, x10, x5
    cmp     x9, x12
    cinc    x14, x14, lo                 // carry with c=0
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    // c' = (x14 + c) mod 15.
    add     w15, w14, w7
    subs    w7, w15, #15
    csel    w7, w7, w15, hs
    stp     x11, x10, [x0], #16
Lby15_one:
    tbz     w2, #0, Lby15_done
    ldr     x8, [x1]
    sub     x8, x8, x7
    mul     x8, x8, x4
    str     x8, [x0]
Lby15_done:
    ret
Lby15_two:
    PAIR_PRODUCT
    umulh   x13, x7, x4
    mul     x12, x7, x4
    madd    x13, x7, x3, x13
    subs    x11, x11, x12
    sbc     x10, x10, x13
    stp     x11, x10, [x0], #16
    ret

.p2align 3
Lby3_table:
    // c*d^(-1) mod B^2, low limbs followed by high limbs.
    .quad 0x5555555555555556, 0, 0xAAAAAAAAAAAAAAAB, 0x5555555555555556, 0, 0xAAAAAAAAAAAAAAAB, 0x5555555555555556
    .quad 0x5555555555555555, 0, 0xAAAAAAAAAAAAAAAA, 0x5555555555555555, 0, 0xAAAAAAAAAAAAAAAA, 0x5555555555555555
    .quad 6, 4, 5, 6, 4, 5, 6          // 4 + c

#ifdef __ELF__
.section .note.GNU-stack,"",%progbits
#endif
