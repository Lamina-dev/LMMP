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
//  License along with this library.  If not, see
//  <https://www.gnu.org/licenses/>.
//
//  SPDX-License-Identifier: LGPL-3.0-or-later

//
// void lmmp_divexact_2_(mp_ptr dst, mp_srcptr np, mp_size_t nn, mp_srcptr dp, mp_srcptr dinv);
//
//   dst=x0, np=x1, nn=x2, dp=x3, dinv=x4

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_divexact_2_
// ======================================
.globl ASM_GSYM(lmmp_divexact_2_)
.p2align 2
ASM_GSYM(lmmp_divexact_2_):
    subs    x2, x2, #4
    ldp     x7, x8, [x4]                // i0, i1
    mov     x4, xzr                     // c1 = 0
    b.lo    Lsmall
    ldp     x5, x6, [x3]                // d0, d1
    mov     x3, xzr                     // c0 = 0
.p2align 4
Lloop:
    ldp     x9, x10, [x1], #16
    subs    x9, x9, x3
    sbcs    x10, x10, x4                // x10:x9 = l = s - c mod B^2
    cset    x11, lo                     // borrow from s - c
    mul     x12, x9, x7                 // q0
    umulh   x13, x9, x7
    madd    x13, x9, x8, x13
    madd    x13, x10, x7, x13           // q1
    stp     x12, x13, [x0], #16
    umulh   x14, x12, x5
    mul     x15, x12, x6
    umulh   x16, x12, x6
    adds    x15, x15, x14
    adc     x16, x16, x11               // x16:x15 = (q0*D >> 64) + borrow*B
    umulh   x17, x13, x5
    mul     x3, x13, x6
    umulh   x4, x13, x6
    cmp     x15, x10                    // carry from adding lo(q1*d0) to x15
    cinc    x17, x17, hi
    adds    x3, x3, x17
    adc     x4, x4, xzr
    adds    x3, x3, x16                 // x4:x3 = next carry
    adc     x4, x4, xzr
    subs    x2, x2, #2
    b.hs    Lloop
Ltail:
    ldr     x9, [x1]
    subs    x9, x9, x3
    tbnz    w2, #0, Ltail_odd
    mul     x12, x9, x7
    str     x12, [x0]
    ret
Ltail_odd:
    ldr     x10, [x1, #8]
    sbc     x10, x10, x4
    umulh   x13, x9, x7
    mul     x12, x9, x7
    madd    x13, x9, x8, x13
    madd    x13, x10, x7, x13
    stp     x12, x13, [x0]
    ret

Lsmall:
    mov     x3, xzr                     // c0 = 0
    b       Ltail

#ifdef __ELF__
.section .note.GNU-stack,"",%progbits
#endif
