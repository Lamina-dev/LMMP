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
// mp_limb_t lmmp_ssa_ibfy_fused_(mp_ptr numc, mp_ptr numa, mp_ptr numb,
//                                mp_size_t lenw, mp_size_t w, mp_size_t shr);
// void lmmp_ssa_bfy_fused_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t lenw,
//                          mp_size_t w, mp_size_t shl, mp_limb_t* out);
// mp_limb_t lmmp_ssa_bfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb,
//                                 mp_size_t lenw, mp_size_t w);
// mp_limb_t lmmp_ssa_ibfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb,
//                                  mp_size_t lenw, mp_size_t w);
//
//   aligned:    numc=x0, numa=x1, numb=x2, lenw=x3, w=x4
//   ibfy_fused: numc=x0, numa=x1, numb=x2, lenw=x3, w=x4, shr=x5
//   bfy_fused:  numc=x0, numa=x1, numb=x2, lenw=x3, w=x4, shl=x5, out=x6

#include "lmmp_asm.h"

.text

// Shift cur = (cur >> x8) | (nxt << x9).
.macro IBFY_SHR1 cur, nxt
    lsr     \cur, \cur, x8
    lsl     x12, \nxt, x9
    orr     \cur, \cur, x12
.endm

.macro IBFY_SHR4 r0, r1, r2, r3, peek
    IBFY_SHR1 \r0, \r1
    IBFY_SHR1 \r1, \r2
    IBFY_SHR1 \r2, \r3
    IBFY_SHR1 \r3, \peek
.endm

.macro IBFY_STORE_PAIR a, b, is_numc, off
.if \is_numc
    stp     \a, \b, [x0], #16
.else
    stp     \a, \b, [x1, #-\off]
.endif
.endm

.macro IBFY_STORE_ONE a, is_numc
.if \is_numc
    str     \a, [x0], #8
.else
    str     \a, [x1, #-8]
.endif
.endm

// x8=shr, x9=64-shr, x10=sum carry, x11=diff borrow, x28=peek.
.macro IBFY_SCAN len, sum_is_numc, diff_is_numc
    lsr     x24, \len, #3
    and     x25, \len, #7
    cbz     x24, 2f
.p2align 4
1:
    ldp     x4, x5, [x1], #16
    ldp     x6, x7, [x1], #16
    ldp     x17, x19, [x1], #16
    ldp     x20, x21, [x1], #16
    ldp     x13, x14, [x2], #16
    ldp     x15, x16, [x2], #16
    ldp     x22, x23, [x2], #16
    ldp     x26, x27, [x2], #16
    ldr     x28, [x2]
    IBFY_SHR4 x13, x14, x15, x16, x22
    IBFY_SHR4 x22, x23, x26, x27, x28

    cmp     x10, #1
    adcs    x12, x4, x13
    adcs    x3, x5, x14
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 64
    adcs    x12, x6, x15
    adcs    x3, x7, x16
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 48
    adcs    x12, x17, x22
    adcs    x3, x19, x23
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 32
    adcs    x12, x20, x26
    adcs    x3, x21, x27
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 16
    cset    x10, cs

    cmp     xzr, x11
    sbcs    x4, x4, x13
    sbcs    x5, x5, x14
    IBFY_STORE_PAIR x4, x5, \diff_is_numc, 64
    sbcs    x6, x6, x15
    sbcs    x7, x7, x16
    IBFY_STORE_PAIR x6, x7, \diff_is_numc, 48
    sbcs    x17, x17, x22
    sbcs    x19, x19, x23
    IBFY_STORE_PAIR x17, x19, \diff_is_numc, 32
    sbcs    x20, x20, x26
    sbcs    x21, x21, x27
    IBFY_STORE_PAIR x20, x21, \diff_is_numc, 16
    cset    x11, cc

    subs    x24, x24, #1
    b.ne    1b
2:
    tbz     x25, #2, 3f
    ldp     x4, x5, [x1], #16
    ldp     x6, x7, [x1], #16
    ldp     x13, x14, [x2], #16
    ldp     x15, x16, [x2], #16
    ldr     x28, [x2]
    IBFY_SHR4 x13, x14, x15, x16, x28
    cmp     x10, #1
    adcs    x12, x4, x13
    adcs    x3, x5, x14
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 32
    adcs    x12, x6, x15
    adcs    x3, x7, x16
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 16
    cset    x10, cs
    cmp     xzr, x11
    sbcs    x4, x4, x13
    sbcs    x5, x5, x14
    IBFY_STORE_PAIR x4, x5, \diff_is_numc, 32
    sbcs    x6, x6, x15
    sbcs    x7, x7, x16
    IBFY_STORE_PAIR x6, x7, \diff_is_numc, 16
    cset    x11, cc
3:
    tbz     x25, #1, 4f
    ldp     x4, x5, [x1], #16
    ldp     x13, x14, [x2], #16
    ldr     x28, [x2]
    IBFY_SHR1 x13, x14
    IBFY_SHR1 x14, x28
    cmp     x10, #1
    adcs    x12, x4, x13
    adcs    x3, x5, x14
    IBFY_STORE_PAIR x12, x3, \sum_is_numc, 16
    cset    x10, cs
    cmp     xzr, x11
    sbcs    x4, x4, x13
    sbcs    x5, x5, x14
    IBFY_STORE_PAIR x4, x5, \diff_is_numc, 16
    cset    x11, cc
4:
    tbz     x25, #0, 5f
    ldp     x13, x14, [x2]
    add     x2, x2, #8
    ldr     x4, [x1], #8
    IBFY_SHR1 x13, x14
    cmp     x10, #1
    adcs    x12, x4, x13
    IBFY_STORE_ONE x12, \sum_is_numc
    cset    x10, cs
    cmp     xzr, x11
    sbcs    x4, x4, x13
    IBFY_STORE_ONE x4, \diff_is_numc
    cset    x11, cc
5:
.endm

// Shift pair (d0, d1) with prev into numc [x0]+.
.macro BFY_SHL_PAIR d0, d1, prev, t0, t1
    lsl     \t0, \d0, x8
    lsr     x3, \prev, x9
    orr     \t0, \t0, x3
    lsl     \t1, \d1, x8
    lsr     x3, \d0, x9
    orr     \t1, \t1, x3
    stp     \t0, \t1, [x0], #16
.endm

// x8=shl, x9=64-shl, x10=sum carry, x11=diff borrow, x12=prev.
.macro BFY_SCAN lhs, rhs, len
    lsr     x24, \len, #3
    cbz     x24, 2f
.p2align 4
1:
    ldp     x4, x5, [\lhs], #16
    ldp     x6, x7, [\lhs], #16
    ldp     x19, x20, [\lhs], #16
    ldp     x21, x22, [\lhs], #16
    ldp     x13, x14, [\rhs], #16
    ldp     x15, x16, [\rhs], #16
    ldp     x23, x26, [\rhs], #16
    ldp     x27, x28, [\rhs], #16

    cmp     x10, #1
    adcs    x3, x4, x13
    adcs    x17, x5, x14
    stp     x3, x17, [x1, #-64]
    adcs    x3, x6, x15
    adcs    x17, x7, x16
    stp     x3, x17, [x1, #-48]
    adcs    x3, x19, x23
    adcs    x17, x20, x26
    stp     x3, x17, [x1, #-32]
    adcs    x3, x21, x27
    adcs    x17, x22, x28
    stp     x3, x17, [x1, #-16]
    cset    x10, cs

    cmp     xzr, x11
    sbcs    x4, x4, x13
    sbcs    x5, x5, x14
    sbcs    x6, x6, x15
    sbcs    x7, x7, x16
    sbcs    x19, x19, x23
    sbcs    x20, x20, x26
    sbcs    x21, x21, x27
    sbcs    x22, x22, x28
    cset    x11, cc

    BFY_SHL_PAIR x4, x5, x12, x13, x14
    BFY_SHL_PAIR x6, x7, x5, x15, x16
    BFY_SHL_PAIR x19, x20, x7, x13, x14
    BFY_SHL_PAIR x21, x22, x20, x15, x16
    mov     x12, x22
    subs    x24, x24, #1
    b.ne    1b
2:
    tbz     \len, #2, 3f
    ldp     x4, x5, [\lhs], #16
    ldp     x6, x7, [\lhs], #16
    ldp     x13, x14, [\rhs], #16
    ldp     x15, x16, [\rhs], #16
    cmp     x10, #1
    adcs    x3, x4, x13
    adcs    x17, x5, x14
    stp     x3, x17, [x1, #-32]
    adcs    x3, x6, x15
    adcs    x17, x7, x16
    stp     x3, x17, [x1, #-16]
    cset    x10, cs
    cmp     xzr, x11
    sbcs    x4, x4, x13
    sbcs    x5, x5, x14
    sbcs    x6, x6, x15
    sbcs    x7, x7, x16
    cset    x11, cc
    BFY_SHL_PAIR x4, x5, x12, x13, x14
    BFY_SHL_PAIR x6, x7, x5, x15, x16
    mov     x12, x7
3:
    tbz     \len, #1, 4f
    ldp     x4, x5, [\lhs], #16
    ldp     x13, x14, [\rhs], #16
    cmp     x10, #1
    adcs    x3, x4, x13
    adcs    x17, x5, x14
    stp     x3, x17, [x1, #-16]
    cset    x10, cs
    cmp     xzr, x11
    sbcs    x4, x4, x13
    sbcs    x5, x5, x14
    cset    x11, cc
    BFY_SHL_PAIR x4, x5, x12, x13, x14
    mov     x12, x5
4:
    tbz     \len, #0, 5f
    ldr     x4, [\lhs], #8
    ldr     x13, [\rhs], #8
    cmp     x10, #1
    adcs    x3, x4, x13
    str     x3, [x1, #-8]
    cset    x10, cs
    cmp     xzr, x11
    sbcs    x4, x4, x13
    cset    x11, cc
    lsl     x13, x4, x8
    lsr     x3, x12, x9
    orr     x13, x13, x3
    str     x13, [x0], #8
    mov     x12, x4
5:
.endm

// Fixed-offset 4-limb step for two-pass aligned tiles (zero callee-saved spills).
.macro ALIGNED_STEP4 is_add, lhs, rhs, dst, off
    ldp     x8, x9, [\lhs, #\off]
    ldp     x12, x13, [\rhs, #\off]
    ldp     x10, x11, [\lhs, #(\off + 16)]
    ldp     x14, x15, [\rhs, #(\off + 16)]
.if \is_add
    adcs    x8, x8, x12
    adcs    x9, x9, x13
    stp     x8, x9, [\dst, #\off]
    adcs    x10, x10, x14
    adcs    x11, x11, x15
    stp     x10, x11, [\dst, #(\off + 16)]
.else
    sbcs    x8, x8, x12
    sbcs    x9, x9, x13
    stp     x8, x9, [\dst, #\off]
    sbcs    x10, x10, x14
    sbcs    x11, x11, x15
    stp     x10, x11, [\dst, #(\off + 16)]
.endif
.endm

.macro ALIGNED_PASS is_add, lhs, rhs, dst, flag, nquads
.if \is_add
    cmp     \flag, #1
.else
    cmp     xzr, \flag
.endif
.if \nquads == 4
.irp off, 0, 32, 64, 96
    ALIGNED_STEP4 \is_add, \lhs, \rhs, \dst, \off
.endr
.else
.irp off, 0, 32
    ALIGNED_STEP4 \is_add, \lhs, \rhs, \dst, \off
.endr
.endif
.if \is_add
    cset    \flag, cs
.else
    cset    \flag, cc
.endif
.endm

// Two-pass 16-limb fixed-offset tile + 8/4/2/1 branchless tail.
// Pass 1 writes numc before Pass 2 overwrites numa.
.macro ALIGNED_SCAN lhs, rhs, sum, diff, first_is_add
    lsr     x16, x3, #4
    cbz     x16, 2f
.p2align 4
1:
.if \first_is_add
    ALIGNED_PASS 1, \lhs, \rhs, \sum, x6, 4
    ALIGNED_PASS 0, \lhs, \rhs, \diff, x7, 4
.else
    ALIGNED_PASS 0, \lhs, \rhs, \diff, x7, 4
    ALIGNED_PASS 1, \lhs, \rhs, \sum, x6, 4
.endif
    add     x0, x0, #128
    add     x1, x1, #128
    add     x2, x2, #128
    sub     x16, x16, #1
    cbnz    x16, 1b
2:
    tbz     x3, #3, 3f
.if \first_is_add
    ALIGNED_PASS 1, \lhs, \rhs, \sum, x6, 2
    ALIGNED_PASS 0, \lhs, \rhs, \diff, x7, 2
.else
    ALIGNED_PASS 0, \lhs, \rhs, \diff, x7, 2
    ALIGNED_PASS 1, \lhs, \rhs, \sum, x6, 2
.endif
    add     x0, x0, #64
    add     x1, x1, #64
    add     x2, x2, #64
3:
    tbz     x3, #2, 4f
    ldp     x8, x9, [\lhs]
    ldp     x12, x13, [\rhs]
    ldp     x10, x11, [\lhs, #16]
    ldp     x14, x15, [\rhs, #16]
    add     x2, x2, #32
    cmp     x6, #1
    adcs    x16, x8, x12
    adcs    x17, x9, x13
    stp     x16, x17, [\sum], #16
    adcs    x16, x10, x14
    adcs    x17, x11, x15
    stp     x16, x17, [\sum], #16
    cset    x6, cs
    cmp     xzr, x7
    sbcs    x8, x8, x12
    sbcs    x9, x9, x13
    stp     x8, x9, [\diff], #16
    sbcs    x10, x10, x14
    sbcs    x11, x11, x15
    stp     x10, x11, [\diff], #16
    cset    x7, cc
4:
    tbz     x3, #1, 5f
    ldp     x8, x9, [\lhs]
    ldp     x12, x13, [\rhs]
    add     x2, x2, #16
    cmp     x6, #1
    adcs    x16, x8, x12
    adcs    x17, x9, x13
    cset    x6, cs
    cmp     xzr, x7
    sbcs    x8, x8, x12
    sbcs    x9, x9, x13
    cset    x7, cc
    stp     x16, x17, [\sum], #16
    stp     x8, x9, [\diff], #16
5:
    tbz     x3, #0, 6f
    ldr     x8, [\lhs]
    ldr     x12, [\rhs]
    add     x2, x2, #8
    cmp     x6, #1
    adcs    x16, x8, x12
    cset    x6, cs
    cmp     xzr, x7
    sbcs    x8, x8, x12
    cset    x7, cc
    str     x16, [\sum], #8
    str     x8, [\diff], #8
6:
.endm

// ======================================
// lmmp_ssa_ibfy_fused_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_ibfy_fused_)
.p2align 4
ASM_GSYM(lmmp_ssa_ibfy_fused_):
    sub     sp, sp, #96
    stp     x19, x20, [sp, #16]
    stp     x21, x22, [sp, #32]
    stp     x23, x24, [sp, #48]
    stp     x25, x26, [sp, #64]
    stp     x27, x28, [sp, #80]
    sub     x25, x3, x4              // n2 = lenw - w
    lsl     x3, x3, #3
    neg     x3, x3                   // -lenw*8
    stp     x3, x25, [sp]            // [sp]=-lenw*8, [sp,#8]=n2
    mov     x8, x5                   // shr
    mov     x9, #64
    sub     x9, x9, x5               // 64-shr
    add     x1, x1, x25, lsl #3      // numa + (lenw-w)
    add     x0, x0, x25, lsl #3      // numc + (lenw-w)
    mov     x10, #0                  // sum carry
    mov     x11, #0                  // diff borrow
    cbz     x4, Libfy_bdy
    IBFY_SCAN x4, 1, 0

Libfy_bdy:
    ldp     x3, x4, [sp]             // x3=-lenw*8, x4=n2
    add     x1, x1, x3
    add     x0, x0, x3
    mov     x12, x10
    mov     x10, x11
    mov     x11, x12
    cbz     x4, Libfy_ret
    IBFY_SCAN x4, 0, 1

Libfy_ret:
    add     x0, x11, x10, lsl #1
    ldp     x19, x20, [sp, #16]
    ldp     x21, x22, [sp, #32]
    ldp     x23, x24, [sp, #48]
    ldp     x25, x26, [sp, #64]
    ldp     x27, x28, [sp, #80]
    add     sp, sp, #96
    ret

// ======================================
// lmmp_ssa_bfy_fused_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_bfy_fused_)
.p2align 4
ASM_GSYM(lmmp_ssa_bfy_fused_):
    sub     sp, sp, #112
    stp     x19, x20, [sp, #32]
    stp     x21, x22, [sp, #48]
    stp     x23, x24, [sp, #64]
    stp     x25, x26, [sp, #80]
    stp     x27, x28, [sp, #96]
    sub     x25, x3, x4              // n1 = lenw - w
    lsl     x3, x3, #3
    neg     x3, x3                   // -lenw*8
    stp     x3, x6, [sp]             // [sp]=-lenw*8, [sp,#8]=out
    str     x4, [sp, #16]            // [sp,#16]=w
    mov     x8, x5                   // shl
    mov     x9, #64
    sub     x9, x9, x5               // 64-shl
    mov     x10, #0                  // sum carry
    mov     x11, #0                  // diff borrow
    mov     x12, #0                  // prev
    add     x0, x0, x4, lsl #3       // numc + w
    cbz     x25, Lbfy_mid
    BFY_SCAN x1, x2, x25

Lbfy_mid:
    ldr     x6, [sp, #8]
    lsr     x13, x12, x9
    lsl     x14, x11, x8
    subs    x15, x13, x14
    csel    x15, x15, xzr, hs
    subs    x16, x14, x13
    csel    x16, x16, xzr, hi
    stp     x15, x16, [x6]
    mov     x11, #0
    mov     x12, #0
    ldr     x3, [sp]
    add     x0, x0, x3
    ldr     x25, [sp, #16]
    cbz     x25, Lbfy_end
    BFY_SCAN x2, x1, x25

Lbfy_end:
    ldr     x6, [sp, #8]
    lsr     x13, x12, x9
    str     x13, [x6, #16]
    add     x13, x11, x10, lsl #1
    str     x13, [x6, #24]
    ldp     x19, x20, [sp, #32]
    ldp     x21, x22, [sp, #48]
    ldp     x23, x24, [sp, #64]
    ldp     x25, x26, [sp, #80]
    ldp     x27, x28, [sp, #96]
    add     sp, sp, #112
    ret

// ======================================
// lmmp_ssa_bfy_aligned_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_bfy_aligned_)
.p2align 4
ASM_GSYM(lmmp_ssa_bfy_aligned_):
    mov     x5, x0
    add     x0, x0, x4, lsl #3
    sub     x3, x3, x4              // m = lenw - w
    mov     x6, #0
    mov     x7, #0
    ALIGNED_SCAN x1, x2, x1, x0, 0

    mov     x0, x5
    mov     x3, x4
    mov     x5, x7
    mov     x7, #0
    cbz     x3, Lba_ret
    ALIGNED_SCAN x2, x1, x1, x0, 0
Lba_ret:
    orr     x0, x7, x6, lsl #1
    orr     x0, x0, x5, lsl #2
    ret

// ======================================
// lmmp_ssa_ibfy_aligned_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_ibfy_aligned_)
.p2align 4
ASM_GSYM(lmmp_ssa_ibfy_aligned_):
    mov     x6, #0
    mov     x7, #0
    cbz     x4, Liba_s2ent
    mov     x5, x3
    sub     x8, x3, x4
    add     x0, x0, x8, lsl #3
    add     x1, x1, x8, lsl #3
    mov     x3, x4
    ALIGNED_SCAN x1, x2, x0, x1, 1

    sub     x0, x0, x5, lsl #3
    sub     x1, x1, x5, lsl #3
    sub     x3, x5, x4
    mov     x8, x6
    mov     x6, x7
    mov     x7, x8
Liba_s2ent:
    ALIGNED_SCAN x1, x2, x1, x0, 0
    orr     x0, x7, x6, lsl #1
    ret
