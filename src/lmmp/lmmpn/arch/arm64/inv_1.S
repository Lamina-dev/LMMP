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
// mp_limb_t lmmp_inv_1_(mp_limb_t x);
// mp_limb_t lmmp_inv_2_1_(mp_limb_t xh, mp_limb_t xl);
// void lmmp_inv_1_x8_(mp_ptr dst, mp_srcptr src);
//
//   x=x0, xh=x0, xl=x1, dst=x0, src=x1

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_inv_1_
// ======================================
.globl ASM_GSYM(lmmp_inv_1_)
.p2align 2
ASM_GSYM(lmmp_inv_1_):
    lsr     x2, x0, #54             // bits 55..62 of x
    adr     x1, Linv1_table
    and     x2, x2, #0x1fe          // (x>>55)*2, halfword index
    ldrh    w3, [x1, x2]            // v0 = table, 10 bits
    lsr     x4, x0, #24
    add     x4, x4, #1              // t = (x>>24) + 1
    ubfiz   x2, x3, #11, #16        // v0 << 11
    umull   x3, w3, w3              // v0^2
    mul     x3, x3, x4              // v0^2 * t
    sub     x2, x2, #1
    sub     x2, x2, x3, lsr #40     // v1, ~30 bits
    lsl     x3, x2, #60             // v1 << 60
    mul     x1, x2, x2              // v1^2
    msub    x1, x1, x4, x3          // (v1<<60) - v1^2*t
    lsl     x2, x2, #13
    add     x1, x2, x1, lsr #47     // v2, ~61 bits
    and     x2, x0, #1              // x2 = x & 1
    neg     x3, x2
    and     x3, x3, x1, lsr #1      // odd rounding: (x&1)*(v2>>1)
    add     x2, x2, x0, lsr #1      // x2 = ceil(x/2)
    msub    x2, x1, x2, x3          // t = v2*ceil(x/2) - ...
    umulh   x2, x2, x1              // hi(t*v2)
    lsl     x1, x1, #31
    add     x1, x1, x2, lsr #1      // v3, 64 bits
    mul     x3, x1, x0
    umulh   x2, x1, x0              // hi(v3*x)
    adds    x4, x3, x0
    adc     x0, x2, x0              // hi(v3*x + x)
    sub     x0, x1, x0              // v = v3 - ((v3*x + x) >> 64)
    ret
.p2align 1

// v0 = round(0x80000/(i+1/2)), i = 256..511
Linv1_table:
    .hword 0x07fd, 0x07f5, 0x07ed, 0x07e5, 0x07dd, 0x07d5, 0x07ce, 0x07c6
    .hword 0x07bf, 0x07b7, 0x07b0, 0x07a8, 0x07a1, 0x079a, 0x0792, 0x078b
    .hword 0x0784, 0x077d, 0x0776, 0x076f, 0x0768, 0x0761, 0x075b, 0x0754
    .hword 0x074d, 0x0747, 0x0740, 0x0739, 0x0733, 0x072c, 0x0726, 0x0720
    .hword 0x0719, 0x0713, 0x070d, 0x0707, 0x0700, 0x06fa, 0x06f4, 0x06ee
    .hword 0x06e8, 0x06e2, 0x06dc, 0x06d6, 0x06d1, 0x06cb, 0x06c5, 0x06bf
    .hword 0x06ba, 0x06b4, 0x06ae, 0x06a9, 0x06a3, 0x069e, 0x0698, 0x0693
    .hword 0x068d, 0x0688, 0x0683, 0x067d, 0x0678, 0x0673, 0x066e, 0x0669
    .hword 0x0664, 0x065e, 0x0659, 0x0654, 0x064f, 0x064a, 0x0645, 0x0640
    .hword 0x063c, 0x0637, 0x0632, 0x062d, 0x0628, 0x0624, 0x061f, 0x061a
    .hword 0x0616, 0x0611, 0x060c, 0x0608, 0x0603, 0x05ff, 0x05fa, 0x05f6
    .hword 0x05f1, 0x05ed, 0x05e9, 0x05e4, 0x05e0, 0x05dc, 0x05d7, 0x05d3
    .hword 0x05cf, 0x05cb, 0x05c6, 0x05c2, 0x05be, 0x05ba, 0x05b6, 0x05b2
    .hword 0x05ae, 0x05aa, 0x05a6, 0x05a2, 0x059e, 0x059a, 0x0596, 0x0592
    .hword 0x058e, 0x058a, 0x0586, 0x0583, 0x057f, 0x057b, 0x0577, 0x0574
    .hword 0x0570, 0x056c, 0x0568, 0x0565, 0x0561, 0x055e, 0x055a, 0x0556
    .hword 0x0553, 0x054f, 0x054c, 0x0548, 0x0545, 0x0541, 0x053e, 0x053a
    .hword 0x0537, 0x0534, 0x0530, 0x052d, 0x052a, 0x0526, 0x0523, 0x0520
    .hword 0x051c, 0x0519, 0x0516, 0x0513, 0x050f, 0x050c, 0x0509, 0x0506
    .hword 0x0503, 0x0500, 0x04fc, 0x04f9, 0x04f6, 0x04f3, 0x04f0, 0x04ed
    .hword 0x04ea, 0x04e7, 0x04e4, 0x04e1, 0x04de, 0x04db, 0x04d8, 0x04d5
    .hword 0x04d2, 0x04cf, 0x04cc, 0x04ca, 0x04c7, 0x04c4, 0x04c1, 0x04be
    .hword 0x04bb, 0x04b9, 0x04b6, 0x04b3, 0x04b0, 0x04ad, 0x04ab, 0x04a8
    .hword 0x04a5, 0x04a3, 0x04a0, 0x049d, 0x049b, 0x0498, 0x0495, 0x0493
    .hword 0x0490, 0x048d, 0x048b, 0x0488, 0x0486, 0x0483, 0x0481, 0x047e
    .hword 0x047c, 0x0479, 0x0477, 0x0474, 0x0472, 0x046f, 0x046d, 0x046a
    .hword 0x0468, 0x0465, 0x0463, 0x0461, 0x045e, 0x045c, 0x0459, 0x0457
    .hword 0x0455, 0x0452, 0x0450, 0x044e, 0x044b, 0x0449, 0x0447, 0x0444
    .hword 0x0442, 0x0440, 0x043e, 0x043b, 0x0439, 0x0437, 0x0435, 0x0432
    .hword 0x0430, 0x042e, 0x042c, 0x042a, 0x0428, 0x0425, 0x0423, 0x0421
    .hword 0x041f, 0x041d, 0x041b, 0x0419, 0x0417, 0x0414, 0x0412, 0x0410
    .hword 0x040e, 0x040c, 0x040a, 0x0408, 0x0406, 0x0404, 0x0402, 0x0400

// ----------------------------------------------------------------------
// mp_limb_t lmmp_inv_2_1_(mp_limb_t xh, mp_limb_t xl);
//
//   xh=x0, xl=x1
// ----------------------------------------------------------------------

// ======================================
// lmmp_inv_2_1_
// ======================================
.globl ASM_GSYM(lmmp_inv_2_1_)
.p2align 2
ASM_GSYM(lmmp_inv_2_1_):
    stp     x29, x30, [sp, #-32]!
    stp     x19, x20, [sp, #16]
    mov     x19, x0                 // x19 = xh
    mov     x20, x1                 // x20 = xl
    bl      ASM_GSYM(lmmp_inv_1_)   // x0 = v = inv(xh) - B
    mul     x1, x0, x19
    mvn     x1, x1                  // ~lo(v*xh)
    cbz     x20, Lv21_done          // xl == 0, no fix
    mvn     x1, x1
    adds    x1, x1, x20             // lo(v*xh) + xl
    b.cc    Lv21_no_decr1
    sub     x0, x0, #1              // overflow: v--
    cmp     x1, x19
    b.lo    Lv21_no_sub1
    sub     x0, x0, #1              // >= xh: v--
    subs    x1, x1, x19

Lv21_no_sub1:
    subs    x1, x1, x19             // -= xh

Lv21_no_decr1:
    mul     x2, x20, x0             // lo(xl*v)
    umulh   x3, x20, x0             // hi(xl*v)
    adds    x1, x1, x3              // mid += hi(xl*v)
    b.cc    Lv21_no_decr2
    sub     x0, x0, #1              // carry: v--
    cmp     x1, x19
    b.hi    Lv21_cond_true
    b.lo    Lv21_cond_false
    cmp     x2, x20                 // equal mid: cmp low
    b.ls    Lv21_cond_false

Lv21_cond_true:
    sub     x0, x0, #1              // product too big: v--

Lv21_cond_false:

Lv21_no_decr2:

Lv21_done:
    ldp     x19, x20, [sp, #16]
    ldp     x29, x30, [sp], #32
    ret

// ======================================
// lmmp_inv_1_x8_
// ======================================
.globl ASM_GSYM(lmmp_inv_1_x8_)
.p2align 2
ASM_GSYM(lmmp_inv_1_x8_):
    stp     x19, x20, [sp, #-32]!
    stp     x21, x22, [sp, #16]
    adr     x2, Linv1_table
    mov     x3, #2

    .p2align 4
Linv8_loop:
    ldp     x4, x5, [x1]
    ldp     x6, x7, [x1, #16]
    add     x1, x1, #32

    // table lookup + d40 = (m >> 24) + 1
    lsr     x19, x4, #54
    lsr     x20, x5, #54
    lsr     x21, x6, #54
    lsr     x22, x7, #54
    and     x19, x19, #0x1fe
    and     x20, x20, #0x1fe
    and     x21, x21, #0x1fe
    and     x22, x22, #0x1fe
    ldrh    w12, [x2, x19]
    ldrh    w13, [x2, x20]
    ldrh    w14, [x2, x21]
    ldrh    w15, [x2, x22]
    lsr     x8, x4, #24
    lsr     x9, x5, #24
    lsr     x10, x6, #24
    lsr     x11, x7, #24
    add     x8, x8, #1
    add     x9, x9, #1
    add     x10, x10, #1
    add     x11, x11, #1

    // v1 = (v0 << 11) - 1 - ((v0^2 * d40) >> 40)
    ubfiz   x19, x12, #11, #16
    ubfiz   x20, x13, #11, #16
    ubfiz   x21, x14, #11, #16
    ubfiz   x22, x15, #11, #16
    umull   x12, w12, w12
    umull   x13, w13, w13
    umull   x14, w14, w14
    umull   x15, w15, w15
    mul     x12, x12, x8
    mul     x13, x13, x9
    mul     x14, x14, x10
    mul     x15, x15, x11
    sub     x19, x19, #1
    sub     x20, x20, #1
    sub     x21, x21, #1
    sub     x22, x22, #1
    sub     x12, x19, x12, lsr #40
    sub     x13, x20, x13, lsr #40
    sub     x14, x21, x14, lsr #40
    sub     x15, x22, x15, lsr #40

    // v2 = (v1 << 13) + (((v1 << 60) - v1^2 * d40) >> 47)
    mul     x19, x12, x12
    mul     x20, x13, x13
    mul     x21, x14, x14
    mul     x22, x15, x15
    lsl     x16, x12, #60
    lsl     x17, x13, #60
    msub    x8, x19, x8, x16
    msub    x9, x20, x9, x17
    lsl     x16, x14, #60
    lsl     x17, x15, #60
    msub    x10, x21, x10, x16
    msub    x11, x22, x11, x17
    lsl     x19, x12, #13
    lsl     x20, x13, #13
    lsl     x21, x14, #13
    lsl     x22, x15, #13
    add     x12, x19, x8, lsr #47
    add     x13, x20, x9, lsr #47
    add     x14, x21, x10, lsr #47
    add     x15, x22, x11, lsr #47

    // v3 = (v2 << 31) + (hi(t * v2) >> 1)
    and     x19, x4, #1
    and     x20, x5, #1
    and     x21, x6, #1
    and     x22, x7, #1
    neg     x8, x19
    neg     x9, x20
    neg     x10, x21
    neg     x11, x22
    and     x8, x8, x12, lsr #1
    and     x9, x9, x13, lsr #1
    and     x10, x10, x14, lsr #1
    and     x11, x11, x15, lsr #1
    add     x19, x19, x4, lsr #1
    add     x20, x20, x5, lsr #1
    add     x21, x21, x6, lsr #1
    add     x22, x22, x7, lsr #1
    msub    x19, x12, x19, x8
    msub    x20, x13, x20, x9
    msub    x21, x14, x21, x10
    msub    x22, x15, x22, x11
    umulh   x19, x19, x12
    umulh   x20, x20, x13
    umulh   x21, x21, x14
    umulh   x22, x22, x15
    lsl     x12, x12, #31
    lsl     x13, x13, #31
    lsl     x14, x14, #31
    lsl     x15, x15, #31
    add     x12, x12, x19, lsr #1
    add     x13, x13, x20, lsr #1
    add     x14, x14, x21, lsr #1
    add     x15, x15, x22, lsr #1

    // v = v3 - ((v3 * m + m) >> 64)
    mul     x19, x12, x4
    mul     x20, x13, x5
    mul     x21, x14, x6
    mul     x22, x15, x7
    umulh   x8, x12, x4
    umulh   x9, x13, x5
    umulh   x10, x14, x6
    umulh   x11, x15, x7
    adds    x19, x19, x4
    adc     x8, x8, x4
    adds    x20, x20, x5
    adc     x9, x9, x5
    adds    x21, x21, x6
    adc     x10, x10, x6
    adds    x22, x22, x7
    adc     x11, x11, x7
    sub     x12, x12, x8
    sub     x13, x13, x9
    sub     x14, x14, x10
    sub     x15, x15, x11

    stp     x12, x13, [x0]
    stp     x14, x15, [x0, #16]
    add     x0, x0, #32
    subs    x3, x3, #1
    b.ne    Linv8_loop

    ldp     x21, x22, [sp, #16]
    ldp     x19, x20, [sp], #32
    ret
