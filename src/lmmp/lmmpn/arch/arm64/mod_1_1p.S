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
// mp_limb_t lmmp_mod_1_1p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);
//
//   numa=x0, na=x1, x=x2, cps=x3
//   cps: [bi, k, B1, B2]

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_mod_1_1p_
// ======================================
.globl ASM_GSYM(lmmp_mod_1_1p_)
.p2align 2
ASM_GSYM(lmmp_mod_1_1p_):
    add     x4, x0, x1, lsl #3      // &numa[na]
    ldp     x5, x6, [x4, #-16]!     // x5 = r0 = numa[na-2], x6 = r1 = numa[na-1]
    cmp     x1, #2
    b.eq    L1p_after_loop

    ldr     x7, [x3, #24]           // B2
    sub     x8, x7, x2              // B2 - x

    ldr     x9, [x4, #-8]!          // numa[na-3]
    mul     x10, x6, x7             // lo(r1 * B2)
    umulh   x11, x6, x7             // hi(r1 * B2)
    adds    x10, x9, x10            // lo = numa[na-3] + lo(r1 * B2)
    adcs    x6, x5, x11             // r1 = r0 + hi(r1 * B2) + C, C = r2
    mov     x5, x10                 // r0 = lo (preserves NZCV)
    sub     x1, x1, #3              // remaining count (preserves NZCV)
    cbz     x1, L1p_fix_mask        // (preserves NZCV)

    .p2align 4
L1p_loop:
    csel    x13, x7, xzr, cs        // r2 ? B2 : 0
    ldr     x9, [x4, #-8]!          // numa[j]
    mul     x10, x6, x7             // lo(r1 * B2)
    umulh   x11, x6, x7             // hi(r1 * B2)
    add     x14, x5, x8             // t = r0 + (B2 - x)
    adds    x13, x13, x5            // c = (r2 & B2) + r0
    csel    x13, x14, x13, cs       // r0' = (c < r0) ? t : c
    adds    x5, x9, x10             // new r0 = numa[j] + lo(r1 * B2)
    adcs    x6, x13, x11            // new r1 = r0' + hi(r1 * B2) + C
    sub     x1, x1, #1
    cbnz    x1, L1p_loop

L1p_fix_mask:
    sub     x13, x6, x2
    csel    x6, x13, x6, cs         // if (r2) r1 -= x

L1p_after_loop:
    ldr     x7, [x3, #8]            // k
    cbz     x7, L1p_k0
    ldr     x8, [x3, #16]           // B1
    mul     x9, x6, x8
    umulh   x6, x6, x8
    adds    x5, x9, x5
    adc     x6, x6, xzr             // [x6:x5] = r1 * B1 + r0
    sub     x9, xzr, x7             // 64 - k
    lsl     x6, x6, x7
    lsr     x10, x5, x9
    orr     x6, x6, x10             // nh = (r1 << k) | (r0 >> (64 - k))
    lsl     x5, x5, x7              // nl = r0 << k
    lsl     x2, x2, x7              // d = x << k
    b       L1p_udiv

L1p_k0:
    subs    x8, x6, x2
    csel    x6, x8, x6, hs          // if (nh >= x) nh -= x

L1p_udiv:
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
