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
//   Windows: numa=rcx, na=rdx, x=r8, cps=r9
//   SysV:    numa=rdi, na=rsi, x=rdx, cps=rcx
//   cps:     [bi, k, B1, B2, ...]

#include "lmmp_asm.h"

.text

// 宏：执行无分支 2-by-1 预逆取余 udiv_rnnd_preinv(nh=rdx, nl=rax, d=r8, bi=[r9]) >> cl
// 要求 nh < d (r8 >= 2^63), 破坏 r10, r11, rdx, rax
.macro MOD1_UDIV_FIN
    mov     r10, [r9]               // bi
    lea     r11, [rdx + 1]          // nh + 1
    mulx    rdx, r10, r10           // rdx:r10 = nh * bi
    add     r10, rax                // ql
    adc     rdx, r11                // qh
    imul    rdx, r8                 // qh * d
    sub     rax, rdx                // r = nl - qh * d
    lea     r11, [rax + r8]
    cmp     r10, rax
    cmovb   rax, r11                // if (ql < r) r += d
    mov     r11, rax
    sub     r11, r8
    cmovae  rax, r11                // if (r >= d) r -= d
    shr     rax, cl                 // r >> k
.endm

// ======================================
// lmmp_mod_1_1p_ (na >= 2)
// ======================================
.globl ASM_GSYM(lmmp_mod_1_1p_)
.p2align 4
ASM_GSYM(lmmp_mod_1_1p_):
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
#ifdef LMMP_WINDOWS
    push    rdi
    push    rsi
    mov     rsi, rcx                // rsi = numa
    mov     rbx, rdx                // rbx = na
#else
    mov     r8, rdx                 // r8  = x
    mov     r9, rcx                 // r9  = cps
    xchg    rsi, rdi                // rsi = numa, rdi = na
    mov     rbx, rdi                // rbx = na
#endif

    mov     r15, [rsi + rbx*8 - 16] // r0 = numa[na - 2]
    mov     r11, [rsi + rbx*8 - 8]  // r1 = numa[na - 1]
    cmp     rbx, 2
    je      .L1p_after_loop

    mov     rdx, [r9 + 24]          // B2
    mov     rdi, rdx
    sub     rdi, r8                 // rdi = B2 - x

    mulx    r14, rax, r11           // r1 * B2
    add     rax, [rsi + rbx*8 - 24] // + numa[na - 3]
    adc     r14, r15                // + r0 + CF
    sbb     r12, r12                // r2 = 0 or -1
    sub     rbx, 3
    jz      .L1p_move_fix

    test    bl, 1
    jz      .L1p_enter_even

    // rbx 为奇数：先走一拍 (rax=r0, r14=r1 -> r15=r0, r11=r1) 并入偶循环
    mulx    r11, r15, r14
    and     r12, rdx
    lea     r13, [rax + rdi]
    add     r12, rax
    cmovc   r12, r13
    add     r15, [rsi + rbx*8 - 8]
    adc     r11, r12
    sbb     r12, r12
    dec     rbx
    jz      .L1p_fix_mask
    jmp     .L1p_loop

.L1p_enter_even:
    mov     r15, rax
    mov     r11, r14

    .p2align 4
.L1p_loop:
    mulx    r14, rax, r11           // Half 1: r11, r15 -> r14, rax
    and     r12, rdx
    lea     r13, [r15 + rdi]
    add     r12, r15
    cmovc   r12, r13
    add     rax, [rsi + rbx*8 - 8]
    adc     r14, r12
    sbb     r12, r12

    mulx    r11, r15, r14           // Half 2: r14, rax -> r11, r15
    and     r12, rdx
    lea     r13, [rax + rdi]
    add     r12, rax
    cmovc   r12, r13
    add     r15, [rsi + rbx*8 - 16]
    adc     r11, r12
    sbb     r12, r12

    sub     rbx, 2
    jnz     .L1p_loop
    jmp     .L1p_fix_mask

.L1p_move_fix:
    mov     r15, rax
    mov     r11, r14

.L1p_fix_mask:
    and     r12, r8
    sub     r11, r12

.L1p_after_loop:
    mov     rcx, [r9 + 8]           // k
    test    rcx, rcx
    jz      .L1p_k0
    mov     rdx, [r9 + 16]          // B1
    mulx    rdx, rax, r11           // r1 * B1
    add     rax, r15                // + r0
    adc     rdx, 0
    shld    rdx, rax, cl
    shl     rax, cl
    shl     r8, cl                  // d = x << k
    MOD1_UDIV_FIN
    jmp     .L1p_ret

.L1p_k0:
    mov     rdx, r11
    mov     rax, r15
    mov     r11, rdx
    sub     r11, r8
    cmovae  rdx, r11                // if (nh >= x) nh -= x
    MOD1_UDIV_FIN

.L1p_ret:
#ifdef LMMP_WINDOWS
    pop     rsi
    pop     rdi
#endif
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    ret

