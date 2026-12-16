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
// lmmp_mod_1_4p_ (全范围 3 进位 4 路: na >= 1, 任意 x >= 1)
// ======================================
.globl ASM_GSYM(lmmp_mod_1_4p_)
.p2align 4
ASM_GSYM(lmmp_mod_1_4p_):
    push    rbp
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
#ifdef LMMP_WINDOWS
    push    rdi
    push    rsi
    mov     rsi, rcx                // numa
    mov     rbx, rdx                // na
#else
    mov     r8, rdx                 // x
    mov     r9, rcx                 // cps
    xchg    rsi, rdi                // rsi = numa
    mov     rbx, rdi                // rbx = na
#endif

    cmp     rbx, 1
    jne     .L4pf_ge2
    mov     rax, [rsi]
    xor     edx, edx
    mov     rcx, [r9 + 8]
    test    rcx, rcx
    jz      .L4pf_na1_k0
    shld    rdx, rax, cl
    shl     rax, cl
    shl     r8, cl
.L4pf_na1_k0:
    mov     r11, rdx
    sub     r11, r8
    cmovae  rdx, r11
    MOD1_UDIV_FIN
    jmp     .L4pf_ret

.L4pf_ge2:
    sub     rsp, 24
    mov     [rsp], r9               // cps
    mov     [rsp + 8], r8           // x
    mov     rax, [r9 + 56]          // B6
    mov     [rsp + 16], rax

    mov     r8,  [r9 + 16]          // B1
    mov     r10, [r9 + 32]          // B3
    mov     r11, [r9 + 40]          // B4
    mov     r12, [r9 + 48]          // B5
    mov     r9,  [r9 + 24]          // B2

    mov     rax, rbx
    and     eax, 3
    jz      .L4pf_head0
    cmp     eax, 2
    jb      .L4pf_head1
    je      .L4pf_head2

    // na & 3 == 3
    xor     r15d, r15d
    mov     rdx, r8
    mulx    r14, r13, [rsi + rbx*8 - 16]
    add     r13, [rsi + rbx*8 - 24]
    adc     r14, 0
    mov     rdx, r9
    mulx    rdi, rax, [rsi + rbx*8 - 8]
    add     r13, rax
    adc     r14, rdi
    adc     r15, 0
    sub     rbx, 3
    jmp     .L4pf_check

.L4pf_head0:
    xor     r15d, r15d
    mov     rdx, r8
    mulx    r14, r13, [rsi + rbx*8 - 24]
    add     r13, [rsi + rbx*8 - 32]
    adc     r14, 0
    mov     rdx, r9
    mulx    rdi, rax, [rsi + rbx*8 - 16]
    add     r13, rax
    adc     r14, rdi
    adc     r15, 0
    mov     rdx, r10
    mulx    rdi, rax, [rsi + rbx*8 - 8]
    add     r13, rax
    adc     r14, rdi
    adc     r15, 0
    sub     rbx, 4
    jmp     .L4pf_check

.L4pf_head1:
    mov     r13, [rsi + rbx*8 - 8]
    xor     r14d, r14d
    xor     r15d, r15d
    dec     rbx
    jmp     .L4pf_check

.L4pf_head2:
    mov     r13, [rsi + rbx*8 - 16]
    mov     r14, [rsi + rbx*8 - 8]
    xor     r15d, r15d
    sub     rbx, 2

.L4pf_check:
    test    rbx, rbx
    jz      .L4pf_end

    .p2align 4
.L4pf_loop:
    mov     rdx, [rsp + 16]         // B6
    mulx    rax, rcx, r15           // rax:rcx = r2 * B6
    xor     r15d, r15d

    mov     rdx, r8                 // B1
    mulx    rdi, rbp, [rsi + rbx*8 - 24]
    add     rbp, [rsi + rbx*8 - 32]
    adc     rdi, 0
    add     rcx, rbp
    adc     rax, rdi
    adc     r15, 0

    mov     rdx, r9                 // B2
    mulx    rdi, rbp, [rsi + rbx*8 - 16]
    add     rcx, rbp
    adc     rax, rdi
    adc     r15, 0

    mov     rdx, r10                // B3
    mulx    rdi, rbp, [rsi + rbx*8 - 8]
    add     rcx, rbp
    adc     rax, rdi
    adc     r15, 0

    mov     rdx, r11                // B4
    mulx    rdi, rbp, r13
    add     rcx, rbp
    adc     rax, rdi
    adc     r15, 0

    mov     rdx, r12                // B5
    mulx    rdi, rbp, r14
    add     rcx, rbp
    adc     rax, rdi
    adc     r15, 0

    mov     r13, rcx
    mov     r14, rax
    sub     rbx, 4
    jnz     .L4pf_loop

.L4pf_end:
    mov     rdx, r8                 // B1
    mulx    rdx, rax, r14
    add     rax, r13
    adc     rdx, 0
    mov     rbp, rdx
    mov     rdx, r9                 // B2
    mulx    rdi, r11, r15           // r2 * B2
    xor     r12d, r12d
    add     rax, r11
    adc     rbp, rdi
    adc     r12, 0
    mov     rdx, rbp
    test    r12, r12
    jz      .L4pf_norm
    add     rax, r9
    adc     rdx, 0
    jnc     .L4pf_norm
    add     rax, r9
    adc     rdx, 0

.L4pf_norm:
    mov     r9, [rsp]               // cps
    mov     r8, [rsp + 8]           // x
    add     rsp, 24
    mov     rcx, [r9 + 8]
    test    rcx, rcx
    jz      .L4pf_k0
    shld    rdx, rax, cl
    shl     rax, cl
    shl     r8, cl
.L4pf_k0:
    mov     r11, rdx
    sub     r11, r8
    cmovae  rdx, r11
    MOD1_UDIV_FIN

.L4pf_ret:
#ifdef LMMP_WINDOWS
    pop     rsi
    pop     rdi
#endif
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    pop     rbp
    ret
