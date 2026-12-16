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
// mp_limb_t lmmp_mod_1s_2p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps);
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
// lmmp_mod_1s_2p_ (na >= 1, x <= LIMB_MAX/2)
// ======================================
.globl ASM_GSYM(lmmp_mod_1s_2p_)
.p2align 4
ASM_GSYM(lmmp_mod_1s_2p_):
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
    mov     r12, r8                 // x
#else
    mov     r12, rdx                // x
    mov     r9, rcx                 // cps
    xchg    rsi, rdi                // rsi = numa, rdi = na
    mov     rbx, rdi                // na
#endif

    cmp     rbx, 1
    jne     .L2p_ge2
    mov     rax, [rsi]
    xor     edx, edx
    mov     rcx, [r9 + 8]           // k >= 1
    shld    rdx, rax, cl
    shl     rax, cl
    shlx    r8, r12, rcx
    MOD1_UDIV_FIN
    jmp     .L2p_ret

.L2p_ge2:
    mov     r8,  [r9 + 16]          // B1
    mov     r10, [r9 + 24]          // B2
    mov     r11, [r9 + 32]          // B3
    test    bl, 1
    jnz     .L2p_odd

    mov     r13, [rsi + rbx*8 - 16] // rl
    mov     r14, [rsi + rbx*8 - 8]  // rh
    sub     rbx, 2
    jz      .L2p_end
    jmp     .L2p_loop

.L2p_odd:
    mov     rdx, r8                 // B1
    mulx    r14, r13, [rsi + rbx*8 - 16]
    add     r13, [rsi + rbx*8 - 24]
    adc     r14, 0
    mov     rdx, r10                // B2
    mulx    rdi, rax, [rsi + rbx*8 - 8]
    add     r13, rax
    adc     r14, rdi
    sub     rbx, 3
    jz      .L2p_end

    .p2align 4
.L2p_loop:
    mov     rdx, r8                 // B1
    mulx    r15, rbp, [rsi + rbx*8 - 8]
    add     rbp, [rsi + rbx*8 - 16]
    adc     r15, 0
    mov     rdx, r10                // B2
    mulx    rdi, rax, r13
    add     rbp, rax
    adc     r15, rdi
    mov     rdx, r11                // B3
    mulx    r14, r13, r14
    add     r13, rbp
    adc     r14, r15
    sub     rbx, 2
    jnz     .L2p_loop

.L2p_end:
    mov     rdx, r8                 // B1
    mulx    rdx, rax, r14
    add     rax, r13
    adc     rdx, 0
    mov     rcx, [r9 + 8]           // k >= 1
    shld    rdx, rax, cl
    shl     rax, cl
    shlx    r8, r12, rcx
    MOD1_UDIV_FIN

.L2p_ret:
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

