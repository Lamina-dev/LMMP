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
//   Windows: dst=rcx, np=rdx, nn=r8, dp=r9, dinv=[rsp+40]
//   SysV:    dst=rdi, np=rsi, nn=rdx, dp=rcx, dinv=r8

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_divexact_2_
// ======================================
.globl ASM_GSYM(lmmp_divexact_2_)
.p2align 4
ASM_GSYM(lmmp_divexact_2_):
    cmp     rx2, 4
    jb      Lsmall
    push    rbx
    push    rbp
#ifdef LMMP_WINDOWS
    push    rsi
    push    rdi
#endif
    push    r12
    push    r13
    push    r14
    push    r15
    sub     rsp, 8
#ifdef LMMP_WINDOWS
    mov     rdi, rcx                      // dst
    mov     rsi, rdx                      // np
    mov     rbx, r8                       // nn
    mov     r12, [r9]                     // d0
    mov     r13, [r9+8]                   // d1
    mov     rax, [rsp+112]                // dinv
#else
    mov     rbx, rdx                      // nn
    mov     r12, [rcx]                    // d0
    mov     r13, [rcx+8]                  // d1
    mov     rax, r8                       // dinv
#endif
    mov     r14, [rax]                    // i0
    mov     rax, [rax+8]                  // i1
    mov     [rsp], rax                    // spill i1
    xor     r8d, r8d                      // c0 = 0
    xor     r9d, r9d                      // c1 = 0
    xor     ebp, ebp
    sub     rbx, 4
.p2align 5
Lloop:
    mov     rdx, [rsi]
    mov     r11, [rsi+8]
    sub     rdx, r8
    sbb     r11, r9                       // r11:rdx = l = s - c mod B^2
    setc    bpl                           // borrow from s - c
    mulx    rax, r10, r14                 // rax = hi(l0*i0), r10 = q0
    imul    rdx, QWORD PTR [rsp]
    add     rax, rdx
    mov     rdx, r10
    mulx    rcx, r8, r12                  // rcx = hi(q0*d0)
    mulx    r15, r8, r13                  // r15:r8 = q0*d1
    add     r8, rcx
    adc     r15, rbp                      // r15:r8 = (q0*D >> 64) + borrow*B
    mov     rcx, r11
    imul    rcx, r14
    add     rax, rcx                      // rax = q1
    mov     [rdi], r10
    mov     [rdi+8], rax
    mov     rdx, rax
    mulx    rcx, r10, r12                 // rcx = hi(q1*d0)
    mulx    r9, r10, r13                  // r9:r10 = q1*d1
    cmp     r11, r8                       // l1 = (r8 + lo(q1*d0)) mod B
    adc     rcx, r15
    adc     r9, 0
    add     rcx, r10
    adc     r9, 0
    mov     r8, rcx                       // r9:r8 = next carry
    add     rsi, 16
    add     rdi, 16
    sub     rbx, 2
    jae     Lloop
Ltail:
    mov     rdx, [rsi]
    test    bl, 1
    jnz     Ltail_odd
    sub     rdx, r8
    imul    rdx, r14
    mov     [rdi], rdx
    jmp     Lret
Ltail_odd:
    mov     r11, [rsi+8]
    sub     rdx, r8
    sbb     r11, r9
    mulx    rax, r10, r14
    imul    rdx, QWORD PTR [rsp]
    imul    r11, r14
    add     rax, rdx
    add     rax, r11
    mov     [rdi], r10
    mov     [rdi+8], rax
Lret:
    add     rsp, 8
    pop     r15
    pop     r14
    pop     r13
    pop     r12
#ifdef LMMP_WINDOWS
    pop     rdi
    pop     rsi
#endif
    pop     rbp
    pop     rbx
    ret

Lsmall:
#ifdef LMMP_WINDOWS
    mov     r10, [rsp+40]                // dinv
    mov     r11, rdx                     // np
#else
    mov     r10, r8
    mov     r11, rsi
#endif
    mov     rax, [r10]
    cmp     rx2, 2
    jne     Lsmall_odd
    imul    rax, [r11]
    mov     [rx0], rax
    ret
Lsmall_odd:
    mov     rdx, rax
    mov     r8, [r11]
    mulx    r9, rax, r8
    imul    r8, [r10+8]
    imul    rdx, [r11+8]
    add     r9, r8
    add     r9, rdx
    mov     [rx0], rax
    mov     [rx0+8], r9
    ret

#ifdef __ELF__
.section .note.GNU-stack,"",@progbits
#endif
