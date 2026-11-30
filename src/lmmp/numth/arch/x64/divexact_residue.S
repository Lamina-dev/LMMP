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
// void lmmp_divexact_residue_odd_1_(mp_ptr dst, mp_srcptr np, mp_size_t nn,
//                                   mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi);
//
// void lmmp_divexact_residue_1_(mp_ptr dst, mp_srcptr np, mp_size_t nn,
//                               mp_limb_t d, mp_limb_t dinv, mp_limb_t dinv_hi, unsigned shr);
//
//   Windows: dst=rcx, np=rdx, nn=r8, d=r9, dinv=[rsp+40], dinv_hi=[rsp+48], shr=[rsp+56]
//   SysV:    dst=rdi, np=rsi, nn=rdx, d=rcx, dinv=r8, dinv_hi=r9, shr=[rsp+8]

#include "lmmp_asm.h"

.text

// r12:rax = ([s1:r9]-r8)*d^(-1) mod B^2.
.macro QUOTIENT s1
    mov     rdx, r10
    mulx    r12, rax, r9                 // r12:rax = s0*dinv
    mulx    rdx, r13, \s1                // r13 = s1*dinv mod B
    imul    r9, rbx                      // r9 = s0*dinv_hi mod B
    add     r12, r13
    add     r12, r9                      // r12:rax = [s1:s0]*d^(-1) mod B^2
    mov     rdx, r8
    mulx    r9, r13, r10                 // r9:r13 = c*dinv
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9                      // r12:rax = [dst+i, 2]
.endm

// ======================================
// lmmp_divexact_residue_odd_1_
// ======================================
.globl ASM_GSYM(lmmp_divexact_residue_odd_1_)
.p2align 4
ASM_GSYM(lmmp_divexact_residue_odd_1_):
    cmp     rx2, 2
    ja      Llong
    je      Ln2
#ifdef LMMP_WINDOWS
    mov     rax, [rsp+40]
#else
    mov     rax, r8
#endif
    imul    rax, [rx1]
    mov     [rx0], rax
    ret

Ln2:
#ifdef LMMP_WINDOWS
    mov     r11, rdx
    mov     rdx, [rsp+40]
    mov     r9, [r11]
    mulx    r8, rax, r9
    imul    r9, [rsp+48]
    imul    rdx, [r11+8]
    add     r8, r9
    add     r8, rdx
    mov     [rcx], rax
    mov     [rcx+8], r8
#else
    mov     rdx, r8
    mov     r11, [rsi]
    mulx    r10, rax, r11
    imul    r11, r9
    imul    rdx, [rsi+8]
    add     r10, r11
    add     r10, rdx
    mov     [rdi], rax
    mov     [rdi+8], r10
#endif
    ret

.p2align 4
Llong:
#ifdef LMMP_WINDOWS
    push    rsi
    push    rdi
    push    rbx
    push    r12
    push    r13
    mov     rdi, rcx
    mov     rsi, rdx
    mov     rcx, r8
    mov     r11, r9
    mov     r10, [rsp+80]
    mov     rbx, [rsp+88]
#else
    push    rbx
    push    r12
    push    r13
    mov     r11, rcx
    mov     rcx, rdx
    mov     r10, r8
    mov     rbx, r9
#endif
    mov     r9, [rsi]
    mov     rdx, r10
    mulx    r12, rax, r9                 // r12:rax = s0*dinv
    mulx    rdx, r13, [rsi+8]            // r13 = s1*dinv mod B
    imul    r9, rbx                      // r9 = s0*dinv_hi mod B
    add     r12, r13
    add     r12, r9                      // r12:rax = [s1:s0]*d^(-1) mod B^2
    mov     r13, [rsi+8]
    mov     rdx, r12
    mulx    r8, r9, r11                  // r8:r9 = dst[i+1]*d
    cmp     r13, r9
    adc     r8, 0                        // c = hi + [lo > np[i+1]]
    mov     [rdi], rax
    mov     [rdi+8], r12
    add     rsi, 16
    add     rdi, 16
    sub     rcx, 2
    cmp     rcx, 26
    jae     Lgroups
    cmp     ecx, 2
    jbe     Ltail
.p2align 4
Lshort_loop:
    mov     rdx, [rsi]
    mov     r12, [rsi+8]
    sub     rdx, r8
    sbb     r12, 0                       // r12:rdx = [np+i, 2] - c mod B^2
    mov     r13, rdx
    mulx    r9, rax, r10
    imul    r13, rbx
    imul    r12, r10
    add     r12, r13
    add     r12, r9
    mov     r13, [rsi+8]
    mov     rdx, r12
    mulx    r8, r9, r11                  // r8:r9 = dst[i+1]*d
    cmp     r13, r9
    adc     r8, 0                        // c = hi + [lo > np[i+1]]
    mov     [rdi], rax
    mov     [rdi+8], r12
    add     rsi, 16
    add     rdi, 16
    sub     ecx, 2
    cmp     ecx, 2
    ja      Lshort_loop
    jmp     Ltail

Lgroups:
    sub     rcx, 4
.p2align 5
Lloop:
    mov     r9, [rsi]
    QUOTIENT [rsi+8]
    mov     r13, [rsi+8]
    mov     rdx, r12
    mulx    r8, r9, r11                  // r8:r9 = dst[i+1]*d
    cmp     r13, r9
    adc     r8, 0                        // c = hi + [lo > np[i+1]]
    mov     [rdi], rax
    mov     [rdi+8], r12

    mov     r9, [rsi+16]
    QUOTIENT [rsi+24]
    mov     r13, [rsi+24]
    mov     rdx, r12
    mulx    r8, r9, r11                  // r8:r9 = dst[i+1]*d
    cmp     r13, r9
    adc     r8, 0                        // c = hi + [lo > np[i+1]]
    mov     [rdi+16], rax
    mov     [rdi+24], r12
    add     rsi, 32
    add     rdi, 32
    sub     rcx, 4
    jae     Lloop
    add     ecx, 4
Ltail:
    cmp     ecx, 2
    jb      Lscalar
    mov     rdx, [rsi]
    mov     r12, [rsi+8]
    sub     rdx, r8
    sbb     r12, 0                       // r12:rdx = [np+i, 2] - c mod B^2
    mov     r13, rdx
    mulx    r9, rax, r10
    imul    r13, rbx
    imul    r12, r10
    add     r12, r13
    add     r12, r9
    cmp     ecx, 2
    je      Lstore2
    mov     r13, [rsi+8]
    mov     rdx, r12
    mulx    r8, r9, r11                  // r8:r9 = dst[i+1]*d
    cmp     r13, r9
    adc     r8, 0                        // c = hi + [lo > np[i+1]]
    mov     [rdi], rax
    mov     [rdi+8], r12
    mov     rax, [rsi+16]
    sub     rax, r8
    imul    rax, r10
    mov     [rdi+16], rax
    jmp     Lret

Lstore2:
    mov     [rdi], rax
    mov     [rdi+8], r12
    jmp     Lret

Lscalar:
    test    ecx, ecx
    jz      Lret
    mov     rax, [rsi]
    sub     rax, r8
    imul    rax, r10
    mov     [rdi], rax
Lret:
#ifdef LMMP_WINDOWS
    pop     r13
    pop     r12
    pop     rbx
    pop     rdi
    pop     rsi
#else
    pop     r13
    pop     r12
    pop     rbx
#endif
    ret

// ======================================
// lmmp_divexact_residue_1_
// ======================================
.globl ASM_GSYM(lmmp_divexact_residue_1_)
.p2align 4
ASM_GSYM(lmmp_divexact_residue_1_):
#ifdef LMMP_WINDOWS
    push    rsi
    push    rdi
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
    mov     rdi, rcx
    mov     rsi, rdx
    mov     r14, r8
    mov     r11, r9
    mov     r10, [rsp+96]
    mov     rbx, [rsp+104]
    mov     ecx, [rsp+112]
#else
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
    mov     r14, rdx
    mov     r11, rcx
    mov     r10, r8
    mov     rbx, r9
    mov     ecx, [rsp+48]
#endif
    xor     r8d, r8d
    sub     r14, 5
    jb      Lshift_tail

.p2align 5
Lshift_loop:
    mov     r9, [rsi]
    mov     r15, [rsi+8]
    mov     r13, [rsi+16]
    shrd    r9, r15, cl
    shrd    r15, r13, cl
    QUOTIENT r15
    mov     rdx, r12
    mulx    r8, r9, r11
    cmp     r15, r9
    adc     r8, 0
    mov     [rdi], rax
    mov     [rdi+8], r12

    mov     r9, [rsi+16]
    mov     r15, [rsi+24]
    mov     r13, [rsi+32]
    shrd    r9, r15, cl
    shrd    r15, r13, cl
    QUOTIENT r15
    mov     rdx, r12
    mulx    r8, r9, r11
    cmp     r15, r9
    adc     r8, 0
    mov     [rdi+16], rax
    mov     [rdi+24], r12
    add     rsi, 32
    add     rdi, 32
    sub     r14, 4
    jae     Lshift_loop

Lshift_tail:
    add     r14, 5
    cmp     r14d, 2
    jb      Lshift_one
    je      Lshift_two
    mov     r9, [rsi]
    mov     r15, [rsi+8]
    mov     r13, [rsi+16]
    shrd    r9, r15, cl
    shrd    r15, r13, cl
    QUOTIENT r15
    mov     rdx, r12
    mulx    r8, r9, r11
    cmp     r15, r9
    adc     r8, 0
    mov     [rdi], rax
    mov     [rdi+8], r12
    add     rsi, 16
    add     rdi, 16
    test    r14d, 1
    jnz     Lshift_one
Lshift_two:
    mov     r9, [rsi]
    mov     r15, [rsi+8]
    shrd    r9, r15, cl
    shr     r15, cl
    QUOTIENT r15
    mov     [rdi], rax
    mov     [rdi+8], r12
    jmp     Lshift_ret

Lshift_one:
    mov     rax, [rsi]
    shr     rax, cl
    sub     rax, r8
    imul    rax, r10
    mov     [rdi], rax
Lshift_ret:
#ifdef LMMP_WINDOWS
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    pop     rdi
    pop     rsi
#else
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
#endif
    ret

#ifdef __ELF__
.section .note.GNU-stack,"",@progbits
#endif
