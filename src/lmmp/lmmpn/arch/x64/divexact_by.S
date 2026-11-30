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
//   Windows: dst=rcx, numa=rdx, na=r8
//   SysV:    dst=rdi, numa=rsi, na=rdx

#include "lmmp_asm.h"

.text

// ======================================
// lmmp_divexact_by3_
// ======================================
.globl ASM_GSYM(lmmp_divexact_by3_)
.p2align 4
ASM_GSYM(lmmp_divexact_by3_):
#ifdef LMMP_WINDOWS
    push    rsi
    push    rdi
    push    rbx
    push    r12
    push    r13
    mov     rdi, rcx
    mov     rsi, rdx
    mov     rcx, r8
#else
    push    rbx
    push    r12
    push    r13
    mov     rcx, rdx
#endif
    movabs  r11, 0xAAAAAAAAAAAAAAAA
    lea     rbx, [rip+Lby3_table]
    movabs  r10, 0xAAAAAAAAAAAAAAAB
    mov     r8d, 4
    sub     rcx, 2
    jb      Lby3_tail

.p2align 5
Lby3_loop:
    mov     r9, [rsi]
    mov     rdx, r10
    mulx    r13, rax, r9                 // r13:rax = s0*dinv
    mov     r12, r9
    imul    r12, r11
    add     r12, r13
    shr     r13, 1
    lea     r13d, [r13+r13*2]
    sub     r9d, r13d                    // s0 mod 3

    mulx    r13, rdx, [rsi+8]            // r13:rdx = s1*dinv
    add     r12, rdx                     // r12:rax = [numa,2]*d^(-1) mod B^2
    shr     r13, 1
    lea     r13d, [r13+r13*2]
    mov     edx, [rsi+8]
    sub     edx, r13d                    // s1 mod 3
    add     r9d, edx

    sub     rax, [rbx+r8*8]
    sbb     r12, [rbx+r8*8+56]
    mov     r8d, [rbx+r8*8+112]          // 4 + c
    sub     r8d, r9d                     // 4 + c - (s0 mod 3) - (s1 mod 3)
    mov     [rdi], rax
    mov     [rdi+8], r12
    add     rsi, 16
    add     rdi, 16
    sub     rcx, 2
    jae     Lby3_loop

Lby3_tail:
    test    ecx, 1
    jz      Lby3_done
    imul    r10, [rsi]
    sub     r10, [rbx+r8*8]
    mov     [rdi], r10
Lby3_done:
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

// r12:rax = [numa,2]*d^(-1) mod B^2.
.macro PAIR_PRODUCT off
    mov     r9, [rsi+\off]
    mov     rdx, r10
    mulx    r12, rax, r9
    mulx    rdx, r13, [rsi+\off+8]
    imul    r9, rbx
    add     r12, r13
    add     r12, r9
.endm

// ======================================
// lmmp_divexact_by9_
// ======================================
.globl ASM_GSYM(lmmp_divexact_by9_)
.p2align 4
ASM_GSYM(lmmp_divexact_by9_):
#ifdef LMMP_WINDOWS
    push    rsi
    push    rdi
    push    rbx
    push    r12
    push    r13
    push    r14
    mov     rdi, rcx
    mov     rsi, rdx
    mov     rcx, r8
#else
    push    rbx
    push    r12
    push    r13
    push    r14
    mov     rcx, rdx
#endif
    movabs  rbx, 0x38E38E38E38E38E3
    mov     r11d, 9
    movabs  r10, 0x8E38E38E38E38E39
    xor     r8d, r8d
    sub     rcx, 4
    jb      Lby9_tail

.p2align 5
Lby9_loop:
    PAIR_PRODUCT 0
    mov     rdx, r12
    mulx    r14, r9, r11
    cmp     [rsi+8], r9
    adc     r14d, 0                     // carry with c=0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    // c' = (r14 - 2*c) mod 9; 8 == -1 (mod 9).
    lea     r8d, [r14+18]
    add     edx, edx
    sub     r8d, edx
    mov     r9d, r8d
    and     r8d, 7
    shr     r9d, 3
    sub     r8d, r9d
    lea     r9d, [r8+9]
    cmovs   r8d, r9d
    mov     [rdi], rax
    mov     [rdi+8], r12

    PAIR_PRODUCT 16
    mov     rdx, r12
    mulx    r14, r9, r11
    cmp     [rsi+24], r9
    adc     r14d, 0                     // carry with c=0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    // c' = (r14 - 2*c) mod 9; 8 == -1 (mod 9).
    lea     r8d, [r14+18]
    add     edx, edx
    sub     r8d, edx
    mov     r9d, r8d
    and     r8d, 7
    shr     r9d, 3
    sub     r8d, r9d
    lea     r9d, [r8+9]
    cmovs   r8d, r9d
    mov     [rdi+16], rax
    mov     [rdi+24], r12
    add     rsi, 32
    add     rdi, 32
    sub     rcx, 4
    jae     Lby9_loop

Lby9_tail:
    test    ecx, 2
    jz      Lby9_one
    test    ecx, 1
    jz      Lby9_two
    PAIR_PRODUCT 0
    mov     rdx, r12
    mulx    r14, r9, r11
    cmp     [rsi+8], r9
    adc     r14d, 0                     // carry with c=0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    // c' = (r14 - 2*c) mod 9; 8 == -1 (mod 9).
    lea     r8d, [r14+18]
    add     edx, edx
    sub     r8d, edx
    mov     r9d, r8d
    and     r8d, 7
    shr     r9d, 3
    sub     r8d, r9d
    lea     r9d, [r8+9]
    cmovs   r8d, r9d
    mov     [rdi], rax
    mov     [rdi+8], r12
    add     rsi, 16
    add     rdi, 16
Lby9_one:
    test    ecx, 1
    jz      Lby9_done
    mov     rax, [rsi]
    sub     rax, r8
    imul    rax, r10
    mov     [rdi], rax
    jmp     Lby9_done
Lby9_two:
    PAIR_PRODUCT 0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    mov     [rdi], rax
    mov     [rdi+8], r12
Lby9_done:
#ifdef LMMP_WINDOWS
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    pop     rdi
    pop     rsi
#else
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
#endif
    ret

// ======================================
// lmmp_divexact_by15_
// ======================================
.globl ASM_GSYM(lmmp_divexact_by15_)
.p2align 4
ASM_GSYM(lmmp_divexact_by15_):
#ifdef LMMP_WINDOWS
    push    rsi
    push    rdi
    push    rbx
    push    r12
    push    r13
    push    r14
    mov     rdi, rcx
    mov     rsi, rdx
    mov     rcx, r8
#else
    push    rbx
    push    r12
    push    r13
    push    r14
    mov     rcx, rdx
#endif
    movabs  rbx, 0xEEEEEEEEEEEEEEEE
    mov     r11d, 15
    movabs  r10, 0xEEEEEEEEEEEEEEEF
    xor     r8d, r8d
    sub     rcx, 4
    jb      Lby15_tail

.p2align 5
Lby15_loop:
    PAIR_PRODUCT 0
    mov     rdx, r12
    mulx    r14, r9, r11
    cmp     [rsi+8], r9
    adc     r14d, 0                     // carry with c=0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    // c' = (r14 + c) mod 15.
    lea     r8d, [r14+rdx]
    lea     r9d, [r8-15]
    cmp     r8d, 15
    cmovae  r8d, r9d
    mov     [rdi], rax
    mov     [rdi+8], r12

    PAIR_PRODUCT 16
    mov     rdx, r12
    mulx    r14, r9, r11
    cmp     [rsi+24], r9
    adc     r14d, 0                     // carry with c=0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    // c' = (r14 + c) mod 15.
    lea     r8d, [r14+rdx]
    lea     r9d, [r8-15]
    cmp     r8d, 15
    cmovae  r8d, r9d
    mov     [rdi+16], rax
    mov     [rdi+24], r12
    add     rsi, 32
    add     rdi, 32
    sub     rcx, 4
    jae     Lby15_loop

Lby15_tail:
    test    ecx, 2
    jz      Lby15_one
    test    ecx, 1
    jz      Lby15_two
    PAIR_PRODUCT 0
    mov     rdx, r12
    mulx    r14, r9, r11
    cmp     [rsi+8], r9
    adc     r14d, 0                     // carry with c=0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    // c' = (r14 + c) mod 15.
    lea     r8d, [r14+rdx]
    lea     r9d, [r8-15]
    cmp     r8d, 15
    cmovae  r8d, r9d
    mov     [rdi], rax
    mov     [rdi+8], r12
    add     rsi, 16
    add     rdi, 16
Lby15_one:
    test    ecx, 1
    jz      Lby15_done
    mov     rax, [rsi]
    sub     rax, r8
    imul    rax, r10
    mov     [rdi], rax
    jmp     Lby15_done
Lby15_two:
    PAIR_PRODUCT 0
    mov     rdx, r8
    mulx    r9, r13, r10
    imul    r8, rbx
    sub     r12, r8
    sub     rax, r13
    sbb     r12, r9
    mov     [rdi], rax
    mov     [rdi+8], r12
Lby15_done:
#ifdef LMMP_WINDOWS
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    pop     rdi
    pop     rsi
#else
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
#endif
    ret

#if defined(LMMP_MACOS)
.section __TEXT,__const
#elif defined(LMMP_WINDOWS)
.section .rdata,"dr"
#else
.section .rodata
#endif
.p2align 4
Lby3_table:
    // c*d^(-1) mod B^2, low limbs followed by high limbs.
    .quad 0x5555555555555556, 0, 0xAAAAAAAAAAAAAAAB, 0x5555555555555556, 0, 0xAAAAAAAAAAAAAAAB, 0x5555555555555556
    .quad 0x5555555555555555, 0, 0xAAAAAAAAAAAAAAAA, 0x5555555555555555, 0, 0xAAAAAAAAAAAAAAAA, 0x5555555555555555
    .quad 6, 4, 5, 6, 4, 5, 6          // 4 + c

#ifdef __ELF__
.section .note.GNU-stack,"",@progbits
#endif
