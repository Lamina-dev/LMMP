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
//                                mp_size_t l, mp_size_t w, mp_size_t shr);
// void lmmp_ssa_bfy_fused_(mp_ptr numc, mp_ptr numa, mp_ptr numb, mp_size_t l,
//                          mp_size_t w, mp_size_t shl, mp_limb_t* out);
// mp_limb_t lmmp_ssa_bfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb,
//                                 mp_size_t l, mp_size_t w);
// mp_limb_t lmmp_ssa_ibfy_aligned_(mp_ptr numc, mp_ptr numa, mp_ptr numb,
//                                  mp_size_t l, mp_size_t w);
//
//   Windows: numc=rcx, numa=rdx, numb=r8, l=r9, w=[rsp+40],
//            shl/shr=[rsp+48], out=[rsp+56]
//   SysV:    numc=rdi, numa=rsi, numb=rdx, l=rcx, w=r8, shl/shr=r9, out=[rsp+8]

#include "lmmp_asm.h"

.text

// rdi=numc, rsi=numa, rbx=numb, rcx=l, rax=w, r8=shift, r9=64-shift
.macro SSA_ENTER shifted, forward
#ifdef LMMP_WINDOWS
    mov     rax, [rsp+40]
.if \shifted
    mov     r10, [rsp+48]
.if \forward
    mov     r11, [rsp+56]
.endif
.endif
#else
    mov     rax, r8
.if \shifted
    mov     r10, r9
.if \forward
    mov     r11, [rsp+8]
.endif
.endif
#endif
    push    rbx
    push    rbp
    push    r12
    push    r13
.if \shifted
    push    r14
    push    r15
.endif
#ifdef LMMP_WINDOWS
    push    rdi
    push    rsi
    mov     rdi, rcx
    mov     rsi, rdx
    mov     rbx, r8
    mov     rcx, r9
#else
    mov     rbx, rdx
#endif
.if \shifted
    mov     r8, r10
    mov     r9d, 64
    sub     r9, r8
.if \forward
    mov     rbp, r11
.endif
.endif
.endm

.macro SSA_LEAVE shifted
#ifdef LMMP_WINDOWS
    pop     rsi
    pop     rdi
#endif
.if \shifted
    pop     r15
    pop     r14
.endif
    pop     r13
    pop     r12
    pop     rbp
    pop     rbx
    ret
.endm

// r15 holds the shifted-out bits of the previous difference.
.macro FWD_PAIR x, y, off
    mov     r10, [\x+\off]
    mov     r14, [\x+\off+8]
    mov     r12, [\y+\off]
    mov     rdx, [\y+\off+8]
    mov     r11, r10
    mov     r13, r14
    adcx    r11, r12
    adcx    r13, rdx
    not     r12
    not     rdx
    adox    r10, r12
    adox    r14, rdx
    mov     [rsi+\off], r11
    mov     [rsi+\off+8], r13
    shlx    r12, r10, r8
    shlx    rdx, r14, r8
    shrx    r10, r10, r9
    lea     r12, [r12+r15]
    lea     rdx, [rdx+r10]
    shrx    r15, r14, r9
    mov     [rdi+\off], r12
    mov     [rdi+\off+8], rdx
.endm

.macro FWD_ONE x, y
    mov     r10, [\x]
    mov     r12, [\y]
    mov     r11, r10
    adcx    r11, r12
    not     r12
    adox    r10, r12
    mov     [rsi], r11
    shlx    r12, r10, r8
    lea     r14, [r15+r12]
    mov     [rdi], r14
    shrx    r15, r10, r9
.endm

// r10 holds numb[i] on entry. The last lookahead is numb[l].
.macro INV_PAIR sum, diff, off
    mov     r11, [rbx+\off+8]
    shrx    rbp, r10, r8
    shlx    r12, r11, r9
    lea     r13, [rbp+r12]
    mov     r10, [rbx+\off+16]
    shrx    rbp, r11, r8
    shlx    r12, r10, r9
    mov     r14, [rsi+\off]
    lea     rdx, [rbp+r12]
    mov     r15, r14
    mov     rbp, [rsi+\off+8]
    mov     r12, rbp
    adcx    r14, r13
    adcx    rbp, rdx
    not     r13
    not     rdx
    adox    r15, r13
    adox    r12, rdx
    mov     [\sum+\off], r14
    mov     [\sum+\off+8], rbp
    mov     [\diff+\off], r15
    mov     [\diff+\off+8], r12
.endm

.macro INV_ONE sum, diff
    mov     r11, [rbx+8]
    shrx    rbp, r10, r8
    shlx    r12, r11, r9
    lea     r13, [rbp+r12]
    mov     r14, [rsi]
    mov     r15, r14
    adcx    r14, r13
    not     r13
    adox    r15, r13
    mov     [\sum], r14
    mov     [\diff], r15
    mov     r10, r11
.endm

.macro ALIGNED_PAIR x, y, sum, diff, off
    mov     rax, [\x+\off]
    mov     r9,  [\x+\off+8]
    mov     r10, [\y+\off]
    mov     r12, [\y+\off+8]
    mov     r11, rax
    mov     r13, r9
    adcx    rax, r10
    adcx    r9,  r12
    not     r10
    not     r12
    adox    r11, r10
    adox    r13, r12
    mov     [\sum+\off], rax
    mov     [\sum+\off+8], r9
    mov     [\diff+\off], r11
    mov     [\diff+\off+8], r13
.endm

.macro ALIGNED_ONE x, y, sum, diff
    mov     rax, [\x]
    mov     r10, [\y]
    mov     r11, rax
    adcx    rax, r10
    not     r10
    adox    r11, r10
    mov     [\sum], rax
    mov     [\diff], r11
.endm

// CF = carry, OF = 1 - borrow. Only LEA and JRCXZ update/test counters.
.macro SSA_SCAN kind, lo, hi, rem, rem32, sum=rsi, diff=rdi
    mov     \rem32, ecx
    and     \rem32, 7
    shr     rcx, 3
    add     r11d, r11d
    jrcxz   .Lempty\@
    jmp     .Lloop\@
.Lempty\@:
    jmp     .Ltail\@
.p2align 5
.Lloop\@:
.irp off, 0, 16, 32, 48
.ifc \kind,ALIGNED
    ALIGNED_PAIR \lo, \hi, \sum, \diff, \off
.else
    \kind\()_PAIR \lo, \hi, \off
.endif
.endr
    lea     rbx, [rbx+64]
    lea     rsi, [rsi+64]
    lea     rdi, [rdi+64]
    lea     rcx, [rcx-1]
    jrcxz   .Ltail\@
    jmp     .Lloop\@
.Ltail\@:
    mov     rcx, \rem
.Lsmall\@:
    jrcxz   .Lend\@
.ifc \kind,ALIGNED
    ALIGNED_ONE \lo, \hi, \sum, \diff
.else
    \kind\()_ONE \lo, \hi
.endif
    lea     rbx, [rbx+8]
    lea     rsi, [rsi+8]
    lea     rdi, [rdi+8]
    lea     rcx, [rcx-1]
    jmp     .Lsmall\@
.Lend\@:
.endm

.macro FWD_START
    push    rdi
    push    rax
    lea     rdi, [rdi+rax*8]
    sub     rcx, rax
    mov     r11d, 0x40000000    // CF = 0, OF = 1 after doubling
.endm

.macro FWD_NEXT
    movzx   eax, al
    lea     r11d, [rax+1]
    shl     r11d, 30            // CF = carry, OF = 1 after doubling
    pop     rcx                 // w
    pop     rdi
.endm

.macro INV_START
    sub     rcx, rax
    push    rsi
    push    rdi
    push    rcx                 // l - w
    lea     rsi, [rsi+rcx*8]
    lea     rdi, [rdi+rcx*8]
    mov     rcx, rax
    mov     r11d, 0x40000000
.endm

.macro INV_NEXT
    setno   al                  // next carry = previous borrow
    setnc   dl                  // next OF = 1 - previous carry
    movzx   r11d, al
    xor     dl, al
    movzx   edx, dl
    lea     r11d, [rdx+r11*2]   // bits 31:30 = CF, CF xor OF after shift
    shl     r11d, 30
    pop     rcx
    pop     rdi
    pop     rsi
.endm

.macro SSA_PACK
    setc    al
    setno   dl
    movzx   eax, al
    movzx   edx, dl
    lea     eax, [rdx+rax*2]
.endm

// ======================================
// lmmp_ssa_bfy_fused_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_bfy_fused_)
.p2align 6
ASM_GSYM(lmmp_ssa_bfy_fused_):
    SSA_ENTER 1, 1
    FWD_START
    mov     r15d, 0
    SSA_SCAN FWD, rsi, rbx, rax, eax

    setc    al
    setno   dl
    movzx   edx, dl
    shlx    rdx, rdx, r8
    sub     r15, rdx            // high bits - (borrow << shl)
    sbb     r14, r14            // unsigned underflow mask
    mov     r13, r14
    and     r14, r15
    not     r13
    and     r13, r15
    neg     r14
    mov     [rbp], r13          // chp
    mov     [rbp+8], r14        // chn

    FWD_NEXT
    mov     r15d, 0
    SSA_SCAN FWD, rbx, rsi, rax, eax
    SSA_PACK
    mov     [rbp+16], r15
    mov     [rbp+24], rax
    SSA_LEAVE 1

// ======================================
// lmmp_ssa_ibfy_fused_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_ibfy_fused_)
.p2align 6
ASM_GSYM(lmmp_ssa_ibfy_fused_):
    SSA_ENTER 1, 0
    mov     r10, [rbx]
    INV_START
    SSA_SCAN INV, rdi, rsi, rax, eax
    INV_NEXT
    SSA_SCAN INV, rsi, rdi, rax, eax
    SSA_PACK
    SSA_LEAVE 1

// ======================================
// lmmp_ssa_bfy_aligned_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_bfy_aligned_)
.p2align 6
ASM_GSYM(lmmp_ssa_bfy_aligned_):
    SSA_ENTER 0, 1
    FWD_START
    SSA_SCAN ALIGNED, rsi, rbx, r8, r8d
    setno   bpl                 // chn
    setc    al
    FWD_NEXT
    SSA_SCAN ALIGNED, rbx, rsi, r8, r8d
    SSA_PACK
    movzx   ebp, bpl
    lea     eax, [rax+rbp*4]
    SSA_LEAVE 0

// ======================================
// lmmp_ssa_ibfy_aligned_
// ======================================
ASM_IMPL_FUNC(lmmp_ssa_ibfy_aligned_)
.p2align 6
ASM_GSYM(lmmp_ssa_ibfy_aligned_):
    SSA_ENTER 0, 0
    INV_START
    SSA_SCAN ALIGNED, rsi, rbx, r8, r8d, rdi, rsi
    INV_NEXT
    SSA_SCAN ALIGNED, rsi, rbx, r8, r8d
    SSA_PACK
    SSA_LEAVE 0
