/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation; either version 3 of
 *  the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library.  If not, see
 *  <https://www.gnu.org/licenses/>.
 *
 *  SPDX-License-Identifier: LGPL-3.0-or-later
 */


#ifndef __LMMP_X64_ASM_H__
#define __LMMP_X64_ASM_H__

.intel_syntax noprefix

#ifdef LMMP_MACOS
#define ASM_GSYM(s) _##s
#else
#define ASM_GSYM(s) s
#endif

#ifdef LMMP_WINDOWS
#define rx0 rcx
#define rx1 rdx
#define rx2 r8
#define rx3 r9
#define CALL(name) call name
#else
#define rx0 rdi
#define rx1 rsi
#define rx2 rdx
#define rx3 rcx
#ifdef LMMP_MACOS
#define CALL(name) call name
#else
#define CALL(name) call name@PLT
#endif
#endif

// 仅用于函数入口。COFF 函数类型保证导入库生成函数跳转。
#ifdef LMMP_WINDOWS
#define ASM_FUNC(s) .def ASM_GSYM(s); .scl 2; .type 32; .endef; .globl ASM_GSYM(s)
#define ASM_API_FUNC(s) ASM_FUNC(s); .section .drectve,"yn"; .ascii " -export:", #s; .text
#define ASM_PRIVATE_FUNC(s) ASM_FUNC(s)
#elif defined(__ELF__)
#define ASM_API_FUNC(s) .type ASM_GSYM(s), %function; .globl ASM_GSYM(s)
#define ASM_PRIVATE_FUNC(s) ASM_API_FUNC(s); .hidden ASM_GSYM(s)
#else
#define ASM_API_FUNC(s) .globl ASM_GSYM(s)
// Darwin arm64 把分号后的内容视为注释，直接声明私有外部符号。
#define ASM_PRIVATE_FUNC(s) .private_extern ASM_GSYM(s)
#endif

#ifdef LMMP_INTERNAL_BUILD
#define ASM_IMPL_FUNC(s) ASM_API_FUNC(s)
#else
#define ASM_IMPL_FUNC(s) ASM_PRIVATE_FUNC(s)
#endif

#ifdef __ELF__
.section .note.GNU-stack,"",@progbits
#endif

#endif /* __LMMP_X64_ASM_H__ */
