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

#ifndef __LMMP_MACRO_H__
#define __LMMP_MACRO_H__

#include "lmmp/lmmp.h"

// 内部库和开发程序复用公共接口的导出、导入规则。发布库保留普通外部链接。
#if defined(LMMP_INTERNAL_BUILD) || defined(LMMP_INTERNAL_USE)
    #define LMMP_IMPL LMMP_API
#else
    #define LMMP_IMPL
#endif

// 调优库通过聚合参数头提供记录宏，其他构建不求值。
#ifndef LMMP_TUNE
    #define LMMP_TUNE_HIT(path) ((void)0)
    #define LMMP_TUNE_RECORD(name, value) ((void)0)
#endif

/* 编译期断言统一入口：宏定义放内部头，断言调用只放 .c 文件，
   公共头 lmmp.h 不做任何静态断言，避免影响所有包含者。 */
#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L
    #define LMMP_STATIC_ASSERT _Static_assert
#elif defined(__cplusplus) && __cplusplus >= 201103L
    #define LMMP_STATIC_ASSERT static_assert
#else
    // C99/C89 fallback (no message)
    #define LMMP_STATIC_ASSERT(cond, msg) typedef char lmmp_static_assert_##__LINE__[(cond) ? 1 : -1]
#endif

/*
 保守向量化豁免（用于源文件级体积控制）：GCC -O3 的 dynamic 向量化成本
 模型会对 limb 级 C 循环做投机向量化 + 运行时版本化——每个此类循环同时
 生成向量主循环与标量回退两份代码；对热点已由手写汇编承担、或主体为
 调用耗时较高的编译单元，版本化纯属体积膨胀而无运行收益。
 使用本宏的文件退回 very-cheap 档（即 -O2 的默认成本模型），仅保留
 明显受益的向量化。Clang 的 -O3 无此投机版本化行为，且不识别
 #pragma GCC optimize，故对其静默跳过。
*/
#if defined(__GNUC__) && !defined(__clang__)
    #define LMMP_VECT_CONSERVATIVE _Pragma("GCC optimize(\"vect-cost-model=very-cheap\")")
#else
    #define LMMP_VECT_CONSERVATIVE
#endif

/*
 禁止内联：用于大体量算法体（整段阶梯/判定内核）的函数——被小型包装入口
 （如 is_prime 家族的试除包装）内联会造成代码复制与 I-cache 膨胀，而单次
 调用开销相对函数体耗时可忽略。注意与每 bit/每 limb 热循环内的小助手相反：
 那类函数的常量传播与内联是性能来源，禁用外联属性是负收益（勿对热循环
 助手使用）。跨编译单元（无 LTO）本就不可内联，本属性只影响同单元调用方，
 但 Linux 构建 -fno-semantic-interposition 会放开导出函数的内联，故对
 可能被同单元入口内联的导出接口也应显式标注。
*/
#if defined(__GNUC__) || defined(__clang__)
    #define LMMP_NOINLINE __attribute__((noinline))
#else
    #define LMMP_NOINLINE
#endif

#endif  // __LMMP_MACRO_H__
