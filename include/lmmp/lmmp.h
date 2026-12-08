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

#ifndef LMMP_LMMP_H
#define LMMP_LMMP_H

/*
    本库的实现部分灵感来源于或改编自

                GNU-MP (https://gmplib.org/),
                FLINT (https://www.flintlib.org/),

    符号说明:

        B           基数，已被硬编码为 2^64

        [p,n,b]     表示指针p指向的、以b为基数的n位数
                    p[i-1] 代表其第i位最低有效位 (0<i<=n)
                    如果省略b，则默认基数为B。通常情况下，
                    用此符号表示函数参数时，一般暗指高位不存在0，
                    在不太严格场景中，比如乘法和加减法中，即使存在高位0
                    通常也不会导致错误，在严格的除法或者其他运算中，会强调
                    高位不能是0。
                    用此符号表示函数返回值时，也表示将会写入的区间，
                    即使可能写入为0。

        sep         指针指向的内存区域完全分离

        eqsep       完全相同的内存区域或者完全分离

                    备注：我们都假定地址是向上增长的，dst <= num+1
                    的内存布局可以这样表示
                            dst ──┐
                   num ──┐        |00000000|00000000|
                         |********|********|

        MSB(x)      x的最高有效位，比如最高有效位为1，MSB(x)=1
                    代表 x >= B / 2

        [x|y]       x或y，用于表示参数或返回值的取值范围

*/

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(LMMP_WINDOWS)
    // Windows: MinGW GCC / GNU-driver clang
    #if defined(LIBLMMP_EXPORTS)
        #define LMMP_API __declspec(dllexport)
    #else
        #define LMMP_API __declspec(dllimport)
    #endif
#else
    // Linux/macOS: GCC / Clang
    #define LMMP_API __attribute__((visibility("default")))
#endif

#if defined(LMMP_ASM)
#if defined(LMMP_ASM_X64) || defined(LMMP_ASM_ARM64)
#else
#error "LMMP_ASM is only supported on x86_64 or arm64 platforms"
#endif
#endif

typedef uint8_t mp_byte_t;           // 字节类型 (8位无符号整数)
typedef uint64_t mp_limb_t;          // 基本运算单元(limb)类型 (64位无符号整数)
typedef uint64_t mp_size_t;          // 表示limb数量的无符号整数类型
typedef int64_t mp_slimb_t;          // 有符号limb类型 (64位有符号整数)
typedef int64_t mp_ssize_t;          // 表示limb数量的有符号整数类型
typedef mp_limb_t* mp_ptr;           // 指向limb类型的指针
typedef const mp_limb_t* mp_srcptr;  // 指向const limb类型的指针（源操作数指针）
typedef size_t mp_bitcnt_t;          // 表示bit数量的无符号整数类型

#define LMMP_MAX_ALIGN 16  // 最大对齐单位（字节）

#define LIMB_BITS 64
#define LIMB_BYTES 8
#define LOG2_LIMB_BITS 6
#define LIMB_MAX (~(mp_limb_t)0)
#define LLIMB_BITS 32
#define LLIMB_BYTES 4
#define LLIMB_MASK ((mp_limb_t)0xffffffff)

#if defined(LMMP_WINDOWS)
    #if defined(__clang__)
        #define LMMP_THREAD_LOCAL __declspec(thread)
    #else
        #define LMMP_THREAD_LOCAL __thread
    #endif
#elif defined(__GNUC__) || defined(__clang__)
    #define LMMP_THREAD_LOCAL __thread
#else
    #define LMMP_THREAD_LOCAL _Thread_local
#endif

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L
    #define STATIC_ASSERT _Static_assert
#elif defined(__cplusplus) && __cplusplus >= 201103L
    #define STATIC_ASSERT static_assert
#else
    // C99/C89 fallback (no message)
    #define STATIC_ASSERT(cond, msg) typedef char static_assert_##__LINE__[(cond) ? 1 : -1]
#endif

STATIC_ASSERT(sizeof(void*) == 8, "64-bit architecture required");

#undef STATIC_ASSERT

#ifdef __cplusplus
    /* C++ */
    #if __cplusplus >= 201103L
        /* C++11 and higher */
        #define LMMP_NORETURN [[noreturn]]
    #else
        #if defined(__GNUC__) || defined(__clang__)
            #define LMMP_NORETURN __attribute__((noreturn))
        #else
            #define LMMP_NORETURN /* no definition */
        #endif
    #endif
#else
    /* C  */
    #if defined(__STDC_VERSION__)
        #if __STDC_VERSION__ >= 202311L
            /* C23 and higher */
            #define LMMP_NORETURN [[noreturn]]
        #elif __STDC_VERSION__ >= 201112L
            /* C11 / C17 */
            #define LMMP_NORETURN _Noreturn
        #endif
    #endif

    /* fallback */
    #ifndef LMMP_NORETURN
        #if defined(__GNUC__) || defined(__clang__)
            #define LMMP_NORETURN __attribute__((noreturn))
        #else
            #define LMMP_NORETURN /* no definition */
        #endif
    #endif
#endif

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 202311L
    /* C23 std */
    #define LMMP_ASSUME(expr) do { [[assume(expr)]]; } while(0)
#elif defined(__clang__)
    /* Clang */
    #define LMMP_ASSUME(expr) __builtin_assume(expr)
#elif defined(__GNUC__)
    /* GCC */
    #if __GNUC__ >= 13
        /* GCC 13+ */
        #define LMMP_ASSUME(expr) do { __attribute__((assume(expr))); } while(0)
    #else
        /* GCC 13 lower */
        #define LMMP_ASSUME(expr) do { if (!(expr)) __builtin_unreachable(); } while(0)
    #endif
#else
    /* fallback noassume */
    #define LMMP_ASSUME(expr) ((void)(expr))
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


typedef enum {
    LMMP_ERROR_ASSERT_FAILURE = 1,
    LMMP_ERROR_DEBUG_ASSERT_FAILURE = 2,
    LMMP_ERROR_PARAM_ASSERT_FAILURE = 3,
    LMMP_ERROR_MEMORY_ALLOC_FAILURE = 4,
    LMMP_ERROR_MEMORY_FREE_FAILURE = 5,
    LMMP_ERROR_OUT_OF_BOUNDS = 6,
    LMMP_ERROR_MEMORY_LEAK = 7,
    LMMP_ERROR_UNEXPECTED_ERROR = 8
} lmmp_error_t;

/**
 * @brief LMMP 全局退出函数指针类型
 * @param type 退出类型（可以查看lmmp_abort函数对此参数的说明，这里不再重复）
 * @param msg 退出信息，取决于type
 * @param func 退出处的函数名
 * @param line 退出处的行号
 */
typedef void (*lmmp_abort_fn)(lmmp_error_t type, const char* msg, const char* func, int line);

/**
 * @brief 设置 LMMP 全局退出函数（所有线程均生效）
 * @param func 退出函数指针，可以为NULL
 * @warning 请注意，我们将不会对 func 的调用做任何保护，因此请不要在 func 里做任何危险的操作，
 *          本库的开发者不对 func 函数的调用产生的影响做任何保证。
 * @note 若 func 为 NULL，则代表使用默认的退出机制。lmmp_abort 函数被标记为无返回值，因此
 *       设置的函数也应当无返回值，即使自定义的func函数真的会返回了，那么也将会调用 abort 函数中断程序。
 * @return 返回之前的退出函数指针，若原指针为NULL，则返回NULL。
 */
LMMP_API lmmp_abort_fn lmmp_set_abort_fn(lmmp_abort_fn func);

/**
 * @brief LMMP 全局退出函数，内部错误或断言失败时调用，若设置了全局退出函数，则会调用该函数，否则会调用默认的退出函数。
 * @param msg 退出信息，assert类型的错误信息通常仅包含断言内容，其他类型的错误则因类型不同而不同。
 * @param func 退出处的函数名
 * @param line 退出处的行号
 * @param type 退出类型。有以下几个类型：
 *
 *        1. ASSERT_FAILURE （枚举值为1）为lmmp_assert触发的退出，lmmp_assert触发的普通退出几乎不可能发生，
 *             其通常代表不可能发生的计算错误，可能表明程序执行此处时必须正确的输入错误。比如预期无进位的加法产生了进位。
 *             此类错误不可接受，会导致计算无法继续进行，导致程序崩溃。
 *
 *        2. DEBUG_ASSERT_FAILURE （枚举值为2）为lmmp_debug_assert触发的退出。其通常表明预期之外的错误，
 *             这通常是调用者的UB，如无UB的情况下触发此错误；也可能是LMMP内部的逻辑错误，开发者期待的输入错误，
 *             在该逻辑处仅简单考虑了某些情况。如有此类错误，可以报告给开发者。此类型只会在定义了
 *             LMMP_DEBUG_ASSERT_CHECK 宏为 1 的情况下才会触发。
 *
 *        3. PARAM_ASSERT_FAILURE （枚举值为3）为参数检查失败导致的退出。其通常表明调用者传入了无效的参数，
 *             导致函数的行为不符合预期。此类错误不可接受，会导致计算无法继续进行，导致程序崩溃。此类型的错误只有在
 *             定义了 LMMP_DEBUG_PARAM_ASSERT_CHECK 宏为 1 的情况下才会触发。
 *
 *        4. MEMORY_ALLOC_FAILURE （枚举值为4）为内存分配失败退出。在使用堆分配器时，申请内存失败，导致触发此错误。
 *             此类型错误不受明确的宏调控，Realse模式下，会保留必要的触发场景，部分场景下，在一些检查宏定义时，可能会额外触发此错误。
 *
 *        5. MEMORY_FREE_FAILURE （枚举值为5）表示释放无效地址、重复释放或检查到释放后的写入。
 *
 *        6. OUT_OF_BOUNDS （枚举值为6）表示检查到分配块的边界被覆盖。
 *
 *        7. MEMORY_LEAK （枚举值为7）表示检查点存在调用方未释放的块，或反初始化时存在活跃的临时分配。
 *
 *        8. UNEXPECTED_ERROR （枚举值为8）为其他未知错误导致的退出。
 *
 * @warning LMMP内部中断都将会调用此函数，如果全局退出函数为NULL，则使用默认的退出函数，会打印出全部错误信息，并调用
 *          abort 函数中断程序。自定义全局退出函数请通过 lmmp_set_abort_fn 函数进行设置。请不要在全局退出函数里做任
 *          何危险的操作，本库的开发者不对其调用产生的影响做任何保证。
 */
LMMP_NORETURN LMMP_API void lmmp_abort(lmmp_error_t type, const char *msg, const char *func, int line);

/**
 * @brief 使用 C 标准库分配 size 字节。分配失败时调用 lmmp_abort。
 * @warning size>0
 * @return 非空指针。
 */
LMMP_API void* lmmp_alloc(size_t size);

/**
 * @brief 使用 C 标准库调整内存。分配失败时调用 lmmp_abort。
 * @warning size>0
 * @return 非空指针。ptr 为空时返回新分配的内存。
 */
LMMP_API void* lmmp_realloc(void* ptr, size_t size);

/**
 * @brief 以 C 标准库的 free 语义释放内存。
 * @note ptr 可以为 NULL
 */
LMMP_API void lmmp_free(void* ptr);

/**
 * @brief 计算绝对值
 */
#define LMMP_ABS(x) ((x) >= 0 ? (x) : -(x))
/**
 * @brief 返回两个数中的较小值
 */
#define LMMP_MIN(l, o) ((l) < (o) ? (l) : (o))
/**
 * @brief 返回两个数中的较大值
 */
#define LMMP_MAX(h, i) ((h) > (i) ? (h) : (i))
/**
 * @brief 交换两个变量的值
 */
#define LMMP_SWAP(x, y, type) \
    do {                      \
        type _swap_ = (x);    \
        (x) = (y);            \
        (y) = _swap_;         \
    } while (0)
/**
 * @brief 检查n是否为2的幂次方
 */
#define LMMP_POW2_Q(n) (((n) & ((n) - 1)) == 0)
/**
 * @brief 将a向上取整到m的倍数
 */
#define LMMP_ROUND_UP_MULTIPLE(a, m) ((a) + (m) - 1 - ((a) + (m) - 1) % (m))

// 内存拷贝宏：拷贝n个limb（每个8字节），使用memmove保证重叠安全
#define lmmp_copy(dst, src, n) memmove((dst), (src), ((size_t)(n) << 3))
// 内存置零宏：将n个limb置零（每个8字节）
#define lmmp_zero(dst, n) memset((dst), 0, ((size_t)(n) << 3))

// 断言宏：检查条件x是否成立，不成立则触发段错误（严格的错误检查）
// RELEASE 版本也会检查
// 不可使用有副作用的表达式
#define lmmp_assert(x)                                                     \
    do {                                                                   \
        if (!(x)) {                                                        \
            lmmp_abort(LMMP_ERROR_ASSERT_FAILURE, #x, __func__, __LINE__); \
        }                                                                  \
    } while (0)

#if LMMP_DEBUG_ASSERT_CHECK == 1
// 调试断言宏：检查条件x是否成立，不成立则触发段错误（调试版本）
#define lmmp_debug_assert(x)                                                     \
    do {                                                                         \
        if (!(x)) {                                                              \
            lmmp_abort(LMMP_ERROR_DEBUG_ASSERT_FAILURE, #x, __func__, __LINE__); \
        }                                                                        \
    } while (0)
#else
// 调试断言宏：检查条件x是否成立，不成立则触发段错误（调试版本）
#define lmmp_debug_assert(x) LMMP_ASSUME(x)
#endif

#if LMMP_DEBUG_PARAM_ASSERT_CHECK == 1
#define lmmp_param_assert(x)                                                     \
    do {                                                                         \
        if (!(x)) {                                                              \
            lmmp_abort(LMMP_ERROR_PARAM_ASSERT_FAILURE, #x, __func__, __LINE__); \
        }                                                                        \
    } while (0)
#else
#define lmmp_param_assert(x) LMMP_ASSUME(x)
#endif

/**
 * @brief 填充[begin,end)内的数组，值为val
 * @param begin 起始指针（含）
 * @param end 终止指针（不含）
 * @param val 填充值
 * @warning begin!=NULL, end!=NULL
 * @note 如果begin>=end，将不会进行操作
 */
LMMP_API void lmmp_fill(mp_ptr begin, mp_ptr end, mp_limb_t val);

/**
 * @brief 填充从dst开始的长度为len的数组，值为val
 * @param dst 目标数组
 * @param len 填充长度
 * @param val 填充值
 * @warning dst!=NULL
 * @note 如果len==0，将不会进行操作
 */
LMMP_API void lmmp_fill_n(mp_ptr dst, mp_size_t len, mp_limb_t val);

/**
 * @brief 初始化当前线程的库内持久资源，并登记一个进程引用。
 * @note TEMP 缓冲池为线程局部，首次使用时建立。素数位图、试除表和十进制幂表
 *       为进程共享，首次使用时建立一次，供所有线程读取。本函数幂等：同一线程
 *       重复调用只登记一个引用。
 */
LMMP_API void lmmp_global_init(void);

/**
 * @brief 释放当前线程的库内持久资源，并注销一个进程引用。
 * @note 释放本线程的 TEMP 缓冲池。三张共享表仅在进程引用归零（最后一个线程
 *       注销）时释放，归零后再次 init 可重建。再次建立缓冲池时调用 lmmp_global_init。
 * @warning 当前线程须无活动 TEMP 分配。线程退出前应调用此函数以归还线程资源。
 *          最后一次 deinit 不得与任何库调用并发；使用共享表期间须持有 init 引用。
 *          持表锁时 fork 会使子进程死锁，仅可在单线程期 fork。
 */
LMMP_API void lmmp_global_deinit(void);

#ifdef __cplusplus
}  // extern "C"
#endif

#endif  // LMMP_LMMP_H
