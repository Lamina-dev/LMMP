/**
 *  Copyright (C) 2026-2027 HJimmyK (Jericho Knox)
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

#ifndef __LMMP_LONGLONG_H__
#define __LMMP_LONGLONG_H__

#if defined(LMMP_ASM_X64) && (defined(__GNUC__) || defined(__clang__))
#include <x86intrin.h>
#endif

#include <stdint.h>

#if defined(__GNUC__) || defined(__clang__)
// cnt = ctz(x)
// r = x >> cnt
// assume x is non-zero
#define ctz_shr_u64(r, x, cnt)        \
    do {                              \
        unsigned long long _x_ = (x); \
        (cnt) = __builtin_ctzll(_x_); \
        (r) = _x_ >> (cnt);           \
    } while (0)
// cnt = clz(x)
// r = x << cnt
// assume x is non-zero
#define clz_shl_u64(r, x, cnt)                    \
    do {                                          \
        unsigned long long _x_ = (x);             \
        (cnt) = __builtin_clzll(_x_);             \
        (r) = (unsigned long long)(_x_ << (cnt)); \
    } while (0)
#else
// cnt = ctz(x)
// r = x >> cnt
// assume x is non-zero
#define ctz_shr_u64(r, x, cnt)   \
    do {                         \
        uint64_t _x_ = (x);      \
        int _i_ = 0;             \
        while ((_x_ & 1) == 0) { \
            _i_++;               \
            _x_ >>= 1;           \
        }                        \
        cnt = _i_;               \
        (r) = _x_;               \
    } while (0)
// cnt = clz(x)
// r = x << cnt
// assume x is non-zero
#define clz_shl_u64(r, x, cnt)                       \
    do {                                             \
        uint64_t _x_ = (x);                          \
        int _c_ = 0;                                 \
        while ((_x_ & 0x8000000000000000ULL) == 0) { \
            _c_++;                                   \
            _x_ <<= 1;                               \
        }                                            \
        (cnt) = _c_;                                 \
        (r) = _x_;                                   \
    } while (0)
#endif

#if defined(__GNUC__) || defined(__clang__)
// cnt = ctz(x)
// r = x >> cnt
// assume x is non-zero
#define ctz_shr_u32(r, x, cnt)      \
    do {                            \
        unsigned int _x_ = (x);     \
        (cnt) = __builtin_ctz(_x_); \
        (r) = _x_ >> (cnt);         \
    } while (0)
// cnt = clz(x)
// r = x << cnt
// assume x is non-zero
#define clz_shl_u32(r, x, cnt)      \
    do {                            \
        unsigned int _x_ = (x);     \
        (cnt) = __builtin_clz(_x_); \
        (r) = _x_ << (cnt);         \
    } while (0)
#else
// cnt = ctz(x)
// r = x >> cnt
// assume x is non-zero
#define ctz_shr_u32(r, x, cnt)    \
    do {                          \
        uint32_t _x_ = (x);       \
        int _i_ = 0;              \
        while ((_x_ & 1U) == 0) { \
            _i_++;                \
            _x_ >>= 1;            \
        }                         \
        cnt = _i_;                \
        (r) = _x_;                \
    } while (0)
// cnt = clz(x)
// r = x << cnt
// assume x is non-zero
#define clz_shl_u32(r, x, cnt)             \
    do {                                   \
        uint32_t _x_ = (x);                \
        int _c_ = 0;                       \
        while ((_x_ & 0x80000000U) == 0) { \
            _c_++;                         \
            _x_ <<= 1;                     \
        }                                  \
        (cnt) = _c_;                       \
        (r) = _x_;                         \
    } while (0)
#endif

static inline void _umul64to128_(uint64_t a, uint64_t b, uint64_t *low, uint64_t *high) {
#if (defined(__GNUC__) || defined(__clang__))
    __uint128_t prod = (__uint128_t)a * b;
    *low = (uint64_t)prod;
    *high = (uint64_t)(prod >> 64);
#else
    uint64_t ah = a >> 32, bh = b >> 32;
    a = (uint32_t)a, b = (uint32_t)b;
    uint64_t r0 = a * b, r1 = a * bh, r2 = ah * b, r3 = ah * bh;
    r3 += (r1 >> 32) + (r2 >> 32);
    r1 = (uint32_t)r1, r2 = (uint32_t)r2;
    r1 += r2;
    r1 += (r0 >> 32);
    *high = r3 + (r1 >> 32);
    *low = (r1 << 32) | (uint32_t)r0;
#endif
}

static inline uint64_t _umul64to64hi_(uint64_t a, uint64_t b) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__SIZEOF_INT128__)
    __uint128_t t = (__uint128_t)a * (__uint128_t)b;
    return (uint64_t)(t >> 64);
#else
    uint64_t ah = a >> 32, bh = b >> 32;
    a = (uint32_t)a, b = (uint32_t)b;
    uint64_t r0 = a * b, r1 = a * bh, r2 = ah * b, r3 = ah * bh;
    r3 += (r1 >> 32) + (r2 >> 32);
    r1 = (uint32_t)r1, r2 = (uint32_t)r2;
    r1 += r2;
    r1 += (r0 >> 32);
    return r3 + (r1 >> 32);
#endif
}

static inline void _umul128to256_(uint64_t a_high, uint64_t a_low, uint64_t b_high, uint64_t b_low, uint64_t rr[4]) {
    /*
        | res0 | res1 | res2 | res3 |
        |  p0l |  p0h |      |      |
               |  p1l |  p1h |      |
               |  p2l |  p2h |      |
               |      |  p3l |  p3h |
    */
#if defined(LMMP_ASM_X64) && defined(__GNUC__) && !defined(__clang__)
    /* 4×mulx + 运行累加：p1/p2/p3 依次流入 r8/r9 暂存（以 clobber 声明，
       乱序重命名消除 WAR），每个部分积以 add/adcx/adc 三连加进累加器
       （进位至多 1，res3 侧经 adc $0 传播）。相对九输出分解式，asm
       边界同时保活的寄存器由 9 输出 + rdx 压缩为 4 输出 + r8/r9/rdx */
    uint64_t r0, r1, r2, r3;
    __asm__(
        "movq   %[al], %%rdx            \n\t"
        "mulxq  %[bl], %[r0], %[r1]     \n\t"  // p0 = al*bl
        "xorq   %[r2], %[r2]            \n\t"
        "xorq   %[r3], %[r3]            \n\t"
        "mulxq  %[bh], %%r8, %%r9       \n\t"  // p1 = al*bh
        "movq   %[ah], %%rdx            \n\t"
        "addq   %%r8, %[r1]             \n\t"  // res1 += p1l
        "adcxq  %%r9, %[r2]             \n\t"  // res2 += p1h + c
        "adcq   $0, %[r3]               \n\t"
        "mulxq  %[bl], %%r8, %%r9       \n\t"  // p2 = ah*bl
        "addq   %%r8, %[r1]             \n\t"
        "adcxq  %%r9, %[r2]             \n\t"
        "adcq   $0, %[r3]               \n\t"
        "mulxq  %[bh], %%r8, %%r9       \n\t"  // p3 = ah*bh
        "addq   %%r8, %[r2]             \n\t"  // res2 += p3l
        "adcxq  %%r9, %[r3]             \n\t"  // res3 += p3h + c
        : [r0] "=&r"(r0), [r1] "=&r"(r1), [r2] "=&r"(r2), [r3] "=&r"(r3)
        : [ah] "rm"(a_high), [al] "rm"(a_low), [bh] "rm"(b_high), [bl] "rm"(b_low)
        : "cc", "rdx", "r8", "r9");
    rr[0] = r0;
    rr[1] = r1;
    rr[2] = r2;
    rr[3] = r3;
#elif defined(LMMP_ASM_X64) && defined(__clang__)
    /* clang-x64 组合式：clang 的 mulhi 识别/进位融合/双移位合并把本
       形态编成与手写 asm 同构体且无块边界额外开销（asm 块输出强制驻活使
       栈流量×3、调度冻结，探针 ladder 慢 1.7×）；GCC 无此融合（组合
       式朴素展开 30+ 条指令），x64-GCC 走上方 asm。位置在 u128
       typedef 之前，此处直接用 __uint128_t */
    __uint128_t p00 = (__uint128_t)a_low * b_low;
    __uint128_t p01 = (__uint128_t)a_low * b_high;
    __uint128_t p10 = (__uint128_t)a_high * b_low;
    __uint128_t p11 = (__uint128_t)a_high * b_high;
    __uint128_t mid = p01 + p10;
    __uint128_t cm = mid < p01; /* 129 位交叉和进位，属 hi 的第 64 位 */
    __uint128_t l = (mid << 64) + p00;
    __uint128_t cl = l < p00; /* 进位属 hi 的第 0 位 */
    __uint128_t h = p11 + (mid >> 64) + cl + (cm << 64);
    rr[0] = (uint64_t)l;
    rr[1] = (uint64_t)(l >> 64);
    rr[2] = (uint64_t)h;
    rr[3] = (uint64_t)(h >> 64);
#elif defined(LMMP_ASM_ARM64) && (defined(__GNUC__) || defined(__clang__))
    /* 8×(mul|umulh) + adds/adcs 标志链收尾，共 14 条：C 语句间无法保活
       NZCV 进位，纯 C 形态最少 21 条（进位须 cset 物化）。关键次序：
       p11h 在 CF=tc（交叉和 129 位顶）后立即 adc xzr 吸收进位（免 cset
       与额外寄存器），随后 r1/r2/r3 三连以 adds/adcs/adc 单进位链收拢
       （列和第三项恒 <=1，进位至多 1）。r1/r2 输出寄存器兼作交叉积
       暂存（写终值前死亡），边界足迹 4 输出 + 4 暂存。 */
    uint64_t r0, r1, r2, r3, t4, t5, t6, t7;
    __asm__(
        "mul   %[r0], %[al], %[bl]      \n\t"  /* p00l -> r0 终值 */
        "umulh %[r1], %[al], %[bl]      \n\t"  /* p00h */
        "mul   %[r2], %[al], %[bh]      \n\t"  /* p01l */
        "umulh %[r3], %[al], %[bh]      \n\t"  /* p01h */
        "mul   %[t4], %[ah], %[bl]      \n\t"  /* p10l */
        "umulh %[t5], %[ah], %[bl]      \n\t"  /* p10h */
        "mul   %[t6], %[ah], %[bh]      \n\t"  /* p11l */
        "umulh %[t7], %[ah], %[bh]      \n\t"  /* p11h */
        "adds  %[r2], %[r2], %[t4]      \n\t"  /* tl = p01l+p10l, CF=tc0 */
        "adcs  %[r3], %[r3], %[t5]      \n\t"  /* th = p01h+p10h+tc0, CF=tc */
        "adc   %[t7], %[t7], xzr        \n\t"  /* p11h += tc（立即吃 CF） */
        "adds  %[r1], %[r1], %[r2]      \n\t"  /* r1 = p00h+tl, CF=c1 */
        "adcs  %[r2], %[t6], %[r3]      \n\t"  /* r2 = p11l+th+c1, CF=ch */
        "adc   %[r3], %[t7], xzr        \n\t"  /* r3 = p11h+tc+ch */
        : [r0] "=&r"(r0), [r1] "=&r"(r1), [r2] "=&r"(r2), [r3] "=&r"(r3),
          [t4] "=&r"(t4), [t5] "=&r"(t5), [t6] "=&r"(t6), [t7] "=&r"(t7)
        : [ah] "r"(a_high), [al] "r"(a_low), [bh] "r"(b_high), [bl] "r"(b_low)
        : "cc");
    rr[0] = r0;
    rr[1] = r1;
    rr[2] = r2;
    rr[3] = r3;
#else
    /* 纯 C 路径：__uint128_t 组合写法在 GCC 下生成代码反而劣于显式
       limb 进位链（128 位中间值引发寄存器溢出与额外 mov），保留朴素结构。 */
    uint64_t p1_low, p1_high;  // p1 = a_low × b_high
    uint64_t p2_low, p2_high;  // p2 = a_high × b_low
    _umul64to128_(a_low, b_low, rr, rr + 1);
    _umul64to128_(a_low, b_high, &p1_low, &p1_high);
    _umul64to128_(a_high, b_low, &p2_low, &p2_high);
    _umul64to128_(a_high, b_high, rr + 2, rr + 3);
    rr[1] += p1_low;
    uint64_t carry = (rr[1] < p1_low) ? 1 : 0;
    rr[1] += p2_low;
    carry += (rr[1] < p2_low) ? 1 : 0;

    rr[2] += carry;
    carry = (rr[2] < carry) ? 1 : 0;
    rr[2] += p1_high;
    carry += (rr[2] < p1_high) ? 1 : 0;
    rr[2] += p2_high;
    carry += (rr[2] < p2_high) ? 1 : 0;

    rr[3] += carry;
#endif
}

static inline void _usqr128to256_(uint64_t a_high, uint64_t a_low, uint64_t rr[4]) {
    /*
        | res0 | res1 | res2 | res3 |
        |  p0l |  p0h |      |      |
               |  p1l |  p1h |      |
               |  p1l |  p1h |      |
               |      |  p3l |  p3h |
    */
#if defined(LMMP_ASM_X64) && defined(__GNUC__) && !defined(__clang__)
    /* 3×mulx；交叉积 p1 左移一位成为 129 位（v 为溢出位），
       shld 一条完成高位拼接，adcx/adox 双链吸收 v 与两段进位。
       res2 的两次加法（+p3l、+c1）各自至多产生一个进位且不会同时
       产生，分别落在 OF 与 CF，故链尾须以 adox、adcx 各一条收拢，
       缺一会导致 res2 恰为 2^64-1 再加 c1 时进位丢失（res3 少 1）。 */
    uint64_t p0l, t_l, t_h, p3l, r1, r2, r3, z;
    __asm__(
        "movq   %[al], %%rdx            \n\t"
        "mulxq  %[al], %[p0l], %[r1]    \n\t"  // p0 = al*al, r1 = p0h
        "mulxq  %[ah], %[t_l], %[t_h]   \n\t"  // t = al*ah
        "movq   %[ah], %%rdx            \n\t"
        "mulxq  %[ah], %[p3l], %[r3]    \n\t"  // p3 = ah*ah, r3 = p3h
        "movq   %[t_h], %[r2]           \n\t"
        "shldq  $1, %[t_l], %[r2]       \n\t"  // r2 = t_h<<1 | t_l>>63
        "shrq   $63, %[t_h]             \n\t"  // t_h = v（129 位溢出，属于 res3 段）
        "leaq   (%[t_l], %[t_l]), %[t_l]\n\t"  // t_l = 2*al*ah 低 64 位（lea 不动标志）
        "xorq   %[z], %[z]              \n\t"  // CF = OF = 0（须在移位类指令之后）
        "adcxq  %[t_l], %[r1]           \n\t"  // r1 = p0h + t_l, CF = res2 进位
        "adoxq  %[p3l], %[r2]           \n\t"  // r2 += p3l, OF = res3 进位
        "adcxq  %[z], %[r2]             \n\t"  // r2 += CF = res2
        "adoxq  %[t_h], %[r3]           \n\t"  // r3 += v + OF
        "adcxq  %[z], %[r3]             \n\t"  // r3 += CF = res3（收拢 res2 的 c1 进位）
        : [p0l] "=&r"(p0l), [t_l] "=&r"(t_l), [t_h] "=&r"(t_h), [p3l] "=&r"(p3l),
          [r1] "=&r"(r1), [r2] "=&r"(r2), [r3] "=&r"(r3), [z] "=&r"(z)
        : [ah] "rm"(a_high), [al] "rm"(a_low)
        : "cc", "rdx");
    rr[0] = p0l;
    rr[1] = r1;
    rr[2] = r2;
    rr[3] = r3;
#elif defined(LMMP_ASM_X64) && defined(__clang__)
    /* clang-x64 组合式（同 _umul128to256_ 分支依据）：交叉积单次
       乘法后整体加倍，129 位进位经 m >> 127 顶位提取 */
    __uint128_t p0 = (__uint128_t)a_low * a_low;
    __uint128_t m = (__uint128_t)a_low * a_high; /* 交叉积，加倍后 129 位 */
    __uint128_t p1 = (__uint128_t)a_high * a_high;
    __uint128_t ml = m << 1;
    __uint128_t mh = m >> 127; /* 加倍进位（0/1），属 hi 的第 64 位 */
    __uint128_t l = (ml << 64) + p0;
    __uint128_t cl = l < p0;
    __uint128_t h = p1 + (ml >> 64) + cl + (mh << 64);
    rr[0] = (uint64_t)l;
    rr[1] = (uint64_t)(l >> 64);
    rr[2] = (uint64_t)h;
    rr[3] = (uint64_t)(h >> 64);
#elif defined(LMMP_ASM_ARM64) && (defined(__GNUC__) || defined(__clang__))
    /* 6×(mul|umulh) + lsr/extr 拆交叉积加倍 + 三连标志链，共 11 条。
       加倍的 129 位拆法：tc = 交叉 hi >> 63（顶位，属 res3 段），
       extr 一条取 (hi:lo)>>63 即加倍后的 res2 段，低 limb 以
       adds 的 lsl #1 移位操作数直接并入 p0h（移出的位已由 extr 收取）。
       tc 以寄存器进入收尾 adc（CF 链被 r1 的 adds 重置，不可滞留标志）。 */
    uint64_t r0, r1, r2, r3, t5, t6, t7;
    __asm__(
        "mul   %[r0], %[al], %[al]        \n\t"  /* p0l -> r0 终值 */
        "umulh %[r1], %[al], %[al]        \n\t"  /* p0h */
        "mul   %[r2], %[al], %[ah]        \n\t"  /* 交叉 lo */
        "umulh %[r3], %[al], %[ah]        \n\t"  /* 交叉 hi */
        "lsr   %[t7], %[r3], 63           \n\t"  /* tc = 加倍后第 129 位 */
        "extr  %[r3], %[r3], %[r2], 63    \n\t"  /* th2 = (交叉hi:交叉lo)>>63 */
        "mul   %[t5], %[ah], %[ah]        \n\t"  /* p1l */
        "umulh %[t6], %[ah], %[ah]        \n\t"  /* p1h */
        "adds  %[r1], %[r1], %[r2], lsl 1 \n\t"  /* r1 = p0h+2*交叉lo, CF=c1 */
        "adcs  %[r2], %[t5], %[r3]        \n\t"  /* r2 = p1l+th2+c1, CF=ch */
        "adc   %[r3], %[t6], %[t7]        \n\t"  /* r3 = p1h+tc+ch */
        : [r0] "=&r"(r0), [r1] "=&r"(r1), [r2] "=&r"(r2), [r3] "=&r"(r3),
          [t5] "=&r"(t5), [t6] "=&r"(t6), [t7] "=&r"(t7)
        : [ah] "r"(a_high), [al] "r"(a_low)
        : "cc");
    rr[0] = r0;
    rr[1] = r1;
    rr[2] = r2;
    rr[3] = r3;
#else
    uint64_t p1_low, p1_high;  // p1 = a_low × a_high
    _umul64to128_(a_low, a_low, rr, rr + 1);
    _umul64to128_(a_low, a_high, &p1_low, &p1_high);
    _umul64to128_(a_high, a_high, rr + 2, rr + 3);
    rr[3] += p1_high >> 63;
    p1_high = (p1_high << 1) | (p1_low >> 63);
    p1_low <<= 1;
    rr[1] += p1_low;
    uint64_t carry = (rr[1] < p1_low) ? 1 : 0;

    rr[2] += carry;
    carry = (rr[2] < carry) ? 1 : 0;
    rr[2] += p1_high;
    carry += (rr[2] < p1_high) ? 1 : 0;

    rr[3] += carry;
#endif
}

// r = 低 128 位 (a × b)，a、b 为 128 位（高/低 limb 传入）
static inline __uint128_t _umul128to128_(uint64_t a_high, uint64_t a_low, uint64_t b_high, uint64_t b_low) {
    // al*bh + ah*bl 的 64 位回绕和恰为交叉贡献的可见部分
    return (__uint128_t)a_low * b_low + ((__uint128_t)(uint64_t)(a_low * b_high + a_high * b_low) << 64);
}

// 除数已归一化，要求 den >= 2^63 且 numhi < den。r 可为 NULL。
static inline uint64_t _udiv128by64to64_s_(uint64_t numhi, uint64_t numlo, uint64_t den, uint64_t* r) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(LMMP_ASM_X64)
    uint64_t result, rem;
    __asm__("div %[v]" : "=a"(result), "=d"(rem) : [v] "r"(den), "a"(numlo), "d"(numhi));
    if (r)
        *r = rem;
    return result;
#else
    const uint64_t b = ((uint64_t)1 << 32);

    uint32_t q1;
    uint32_t q0;

    uint64_t q;


    uint32_t den1;
    uint32_t den0;
    uint32_t num1;
    uint32_t num0;

    uint64_t rem;

    uint64_t qhat;
    uint64_t rhat;

    uint64_t c1;
    uint64_t c2;

    num1 = (uint32_t)(numlo >> 32);
    num0 = (uint32_t)(numlo & 0xFFFFFFFFu);
    den1 = (uint32_t)(den >> 32);
    den0 = (uint32_t)(den & 0xFFFFFFFFu);

    qhat = numhi / den1;
    rhat = numhi % den1;
    c1 = qhat * den0;
    c2 = rhat * b + num1;
    if (c1 > c2)
        qhat -= (c1 - c2 > den) ? 2 : 1;
    q1 = (uint32_t)qhat;

    rem = numhi * b + num1 - q1 * den;

    qhat = rem / den1;
    rhat = rem % den1;
    c1 = qhat * den0;
    c2 = rhat * b + num0;
    if (c1 > c2)
        qhat -= (c1 - c2 > den) ? 2 : 1;
    q0 = (uint32_t)qhat;

    q = ((uint64_t)q1 << 32) | q0;

    if (r)
        *r = numlo - q * den;
    return q;
#endif
}

static inline uint64_t _udiv128by64to64_(uint64_t numhi, uint64_t numlo, uint64_t den, uint64_t* r) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(LMMP_ASM_X64)
    return _udiv128by64to64_s_(numhi, numlo, den, r);
#else
    if (numhi >= den) {
        if (r)
            *r = ~0ull;
        return ~0ull;
    }

    int shift;
    uint64_t den_norm;
    clz_shl_u64(den_norm, den, shift);
    uint64_t hi_norm = (numhi << shift) | ((numlo >> (-shift & 63)) & (uint64_t)(-(int64_t)shift >> 63));
    uint64_t q = _udiv128by64to64_s_(hi_norm, numlo << shift, den_norm, 0);
    if (r)
        *r = numlo - q * den;
    return q;
#endif
}

/*
    128 位辅助类型与运算（标量形式）。

    u128 直接使用编译器内建 128 位无符号标量（GCC/Clang 均提供），
    加减/比较/移位由编译器生成 add/adc、sub/sbb、shrd 等指令对，
    寄存器分配与 64 位标量同等对待。limb 数组与标量的转换见
    _u128load/_u128store（用于函数参数指针等内存场景）。

    注意：禁止对 u128 使用 / 与 % 运算符——部分平台的编译器会为此
    引入 __udivti3/__umodti3 运行时库依赖（如 Windows 下的 clang 需
    额外链接 compiler-rt）。128 位除法一律使用 _udiv128by64to64_、
    _udiv_qrnnd_preinv、_udiv_qr_3by2 等既有接口。
*/
#if defined(__SIZEOF_INT128__)

typedef __uint128_t u128;

// limb 提取（x 为 u128 标量）
#define _u128low(x) ((uint64_t)(x))

#define _u128high(x) ((uint64_t)((x) >> 64))

// 内存（limb 数组，小端序）与标量之间的装载/写回，用于函数参数指针
static inline __uint128_t _u128load(const uint64_t* p) {
    return ((__uint128_t)p[1] << 64) | p[0];
}

static inline void _u128store(uint64_t* p, __uint128_t x) {
    p[0] = (uint64_t)x;
    p[1] = (uint64_t)(x >> 64);
}

#else
#error "u128 scalar helpers require __uint128_t (GCC/Clang 64-bit targets)"
#endif

#define _add_ssaaaa(sh, sl, ah, al, bh, bl) \
    do {                                    \
        uint64_t _x_;                       \
        _x_ = (al) + (bl);                  \
        (sh) = (ah) + (bh) + (_x_ < (al));  \
        (sl) = _x_;                         \
    } while (0)

#define _sub_ddmmss(sh, sl, ah, al, bh, bl) \
    do {                                    \
        uint64_t _x_;                       \
        _x_ = (al) - (bl);                  \
        (sh) = (ah) - (bh) - ((al) < (bl)); \
        (sl) = _x_;                         \
    } while (0)

// [rr,2] = hi(a0*b1) + hi(a1*b0) + a1*b1
static inline void _umulhi128_sloppy_(uint64_t a_high, uint64_t a_low, uint64_t b_high, uint64_t b_low, uint64_t rr[2]) {
#if defined(LMMP_ASM_X64) && defined(__GNUC__) && !defined(__clang__)
    /* 3×mulx + 2×(add/adc)：交叉积取高 limb 只需 mulx 高输出，低输出
       写入同一废弃寄存器 */
    uint64_t r0, r1, s, u, j;
    __asm__(
        "movq   %[ah], %%rdx            \n\t"
        "mulxq  %[bl], %[j], %[u]       \n\t"  // u = hi(a1*b0)
        "mulxq  %[bh], %[r0], %[r1]     \n\t"  // a1*b1, rdx = a1
        "movq   %[al], %%rdx            \n\t"
        "mulxq  %[bh], %[j], %[s]       \n\t"  // s = hi(a0*b1)
        "addq   %[s], %[r0]             \n\t"
        "adcq   $0, %[r1]               \n\t"
        "addq   %[u], %[r0]             \n\t"
        "adcq   $0, %[r1]               \n\t"
        : [r0] "=&r"(r0), [r1] "=&r"(r1), [s] "=&r"(s), [u] "=&r"(u), [j] "=&r"(j)
        : [ah] "rm"(a_high), [al] "rm"(a_low), [bh] "rm"(b_high), [bl] "rm"(b_low)
        : "cc", "rdx");
    rr[0] = r0;
    rr[1] = r1;
#else
    u128 r = (((u128)a_low * b_high) >> 64) + (((u128)a_high * b_low) >> 64) + (u128)a_high * b_high;
    rr[0] = _u128low(r);
    rr[1] = _u128high(r);
#endif
}

// [rr,3] = a^2 mod B^3, while a < 2^96
static inline void _usqr128to192_(uint64_t a_high, uint64_t a_low, uint64_t rr[3]) {
#if defined(LMMP_ASM_X64) && defined(__GNUC__) && !defined(__clang__)
    /* 3×mulx；a1^2 高输出契约下为 0，写入废弃寄存器 */
    uint64_t r0, r1, r2, tl, th, j;
    __asm__(
        "movq   %[al], %%rdx            \n\t"
        "mulxq  %[al], %[r0], %[r1]     \n\t"  // p0 = a0^2
        "mulxq  %[ah], %[tl], %[th]     \n\t"  // t = a0*a1
        "movq   %[ah], %%rdx            \n\t"
        "mulxq  %[ah], %[r2], %[j]      \n\t"  // a1^2 低 limb（高 limb 契约为 0）
        "addq   %[tl], %[r1]            \n\t"
        "adcq   %[th], %[r2]            \n\t"
        "addq   %[tl], %[r1]            \n\t"
        "adcq   %[th], %[r2]            \n\t"
        : [r0] "=&r"(r0), [r1] "=&r"(r1), [r2] "=&r"(r2), [tl] "=&r"(tl), [th] "=&r"(th), [j] "=&r"(j)
        : [ah] "rm"(a_high), [al] "rm"(a_low)
        : "cc", "rdx");
    rr[0] = r0;
    rr[1] = r1;
    rr[2] = r2;
#else
    u128 p0 = (u128)a_low * a_low;
    u128 t = (u128)a_low * a_high;
    u128 acc = ((u128)(a_high * a_high) << 64) | _u128high(p0);
    acc = acc + t + t;
    rr[0] = _u128low(p0);
    rr[1] = _u128low(acc);
    rr[2] = _u128high(acc);
#endif
}

static inline void _umullo128x64_(uint64_t a_high, uint64_t a_low, uint64_t b, uint64_t rr[2]) {
#if defined(LMMP_ASM_X64) && defined(__GNUC__) && !defined(__clang__)
    /* 2×mulx；a1*b 高 limb 丢弃即截断语义。p1 低输出与 p0 高 limb
       分属寄存器后一条 add 合并 */
    uint64_t r0, r1, t, j;
    __asm__(
        "movq   %[al], %%rdx            \n\t"
        "mulxq  %[b],  %[r0], %[r1]     \n\t"  // p0 = a0*b
        "movq   %[ah], %%rdx            \n\t"
        "mulxq  %[b],  %[t], %[j]       \n\t"  // p1 = a1*b（高 limb j 废弃）
        "addq   %[t], %[r1]             \n\t"
        : [r0] "=&r"(r0), [r1] "=&r"(r1), [t] "=&r"(t), [j] "=&r"(j)
        : [ah] "rm"(a_high), [al] "rm"(a_low), [b] "rm"(b)
        : "cc", "rdx");
    rr[0] = r0;
    rr[1] = r1;
#else
    u128 t = (((u128)a_high << 64) | a_low) * b;
    rr[0] = _u128low(t);
    rr[1] = _u128high(t);
#endif
}

// n = nh * B + nl, di = lmmp_inv_1_(d)
// q = n / d, r = n % d
#define _udiv_qrnnd_preinv(q, r, nh, nl, d, di)                              \
    do {                                                                     \
        __uint128_t _s_ = (__uint128_t)(mp_limb_t)(nh) * (mp_limb_t)(di);    \
        _s_ += ((__uint128_t)(mp_limb_t)((nh) + 1) << 64) | (mp_limb_t)(nl); \
        mp_limb_t _qh_ = (mp_limb_t)(_s_ >> 64);                             \
        mp_limb_t _ql_ = (mp_limb_t)_s_;                                     \
        mp_limb_t _r_ = (mp_limb_t)(nl) - _qh_ * (mp_limb_t)(d);             \
        mp_limb_t _mask_ = -(mp_limb_t)(_r_ > _ql_);                         \
        _qh_ += _mask_;                                                      \
        _r_ += _mask_ & (mp_limb_t)(d);                                      \
        if (_r_ >= (mp_limb_t)(d)) {                                         \
            _r_ -= (mp_limb_t)(d);                                           \
            _qh_++;                                                          \
        }                                                                    \
        (r) = _r_;                                                           \
        (q) = _qh_;                                                          \
    } while (0)

/**
 * @brief 计算单步乘 B 取模的结果 x*B mod m
 * @param x 被乘数（单个 limb）
 * @param m 归一化模数（单个 limb）
 * @param inv m 的预计算倒数 lmmp_inv_1_(m)
 * @warning x<m, MSB(m)==1, inv==lmmp_inv_1_(m)
 * @note 令 x*(B+inv) = h*B+l，e = B^2-m*(B+inv)，则 0 < e <= m。
 *       D = x*B-h*m = (l*m+x*e)/B 在 [0,2m) 内。当 D < m 时 (D-m) mod B > l，
 *       否则 D-m < l，因此按低积比较修正一次即可得到精确余数。
 * @return x*B mod m
 */
static inline uint64_t _bpow_step_(uint64_t x, uint64_t m, uint64_t inv) {
    const u128 prod = (u128)x * inv;
    const uint64_t r = (x + _u128high(prod) + 1) * (0 - m);
    return r + (m & -(uint64_t)(r > (uint64_t)prod));
}

/**
 * @brief 利用预计算倒数计算 B^nb mod t，其中 t = m >> k
 * @param m 归一化模数 t << k（单个 limb）
 * @param k 原模数 t 的前导零位数 clz(t)
 * @param nb 幂次，仅支持 1 或 2
 * @param inv m 的预计算倒数 lmmp_inv_1_(m)
 * @warning k<=62, MSB(m)==1, (m & (((uint64_t)1 << k) - 1)) == 0,
 *          ((uint64_t)1 << k) < m, nb=[1|2], inv == lmmp_inv_1_(m)
 * @note 通过调用 _bpow_step_ 推进一次或两次后右移 k 位还原模 t 余数。
 * @return B^nb mod (m >> k)
 */
static inline uint64_t _bpow_preinv_(uint64_t m, uint64_t k, int nb, uint64_t inv) {
    uint64_t r = _bpow_step_((uint64_t)1 << k, m, inv);
    if (nb >= 2) r = _bpow_step_(r, m, inv);
    return r >> k;
}

// n = n2 * B^2 + n1 * B + n0, d = d1 * B + d0, dinv = lmmp_inv_2_1_(d)
// q = n / d, r = n % d
#define _udiv_qr_3by2(q, r1, r0, n2, n1, n0, d1, d0, dinv)                  \
    do {                                                                    \
        mp_limb_t _t0_, _t1_, _mask_;                                       \
        __uint128_t _s_ = (__uint128_t)(mp_limb_t)(n2) * (mp_limb_t)(dinv); \
        _s_ += ((__uint128_t)(mp_limb_t)(n2) << 64) | (mp_limb_t)(n1);      \
        mp_limb_t _q0_ = (mp_limb_t)_s_;                                    \
        (q) = (mp_limb_t)(_s_ >> 64);                                       \
        /* Compute the two most significant limbs of n - q'd */             \
        (r1) = (n1) - (d1) * (q);                                           \
        _sub_ddmmss((r1), (r0), (r1), (n0), (d1), (d0));                    \
        _umul64to128_((d0), (q), &_t0_, &_t1_);                             \
        _sub_ddmmss((r1), (r0), (r1), (r0), _t1_, _t0_);                    \
        (q)++;                                                              \
        /* Conditionally adjust q and the remainders */                     \
        _mask_ = -(uint64_t)((r1) >= _q0_);                                 \
        (q) += _mask_;                                                      \
        _add_ssaaaa((r1), (r0), (r1), (r0), _mask_ & (d1), _mask_ & (d0));  \
        if ((r1) >= (d1)) {                                                 \
            if ((r1) > (d1) || (r0) >= (d0)) {                              \
                (q)++;                                                      \
                _sub_ddmmss((r1), (r0), (r1), (r0), (d1), (d0));            \
            }                                                               \
        }                                                                   \
    } while (0)

// q = n0 / d0, assuming d0 is a 32-bit number, d0 > 1
// dinv = (B-1)//d0 + 1
#define _udiv32by32_q_preinv(q, n0, dinv)          \
    do {                                           \
        uint64_t _hi_, _lo_;                       \
        _umul64to128_((n0), (dinv), &_lo_, &_hi_); \
        (q) = _hi_;                                \
    } while (0)

/******************************
from https://libdivide.com/
******************************/

#define _U64_SHIFT_MASK 0x3F
#define _ADD_MARKER 0x40

typedef struct _udiv64_t {
    uint64_t magic;
    uint8_t more;
} _udiv64_t;

// assert d != 0
static inline _udiv64_t _udiv64_gen_internal_(uint64_t d, int branchfree) {
    _udiv64_t result;
    int shift;
    uint64_t t;
    clz_shl_u64(t, d, shift);
    (void)t;
    uint32_t floor_log_2_d = 63 - shift;

    // Power of 2
    if ((d & (d - 1)) == 0) {
        // We need to subtract 1 from the shift value in case of an unsigned
        // branchfree divider because there is a hardcoded right shift by 1
        // in its division algorithm. Because of this we also need to add back
        // 1 in its recovery algorithm.
        result.magic = 0;
        result.more = (uint8_t)(floor_log_2_d - (branchfree != 0));
    } else {
        uint64_t proposed_m, rem;
        uint8_t more;
        // (1 << (64 + floor_log_2_d)) / d
        proposed_m = _udiv128by64to64_((uint64_t)1 << floor_log_2_d, 0, d, &rem);

        const uint64_t e = d - rem;

        // This power works if e < 2**floor_log_2_d.
        if (!branchfree && e < ((uint64_t)1 << floor_log_2_d)) {
            // This power works
            more = (uint8_t)floor_log_2_d;
        } else {
            // We have to use the general 65-bit algorithm.  We need to compute
            // (2**power) / d. However, we already have (2**(power-1))/d and
            // its remainder. By doubling both, and then correcting the
            // remainder, we can compute the larger division.
            // don't care about overflow here - in fact, we expect it
            proposed_m += proposed_m;
            const uint64_t twice_rem = rem + rem;
            if (twice_rem >= d || twice_rem < rem)
                proposed_m += 1;
            more = (uint8_t)(floor_log_2_d | _ADD_MARKER);
        }
        result.magic = 1 + proposed_m;
        result.more = more;
        // result.more's shift should in general be ceil_log_2_d. But if we
        // used the smaller power, we subtract one from the shift because we're
        // using the smaller power. If we're using the larger power, we
        // subtract one from the shift because it's taken care of by the add
        // indicator. So floor_log_2_d happens to be correct in both cases,
        // which is why we do it outside of the if statement.
    }
    return result;
}

// d > 1
static inline _udiv64_t _udiv64_gen(uint64_t d) {
    _udiv64_t tmp = _udiv64_gen_internal_(d, 1);
    _udiv64_t ret = {tmp.magic, (uint8_t)(tmp.more & _U64_SHIFT_MASK)};
    return ret;
}

static inline uint64_t _udiv64by64_q_preinv(uint64_t numer, const _udiv64_t* denom) {
    uint64_t q = _umul64to64hi_(numer, denom->magic);
    uint64_t t = ((numer - q) >> 1) + q;
    return t >> denom->more;
}

#endif // __LMMP_LONGLONG_H__
