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

#include "impl/lmmp_macro.h"
#include "impl/prime_table.h"
#include "prime/is_prime.h"


/*
    1.5-limb sloppy 算术（供 SW-MR 与 2^92 以内基底 2 MR 共用）：
    minv = floor(B^3 / n)，3-limb 中间积 x 的近似商

      q' = mulhi_sloppy(floor(x / B), minv)    满足    q - 5 <= q' <= q

    （q = floor(x / n)：截断倒数欠 4 + mulhi 丢交叉低位欠 1；上侧
    X*minv <= x*B^2/n 保证），故 0 <= x - q'*n < 6n 为非规范剩余：
      - 双 limb 截断算术对其精确（真值非负且 6n < 2^128，回绕减丢的借位无影响）；
      - bit=1 的小基底乘完全免约简：y*b < 6n*41 = 246n < 2^128 装下，
        下一平方 (246n)^2 < 2^182 < B^3 仍在 3-limb 窗内；
      - 基底 2 逢 1 双倍：2y < 12n < 2^128（只要 n < 2^96 / 12，链上平方 (2y)^2 < B^3）。
    链尾经 reduce2_precise 规范化后在普通域比较 1 / n-1。
*/

/* 1.5-limb 窗口契约的编译期兜底（推导见上方注释）：
   基底 2 双倍链 12n < 2^96；小基底乘 246n < 2^128（装 3 limb）；
   SW 上界须落在 GRH 查表的位长 b >= 82 段，且 psi_12 档在其之前。 */
LMMP_STATIC_ASSERT((u128)LMMP_IP2_LL_SPRP2_HI_BOUND * 12 <= ((u128)1 << 32),
                   "12*n must fit 96 bits for the 1.5-limb window");
LMMP_STATIC_ASSERT((u128)LMMP_IP2_LL_6N_HI_BOUND * 6 <= ((u128)1 << 32),
                   "6*n must fit 96 bits for the 1.5-limb sloppy window");
LMMP_STATIC_ASSERT((u128)LMMP_IP2_LL_UNRED227_HI_BOUND * 6 * 227 <= ((u128)1 << 32),
                   "6*227*n must fit 96 bits for unreduced 1.5-limb psquare");
LMMP_STATIC_ASSERT(LMMP_IP2_LL_SPRP2_HI_BOUND < LMMP_IP2_LL_6N_HI_BOUND,
                   "12*n bound must precede 6*n bound");
LMMP_STATIC_ASSERT(LMMP_IP2_PS_CUTOFF_PRIMES < PRIME_SHORT_TABLE_SIZE,
                   "psquare cutoff must index the short prime table");
LMMP_STATIC_ASSERT(LMMP_IP2_SWBOUND * 246 < ((u128)1 << 96), "246*n must fit 3 limbs");
LMMP_STATIC_ASSERT(LMMP_IP2_PSI12 < LMMP_IP2_SWBOUND, "psi_12 must precede the SW bound");
LMMP_STATIC_ASSERT(LMMP_IP2_SWBOUND > ((u128)1 << 81), "SW bound must imply bit length >= 82");
LMMP_STATIC_ASSERT(
    (u128)6 * LMMP_IP2_MR8_HI_BOUND * 6859ULL < ((u128)1 << 32),
    "2-bit unreduced window for {3..19} fits 96 bits under MR8 bound"
);

/**
 * @brief 预计算 1.5-limb sloppy 算术所需双 limb 逆元 minv
 * @param n 2-limb 奇模数（hi > 0）
 * @return 128 位逆元 minv = floor(B^3 / n) - B^2（高 64 位为 floor(B^2 / n)）
 * @note 先以 lmmp_inv_2_1_ 求归一化 3-by-2 逆元得高 limb，再经一步 _udiv_qr_3by2 补齐低 limb。
 */
static inline u128 ll_small_preinv(u128 n) {
    int s = lmmp_leading_zeros_(_u128high(n));
    u128 D = n << s;
    mp_limb_t d1 = _u128high(D), d0 = _u128low(D);
    mp_limb_t di = lmmp_inv_2_1_(d1, d0);
    u128 J = ((u128)1 << 64) + di;
    mp_limb_t minv1 = (mp_limb_t)(J >> (64 - s));
    u128 rn = (-((u128)minv1 * n)) << s;
    mp_limb_t minv0, rem1, rem0;

    _udiv_qr_3by2(minv0, rem1, rem0, _u128high(rn), _u128low(rn), 0, d1, d0, di);
    (void)rem1;
    (void)rem0;
    return ((u128)minv1 << 64) | minv0;
}

/**
 * @brief 2-limb 平方并以 9 乘 1.5-limb sloppy 归约到非规范剩余
 * @param a 2-limb 输入值（须满足 a < 2^96）
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 非规范剩余（范围 [0, 6*n)）
 * @warning 须满足 a < 2^96 且模数落在 1.5-limb 窗口内。
 * @note 单链延迟优先路径使用此 9 乘核。
 */
static inline u128 ll_small_sqrmod_sloppy(u128 a, u128 n, u128 minv) {
    mp_limb_t a1 = _u128high(a), a0 = _u128low(a);
    mp_limb_t n1 = _u128high(n), n0 = _u128low(n);
    mp_limb_t minv1 = _u128high(minv), minv0 = _u128low(minv);

    /* a < 2^96，故 2*a1 与 a1^2 均装入单 limb。两处交叉积只取高位，
       x64 的 mulx 两输出同寄存器时保留高位。 */
#if defined(LMMP_ASM_X64) && !defined(LMMP_SLOPPY_NO_FUSED)
    mp_limb_t l, h, t, u;
    __asm__(
        /* 平方，先倍增高 limb */
        "lea  (%[b], %[b]), %[t]         \n\t"
        "imul  %[b], %[b]                \n\t"
        "mulx  %[a], %[l], %[h]          \n\t"
        "mulx  %[t], %[t], %[u]          \n\t"
        "add   %[t], %[h]                \n\t"
        "adc   %[u], %[b]                \n\t"
        /* 近似商 (b, a) */
        "mov   %[h], %[a]                \n\t"
        "mulx  %[v], %[t], %[t]          \n\t"
        "mov   %[b], %[a]                \n\t"
        "mulx  %[w], %[u], %[u]          \n\t"
        "mulx  %[v], %[a], %[b]          \n\t"
        "add   %[t], %[a]                \n\t"
        "adc   $0, %[b]                  \n\t"
        "add   %[u], %[a]                \n\t"
        "adc   $0, %[b]                  \n\t"
        /* 减去商与模数乘积的低双 limb */
        "imul  %[n], %[b]                \n\t"
        "mov   %[a], %[t]                \n\t"
        "imul  %[m], %[t]                \n\t"
        "mulx  %[n], %[a], %[u]          \n\t"
        "sub   %[a], %[l]                \n\t"
        "sbb   %[u], %[h]                \n\t"
        "sub   %[b], %[h]                \n\t"
        "sub   %[t], %[h]                \n\t"
        : [a] "+&d"(a0), [b] "+&r"(a1), [l] "=&r"(l), [h] "=&r"(h),
          [t] "=&r"(t), [u] "=&r"(u)
        : [n] "r"(n0), [m] "r"(n1), [v] "r"(minv1), [w] "r"(minv0)
        : "cc");
    return ((u128)h << 64) | l;
#elif defined(LMMP_ASM_ARM64) && !defined(LMMP_SLOPPY_NO_FUSED)
    mp_limb_t l, h, t, u;
    __asm__(
        /* 平方，先倍增高 limb */
        "lsl   %[t], %[b], #1            \n\t"
        "mul   %[l], %[a], %[a]          \n\t"
        "umulh %[h], %[a], %[a]          \n\t"
        "mul   %[u], %[a], %[t]          \n\t"
        "umulh %[a], %[a], %[t]          \n\t"
        "mul   %[b], %[b], %[b]          \n\t"
        "adds  %[h], %[h], %[u]          \n\t"
        "adc   %[b], %[b], %[a]          \n\t"
        /* 近似商 (b, a) */
        "umulh %[t], %[h], %[v]          \n\t"
        "umulh %[u], %[b], %[w]          \n\t"
        "mul   %[a], %[b], %[v]          \n\t"
        "umulh %[b], %[b], %[v]          \n\t"
        "adds  %[a], %[a], %[t]          \n\t"
        "adc   %[b], %[b], xzr           \n\t"
        "adds  %[a], %[a], %[u]          \n\t"
        "adc   %[b], %[b], xzr           \n\t"
        /* 减去商与模数乘积的低双 limb */
        "mul   %[t], %[a], %[n]          \n\t"
        "umulh %[u], %[a], %[n]          \n\t"
        "subs  %[l], %[l], %[t]          \n\t"
        "sbc   %[h], %[h], %[u]          \n\t"
        "msub  %[h], %[a], %[m], %[h]    \n\t"
        "msub  %[h], %[b], %[n], %[h]    \n\t"
        : [a] "+&r"(a0), [b] "+&r"(a1), [l] "=&r"(l), [h] "=&r"(h),
          [t] "=&r"(t), [u] "=&r"(u)
        : [n] "r"(n0), [m] "r"(n1), [v] "r"(minv1), [w] "r"(minv0)
        : "cc");
    return ((u128)h << 64) | l;
#else
    mp_limb_t s[3], q[2];
    u128 t;

    _usqr128to192_(a1, a0, s);
    _umulhi128_sloppy_(s[2], s[1], minv1, minv0, q);
    t = _umul128to128_(q[1], q[0], n1, n0);
    return (((u128)s[1] << 64) | s[0]) - t;
#endif
}

/**
 * @brief 2-limb 平方并以打包交叉积 8 乘 1.5-limb sloppy 归约到非规范剩余
 * @param a 2-limb 输入值（须满足 a < 2^96）
 * @param np 打包模数参数 np = n0 + (n1 << 32)
 * @param n0 模数低 64 位
 * @param minv 128 位预计算逆元
 * @return 非规范剩余（范围 [0, 6*n)，高 64 位小于 2^32）
 * @warning 须满足 a < 2^96 且 6*n < 2^96，使余数高 64 位 r1 < 2^32。
 * @note 2/3 链交错吞吐路径使用此 8 乘核。
 */
static inline u128 ll_small_sqrmod_sloppy_8(u128 a, mp_limb_t np, mp_limb_t n0, u128 minv) {
    mp_limb_t a1 = _u128high(a), a0 = _u128low(a);
    mp_limb_t minv1 = _u128high(minv), minv0 = _u128low(minv);

    /* 利用 6n < 2^96 => r1 < 2^32，以 qp*np - lo(q0*n0) 一次乘法提取 (q0*n1 + q1*n0) mod 2^32，总乘法 9 -> 8。 */
#if defined(LMMP_ASM_X64) && !defined(LMMP_SLOPPY_NO_FUSED)
    mp_limb_t l, h, t, u;
    __asm__(
        /* 平方，先倍增高 limb */
        "lea  (%[b], %[b]), %[t]         \n\t"
        "imul  %[b], %[b]                \n\t"
        "mulx  %[a], %[l], %[h]          \n\t"
        "mulx  %[t], %[t], %[u]          \n\t"
        "add   %[t], %[h]                \n\t"
        "adc   %[u], %[b]                \n\t"
        /* 近似商 (b, a) */
        "mov   %[h], %[a]                \n\t"
        "mulx  %[v], %[t], %[t]          \n\t"
        "mov   %[b], %[a]                \n\t"
        "mulx  %[w], %[u], %[u]          \n\t"
        "mulx  %[v], %[a], %[b]          \n\t"
        "add   %[t], %[a]                \n\t"
        "adc   $0, %[b]                  \n\t"
        "add   %[u], %[a]                \n\t"
        "adc   $0, %[b]                  \n\t"
        /* 打包交叉积计算 (q*n) mod B^2，32 位 sub/sbb 自动零扩展高 32 位 */
        "mov   %[a], %[t]                \n\t"
        "mulx  %[n], %[a], %[u]          \n\t"
        "shl   $32, %[b]                 \n\t"
        "add   %[t], %[b]                \n\t"
        "imul  %[m], %[b]                \n\t"
        "sub   %[a], %[b]                \n\t"
        "shr   $32, %[b]                 \n\t"
        "sub   %[a], %[l]                \n\t"
        "sbb   %k[u], %k[h]              \n\t"
        "sub   %k[b], %k[h]              \n\t"
        : [a] "+&d"(a0), [b] "+&r"(a1), [l] "=&r"(l), [h] "=&r"(h),
          [t] "=&r"(t), [u] "=&r"(u)
        : [n] "r"(n0), [m] "r"(np), [v] "r"(minv1), [w] "r"(minv0)
        : "cc");
    return ((u128)h << 64) | l;
#elif defined(LMMP_ASM_ARM64) && !defined(LMMP_SLOPPY_NO_FUSED)
    mp_limb_t l, h, t, u;
    __asm__(
        /* 平方，先倍增高 limb */
        "lsl   %[t], %[b], #1            \n\t"
        "mul   %[l], %[a], %[a]          \n\t"
        "umulh %[h], %[a], %[a]          \n\t"
        "mul   %[u], %[a], %[t]          \n\t"
        "umulh %[a], %[a], %[t]          \n\t"
        "mul   %[b], %[b], %[b]          \n\t"
        "adds  %[h], %[h], %[u]          \n\t"
        "adc   %[b], %[b], %[a]          \n\t"
        /* 近似商 (b, a) */
        "umulh %[t], %[h], %[v]          \n\t"
        "umulh %[u], %[b], %[w]          \n\t"
        "mul   %[a], %[b], %[v]          \n\t"
        "umulh %[b], %[b], %[v]          \n\t"
        "adds  %[a], %[a], %[t]          \n\t"
        "adc   %[b], %[b], xzr           \n\t"
        "adds  %[a], %[a], %[u]          \n\t"
        "adc   %[b], %[b], xzr           \n\t"
        /* 打包交叉积计算 (q*n) mod B^2，32 位写入自动零扩展高 32 位 */
        "mul   %[t], %[a], %[n]          \n\t"
        "umulh %[u], %[a], %[n]          \n\t"
        "add   %[b], %[a], %[b], lsl #32 \n\t"
        "mul   %[b], %[b], %[m]          \n\t"
        "sub   %[b], %[b], %[t]          \n\t"
        "lsr   %[b], %[b], #32           \n\t"
        "subs  %[l], %[l], %[t]          \n\t"
        "sbc   %w[h], %w[h], %w[u]       \n\t"
        "sub   %w[h], %w[h], %w[b]       \n\t"
        : [a] "+&r"(a0), [b] "+&r"(a1), [l] "=&r"(l), [h] "=&r"(h),
          [t] "=&r"(t), [u] "=&r"(u)
        : [n] "r"(n0), [m] "r"(np), [v] "r"(minv1), [w] "r"(minv0)
        : "cc");
    return ((u128)h << 64) | l;
#else
    mp_limb_t s[3], q[2];
    mp_limb_t pl, ph, qp, cross, r0, r1;
    u128 p;

    _usqr128to192_(a1, a0, s);
    _umulhi128_sloppy_(s[2], s[1], minv1, minv0, q);
    p = (u128)q[0] * n0;
    pl = _u128low(p);
    ph = _u128high(p);
    qp = q[0] + (q[1] << 32);
    cross = (qp * np - pl) >> 32;
    r0 = s[0] - pl;
    r1 = (mp_limb_t)(mp_hlimb_t)(s[1] - ph - (s[0] < pl) - cross);
    return ((u128)r1 << 64) | r0;
#endif
}

/**
 * @brief 2-limb 平方并精确归约到规范剩余区间 [0, n)
 * @param a 2-limb 输入值
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 规范剩余 a^2 mod n
 * @warning 输入须满足 a < 2^96 且模数落在 1.5-limb 窗口内。
 */
static inline u128 ll_small_sqrmod(u128 a, u128 n, u128 minv) {
    u128 r = ll_small_sqrmod_sloppy(a, n, minv);

    while (r >= n) r -= n;
    return r;
}

/**
 * @brief 将 2-limb 中间值精确规约到规范剩余 [0, n)
 * @param x 待规约的 128 位值
 * @param n 2-limb 奇模数
 * @param minv1 预计算逆元高 64 位
 * @return 规范剩余 x mod n
 * @warning 须满足 x < 2^96 且模数为 2-limb 奇数。
 * @note 先按 x1 * minv1 高位估商扣减，再经至多两次条件减法规范化到 [0, n)。
 */
static inline u128 ll_small_reduce2_precise(u128 x, u128 n, mp_limb_t minv1) {
    mp_limb_t q = _umul64to64hi_(_u128high(x), minv1);

    x -= (u128)q * n;
    while (x >= n) x -= n;
    return x;
}

/**
 * @brief 1.5-limb 普通域基底 2 模幂运算
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 规范剩余 2^d mod n
 * @warning 须满足 12*n < 2^96，使逢 1 左移倍增后的平方输入仍小于 2^96。
 * @note 最高可一次装入 6 bit 前缀，之后每步用 9 乘 sloppy 平方并在 d 的 1 位后直接翻倍。
 */
static u128 ll_small_2_powmod(u128 d, int ebits, u128 n, u128 minv) {
    int k = ebits > 6 ? 6 : ebits;
    u128 xr = (u128)1 << (mp_limb_t)(d >> (ebits - k));

    for (int bit = ebits - k - 1; bit >= 0; bit--) {
        xr = ll_small_sqrmod_sloppy(xr, n, minv);
        if ((d >> bit) & 1) xr += xr;
    }
    return ll_small_reduce2_precise(xr, n, _u128high(minv));
}

/**
 * @brief 1.5-limb 强伪素数二次探测第二阶段检验
 * @param y 初始幂值 a^d mod n（规范剩余）
 * @param t 二次幂指标 t = v_2(n - 1)
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @param m1_out 可选输出指针，非空且命中 a^((n-1)/2) == -1 (mod n) 时置 1
 * @return 通过该基底强伪素数检测返回 1，否则返回 0
 */
static inline int ll_small_sprp_stage2(u128 y, mp_slimb_t t, u128 n, u128 minv, int* m1_out) {
    u128 nm1 = n - 1;

    if (y == 1) return 1;
    if (y == nm1) {
        if (m1_out != NULL && t == 1) *m1_out = 1;
        return 1;
    }
    for (mp_slimb_t rem = t - 1; rem > 0; rem--) {
        y = ll_small_sqrmod(y, n, minv);
        if (y == nm1) {
            if (m1_out != NULL && rem == 1) *m1_out = 1;
            return 1;
        }
    }
    return 0;
}

/**
 * @brief 三基底交错 1-bit 免约简模幂运算（打包 8 乘核）
 * @param y1 第一基底规范输出指针
 * @param y2 第二基底规范输出指针
 * @param y3 第三基底规范输出指针
 * @param b1 第一奇素数基底
 * @param b2 第二奇素数基底
 * @param b3 第三奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @warning 须满足 6*n < 2^96 且 6*max(b)*n < 2^96。
 * @note 高位至多合并 3 bit 后以打包 8 乘平方与免约简标量乘交错推进三链。
 */
static void ll_small_powmod_3(
    u128* y1, u128* y2, u128* y3,
    mp_limb_t b1, mp_limb_t b2, mp_limb_t b3, u128 d, int ebits, u128 n, u128 minv
) {
    u128 xr, yr, zr;
    int bit;

    if (ebits >= 3) {
        mp_limb_t bit1 = (mp_limb_t)(d >> (ebits - 2)) & 1;
        mp_limb_t bit2 = (mp_limb_t)(d >> (ebits - 3)) & 1;

        xr = b1 * b1;
        yr = b2 * b2;
        zr = b3 * b3;
        if (bit1) {
            xr *= b1;
            yr *= b2;
            zr *= b3;
        }
        xr = xr * xr;
        yr = yr * yr;
        zr = zr * zr;
        if (bit2) {
            xr *= b1;
            yr *= b2;
            zr *= b3;
        }
        bit = ebits - 4;
    } else {
        xr = b1;
        yr = b2;
        zr = b3;
        bit = ebits - 2;
    }

    mp_limb_t n0 = _u128low(n), np = n0 + (_u128high(n) << 32);
    mp_limb_t minv1 = _u128high(minv);

    for (; bit >= 0; bit--) {
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        zr = ll_small_sqrmod_sloppy_8(zr, np, n0, minv);
        if ((d >> bit) & 1) {
            xr *= b1;
            yr *= b2;
            zr *= b3;
        }
    }
    *y1 = ll_small_reduce2_precise(xr, n, minv1);
    *y2 = ll_small_reduce2_precise(yr, n, minv1);
    *y3 = ll_small_reduce2_precise(zr, n, minv1);
}

/**
 * @brief 双基底交错 1-bit 免约简模幂运算（打包 8 乘核）
 * @param y1 第一基底规范输出指针
 * @param y2 第二基底规范输出指针
 * @param b1 第一奇素数基底
 * @param b2 第二奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @warning 须满足 6*n < 2^96 且 6*max(b)*n < 2^96。
 * @note 专供 SW 11 基底档处理末尾 {31, 37} 双基底。
 */
static void ll_small_powmod_2ch(
    u128* y1, u128* y2, mp_limb_t b1, mp_limb_t b2, u128 d, int ebits, u128 n, u128 minv
) {
    u128 xr, yr;
    int bit;

    if (ebits >= 3) {
        mp_limb_t bit1 = (mp_limb_t)(d >> (ebits - 2)) & 1;
        mp_limb_t bit2 = (mp_limb_t)(d >> (ebits - 3)) & 1;

        xr = b1 * b1;
        yr = b2 * b2;
        if (bit1) {
            xr *= b1;
            yr *= b2;
        }
        xr = xr * xr;
        yr = yr * yr;
        if (bit2) {
            xr *= b1;
            yr *= b2;
        }
        bit = ebits - 4;
    } else {
        xr = b1;
        yr = b2;
        bit = ebits - 2;
    }

    mp_limb_t n0 = _u128low(n), np = n0 + (_u128high(n) << 32);
    mp_limb_t minv1 = _u128high(minv);

    for (; bit >= 0; bit--) {
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        if ((d >> bit) & 1) {
            xr *= b1;
            yr *= b2;
        }
    }
    *y1 = ll_small_reduce2_precise(xr, n, minv1);
    *y2 = ll_small_reduce2_precise(yr, n, minv1);
}

/**
 * @brief SW 确定性测试的奇基底多链 MR 检验
 * @param n 2-limb 奇整数
 * @param minv 128 位预计算逆元
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param t 二次幂指标 t = v_2(n - 1)
 * @param nb 需检测的奇素数基底数（11 或 12，基底 2 已由调用方完成）
 * @warning nb 仅支持 11 或 12，且 n 须小于 LMMP_IP2_SWBOUND。
 * @return 全部受测奇基底通过返回 1，检出合数返回 0
 */
static int ll_small_is_prime_mr(u128 n, u128 minv, u128 d, int ebits, mp_slimb_t t, int nb) {
    static const mp_byte_t bases[12] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};
    u128 y1, y2, y3;
    int j;

    for (j = 0; j + 3 <= nb; j += 3) {
        ll_small_powmod_3(&y1, &y2, &y3, bases[j], bases[j + 1], bases[j + 2], d, ebits, n, minv);
        if (!ll_small_sprp_stage2(y1, t, n, minv, NULL)) return 0;
        if (!ll_small_sprp_stage2(y2, t, n, minv, NULL)) return 0;
        if (!ll_small_sprp_stage2(y3, t, n, minv, NULL)) return 0;
    }
    if (nb == 11) {
        ll_small_powmod_2ch(&y1, &y2, bases[9], bases[10], d, ebits, n, minv);
        if (!ll_small_sprp_stage2(y1, t, n, minv, NULL)) return 0;
        if (!ll_small_sprp_stage2(y2, t, n, minv, NULL)) return 0;
    }
    return 1;
}

bool lmmp_ip2_ll_sprp2_(mp_limb_t lo, mp_limb_t hi, int* m1_out) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1 && hi < LMMP_IP2_LL_SPRP2_HI_BOUND);

    u128 n = ((u128)hi << 64) | lo;
    mp_slimb_t t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    int ebits = ip2_bitlen_(d);
    u128 minv = ll_small_preinv(n);
    u128 y = ll_small_2_powmod(d, ebits, n, minv);

    if (m1_out != NULL) *m1_out = 0;
    return ll_small_sprp_stage2(y, t, n, minv, m1_out) != 0;
}

bool lmmp_ip2_ll_pow2_not_one_(mp_limb_t lo, mp_limb_t hi, mp_limb_t exp) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1 && hi < LMMP_IP2_LL_SPRP2_HI_BOUND && exp >= 1);
    u128 n = ((u128)hi << 64) | lo;
    u128 minv = ll_small_preinv(n);
    int ebits = 64 - lmmp_leading_zeros_(exp);
    return ll_small_2_powmod((u128)exp, ebits, n, minv) != 1;
}

/**
 * @brief 标量乘后经 3-mul sloppy 归约到非规范剩余 [0, 3*n)
 * @param a 2-limb 被乘数
 * @param mult 标量乘子（如小基底幂窗项）
 * @param n 2-limb 奇模数
 * @param minv1 预计算逆元高 64 位
 * @return 非规范剩余（范围 [0, 3*n)）
 * @warning 须满足中间积 x = a * mult < 2^128 且 x1 * minv1 < B^2。
 */
static inline u128 ll_small_mul_r3n(u128 a, mp_limb_t mult, u128 n, mp_limb_t minv1) {
    u128 x = a * mult;
    mp_limb_t q = _umul64to64hi_(_u128high(x), minv1);

    return x - (u128)q * n;
}

/**
 * @brief 基底 2 的 2-bit 窗 3-mul sloppy 模幂运算
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 规范剩余 2^d mod n
 * @warning 仅适用于 6*n < 2^96 的奇数（覆盖 12*n >= 2^96 至 6*n < 2^96 段）。
 * @note 供伪平方测试在 [2^92.42, 2^93.41) 区间做基底 2 SPRP 使用。
 */
static u128 ll_small_2_powmod_2bit_r3n(u128 d, int ebits, u128 n, u128 minv) {
    mp_limb_t minv1 = _u128high(minv);
    u128 r;
    int pos;

    if (ebits & 1) {
        r = 2;
        pos = ebits - 3;
    } else {
        mp_limb_t w = (mp_limb_t)(d >> (ebits - 2)) & 3;
        r = (u128)1 << w;
        pos = ebits - 4;
    }
    for (; pos >= 0; pos -= 2) {
        mp_limb_t w;
        r = ll_small_sqrmod_sloppy(r, n, minv);
        r = ll_small_sqrmod_sloppy(r, n, minv);
        w = (mp_limb_t)(d >> pos) & 3;
        if (w) r = ll_small_mul_r3n(r, (mp_limb_t)1 << w, n, minv1);
    }
    return ll_small_reduce2_precise(r, n, minv1);
}

/**
 * @brief 单通道 1-bit 免约简模幂运算（9 乘平方核）
 * @param b 奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 规范剩余 b^d mod n
 * @warning 须满足 hi < LMMP_IP2_LL_UNRED227_HI_BOUND 且 b <= 227。
 */
static u128 ll_small_powmod_1_unred(mp_limb_t b, u128 d, int ebits, u128 n, u128 minv) {
    u128 r = b;

    for (int bit = ebits - 2; bit >= 0; bit--) {
        r = ll_small_sqrmod_sloppy(r, n, minv);
        if ((d >> bit) & 1) r *= b;
    }
    return ll_small_reduce2_precise(r, n, _u128high(minv));
}

/**
 * @brief 三通道交错 2-bit 窗 3-mul sloppy 模幂运算（打包 8 乘平方核）
 * @param y1 第一基底规范输出指针
 * @param y2 第二基底规范输出指针
 * @param y3 第三基底规范输出指针
 * @param b1 第一奇素数基底
 * @param b2 第二奇素数基底
 * @param b3 第三奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @warning 须满足 6*n < 2^96 且 max(b) <= 1625（保证 b^3 < 2^32）。
 * @note 供伪平方测试在较高 1.5-limb 段按 3 链交错检验奇素数基底。
 */
static void ll_small_powmod_3_2bit_r3n(
    u128* y1, u128* y2, u128* y3,
    mp_limb_t b1, mp_limb_t b2, mp_limb_t b3, u128 d, int ebits, u128 n, u128 minv
) {
    mp_limb_t t1[4] = {1, b1, b1 * b1, b1 * b1 * b1};
    mp_limb_t t2[4] = {1, b2, b2 * b2, b2 * b2 * b2};
    mp_limb_t t3[4] = {1, b3, b3 * b3, b3 * b3 * b3};
    mp_limb_t n0 = _u128low(n), np = n0 + (_u128high(n) << 32);
    mp_limb_t minv1 = _u128high(minv);
    u128 xr, yr, zr;
    int pos;

    if (ebits & 1) {
        xr = b1; yr = b2; zr = b3;
        pos = ebits - 3;
    } else {
        mp_limb_t w = (mp_limb_t)(d >> (ebits - 2)) & 3;
        xr = t1[w]; yr = t2[w]; zr = t3[w];
        pos = ebits - 4;
    }
    for (; pos >= 0; pos -= 2) {
        mp_limb_t w;
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        zr = ll_small_sqrmod_sloppy_8(zr, np, n0, minv);
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        zr = ll_small_sqrmod_sloppy_8(zr, np, n0, minv);
        w = (mp_limb_t)(d >> pos) & 3;
        if (w) {
            xr = ll_small_mul_r3n(xr, t1[w], n, minv1);
            yr = ll_small_mul_r3n(yr, t2[w], n, minv1);
            zr = ll_small_mul_r3n(zr, t3[w], n, minv1);
        }
    }
    *y1 = ll_small_reduce2_precise(xr, n, minv1);
    *y2 = ll_small_reduce2_precise(yr, n, minv1);
    *y3 = ll_small_reduce2_precise(zr, n, minv1);
}

/**
 * @brief 单通道 2-bit 窗 3-mul sloppy 模幂运算（9 乘平方核）
 * @param b 奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 规范剩余 b^d mod n
 * @warning 须满足 6*n < 2^96 且 b <= 1625。
 * @note 供伪平方测试处理 3 链分组余下的单条奇素数基底。
 */
static u128 ll_small_powmod_1_2bit_r3n(mp_limb_t b, u128 d, int ebits, u128 n, u128 minv) {
    mp_limb_t tbl[4] = {1, b, b * b, b * b * b};
    mp_limb_t minv1 = _u128high(minv);
    u128 xr;
    int pos;

    if (ebits & 1) {
        xr = b;
        pos = ebits - 3;
    } else {
        mp_limb_t w = (mp_limb_t)(d >> (ebits - 2)) & 3;
        xr = tbl[w];
        pos = ebits - 4;
    }
    for (; pos >= 0; pos -= 2) {
        mp_limb_t w;
        xr = ll_small_sqrmod_sloppy(xr, n, minv);
        xr = ll_small_sqrmod_sloppy(xr, n, minv);
        w = (mp_limb_t)(d >> pos) & 3;
        if (w) xr = ll_small_mul_r3n(xr, tbl[w], n, minv1);
    }
    return ll_small_reduce2_precise(xr, n, minv1);
}

/**
 * @brief 单通道 1-bit 3-mul sloppy 模幂运算（9 乘平方核）
 * @param b 奇素数基底（b < 2^32）
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @return 规范剩余 b^d mod n
 * @warning 须满足 6*n < 2^96 且 b < 2^32。
 * @note 供伪平方测试在 n == 1 (mod 8) 额外搜索 -1 见证时使用。
 */
static u128 ll_small_powmod_1_1bit_r3n(mp_limb_t b, u128 d, int ebits, u128 n, u128 minv) {
    mp_limb_t minv1 = _u128high(minv);
    u128 xr = b;

    for (int bit = ebits - 2; bit >= 0; bit--) {
        xr = ll_small_sqrmod_sloppy(xr, n, minv);
        if ((d >> bit) & 1) xr = ll_small_mul_r3n(xr, b, n, minv1);
    }
    return ll_small_reduce2_precise(xr, n, minv1);
}

int lmmp_ip2_ll_small_psquare_mr_(mp_limb_t lo, mp_limb_t hi, int cnt) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1 && hi < LMMP_IP2_LL_6N_HI_BOUND);
    lmmp_debug_assert(cnt > 0 && cnt <= 54);

    u128 n = ((u128)hi << 64) | lo;
    mp_slimb_t t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    int ebits = ip2_bitlen_(d);
    u128 minv = ll_small_preinv(n);
    u128 y1, y2, y3;

    int m1 = 0;
    y1 = (hi < LMMP_IP2_LL_SPRP2_HI_BOUND)
        ? ll_small_2_powmod(d, ebits, n, minv)
        : ll_small_2_powmod_2bit_r3n(d, ebits, n, minv);
    if (!ll_small_sprp_stage2(y1, t, n, minv, &m1)) return 0;
    if ((lo & 7) == 5 && !m1) return 0;

    int i = 1;
    if (hi < LMMP_IP2_LL_UNRED227_HI_BOUND) {
        lmmp_debug_assert(cnt <= 49);
        for (; i + 2 < cnt; i += 3) {
            ll_small_powmod_3(&y1, &y2, &y3, prime_short_table[i], prime_short_table[i + 1],
                              prime_short_table[i + 2], d, ebits, n, minv);
            if (!ll_small_sprp_stage2(y1, t, n, minv, &m1)) return 0;
            if (!ll_small_sprp_stage2(y2, t, n, minv, &m1)) return 0;
            if (!ll_small_sprp_stage2(y3, t, n, minv, &m1)) return 0;
        }
        for (; i < cnt; i++) {
            y1 = ll_small_powmod_1_unred(prime_short_table[i], d, ebits, n, minv);
            if (!ll_small_sprp_stage2(y1, t, n, minv, &m1)) return 0;
        }
    } else {
        for (; i + 2 < cnt; i += 3) {
            ll_small_powmod_3_2bit_r3n(&y1, &y2, &y3, prime_short_table[i], prime_short_table[i + 1],
                                       prime_short_table[i + 2], d, ebits, n, minv);
            if (!ll_small_sprp_stage2(y1, t, n, minv, &m1)) return 0;
            if (!ll_small_sprp_stage2(y2, t, n, minv, &m1)) return 0;
            if (!ll_small_sprp_stage2(y3, t, n, minv, &m1)) return 0;
        }
        for (; i < cnt; i++) {
            y1 = ll_small_powmod_1_2bit_r3n(prime_short_table[i], d, ebits, n, minv);
            if (!ll_small_sprp_stage2(y1, t, n, minv, &m1)) return 0;
        }
    }

    if ((lo & 7) != 1 || m1) return 1;

    for (int j = cnt; j < LMMP_IP2_PS_CUTOFF_PRIMES; j++) {
        y1 = ll_small_powmod_1_1bit_r3n(prime_short_table[j], d, ebits, n, minv);
        if (!ll_small_sprp_stage2(y1, t, n, minv, &m1)) return 0;
        if (m1) return 1;
    }
    return -1;
}

/* [2^64, 2^70) 8 基底 {2,3,5,7,11,13,17,19} 强伪素数分桶例外表（按 hi in [1..63] 分桶升序） */
static const mp_byte_t mr8_exc53_ofs[65] = {
     0,  0,  1,  6, 10, 11, 13, 13, 14, 14, 15, 17, 19, 21, 22, 22,
    23, 23, 23, 23, 23, 23, 24, 25, 25, 25, 25, 25, 25, 25, 25, 27,
    29, 29, 30, 31, 32, 32, 33, 34, 35, 37, 37, 37, 37, 37, 39, 40,
    40, 41, 42, 42, 43, 43, 45, 45, 45, 45, 47, 48, 49, 50, 51, 51,
    53,
};

static const mp_limb_t mr8_exc53_lo[53] = {
    0x8f89e609e434355dULL, 0x04bf2b63eb267165ULL, 0x124911d90018381dULL,
    0x3c3db80e80e53bd1ULL, 0x5e507fa4e4fcd565ULL, 0xee9ba63cf38b11b5ULL,
    0x1d263df78e57d245ULL, 0x600dbc66988f04f5ULL, 0xa1ae3f2b57f7d875ULL,
    0xd1bcce048cfd3d4dULL, 0x58752968f06615e5ULL, 0x59760fef8622f2cdULL,
    0x841508040b4ef165ULL, 0x2633e2773fb05975ULL, 0xc1a746c5755b2d75ULL,
    0x311f132cbbb411e5ULL, 0x93217f7cf50fe15fULL, 0x45f0756aa2e94ef5ULL,
    0x7175a70beab27b9dULL, 0x4753e37866d144bdULL, 0x5fb184ee08570449ULL,
    0xceaba4427aead2c3ULL, 0x3b10ddc720c9eb85ULL, 0xa42d8d603a45e0b3ULL,
    0x03e59da75f4be07fULL, 0xa7c6b5b3b3647181ULL, 0xfa4189d115a2ffedULL,
    0x2e78d46f60bb77bdULL, 0x3c8c6dcb952bcc61ULL, 0x8f6e951629dfbf55ULL,
    0x73b2bdd99e714e1dULL, 0x6467ce12278bb901ULL, 0x51410799b68b4a0dULL,
    0xb28c2bbfc3759a55ULL, 0x51b4a94c5b2e614dULL, 0x216a0fac6b5389fdULL,
    0xb5b318a9d83a5941ULL, 0x152d762bd961d7cdULL, 0x68794a78f3d7fa1dULL,
    0x4f27b108a29ee7b5ULL, 0xe6bc874debd54ba5ULL, 0xe653768f17a6bd05ULL,
    0x043b317c1ed88c5dULL, 0x5a4103fc2189bcb9ULL, 0xeab3d28c9f3c04edULL,
    0x628f078182793675ULL, 0xf5d28fbcd81706adULL, 0x3b112e803c72d781ULL,
    0xd37e30a848c541a5ULL, 0x0c73c9f9380f0841ULL, 0x2280f0fb7bf4efd3ULL,
    0x28617faffdb22fddULL, 0x352bce0555fb2b17ULL,
};

/**
 * @brief 查询 8 基底强伪素数 53 项分桶例外表
 * @param n 待查 2-limb 奇数（高 64 位小于 LMMP_IP2_MR8_HI_BOUND）
 * @return 命中例外强伪素数返回 1，否则返回 0
 */
static inline int ip2_mr8_is_exception(u128 n) {
    mp_limb_t hi = _u128high(n), lo = _u128low(n);
    lmmp_debug_assert(hi < LMMP_IP2_MR8_HI_BOUND);
    mp_hlimb_t end = mr8_exc53_ofs[hi + 1];

    for (mp_hlimb_t i = mr8_exc53_ofs[hi]; i < end; i++) {
        if (mr8_exc53_lo[i] >= lo) return mr8_exc53_lo[i] == lo;
    }
    return 0;
}

/**
 * @brief 三基底交错 2-bit 免约简窗模幂运算（打包 8 乘平方核）
 * @param y1 第一基底规范输出指针
 * @param y2 第二基底规范输出指针
 * @param y3 第三基底规范输出指针
 * @param b1 第一奇素数基底
 * @param b2 第二奇素数基底
 * @param b3 第三奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @warning 仅适用于 hi < LMMP_IP2_MR8_HI_BOUND 且 max(b) <= 19，保证 6*n*19^3 < 2^96。
 */
static void ll_small_powmod_3_2bit(
    u128* y1, u128* y2, u128* y3,
    mp_limb_t b1, mp_limb_t b2, mp_limb_t b3, u128 d, int ebits, u128 n, u128 minv
) {
    mp_limb_t t1[4] = {1, b1, b1 * b1, b1 * b1 * b1};
    mp_limb_t t2[4] = {1, b2, b2 * b2, b2 * b2 * b2};
    mp_limb_t t3[4] = {1, b3, b3 * b3, b3 * b3 * b3};
    mp_limb_t n0 = _u128low(n), np = n0 + (_u128high(n) << 32);
    mp_limb_t minv1 = _u128high(minv);
    u128 xr, yr, zr;
    int pos;

    if (ebits & 1) {
        xr = b1; yr = b2; zr = b3;
        pos = ebits - 3;
    } else {
        mp_limb_t w = (mp_limb_t)(d >> (ebits - 2)) & 3;
        xr = t1[w]; yr = t2[w]; zr = t3[w];
        pos = ebits - 4;
    }
    for (; pos >= 0; pos -= 2) {
        mp_limb_t w;
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        zr = ll_small_sqrmod_sloppy_8(zr, np, n0, minv);
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        zr = ll_small_sqrmod_sloppy_8(zr, np, n0, minv);
        w = (mp_limb_t)(d >> pos) & 3;
        if (w) {
            xr *= t1[w];
            yr *= t2[w];
            zr *= t3[w];
        }
    }
    *y1 = ll_small_reduce2_precise(xr, n, minv1);
    *y2 = ll_small_reduce2_precise(yr, n, minv1);
    *y3 = ll_small_reduce2_precise(zr, n, minv1);
}

/**
 * @brief 双基底交错 2-bit 免约简窗模幂运算（打包 8 乘平方核）
 * @param y1 第一基底规范输出指针
 * @param y2 第二基底规范输出指针
 * @param b1 第一奇素数基底
 * @param b2 第二奇素数基底
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param n 2-limb 奇模数
 * @param minv 128 位预计算逆元
 * @warning 仅适用于 hi < LMMP_IP2_MR8_HI_BOUND 且 max(b) <= 19，保证 6*n*19^3 < 2^96。
 */
static void ll_small_powmod_2ch_2bit(
    u128* y1, u128* y2, mp_limb_t b1, mp_limb_t b2, u128 d, int ebits, u128 n, u128 minv
) {
    mp_limb_t t1[4] = {1, b1, b1 * b1, b1 * b1 * b1};
    mp_limb_t t2[4] = {1, b2, b2 * b2, b2 * b2 * b2};
    mp_limb_t n0 = _u128low(n), np = n0 + (_u128high(n) << 32);
    mp_limb_t minv1 = _u128high(minv);
    u128 xr, yr;
    int pos;

    if (ebits & 1) {
        xr = b1; yr = b2;
        pos = ebits - 3;
    } else {
        mp_limb_t w = (mp_limb_t)(d >> (ebits - 2)) & 3;
        xr = t1[w]; yr = t2[w];
        pos = ebits - 4;
    }
    for (; pos >= 0; pos -= 2) {
        mp_limb_t w;
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        xr = ll_small_sqrmod_sloppy_8(xr, np, n0, minv);
        yr = ll_small_sqrmod_sloppy_8(yr, np, n0, minv);
        w = (mp_limb_t)(d >> pos) & 3;
        if (w) {
            xr *= t1[w];
            yr *= t2[w];
        }
    }
    *y1 = ll_small_reduce2_precise(xr, n, minv1);
    *y2 = ll_small_reduce2_precise(yr, n, minv1);
}

/**
 * @brief [2^64, 2^70) 区间确定性 8 基底奇基底检验与例外查表
 * @param n 2-limb 奇整数（高 64 位小于 LMMP_IP2_MR8_HI_BOUND）
 * @param minv 128 位预计算逆元
 * @param d 指数奇部 d = (n - 1) >> t
 * @param ebits 指数 d 的有效比特长度
 * @param t 二次幂指标 t = v_2(n - 1)
 * @return 通过 {3..19} 检验且未命中 53 项例外表返回 1，否则返回 0
 */
static int ll_small_is_prime_mr8(u128 n, u128 minv, u128 d, int ebits, mp_slimb_t t) {
    u128 y1, y2, y3;

    ll_small_powmod_3_2bit(&y1, &y2, &y3, 3, 5, 7, d, ebits, n, minv);
    if (!ll_small_sprp_stage2(y1, t, n, minv, NULL)) return 0;
    if (!ll_small_sprp_stage2(y2, t, n, minv, NULL)) return 0;
    if (!ll_small_sprp_stage2(y3, t, n, minv, NULL)) return 0;

    ll_small_powmod_2ch_2bit(&y1, &y2, 11, 13, d, ebits, n, minv);
    if (!ll_small_sprp_stage2(y1, t, n, minv, NULL)) return 0;
    if (!ll_small_sprp_stage2(y2, t, n, minv, NULL)) return 0;

    ll_small_powmod_2ch_2bit(&y1, &y2, 17, 19, d, ebits, n, minv);
    if (!ll_small_sprp_stage2(y1, t, n, minv, NULL)) return 0;
    if (!ll_small_sprp_stage2(y2, t, n, minv, NULL)) return 0;

    return !ip2_mr8_is_exception(n);
}

bool lmmp_ip2_sw_(mp_limb_t lo, mp_limb_t hi) {
    u128 n = ((u128)hi << 64) | lo;
    lmmp_param_assert(hi > 0 && (lo & 1) == 1 && n < LMMP_IP2_SWBOUND);

    mp_slimb_t t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    int ebits = ip2_bitlen_(d);
    u128 minv = ll_small_preinv(n);
    u128 y = ll_small_2_powmod(d, ebits, n, minv);

    if (!ll_small_sprp_stage2(y, t, n, minv, NULL)) return false;

    if (hi < LMMP_IP2_MR8_HI_BOUND)
        return ll_small_is_prime_mr8(n, minv, d, ebits, t) != 0;

    int nb = n >= LMMP_IP2_PSI12 ? 12 : 11;
    return ll_small_is_prime_mr(n, minv, d, ebits, t, nb) != 0;
}
