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

#ifndef __LMMP_IS_PRIME_H__
#define __LMMP_IS_PRIME_H__

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/redc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "mparam.h"

/*
    128 位 Granlund-Montgomery 试除表（奇素数 3..137 共 32 个）：
      [0..1] = p^(-1) mod 2^128
      [2..3] = floor((2^128 - 1) / p)
    0 <= n < 2^128 可被 p 整除 <=> n * p^(-1) <= floor((2^128 - 1) / p)
*/
LMMP_IMPL extern const mp_limb_t lmmp_ip2_trial_primes_[32][4];

/* 若 hi < MP_ULONG_MAX - 137，高位单独比较 (<) 与双 limb 全比较 (<=) 结果一致 */
#define LMMP_IP2_FAST_TRIAL_BOUND (LIMB_MAX - 137)

/* 1.5-limb 基底 2 MR 安全上界：floor(2^96 / 12) 舍去低 64 位得高 limb 上界 357913941 */
#define LMMP_IP2_LL_SPRP2_HI_BOUND ((mp_limb_t)357913941ULL)

/* 1.5-limb 6n < 2^96 安全上界：floor(2^96 / 6) 舍去低 64 位得高 limb 上界 715827882（约 2^93.41） */
#define LMMP_IP2_LL_6N_HI_BOUND ((mp_limb_t)715827882ULL)

/* 1.5-limb 单比特免约简（b <= 227）安全上界：floor(2^96 / (6*227)) 高 limb 上界 3153407（约 2^85.59） */
#define LMMP_IP2_LL_UNRED227_HI_BOUND ((mp_limb_t)3153407ULL)

/* [2^64, 2^70) 确定性 8 基底 {2,3,5,7,11,13,17,19} + 53 项例外表高 limb 上界 */
#define LMMP_IP2_MR8_HI_BOUND ((mp_limb_t)64)

/* 伪平方 n == 1 (mod 8) 额外 -1 见证搜索在短素数表内的截断下标 */
#define LMMP_IP2_PS_CUTOFF_PRIMES 1000

/* Sorenson-Webster 12/13 基底确定性 MR 上界 psi_12 与 psi_13 (SWbound) */
#define LMMP_IP2_PSI12   ((((u128)0x437a)  << 64) | 0xe92817f9fc85b7e5ULL)
#define LMMP_IP2_SWBOUND ((((u128)0x2be69) << 64) | 0x51adc5b22410a5fdULL)

/* GRH-MR 覆盖下界 2^120 的高 limb 阈值：hi >= 2^56 <=> n >= 2^120（位长 b >= 121） */
#define LMMP_IP2_GRH_MIN_HI ((mp_limb_t)1 << 56)

/* 加强版伪平方无条件确定性覆盖上界 floor(10^(75/2)) ≈ 2^124.57 */
#define LMMP_IP2_PS_MAX_HI ((mp_limb_t)0x17ca5342cf4859dbULL)
#define LMMP_IP2_PS_MAX_LO ((mp_limb_t)0x8616cb9f6f263bb9ULL)
#define LMMP_IP2_PS_MAX    ((((u128)LMMP_IP2_PS_MAX_HI) << 64) | LMMP_IP2_PS_MAX_LO)

/**
 * @brief u32 档双基底强伪素数内核（基底 2 + 独立的 64 项哈希基底，普通域免蒙域算术）
 * @param n 待判断的数
 * @warning n>2, n%2==1
 * @note 建议调用前已过 3,5,7,11 试除（内部不试除）；
 *       供 lmmp_is_prime_uint_ 与 lmmp_is_prime_ulong_notrial_ 的 n<=2^32-1 档共享
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_NOINLINE LMMP_IMPL bool lmmp_is_prime_uint_notrial_(mp_hlimb_t n);

/**
 * @brief u64 档免试除确定性素性内核
 * @param n 待判断的数
 * @warning n>2, n%2==1
 * @return 若 n 为素数，返回 true，否则返回 false
 */
LMMP_NOINLINE LMMP_IMPL bool lmmp_is_prime_ulong_notrial_(mp_limb_t n);

/**
 * @brief SW-MR 无条件确定性素性测试（仅覆盖 [2^64, LMMP_IP2_SWBOUND)）
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @warning hi>0, lo%2==1, ((u128)hi<<64|lo) < LMMP_IP2_SWBOUND
 * @return 若 n 为素数返回 true，否则返回 false
 */
LMMP_IMPL bool lmmp_ip2_sw_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 1.5-limb sloppy 算术的基底 2 强伪素数测试
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param m1_out 可选输出指针；非空时置 1 表示 2^((n-1)/2) == -1 (mod n)，否则置 0
 * @warning hi>0, lo%2==1, hi<LMMP_IP2_LL_SPRP2_HI_BOUND
 * @note 满足 12*n < 2^96 窗口内的输入可免蒙域预计算完成基底 2 MR，
 *       供 SW-MR、BPSW（2^92 以内）及伪平方测试共用
 * @return 通过基底 2 强 MR 返回 true，否则返回 false
 */
LMMP_IMPL bool lmmp_ip2_ll_sprp2_(mp_limb_t lo, mp_limb_t hi, int* m1_out);

/**
 * @brief 1.5-limb sloppy 算术计算 2^exp mod n != 1
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param exp 指数（exp >= 1）
 * @warning hi>0, lo%2==1, hi<LMMP_IP2_LL_SPRP2_HI_BOUND, exp>=1
 * @return 若 2^exp != 1 (mod n) 返回 true，否则返回 false
 */
LMMP_IMPL bool lmmp_ip2_ll_pow2_not_one_(mp_limb_t lo, mp_limb_t hi, mp_limb_t exp);

/**
 * @brief 1.5-limb sloppy 算术的伪平方基底 2 + 前 cnt 个素数三链 MR 完整内核
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param cnt 需通过的素数基底总数（含 2，取 prime_short_table[0..cnt-1]，要求 cnt <= 54 且 hi < 3153407 时 cnt <= 49）
 * @warning hi>0, lo%2==1, hi<LMMP_IP2_LL_6N_HI_BOUND
 * @note 一次预计算 minv = floor(2^192 / n) 后，复用普通域 1.5-limb 完成基底 2 强 MR、
 *       (n % 8 == 5) 的 -1 见证快筛、cnt 个素数三链 MR 幂模与 n == 1 (mod 8) 额外见证搜索：
 *       hi < 3153407 用 1-bit 免约简三链（b <= 227），其余用 2-bit 窗 + 3 乘 sloppy 约简（< 3n）。
 * @return 0 = 合数；1 = 通过全部测试与 -1 见证条件；-1 = 见证搜索截断超限
 */
LMMP_IMPL int lmmp_ip2_ll_small_psquare_mr_(mp_limb_t lo, mp_limb_t hi, int cnt);

/**
 * @brief 全宽 2-limb 蒙域的基底 2 强伪素数测试
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @param ninv_out 可选输出指针，返回 n 对 B^2 的正逆元
 * @param R2_out 可选输出指针，返回 B^4 mod n
 * @param m1_out 可选输出指针；非空时置 1 表示 2^((n-1)/2) == -1 (mod n)，否则置 0
 * @warning hi>0, lo%2==1
 * @note 同时输出蒙域预处理量供调用方后续强 Lucas、伪平方或 GRH-MR 复用，避免重复求逆与除法
 * @return 通过基底 2 强 MR 返回 true，否则返回 false
 */
LMMP_IMPL bool lmmp_ip2_mont_sprp2_(mp_limb_t lo, mp_limb_t hi, u128* ninv_out, u128* R2_out, int* m1_out);

/* 128 位奇数对 3..137 做两路交错 GM 试除：无因子返回 1，有因子返回 0 */
static inline int ip2_trial_3_137_(mp_limb_t lo, mp_limb_t hi) {
    mp_slimb_t i;
#define ainv0 lmmp_ip2_trial_primes_[i][0]
#define ainv1 lmmp_ip2_trial_primes_[i][1]
#define abound0 lmmp_ip2_trial_primes_[i][2]
#define abound1 lmmp_ip2_trial_primes_[i][3]
#define binv0 lmmp_ip2_trial_primes_[i + 1][0]
#define binv1 lmmp_ip2_trial_primes_[i + 1][1]
#define bbound0 lmmp_ip2_trial_primes_[i + 1][2]
#define bbound1 lmmp_ip2_trial_primes_[i + 1][3]

    if (hi < LMMP_IP2_FAST_TRIAL_BOUND) {
        for (i = 0; i < 32; i += 2) {
            u128 a = _umul128to128_(hi, lo, ainv1, ainv0);
            u128 b = _umul128to128_(hi, lo, binv1, binv0);
            if ((_u128high(a) < abound1) | (_u128high(b) < bbound1)) return 0;
        }
    } else {
        for (i = 0; i < 32; i += 2) {
            u128 a = _umul128to128_(hi, lo, ainv1, ainv0);
            u128 b = _umul128to128_(hi, lo, binv1, binv0);
            if ((a <= (((u128)abound1 << 64) | abound0)) | (b <= (((u128)bbound1 << 64) | bbound0)))
                return 0;
        }
    }

#undef ainv0
#undef ainv1
#undef abound0
#undef abound1
#undef binv0
#undef binv1
#undef bbound0
#undef bbound1
    return 1;
}

/* u128 有效位数（x != 0） */
static inline int ip2_bitlen_(u128 x) {
    if (_u128high(x) != 0) return 128 - lmmp_leading_zeros_(_u128high(x));
    return 64 - lmmp_leading_zeros_(_u128low(x));
}

/* 分解 x = d * 2^t（x != 0，d 奇） */
static inline u128 ip2_factor_2adic_(u128 x, mp_slimb_t* t) {
    if (_u128low(x) == 0) {
        *t = 64 + lmmp_tailing_zeros_(_u128high(x));
        return (u128)_u128high(x) >> (*t - 64);
    }
    *t = lmmp_tailing_zeros_(_u128low(x));
    return x >> *t;
}

/* REDC(a*b)，b 为单 limb：专用于小整数转蒙域 */
static inline u128 ip2_mont_redc_mul_1_(u128 a, mp_limb_t b, u128 n, u128 ninv) {
    u128 lo = (u128)_u128low(a) * b;
    u128 h = (u128)_u128high(a) * b;
    u128 tlo = lo + (h << 64);
    return mont2_redc((h >> 64) + (tlo < lo), tlo, n, ninv);
}

static inline u128 ip2_mont_to_mont1_(mp_limb_t x, u128 R2, u128 n, u128 ninv) {
    return ip2_mont_redc_mul_1_(R2, x, n, ninv);
}

static inline u128 ip2_mont_to_mont2_(u128 a, u128 R2, u128 n, u128 ninv) {
    return mont2_mul(a, R2, n, ninv);
}

static inline u128 ip2_mont_dbl_(u128 a, u128 n) {
    u128 s = a + a;
    if (s < a || s >= n) s -= n;
    return s;
}

static inline u128 ip2_mont_sub_(u128 a, u128 b, u128 n) {
    u128 r = a - b;
    if (a < b) r += n;
    return r;
}

static inline u128 ip2_mont_neg_(u128 a, u128 n) {
    return a == 0 ? a : n - a;
}

/* 基底 2 专用蒙域幂 y = 2^d * B^2 mod n（ebits = bitlen(d)，d >= 1） */
static inline u128 ip2_mont_pow2_(u128 d, int ebits, u128 R2, u128 n, u128 ninv) {
    int k = ebits > 6 ? 6 : ebits;
    u128 v = ip2_mont_to_mont1_((mp_limb_t)1 << (mp_limb_t)(d >> (ebits - k)), R2, n, ninv);
    for (int bit = ebits - k - 1; bit >= 0; bit--) {
        v = mont2_sqr(v, n, ninv);
        if ((d >> bit) & 1) v = ip2_mont_dbl_(v, n);
    }
    return v;
}

/* 蒙域 SPRP 第二阶段：m1_out 非空时同步记录 b^((n-1)/2) == -1 (mod n) */
static inline int ip2_mont_sprp_stage2_(
    u128 y, mp_slimb_t t, u128 one, u128 m_1, u128 n, u128 ninv, int* m1_out
) {
    if (y == one) return 1;
    if (y == m_1) {
        if (m1_out != NULL && t == 1) *m1_out = 1;
        return 1;
    }
    for (mp_slimb_t rem = t - 1; rem > 0; rem--) {
        y = mont2_sqr(y, n, ninv);
        if (y == m_1) {
            if (m1_out != NULL && rem == 1) *m1_out = 1;
            return 1;
        }
    }
    return 0;
}

/**
 * @brief 蒙域 SPRP 第二阶段（提取上限 2^cap_j 的 2-进循环群投影）
 * @param v 已计算好的 a^d mod n（蒙域表示，d = (n-1)/2^t）
 * @param t v_2(n - 1)，须满足 t >= cap_j
 * @param cap_j 循环群阶上限对数（仅允许 3 或 4）
 * @param one 蒙域 1
 * @param m_1 蒙域 -1
 * @param n 模数（128 位奇数）
 * @param ninv n 对 B^2 的正逆元
 * @param y_out 当 k_out >= 2 时写入投影 a^((n-1)/2^cap_j) mod n（蒙域）
 * @param k_out 返回投影的 2-进阶指数 k in [0..cap_j]
 * @return 通过强伪素数测试返回 1，判定合数返回 0
 */
static inline int ip2_mont_sprp_stage2_cyc_(
    u128 v, mp_slimb_t t, int cap_j, u128 one, u128 m_1, u128 n, u128 ninv,
    u128* y_out, int* k_out
) {
    mp_slimb_t skip = t - cap_j;
    lmmp_debug_assert(cap_j == 3 || cap_j == 4);
    lmmp_debug_assert(skip >= 0);

    if (v == one || v == m_1) {
        *k_out = (v == m_1 && skip == 0) ? 1 : 0;
        return 1;
    }
    for (mp_slimb_t rem = skip; rem > 0; rem--) {
        v = mont2_sqr(v, n, ninv);
        if (v == m_1) {
            *k_out = (rem == 1) ? 1 : 0;
            return 1;
        }
    }

    u128 y = v;
    u128 y2 = mont2_sqr(y, n, ninv);
    if (y2 == m_1) {
        *y_out = y;
        *k_out = 2;
        return 1;
    }
    u128 y4 = mont2_sqr(y2, n, ninv);
    if (y4 == m_1) {
        *y_out = y;
        *k_out = 3;
        return 1;
    }
    if (cap_j == 4) {
        u128 y8 = mont2_sqr(y4, n, ninv);
        if (y8 == m_1) {
            *y_out = y;
            *k_out = 4;
            return 1;
        }
    }
    return 0;
}

/**
 * @brief 5 乘小基底普通域约减与 2-limb 蒙域复用上下文（供伪平方与 GRH-MR 的 3 链交错幂共用）
 *
 * 计算 (v * k) mod n，要求 v < n，k < 2^33；
 * s = clz(n1)，D = (n << s) 高 64 位，inv1 = lmmp_inv_1_(D)，
 * J = B + inv1 - 4 = (j1 << 64) | j0，u = floor((T << s) / 2^97)，
 * 由 0 <= T/n - floor(u*J / 2^95) < 1 知商差在 [0, 1]，一次条件减即可归约到 [0, n)。
 */
typedef struct {
    u128 n;      /**< 模数（128 位奇数） */
    u128 ninv;   /**< n^(-1) mod B^2（B = 2^64，正逆元） */
    u128 R2;     /**< B^4 mod n（蒙域转换常数） */
    u128 one;    /**< 蒙域中的 1（即 B^2 mod n） */
    u128 m_1;    /**< 蒙域中的 -1（即 (n - 1) * B^2 mod n） */
    mp_limb_t n0;    /**< 模数 n 的低 64 位 limb */
    mp_limb_t n1;    /**< 模数 n 的高 64 位 limb */
    mp_limb_t j0;    /**< 归一化逆元修正量 J = B + inv1 - 4 的低 64 位 */
    mp_limb_t jmask; /**< J 的高 64 位进位掩码（-(ulong)(J >> 64)，取 0 或全 1） */
    int s;       /**< n1 的前导零位数 clz(n1)，用于左移归一化 */
} ip2_small_ctx;

/* 计算蒙域预处理量 ninv（n 对 B^2 的正逆元）与 R2（B^4 mod n） */
LMMP_IMPL void lmmp_ip2_mont_preinv_(u128* ninv, u128* R2, u128 n);

/**
 * @brief 初始化 2-limb 蒙域上下文并计算 2^exp mod n（蒙域表示）
 * @param ctx 仅需预先填写 ctx->n，返回前填入 ninv、R2、one 与 m_1
 * @param exp 指数（exp >= 1）
 * @param ebits exp 的有效位数
 * @warning ctx->n 须为 2-limb 奇数且 exp >= 1
 * @return 2^exp mod n 的蒙域表示
 */
LMMP_IMPL u128 lmmp_ip2_mont_pow2_ctx_(ip2_small_ctx* ctx, u128 exp, int ebits);

/**
 * @brief 全宽 2-limb 蒙域的基底 2 强伪素数测试（兼输出 GRH-MR 循环群上下文）
 * @param ctx 仅需预先填写 ctx->n，通过时回填 ninv、R2、one、m_1
 * @param d 奇部分 d = (n - 1) >> t
 * @param ebits d 的有效位数
 * @param t v_2(n - 1)
 * @param cap_j 循环群阶上限对数：0 表示普通 MR，3 或 4 表示提取 2^cap_j 阶投影
 * @param y_out cap_j != 0 且 k_out >= 2 时返回 2^((n-1)/2^cap_j) mod n（蒙域）
 * @param k_out cap_j != 0 时返回该投影的 2-进阶指数 k in [0..cap_j]
 * @return 通过基底 2 强 MR 返回 true，否则返回 false
 */
LMMP_IMPL bool lmmp_ip2_mont_sprp2_cyc_(
    ip2_small_ctx* ctx, u128 d, int ebits, mp_slimb_t t, int cap_j, u128* y_out, int* k_out
);

/**
 * @brief 3 链交错 5 乘 2-bit 固定窗奇素数基底 Miller-Rabin 测试
 * @param ctx 已初始化 5 乘小基底上下文（含 n, ninv, R2, one, m_1 及斜率信息）
 * @param d 奇部分指数 d = (n - 1) >> t
 * @param ebits d 的有效位数
 * @param t v_2(n - 1)
 * @param cnt 测试前 cnt 个素数基底（遍历 prime_short_table[1 .. cnt-1]，须满足 cnt <= 225）
 * @param m1_out 可选输出标志指针；非空时记录是否存在基底满足 b^((n-1)/2) == -1 (mod n)
 * @return 全部受测基底通过返回 1，检出合数返回 0
 */
LMMP_IMPL int lmmp_ip2_small_3ch_mr_(
    const ip2_small_ctx* ctx, u128 d, int ebits, mp_slimb_t t, int cnt, int* m1_out
);

/**
 * @brief 无试除版 1.5-limb 伪平方确定性测试（hi < LMMP_IP2_LL_6N_HI_BOUND）
 * @param lo 待测奇数低 64 位
 * @param hi 待测奇数高 64 位
 * @warning hi>0, lo%2==1, hi<LMMP_IP2_LL_6N_HI_BOUND
 * @return 0 = 合数；1 = 素数；-1 = 见证搜索截断超限
 */
LMMP_IMPL int lmmp_ip2_psquare_ll_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 复用基底 2 SPRP 蒙域预计算的无试除伪平方确定性测试
 * @param n 待测 2-limb 奇数（须满足 n <= LMMP_IP2_PS_MAX 且 hi >= LMMP_IP2_LL_6N_HI_BOUND）
 * @param ninv n 对 B^2 的正逆元
 * @param R2 B^4 mod n
 * @param m1 调用方基底 2 SPRP 是否已检出 2^((n-1)/2) == -1 (mod n)
 * @return 0 = 合数；1 = 素数；-1 = 见证搜索截断超限
 */
LMMP_IMPL int lmmp_ip2_psquare_from_sprp2_(u128 n, u128 ninv, u128 R2, int m1);

/**
 * @brief 伪平方测试用完短表后，继续核对半指数幂为 -1 的见证
 * @warning hi>0, lo%8==1，判素时须已通过对应范围的全部必测基底
 * @return 找到见证或已排除所有可能的小素因子时返回 true，确认合数时返回 false
 */
LMMP_IMPL bool lmmp_ip2_psquare_m1_(mp_limb_t lo, mp_limb_t hi);

/**
 * @brief 复用基底 2 SPRP 蒙域预计算的 GRH-MR 确定性测试
 * @param n 待测 2-limb 奇数（须满足 hi >= LMMP_IP2_GRH_MIN_HI）
 * @param ninv n 对 B^2 的正逆元
 * @param R2 B^4 mod n
 * @return 0 = 合数；1 = 素数
 */
LMMP_IMPL int lmmp_ip2_grhmr_from_sprp2_(u128 n, u128 ninv, u128 R2);

static inline void ip2_init_small_ctx_(ip2_small_ctx* ctx) {
    mp_limb_t n1 = _u128high(ctx->n), n0 = _u128low(ctx->n);
    int s = lmmp_leading_zeros_(n1);
    mp_limb_t D = s ? ((n1 << s) | (n0 >> (64 - s))) : n1;
    mp_limb_t inv1 = lmmp_inv_1_(D);
    u128 J = ((u128)1 << 64) + inv1 - 4;
    ctx->n0 = n0;
    ctx->n1 = n1;
    ctx->s = s;
    ctx->j0 = (mp_limb_t)J;
    ctx->jmask = -(mp_limb_t)(J >> 64);
}

static inline u128 ip2_mul_plain_small_(u128 v, mp_limb_t k, const ip2_small_ctx* ctx) {
    mp_limb_t v0 = (mp_limb_t)v, v1 = (mp_limb_t)(v >> 64);
    u128 p0 = (u128)v0 * k;
    u128 p1 = (u128)v1 * k;
    mp_limb_t t0 = (mp_limb_t)p0;
    u128 mid = (p0 >> 64) + (mp_limb_t)p1;
    mp_limb_t t1 = (mp_limb_t)mid;
    mp_limb_t t2 = (mp_limb_t)(p1 >> 64) + (mp_limb_t)(mid >> 64);

    u128 a_hi = ((u128)t2 << 64) | t1;
    if (ctx->s) a_hi = (a_hi << ctx->s) | (t0 >> (64 - ctx->s));
    mp_limb_t u = (mp_limb_t)(a_hi >> 33);

    mp_limb_t hi_term = (mp_limb_t)(((u128)u * ctx->j0) >> 64);
    mp_limb_t q_hat = (mp_limb_t)(((u128)hi_term + (u & ctx->jmask)) >> 31);

    u128 q0 = (u128)q_hat * ctx->n0;
    u128 q1 = (u128)q_hat * ctx->n1;
    mp_limb_t qp0 = (mp_limb_t)q0;
    u128 qm = (q0 >> 64) + (mp_limb_t)q1;
    mp_limb_t qp1 = (mp_limb_t)qm;
    mp_limb_t qp2 = (mp_limb_t)(q1 >> 64) + (mp_limb_t)(qm >> 64);

    u128 t_lo = ((u128)t1 << 64) | t0;
    u128 p_lo = ((u128)qp1 << 64) | qp0;
    u128 r = t_lo - p_lo;
    mp_limb_t r2 = t2 - qp2 - (t_lo < p_lo);
    lmmp_debug_assert(r2 <= 1 && (r2 == 0 || r < ctx->n));
    if (r2 || r >= ctx->n) r -= ctx->n;
    return r;
}

#endif  // __LMMP_IS_PRIME_H__
