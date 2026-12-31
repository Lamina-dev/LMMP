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

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "lmmp/numth.h"
#include "numth/log2_exp2.h"
#include "numth/perfpow_internal.h"


LMMP_STATIC_ASSERT(LIMB_BITS == 64, "perfpow requires 64-bit limbs");

/* ============================================================================
 * 1 limb / 2 limb 零表立即数掩码（素数均 <= 61，每项装入单个 64 bit 常量）
 * ============================================================================ */

#define PERFPOW_MA ((mp_hlimb_t)122044923U)  /* 9 * 7 * 11 * 13 * 19 * 23 * 31 */
#define PERFPOW_MB ((mp_hlimb_t)2884840975U) /* 25 * 29 * 37 * 41 * 43 * 61    */

#define PERFPOW_Q3_MOD9  ((mp_limb_t)0x0000000000000103ULL)
#define PERFPOW_Q3_MOD7  ((mp_limb_t)0x0000000000000043ULL)
#define PERFPOW_Q3_MOD13 ((mp_limb_t)0x0000000000001123ULL)
#define PERFPOW_Q3_MOD19 ((mp_limb_t)0x0000000000041983ULL)
#define PERFPOW_Q3_MOD31 ((mp_limb_t)0x0000000068818117ULL)
#define PERFPOW_Q3_MOD37 ((mp_limb_t)0x00000010AC804D43ULL)
#define PERFPOW_Q3_MOD43 ((mp_limb_t)0x0000068908610917ULL)
#define PERFPOW_Q3_MOD61 ((mp_limb_t)0x1434026619900B0BULL)

#define PERFPOW_Q5_MOD11 ((mp_limb_t)0x0000000000000403ULL)
#define PERFPOW_Q5_MOD25 ((mp_limb_t)0x0000000001040083ULL)
#define PERFPOW_Q5_MOD31 ((mp_limb_t)0x0000000046000063ULL)
#define PERFPOW_Q5_MOD41 ((mp_limb_t)0x000001410800420BULL)
#define PERFPOW_Q5_MOD61 ((mp_limb_t)0x1005810120206803ULL)

#define PERFPOW_Q7_MOD29 ((mp_limb_t)0x0000000010021003ULL)
#define PERFPOW_Q7_MOD43 ((mp_limb_t)0x00000430000000C3ULL)

#define PERFPOW_Q11_MOD23 ((mp_limb_t)0x0000000000400003ULL)

/*
    全部 64 bit 奇整数中、非平方且非立方的素数次幂（指数 q >= 13）共有且仅有以下 24 个。
    先经单条乘法哈希位图守卫拦截 79.7%，命中再二分查表。
*/
#define PERFPOW_U64_GE13_MIN   ((mp_limb_t)1594323ULL) /* 3^13 */
#define PERFPOW_U64_GE13_HASH  ((mp_limb_t)0x51B8DE9684C4430BULL)
#define PERFPOW_U64_GE13_BLOOM ((mp_limb_t)0x008210C201024C28ULL)

static const mp_limb_t perfpow_u64_ge13_val[24] = {
    (mp_limb_t)0x00000000001853D3ULL, /*  3^13 */
    (mp_limb_t)0x0000000007B285C3ULL, /*  3^17 */
    (mp_limb_t)0x000000004546B3DBULL, /*  3^19 */
    (mp_limb_t)0x0000000048C27395ULL, /*  5^13 */
    (mp_limb_t)0x00000015EB5EE84BULL, /*  3^23 */
    (mp_limb_t)0x000000168F08F8E7ULL, /*  7^13 */
    (mp_limb_t)0x000000B1A2BC2EC5ULL, /*  5^17 */
    (mp_limb_t)0x00001158E460913DULL, /*  5^19 */
    (mp_limb_t)0x00001F65F1FE783BULL, /* 11^13 */
    (mp_limb_t)0x00003E6B41437D93ULL, /*  3^29 */
    (mp_limb_t)0x0000D39383266E87ULL, /*  7^17 */
    (mp_limb_t)0x000113769B23C5FDULL, /* 13^13 */
    (mp_limb_t)0x000231C54B5F6A2BULL, /*  3^31 */
    (mp_limb_t)0x0006EA0DD9B692CFULL, /* 15^13 */
    (mp_limb_t)0x00233029474D2ED1ULL, /* 17^13 */
    (mp_limb_t)0x00287F3C1A5B27D7ULL, /*  7^19 */
    (mp_limb_t)0x002A5A058FC295EDULL, /*  5^23 */
    (mp_limb_t)0x009566F7350361A3ULL, /* 19^13 */
    (mp_limb_t)0x0224CBCF22C00B65ULL, /* 21^13 */
    (mp_limb_t)0x063FBAD3A2B55473ULL, /*  3^37 */
    (mp_limb_t)0x06FEB266931A75B7ULL, /* 23^13 */
    (mp_limb_t)0x0703B564FA7A264BULL, /* 11^17 */
    (mp_limb_t)0x780C7372621BD74DULL, /* 13^17 */
    (mp_limb_t)0x8E65137388122BCDULL  /* 29^13 */
};

static const mp_byte_t perfpow_u64_ge13_base[24] = {
    3, 3, 3, 5, 3, 7, 5, 5, 11, 3, 7, 13, 3, 15, 17, 7, 5, 19, 21, 3, 23, 11, 13, 29
};

static const mp_byte_t perfpow_u64_ge13_exp[24] = {
    13, 17, 19, 13, 23, 13, 17, 19, 13, 29, 17, 13, 31, 13, 13, 19, 23, 13, 13, 37, 13, 17, 17, 13
};

/**
 * @brief 判断 64 位整数 base^exp 是否无溢出地等于 target
 * @param base 底数
 * @param exp 指数
 * @param target 目标值
 * @return base^exp == target 且未超过 64 位时返回 true，否则返回 false
 */
static inline bool perfpow_pow_eq_u64(mp_limb_t base, unsigned exp, mp_limb_t target) {
    mp_limb_t res = 1;
    mp_limb_t b = base;
    for (;;) {
        if (exp & 1U) {
            u128 p = (u128)res * b;
            if ((mp_limb_t)(p >> 64) != 0 || (mp_limb_t)p > target)
                return false;
            res = (mp_limb_t)p;
        }
        exp >>= 1;
        if (exp == 0)
            return res == target;
        u128 sq = (u128)b * b;
        if ((mp_limb_t)(sq >> 64) != 0)
            return false;
        b = (mp_limb_t)sq;
    }
}

/**
 * @brief 验算奇数次幂 base^exp 是否等于 hi*B + lo
 * @warning base>=3, exp>=3, exp%2==1
 * @note 令 x = base^(exp/2 向下取整)。若 x 超过单 limb，则 x^2*base 必溢出。
 */
static inline bool perfpow_pow_eq_u128(mp_limb_t base, unsigned exp, mp_limb_t lo, mp_limb_t hi) {
    mp_limb_t x = 1, b = base;
    exp >>= 1;
    for (;;) {
        if ((exp & 1U) && __builtin_mul_overflow(x, b, &x))
            return false;
        exp >>= 1;
        if (exp == 0)
            break;
        if (__builtin_mul_overflow(b, b, &b))
            return false;
    }

    u128 sq = (u128)x * x;
    u128 low = (u128)_u128low(sq) * base;
    if (_u128low(low) != lo)
        return false;
    return (u128)_u128high(sq) * base + _u128high(low) == hi;
}

static inline mp_hlimb_t perfpow_mod_2_u32(mp_limb_t lo, mp_limb_t hi, mp_hlimb_t m) {
    /* 两个固定模数均为奇数，bm = B mod m。两项可独立约简，合并值至多 m(m-1)。 */
    const mp_limb_t bm = LIMB_MAX % m + 1;
    return (mp_hlimb_t)(((hi % m) * bm + lo % m) % m);
}

static inline bool perfpow_filter_q3_u32(mp_hlimb_t ra, mp_hlimb_t rb) {
    mp_limb_t ok = (PERFPOW_Q3_MOD9 >> (ra % 9U))
                 & (PERFPOW_Q3_MOD7 >> (ra % 7U))
                 & (PERFPOW_Q3_MOD13 >> (ra % 13U))
                 & (PERFPOW_Q3_MOD19 >> (ra % 19U))
                 & (PERFPOW_Q3_MOD31 >> (ra % 31U));
    if ((ok & 1) == 0)
        return false;
    ok = (PERFPOW_Q3_MOD37 >> (rb % 37U))
       & (PERFPOW_Q3_MOD43 >> (rb % 43U))
       & (PERFPOW_Q3_MOD61 >> (rb % 61U));
    return (ok & 1) != 0;
}

static inline bool perfpow_filter_q5_u32(mp_hlimb_t ra, mp_hlimb_t rb) {
    mp_limb_t ok = (PERFPOW_Q5_MOD11 >> (ra % 11U))
                 & (PERFPOW_Q5_MOD31 >> (ra % 31U))
                 & (PERFPOW_Q5_MOD25 >> (rb % 25U))
                 & (PERFPOW_Q5_MOD41 >> (rb % 41U))
                 & (PERFPOW_Q5_MOD61 >> (rb % 61U));
    return (ok & 1) != 0;
}

static inline bool perfpow_filter_q7_u32(mp_hlimb_t rb) {
    mp_limb_t ok = (PERFPOW_Q7_MOD29 >> (rb % 29U))
                 & (PERFPOW_Q7_MOD43 >> (rb % 43U));
    return (ok & 1) != 0;
}

static inline bool perfpow_filter_q11_u32(mp_hlimb_t ra) {
    return ((PERFPOW_Q11_MOD23 >> (ra % 23U)) & 1) != 0;
}

/**
 * @brief 在 24 项有序表中查找 64 位奇数的 q >= 13 次幂
 * @param odd 待查奇数
 * @return 命中返回表下标，未命中返回 -1
 */
static inline int perfpow_u64_ge13_find(mp_limb_t odd) {
    if (odd < PERFPOW_U64_GE13_MIN)
        return -1;
    if (((PERFPOW_U64_GE13_BLOOM >> ((odd * PERFPOW_U64_GE13_HASH) >> 58)) & 1) == 0)
        return -1;
    int lo = 0, hi = 23;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        mp_limb_t v = perfpow_u64_ge13_val[mid];
        if (v == odd)
            return mid;
        if (v < odd)
            lo = mid + 1;
        else
            hi = mid - 1;
    }
    return -1;
}

/* ============================================================================
 * 第一档：1 limb（无试除，简单过滤）
 * ============================================================================ */

/**
 * @brief 提取单 limb 奇数的完美幂次
 * @param root_out 可选底数输出，仅求最大幂次且命中时写入
 * @param odd 已剥离 2 的幂因子的奇数，要求 odd>1
 * @param find_max 为 true 时连续降幂，否则命中即返回
 * @return 非完美幂返回 1，否则返回找到的幂次
 */
static LMMP_NOINLINE mp_limb_t perfpow_odd_u64_core(mp_limb_t* root_out, mp_limb_t odd, bool find_max) {
    lmmp_debug_assert(odd >= 3 && (odd & 1) == 1);
    mp_limb_t k_acc = 1;

    /* 1. 平方：先走 lmmp_perfsqr_ulong_（mod 64 + 无分支开方） */
    while (lmmp_perfsqr_ulong_(odd)) {
        if (!find_max)
            return 2;
        odd = lmmp_sqrt_ulong_(odd);
        k_acc <<= 1;
    }

    /* 2. q = 3, 5, 7, 11：用 MA / MB 立即数掩码过滤 */
    for (;;) {
        mp_hlimb_t ra = (mp_hlimb_t)(odd % PERFPOW_MA);
        mp_hlimb_t rb = (mp_hlimb_t)(odd % PERFPOW_MB);

        if (perfpow_filter_q3_u32(ra, rb)) {
            mp_limb_t r = lmmp_cbrt_ulong_(odd);
            if (r * r * r == odd) {
                if (!find_max)
                    return 3;
                odd = r;
                k_acc *= 3;
                continue;
            }
        }
        if (odd >= 243ULL && perfpow_filter_q5_u32(ra, rb)) {
            mp_limb_t r = lmmp_nthroot_ulong_(odd, 5);
            if (perfpow_pow_eq_u64(r, 5, odd)) {
                if (!find_max)
                    return 5;
                odd = r;
                k_acc *= 5;
                continue;
            }
        }
        if (odd >= 2187ULL && perfpow_filter_q7_u32(rb)) {
            mp_limb_t r = lmmp_nthroot_ulong_(odd, 7);
            if (perfpow_pow_eq_u64(r, 7, odd)) {
                if (!find_max)
                    return 7;
                odd = r;
                k_acc *= 7;
                continue;
            }
        }
        if (odd >= 177147ULL && perfpow_filter_q11_u32(ra)) {
            mp_limb_t r = lmmp_nthroot_ulong_(odd, 11);
            if (perfpow_pow_eq_u64(r, 11, odd)) {
                if (!find_max)
                    return 11;
                odd = r;
                k_acc *= 11;
                continue;
            }
        }
        break;
    }

    /* 3. q >= 13：全部 24 个奇非平方/非立方解查表（表中每项底数均为非完美幂） */
    int idx = perfpow_u64_ge13_find(odd);
    if (idx >= 0) {
        if (!find_max)
            return (mp_limb_t)perfpow_u64_ge13_exp[idx];
        odd = (mp_limb_t)perfpow_u64_ge13_base[idx];
        k_acc *= (mp_limb_t)perfpow_u64_ge13_exp[idx];
    }

    if (k_acc > 1 && root_out != NULL)
        *root_out = odd;
    return k_acc;
}

bool lmmp_perfpow_ulong_(mp_limb_t x) {
    lmmp_param_assert(x > 1);
    mp_limb_t odd;
    int tz;
    ctz_shr_u64(odd, x, tz);
    if (tz == 1)
        return false;
    if (odd == 1)
        return true; /* x = 2^tz, tz >= 2 */
    if (tz == 0)
        return perfpow_odd_u64_core(NULL, odd, false) > 1;

    mp_limb_t k_odd = perfpow_odd_u64_core(NULL, odd, true);
    return lmmp_gcd_11_((mp_limb_t)tz, k_odd) > 1;
}

mp_limb_t lmmp_perfpow_root_ulong_(mp_limb_t* root, mp_limb_t x) {
    lmmp_param_assert(x >= 2);
    mp_limb_t odd;
    int tz;
    ctz_shr_u64(odd, x, tz);
    if (tz == 1)
        return 1;
    if (odd == 1) {
        if (root != NULL)
            *root = 2;
        return (mp_limb_t)tz;
    }
    if (tz == 0)
        return perfpow_odd_u64_core(root, odd, true);

    mp_limb_t r_odd = odd;
    mp_limb_t k_odd = perfpow_odd_u64_core(&r_odd, odd, true);
    mp_limb_t k = lmmp_gcd_11_((mp_limb_t)tz, k_odd);
    if (k == 1)
        return 1;
    if (root != NULL) {
        mp_limb_t base_odd = perfpow_pow_u64(r_odd, k_odd / k);
        *root = base_odd << ((mp_limb_t)tz / k);
    }
    return k;
}

/* ============================================================================
 * 第二档：2 limb（无试除、零 TEMP_ALLOC，简单过滤 + log2_fixed_64/exp2_fixed_64）
 * ============================================================================ */

/* q 是 5 至 79 的奇素数。B = 2^64，inv = floor(B/q)，fix = ceil(2^24/q)。 */
#define PERFPOW_DIVISOR(q) {LIMB_MAX / (q), ((1U << 24) + (q) - 1) / (q), (q)}
static const struct {
    mp_limb_t inv;
    mp_hlimb_t fix;
    mp_byte_t prime;
} perfpow_2_divisors[] = {
    PERFPOW_DIVISOR(5),  PERFPOW_DIVISOR(7),  PERFPOW_DIVISOR(11), PERFPOW_DIVISOR(13),
    PERFPOW_DIVISOR(17), PERFPOW_DIVISOR(19), PERFPOW_DIVISOR(23), PERFPOW_DIVISOR(29),
    PERFPOW_DIVISOR(31), PERFPOW_DIVISOR(37), PERFPOW_DIVISOR(41), PERFPOW_DIVISOR(43),
    PERFPOW_DIVISOR(47), PERFPOW_DIVISOR(53), PERFPOW_DIVISOR(59), PERFPOW_DIVISOR(61),
    PERFPOW_DIVISOR(67), PERFPOW_DIVISOR(71), PERFPOW_DIVISOR(73), PERFPOW_DIVISOR(79),
};
#undef PERFPOW_DIVISOR

static inline void perfpow_cube_3(mp_ptr dst, mp_limb_t a) {
    mp_limb_t t[2];
    lmmp_mullh_(a, a, t);
    lmmp_mullh_(t[0], a, dst);
    lmmp_mullh_(t[1], a, t);
    dst[1] += t[0];
    dst[2] = t[1] + (dst[1] < t[0] ? 1 : 0);
}

/**
 * @brief 提取双 limb 奇数的完美幂次，首次命中后转入单 limb 降幂
 * @param root_out 可选的单 limb 底数输出，仅求最大幂次且命中时写入
 * @param lo 输入低位 limb，要求为奇数
 * @param hi 输入高位 limb，要求 hi>0
 * @param find_max 为 true 时求最大幂次，否则命中即返回
 * @return 非完美幂返回 1，否则返回找到的幂次
 */
static LMMP_NOINLINE mp_limb_t perfpow_odd_2_core(mp_limb_t* root_out, mp_limb_t lo, mp_limb_t hi, bool find_max) {
    lmmp_debug_assert(hi > 0 && (lo & 1) == 1);

    /* 1. 平方：命中即降为 1 limb */
    if (lmmp_perfsqr_2_(lo, hi)) {
        if (!find_max)
            return 2;
        mp_limb_t a[2], r[2], sh;
        int lz;
        clz_shl_u64(sh, hi, lz);
        (void)sh;
        int ev = lz & ~1;
        if (ev == 0) {
            a[0] = lo;
            a[1] = hi;
        } else {
            a[1] = (hi << ev) | (lo >> (LIMB_BITS - ev));
            a[0] = lo << ev;
        }
        mp_limb_t s = lmmp_sqrt_2_(r, a) >> (ev >> 1);
        lmmp_debug_assert((r[0] | r[1]) == 0);
        mp_limb_t sub_root = s;
        mp_limb_t k_sub = perfpow_odd_u64_core(&sub_root, s, true);
        if (root_out != NULL)
            *root_out = sub_root;
        return 2 * k_sub;
    }

    /* 2. 双 limb 模约简过滤 q = 3, 5, 7, 11（避免 u128 除法） */
    mp_hlimb_t ra = perfpow_mod_2_u32(lo, hi, PERFPOW_MA);
    mp_hlimb_t rb = perfpow_mod_2_u32(lo, hi, PERFPOW_MB);

    if (perfpow_filter_q3_u32(ra, rb)) {
        mp_limb_t c = lmmp_cbrt_3_(lo, hi, 0);
        mp_limb_t cb[3];
        perfpow_cube_3(cb, c);
        if (cb[2] == 0 && cb[1] == hi && cb[0] == lo) {
            if (!find_max)
                return 3;
            mp_limb_t sub_root = c;
            mp_limb_t k_sub = perfpow_odd_u64_core(&sub_root, c, true);
            if (root_out != NULL)
                *root_out = sub_root;
            return 3 * k_sub;
        }
    }

    /*
        3. q in [5, 79]：2 limb 奇数的 q 次根 < 2^26。
           算一次 log2_fixed_64，逐 q 用 exp2_fixed_64 得至少 38 bit 小数精度。
    */
    int hi_bits = lmmp_limb_bits_(hi);
    unsigned bt = (unsigned)(LIMB_BITS + hi_bits);
    mp_limb_t a_hi;
    if (hi_bits == 1)
        a_hi = lo;
    else
        a_hi = (hi << (LIMB_BITS - (hi_bits - 1))) | (lo >> (hi_bits - 1));
    mp_limb_t l_int = (mp_limb_t)(bt - 1U);
    mp_limb_t l_frac = log2_fixed_64(a_hi);

    for (unsigned i = 0; i < sizeof(perfpow_2_divisors) / sizeof(perfpow_2_divisors[0]); ++i) {
        unsigned q = perfpow_2_divisors[i].prime;
        /* 3^q > 2^bt 时不可能存在奇数底数 a >= 3（1.5849625 = log2(3)） */
        if ((mp_limb_t)q * 158496ULL > (mp_limb_t)bt * 100000ULL + 100000ULL)
            break;
        if (q == 5U && !perfpow_filter_q5_u32(ra, rb))
            continue;
        if (q == 7U && !perfpow_filter_q7_u32(rb))
            continue;
        if (q == 11U && !perfpow_filter_q11_u32(ra))
            continue;

        /* L = l_int*B + l_frac < 128B。t = floor(L*inv/B) 不超过真商。
           d = L - tq < 129q，故仅用低位即可求 d。d*q < 2^24，
           乘 fix 后右移 24 位恰得 floor(d/q)，加回后恢复完整定点商。 */
        mp_limb_t inv = perfpow_2_divisors[i].inv;
        u128 t = (u128)l_int * inv + _umul64to64hi_(l_frac, inv);
        mp_limb_t d = l_frac - _u128low(t) * q;
        t += (d * perfpow_2_divisors[i].fix) >> 24;
        mp_limb_t e = _u128high(t);
        mp_limb_t g = _u128low(t);
#if LMMP_DEBUG_ASSERT_CHECK == 1
        mp_limb_t rem;
        mp_limb_t frac_q = _udiv128by64to64_(l_int % q, l_frac, q, &rem);
        lmmp_debug_assert(e == l_int / q && g == frac_q);
#endif
        lmmp_debug_assert(e >= 1 && e <= 25);
        mp_limb_t m64 = exp2_fixed_64(g);

        unsigned sh = 64U - (unsigned)e; /* in [39, 63] */
        mp_limb_t mask = ((mp_limb_t)1 << sh) - 1;
        mp_limb_t frac = m64 & mask;
        if (frac > 16 && frac < mask - 15)
            continue;

        mp_limb_t a_cand = ((mp_limb_t)1 << e) + (m64 >> sh) + (frac > 16 ? 1 : 0);
        if ((a_cand & 1) == 0 || a_cand < 3)
            continue;
        if (perfpow_pow_eq_u128(a_cand, q, lo, hi)) {
            if (!find_max)
                return (mp_limb_t)q;
            mp_limb_t sub_root = a_cand;
            mp_limb_t k_sub = perfpow_odd_u64_core(&sub_root, a_cand, true);
            if (root_out != NULL)
                *root_out = sub_root;
            return (mp_limb_t)q * k_sub;
        }
    }
    return 1;
}

bool lmmp_perfpow_2_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0);
    int tz;
    mp_limb_t o_lo, o_hi;
    if (lo == 0) {
        ctz_shr_u64(o_lo, hi, tz);
        tz += LIMB_BITS;
        o_hi = 0;
    } else {
        ctz_shr_u64(o_lo, lo, tz);
        if (tz == 0)
            return perfpow_odd_2_core(NULL, lo, hi, false) > 1;
        if (tz == 1)
            return false;
        o_lo |= hi << (LIMB_BITS - tz);
        o_hi = hi >> tz;
    }
    if (o_hi == 0) {
        if (o_lo == 1)
            return true; /* 2^tz, tz >= 64 */
        mp_limb_t k_odd = perfpow_odd_u64_core(NULL, o_lo, true);
        return lmmp_gcd_11_((mp_limb_t)tz, k_odd) > 1;
    }
    mp_limb_t k_odd = perfpow_odd_2_core(NULL, o_lo, o_hi, true);
    return lmmp_gcd_11_((mp_limb_t)tz, k_odd) > 1;
}

mp_limb_t lmmp_perfpow_root_2_(mp_limb_t* root, mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0);
    int tz;
    mp_limb_t o_lo, o_hi;
    if (lo == 0) {
        ctz_shr_u64(o_lo, hi, tz);
        tz += LIMB_BITS;
        o_hi = 0;
    } else {
        ctz_shr_u64(o_lo, lo, tz);
        if (tz == 0)
            return perfpow_odd_2_core(root, lo, hi, true);
        if (tz == 1)
            return 1;
        o_lo |= hi << (LIMB_BITS - tz);
        o_hi = hi >> tz;
    }

    mp_limb_t r_odd = 1;
    mp_limb_t k_odd;
    if (o_hi == 0) {
        if (o_lo == 1) {
            if (root != NULL)
                *root = 2;
            return (mp_limb_t)tz;
        }
        r_odd = o_lo;
        k_odd = perfpow_odd_u64_core(&r_odd, o_lo, true);
    } else {
        k_odd = perfpow_odd_2_core(&r_odd, o_lo, o_hi, true);
    }

    mp_limb_t k = lmmp_gcd_11_((mp_limb_t)tz, k_odd);
    if (k == 1)
        return 1;
    if (root != NULL) {
        /* 此时 k >= 2 且 N = 2^tz * odd < 2^128，故底数必 < 2^64 */
        mp_limb_t base_odd = perfpow_pow_u64(r_odd, k_odd / k);
        *root = base_odd << ((mp_limb_t)tz / k);
    }
    return k;
}
