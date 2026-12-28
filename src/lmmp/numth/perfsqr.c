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

#include <math.h>

#include "bsqrt.h"
#include "impl/fft_ssa.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/mod_1.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"

LMMP_STATIC_ASSERT(LIMB_BITS == 64, "perfsqr requires 64-bit limbs");

/*
    完全平方数三层判定架构：
      - 1 limb（lmmp_perfsqr_ulong_）：单立即数 mod 64 过滤（拦 81.25%），后接无分支
        double 开方与单次 s*s == x 验算（0 B 表、0 .rdata 访存）。
      - 2 limb（lmmp_perfsqr_2_，hi > 0）：mod 64 + 两项折叠并行检 mod 63 & mod 65
        （总通过率：随机 1.54%、≡ 1 mod 8 为 8.2%，0 B 表），后在栈上偶数左移归一化
        并直调 lmmp_sqrt_2_，零 TEMP_ALLOC。
      - n >= 3 limb（lmmp_perfsqr_root_）：
          0. mod 64 立即数 + (p[0] & 15) == 0 时惰性精确 2-adic（总拦 83.33%）；
          1. 模 2^48 - 1 二进制分裂树
               2^48 - 1 = 63 * 65 * (17 * 241) * (97 * 257 * 673)
             分三批无分支检验，p ≡ 1 (mod 4) 因子利用回文对称仅存半表；
          2. 模 2^192 - 1 惰性尾段（仅对通过 2^48 - 1 的约 0.046% 触发）：补检 641
             （整除 2^32 + 1）与 193（整除 2^48 + 1），通过率压至约 0.0116%（1/8609）；
          3. 大尺寸二级过滤（n >= PERFSQR_STAGE2_THRESHOLD）：以编译期预计算表直调
             lmmp_mod_1_pre_4p_blk_，对未用过的最小 12 个奇素数之积
               M2 = 11*19*23*29*31*37*41*43*47*53*59*61 < B/4
             一次取余并拆为两个 < 2^31 子乘积检位图，总通过率降至约 4.20e-8（1/2.38e7）；
          4. 通过全部过滤后，奇数按长度选逐列开方、sqrtrem 或双变量提升；偶数先剥离尾零，
             奇部长度 <= 2 走 1/2 limb 特化，达到 PERFSQR_BSQRT_THRESHOLD 走双变量提升，
             其余尺寸沿用 sqrtrem。
*/

#define PERFSQR_MASK48           ((mp_limb_t)0xFFFFFFFFFFFFULL)
// 这是一个基于经验和成本模型构造的阈值，不建议为此新增调优阈值
#define PERFSQR_STAGE2_THRESHOLD ((mp_size_t)64)

#define PERFSQR_B1     (LIMB_BITS / 4)
#define PERFSQR_B2     (PERFSQR_B1 * 2)
#define PERFSQR_B3     (PERFSQR_B1 * 3)
#define PERFSQR_M1     (((mp_limb_t)1 << PERFSQR_B1) - 1)
#define PERFSQR_M2_LOW (((mp_limb_t)1 << PERFSQR_B2) - 1)
#define PERFSQR_M3     (((mp_limb_t)1 << PERFSQR_B3) - 1)

#define PERFSQR_PARTS0(x) (((x) & PERFSQR_M3) + ((x) >> PERFSQR_B3))
#define PERFSQR_PARTS1(x) ((((x) & PERFSQR_M2_LOW) << PERFSQR_B1) + ((x) >> PERFSQR_B2))
#define PERFSQR_PARTS2(x) ((((x) & PERFSQR_M1) << PERFSQR_B2) + ((x) >> PERFSQR_B1))

#define PERFSQR_ADD(c, a, val)         \
    do {                               \
        mp_limb_t new_a = (a) + (val); \
        (c) += new_a < (a);            \
        (a) = new_a;                   \
    } while (0)

/* 零表立即数掩码 */
#define PERFSQR_MOD64_MASK ((mp_limb_t)0x0202021202030213ULL)
#define PERFSQR_MOD63_MASK ((mp_limb_t)0x8402483012450293ULL) /* 含 bit 63 = bit 0 */
#define PERFSQR_MOD65_HALF ((mp_limb_t)0x0000000066014613ULL) /* r in [0, 32]      */
#define PERFSQR_MOD17_MASK ((mp_limb_t)0x0001A317ULL)
#define PERFSQR_MOD97_HALF ((mp_limb_t)0x0001981B8B451B5FULL) /* r in [0, 48]      */

/* p ≡ 1 (mod 4) 回文半表：241(16 B)、257非零(16 B)、673(48 B)、193(16 B)、641非零(40 B) */
static const mp_limb_t perfsqr_mod241_half[2] = {
    (mp_limb_t)0x3C67A3116B15977FULL,
    (mp_limb_t)0x01D21C174C8FA909ULL
};

static const mp_limb_t perfsqr_mod257_hnz[2] = {
    (mp_limb_t)0xBF0B2A0EF373D58BULL,
    (mp_limb_t)0x8FBB408E498941ACULL
};

static const mp_limb_t perfsqr_mod673_half[6] = {
    (mp_limb_t)0x85F744B13FA573DFULL,
    (mp_limb_t)0xC231D5979ABA4F21ULL,
    (mp_limb_t)0xE944C76E98DD0C01ULL,
    (mp_limb_t)0xD20E0F2BD993E915ULL,
    (mp_limb_t)0x616259FB225208ABULL,
    (mp_limb_t)0x000000000001B47CULL
};

static const mp_limb_t perfsqr_mod193_half[2] = {
    (mp_limb_t)0xC9C74C119BA553DFULL,
    (mp_limb_t)0x00000001B07A092BULL
};

static const mp_limb_t perfsqr_mod641_hnz[5] = {
    (mp_limb_t)0xC5CF189C8B2AB7DBULL,
    (mp_limb_t)0xB532A0EE17C1D3F1ULL,
    (mp_limb_t)0x436AF106F25AFB07ULL,
    (mp_limb_t)0xCB334B198800A9A9ULL,
    (mp_limb_t)0xBE0862DDBB9E502EULL
};

/* 二级过滤器：M2 = 11*19*23*29*31*37*41*43*47*53*59*61 = PA * PB < B/4 */
#define PERFSQR_M2      ((mp_limb_t)0x23127F2EC0E73B77ULL)
#define PERFSQR_M2_DINV ((mp_limb_t)0xBF44C0EA45D20E47ULL)
#define PERFSQR_PA      ((mp_hlimb_t)1587043183U) /* 11*29*37*43*53*59 */
#define PERFSQR_PB      ((mp_hlimb_t)1592409209U) /* 19*23*31*41*47*61 */

static const mp_limb_t perfsqr_m2_cps[LMMP_MOD_1S_4P_CPS_SIZE] = {
    (mp_limb_t)0xD32660AE6CBC14C2ULL, /* bi = lmmp_inv_1_(M2 << 2) */
    (mp_limb_t)0x0000000000000002ULL, /* k  = clz(M2)              */
    (mp_limb_t)0x0A7E85B8B9AD5FBFULL, /* B^1 mod M2                */
    (mp_limb_t)0x0F9759534038DCE3ULL, /* B^2 mod M2                */
    (mp_limb_t)0x030485C174DF75E1ULL, /* B^3 mod M2                */
    (mp_limb_t)0x184C051B59176BA2ULL, /* B^4 mod M2                */
    (mp_limb_t)0x082E333BC6A3DEC6ULL  /* B^5 mod M2                */
};

LMMP_STATIC_ASSERT(PERFSQR_M2 < LIMB_B_4 && (PERFSQR_M2 & 1) == 1,
                   "PERFSQR_M2 must be odd and < B/4 for mod_1s_4p");
LMMP_STATIC_ASSERT((mp_limb_t)(PERFSQR_M2 * PERFSQR_M2_DINV) == 1,
                   "PERFSQR_M2_DINV must satisfy M2 * dinv == 1 mod B");
LMMP_STATIC_ASSERT((mp_limb_t)PERFSQR_PA * (mp_limb_t)PERFSQR_PB == PERFSQR_M2,
                   "PERFSQR_PA * PERFSQR_PB must equal PERFSQR_M2");

static inline mp_limb_t perfsqr_bitmap_test(const mp_limb_t* tab, mp_hlimb_t idx) {
    return (tab[idx >> 6] >> (idx & 63U)) & (mp_limb_t)1;
}

static inline mp_hlimb_t perfsqr_pal_fold(mp_hlimb_t r, mp_hlimb_t m) {
    mp_hlimb_t d = m - r;
    return r < d ? r : d;
}

static inline bool perfsqr_mod63_65(mp_hlimb_t u24) {
    mp_hlimb_t r63 = u24 % 63U;
    mp_hlimb_t r65 = perfsqr_pal_fold(u24 % 65U, 65U);
    return (((PERFSQR_MOD63_MASK >> r63) & (PERFSQR_MOD65_HALF >> r65)) & 1) != 0;
}

/**
 * @brief 当低 4 bit 为 0 时，精确检验 [p,n] 的 2-adic 平方必要条件
 * @param p 输入整数指针，长度为 n limb
 * @param n 输入的 limb 长度
 * @warning n>=3, [p,n]>0
 * @note 尾部零比特数必须为偶数，且奇部模 8 必须余 1。
 * @return 满足 2-adic 必要条件返回 true，否则返回 false
 */
static inline bool perfsqr_2adic_exact(mp_srcptr p, mp_size_t n) {
    mp_size_t i = 0;
    while (p[i] == 0) ++i;
    mp_limb_t odd;
    int tz;
    ctz_shr_u64(odd, p[i], tz);
    if (tz & 1) return false;
    if (tz <= 60) return (odd & 7) == 1;
    /* tz == 62：奇部低 2 bit 在 odd，bit 2 来自 p[i+1] 最低位 */
    mp_limb_t bit2 = (i + 1 < n) ? (p[i + 1] & 1) : 0;
    return ((odd | (bit2 << 2)) & 7) == 1;
}

/**
 * @brief 对大尺寸输入执行二级固定复合模数 M2 二次剩余位图过滤
 * @param p 输入整数指针，长度为 n limb
 * @param n 输入的 limb 长度
 * @warning n>=PERFSQR_STAGE2_THRESHOLD
 * @return 通过 M2 的全部 12 个奇素数二次剩余过滤返回 true，否则返回 false
 */
static LMMP_NOINLINE bool perfsqr_stage2_test(mp_srcptr p, mp_size_t n) {
    mp_limb_t r2 = lmmp_mod_1_pre_4p_blk_(p, n, PERFSQR_M2, perfsqr_m2_cps, PERFSQR_M2_DINV);

    mp_hlimb_t ra = (mp_hlimb_t)(r2 % PERFSQR_PA);
    mp_limb_t ok = ((mp_limb_t)0x000000000000023BULL >> (ra % 11U))
                 & ((mp_limb_t)0x0000000013D122F3ULL >> (ra % 29U))
                 & ((mp_limb_t)0x000000165E211E9BULL >> (ra % 37U));
    if ((ok & 1) == 0) return false;
    ok = ((mp_limb_t)0x0000035883A3EE53ULL >> (ra % 43U))
       & ((mp_limb_t)0x0012DD703303AED3ULL >> (ra % 53U))
       & ((mp_limb_t)0x022B62183E7B92BBULL >> (ra % 59U));
    if ((ok & 1) == 0) return false;

    mp_hlimb_t rb = (mp_hlimb_t)(r2 % PERFSQR_PB);
    ok = ((mp_limb_t)0x0000000000030AF3ULL >> (rb % 19U))
       & ((mp_limb_t)0x000000000005335FULL >> (rb % 23U))
       & ((mp_limb_t)0x00000000121D47B7ULL >> (rb % 31U));
    if ((ok & 1) == 0) return false;
    ok = ((mp_limb_t)0x000001B382B50737ULL >> (rb % 41U))
       & ((mp_limb_t)0x000004351B2753DFULL >> (rb % 47U))
       & ((mp_limb_t)0x1713E6940A59F23BULL >> (rb % 61U));
    return (ok & 1) != 0;
}

/**
 * @brief 执行模 2^192 - 1 尾段（因子 641、193）及大尺寸二级过滤
 * @param p 输入整数指针，长度为 n limb
 * @param n 输入的 limb 长度
 * @warning n>=3
 * @return 通过全部冷路径模过滤返回 true，否则返回 false
 */
static LMMP_NOINLINE bool perfsqr_cold_tail(mp_srcptr p, mp_size_t n) {
    mp_limb_t a[3] = {0, 0, 0};
    mp_limb_t c[3] = {0, 0, 0};
    mp_size_t lane = 0;
    for (mp_size_t i = 0; i < n; ++i) {
        PERFSQR_ADD(c[lane], a[lane], p[i]);
        if (++lane == 3) lane = 0;
    }

    /* 模 2^32 + 1（B ≡ 1 mod 2^32+1），提取因子 641 */
    mp_slimb_t s32 = ((mp_slimb_t)(a[0] & 0xFFFFFFFFULL) - (mp_slimb_t)(a[0] >> 32))
                   + ((mp_slimb_t)(a[1] & 0xFFFFFFFFULL) - (mp_slimb_t)(a[1] >> 32))
                   + ((mp_slimb_t)(a[2] & 0xFFFFFFFFULL) - (mp_slimb_t)(a[2] >> 32))
                   + ((mp_slimb_t)(c[0] & 0xFFFFFFFFULL) - (mp_slimb_t)(c[0] >> 32))
                   + ((mp_slimb_t)(c[1] & 0xFFFFFFFFULL) - (mp_slimb_t)(c[1] >> 32))
                   + ((mp_slimb_t)(c[2] & 0xFFFFFFFFULL) - (mp_slimb_t)(c[2] >> 32));
    mp_slimb_t r641 = s32 % 641;
    if (r641 < 0) r641 += 641;
    if (r641 != 0 &&
        !perfsqr_bitmap_test(perfsqr_mod641_hnz, perfsqr_pal_fold((mp_hlimb_t)r641, 641U) - 1U))
        return false;

    /* 模 2^48 + 1（2^48 ≡ -1，B ≡ -2^16，B^2 ≡ 2^32，B^3 ≡ 1），提取因子 193 */
    mp_slimb_t s48 = ((mp_slimb_t)(a[0] & PERFSQR_MASK48) - (mp_slimb_t)(a[0] >> 48))
                   + ((mp_slimb_t)(c[2] & PERFSQR_MASK48) - (mp_slimb_t)(c[2] >> 48))
                   + ((mp_slimb_t)(a[1] >> 32) - (mp_slimb_t)((a[1] & 0xFFFFFFFFULL) << 16))
                   + ((mp_slimb_t)(c[0] >> 32) - (mp_slimb_t)((c[0] & 0xFFFFFFFFULL) << 16))
                   + ((mp_slimb_t)((a[2] & 0xFFFFULL) << 32) - (mp_slimb_t)(a[2] >> 16))
                   + ((mp_slimb_t)((c[1] & 0xFFFFULL) << 32) - (mp_slimb_t)(c[1] >> 16));
    mp_slimb_t r193 = s48 % 193;
    if (r193 < 0) r193 += 193;
    if (!perfsqr_bitmap_test(perfsqr_mod193_half, perfsqr_pal_fold((mp_hlimb_t)r193, 193U)))
        return false;

    if (n >= PERFSQR_STAGE2_THRESHOLD)
        return perfsqr_stage2_test(p, n);
    return true;
}

/**
 * @brief 对 [p,n] 执行模 2^48 - 1 分裂树及后续冷路径二次剩余过滤
 * @param p 输入整数指针，长度为 n limb
 * @param n 输入的 limb 长度
 * @warning n>=3
 * @return 通过全部模过滤返回 true，否则返回 false
 */
static LMMP_NOINLINE bool perfsqr_filter_n(mp_srcptr p, mp_size_t n) {
    lmmp_debug_assert(n >= 3);
    mp_limb_t c0 = 0, c1 = 0, c2 = 0;
    mp_limb_t a0 = 0, a1 = 0, a2 = 0;
    mp_srcptr q = p;
    mp_size_t k = n;
    while (k >= 3) {
        PERFSQR_ADD(c0, a0, q[0]);
        PERFSQR_ADD(c1, a1, q[1]);
        PERFSQR_ADD(c2, a2, q[2]);
        q += 3;
        k -= 3;
    }
    if (k == 2) {
        PERFSQR_ADD(c0, a0, q[0]);
        PERFSQR_ADD(c1, a1, q[1]);
    } else if (k == 1) {
        PERFSQR_ADD(c0, a0, q[0]);
    }

    mp_limb_t r48 = PERFSQR_PARTS0(a0) + PERFSQR_PARTS1(a1) + PERFSQR_PARTS2(a2)
                  + PERFSQR_PARTS1(c0) + PERFSQR_PARTS2(c1) + PERFSQR_PARTS0(c2);
    r48 = (r48 & PERFSQR_MASK48) + (r48 >> PERFSQR_B3);

    /* r48 <= 2^48 + 6，lo24 < 2^24，hi24 <= 2^24 */
    mp_hlimb_t lo24 = (mp_hlimb_t)(r48 & 0xFFFFFFULL);
    mp_hlimb_t hi24 = (mp_hlimb_t)(r48 >> 24);
    mp_hlimb_t u24 = lo24 + hi24;

    if (!perfsqr_mod63_65(u24)) return false;

    /* 第 2 批：17（整除 2^12+1）、97 与 257（整除 2^24+1） */
    mp_hlimb_t v12 = (u24 & 0xFFFU) + 8194U - (u24 >> 12);
    mp_hlimb_t r17 = v12 % 17U;
    mp_hlimb_t v24 = lo24 + 0x1000001U - hi24;
    mp_hlimb_t r97 = perfsqr_pal_fold(v24 % 97U, 97U);
    mp_hlimb_t r257 = v24 % 257U;
    mp_limb_t ok257 = (r257 == 0) ? (mp_limb_t)1
                                  : perfsqr_bitmap_test(perfsqr_mod257_hnz, perfsqr_pal_fold(r257, 257U) - 1U);

    if ((((PERFSQR_MOD17_MASK >> r17) & (PERFSQR_MOD97_HALF >> r97) & ok257) & 1) == 0)
        return false;

    /* 第 3 批：241（整除 2^12+1）与 673（整除 2^24+1） */
    mp_hlimb_t r241 = perfsqr_pal_fold(v12 % 241U, 241U);
    mp_hlimb_t r673 = perfsqr_pal_fold(v24 % 673U, 673U);
    if ((perfsqr_bitmap_test(perfsqr_mod241_half, r241) &
         perfsqr_bitmap_test(perfsqr_mod673_half, r673)) == 0)
        return false;

    return perfsqr_cold_tail(p, n);
}

/**
 * @brief 判断单 limb 整数 x 是否为完全平方数，并可选输出平方根
 * @param root 可选根输出指针（长度 1 limb），可为 NULL
 * @param x 输入整数
 * @note 返回 false 时 root[0] 的内容未指定。
 * @return 为完全平方数返回 true，否则返回 false
 */
static inline bool perfsqr_ulong(mp_ptr root, mp_limb_t x) {
    if (((PERFSQR_MOD64_MASK >> (x & 63)) & 1) == 0) return false;
    mp_limb_t h = (x >> 1) | (x & 1);
    double d = (double)(mp_slimb_t)h;
    mp_limb_t s = (mp_limb_t)(mp_slimb_t)sqrt(d + d);
    if (root != NULL)
        root[0] = s;
    return s * s == x;
}

/**
 * @brief 判断双 limb 整数 lo + hi*B 是否为完全平方数，并可选输出平方根
 * @param root 可选根输出指针（长度 2 limb），可为 NULL
 * @param lo 低位 limb
 * @param hi 高位 limb
 * @warning hi>0
 * @note 返回 true 时 root[1] 置 0；返回 false 时 root 的内容未指定。
 * @return 为完全平方数返回 true，否则返回 false
 */
static inline bool perfsqr_2(mp_ptr root, mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0);
    if (((PERFSQR_MOD64_MASK >> (lo & 63)) & 1) == 0) return false;

    /* 模 2^48 - 1 再折 24 bit：u24 ≡ lo + hi*B (mod 63*65) */
    mp_limb_t r48 = PERFSQR_PARTS0(lo) + PERFSQR_PARTS1(hi);
    mp_hlimb_t u24 = (mp_hlimb_t)(r48 & 0xFFFFFFULL) + (mp_hlimb_t)(r48 >> 24);
    if (!perfsqr_mod63_65(u24)) return false;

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
    mp_limb_t s = lmmp_sqrt_2_(r, a);
    if (root != NULL) {
        root[0] = s >> (ev / 2);
        root[1] = 0;
    }
    return (r[0] | r[1]) == 0;
}

#undef PERFSQR_B1
#undef PERFSQR_B2
#undef PERFSQR_B3
#undef PERFSQR_M1
#undef PERFSQR_M2_LOW
#undef PERFSQR_M3
#undef PERFSQR_PARTS0
#undef PERFSQR_PARTS1
#undef PERFSQR_PARTS2
#undef PERFSQR_ADD

LMMP_NOINLINE bool lmmp_perfsqr_ulong_(mp_limb_t x) {
    return perfsqr_ulong(NULL, x);
}

LMMP_NOINLINE bool lmmp_perfsqr_2_(mp_limb_t lo, mp_limb_t hi) {
    return perfsqr_2(NULL, lo, hi);
}

/**
 * @brief 将奇部平方根 [r_odd,odd_m] 左移 64*r_limbs + r_bits 位写入 [root,cap]
 * @warning r_limbs + odd_m <= cap, 0 <= r_bits < LIMB_BITS, sep(root,r_odd)
 */
static inline void perfsqr_shift_root(mp_ptr root, mp_size_t cap,
                                      mp_srcptr r_odd, mp_size_t odd_m,
                                      mp_size_t r_limbs, int r_bits) {
    lmmp_debug_assert(r_limbs + odd_m <= cap);
    lmmp_debug_assert(r_bits >= 0 && r_bits < LIMB_BITS);
    if (r_limbs > 0)
        lmmp_zero(root, r_limbs);
    mp_size_t written = r_limbs + odd_m;
    if (r_bits == 0) {
        lmmp_copy(root + r_limbs, r_odd, odd_m);
    } else {
        mp_limb_t cy = lmmp_shl_(root + r_limbs, r_odd, odd_m, r_bits);
        if (written < cap) {
            root[written++] = cy;
        } else {
            lmmp_debug_assert(cy == 0);
        }
    }
    if (written < cap)
        lmmp_zero(root + written, cap - written);
}

/**
 * @brief 对通过全部模过滤的 [p,n] 做精确判定
 * @warning n>=3, p[n-1]>0, root 为 NULL 或 sep(root,p)，非空时容量至少为 n/2+1 limb
 * @note 临时内存只在通过过滤后申请。仅判定时在同一块末尾放置根。
 */
static LMMP_NOINLINE bool perfsqr_exact(mp_ptr root, mp_srcptr p, mp_size_t n) {
    bool odd = (p[0] & 1) != 0;
    mp_size_t cap = n / 2 + 1;

    if (!odd) {
        mp_size_t z = 0;
        while (p[z] == 0) ++z;
        mp_limb_t first_odd;
        int tz;
        ctz_shr_u64(first_odd, p[z], tz);
        lmmp_debug_assert((tz & 1) == 0);

        mp_size_t rem_n = n - z;
        mp_size_t odd_n = (tz != 0 && (p[n - 1] >> tz) == 0) ? (rem_n - 1) : rem_n;
        mp_size_t r_limbs = z / 2;
        int r_bits = ((z & 1) ? 32 : 0) + (tz >> 1);

        if (odd_n == 1) {
            mp_limb_t q0 = first_odd;
            if (tz != 0 && rem_n == 2)
                q0 |= p[z + 1] << (LIMB_BITS - tz);
            lmmp_debug_assert((q0 & 7) == 1);
            mp_limb_t r0;
            bool ok = perfsqr_ulong(&r0, q0);
            if (ok && root != NULL)
                perfsqr_shift_root(root, cap, &r0, 1, r_limbs, r_bits);
            return ok;
        }
        if (odd_n == 2) {
            mp_limb_t q0, q1;
            if (tz == 0) {
                q0 = p[z];
                q1 = p[z + 1];
            } else {
                q0 = first_odd | (p[z + 1] << (LIMB_BITS - tz));
                q1 = (p[z + 1] >> tz) | (rem_n == 3 ? (p[z + 2] << (LIMB_BITS - tz)) : 0);
            }
            lmmp_debug_assert(q1 > 0 && (q0 & 7) == 1);
            mp_limb_t r2[2];
            bool ok = perfsqr_2(r2, q0, q1);
            if (ok && root != NULL) {
                lmmp_debug_assert(r2[1] == 0);
                perfsqr_shift_root(root, cap, r2, 1, r_limbs, r_bits);
            }
            return ok;
        }
        if (odd_n >= 3 && odd_n >= PERFSQR_BSQRT_THRESHOLD) {
            mp_size_t odd_m = (odd_n + 1) / 2;
            mp_size_t odd_cap = odd_n / 2 + 1;
            mp_size_t s = lmmp_mersenne_next_size_(odd_m);
            mp_size_t work = 2 * s + 2;
            mp_size_t shift_len = tz != 0 ? rem_n : 0;

            TEMP_DECL;
            mp_ptr tp = TALLOC_TYPE(work + odd_cap + shift_len, mp_limb_t);
            mp_ptr r_odd = tp + work;
            mp_srcptr odd_src = p + z;
            if (tz != 0) {
                mp_ptr shifted = r_odd + odd_cap;
                (void)lmmp_shr_(shifted, p + z, rem_n, tz);
                odd_src = shifted;
            }
            lmmp_debug_assert(odd_src[odd_n - 1] != 0 && (odd_src[0] & 7) == 1);
            bool ok = lmmp_bsqrt_(r_odd, odd_src, odd_n, tp, s);
            if (ok && root != NULL)
                perfsqr_shift_root(root, cap, r_odd, odd_m, r_limbs, r_bits);
            TEMP_FREE;
            return ok;
        }
    }

    bool small = odd && n < PERFSQR_SQRT_THRESHOLD;
    bool large = odd && !small && n >= PERFSQR_BSQRT_THRESHOLD;
    mp_size_t m = (n + 1) / 2;
    mp_size_t s = large ? lmmp_mersenne_next_size_(m) : 0;
    mp_size_t work = small ? 2 * m : large ? 2 * s + 2 : cap;

    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(work + (root == NULL ? cap : 0), mp_limb_t);
    if (root == NULL)
        root = tp + work;
    bool ok;
    if (small) {
        ok = lmmp_bsqrt_basecase_(root, p, n, tp);
    } else if (large) {
        ok = lmmp_bsqrt_(root, p, n, tp, s);
    } else {
        lmmp_sqrt_(root, tp, p, n, 0);
        ok = lmmp_zero_q_(tp, cap);
    }
    TEMP_FREE;
    return ok;
}

bool lmmp_perfsqr_root_(mp_ptr root, mp_srcptr p, mp_size_t n) {
    lmmp_param_assert(n > 0 && p != NULL);
    lmmp_param_assert(p[n - 1] > 0);
    if (n == 1) return perfsqr_ulong(root, p[0]);
    if (n == 2) return perfsqr_2(root, p[0], p[1]);

    mp_limb_t lo = p[0];
    if (((PERFSQR_MOD64_MASK >> (lo & 63)) & 1) == 0) return false;
    if ((lo & 15) == 0 && !perfsqr_2adic_exact(p, n)) return false;
    if (!perfsqr_filter_n(p, n)) return false;
    return perfsqr_exact(root, p, n);
}
