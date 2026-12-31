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

#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "impl/mod_1.h"
#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "numth/log2_exp2.h"
#include "numth/perfpow_internal.h"


/* ============================================================================
 * n >= 3 limb 无试除路径用的两级固定复合模数（M1, M2 < B/4）
 * ============================================================================ */

#define PERFPOW_M1      ((mp_limb_t)0x361830A33AE27A17ULL)
#define PERFPOW_M1_DINV ((mp_limb_t)0x6580F8DB68585DA7ULL)
#define PERFPOW_M2      ((mp_limb_t)0x06204F2EF29F7003ULL)
#define PERFPOW_M2_DINV ((mp_limb_t)0xD2D39D35E80ABAABULL)

static const mp_limb_t perfpow_m1_cps[LMMP_MOD_1S_4P_CPS_SIZE] = {
    (mp_limb_t)0x2EE09E54F4EA785CULL,
    (mp_limb_t)2ULL,
    (mp_limb_t)0x279F3D73147617A4ULL,
    (mp_limb_t)0x115FE1F62BA86AC2ULL,
    (mp_limb_t)0x2A4043C1B075A70BULL,
    (mp_limb_t)0x15EB4EECC9D803CEULL,
    (mp_limb_t)0x2C710D81CF2ACE27ULL
};

static const mp_limb_t perfpow_m2_cps[LMMP_MOD_1S_4P_CPS_SIZE] = {
    (mp_limb_t)0x4E4D28A23F4361E2ULL,
    (mp_limb_t)5ULL,
    (mp_limb_t)0x04D3517B24770F85ULL,
    (mp_limb_t)0x005EB3D769CE7AEFULL,
    (mp_limb_t)0x04C6442233FAFD45ULL,
    (mp_limb_t)0x02221876E3001EC9ULL,
    (mp_limb_t)0x02AD319763E2A064ULL
};

LMMP_STATIC_ASSERT(PERFPOW_M1 < LIMB_B_4 && (PERFPOW_M1 & 1) == 1, "PERFPOW_M1 must be odd and < B/4");
LMMP_STATIC_ASSERT((mp_limb_t)(PERFPOW_M1 * PERFPOW_M1_DINV) == 1, "PERFPOW_M1_DINV mismatch");
LMMP_STATIC_ASSERT(PERFPOW_M2 < LIMB_B_4 && (PERFPOW_M2 & 1) == 1, "PERFPOW_M2 must be odd and < B/4");
LMMP_STATIC_ASSERT((mp_limb_t)(PERFPOW_M2 * PERFPOW_M2_DINV) == 1, "PERFPOW_M2_DINV mismatch");

/* 大尺寸无预采模素数时，根长达到该阈值才动态寻找单个 p ≡ 1 (mod q) 做模过滤 */
#define PERFPOW_DYN_MOD_ROOT_LIMBS 24

/* p 为奇素数，r < p，e = (p-1)/q。r² ≡ 1 (mod p) 的解只有 ±1。 */
static inline bool perfpow_euler_pass(mp_limb_t r, mp_limb_t e, mp_limb_t p) {
    if (r == 0)
        return true;
    if (e == 2)
        return r == 1 || r == p - 1;
    if (p <= MP_HLIMB_MAX)
        return lmmp_powmod_uint_odd_((mp_hlimb_t)r, e, (mp_hlimb_t)p) == 1;
    return lmmp_powmod_ulong_odd_(r, e, p) == 1;
}

static inline mp_limb_t perfpow_bitlen(mp_srcptr p, mp_size_t n) {
    lmmp_debug_assert(n > 0 && p[n - 1] > 0);
    return (mp_limb_t)(n - 1) * LIMB_BITS + (mp_limb_t)lmmp_limb_bits_(p[n - 1]);
}

/**
 * @brief 精确检验 [a,an]^q == [target,tn]
 * @param a 候选底数指针，长度为 an limb
 * @param an 候选底数的 limb 长度
 * @param q 奇指数
 * @param target 目标整数指针，长度为 tn limb
 * @param tn 目标整数的 limb 长度
 * @warning an>0, a[an-1]>0, q>=3
 * @return 相等返回 true，否则返回 false
 */
static LMMP_NOINLINE bool perfpow_pow_exact_eq(mp_srcptr a, mp_size_t an, mp_limb_t q, mp_srcptr target, mp_size_t tn) {
    lmmp_debug_assert(an > 0 && a[an - 1] > 0 && q >= 3);
    mp_limb_t ba = perfpow_bitlen(a, an);
    mp_limb_t bt = perfpow_bitlen(target, tn);
    if (ba < 2)
        return false;
    /* 2^(q*(ba-1)) <= a^q < 2^(q*ba) ⟹ q*(ba-1) < bt <= q*ba */
    u128 lo_b = (u128)q * (ba - 1);
    u128 hi_b = (u128)q * ba;
    if ((u128)bt <= lo_b || (u128)bt > hi_b)
        return false;

    TEMP_DECL;
    mp_size_t cap = lmmp_pow_size_(a, an, q) + 3;
    mp_ptr restrict tmp = TALLOC_TYPE(cap, mp_limb_t);
    mp_size_t plen = lmmp_pow_(tmp, cap, a, an, q);
    bool eq = (plen == tn && lmmp_cmp_(tmp, target, tn) == 0);
    TEMP_FREE;
    return eq;
}

/**
 * @brief 计算 [np,nn] 的 128 bit 精度定点对数 (bt-1)*2^128 + log2_fixed_128
 * @param L 输出数组，依次为小数低 64 bit、小数高 64 bit、整数部分 bt-1
 * @param np 输入整数指针，长度为 nn limb
 * @param nn 输入整数的 limb 长度
 * @param bt 输入整数的位长
 * @warning nn>=3, np[nn-1]>0
 */
static void perfpow_log2_128(mp_limb_t L[3], mp_srcptr np, mp_size_t nn, mp_limb_t bt) {
    lmmp_debug_assert(nn >= 3 && np[nn - 1] > 0);
    int top_bits = lmmp_limb_bits_(np[nn - 1]);
    int lz = LIMB_BITS - top_bits;
    mp_limb_t w2, w1, w0;
    if (lz == 0) {
        w2 = np[nn - 1];
        w1 = np[nn - 2];
        w0 = np[nn - 3];
    } else {
        w2 = (np[nn - 1] << lz) | (np[nn - 2] >> top_bits);
        w1 = (np[nn - 2] << lz) | (np[nn - 3] >> top_bits);
        w0 = (np[nn - 3] << lz) | ((nn >= 4) ? (np[nn - 4] >> top_bits) : 0);
    }
    mp_limb_t hi128 = (w2 << 1) | (w1 >> 63);
    mp_limb_t lo128 = (w1 << 1) | (w0 >> 63);
    mp_limb_t f128[2];
    log2_fixed_128(f128, hi128, lo128);
    L[0] = f128[0];
    L[1] = f128[1];
    L[2] = bt - 1;
}

/**
 * @brief 在候选根位长不超过 114 bit 时，用定点对数估计并精确验证奇素数 q 次根
 * @param root_out 可选根输出缓冲（至多写 2 limb），为 NULL 时不写入
 * @param rn_out 根长度输出指针（root_out 非空且命中时写入）
 * @param L [np,nn] 的 128 bit 定点对数
 * @param np 当前奇数余因子指针，长度为 nn limb
 * @param nn 当前余因子的 limb 长度
 * @param q 待检验奇素数指数
 * @param e floor((bt-1)/q)，要求 0<=e<114
 * @note 对数输入截断与定点舍入合计小于 5 ulp，除以 q>=3 后误差小于 3 ulp，
 *       经 exp2 放大后仍小于 16 ulp；候选仍须通过低 limb 和全幂校验。
 * @return 存在整数 q 次根返回 true，否则返回 false
 */
static bool perfpow_check_odd_q_msb(
    mp_ptr root_out, mp_size_t* rn_out,
    const mp_limb_t L[3], mp_srcptr np, mp_size_t nn, mp_limb_t q, mp_limb_t e
) {
    mp_limb_t rem = L[2] - e * q;
    lmmp_debug_assert(e < 114);
    if (e == 0)
        return false;

    mp_limb_t alo = 0, ahi = 0;
    if (e <= 50) {
        mp_limb_t rem2;
        mp_limb_t g1 = _udiv128by64to64_(rem, L[1], q, &rem2);
        (void)rem2;
        mp_limb_t m64 = exp2_fixed_64(g1);
        unsigned sh = 64U - (unsigned)e; /* in [14, 63] */
        mp_limb_t mask = ((mp_limb_t)1 << sh) - 1;
        mp_limb_t frac = m64 & mask;
        if (frac > 16 && frac < mask - 15)
            return false;
        alo = ((mp_limb_t)1 << e) + (m64 >> sh) + (frac > 16 ? 1 : 0);
        ahi = 0;
    } else {
        mp_limb_t rem2, rem3;
        mp_limb_t g1 = _udiv128by64to64_(rem, L[1], q, &rem2);
        mp_limb_t g0 = _udiv128by64to64_(rem2, L[0], q, &rem3);
        (void)rem3;
        mp_limb_t m128[2];
        exp2_fixed_128(m128, g1, g0);

        unsigned sh = 128U - (unsigned)e;
        u128 m = ((u128)m128[1] << 64) | m128[0];
        u128 mask = ((u128)1 << sh) - 1;
        u128 frac = m & mask;
        if (frac > 16 && frac < mask - 15)
            return false;
        u128 a = ((u128)1 << e) + (m >> sh) + (frac > 16);
        alo = _u128low(a);
        ahi = _u128high(a);
    }

    if ((alo & 1) == 0)
        return false;
    if (ahi == 0 && alo < 3)
        return false;
    if (perfpow_pow_u64(alo, q) != np[0])
        return false;

    mp_limb_t cand[2] = {alo, ahi};
    mp_size_t cn = ahi ? 2 : 1;
    if (!perfpow_pow_exact_eq(cand, cn, q, np, nn))
        return false;

    if (root_out != NULL) {
        root_out[0] = cand[0];
        if (cn == 2)
            root_out[1] = cand[1];
        *rn_out = cn;
    }
    return true;
}

/**
 * @brief 用 2-adic 逆根与模逆元提升求候选 q 次根，并做守卫位和全幂校验
 * @param root_out 可选根输出缓冲（至少 (b+63)/64 limb），为 NULL 时不写入
 * @param rn_out 根长度输出指针（root_out 非空且命中时写入）
 * @param np 当前奇数余因子指针，长度为 nn limb
 * @param nn 当前余因子的 limb 长度
 * @param b 候选根的位长上界
 * @param q 待检验奇素数指数
 * @warning nn>=3, q>=3, q%2==1, np[0]%2==1
 * @return 存在整数 q 次根返回 true，否则返回 false
 */
static LMMP_NOINLINE bool perfpow_check_odd_q_broot(
    mp_ptr root_out, mp_size_t* rn_out,
    mp_srcptr np, mp_size_t nn, mp_limb_t b, mp_limb_t q
) {
    lmmp_debug_assert(nn >= 3 && q >= 3 && (q & 1) == 1 && (np[0] & 1) == 1);
    mp_size_t l_root = (mp_size_t)((b + 63) >> 6);
    mp_size_t l_lift = (mp_size_t)(b >> 6) + 2;
    lmmp_debug_assert(l_lift <= nn);

    TEMP_DECL;
    mp_ptr restrict inv = TALLOC_TYPE(2 * l_lift, mp_limb_t);
    mp_ptr restrict r = inv + l_lift;

    lmmp_brootinv_(inv, np, l_lift, q);
    lmmp_binvert_(r, inv, l_lift, l_lift);

    /* 检验位区间 [b, 64*l_lift)（至少 64 bit 守卫位）全为零 */
    mp_size_t w = (mp_size_t)(b >> 6);
    unsigned bit = (unsigned)(b & 63);
    if ((r[w] >> bit) != 0 || r[w + 1] != 0) {
        TEMP_FREE;
        return false;
    }

    mp_size_t rn = perfpow_trim(r, l_root);
    if (rn == 0 || (r[0] & 1) == 0 || (rn == 1 && r[0] < 3)) {
        TEMP_FREE;
        return false;
    }

    bool ok = perfpow_pow_exact_eq(r, rn, q, np, nn);
    if (ok && root_out != NULL) {
        lmmp_copy(root_out, r, rn);
        *rn_out = rn;
    }
    TEMP_FREE;
    return ok;
}

/**
 * @brief 用试除块中满足 p == 1 (mod q) 的素数 p 过滤 q 次幂候选
 * @param q 待检验的奇素数指数
 * @param res 对应当前余因子的试除块余数
 * @return 0 表示排除，1 表示通过，-1 表示没有适用的模数
 */
static LMMP_NOINLINE int perfpow_filter_harvested(
    mp_limb_t q, const perfpow_residues* res
) {
    int max_tests = (q == 3) ? 6 : (q == 5) ? 4 : (q <= 13) ? 3 : 2;
    int tested = 0;
    for (mp_limb_t p = 2 * q + 1, e = 2; p <= res->last_p && tested < max_tests; p += 2 * q, e += 2) {
        mp_qlimb_t cnt = lmmp_prime_cnt16_((mp_qlimb_t)p);
        if (cnt == 0 || prime_short_table[cnt - 1] != (mp_qlimb_t)p)
            continue;
        mp_qlimb_t idx = (mp_qlimb_t)(cnt - 1);
        /* 在已采块表中二分定位包含 idx 的块 */
        mp_qlimb_t lo = 0, hi = (mp_qlimb_t)(res->count - 1);
        while (lo < hi) {
            mp_qlimb_t mid = (mp_qlimb_t)((lo + hi + 1) >> 1);
            if (res->blks[mid].p0 <= idx)
                lo = mid;
            else
                hi = (mp_qlimb_t)(mid - 1);
        }
        mp_limb_t rp = res->rem[lo] % p;
        if (!perfpow_euler_pass(rp, e, p))
            return 0; /* 拒判 */
        ++tested;
    }
    return tested > 0 ? 1 : -1; /* 1 = 通过过滤，-1 = 采集中无 p ≡ 1 (mod q) */
}

/* 同一个余因子的各个指数共用定点对数和模余数。换根后全部失效。 */
typedef struct {
    const perfpow_residues* residues;
    bool log_ready;
    bool m1_ready, m2_ready;
    mp_limb_t log[3];
    mp_limb_t r1, r2;
} perfpow_filter;

/* 对每个奇素数 q，按 M1、M2 顺序列出 q | (p-1) 的模素数 p。
   第 j 位表示 j 是否属于 {x^q mod p : 0 <= x < p}。因 q 为奇数，可将 ±j 合并，
   只存 0 <= j <= p/2 <= 95。 */
static const struct {
    mp_limb_t lo;
    mp_hlimb_t hi;
    mp_byte_t p;
} perfpow_fixed_masks[] = {
    {0x0000000000000003ULL, 0x00000000U,   7}, /* q = 3  */
    {0x0000000000000023ULL, 0x00000000U,  13}, /* q = 3  */
    {0x0000000000000183ULL, 0x00000000U,  19}, /* q = 3  */
    {0x0000000000008117ULL, 0x00000000U,  31}, /* q = 3  */
    {0x0000000000004D43ULL, 0x00000000U,  37}, /* q = 3  */
    {0x0000000000210917ULL, 0x00000000U,  43}, /* q = 3  */
    {0x0000000019900B0BULL, 0x00000000U,  61}, /* q = 3  */
    {0x000000000B40C32BULL, 0x00000000U,  67}, /* q = 3  */
    {0x000000420866D503ULL, 0x00000000U,  79}, /* q = 3  */
    {0x000004A4C9C0670BULL, 0x00000000U, 103}, /* q = 3  */
    {0x0000000000000003ULL, 0x00000000U,  11}, /* q = 5  */
    {0x0000000000000063ULL, 0x00000000U,  31}, /* q = 5  */
    {0x000000000000420BULL, 0x00000000U,  41}, /* q = 5  */
    {0x0000000020206803ULL, 0x00000000U,  61}, /* q = 5  */
    {0x0000000544900003ULL, 0x00000000U,  71}, /* q = 5  */
    {0x00900271C2004863ULL, 0x00100064U, 191}, /* q = 5  */
    {0x0000000000001003ULL, 0x00000000U,  29}, /* q = 7  */
    {0x00000000000000C3ULL, 0x00000000U,  43}, /* q = 7  */
    {0x0000000002024023ULL, 0x00000000U,  71}, /* q = 7  */
    {0x0000000000000003ULL, 0x00000000U,  23}, /* q = 11 */
    {0x0000000060000003ULL, 0x00000000U,  67}, /* q = 11 */
    {0x0000002400001003ULL, 0x00000000U,  89}, /* q = 11 */
    {0x0000000000800003ULL, 0x00000000U,  53}, /* q = 13 */
    {0x0000000001800003ULL, 0x00000000U,  79}, /* q = 13 */
    {0x0000C00000000003ULL, 0x00000000U, 103}, /* q = 17 */
    {0x0000022000000403ULL, 0x00000000U, 137}, /* q = 17 */
    {0x0002008000000083ULL, 0x00040000U, 191}, /* q = 19 */
    {0x0000000000000003ULL, 0x00000000U,  47}, /* q = 23 */
    {0x0000000000000003ULL, 0x00000000U,  59}, /* q = 29 */
    {0x0000000000000003ULL, 0x00000000U,  83}, /* q = 41 */
};

/* 每组中 [first, mid) 使用 M1，[mid, end) 使用 M2。 */
static const struct {
    mp_byte_t first, mid, end;
} perfpow_fixed_groups[42] = {
    [ 3] = { 0,  7, 10},
    [ 5] = {10, 14, 16},
    [ 7] = {16, 18, 19},
    [11] = {19, 20, 22},
    [13] = {22, 23, 24},
    [17] = {24, 24, 26},
    [19] = {26, 26, 27},
    [23] = {27, 28, 28},
    [29] = {28, 28, 29},
    [41] = {29, 29, 30},
};

static inline bool perfpow_mask_pass(mp_limb_t r, unsigned i) {
    mp_hlimb_t p = perfpow_fixed_masks[i].p;
    mp_hlimb_t j = (mp_hlimb_t)(r % p);
    if (j > p / 2)
        j = p - j;
    if (j < 64)
        return (perfpow_fixed_masks[i].lo >> j) & 1;
    return (perfpow_fixed_masks[i].hi >> (j - 64)) & 1;
}

/* 0 表示排除，1 表示通过，-1 表示没有适用模数。按需计算并缓存余数。 */
static int perfpow_filter_fixed_m12(mp_limb_t q, mp_srcptr cur, mp_size_t cn, perfpow_filter* f) {
    if (q >= sizeof(perfpow_fixed_groups) / sizeof(perfpow_fixed_groups[0]) ||
        perfpow_fixed_groups[q].end == 0)
        return -1;
    unsigned i = perfpow_fixed_groups[q].first;
    unsigned mid = perfpow_fixed_groups[q].mid;
    unsigned end = perfpow_fixed_groups[q].end;
    if (i < mid) {
        if (!f->m1_ready) {
            f->r1 = lmmp_mod_1_pre_4p_blk_(cur, cn, PERFPOW_M1, perfpow_m1_cps, PERFPOW_M1_DINV);
            f->m1_ready = true;
        }
        for (; i < mid; ++i)
            if (!perfpow_mask_pass(f->r1, i))
                return 0;
    }
    if (i < end) {
        if (!f->m2_ready) {
            f->r2 = lmmp_mod_1_pre_4p_blk_(cur, cn, PERFPOW_M2, perfpow_m2_cps, PERFPOW_M2_DINV);
            f->m2_ready = true;
        }
        for (; i < end; ++i)
            if (!perfpow_mask_pass(f->r2, i))
                return 0;
    }
    return 1;
}

/**
 * @brief 对未被预采模数覆盖的大尺寸指数 q，动态寻找一个 p == 1 (mod q) 过滤候选
 * @param np 当前余因子指针，长度为 nn limb
 * @param nn 当前余因子的 limb 长度
 * @param q 待检验奇素数指数
 * @return 未被排除（含未找到可用素数）返回 true，排除返回 false
 */
static LMMP_NOINLINE bool perfpow_filter_dyn_mod(mp_srcptr np, mp_size_t nn, mp_limb_t q) {
    for (mp_limb_t c = 1; c <= 64; ++c) {
        if (q > (LIMB_MAX - 1) / (2 * c))
            break;
        mp_limb_t p = 2 * c * q + 1;
        if (lmmp_is_prime_ulong_(p)) {
            mp_limb_t r = lmmp_mod_1_chunk_(np, nn, p);
            return perfpow_euler_pass(r, 2 * c, p);
        }
    }
    return true;
}

static mp_limb_t perfpow_smallest_odd_prime_factor(mp_limb_t g) {
    lmmp_debug_assert(g >= 3 && (g & 1) == 1);
    for (mp_limb_t d = 3; (u128)d * d <= g; d += 2) {
        if (g % d == 0)
            return d;
    }
    return g;
}

/**
 * @brief 按候选根的位长选择定点估计或 2-adic 提升，精确检验奇素数次幂
 * @param root 根输出缓冲区，长度至少为 (cn+1)/2 个 limb，仅判定时可为 NULL
 * @param rn 输出根的实际 limb 长度，root 非空且命中时写入
 * @param cur 当前奇数余因子
 * @param cn 余因子的 limb 长度
 * @param bt 余因子的位长
 * @param q 待检验的奇素数指数
 * @param f 当前余因子的对数和模余数缓存，余因子改变后须重新初始化
 * @return 存在整数 q 次根时返回 true
 */
static bool perfpow_check_odd_q(
    mp_ptr root, mp_size_t* rn, mp_srcptr cur, mp_size_t cn, mp_limb_t bt, mp_limb_t q, perfpow_filter* f
) {
    mp_limb_t bits = (bt - 1) / q + 1;
    if (bits <= 114) {
        if (!f->log_ready) {
            perfpow_log2_128(f->log, cur, cn, bt);
            f->log_ready = true;
        }
        return perfpow_check_odd_q_msb(root, rn, f->log, cur, cn, q, bits - 1);
    }

    /* 0 表示排除，1 表示通过，-1 表示没有适用的模数。 */
    int pass = -1;
    const perfpow_residues* res = f->residues;
    if (res != NULL && res->count != 0)
        pass = perfpow_filter_harvested(q, res);
    if (pass < 0)
        pass = perfpow_filter_fixed_m12(q, cur, cn, f);
    if (pass == 0)
        return false;
    if (pass < 0 && (bits + 63) / 64 >= PERFPOW_DYN_MOD_ROOT_LIMBS && !perfpow_filter_dyn_mod(cur, cn, q))
        return false;
    return perfpow_check_odd_q_broot(root, rn, cur, cn, bits, q);
}

typedef struct {
    mp_hlimb_t index;
    prime_cache_t cache;
    mp_hlimb_t pos;
    mp_limb_t large;
} perfpow_primes;

/**
 * @brief 从短表之后继续枚举奇素数指数，不超过 limit 时返回下一素数
 * @param it 素数枚举状态，短表耗尽后按需初始化并维护 prime_cache_t
 * @param limit 指数上界
 * @return 下一素数；超过上界返回 0
 */
static LMMP_NOINLINE mp_limb_t perfpow_next_large_prime(perfpow_primes* it, mp_limb_t limit) {
    if (limit < PRIME_SHORT_TABLE_N)
        return 0;
    if (it->cache.pp == NULL) {
        mp_hlimb_t end = limit > MP_HLIMB_MAX ? MP_HLIMB_MAX : (mp_hlimb_t)limit;
        lmmp_prime_int_table_init_(end);
        lmmp_prime_cache_init_(&it->cache, end);
    }
    while (it->pos >= it->cache.size) {
        if (it->cache.is_end) {
            while (it->large <= limit) {
                mp_limb_t q = it->large;
                it->large += 2;
                if (lmmp_is_prime_ulong_(q))
                    return q;
            }
            return 0;
        }
        lmmp_prime_cache_next_(&it->cache);
        it->pos = 0;
        while (it->pos < it->cache.size && it->cache.pp[it->pos] < PRIME_SHORT_TABLE_N)
            ++it->pos;
    }
    return it->cache.pp[it->pos++];
}

void lmmp_perfpow_odd_(perfpow_state* s, mp_ptr root, const perfpow_residues* residues, mp_limb_t bound) {
    lmmp_debug_assert(s->cn >= 3 && (s->cur[0] & 1) != 0);
    lmmp_debug_assert(s->g == 0 || (s->g >= 3 && (s->g & 1) != 0));

    double min_base = bound >= 3 ? (double)bound + 1.0 : 3.0;
    double inv_log = 1.0 / log2(min_base);
    mp_limb_t bt = perfpow_bitlen(s->cur, s->cn);
    mp_limb_t limit = (mp_limb_t)((double)bt * inv_log) + 1;
    perfpow_primes it = {.index = 1, .large = (mp_limb_t)MP_HLIMB_MAX + 2};
    perfpow_filter filter = {.residues = residues};

    while (s->cn >= 3 && s->g != 1) {
        mp_limb_t q;
        if (s->g != 0)
            q = perfpow_smallest_odd_prime_factor(s->g);
        else if (it.index < PRIME_SHORT_TABLE_SIZE)
            q = prime_short_table[it.index++];
        else
            q = perfpow_next_large_prime(&it, limit);
        if (q == 0 || q > limit)
            break;

        /* 命中后继续提取同一个 q。未命中时，g 中剩余的 q 因子均可排除。 */
        do {
            mp_size_t rn;
            if (!perfpow_check_odd_q(root, &rn, s->cur, s->cn, bt, q, &filter)) {
                if (s->g != 0) {
                    do {
                        s->g /= q;
                    } while (s->g % q == 0);
                }
                break;
            }
            s->k *= q;
            if (root == NULL)
                goto done;
            lmmp_copy(s->cur, root, rn);
            s->cn = rn;
            if (s->g != 0)
                s->g /= q;
            if (rn <= 2 || s->g == 1)
                goto done;

            filter = (perfpow_filter){0};
            bt = perfpow_bitlen(s->cur, rn);
            limit = (mp_limb_t)((double)bt * inv_log) + 1;
        } while (q <= limit && (s->g == 0 || s->g % q == 0));
    }

done:
    if (it.cache.pp != NULL)
        lmmp_prime_cache_free_(&it.cache);
}
