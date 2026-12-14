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
#include "numth/is_prime.h"

/*
  覆盖 [SWbound, 2^128)，依据有限位长精确累加素数幂和显式判别式（以 m = 2 纯整数查表，
  各 188 项，覆盖 b in [82..128]）：
  - t = v_2(n-1) <= 2：提取 (n-1)/2^t 中的奇素因子 ell in {3,5,7,11,13}，对 t=2 叠合
    4 阶 2-进检查并执行 ell-进循环群检查（M=6 用 78..195 轮表，M>=10 用 71..169 轮表）；
    若无可用因子或在 ell>=5 未触发截断条件，则继测至普通 MR 表（91..225 轮，最后基底 <= 1427）；
  - t = 3：封顶 8 阶 2-进循环群联合界（71..177 轮）；
  - t >= 4：封顶 16 阶 2-进循环群联合界（71..169 轮）。
  全流程采用 3 链交错 5 乘小基底 2-bit 固定窗幂循环实现，并以强制内联与 NOINLINE
  边界防止循环群根表引起的寄存器溢出。
 */

#if defined(__GNUC__) || defined(__clang__)
/** 强制内联宏，避免 3 链主循环拆成非内联调用引发栈帧膨胀 */
#define IP2_FORCE_INLINE static inline __attribute__((always_inline))
#else
/** 强制内联宏（非 GCC/Clang 回退为 static inline） */
#define IP2_FORCE_INLINE static inline
#endif

/** 128 位 Hensel 精确除法常量（l^{-1} mod 2^128 与 floor((2^128 - 1) / l)） */
#define IP2_INV3  (((u128)0xaaaaaaaaaaaaaaaaULL << 64) | 0xaaaaaaaaaaaaaaabULL)
#define IP2_BND3  (((u128)0x5555555555555555ULL << 64) | 0x5555555555555555ULL)
#define IP2_INV5  (((u128)0xccccccccccccccccULL << 64) | 0xcccccccccccccccdULL)
#define IP2_BND5  (((u128)0x3333333333333333ULL << 64) | 0x3333333333333333ULL)
#define IP2_INV7  (((u128)0xb6db6db6db6db6dbULL << 64) | 0x6db6db6db6db6db7ULL)
#define IP2_BND7  (((u128)0x2492492492492492ULL << 64) | 0x4924924924924924ULL)
#define IP2_INV11 (((u128)0xa2e8ba2e8ba2e8baULL << 64) | 0x2e8ba2e8ba2e8ba3ULL)
#define IP2_BND11 (((u128)0x1745d1745d1745d1ULL << 64) | 0x745d1745d1745d17ULL)
#define IP2_INV13 (((u128)0xc4ec4ec4ec4ec4ecULL << 64) | 0x4ec4ec4ec4ec4ec5ULL)
#define IP2_BND13 (((u128)0x13b13b13b13b13b1ULL << 64) | 0x3b13b13b13b13b13ULL)

/** @brief 默认 GRH-MR 所需素数基底数查表（m = 2 分块，覆盖位长 b in [82..128]，91..225 轮） */
static const uchar grh_cnt_m2[47 * 4] = {
     91,  92,  92,  93,  93,  94,  95,  95,  96,  96,  97,  97,  98,  99,  99, 100,
    100, 101, 102, 102, 103, 103, 104, 104, 105, 106, 106, 107, 108, 108, 109, 109,
    110, 111, 111, 112, 113, 113, 114, 114, 115, 116, 116, 117, 118, 118, 119, 119,
    120, 121, 121, 122, 123, 123, 124, 124, 125, 126, 127, 127, 128, 129, 129, 130,
    131, 131, 132, 132, 133, 134, 135, 135, 136, 137, 137, 138, 139, 139, 140, 141,
    142, 142, 143, 143, 144, 145, 146, 146, 147, 148, 149, 149, 150, 151, 151, 152,
    153, 154, 154, 155, 156, 157, 157, 158, 159, 159, 160, 161, 162, 162, 163, 164,
    165, 166, 166, 167, 168, 169, 169, 170, 171, 172, 172, 173, 174, 175, 175, 176,
    177, 178, 178, 179, 180, 181, 182, 182, 183, 184, 185, 185, 186, 187, 188, 188,
    189, 190, 191, 192, 193, 194, 194, 195, 196, 197, 198, 198, 199, 200, 201, 201,
    203, 203, 204, 205, 206, 207, 207, 208, 209, 210, 211, 211, 213, 213, 214, 215,
    216, 217, 218, 218, 219, 220, 221, 222, 223, 224, 224, 225,
};

/** @brief M >= 6 联合界素数基底数查表（t = 1 且 v_3(n-1) = 1，78..195 轮，b in [82..128]） */
static const uchar grh_cnt_m2_6[47 * 4] = {
     78,  78,  79,  79,  80,  80,  81,  81,  82,  82,  83,  83,  84,  84,  85,  85,
     86,  86,  87,  87,  88,  88,  89,  89,  90,  90,  91,  91,  92,  92,  93,  93,
     94,  95,  95,  96,  96,  97,  97,  98,  98,  99,  99, 100, 101, 101, 102, 102,
    103, 103, 104, 104, 105, 106, 106, 107, 107, 108, 108, 109, 110, 110, 111, 111,
    112, 113, 113, 114, 114, 115, 116, 116, 117, 117, 118, 118, 119, 120, 120, 121,
    122, 122, 123, 123, 124, 125, 125, 126, 126, 127, 128, 128, 129, 130, 130, 131,
    131, 132, 133, 133, 134, 135, 135, 136, 137, 137, 138, 138, 139, 140, 140, 141,
    142, 142, 143, 144, 144, 145, 146, 146, 147, 148, 148, 149, 150, 151, 151, 152,
    152, 153, 154, 154, 155, 156, 157, 157, 158, 159, 159, 160, 161, 162, 162, 163,
    164, 164, 165, 165, 166, 167, 168, 168, 169, 170, 171, 171, 172, 173, 174, 174,
    175, 176, 176, 177, 178, 179, 179, 180, 181, 182, 182, 183, 184, 185, 185, 186,
    187, 188, 188, 189, 190, 191, 191, 192, 193, 194, 194, 195,
};

/** @brief M >= 8 联合界素数基底数查表（t = 3 封顶 8 阶 2-进循环群，71..177 轮，b in [82..128]） */
static const uchar grh_cnt_m2_8[47 * 4] = {
     71,  71,  71,  72,  72,  73,  73,  74,  74,  75,  75,  75,  76,  76,  77,  77,
     77,  78,  78,  79,  79,  80,  80,  81,  81,  82,  82,  82,  83,  83,  84,  84,
     85,  85,  86,  86,  87,  87,  88,  88,  89,  89,  90,  90,  91,  91,  92,  92,
     93,  93,  94,  94,  95,  95,  96,  96,  97,  97,  98,  98,  99,  99, 100, 100,
    101, 102, 102, 102, 103, 104, 104, 105, 105, 106, 106, 107, 108, 108, 109, 109,
    110, 110, 111, 111, 112, 113, 113, 114, 114, 115, 115, 116, 117, 117, 118, 118,
    119, 119, 120, 120, 121, 122, 122, 123, 123, 124, 125, 125, 126, 126, 127, 127,
    128, 129, 129, 130, 131, 131, 132, 132, 133, 134, 134, 135, 136, 136, 137, 137,
    138, 139, 139, 140, 140, 141, 142, 142, 143, 144, 144, 145, 146, 146, 147, 147,
    148, 149, 149, 150, 151, 151, 152, 152, 153, 154, 155, 155, 156, 157, 157, 158,
    159, 159, 160, 160, 161, 162, 163, 163, 164, 165, 165, 166, 167, 167, 168, 169,
    169, 170, 171, 171, 172, 173, 174, 174, 175, 176, 176, 177,
};

/** @brief M >= 10 联合界素数基底数查表（t >= 4 封顶 16 阶或 t <= 2 奇素数群，71..169 轮） */
static const uchar grh_cnt_m2_16[47 * 4] = {
     71,  71,  71,  72,  72,  73,  73,  74,  74,  75,  75,  75,  76,  76,  77,  77,
     77,  78,  78,  79,  79,  80,  80,  81,  81,  82,  82,  82,  83,  83,  84,  84,
     85,  85,  86,  86,  87,  87,  88,  88,  89,  89,  89,  90,  90,  91,  91,  92,
     92,  93,  93,  93,  94,  95,  95,  95,  96,  96,  97,  97,  98,  98,  99,  99,
    100, 100, 101, 101, 102, 102, 103, 103, 104, 105, 105, 105, 106, 107, 107, 107,
    108, 109, 109, 110, 110, 111, 111, 112, 112, 113, 113, 114, 114, 115, 115, 116,
    117, 117, 118, 118, 119, 119, 120, 120, 121, 121, 122, 122, 123, 124, 124, 124,
    125, 126, 126, 127, 127, 128, 128, 129, 130, 130, 131, 131, 132, 132, 133, 133,
    134, 135, 135, 136, 136, 137, 138, 138, 139, 139, 140, 140, 141, 142, 142, 143,
    143, 144, 145, 145, 146, 146, 147, 147, 148, 149, 149, 150, 151, 151, 152, 152,
    153, 154, 154, 155, 155, 156, 157, 157, 158, 159, 159, 160, 160, 161, 162, 162,
    163, 163, 164, 164, 165, 166, 167, 167, 168, 168, 169, 169,
};

/* 四张表均以 (b-82)*4 + j 索引，必须恰好覆盖位长 [82,128] */
LMMP_STATIC_ASSERT(sizeof(grh_cnt_m2) == (128 - 82 + 1) * 4, "grh_cnt_m2 must cover bit lengths 82..128");
LMMP_STATIC_ASSERT(sizeof(grh_cnt_m2_6) == (128 - 82 + 1) * 4, "grh_cnt_m2_6 must cover bit lengths 82..128");
LMMP_STATIC_ASSERT(sizeof(grh_cnt_m2_8) == (128 - 82 + 1) * 4, "grh_cnt_m2_8 must cover bit lengths 82..128");
LMMP_STATIC_ASSERT(sizeof(grh_cnt_m2_16) == (128 - 82 + 1) * 4, "grh_cnt_m2_16 must cover bit lengths 82..128");

/**
 * @brief 计算 128 位奇数在 188 项 GRH-MR 表中的索引 ((b - 82) << 2) | j
 * @param hi 待测数高 64 位（对应 82 <= bitlen(n) <= 128）
 * @return 查表下标 [0..187]
 */
static inline int grh_table_idx(ulong hi) {
    int lz = lmmp_leading_zeros_(hi);
    int b = 128 - lz;  /* n >= SWbound 时 b in [82..128] */
    uint j = (uint)((hi >> (b - 67)) & 3U);
    lmmp_debug_assert(b >= 82 && b <= 128);
    return ((b - 82) << 2) | (int)j;
}

/**
 * @brief 按 2-进封顶阶数与输入高 64 位读取 GRH-MR 所需素数基底数
 * @param hi 待测数高 64 位
 * @param cap_j 2-进阶封顶对数（0 表示普通表，3 表示 M=8 表，4 表示 M>=10 表）
 * @return 待测素数基底上限 cnt
 */
static inline int grh_prime_count(ulong hi, int cap_j) {
    int idx = grh_table_idx(hi);
    if (cap_j == 4) return grh_cnt_m2_16[idx];
    if (cap_j == 3) return grh_cnt_m2_8[idx];
    return grh_cnt_m2[idx];
}

/**
 * @brief t >= 3 路径的 2-进循环群根表状态（封顶 16 阶）
 */
typedef struct {
    int max_k;      /**< 当前已见最高 2-进阶指数（0, 2, 3, 4；0 与 1 平凡通过） */
    u128 r4[2];     /**< 4 阶元集合 {c, -c} */
    u128 r8[4];     /**< 8 阶元集合 {u, -u, uc, -uc} */
    u128 r16[8];    /**< 16 阶元集合 {g, -g, g^3, -g^3, g^5, -g^5, g^7, -g^7} */
} ip2_cyc2_state;

/**
 * @brief e == 1 轻量奇素数 ell-进循环群状态（可叠合 t == 2 的 4 阶 2-进检查）
 */
typedef struct {
    int t;          /**< v_2(n - 1)，取 1 或 2 */
    int max_k2;     /**< t == 2 时已见 2-进阶指数（0 或 2） */
    u128 r4[2];     /**< t == 2 时 4 阶元集合 {c, -c} */
    int ell;        /**< 所选奇素数因子 ell in {3,5,7,11,13} */
    int max_kl;     /**< 是否已观察到 ell 阶非单位元（0 或 1） */
    u128 w[12];     /**< ell 阶单位根非单位元表（最多 ell - 1 <= 12 项） */
} ip2_cyc_e1_state;

/**
 * @brief e >= 2 通用奇素数 ell-进循环群状态（通过 NOINLINE 与 3 链主循环隔离防栈帧膨胀）
 */
typedef struct {
    int t;          /**< v_2(n - 1)，取 1 或 2 */
    int max_k2;     /**< t == 2 时已见 2-进阶指数（0 或 2） */
    u128 r4[2];     /**< t == 2 时 4 阶元集合 {c, -c} */
    int ell;        /**< 所选奇素数因子 ell in {3,5,7,11,13} */
    int e;          /**< v_ell(n - 1)（>= 2 且 < 82） */
    int max_kl;     /**< 当前已见最高 ell-进阶指数（0..e） */
    u128 w[12];     /**< 当前子群层级的 ell 阶非单位元表 */
    u128 g_step[82]; /**< 各层子群生成元链 g_step[1..max_kl] */
    u128 r9[8];     /**< ell == 3 且 e == 2 到达 9 阶时的 8 项非单位元高速缓存 */
} ip2_cyc_gen_state;

/**
 * @brief 判断 x 是否属于 4 阶根表 r4
 * @param x 待查蒙域元素
 * @param r4 长度为 2 的 4 阶元集合
 * @return 命中返回 1，否则返回 0
 */
static inline int ip2_cyc2_in4(u128 x, const u128 r4[2]) {
    return (x == r4[0]) | (x == r4[1]);
}

/**
 * @brief 判断 x 是否属于 8 阶根表 r8
 * @param x 待查蒙域元素
 * @param r8 长度为 4 的 8 阶元集合
 * @return 命中返回 1，否则返回 0
 */
static inline int ip2_cyc2_in8(u128 x, const u128 r8[4]) {
    return (x == r8[0]) | (x == r8[1]) | (x == r8[2]) | (x == r8[3]);
}

/**
 * @brief 判断 x 是否属于 16 阶根表 r16
 * @param x 待查蒙域元素
 * @param r16 长度为 8 的 16 阶元集合
 * @return 命中返回 1，否则返回 0
 */
static inline int ip2_cyc2_in16(u128 x, const u128 r16[8]) {
    return (x == r16[0]) | (x == r16[1]) | (x == r16[2]) | (x == r16[3]) |
           (x == r16[4]) | (x == r16[5]) | (x == r16[6]) | (x == r16[7]);
}

/**
 * @brief 当新基底具有更高的 2-进阶指数 k 时校验旧根归属并扩展 2-进循环群根表
 * @param st 循环群状态指针
 * @param y 当前基底在 2^k 阶层级的投影（蒙域）
 * @param k 投影的 2-进阶指数（k > st->max_k 且 2 <= k <= 4）
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 与已有子群相容并成功扩展返回 1，发现非同一循环群矛盾返回 0
 */
static int ip2_cyc2_promote(
    ip2_cyc2_state* st, u128 y, int k, u128 n, u128 ninv
) {
    lmmp_debug_assert(k > st->max_k && k >= 2 && k <= 4);
    if (k == 2) {
        st->max_k = 2;
        st->r4[0] = y;
        st->r4[1] = n - y;
        return 1;
    }
    if (k == 3) {
        u128 y2 = mont2_sqr(y, n, ninv);
        if (st->max_k == 2 && !ip2_cyc2_in4(y2, st->r4)) return 0;
        st->max_k = 3;
        st->r4[0] = y2;
        st->r4[1] = n - y2;
        u128 y3 = mont2_mul(y, y2, n, ninv);
        st->r8[0] = y;
        st->r8[1] = n - y;
        st->r8[2] = y3;
        st->r8[3] = n - y3;
        return 1;
    }
    u128 y2 = mont2_sqr(y, n, ninv);
    u128 y4 = mont2_sqr(y2, n, ninv);
    if (st->max_k == 2 && !ip2_cyc2_in4(y4, st->r4)) return 0;
    if (st->max_k == 3 && !ip2_cyc2_in8(y2, st->r8)) return 0;
    st->max_k = 4;
    st->r4[0] = y4;
    st->r4[1] = n - y4;
    u128 y6 = mont2_mul(y2, y4, n, ninv);
    st->r8[0] = y2;
    st->r8[1] = n - y2;
    st->r8[2] = y6;
    st->r8[3] = n - y6;
    u128 y3 = mont2_mul(y, y2, n, ninv);
    u128 y5 = mont2_mul(y, y4, n, ninv);
    u128 y7 = mont2_mul(y, y6, n, ninv);
    st->r16[0] = y;
    st->r16[1] = n - y;
    st->r16[2] = y3;
    st->r16[3] = n - y3;
    st->r16[4] = y5;
    st->r16[5] = n - y5;
    st->r16[6] = y7;
    st->r16[7] = n - y7;
    return 1;
}

/**
 * @brief 检验投影 y（2-进阶指数 k）是否归属或可相容扩展当前 2-进循环群
 * @param st 2-进循环群状态
 * @param y 当前基底投影（k >= 2 时有效，蒙域）
 * @param k 投影的 2-进阶指数
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 相容返回 1，矛盾返回 0
 */
static inline int ip2_cyc2_accept(
    ip2_cyc2_state* st, u128 y, int k, u128 n, u128 ninv
) {
    if (k <= 1) return 1;
    if (k <= st->max_k) {
        if (k == 2) return ip2_cyc2_in4(y, st->r4);
        if (k == 3) return ip2_cyc2_in8(y, st->r8);
        return ip2_cyc2_in16(y, st->r16);
    }
    return ip2_cyc2_promote(st, y, k, n, ninv);
}

/**
 * @brief 128 位模加 (a + b) mod n
 * @param a 加数 a（[0, n)）
 * @param b 加数 b（[0, n)）
 * @param n 模数
 * @warning a<n, b<n
 * @return (a + b) mod n
 */
static inline u128 ip2_mont_add(u128 a, u128 b, u128 n) {
    u128 s = a + b;
    if (s < a || s >= n) s -= n;
    return s;
}

/**
 * @brief 蒙域小指数固定加法链求幂 a^exp mod n（特化 3,5,7,11,13）
 * @param a 蒙域底数
 * @param exp 小指数
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return a^exp mod n（蒙域）
 */
IP2_FORCE_INLINE u128 ip2_mont_pow_small(u128 a, ulong exp, u128 one, u128 n, u128 ninv) {
    if (exp == 3) return mont2_mul(mont2_sqr(a, n, ninv), a, n, ninv);
    if (exp == 5) {
        u128 a2 = mont2_sqr(a, n, ninv);
        return mont2_mul(mont2_sqr(a2, n, ninv), a, n, ninv);
    }
    if (exp == 7) {
        u128 a2 = mont2_sqr(a, n, ninv);
        u128 a4 = mont2_sqr(a2, n, ninv);
        return mont2_mul(a4, mont2_mul(a2, a, n, ninv), n, ninv);
    }
    if (exp == 11) {
        u128 a2 = mont2_sqr(a, n, ninv);
        u128 a4 = mont2_sqr(a2, n, ninv);
        u128 a8 = mont2_sqr(a4, n, ninv);
        return mont2_mul(a8, mont2_mul(a2, a, n, ninv), n, ninv);
    }
    if (exp == 13) {
        u128 a2 = mont2_sqr(a, n, ninv);
        u128 a4 = mont2_sqr(a2, n, ninv);
        u128 a8 = mont2_sqr(a4, n, ninv);
        return mont2_mul(mont2_mul(a8, a4, n, ninv), a, n, ninv);
    }
    u128 res = one;
    u128 base = a;
    while (exp) {
        if (exp & 1) res = mont2_mul(res, base, n, ninv);
        exp >>= 1;
        if (exp) base = mont2_sqr(base, n, ninv);
    }
    return res;
}

/**
 * @brief 蒙域连续求 ell^pwr 次幂 a^(ell^pwr) mod n
 * @param a 蒙域底数
 * @param ell 奇素数因子
 * @param pwr 迭代次数（>= 0）
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return a^(ell^pwr) mod n（蒙域）
 */
static inline u128 ip2_mont_pow_ell_pwr(u128 a, int ell, int pwr, u128 one, u128 n, u128 ninv) {
    u128 cur = a;
    for (int i = 0; i < pwr; i++) cur = ip2_mont_pow_small(cur, (ulong)ell, one, n, ninv);
    return cur;
}

/**
 * @brief 校验 x 是否为本原 ell 次分圆根（即 Phi_ell(x) == 0 mod n）
 * @param x 蒙域元素（已非 1）
 * @param ell 奇素数
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 若满足 1 + x + ... + x^(ell-1) == 0 (mod n) 返回 1，否则返回 0
 */
static LMMP_NOINLINE int ip2_check_phi_ell(u128 x, int ell, u128 one, u128 n, u128 ninv) {
    if (ell == 3) {
        u128 x2 = mont2_sqr(x, n, ninv);
        u128 s = ip2_mont_add(x2, x, n);
        return ip2_mont_add(s, one, n) == 0;
    }
    u128 acc = one;
    for (int j = 1; j < ell; j++) {
        acc = mont2_mul(acc, x, n, ninv);
        acc = ip2_mont_add(acc, one, n);
    }
    return acc == 0;
}

/**
 * @brief 从首个非平凡 ell 次单位根 x0 校验分圆多项式并建立 e == 1 非单位元根表
 * @param st e == 1 状态指针
 * @param x0 a^((n-1)/ell) mod n（已排除 1，蒙域）
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 满足分圆根条件返回 1，否则返回 0
 */
static LMMP_NOINLINE int ip2_cyc_e1_promote(
    ip2_cyc_e1_state* st, u128 x0, u128 one, u128 n, u128 ninv
) {
    if (!ip2_check_phi_ell(x0, st->ell, one, n, ninv)) return 0;
    st->max_kl = 1;
    st->w[0] = x0;
    if (st->ell == 3) {
        u128 s = ip2_mont_add(x0, one, n);
        st->w[1] = s ? n - s : 0;
        return 1;
    }
    for (int r = 1; r < st->ell - 1; r++) {
        st->w[r] = mont2_mul(st->w[r - 1], x0, n, ninv);
    }
    return 1;
}

/**
 * @brief 校验 e == 1 分量下的 ell 次投影 x0 是否落入公共 ell 阶循环群
 * @param st e == 1 状态指针
 * @param x0 a^((n-1)/ell) mod n（蒙域）
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 归属公共群返回 1，矛盾返回 0
 */
static inline int ip2_cyc_e1_accept(
    ip2_cyc_e1_state* st, u128 x0, u128 one, u128 n, u128 ninv
) {
    if (x0 == one) return 1;
    if (st->max_kl == 0) return ip2_cyc_e1_promote(st, x0, one, n, ninv);
    if (st->ell == 3) return (x0 == st->w[0]) | (x0 == st->w[1]);
    if (st->ell == 5) {
        return (x0 == st->w[0]) | (x0 == st->w[1]) | (x0 == st->w[2]) | (x0 == st->w[3]);
    }
    for (int r = 0; r < st->ell - 1; r++) {
        if (x0 == st->w[r]) return 1;
    }
    return 0;
}

/**
 * @brief 在 ell-进循环群第二阶段校验 2-进分量 z = y^(ell^e) 并提取 ell-进投影 x0 = y^(2^t)
 * @param y 已算出的 a^h mod n（h = (n-1)/(2^t * ell^e)，蒙域）
 * @param z 已算出的 y^(ell^e) = a^d mod n（蒙域）
 * @param t v_2(n - 1)（仅允许 1 或 2）
 * @param max_k2 t == 2 时 4 阶根表初始化标志指针（0 或 2）
 * @param r4 t == 2 时 4 阶元集合 {c, -c}
 * @param one 蒙域 1
 * @param m_1 蒙域 -1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @param x0_out 成功时返回 y^(2^t) mod n（蒙域）
 * @return 通过 2-进及 4 阶公共子群校验返回 1，否则返回 0
 */
IP2_FORCE_INLINE int ip2_cyc_odd_extract_x0(
    u128 y, u128 z, int t, int* max_k2, u128 r4[2],
    u128 one, u128 m_1, u128 n, u128 ninv, u128* x0_out
) {
    if (t == 1) {
        if (z != one && z != m_1) return 0;
        *x0_out = mont2_sqr(y, n, ninv);
        return 1;
    }
    if (z != one && z != m_1) {
        u128 z2 = mont2_sqr(z, n, ninv);
        if (z2 != m_1) return 0;
        if (*max_k2 == 0) {
            *max_k2 = 2;
            r4[0] = z;
            r4[1] = n - z;
        } else if (z != r4[0] && z != r4[1]) {
            return 0;
        }
    }
    u128 y2 = mont2_sqr(y, n, ninv);
    *x0_out = mont2_sqr(y2, n, ninv);
    return 1;
}

/**
 * @brief e == 1 奇素数循环群的第二阶段检测（t=1/2 叠合 4 阶 2-进及 ell 阶群检）
 * @param y a^h mod n（蒙域）
 * @param ctx 小基底上下文
 * @param st e == 1 状态指针
 * @return 通过返回 1，检出合数或非同一循环群矛盾返回 0
 */
IP2_FORCE_INLINE int ip2_stage2_cyc_e1(u128 y, const ip2_small_ctx* ctx, ip2_cyc_e1_state* st) {
    const u128 one = ctx->one, m_1 = ctx->m_1, n = ctx->n, ninv = ctx->ninv;
    if (y == one || y == m_1) return 1;

    u128 z = ip2_mont_pow_small(y, (ulong)st->ell, one, n, ninv);
    u128 x0 = 0;
    if (!ip2_cyc_odd_extract_x0(y, z, st->t, &st->max_k2, st->r4, one, m_1, n, ninv, &x0)) {
        return 0;
    }
    return ip2_cyc_e1_accept(st, x0, one, n, ninv);
}

/**
 * @brief 利用已有生成元链逐层消去校验 x0（阶 ell^k，k <= max_kl）是否属于当前循环子群
 * @param st 通用 ell-进循环群状态
 * @param x0 待检投影（蒙域）
 * @param chain x0 逐次求 ell 次幂链 chain[0..k-1]
 * @param k x0 的 ell-进阶指数（1 <= k <= st->max_kl）
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 属于当前循环群返回 1，否则返回 0
 */
static int ip2_cyc_gen_verify_member(
    const ip2_cyc_gen_state* st, u128 x0, const u128* chain, int k,
    u128 one, u128 n, u128 ninv
) {
    const int ell = st->ell;
    u128 u = x0;
    for (int m = k; m >= 1; m--) {
        u128 u_top = (m == k) ? chain[k - 1] : ip2_mont_pow_ell_pwr(u, ell, m - 1, one, n, ninv);
        if (u_top != one) {
            int idx = -1;
            for (int r = 0; r < ell - 1; r++) {
                if (u_top == st->w[r]) {
                    idx = r;
                    break;
                }
            }
            if (idx < 0) return 0;
            int j = ell - 1 - idx;
            u128 gmul = (j == 1) ? st->g_step[m] : ip2_mont_pow_small(st->g_step[m], (ulong)j, one, n, ninv);
            u = mont2_mul(u, gmul, n, ninv);
        }
    }
    return u == one;
}

/**
 * @brief 以新的高阶生成元幂链初始化通用 ell-进循环群状态（并缓存 ell=3,e=2 的 r9 表）
 * @param st 通用状态指针
 * @param chain 新生成元的 ell 次幂链 chain[0..k-1]
 * @param k 新生成元的 ell-进阶指数
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 */
static void ip2_cyc_gen_init(
    ip2_cyc_gen_state* st, const u128* chain, int k, u128 n, u128 ninv
) {
    const int ell = st->ell;
    st->max_kl = k;
    u128 w0 = chain[k - 1];
    st->w[0] = w0;
    for (int r = 1; r < ell - 1; r++) {
        st->w[r] = mont2_mul(st->w[r - 1], w0, n, ninv);
    }
    for (int m = 1; m <= k; m++) {
        st->g_step[m] = chain[k - m];
    }
    if (ell == 3 && st->e == 2 && k == 2) {
        u128 g = chain[0];
        st->r9[0] = g;
        for (int r = 1; r < 8; r++) {
            st->r9[r] = mont2_mul(st->r9[r - 1], g, n, ninv);
        }
    }
}

/**
 * @brief 检验投影 x0（阶可至 ell^e）是否归属或可相容扩展当前通用 ell-进循环群
 * @param st 通用状态指针
 * @param x0 待检投影 y^(2^t) mod n（蒙域）
 * @param one 蒙域 1
 * @param n 模数
 * @param ninv n 对 B^2 的正逆元
 * @return 相容返回 1，矛盾或超出阶上界返回 0
 */
static LMMP_NOINLINE int ip2_cyc_gen_accept(
    ip2_cyc_gen_state* st, u128 x0, u128 one, u128 n, u128 ninv
) {
    lmmp_debug_assert(st->e < 82);
    if (x0 == one) return 1;
    const int ell = st->ell;
    if (ell == 3 && st->e == 2 && st->max_kl == 2) {
        for (int r = 0; r < 8; r++) {
            if (x0 == st->r9[r]) return 1;
        }
        return 0;
    }

    u128 chain[82];
    u128 cur = x0;
    int k = 0;
    while (cur != one) {
        if (k >= st->e) return 0;
        chain[k++] = cur;
        cur = ip2_mont_pow_small(cur, (ulong)ell, one, n, ninv);
    }

    if (st->max_kl == 0) {
        if (!ip2_check_phi_ell(chain[k - 1], ell, one, n, ninv)) return 0;
        ip2_cyc_gen_init(st, chain, k, n, ninv);
        return 1;
    }
    if (k <= st->max_kl) {
        return ip2_cyc_gen_verify_member(st, x0, chain, k, one, n, ninv);
    }
    if (!ip2_check_phi_ell(chain[k - 1], ell, one, n, ninv)) return 0;

    ip2_cyc_gen_state next_st = *st;
    ip2_cyc_gen_init(&next_st, chain, k, n, ninv);
    u128 old_g = st->g_step[st->max_kl];
    u128 old_chain[82];
    u128 oc = old_g;
    for (int m = 0; m < st->max_kl; m++) {
        old_chain[m] = oc;
        oc = ip2_mont_pow_small(oc, (ulong)ell, one, n, ninv);
    }
    if (!ip2_cyc_gen_verify_member(&next_st, old_g, old_chain, st->max_kl, one, n, ninv)) return 0;
    *st = next_st;
    return 1;
}

/**
 * @brief e >= 2 奇素数循环群的第二阶段检测（t=1/2 叠合 4 阶 2-进及 ell^e 阶群检）
 * @param y a^h mod n（蒙域）
 * @param ctx 小基底上下文
 * @param st 通用状态指针
 * @return 通过返回 1，检出合数或非同一循环群矛盾返回 0
 */
static LMMP_NOINLINE int ip2_stage2_cyc_gen(
    u128 y, const ip2_small_ctx* ctx, ip2_cyc_gen_state* st
) {
    const u128 one = ctx->one, m_1 = ctx->m_1, n = ctx->n, ninv = ctx->ninv;
    if (y == one || y == m_1) return 1;

    u128 z = ip2_mont_pow_ell_pwr(y, st->ell, st->e, one, n, ninv);
    u128 x0 = 0;
    if (!ip2_cyc_odd_extract_x0(y, z, st->t, &st->max_k2, st->r4, one, m_1, n, ninv, &x0)) {
        return 0;
    }
    return ip2_cyc_gen_accept(st, x0, one, n, ninv);
}

/**
 * @brief 按工作模式分发单条基底幂结果的第二阶段测试
 * @param v 已计算好的基底幂（普通/2-进模式为 b^d，奇素数模式为 b^h，蒙域）
 * @param t v_2(n - 1)
 * @param cap_j 2-进封顶对数（0, 3 或 4）
 * @param ctx 小基底上下文
 * @param st 2-进循环群状态（cap_j != 0 且 odd_mode == 0 时有效）
 * @param m1_out 可选输出 -1 命中标志
 * @param odd_mode 0 = 常规或 2-进模式；1 = ell e==1 模式；2 = ell e>=2 模式
 * @param st_odd 奇素数循环群状态指针（odd_mode != 0 时有效）
 * @return 通过返回 1，失败返回 0
 */
IP2_FORCE_INLINE int ip2_stage2_dispatch(
    u128 v, slong t, int cap_j, const ip2_small_ctx* ctx, ip2_cyc2_state* st, int* m1_out,
    int odd_mode, void* st_odd
) {
    if (odd_mode == 1) {
        return ip2_stage2_cyc_e1(v, ctx, (ip2_cyc_e1_state*)st_odd);
    }
    if (odd_mode == 2) {
        return ip2_stage2_cyc_gen(v, ctx, (ip2_cyc_gen_state*)st_odd);
    }
    if (cap_j == 0) {
        return ip2_mont_sprp_stage2_(v, t, ctx->one, ctx->m_1, ctx->n, ctx->ninv, m1_out);
    }
    u128 y = 0;
    int k = 0;
    if (!ip2_mont_sprp_stage2_cyc_(
            v, t, cap_j, ctx->one, ctx->m_1, ctx->n, ctx->ninv, &y, &k))
        return 0;
    return ip2_cyc2_accept(st, y, k, ctx->n, ctx->ninv);
}

/**
 * @brief 3 链交错 5 乘 2-bit 固定窗奇基底 MR 核心模板（供四个入口专化内联）
 * @param ctx 已初始化小基底上下文
 * @param d 奇部分指数（odd_mode == 0 时为 (n-1)/2^t，否则为 (n-1)/(2^t * ell^e)）
 * @param ebits d 的有效位数
 * @param t v_2(n - 1)
 * @param cnt 目标素数基底数上限
 * @param cap_j 2-进封顶对数（0, 3 或 4）
 * @param st 2-进循环群状态指针
 * @param m1_out 可选输出 -1 命中标志
 * @param odd_mode 0 = 普通/2-进；1 = ell e==1；2 = ell e>=2
 * @param fallback_cnt odd_mode != 0 且未触发提前截断条件时的补测上限
 * @param req_kl 触发提前截断所需的最小 max_kl 阈值（0 表示无需等待非单位元）
 * @param st_odd 奇素数循环群状态指针
 * @return 全部受测基底通过返回 1，检出合数或矛盾返回 0
 */
IP2_FORCE_INLINE int ip2_small_3ch_mr_impl(
    const ip2_small_ctx* ctx, u128 d, int ebits, slong t, int cnt,
    int cap_j, ip2_cyc2_state* st, int* m1_out,
    int odd_mode, int fallback_cnt, int req_kl, void* st_odd
) {
    const u128 n = ctx->n, ninv = ctx->ninv, R2 = ctx->R2;
    const int top_bits = ((ebits - 1) & 1) + 1;
    const uint w0 = ebits >= 2 ? (uint)(d >> (ebits - top_bits)) : 1U;
    int i = 1;

    lmmp_debug_assert(cnt <= 225); /* prime_short_table[i]^3 < 2^32 */

    for (;;) {
        for (; i + 2 < cnt; i += 3) {
            ulong b1 = prime_short_table[i];
            ulong b2 = prime_short_table[i + 1];
            ulong b3 = prime_short_table[i + 2];
            ulong t1[4], t2[4], t3[4];
            t1[1] = b1; t1[2] = b1 * b1; t1[3] = t1[2] * b1;
            t2[1] = b2; t2[2] = b2 * b2; t2[3] = t2[2] * b2;
            t3[1] = b3; t3[2] = b3 * b3; t3[3] = t3[2] * b3;

            u128 v1 = ip2_mont_to_mont1_(t1[w0], R2, n, ninv);
            u128 v2 = ip2_mont_to_mont1_(t2[w0], R2, n, ninv);
            u128 v3 = ip2_mont_to_mont1_(t3[w0], R2, n, ninv);
            if (ebits > 2) {
                for (int bit = ebits - top_bits - 2; bit >= 0; bit -= 2) {
                    uint w = (uint)((d >> bit) & 3);
                    v1 = mont2_sqr(v1, n, ninv);
                    v2 = mont2_sqr(v2, n, ninv);
                    v3 = mont2_sqr(v3, n, ninv);
                    v1 = mont2_sqr(v1, n, ninv);
                    v2 = mont2_sqr(v2, n, ninv);
                    v3 = mont2_sqr(v3, n, ninv);
                    if (w) {
                        v1 = ip2_mul_plain_small_(v1, t1[w], ctx);
                        v2 = ip2_mul_plain_small_(v2, t2[w], ctx);
                        v3 = ip2_mul_plain_small_(v3, t3[w], ctx);
                    }
                }
            }
            if (!ip2_stage2_dispatch(v1, t, cap_j, ctx, st, m1_out, odd_mode, st_odd)) return 0;
            if (!ip2_stage2_dispatch(v2, t, cap_j, ctx, st, m1_out, odd_mode, st_odd)) return 0;
            if (!ip2_stage2_dispatch(v3, t, cap_j, ctx, st, m1_out, odd_mode, st_odd)) return 0;
        }
        if (i + 1 < cnt) {
            ulong b1 = prime_short_table[i];
            ulong b2 = prime_short_table[i + 1];
            ulong t1[4], t2[4];
            t1[1] = b1; t1[2] = b1 * b1; t1[3] = t1[2] * b1;
            t2[1] = b2; t2[2] = b2 * b2; t2[3] = t2[2] * b2;
            u128 v1 = ip2_mont_to_mont1_(t1[w0], R2, n, ninv);
            u128 v2 = ip2_mont_to_mont1_(t2[w0], R2, n, ninv);
            if (ebits > 2) {
                for (int bit = ebits - top_bits - 2; bit >= 0; bit -= 2) {
                    uint w = (uint)((d >> bit) & 3);
                    v1 = mont2_sqr(v1, n, ninv);
                    v2 = mont2_sqr(v2, n, ninv);
                    v1 = mont2_sqr(v1, n, ninv);
                    v2 = mont2_sqr(v2, n, ninv);
                    if (w) {
                        v1 = ip2_mul_plain_small_(v1, t1[w], ctx);
                        v2 = ip2_mul_plain_small_(v2, t2[w], ctx);
                    }
                }
            }
            if (!ip2_stage2_dispatch(v1, t, cap_j, ctx, st, m1_out, odd_mode, st_odd)) return 0;
            if (!ip2_stage2_dispatch(v2, t, cap_j, ctx, st, m1_out, odd_mode, st_odd)) return 0;
            i += 2;
        }
        if (i < cnt) {
            ulong b = prime_short_table[i];
            ulong tbl[4];
            tbl[1] = b; tbl[2] = b * b; tbl[3] = tbl[2] * b;
            u128 v = ip2_mont_to_mont1_(tbl[w0], R2, n, ninv);
            if (ebits > 2) {
                for (int bit = ebits - top_bits - 2; bit >= 0; bit -= 2) {
                    uint w = (uint)((d >> bit) & 3);
                    v = mont2_sqr(v, n, ninv);
                    v = mont2_sqr(v, n, ninv);
                    if (w) v = ip2_mul_plain_small_(v, tbl[w], ctx);
                }
            }
            if (!ip2_stage2_dispatch(v, t, cap_j, ctx, st, m1_out, odd_mode, st_odd)) return 0;
            i += 1;
        }
        if (odd_mode == 0) break;
        if (odd_mode == 1) {
            ip2_cyc_e1_state* se = (ip2_cyc_e1_state*)st_odd;
            if ((se->t == 2 && se->max_k2 == 0) || req_kl == 0 || se->max_kl >= req_kl) break;
        } else {
            ip2_cyc_gen_state* sg = (ip2_cyc_gen_state*)st_odd;
            if ((sg->t == 2 && sg->max_k2 == 0) || req_kl == 0 ||
                (sg->ell == 3 && sg->max_kl == 0) || sg->max_kl >= req_kl) break;
        }
        if (fallback_cnt <= cnt) break;
        cnt = fallback_cnt;
    }
    return 1;
}

int lmmp_ip2_small_3ch_mr_(
    const ip2_small_ctx* ctx, u128 d, int ebits, slong t, int cnt, int* m1_out
) {
    return ip2_small_3ch_mr_impl(ctx, d, ebits, t, cnt, 0, NULL, m1_out, 0, 0, 0, NULL);
}

/**
 * @brief 专化包装：t >= 3 的 2-进封顶 8/16 阶 3 链 MR 入口（NOINLINE 防根表溢出）
 * @param ctx 已初始化小基底上下文
 * @param d 奇部分指数 (n - 1) >> t
 * @param ebits d 的有效位数
 * @param t v_2(n - 1)（>= 3）
 * @param cnt 素数基底上限
 * @param cap_j 2-进封顶对数（3 或 4）
 * @param st 2-进循环群状态指针
 * @return 通过返回 1，失败返回 0
 */
static LMMP_NOINLINE int ip2_small_3ch_mr_cyc2(
    const ip2_small_ctx* ctx, u128 d, int ebits, slong t, int cnt, int cap_j, ip2_cyc2_state* st
) {
    return ip2_small_3ch_mr_impl(ctx, d, ebits, t, cnt, cap_j, st, NULL, 0, 0, 0, NULL);
}

/**
 * @brief 专化包装：e == 1 奇素数循环群的 3 链自适应 MR 入口
 * @param ctx 已初始化小基底上下文
 * @param h 指数 (n - 1) / (2^t * ell)
 * @param hbits h 的有效位数
 * @param target_cnt 首段目标基底数（一般为 169 轮或 M=6 表）
 * @param fallback_cnt 未触发截断条件时的备用路径基底数（默认表或 M=6 表）
 * @param req_kl 提前截断所需的最小 ell-进阶（0 或 1）
 * @param st e == 1 状态指针
 * @return 通过返回 1，失败返回 0
 */
static LMMP_NOINLINE int ip2_small_3ch_mr_cyc_e1(
    const ip2_small_ctx* ctx, u128 h, int hbits,
    int target_cnt, int fallback_cnt, int req_kl, ip2_cyc_e1_state* st
) {
    return ip2_small_3ch_mr_impl(ctx, h, hbits, st->t, target_cnt, 0, NULL, NULL, 1, fallback_cnt, req_kl, st);
}

/**
 * @brief 专化包装：e >= 2 奇素数循环群的 3 链自适应 MR 入口
 * @param ctx 已初始化小基底上下文
 * @param h 指数 (n - 1) / (2^t * ell^e)
 * @param hbits h 的有效位数
 * @param target_cnt 首段目标基底数（一般为 169 轮表）
 * @param fallback_cnt 未触发截断条件时的备用路径基底数（M=6 表或默认表）
 * @param req_kl 提前截断所需的最小 ell-进阶（0, 1 或 2）
 * @param st 通用状态指针
 * @return 通过返回 1，失败返回 0
 */
static LMMP_NOINLINE int ip2_small_3ch_mr_cyc_gen(
    const ip2_small_ctx* ctx, u128 h, int hbits,
    int target_cnt, int fallback_cnt, int req_kl, ip2_cyc_gen_state* st
) {
    return ip2_small_3ch_mr_impl(ctx, h, hbits, st->t, target_cnt, 0, NULL, NULL, 2, fallback_cnt, req_kl, st);
}

/**
 * @brief 利用 128 位 Hensel 逆元精确提取 d 中全部奇素因子 ell^e_out
 * @param d 待分解 128 位正整数
 * @param inv ell^(-1) mod 2^128
 * @param bnd floor((2^128 - 1) / ell)
 * @param e_out 返回赋值 v_ell(d)
 * @return 除尽 ell^e_out 后的商 d / ell^e_out
 */
static inline u128 ip2_factor_ell(u128 d, u128 inv, u128 bnd, int* e_out) {
    int e = 0;
    for (;;) {
        u128 q = d * inv;
        if (q > bnd) break;
        d = q;
        e++;
    }
    *e_out = e;
    return d;
}

/**
 * @brief 为 t <= 2 输入从 {3,5,7,11,13} 中按净收益优先级选取最佳奇素因子 ell^e
 * @param d 奇部分 (n - 1) >> t
 * @param t v_2(n - 1)（1 或 2）
 * @param ell_out 选中时返回奇素数 ell
 * @param e_out 选中时返回幂次 e = v_ell(d) >= 1
 * @param h_out 选中时返回剩余因子 h = d / ell^e
 * @return 存在 {3,5,7,11,13} 中因子返回 1，全部互素返回 0
 * @note 优先选取 e == 1 且直接到达 169 轮表的因子；t == 1 时 3 || (n-1) 仅达 M=6，
 *       因此作为次优回退仅当无其它 e == 1 或 e >= 2 因子可用时选用。
 */
static inline int ip2_select_t12_odd(
    u128 d, slong t, int* ell_out, int* e_out, u128* h_out
) {
    static const int ells[5] = {3, 5, 7, 11, 13};
    static const u128 invs[5] = {IP2_INV3, IP2_INV5, IP2_INV7, IP2_INV11, IP2_INV13};
    static const u128 bnds[5] = {IP2_BND3, IP2_BND5, IP2_BND7, IP2_BND11, IP2_BND13};
    int es[5];
    u128 hs[5];

    for (int i = 0; i < 5; i++) {
        hs[i] = ip2_factor_ell(d, invs[i], bnds[i], &es[i]);
    }

    int e1_start = (t == 2) ? 0 : 1;
    for (int i = e1_start; i < 5; i++) {
        if (es[i] == 1) {
            *ell_out = ells[i];
            *e_out = 1;
            *h_out = hs[i];
            return 1;
        }
    }
    for (int i = 0; i < 5; i++) {
        if (es[i] >= 2) {
            *ell_out = ells[i];
            *e_out = es[i];
            *h_out = hs[i];
            return 1;
        }
    }
    if (t == 1 && es[0] == 1) {
        *ell_out = 3;
        *e_out = 1;
        *h_out = hs[0];
        return 1;
    }
    return 0;
}

/**
 * @brief 执行 t <= 2 奇素数 ell-进自适应循环群 GRH-MR 检验路径
 * @param n 待测 128 位奇数（>= SWbound）
 * @param t v_2(n - 1)（1 或 2）
 * @param idx 188 项 GRH 查表下标
 * @param ell 选定奇素因子 ell in {3,5,7,11,13}
 * @param e v_ell(n - 1)（>= 1）
 * @param h 指数 h = (n - 1) / (2^t * ell^e)
 * @return 素数返回 1，合数返回 0
 */
static LMMP_NOINLINE int ip2_grhmr_t12_cyc_odd(
    u128 n, slong t, int idx, int ell, int e, u128 h
) {
    ip2_small_ctx ctx;
    ctx.n = n;
    int hbits = ip2_bitlen_(h);
    u128 y2 = lmmp_ip2_mont_pow2_ctx_(&ctx, h, hbits);

    int target_cnt, fallback_cnt, req_kl;
    if (ell == 3) {
        if (t == 2) {
            target_cnt = grh_cnt_m2_16[idx];
            fallback_cnt = target_cnt;
            req_kl = 0;
        } else if (e >= 2) {
            target_cnt = grh_cnt_m2_16[idx];
            fallback_cnt = grh_cnt_m2_6[idx];
            req_kl = 2;
        } else {
            target_cnt = grh_cnt_m2_6[idx];
            fallback_cnt = target_cnt;
            req_kl = 0;
        }
    } else {
        target_cnt = grh_cnt_m2_16[idx];
        fallback_cnt = grh_cnt_m2[idx];
        req_kl = 1;
    }

    if (e == 1) {
        ip2_cyc_e1_state st;
        st.t = (int)t;
        st.max_k2 = 0;
        st.ell = ell;
        st.max_kl = 0;
        if (!ip2_stage2_cyc_e1(y2, &ctx, &st)) return 0;
        ip2_init_small_ctx_(&ctx);
        return ip2_small_3ch_mr_cyc_e1(&ctx, h, hbits, target_cnt, fallback_cnt, req_kl, &st);
    }

    ip2_cyc_gen_state st;
    st.t = (int)t;
    st.max_k2 = 0;
    st.ell = ell;
    st.e = e;
    st.max_kl = 0;
    if (!ip2_stage2_cyc_gen(y2, &ctx, &st)) return 0;
    ip2_init_small_ctx_(&ctx);
    return ip2_small_3ch_mr_cyc_gen(&ctx, h, hbits, target_cnt, fallback_cnt, req_kl, &st);
}

int lmmp_is_prime_2_grhmr_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1);
    u128 n = ((u128)hi << 64) | lo;
    if (n < LMMP_IP2_SWBOUND) return -1;

    u128 nm1 = n - 1;
    slong t;
    u128 d = ip2_factor_2adic_(nm1, &t);
    int ebits = ip2_bitlen_(d);

    ip2_small_ctx ctx;
    ctx.n = n;
    if (t <= 2) {
        int ell = 0, e = 0;
        u128 h = d;
        if (ip2_select_t12_odd(d, t, &ell, &e, &h)) {
            return ip2_grhmr_t12_cyc_odd(n, t, grh_table_idx(hi), ell, e, h);
        }
        if (!lmmp_ip2_mont_sprp2_(lo, hi, &ctx.ninv, &ctx.R2, NULL)) return 0;
        ctx.one = ip2_mont_to_mont1_(1, ctx.R2, n, ctx.ninv);
        ctx.m_1 = ip2_mont_to_mont2_(nm1, ctx.R2, n, ctx.ninv);
        ip2_init_small_ctx_(&ctx);
        int cnt = grh_prime_count(hi, 0);
        return lmmp_ip2_small_3ch_mr_(&ctx, d, ebits, t, cnt, NULL);
    }

    int cap_j = (t >= 4) ? 4 : 3;
    u128 y2 = 0;
    int k2 = 0;
    if (!lmmp_ip2_mont_sprp2_cyc_(&ctx, d, ebits, t, cap_j, &y2, &k2)) return 0;

    ip2_init_small_ctx_(&ctx);
    int cnt = grh_prime_count(hi, cap_j);
    ip2_cyc2_state st;
    st.max_k = 0;
    if (!ip2_cyc2_accept(&st, y2, k2, n, ctx.ninv)) return 0;
    return ip2_small_3ch_mr_cyc2(&ctx, d, ebits, t, cnt, cap_j, &st);
}
