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
    加强版伪平方无条件确定性素性测试（无需 7919 试除，覆盖 [2^64, floor(10^(75/2))] ≈ 2^124.57）：
      设 n >= 2^64 为奇数，且对前 cnt 个素数（2..p_y，cnt in [35..75]，p_y in [149..379]）
      全部通过强 MR（因 n > p_y，所有 <= p_y 的因子已在强 MR 阶段被拒判），并满足：
        - n <= U_m（当 m <= 74 时 U_m = floor(L_{p_y}^(3/2))；当 m == 75 时由
          Sorenson (2010) L_379 > 10^25 取 U_75 = floor(10^(75/2)) < L_379^(3/2)）；
        - n == 5 (mod 8) 时 2^((n-1)/2) == -1 (mod n)；
        - n == 1 (mod 8) 时存在素数 b < n 过 SPRP(b) 且 b^((n-1)/2) == -1 (mod n)。
      则 n 无条件为素数，依据如下：
        1. 完全平方：n == 1 (mod 8) 由 -1 见证排除，其余模 8 余数非平方；
        2. 含平方因子 n = r^2*M（M > 1）：r <= W = 6.7e15 时由 Dorais-Klyve (2011) 基 2
           Wieferich 素数普查仅余 1093 与 3511，且两者均不过基 3（3^(r-1) != 1 mod r^2）；
           r > W 时 r^3 > 2^157.7 排除 r|M，而 r \nmid M 时由光滑分数鸽笼引理得
           n > W^2 * (C_m(floor(sqrt((W-1)/2))) + 1) > 2^136 > L_373^(3/2)；
        3. 无平方因子 n = p_1..p_t（t >= 2）：按 v_2(p_i - 1) == s（共 k_0 个，k_0 必奇）
           与 > s（记为集合 U）划分。U 中每个素因子 >= L_{p_y}，而 v_2 == s 中任意两不同素因子
           乘积满足 == 1 (mod 8) 且全部 <= p_y 奇素数二次剩余（含二次互反律），故 >= L_{p_y}：
             - |U| >= 2 => n > L_{p_y}^2；
             - |U| == 1, k_0 >= 3 => n > L_{p_y}^(5/2)；
             - |U| == 0, k_0 >= 3 => n > L_{p_y}^(3/2)；
             - |U| == 1, k_0 == 1（n = p_a*p_u）：p_a > p_u 得 n > L_{p_y}^2；p_a < p_u 时
               由光滑分数鸽笼引理得 n >= (C_m(floor(sqrt((L_{p_y}-1)/2))) + 1) * L_{p_y} > L_{p_y}^(3/2)。
*/

#define PS_NUM_ENTRIES 27

typedef struct {
    mp_limb_t lo;
    mp_limb_t hi;
    mp_qlimb_t cnt;
} ps_bound_entry;

/* 去重后的加强伪平方阈值表：{floor(L_{p_y}^(3/2)), cnt}，含 L_379 > 10^25 下界（432 B） */
static const ps_bound_entry ps_bound_table[PS_NUM_ENTRIES] = {
    { 0x4a890c1420880fe0ULL, 0x0000000000000007ULL, 35 }, /* L_149^(3/2) ~ 2^ 66.87 */
    { 0xa1290f57ffd8c10dULL, 0x0000000000000040ULL, 37 }, /* L_157^(3/2) ~ 2^ 70.01 */
    { 0xc18da2e997d647f0ULL, 0x0000000000000081ULL, 40 }, /* L_173^(3/2) ~ 2^ 71.02 */
    { 0xbcd4a1e19dd1a775ULL, 0x00000000000003e3ULL, 42 }, /* L_181^(3/2) ~ 2^ 73.96 */
    { 0x4d33325b460617b3ULL, 0x000000000000204dULL, 44 }, /* L_193^(3/2) ~ 2^ 77.01 */
    { 0xc49986386027f92dULL, 0x0000000000006db1ULL, 45 }, /* L_197^(3/2) ~ 2^ 78.78 */
    { 0xbd68aff04678743aULL, 0x00000000000109faULL, 47 }, /* L_211^(3/2) ~ 2^ 80.06 */
    { 0x87ac3a5da13ec612ULL, 0x000000000044d7bbULL, 49 }, /* L_227^(3/2) ~ 2^ 86.11 */
    { 0xde98b5a6bc4361bfULL, 0x00000000004820fbULL, 50 }, /* L_229^(3/2) ~ 2^ 86.17 */
    { 0xb6c8aa7ce4d098afULL, 0x0000000001f19ccfULL, 51 }, /* L_233^(3/2) ~ 2^ 88.96 */
    { 0x4d9f95093a90fbb3ULL, 0x0000000007a23d57ULL, 52 }, /* L_239^(3/2) ~ 2^ 90.93 */
    { 0x9f333787e7d27072ULL, 0x000000000b799035ULL, 53 }, /* L_241^(3/2) ~ 2^ 91.52 */
    { 0x8a6f438ab68ff2e8ULL, 0x000000003421af5cULL, 54 }, /* L_251^(3/2) ~ 2^ 93.70 */
    { 0x379535709501e35fULL, 0x0000000049606604ULL, 55 }, /* L_257^(3/2) ~ 2^ 94.20 */
    { 0x0f998eaef3dc029fULL, 0x00000000693add46ULL, 56 }, /* L_263^(3/2) ~ 2^ 94.72 */
    { 0xcce9ee1f95528363ULL, 0x000000075e3a325fULL, 59 }, /* L_277^(3/2) ~ 2^ 98.88 */
    { 0x351dc5afb9d972e6ULL, 0x000000261e769f44ULL, 60 }, /* L_281^(3/2) ~ 2^101.25 */
    { 0x95eacb27c2f266e9ULL, 0x0000009b8e4c5469ULL, 61 }, /* L_283^(3/2) ~ 2^103.28 */
    { 0x931450855d91a128ULL, 0x00000169d2b28c60ULL, 62 }, /* L_293^(3/2) ~ 2^104.50 */
    { 0xc79720e5316b100cULL, 0x000004e37194db1bULL, 64 }, /* L_311^(3/2) ~ 2^106.29 */
    { 0xec55506c9d511081ULL, 0x00004e9effed5ff9ULL, 67 }, /* L_331^(3/2) ~ 2^110.30 */
    { 0x94e1bc7d6cd8193dULL, 0x00013d3f4858527aULL, 68 }, /* L_337^(3/2) ~ 2^112.31 */
    { 0x7230ea764c55878aULL, 0x00060b47a81c38b8ULL, 69 }, /* L_347^(3/2) ~ 2^114.60 */
    { 0xcfb3fc9b49408cb8ULL, 0x001eea5b8271f3a0ULL, 71 }, /* L_353^(3/2) ~ 2^116.95 */
    { 0x77b7d0c792ccec52ULL, 0x0541f4f906f77878ULL, 73 }, /* L_367^(3/2) ~ 2^122.39 */
    { 0x19c88064772630fdULL, 0x068e831bd26c8452ULL, 74 }, /* L_373^(3/2) ~ 2^122.71 */
    { 0x8616cb9f6f263bb9ULL, 0x17ca5342cf4859dbULL, 75 }, /* L_379 > 10^25 => >= 2^124.57 */
};

static inline int ps_find_cnt(u128 n) {
    for (int i = 0; i < PS_NUM_ENTRIES; i++) {
        u128 bound = ((u128)ps_bound_table[i].hi << 64) | ps_bound_table[i].lo;
        if (n <= bound) return (int)ps_bound_table[i].cnt;
    }
    return 0;
}

/* n == 1 (mod 8) 且前 cnt 个素数均未出 -1 时，继续搜索 -1 见证 */
static int ps_find_m1_extra(
    const ip2_small_ctx* ctx, u128 d, int ebits, mp_slimb_t t, int start_j
) {
    const u128 n = ctx->n, ninv = ctx->ninv, R2 = ctx->R2;
    int m1 = 0;
    for (int j = start_j; j < LMMP_IP2_PS_CUTOFF_PRIMES; j++) {
        mp_limb_t b = prime_short_table[j];
        u128 v = ip2_mont_to_mont1_(b, R2, n, ninv);
        for (int bit = ebits - 2; bit >= 0; bit--) {
            v = mont2_sqr(v, n, ninv);
            if ((d >> bit) & 1) v = ip2_mul_plain_small_(v, b, ctx);
        }
        if (!ip2_mont_sprp_stage2_(v, t, ctx->one, ctx->m_1, n, ninv, &m1)) return 0;
        if (m1) return 1;
    }
    return -1;
}

int lmmp_ip2_psquare_ll_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1 && hi < LMMP_IP2_LL_6N_HI_BOUND);
    u128 n = ((u128)hi << 64) | lo;
    int cnt = ps_find_cnt(n);
    lmmp_debug_assert(cnt > 0 && cnt <= 54);
    return lmmp_ip2_ll_small_psquare_mr_(lo, hi, cnt);
}

int lmmp_ip2_psquare_from_sprp2_(u128 n, u128 ninv, u128 R2, int m1) {
    mp_limb_t lo = _u128low(n), hi = _u128high(n);
    lmmp_param_assert(hi >= LMMP_IP2_LL_6N_HI_BOUND && (lo & 1) == 1 && n <= LMMP_IP2_PS_MAX);

    if ((lo & 7) == 5 && !m1) return 0;

    int cnt = ps_find_cnt(n);
    lmmp_debug_assert(cnt > 0 && cnt <= 75);

    ip2_small_ctx ctx;
    ctx.n = n;
    ctx.ninv = ninv;
    ctx.R2 = R2;
    ctx.one = ip2_mont_to_mont1_(1, R2, n, ninv);
    ctx.m_1 = ip2_mont_to_mont2_(n - 1, R2, n, ninv);
    ip2_init_small_ctx_(&ctx);

    mp_slimb_t t;
    u128 d = ip2_factor_2adic_(n - 1, &t);
    int ebits = ip2_bitlen_(d);

    if (!lmmp_ip2_small_3ch_mr_(&ctx, d, ebits, t, cnt, &m1)) return 0;

    mp_limb_t mod8 = lo & 7;
    if (mod8 == 3 || mod8 == 7 || mod8 == 5) return 1;
    if (m1) return 1;
    return ps_find_m1_extra(&ctx, d, ebits, t, cnt);
}

bool lmmp_ip2_psquare_m1_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0 && (lo & 7) == 1);
    if (lmmp_perfsqr_2_(lo, hi)) return false;
    mp_limb_t n[2] = {lo, hi};

    /* n ≡ 1 (mod 8)，故 (2|n) = 1 且奇数 b 满足 (b|n) = (n|b)。
       由积性，首个符号不为 1 的奇数必为素数。符号为 0 时找到真因子，
       为 -1 时素数必须满足 Euler 判据，成功即补齐伪平方所需的见证。 */
    for (mp_limb_t b = 3; b < LIMB_MAX; b += 2) {
        int j = lmmp_jacobi_1_(n, 2, b);
        if (j == 1) continue;
        if (j == 0) return false;
        mp_limb_t base[2] = {b, 0}, e[2], y[2];
        lmmp_shr_(e, n, 2, 1);
        lmmp_powmod_2_(y, base, e, e[1] != 0 ? 2 : 1, n);
        return y[0] == lo - 1 && y[1] == hi;
    }
    /* 2 limb 奇合数必有小于 LIMB_MAX 的奇素因子。 */
    return true;
}
