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
#include "impl/trialdiv.h"
#include "numth/is_prime.h"

/*
    伪平方无条件确定性素性测试（蓝本：FLINT fmpz_is_prime_pseudosquare.c，
    Lukes-Patterson-Williams 1996 Theorem 2.7）：
      - 试除素数 2..7919（前 1000 个素数），B = prime_short_table[1000] = 7927
      - 74 项伪平方表 L_2 .. L_373（OEIS A002189，1,184 B）
      - 无条件覆盖上界 n <= 7927 * (L_373 - 1) ≈ 2^94.7612
*/

#define PS_MAX_HI 0x000000006c795149ULL
#define PS_MAX_LO 0x028d1788c18da2a0ULL
#define PS_B_VAL  7927ULL
#define PS_B_NORM 0xf7b8000000000000ULL /* 7927 << 51 */
#define PS_B_DINV 0x088edf28035bd055ULL /* lmmp_inv_1_(PS_B_NORM) */
#define PS_NUM_ENTRIES 74
#define PS_CUTOFF_PRIMES 1000

/* PS_B_NORM 是 7927<<51 的归一化形（最高位置 1，预逆除法的前提）；
   见证搜索截断下标须落在短素数表内。 */
LMMP_STATIC_ASSERT(PS_B_NORM == (PS_B_VAL << 51) && (PS_B_NORM >> (LIMB_BITS - 1)) == 1,
                   "PS_B_NORM must be the normalized 7927");
LMMP_STATIC_ASSERT(PS_CUTOFF_PRIMES < PRIME_SHORT_TABLE_SIZE, "psquare cutoff must index the short prime table");

/* 64 位伪平方表 {lo, hi}（共 74 项，L_2 .. L_373，OEIS A002189） */
static const ulong ps_table[PS_NUM_ENTRIES][2] = {
    { 0x0000000000000011ULL, 0x0000000000000000ULL }, /* L_2   */
    { 0x0000000000000049ULL, 0x0000000000000000ULL }, /* L_3   */
    { 0x00000000000000f1ULL, 0x0000000000000000ULL }, /* L_5   */
    { 0x00000000000003f1ULL, 0x0000000000000000ULL }, /* L_7   */
    { 0x0000000000000a51ULL, 0x0000000000000000ULL }, /* L_11  */
    { 0x0000000000001f99ULL, 0x0000000000000000ULL }, /* L_13  */
    { 0x0000000000004651ULL, 0x0000000000000000ULL }, /* L_17  */
    { 0x000000000000d279ULL, 0x0000000000000000ULL }, /* L_19  */
    { 0x00000000000155b9ULL, 0x0000000000000000ULL }, /* L_23  */
    { 0x000000000001c939ULL, 0x0000000000000000ULL }, /* L_29  */
    { 0x000000000007deb1ULL, 0x0000000000000000ULL }, /* L_31  */
    { 0x0000000000108799ULL, 0x0000000000000000ULL }, /* L_37  */
    { 0x000000000030edf1ULL, 0x0000000000000000ULL }, /* L_41  */
    { 0x00000000003a45b1ULL, 0x0000000000000000ULL }, /* L_43  */
    { 0x00000000008d4171ULL, 0x0000000000000000ULL }, /* L_47  */
    { 0x00000000014fb4a1ULL, 0x0000000000000000ULL }, /* L_53  */
    { 0x0000000002e3a719ULL, 0x0000000000000000ULL }, /* L_59  */
    { 0x0000000002e3a719ULL, 0x0000000000000000ULL }, /* L_61  */
    { 0x000000000a7203f9ULL, 0x0000000000000000ULL }, /* L_67  */
    { 0x00000000197eb151ULL, 0x0000000000000000ULL }, /* L_71  */
    { 0x00000000197eb151ULL, 0x0000000000000000ULL }, /* L_73  */
    { 0x0000000035915281ULL, 0x0000000000000000ULL }, /* L_79  */
    { 0x00000000a73936e9ULL, 0x0000000000000000ULL }, /* L_83  */
    { 0x00000000a73936e9ULL, 0x0000000000000000ULL }, /* L_89  */
    { 0x00000000a73936e9ULL, 0x0000000000000000ULL }, /* L_97  */
    { 0x00000002668a2291ULL, 0x0000000000000000ULL }, /* L_101 */
    { 0x000000057fa49ee1ULL, 0x0000000000000000ULL }, /* L_103 */
    { 0x00000013d3ca03a9ULL, 0x0000000000000000ULL }, /* L_107 */
    { 0x00000013d3ca03a9ULL, 0x0000000000000000ULL }, /* L_109 */
    { 0x0000002db24faf61ULL, 0x0000000000000000ULL }, /* L_113 */
    { 0x0000002db24faf61ULL, 0x0000000000000000ULL }, /* L_127 */
    { 0x0000029ca72c28b1ULL, 0x0000000000000000ULL }, /* L_131 */
    { 0x0000029ca72c28b1ULL, 0x0000000000000000ULL }, /* L_137 */
    { 0x0000029ca72c28b1ULL, 0x0000000000000000ULL }, /* L_139 */
    { 0x000017e002cbcc71ULL, 0x0000000000000000ULL }, /* L_149 */
    { 0x000017e002cbcc71ULL, 0x0000000000000000ULL }, /* L_151 */
    { 0x000066424050a651ULL, 0x0000000000000000ULL }, /* L_157 */
    { 0x000066424050a651ULL, 0x0000000000000000ULL }, /* L_163 */
    { 0x000066424050a651ULL, 0x0000000000000000ULL }, /* L_167 */
    { 0x0000a2bdd5fb5579ULL, 0x0000000000000000ULL }, /* L_173 */
    { 0x0000a2bdd5fb5579ULL, 0x0000000000000000ULL }, /* L_179 */
    { 0x00027927a3ae3219ULL, 0x0000000000000000ULL }, /* L_181 */
    { 0x00027927a3ae3219ULL, 0x0000000000000000ULL }, /* L_191 */
    { 0x000a24867370e9c9ULL, 0x0000000000000000ULL }, /* L_193 */
    { 0x0016ea483fcdcaf1ULL, 0x0000000000000000ULL }, /* L_197 */
    { 0x0016ea483fcdcaf1ULL, 0x0000000000000000ULL }, /* L_199 */
    { 0x00295bca7adcc891ULL, 0x0000000000000000ULL }, /* L_211 */
    { 0x00295bca7adcc891ULL, 0x0000000000000000ULL }, /* L_223 */
    { 0x02a5392dfc789491ULL, 0x0000000000000000ULL }, /* L_227 */
    { 0x02ba9b4389da2b99ULL, 0x0000000000000000ULL }, /* L_229 */
    { 0x09e3c00e9fa45911ULL, 0x0000000000000000ULL }, /* L_233 */
    { 0x189e0071c5a604d1ULL, 0x0000000000000000ULL }, /* L_239 */
    { 0x204d9b0d5d694449ULL, 0x0000000000000000ULL }, /* L_241 */
    { 0x589c0c47877cd311ULL, 0x0000000000000000ULL }, /* L_251 */
    { 0x6f49e8344619b9b1ULL, 0x0000000000000000ULL }, /* L_257 */
    { 0x8d86ee729092c749ULL, 0x0000000000000000ULL }, /* L_263 */
    { 0x8d86ee729092c749ULL, 0x0000000000000000ULL }, /* L_269 */
    { 0x8d86ee729092c749ULL, 0x0000000000000000ULL }, /* L_271 */
    { 0xc956f827e0524359ULL, 0x0000000000000003ULL }, /* L_277 */
    { 0x539315b3b1268d59ULL, 0x000000000000000bULL }, /* L_281 */
    { 0xec87d86ca60b50a1ULL, 0x000000000000001cULL }, /* L_283 */
    { 0xc6d3496f20db3d81ULL, 0x0000000000000032ULL }, /* L_293 */
    { 0xc6d3496f20db3d81ULL, 0x0000000000000032ULL }, /* L_307 */
    { 0x210967a12ba94be1ULL, 0x0000000000000074ULL }, /* L_311 */
    { 0x210967a12ba94be1ULL, 0x0000000000000074ULL }, /* L_313 */
    { 0x210967a12ba94be1ULL, 0x0000000000000074ULL }, /* L_317 */
    { 0xec11ddc09fd65c51ULL, 0x00000000000002e3ULL }, /* L_331 */
    { 0x641c14b397c27bf1ULL, 0x0000000000000753ULL }, /* L_337 */
    { 0x85fdf38d1fc9ce21ULL, 0x0000000000001511ULL }, /* L_347 */
    { 0x85fdf38d1fc9ce21ULL, 0x0000000000001511ULL }, /* L_349 */
    { 0xafcde84b3b685091ULL, 0x0000000000003e8bULL }, /* L_353 */
    { 0xafcde84b3b685091ULL, 0x0000000000003e8bULL }, /* L_359 */
    { 0x1394318d9bee0a99ULL, 0x000000000003060cULL }, /* L_367 */
    { 0x2d681a84541eaa61ULL, 0x00000000000380cdULL }, /* L_373 */
};

/* NB = floor((n - 1) / 7927) + 1（预逆除，免 u128 除法） */
static inline u128 ps_compute_nb(u128 nm1) {
    ulong hi = _u128high(nm1), lo = _u128low(nm1);
    ulong x2 = hi >> 13;
    ulong x1 = (hi << 51) | (lo >> 13);
    ulong x0 = lo << 51;
    ulong q1, r1, q0, r0;
    _udiv_qrnnd_preinv(q1, r1, x2, x1, PS_B_NORM, PS_B_DINV);
    _udiv_qrnnd_preinv(q0, r0, r1, x0, PS_B_NORM, PS_B_DINV);
    (void)r0;
    return (((u128)q1 << 64) | q0) + 1;
}

static inline int ps_find_index(u128 nb) {
    for (int i = 0; i < PS_NUM_ENTRIES; i++) {
        u128 f = ((u128)ps_table[i][1] << 64) | ps_table[i][0];
        if (f > nb) return i;
    }
    return PS_NUM_ENTRIES;
}

/* n == 1 (mod 8) 且 j = 0..i 后仍未出 -1 时，继续在 7919 内素数寻找 -1 见证 */
static int ps_find_m1_extra(
    const ip2_small_ctx* ctx, u128 d, int ebits, slong t, int start_j
) {
    const u128 n = ctx->n, ninv = ctx->ninv, R2 = ctx->R2;
    int m1 = 0;
    for (int j = start_j; j < PS_CUTOFF_PRIMES; j++) {
        ulong b = prime_short_table[j];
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

int lmmp_is_prime_2_psquare_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1);
    lmmp_debug_assert(prime_short_table[33] == 139 && prime_short_table[1000] == PS_B_VAL);

    if (hi > PS_MAX_HI || (hi == PS_MAX_HI && lo > PS_MAX_LO)) return -1;
    if (!ip2_trial_3_137_(lo, hi)) return 0;

    u128 n = ((u128)hi << 64) | lo;
    ip2_small_ctx ctx;
    ctx.n = n;
    int m1 = 0;
    int have_mont = 0;

    if (hi < LMMP_IP2_LL_SPRP2_HI_BOUND) {
        if (!lmmp_ip2_ll_sprp2_(lo, hi, &m1)) return 0;
    } else {
        if (!lmmp_ip2_mont_sprp2_(lo, hi, &ctx.ninv, &ctx.R2, &m1)) return 0;
        have_mont = 1;
    }
    if ((lo & 7) == 5 && !m1) return 0;

    /* Theorem 2.7 算法要求：排除一切 < 7927 的素因子，复用共享试除块表 */
    if (lmmp_trialdiv_2_range_(lo, hi, 33, 7919)) return 0;

    u128 nm1 = n - 1;
    u128 nb = ps_compute_nb(nm1);
    int idx = ps_find_index(nb);
    if (idx == PS_NUM_ENTRIES) return -1;
    int cnt = idx + 1;

    if (!have_mont) lmmp_ip2_mont_preinv_(&ctx.ninv, &ctx.R2, n);
    ctx.one = ip2_mont_to_mont1_(1, ctx.R2, n, ctx.ninv);
    ctx.m_1 = ip2_mont_to_mont2_(nm1, ctx.R2, n, ctx.ninv);
    ip2_init_small_ctx_(&ctx);

    slong t;
    u128 d = ip2_factor_2adic_(nm1, &t);
    int ebits = ip2_bitlen_(d);

    if (!lmmp_ip2_small_3ch_mr_(&ctx, d, ebits, t, cnt, &m1)) return 0;

    ulong mod8 = lo & 7;
    if (mod8 == 3 || mod8 == 7 || mod8 == 5) return 1;
    if (m1) return 1;
    return ps_find_m1_extra(&ctx, d, ebits, t, cnt);
}
