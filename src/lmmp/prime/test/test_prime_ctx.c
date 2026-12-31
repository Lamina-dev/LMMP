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

#include "cases.h"
#include "impl/prime_table.h"
#include "impl/rand_state.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/mprand.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "prime/prime_ctx_n.h"
#include "prime_ref.h"


/* 使用库内 powmod_ 独立验证 SPRP 定义 */
static bool ref_sprp_via_powmod(mp_srcptr np, mp_size_t nn, mp_srcptr bp, mp_size_t bn) {
    mp_limb_t nm1[32], d[32], x[32], m1[32], one[32];
    lmmp_copy(nm1, np, nn);
    lmmp_dec(nm1);
    lmmp_copy(m1, nm1, nn);

    mp_bitcnt_t t = 0;
    mp_size_t z = 0;
    while (nm1[z] == 0) z++;
    t = (mp_bitcnt_t)z * LIMB_BITS + lmmp_tailing_zeros_(nm1[z]);
    mp_size_t dn = nn - z;
    while (dn > 0 && nm1[z + dn - 1] == 0) dn--;
    lmmp_shr_(d, nm1 + z, dn, t % LIMB_BITS);
    while (dn > 0 && d[dn - 1] == 0) dn--;

    lmmp_zero(one, nn);
    one[0] = 1;

    mp_limb_t bpad[32];
    lmmp_copy(bpad, bp, bn);
    if (bn < nn) lmmp_zero(bpad + bn, nn - bn);

    lmmp_powmod_(x, bpad, d, dn, np, nn);
    if (lmmp_cmp_(x, one, nn) == 0 || lmmp_cmp_(x, m1, nn) == 0) return true;
    for (mp_bitcnt_t j = 1; j < t; j++) {
        mp_limb_t sq[64];
        lmmp_sqr_(sq, x, nn);
        lmmp_div_(NULL, x, sq, 2 * nn, np, nn);
        if (lmmp_cmp_(x, m1, nn) == 0) return true;
    }
    return false;
}

TEST_CASE("prime/ctx", bound_lifecycle_and_clear_cache) {
    mp_limb_t p[512];
    mp_size_t pn = mersenne_limbs(p, 521);

    lmmp_prime_n_ctx_t* ctx_a = lmmp_prime_n_ctx_init_(p, pn, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_t* ctx_b = lmmp_prime_n_ctx_init_(p, pn, LMMP_PRIME_CTX_KEEP_PROOF);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx_a) == LMMP_PRIME_UNKNOWN);

    /* 概率性通过后尝试大整数证明（当前未完成返回 UNKNOWN），必须保留 PROBABLE */
    TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prove_prime_n_(p, pn, ctx_a) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx_a, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx_a, 4) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_bfw_lucas_(ctx_a) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_v2_nm1_(ctx_a) == 1);
    mp_limb_t verified_before = lmmp_prime_n_ctx_sieved_verified_(ctx_a);
    TEST_CHECK(verified_before > 0);

    /* 释放缓存后已验证结论与事实保持不变，且不影响另一上下文 */
    lmmp_prime_n_ctx_clear_cache_(ctx_a);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx_a, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_bfw_lucas_(ctx_a) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_verified_(ctx_a) == verified_before);
    TEST_CHECK(lmmp_prime_n_ctx_v2_nm1_(ctx_a) == 1);

    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx_b) == LMMP_PRIME_UNKNOWN);
    lmmp_prime_n_ctx_set_lucas_mode_(ctx_b, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_n_(p, pn, ctx_b) == true);
    TEST_CHECK(lmmp_prime_n_ctx_query_bfw_lucas_(ctx_b) == LMMP_PRIME_TRUTH_YES);

    lmmp_prime_n_ctx_free_(ctx_a);
    /* 释放 ctx_a 后，ctx_b 仍可继续工作 */
    TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx_b) == LMMP_PRIME_PROBABLE);
    lmmp_prime_n_ctx_free_(ctx_b);
    lmmp_prime_n_ctx_free_(NULL);
}

TEST_CASE("prime/ctx", unbound_scheme_b_same_address) {
    lmmp_prime_1_ctx_t* single = lmmp_prime_1_ctx_init_(LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_1_ctx_set_sieved_proven_(single, 5);

    /* 两个输入均满足不含 5 以内素因子的前提。 */
    mp_limb_t buf[1] = {47};
    TEST_CHECK(lmmp_is_prime_ulong_ctx_(buf[0], single));
    TEST_CHECK(lmmp_prime_1_ctx_result_(single) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_1_ctx_min_factor_bound_(single) >= 5);

    buf[0] = 77;
    TEST_CHECK(!lmmp_is_prime_ulong_ctx_(buf[0], single));
    TEST_CHECK(lmmp_prime_1_ctx_result_(single) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_1_ctx_sieved_premise_(single) == 5);

    lmmp_prime_1_ctx_free_(single);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(NULL, 0, 0);
    lmmp_prime_n_ctx_set_sieved_proven_(ctx, 5);
    /* 多 limb 同址同长，先放 M521，再放 11*M521。 */
    mp_limb_t big[512];
    mp_size_t bn = mersenne_limbs(big, 521);
    TEST_CHECK(lmmp_prob_prime_n_(big, bn, ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_verified_(ctx) == 0);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx) > 5);

    mp_limb_t cy = lmmp_mul_1_(big, big, bn, 11);
    if (cy) big[bn++] = cy;
    TEST_CHECK(lmmp_prob_prime_n_(big, bn, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_verified_(ctx) == 0);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_premise_(ctx) == 5);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx) == 5);

    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", single_predicate_order_invariance) {
    /* 反例 n = 314821 = 13 * 61 * 397：2, 7 通过普通 MR，14 拒绝 */
    mp_limb_t n[1] = {314821ull};

    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 2, NULL) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 7, NULL) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 14, NULL) == false);

    lmmp_prime_1_ctx_t* ctx1 = lmmp_prime_1_ctx_init_bind_(n[0], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 2, ctx1) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 7, ctx1) == true);
    lmmp_prime_1_ctx_clear_cache_(ctx1);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 14, ctx1) == false);
    TEST_CHECK(lmmp_prime_1_ctx_result_(ctx1) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(ctx1, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(ctx1, 7) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(ctx1, 14) == LMMP_PRIME_TRUTH_NO);
    lmmp_prime_1_ctx_free_(ctx1);

    /* 颠倒顺序先测 14，再测 2 和 7 仍必须返回各自真值 */
    lmmp_prime_1_ctx_t* ctx2 = lmmp_prime_1_ctx_init_bind_(n[0], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 14, ctx2) == false);
    TEST_CHECK(lmmp_prime_1_ctx_result_(ctx2) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 2, ctx2) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 7, ctx2) == true);
    lmmp_prime_1_ctx_free_(ctx2);

    /* n = 2^131 - 1（263 整除且为基底 2 强伪素数，基底 3 拒绝） */
    mp_limb_t m131[3];
    mp_size_t mn = mersenne_limbs(m131, 131);
    lmmp_prime_n_ctx_t* ctx3 = lmmp_prime_n_ctx_init_(m131, mn, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_prob_prime_n_(m131, mn, ctx3) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx3, 2) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(m131, mn, 2, ctx3) == true);
    TEST_CHECK(lmmp_sprp_test_n_1_(m131, mn, 3, ctx3) == false);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx3, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx3, 3) == LMMP_PRIME_TRUTH_NO);
    lmmp_prime_n_ctx_free_(ctx3);
}

TEST_CASE("prime/ctx", lucas_standard_vs_bfw_and_grh) {
    /* 先前候选均给出正号，在尝试 17 前检查完全平方。 */
    const mp_limb_t square = 289;
    lmmp_prime_1_ctx_t* sq = lmmp_prime_1_ctx_init_bind_(square, 0);
    TEST_CHECK(!lmmp_strong_lucas_test_ulong_(square, NULL));
    TEST_CHECK(!lmmp_strong_lucas_test_ulong_(square, sq));
    TEST_CHECK(lmmp_prime_1_ctx_query_square_(sq) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_1_ctx_query_bfw_lucas_(sq) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(lmmp_prime_1_ctx_result_(sq) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_1_ctx_free_(sq);

    /* 1-limb 小素数（含 n == |D| 情形：5, 7, 11, 13, 17, 19） */
    const mp_limb_t small_p[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 47};
    for (size_t i = 0; i < ARRAY_SIZE(small_p); ++i) {
        mp_limb_t v = small_p[i];
        lmmp_prime_1_ctx_t* ctx = lmmp_prime_1_ctx_init_bind_(v, LMMP_PRIME_CTX_DEFAULT);
        TEST_CHECK(lmmp_strong_lucas_test_ulong_(v, NULL) == true);
        TEST_CHECK(lmmp_strong_lucas_test_ulong_(v, ctx) == true);
        lmmp_prime_1_ctx_set_lucas_mode_(ctx, LMMP_PRIME_LUCAS_BFW);
        TEST_CHECK(lmmp_strong_lucas_test_ulong_(v, ctx) == true);
        TEST_CHECK(lmmp_prime_1_ctx_query_strong_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
        TEST_CHECK(lmmp_prime_1_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
        lmmp_prime_1_ctx_free_(ctx);
    }

    /* 5459 = 53 * 103：通过标准强 Lucas-Selfridge，拒绝 BFW */
    mp_limb_t sl_psp = 5459ull;
    lmmp_prime_1_ctx_t* ctx_sl = lmmp_prime_1_ctx_init_bind_(sl_psp, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, NULL) == true);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, ctx_sl) == true);
    TEST_CHECK(lmmp_prime_1_ctx_result_(ctx_sl) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_1_ctx_query_bfw_lucas_(ctx_sl) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_1_ctx_set_lucas_mode_(ctx_sl, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, ctx_sl) == false);
    TEST_CHECK(lmmp_prime_1_ctx_query_strong_lucas_(ctx_sl) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_1_ctx_query_bfw_lucas_(ctx_sl) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(lmmp_prime_1_ctx_result_(ctx_sl) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_1_ctx_set_lucas_mode_(ctx_sl, LMMP_PRIME_LUCAS_STANDARD);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, ctx_sl));
    TEST_CHECK(lmmp_prime_1_ctx_result_(ctx_sl) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_1_ctx_free_(ctx_sl);

    /* 2-limb 强 Lucas 单项与 GRH-MR 判素 */
    mp_limb_t p_uncond[2] = {0x000000000000000dull, 0x0000000000000001ull}; /* 2^64 + 13 */
    lmmp_prime_2_ctx_t* ctx_u = lmmp_prime_2_ctx_init_bind_(p_uncond[0], p_uncond[1], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_strong_lucas_test_2_(p_uncond[0], p_uncond[1], ctx_u) == true);
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx_u) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prob_prime_2_(p_uncond[0], p_uncond[1], ctx_u) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx_u) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_is_prime_2_(p_uncond[0], p_uncond[1], ctx_u));
    lmmp_prime_2_ctx_free_(ctx_u);

    /* 2^128 - 159（> PS_MAX，且 n-1 试除不低于 PS_MAX，必须落入 GRH-MR） */
    mp_limb_t p_grh[2] = {0xffffffffffffff61ull, 0xffffffffffffffffull};
    lmmp_prime_2_ctx_t* ctx_g = lmmp_prime_2_ctx_init_bind_(p_grh[0], p_grh[1], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_is_prime_2_(p_grh[0], p_grh[1], ctx_g));
    lmmp_prime_2_ctx_free_(ctx_g);
}

TEST_CASE("prime/ctx", trialdiv_block_ranges) {
    // p*B^(n-1) 只有一个奇素因子，分别覆盖三种块积范围及末块。
    const mp_qlimb_t primes[] = {3, 46327, 55127, 65521};
    const mp_size_t lengths[] = {1, 2, 3, 7, 8, 19, 64, 129, 385, 514, 1027};
    mp_limb_t a[1027] = {0};
    for (size_t i = 0; i < sizeof(lengths) / sizeof(lengths[0]); ++i) {
        mp_size_t n = lengths[i];
        a[n - 1] = 1;
        TEST_CHECK(!lmmp_trialdiv_range_(a, n, 1, 65535));
        for (size_t j = 0; j < sizeof(primes) / sizeof(primes[0]); ++j) {
            mp_qlimb_t p = primes[j];
            mp_qlimb_t pi = lmmp_prime_cnt16_(p);
            a[n - 1] = p;
            TEST_CHECK(lmmp_trialdiv_range_(a, n, pi - 1, 65535));
            TEST_CHECK(!lmmp_trialdiv_range_(a, n, pi, 65535));
        }
        a[n - 1] = 0;
    }
}

TEST_CASE("prime/ctx", sprp_and_trialdiv_range_crosscheck) {
    /* 1.5/2-limb 与多 limb 多基底 SPRP 与 lmmp_powmod_ 独立对拍 */
    mp_limb_t n2[2] = {0xffffffffffffff61ull, 0xffffffffffffffffull};
    mp_limb_t b2[2] = {0x123456789abcdef1ull, 0x0fedcba987654321ull};
    lmmp_prime_2_ctx_t* ctx2 = lmmp_prime_2_ctx_init_bind_(n2[0], n2[1], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_2_1_(n2[0], n2[1], 3, ctx2) == ref_sprp_via_powmod(n2, 2, (mp_limb_t[]){3}, 1));
    TEST_CHECK(lmmp_sprp_test_2_(n2[0], n2[1], b2[0], b2[1], ctx2) == ref_sprp_via_powmod(n2, 2, b2, 2));
    lmmp_prime_2_ctx_free_(ctx2);

    mp_limb_t n3[3] = {0x9876543210fedcb1ull, 0x1122334455667788ull, 0x8000000000000001ull};
    mp_limb_t b3[3] = {0x123456789abcdef1ull, 0x0000000000000005ull, 0x0000000000000001ull};
    lmmp_prime_n_ctx_t* ctx3 = lmmp_prime_n_ctx_init_(n3, 3, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_n_1_(n3, 3, 5, ctx3) == ref_sprp_via_powmod(n3, 3, (mp_limb_t[]){5}, 1));
    TEST_CHECK(lmmp_sprp_test_n_(n3, 3, b3, 3, ctx3) == ref_sprp_via_powmod(n3, 3, b3, 3));
    lmmp_prime_n_ctx_free_(ctx3);

    /* trialdiv_range_：含 1009 因子时从 1009 前开始能抓到，跳过 1009 后不命中 */
    mp_limb_t prod[4], m131[3], f1009[1] = {1009};
    mp_size_t mn = mersenne_limbs(m131, 131);
    lmmp_mul_(prod, m131, mn, f1009, 1);
    mp_size_t pn = limbs_norm(prod, mn + 1);
    mp_qlimb_t pi_1009 = lmmp_prime_cnt16_(1008);
    mp_qlimb_t pi_after_1009 = lmmp_prime_cnt16_(1009);
    TEST_CHECK(lmmp_trialdiv_range_(prod, pn, pi_1009, 2000) == true);
    TEST_CHECK(lmmp_trialdiv_range_(prod, pn, pi_after_1009, 2000) == false);

    /* hint 与 proven 区分 */
    lmmp_prime_n_ctx_t* ctx_h = lmmp_prime_n_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_set_sieved_hint_(ctx_h, 1000);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_premise_(ctx_h) == 0);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx_h) == 0);
    lmmp_prime_n_ctx_set_sieved_proven_(ctx_h, 500);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_premise_(ctx_h) == 500);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx_h) == 500);
    lmmp_prime_n_ctx_free_(ctx_h);

    /* 非绑定 ctx 调 lmmp_prove_prime_n_ 返回 UNKNOWN 后保留本次试除与基底 2 事实 */
    lmmp_prime_n_ctx_t* ctx_ub = lmmp_prime_n_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    mp_limb_t m521[16];
    mp_size_t m521_n = mersenne_limbs(m521, 521);
    TEST_CHECK(lmmp_prove_prime_n_(m521, m521_n, ctx_ub) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_verified_(ctx_ub) > 0);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx_ub, 2) == LMMP_PRIME_TRUTH_YES);

    lmmp_prime_n_ctx_free_(ctx_ub);
    lmmp_prime_2_ctx_t* pair = lmmp_prime_2_ctx_init_(0);
    /* Proth/Riesel 绑定与非绑定 ctx（含 sh == 0 的 3*2^64-1） */
    mp_limb_t r_val[2] = {LIMB_MAX, 2ULL}; /* 3*2^64 - 1 */
    TEST_CHECK(lmmp_is_riesel_prime_2_ctx_(3, 64, pair) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_2_ctx_result_(pair) == LMMP_PRIME_PROVEN);
    lmmp_prime_2_ctx_free_(pair);

    lmmp_prime_2_ctx_t* ctx_rb = lmmp_prime_2_ctx_init_bind_(r_val[0], r_val[1], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_is_riesel_prime_2_ctx_(3, 64, ctx_rb) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_2_ctx_result_(ctx_rb) == LMMP_PRIME_PROVEN);
    lmmp_prime_2_ctx_free_(ctx_rb);

    mp_limb_t p_val[16];
    mp_size_t p_val_n = k2t_limbs(p_val, 521, 233, 1);
    lmmp_prime_n_ctx_t* ctx_pb = lmmp_prime_n_ctx_init_(p_val, p_val_n, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_is_proth_prime_n_ctx_(233, 521, ctx_pb) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx_pb) == LMMP_PRIME_PROVEN);
    lmmp_prime_n_ctx_free_(ctx_pb);
}

TEST_CASE("prime/ctx", partial_trialdiv_evidence) {
    /* 263 整除 M131。跳过 263 后的试除不能证明 263 不整除。 */
    mp_limb_t m[3];
    mersenne_limbs(m, 131);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(m, 3, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_set_sieved_hint_(ctx, 262);
    TEST_CHECK(lmmp_prove_prime_n_(m, 3, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 2) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_n_ctx_reset_(ctx);
    lmmp_prime_n_ctx_set_sieved_hint_(ctx, 263);
    TEST_CHECK(lmmp_prove_prime_n_(m, 3, ctx) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 2) == LMMP_PRIME_TRUTH_YES);
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_verified_(ctx) == 0);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx) == 0);
    lmmp_prime_n_ctx_reset_(ctx);
    lmmp_prime_n_ctx_set_sieved_proven_(ctx, 262);
    lmmp_prime_n_ctx_set_effort_(ctx, LMMP_PRIME_EFFORT_FAST);
    TEST_CHECK(lmmp_prob_prime_n_(m, 3, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_sieved_verified_(ctx) == 0);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx) == 262);
    lmmp_prime_n_ctx_free_(ctx);

    /* 3*(2^64+13) 的 3 被提示跳过。 */
    lmmp_prime_2_ctx_t* pair = lmmp_prime_2_ctx_init_(LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_2_ctx_set_sieved_hint_(pair, 3);
    TEST_CHECK(lmmp_prob_prime_2_(39, 3, pair) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_2_ctx_sieved_verified_(pair) == 0);
    TEST_CHECK(lmmp_prime_2_ctx_min_factor_bound_(pair) == 0);
    lmmp_prime_2_ctx_free_(pair);

    /* 提示上界 6 跳过 3 和 5，事后补充前提 5 恰好覆盖缺口。 */
    mp_limb_t p[2] = {13, 1};
    pair = lmmp_prime_2_ctx_init_bind_(p[0], p[1], LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_2_ctx_set_sieved_hint_(pair, 6);
    lmmp_prime_2_ctx_set_sieved_proven_(pair, 3);
    TEST_CHECK(lmmp_prob_prime_2_(p[0], p[1], pair) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_2_ctx_min_factor_bound_(pair) == 3);
    lmmp_prime_2_ctx_clear_cache_(pair);
    lmmp_prime_2_ctx_set_sieved_proven_(pair, 5);
    TEST_CHECK(lmmp_prime_2_ctx_min_factor_bound_(pair) == 137);
    TEST_CHECK(lmmp_prime_2_ctx_sieved_verified_(pair) == 0);
    TEST_CHECK(lmmp_prime_2_ctx_sieved_premise_(pair) == 5);
    lmmp_prime_2_ctx_reset_(pair);
    TEST_CHECK(lmmp_prime_2_ctx_min_factor_bound_(pair) == 5);
    lmmp_prime_2_ctx_free_(pair);
}

/**
 * @brief 固定种子后检查绑定同一个 M521 时追加的随机轮。该组样本均无需重新抽取基底。
 */
TEST_CASE("prime/ctx", random_round_reuse) {
    mp_limb_t p[9], buf[9];
    mp_size_t pn = mersenne_limbs(p, 521);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(p, pn, LMMP_PRIME_CTX_DEFAULT);
    for (int reverse = 0; reverse <= 1; ++reverse) {
        /* 两种顺序最终都需要 4 轮短基底与 6 轮全域基底。 */
        lmmp_global_rng_init_(19, 1);
        if (reverse) (void)lmmp_random_(buf, pn);
        for (int j = 0; j < 4; ++j) (void)lmmp_randlimb_();
        for (int j = reverse; j < 6; ++j) (void)lmmp_random_(buf, pn);
        mp_limb_t next = lmmp_randlimb_();

        lmmp_global_rng_init_(19, 1);
        lmmp_prime_n_ctx_reset_(ctx);
        for (int j = 0; j < 2; ++j) {
            bool general = (j == reverse);
            lmmp_prime_n_ctx_set_effort_(ctx, general ? LMMP_PRIME_EFFORT_THOROUGH : LMMP_PRIME_EFFORT_FAST);
            lmmp_prime_n_ctx_set_source_(ctx, general ? LMMP_PRIME_SOURCE_GENERAL : LMMP_PRIME_SOURCE_UNTRUSTED);
            TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx) == LMMP_PRIME_PROBABLE);
        }
        lmmp_prime_n_ctx_clear_cache_(ctx);
        lmmp_prime_n_ctx_set_effort_(ctx, LMMP_PRIME_EFFORT_THOROUGH);
        lmmp_prime_n_ctx_set_source_(ctx, LMMP_PRIME_SOURCE_UNTRUSTED);
        TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx) == LMMP_PRIME_PROBABLE);
        TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx) == LMMP_PRIME_PROBABLE);
        lmmp_prime_n_ctx_set_source_(ctx, LMMP_PRIME_SOURCE_GENERAL);
        TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx) == LMMP_PRIME_PROBABLE);
        TEST_CHECK(lmmp_randlimb_() == next);
    }
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", lucas_parameter_isolation) {
    /* 2^64+37 模 5 余 3，概率入口用 A*，单项入口用 A。 */
    mp_limb_t n[2] = {37, 1};
    lmmp_prime_2_ctx_t* ctx = lmmp_prime_2_ctx_init_bind_(n[0], n[1], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_prob_prime_2_(n[0], n[1], ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_2_ctx_query_strong_lucas_(ctx) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_2_ctx_clear_cache_(ctx);
    lmmp_prime_2_ctx_set_lucas_mode_(ctx, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_2_(n[0], n[1], ctx));
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_2_ctx_query_strong_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
    lmmp_prime_2_ctx_reset_(ctx);
    TEST_CHECK(lmmp_strong_lucas_test_2_(n[0], n[1], ctx));
    TEST_CHECK(lmmp_prob_prime_2_(n[0], n[1], ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
    lmmp_prime_2_ctx_free_(ctx);

    /* F6 通过基底 2，再由 A* 判合，方法 A 两个单项的真值均仍未知。 */
    mp_limb_t f6[2] = {1, 1};
    ctx = lmmp_prime_2_ctx_init_bind_(f6[0], f6[1], LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_prob_prime_2_(1, 1, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_2_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_2_ctx_query_sprp_1_(ctx, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_2_ctx_query_strong_lucas_(ctx) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(!lmmp_strong_lucas_test_2_(1, 1, ctx));
    TEST_CHECK(lmmp_prime_2_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_NO);
    lmmp_prime_2_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", unbound_cross_width_and_reset) {
    mp_limb_t p[9];
    mp_size_t pn = mersenne_limbs(p, 521);
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_n_ctx_set_lucas_mode_(ctx, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 4) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_v2_nm1_(ctx) == 1);

    /* 通用入口处理双 limb 偶数，多 limb 非绑定入口在偶数短路前清空旧事实。 */
    mp_limb_t even[2] = {0, 1};
    TEST_CHECK(lmmp_prove_prime_(even, 2) == LMMP_PRIME_COMPOSITE);
    mp_limb_t even_n[3] = {0, 0, 1};
    TEST_CHECK(lmmp_prove_prime_n_(even_n, 3, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 4) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_v2_nm1_(ctx) == -1);
    TEST_CHECK(lmmp_prime_n_ctx_min_factor_bound_(ctx) == 0);

    lmmp_prime_1_ctx_t* single = lmmp_prime_1_ctx_init_(0);
    lmmp_prime_1_ctx_set_lucas_mode_(single, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(!lmmp_strong_lucas_test_ulong_(5459, single));
    TEST_CHECK(lmmp_prime_1_ctx_query_strong_lucas_(single) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_1_ctx_result_(single) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_sprp_test_ulong_(5, 2, single));
    TEST_CHECK(lmmp_prime_1_ctx_result_(single) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(single, 4) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_1_ctx_v2_nm1_(single) == 2);
    lmmp_prime_1_ctx_free_(single);
    TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx) == LMMP_PRIME_PROBABLE);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", width_contracts) {
    mp_limb_t small = 97, pair[2] = {13, 1}, big[3] = {1, 0, 1};
    TEST_CHECK(lmmp_prob_prime_(&small, 1) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prove_prime_(&small, 1) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prob_prime_(pair, 2) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prove_prime_(pair, 2) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prob_prime_(big, 3) == lmmp_prob_prime_n_(big, 3, NULL));
    TEST_CHECK(lmmp_prove_prime_(big, 3) == lmmp_prove_prime_n_(big, 3, NULL));

    lmmp_prime_1_ctx_t* one = lmmp_prime_1_ctx_init_bind_(small, 0);
    lmmp_prime_2_ctx_t* two = lmmp_prime_2_ctx_init_bind_(pair[0], pair[1], 0);
    small = pair[0] = 0;
    for (mp_limb_t a = 3; a <= 35; ++a) {
        TEST_CHECK(lmmp_sprp_test_ulong_(97, a, one));
        TEST_CHECK(lmmp_sprp_test_2_1_(13, 1, a, two));
    }
    lmmp_prime_1_ctx_clear_cache_(one);
    lmmp_prime_2_ctx_clear_cache_(two);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(one, 34) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_2_ctx_query_sprp_1_(two, 34) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(one, 35) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_2_ctx_query_sprp_1_(two, 35) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_1_ctx_reset_(one);
    lmmp_prime_2_ctx_reset_(two);
    TEST_CHECK(lmmp_prime_1_ctx_query_sprp_1_(one, 34) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_2_ctx_query_sprp_1_(two, 34) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_1_ctx_free_(one);
    lmmp_prime_2_ctx_free_(two);

    two = lmmp_prime_2_ctx_init_bind_(LIMB_MAX, LIMB_MAX, 0);
    TEST_CHECK(lmmp_is_riesel_prime_2_ctx_(1, 128, two) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_2_ctx_free_(two);
    two = lmmp_prime_2_ctx_init_bind_(1, 1, 0);
    TEST_CHECK(lmmp_is_proth_prime_2_ctx_(1, 64, two) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_2_ctx_free_(two);
    lmmp_prime_n_ctx_t* many = lmmp_prime_n_ctx_init_(big, 3, 0);
    TEST_CHECK(lmmp_is_proth_prime_n_ctx_(1, 128, many) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_n_ctx_free_(many);
    mp_limb_t m129[3] = {LIMB_MAX, LIMB_MAX, 1};
    many = lmmp_prime_n_ctx_init_(m129, 3, 0);
    TEST_CHECK(lmmp_is_riesel_prime_n_ctx_(1, 129, many) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_n_ctx_free_(many);
}

TEST_CASE("prime/ctx", reuse_grhmr_proof) {
    /* M127 与 81*2^121+1 在双 limb 入口使用 GRH-MR，专用入口复用结论。 */
    const mp_limb_t n[][2] = {{LIMB_MAX, LIMB_MAX >> 1}, {1, 81ULL << 57}};
    for (size_t i = 0; i < ARRAY_SIZE(n); ++i) {
        lmmp_prime_2_ctx_t* ctx = lmmp_prime_2_ctx_init_bind_(n[i][0], n[i][1], LMMP_PRIME_CTX_DEFAULT);
        TEST_CHECK(lmmp_is_prime_2_(n[i][0], n[i][1], ctx));
        lmmp_prime_2_ctx_clear_cache_(ctx);
        TEST_CHECK(lmmp_prime_2_ctx_result_(ctx) == LMMP_PRIME_PROVEN);
        int r = i == 0 ? lmmp_is_riesel_prime_2_ctx_(1, 127, ctx) : lmmp_is_proth_prime_2_ctx_(81, 121, ctx);
        TEST_CHECK(r == LMMP_PRIME_PROVEN);
        TEST_CHECK(lmmp_is_prime_2_(n[i][0], n[i][1], ctx));
        lmmp_prime_2_ctx_free_(ctx);
    }
}

TEST_CASE("prime/ctx", partial_facts_and_capacity) {
    const mp_limb_t n[] = {0xfffffffffffffd69ULL, LIMB_MAX, LIMB_MAX}; /* 2^192-663 */
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, 3, 0);
    TEST_CHECK(!lmmp_prime_n_ctx_has_external_facts_(ctx));
    TEST_CHECK(lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 5, -1));
    TEST_CHECK(lmmp_prime_n_ctx_assume_coprime_1_(ctx, 5));
    TEST_CHECK(lmmp_prime_n_ctx_has_external_facts_(ctx));
    TEST_CHECK(lmmp_prime_n_ctx_query_square_(ctx) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 5) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(ctx->current.sprp1_cnt == 1 && ctx->cache.arena == NULL);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 5, ctx));
    TEST_CHECK(ctx->current.sprp1[0].level == 3);
    TEST_CHECK(ctx->current.sprp1[0].aux == (PRIME_UNIT | PRIME_J_NEG));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(lmmp_prime_n_ctx_has_external_facts_(ctx));
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 25) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(ctx->current.sprp1_cnt == 1 && ctx->cache.arena == NULL);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 25, ctx));
    TEST_CHECK(ctx->current.sprp1_cnt == 2 && ctx->cache.arena == NULL);
    TEST_CHECK(ctx->current.sprp1[1].aux & PRIME_REPLACEABLE);
    TEST_CHECK(lmmp_prime_n_ctx_assume_coprime_1_(ctx, 25));
    TEST_CHECK(!(ctx->current.sprp1[1].aux & PRIME_REPLACEABLE));
    lmmp_prime_n_ctx_reset_(ctx);
    TEST_CHECK(!lmmp_prime_n_ctx_has_external_facts_(ctx));
    TEST_CHECK(!ctx->current.sprp1_cnt);
    /* 2 的幂均可从专用项直接推得。满表时先让出最大纯推导基底。 */
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 2, ctx));
    for (int i = 33; i >= 2; --i)
        TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, (mp_limb_t)1 << i, ctx));
    TEST_CHECK(ctx->current.sprp1_cnt == 32);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 3, ctx));
    TEST_CHECK(ctx->current.sprp1[0].base == 3 && ctx->current.sprp1_cnt == 32);
    for (int i = 1; i < 32; ++i)
        TEST_CHECK(ctx->current.sprp1[ctx->current.order[i-1]].base <
                   ctx->current.sprp1[ctx->current.order[i]].base);
    for (int i = 2; i <= 32; ++i)
        TEST_CHECK(lmmp_prime_n_ctx_assume_coprime_1_(ctx, (mp_limb_t)1 << i));
    TEST_CHECK(!lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 5, -1));
    TEST_CHECK(ctx->current.sprp1_cnt == 32 && ctx->current.mr_total == 0);
    lmmp_prime_n_ctx_free_(ctx);

    const mp_limb_t m[] = {LIMB_MAX, LIMB_MAX, LIMB_MAX}; /* 3 整除 2^192-1 */
    ctx = lmmp_prime_n_ctx_init_(m, 3, 0);
    TEST_CHECK(lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 3, 0));
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(!lmmp_sprp_test_n_1_(m, 3, 3, ctx));
    TEST_CHECK(ctx->cache.arena == NULL);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", roots_windows_and_groups) {
    const mp_limb_t n[] = {0xfffffffffffffd69ULL, LIMB_MAX, LIMB_MAX};
    const mp_limb_t b[] = {3, 1};
    const mp_limb_t bases[] = {11, 5, 31, 7, 13, 17, 37, 41};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, 3, 0);
    prime_ctx_cachen_t* cn = &ctx->cache;
    for (unsigned i = 0; i < ARRAY_SIZE(bases); ++i) {
        TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, bases[i], ctx));
        TEST_CHECK(cn->roots == (i < 2 ? i + 1 : 3));
        if (i == 1) TEST_CHECK(cn->phase == 7);
        TEST_CHECK(cn->cap_limbs == lmmp_mont_need_(3, 1) + 24);
        if (!i) TEST_CHECK(!cn->pp);
        mp_ptr c = cn->root_c, g = cn->root_g;
        TEST_CHECK(lmmp_sprp_test_n_(n, 3, b, 2, ctx) == lmmp_sprp_test_n_(n, 3, b, 2, NULL));
        TEST_CHECK(cn->root_c == c && cn->root_g == g);
    }
    TEST_CHECK(ctx->current.result != LMMP_PRIME_COMPOSITE);
    TEST_CHECK(ctx->current.mr_total == 0 && ctx->current.mr_full == 0);
    mp_byte_t group = cn->group;
    TEST_CHECK(group != 0);
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(!cn->roots && !cn->arena && !cn->pp);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 35) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 35, ctx) && !cn->arena);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 19, ctx));
    TEST_CHECK(cn->group && cn->group != group);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 95) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 95, ctx));
    lmmp_prime_n_ctx_reset_(ctx);
    TEST_CHECK(!cn->roots && !cn->group && !ctx->current.sprp1_cnt);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 3, 5, ctx) && cn->roots == 2);
    lmmp_prime_n_ctx_free_(ctx);

    /* 2 和 13 各自通过，但四次根不互为正负，26 拒绝。 */
    const mp_limb_t m[] = {0x0f38bc0936a17c85ULL, 0xc0000e83e3c2ba63ULL, 3};
    ctx = lmmp_prime_n_ctx_init_(m, 3, 0);
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, 2, ctx));
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, 13, ctx));
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 26) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(!lmmp_sprp_test_n_1_(m, 3, 26, ctx));
    TEST_CHECK(ctx->current.sprp1[1].level == 1);
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, 13, ctx));
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);

    /* 反序时在证明入口首次发现冲突，本次就要返回合数。 */
    lmmp_prime_n_ctx_reset_(ctx);
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, 13, ctx));
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 2) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prove_prime_n_(m, 3, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 13) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prove_prime_n_(m, 3, ctx) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", root_group_capacity) {
    /* 21*2^128+1，前 35 个素数均有 h>=2。逐次清缓存保留 33 个不同的组。 */
    const mp_limb_t p[] = {1, 0, 21};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(p, 3, 0);
    for (unsigned i = 0; i < PRIME_CTX_SPRP1_CAP + 3; ++i) {
        lmmp_prime_n_ctx_clear_cache_(ctx);
        TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, prime_short_table[i], ctx));
        TEST_CHECK(ctx->cache.t == 128 && ctx->cache.dn == 1 && ctx->cache.d[0] == 21);
        /* 表满后的两次实算均未登记，最后一个组号可以重复使用。 */
        TEST_CHECK(ctx->cache.group == (i <= PRIME_CTX_SPRP1_CAP ? i + 1 : PRIME_CTX_SPRP1_CAP + 2));
    }
    TEST_CHECK(ctx->current.two.group == 1 && ctx->current.sprp1_cnt == PRIME_CTX_SPRP1_CAP);
    TEST_CHECK(ctx->current.two.level == 127 && ctx->current.sprp1[1].level == 128);
    TEST_CHECK(ctx->current.sprp1[0].level == ctx->current.sprp1[2].level);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 21) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_n_ctx_reset_(ctx);
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 3, ctx));
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 7, ctx));
    /* 同组的末三层投影完全抵消，实际通过层为 120，不能从投影直接判定。 */
    TEST_CHECK(ctx->current.sprp1[0].group == ctx->current.sprp1[1].group);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 21) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 21, ctx));
    TEST_CHECK(ctx->current.sprp1[2].level == 120);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", mr_truncation_and_powers) {
    /* n=2^192+1，d=1。2 拒绝 Fermat，8 却在第 7 层通过。 */
    const mp_limb_t n[] = {1, 0, 0, 1};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, 4, 0);
    TEST_CHECK(!lmmp_sprp_test_n_1_(n, 4, 2, ctx));
    TEST_CHECK(ctx->cache.t == 192 && ctx->cache.dn == 1 && ctx->cache.d[0] == 1);
    TEST_CHECK(ctx->current.two.level == 192 && !(ctx->current.two.aux & PRIME_F_MASK));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 4) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(!lmmp_sprp_test_n_1_(n, 4, 4, ctx) && !ctx->cache.arena);
    TEST_CHECK(ctx->current.sprp1[0].level == PRIME_LEVEL_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 8) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 8, ctx));
    TEST_CHECK(ctx->current.sprp1[1].level == 7);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_n_ctx_free_(ctx);

    /* 同为 c=s，5 在模 m 下通过 Fermat，但不通过 MR。 */
    const mp_limb_t m[] = {0x0f38bc0936a17c85ULL, 0xc0000e83e3c2ba63ULL, 3};
    ctx = lmmp_prime_n_ctx_init_(m, 3, 0);
    TEST_CHECK(!lmmp_sprp_test_n_1_(m, 3, 5, ctx));
    TEST_CHECK(ctx->current.sprp1[0].level == 2 && ctx->cache.t == 2);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 625) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, 625, ctx));
    TEST_CHECK(ctx->current.sprp1[1].level == 0);
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, 2, ctx));
    TEST_CHECK(!lmmp_sprp_test_n_1_(m, 3, 17, ctx));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    /* 通过层 2 高于拒绝层 1，等于拒绝层 2。 */
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 34) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 10) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 85) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(!ctx->cache.arena);
    lmmp_prime_n_ctx_free_(ctx);

    const mp_limb_t p[] = {0xfffffffffffffd69ULL, LIMB_MAX, LIMB_MAX};
    ctx = lmmp_prime_n_ctx_init_(p, 3, 0);
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 64, ctx));
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 4) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 1024, ctx));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    /* gcd(3,5)=1，4^3 和 4^5 同时通过才能反推 4。 */
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 4) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 4, ctx) && !ctx->cache.arena);
    TEST_CHECK(ctx->current.sprp1[2].level == 0);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", probable_from_existing_facts) {
    const mp_limb_t p[] = {0xfffffffffffff3c1ULL, LIMB_MAX, LIMB_MAX, LIMB_MAX};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(p, 4, 0);
    lmmp_prime_n_ctx_set_effort_(ctx, LMMP_PRIME_EFFORT_FAST);
    lmmp_prime_n_ctx_set_lucas_mode_(ctx, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_n_(p, 4, ctx));
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 4, 16, ctx));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(ctx->current.two.mr == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prob_prime_n_(p, 4, ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(ctx->current.two.level == 3 && !ctx->cache.arena && !ctx->cache.pp);
    TEST_CHECK(ctx->current.mr_total == 0 && ctx->current.mr_full == 0);
    lmmp_prime_n_ctx_set_source_(ctx, LMMP_PRIME_SOURCE_UNTRUSTED);
    TEST_CHECK(lmmp_prob_prime_n_(p, 4, ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(ctx->current.mr_total == 1 && ctx->current.mr_full == 1);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", mont_cache_boundaries) {
    /* n=2^k+1，d=1。基底 2^(k/4) 经两次平方到达 -1。 */
    const mp_size_t edges[] = {
        MUL_TOOM22_THRESHOLD, REDC_BASECASE_THRESHOLD, MUL_MERSENNE_DC_THRESHOLD,
        MUL_MERSENNE_CACHE_INF_THRESHOLD, MULLO_CACHE_INF_THRESHOLD
    };
    for (unsigned i = 0; i < ARRAY_SIZE(edges); ++i) {
        mp_size_t t = edges[i];
        for (mp_size_t nn = t > 3 ? t - 1 : 3; nn <= t + 1; ++nn) {
            mp_bitcnt_t k = (nn - 1) * LIMB_BITS;
            mp_size_t bn = (k / 4) / LIMB_BITS + 1;
            mp_ptr n = lmmp_alloc((nn + bn) * sizeof(mp_limb_t));
            mp_ptr base = n + nn;
            lmmp_zero(n, nn + bn);
            n[0] = n[nn - 1] = 1;
            base[bn - 1] = (mp_limb_t)1 << ((k / 4) % LIMB_BITS);
            lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, nn, 0);
            prime_ctx_cachen_t* cn = &ctx->cache;
            for (unsigned pass = 0; pass < 3; ++pass) {
                if (pass == 2) lmmp_prime_n_ctx_reset_(ctx);
                TEST_CHECK(lmmp_sprp_test_n_(n, nn, base, bn, ctx));
                TEST_CHECK(cn->t == k && cn->dbits == 1 && cn->d[0] == 1);
                TEST_CHECK((cn->mc.mplan != NULL) ==
                           (nn >= REDC_BASECASE_THRESHOLD && nn >= MUL_MERSENNE_CACHE_INF_THRESHOLD));
                TEST_CHECK((cn->mc.nplan != NULL) ==
                           (nn >= REDC_BASECASE_THRESHOLD && nn >= MULLO_CACHE_INF_THRESHOLD));
            }
            lmmp_prime_n_ctx_clear_cache_(ctx);
            TEST_CHECK(!cn->mc_ready && !cn->arena && !cn->pp);
            lmmp_prime_n_ctx_free_(ctx);
            lmmp_free(n);
        }
    }
}

TEST_CASE("prime/ctx", relations_and_reentry) {
    const mp_limb_t cases[][4] = {
        {0xfffffffffffff3c1ULL, LIMB_MAX, LIMB_MAX, LIMB_MAX},
        {0xfffffffffffffd69ULL, LIMB_MAX, LIMB_MAX, 0},
        {0x0f38bc0936a17c85ULL, 0xc0000e83e3c2ba63ULL, 3, 0},
        {1, 0, 1, 0}, {1, 1, 1, 0}, {1, 2, 1, 0},
        {0x8000000000000001ULL, 0, 1, 0}, {LIMB_MAX, LIMB_MAX, LIMB_MAX, 0}
    };
    for (unsigned c = 0; c < ARRAY_SIZE(cases); ++c) {
        mp_srcptr n = cases[c];
        mp_size_t nn = n[3] ? 4 : 3;
        lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, nn, 0);
        for (unsigned i = 0; i < 128; ++i) {
            mp_limb_t a = 2 + ((i * 37 + 14) % 64);
            if (i == 17 || i == 50) lmmp_prime_n_ctx_clear_cache_(ctx);
            bool ref = lmmp_sprp_test_n_1_(n, nn, a, NULL);
            int answer = lmmp_prime_n_ctx_query_sprp_1_(ctx, a);
            TEST_CHECK(answer < 0 || answer == (int)ref);
            TEST_CHECK(lmmp_sprp_test_n_1_(n, nn, a, ctx) == ref);
        }
        TEST_CHECK(ctx->current.mr_total == 0);
        lmmp_prime_n_ctx_free_(ctx);
    }
}

TEST_CASE("prime/ctx", reverse_and_local_refinement) {
    const mp_limb_t n[] = {0xfffffffffffff3c1ULL, LIMB_MAX, LIMB_MAX, LIMB_MAX};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, 4, 0);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 16, ctx));
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 11, ctx));
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 2, ctx));
    TEST_CHECK(ctx->current.two.level == 3 && ctx->current.two.tag == PRIME_TAG_UNKNOWN);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 22) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 22, ctx));
    TEST_CHECK(ctx->current.two.tag == 7 && ctx->current.two.group == ctx->cache.group);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 15, ctx));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, 30, ctx));
    TEST_CHECK(ctx->cache.arena == NULL);
    lmmp_prime_n_ctx_reset_(ctx);
    /* 没有两项表示 30，但 30*11=22*15。 */
    const mp_limb_t triple[] = {11, 22, 15};
    for (unsigned i = 0; i < ARRAY_SIZE(triple); ++i)
        TEST_CHECK(lmmp_sprp_test_n_1_(n, 4, triple[i], ctx));
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 30) == LMMP_PRIME_TRUTH_YES);
    lmmp_prime_n_ctx_free_(ctx);

    /* s=2，25 拒绝说明 5 的半指数不为正负一。 */
    const mp_limb_t m[] = {0x0f38bc0936a17c85ULL, 0xc0000e83e3c2ba63ULL, 3};
    ctx = lmmp_prime_n_ctx_init_(m, 3, 0);
    TEST_CHECK(!lmmp_sprp_test_n_1_(m, 3, 25, ctx));
    lmmp_prime_n_ctx_clear_cache_(ctx);
    TEST_CHECK(!lmmp_sprp_test_n_1_(m, 3, 5, ctx));
    TEST_CHECK(ctx->cache.arena == NULL);
    TEST_CHECK((ctx->current.sprp1[1].aux & PRIME_H_MASK) == PRIME_H_OTHER);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", selfridge_prefix_and_aux) {
    /* (2^64+1)^2 的 D 搜索在检查 17 之前因完全平方退出。 */
    const mp_limb_t n[] = {1, 2, 1};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, 3, 0);
    TEST_CHECK(!lmmp_strong_lucas_test_n_(n, 3, ctx));
    TEST_CHECK(ctx->current.last_dabs == 15 && ctx->current.last_j == 1);
    TEST_CHECK(!ctx->current.sprp1_cnt);
    lmmp_prime_n_ctx_clear_cache_(ctx);
    for (mp_limb_t a = 5; a <= 15; a += 2)
        TEST_CHECK(prime_ctx_jacobi_(&ctx->current, a) == PRIME_J_POS);
    TEST_CHECK(!prime_ctx_jacobi_(&ctx->current, 17));
    lmmp_prime_n_ctx_free_(ctx);

    const mp_limb_t m[] = {0xfffffffffffff3c1ULL, LIMB_MAX, LIMB_MAX, LIMB_MAX};
    ctx = lmmp_prime_n_ctx_init_(m, 4, 0);
    TEST_CHECK(lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 5, 1));
    TEST_CHECK(lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 7, -1));
    TEST_CHECK(lmmp_strong_lucas_test_n_(m, 4, ctx) == lmmp_strong_lucas_test_n_(m, 4, NULL));
    TEST_CHECK(ctx->current.last_dabs == 7 && ctx->current.last_j == -1);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 7) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(m, 4, 7, ctx));
    TEST_CHECK(ctx->current.sprp1[1].level == 6);
    lmmp_prime_n_ctx_free_(ctx);

    /* n=3 (mod 4) 时 (7/n) 与 (-7/n) 方向相反。 */
    const mp_limb_t neg[] = {15, 0, 1};
    ctx = lmmp_prime_n_ctx_init_(neg, 3, 0);
    TEST_CHECK(lmmp_strong_lucas_test_n_(neg, 3, ctx) == lmmp_strong_lucas_test_n_(neg, 3, NULL));
    TEST_CHECK(ctx->current.last_dabs == 7 && ctx->current.last_j == -1);
    TEST_CHECK(prime_ctx_jacobi_(&ctx->current, 7) == PRIME_J_POS);
    lmmp_prime_n_ctx_free_(ctx);

    /* 首次负号在 -19，先用 MR 和外部正基底前提，再清缓存改用 BFW。 */
    const mp_limb_t p[] = {19443, 0, 1};
    ctx = lmmp_prime_n_ctx_init_(p, 3, 0);
    TEST_CHECK(lmmp_sprp_test_n_1_(p, 3, 7, ctx));
    TEST_CHECK(prime_ctx_jacobi_(&ctx->current, 7) == PRIME_J_NEG);
    TEST_CHECK(lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 19, 1));
    TEST_CHECK(lmmp_strong_lucas_test_n_(p, 3, ctx));
    TEST_CHECK(ctx->current.last_dabs == 19 && ctx->current.last_j == -1);
    TEST_CHECK(lmmp_prime_n_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_UNKNOWN);
    lmmp_prime_n_ctx_clear_cache_(ctx);
    for (mp_limb_t a = 5; a <= 19; a += 2) {
        int j = lmmp_jacobi_(&a, 1, p, 3);
        TEST_CHECK(prime_ctx_jacobi_(&ctx->current, a) == (j > 0 ? PRIME_J_POS : PRIME_J_NEG));
    }
    lmmp_prime_n_ctx_set_lucas_mode_(ctx, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_n_(p, 3, ctx));
    TEST_CHECK(ctx->current.last_dabs == 19 && ctx->current.last_j == -1);
    TEST_CHECK(ctx->current.sprp1_cnt == 2);
    lmmp_prime_n_ctx_free_(ctx);

    const mp_limb_t odd[] = {9, 0, 1}; /* 2^128+9 被 5 整除。 */
    ctx = lmmp_prime_n_ctx_init_(odd, 3, 0);
    TEST_CHECK(!lmmp_strong_lucas_test_n_(odd, 3, ctx));
    TEST_CHECK(ctx->current.last_dabs == 5 && ctx->current.last_j == 0);
    TEST_CHECK(lmmp_prime_n_ctx_query_sprp_1_(ctx, 5) == LMMP_PRIME_TRUTH_NO);
    lmmp_prime_n_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", full_table_and_long_labels) {
    const mp_limb_t n[] = {LIMB_MAX, LIMB_MAX, LIMB_MAX};
    lmmp_prime_n_ctx_t* ctx = lmmp_prime_n_ctx_init_(n, 3, 0);
    for (unsigned i = 1; i <= 32; ++i)
        TEST_CHECK(lmmp_prime_n_ctx_assume_coprime_1_(ctx, (mp_limb_t)1 << (i + 1)));
    prime_ctx_info_t saved;
    memcpy(&saved, &ctx->current, sizeof(saved));
    TEST_CHECK(!lmmp_prime_n_ctx_assume_jacobi_1_(ctx, 3, 0));
    TEST_CHECK(!memcmp(&saved, &ctx->current, sizeof(saved)));
    TEST_CHECK(!ctx->cache.arena && !ctx->cache.pp);
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(!lmmp_sprp_test_n_1_(n, 3, 3, ctx));
    TEST_CHECK(lmmp_prime_n_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_n_ctx_free_(ctx);

    const mp_limb_t m[] = {0xfffffffffffffd69ULL, LIMB_MAX, LIMB_MAX};
    const mp_limb_t q[] = {LIMB_MAX, LIMB_MAX - 1, (mp_limb_t)1 << 63, 3, 5,
                            12157665459056928801ULL, 7, 10, 12, 15, 25, 30, 2, 6, 35, 63};
    ctx = lmmp_prime_n_ctx_init_(m, 3, 0);
    for (unsigned i = 0; i < ARRAY_SIZE(q); ++i) {
        int answer = lmmp_prime_n_ctx_query_sprp_1_(ctx, q[i]);
        bool expected = lmmp_sprp_test_n_1_(m, 3, q[i], NULL);
        TEST_CHECK(answer < 0 || answer == (int)expected);
        TEST_CHECK(lmmp_sprp_test_n_1_(m, 3, q[i], ctx) == expected);
    }
    lmmp_prime_n_ctx_free_(ctx);
}

void test_prime_ctx(void) {
    TEST_RUN("prime/ctx", mont_cache_boundaries);
    TEST_RUN("prime/ctx", root_group_capacity);
    TEST_RUN("prime/ctx", mr_truncation_and_powers);
    TEST_RUN("prime/ctx", probable_from_existing_facts);
    TEST_RUN("prime/ctx", full_table_and_long_labels);
    TEST_RUN("prime/ctx", reverse_and_local_refinement);
    TEST_RUN("prime/ctx", selfridge_prefix_and_aux);
    TEST_RUN("prime/ctx", partial_facts_and_capacity);
    TEST_RUN("prime/ctx", roots_windows_and_groups);
    TEST_RUN("prime/ctx", relations_and_reentry);
    TEST_RUN("prime/ctx", bound_lifecycle_and_clear_cache);
    TEST_RUN("prime/ctx", unbound_scheme_b_same_address);
    TEST_RUN("prime/ctx", single_predicate_order_invariance);
    TEST_RUN("prime/ctx", lucas_standard_vs_bfw_and_grh);
    TEST_RUN("prime/ctx", trialdiv_block_ranges);
    TEST_RUN("prime/ctx", sprp_and_trialdiv_range_crosscheck);
    TEST_RUN("prime/ctx", partial_trialdiv_evidence);
    TEST_RUN("prime/ctx", random_round_reuse);
    TEST_RUN("prime/ctx", lucas_parameter_isolation);
    TEST_RUN("prime/ctx", unbound_cross_width_and_reset);
    TEST_RUN("prime/ctx", width_contracts);
    TEST_RUN("prime/ctx", reuse_grhmr_proof);
}
