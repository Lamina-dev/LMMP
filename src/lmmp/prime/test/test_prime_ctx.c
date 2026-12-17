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

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "impl/prime_table.h"
#include "impl/trialdiv.h"
#include "cases.h"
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

    lmmp_prime_ctx_t* ctx_a = lmmp_prime_ctx_init_(p, pn, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_ctx_t* ctx_b = lmmp_prime_ctx_init_(p, pn, LMMP_PRIME_CTX_KEEP_PROOF);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_a) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(!lmmp_prime_ctx_uses_grh_(ctx_a));

    /* 概率性通过后尝试大整数证明（当前未完成返回 UNKNOWN），必须保留 PROBABLE */
    TEST_CHECK(lmmp_prob_prime_(p, pn, ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prove_prime_(p, pn, ctx_a) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx_a, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx_a, 4) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_bfw_lucas_(ctx_a) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_v2_nm1_(ctx_a) == 1);
    mp_limb_t verified_before = lmmp_prime_ctx_sieved_verified_(ctx_a);
    TEST_CHECK(verified_before > 0);

    /* 释放缓存后已验证结论与事实保持不变，且不影响另一上下文 */
    lmmp_prime_ctx_clear_cache_(ctx_a);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_a) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx_a, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_bfw_lucas_(ctx_a) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_sieved_verified_(ctx_a) == verified_before);
    TEST_CHECK(lmmp_prime_ctx_v2_nm1_(ctx_a) == 1);

    TEST_CHECK(lmmp_prime_ctx_result_(ctx_b) == LMMP_PRIME_UNKNOWN);
    lmmp_prime_ctx_set_lucas_mode_(ctx_b, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_n_(p, pn, ctx_b) == true);
    TEST_CHECK(lmmp_prime_ctx_query_bfw_lucas_(ctx_b) == LMMP_PRIME_TRUTH_YES);

    lmmp_prime_ctx_free_(ctx_a);
    /* 释放 ctx_a 后，ctx_b 仍可继续工作 */
    TEST_CHECK(lmmp_prob_prime_n_(p, pn, ctx_b) == LMMP_PRIME_PROBABLE);
    lmmp_prime_ctx_free_(ctx_b);
    lmmp_prime_ctx_free_(NULL);
}

TEST_CASE("prime/ctx", unbound_scheme_b_same_address) {
    lmmp_prime_ctx_t* ctx = lmmp_prime_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_ctx_set_sieved_proven_(ctx, 5);

    /* 同址同长：先放 47（素数），再放 93（3*31 合数） */
    mp_limb_t buf[1] = {47};
    TEST_CHECK(lmmp_prob_prime_(buf, 1, ctx) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_ctx_min_factor_bound_(ctx) >= 5);

    buf[0] = 93;
    TEST_CHECK(lmmp_prob_prime_(buf, 1, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_ctx_sieved_premise_(ctx) == 5);

    /* 多 limb 同址同长：先放 M521，再放 3*M521（仅清空当前试除，保留 common 前提） */
    mp_limb_t big[512];
    mp_size_t bn = mersenne_limbs(big, 521);
    TEST_CHECK(lmmp_prob_prime_(big, bn, ctx) == LMMP_PRIME_PROBABLE);
    TEST_CHECK(lmmp_prime_ctx_sieved_verified_(ctx) > 5);

    mp_limb_t cy = lmmp_mul_1_(big, big, bn, 11);
    if (cy) big[bn++] = cy;
    TEST_CHECK(lmmp_prob_prime_(big, bn, ctx) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_ctx_sieved_verified_(ctx) == 0);
    TEST_CHECK(lmmp_prime_ctx_sieved_premise_(ctx) == 5);

    lmmp_prime_ctx_free_(ctx);
}

TEST_CASE("prime/ctx", single_predicate_order_invariance) {
    /* 反例 n = 314821 = 13 * 61 * 397：2, 7 通过普通 MR，14 拒绝 */
    mp_limb_t n[1] = {314821ull};

    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 2, NULL) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 7, NULL) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 14, NULL) == false);

    lmmp_prime_ctx_t* ctx1 = lmmp_prime_ctx_init_(n, 1, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 2, ctx1) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 7, ctx1) == true);
    lmmp_prime_ctx_clear_cache_(ctx1);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 14, ctx1) == false);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx1) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx1, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx1, 7) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx1, 14) == LMMP_PRIME_TRUTH_NO);
    lmmp_prime_ctx_free_(ctx1);

    /* 颠倒顺序先测 14，再测 2 和 7 仍必须返回各自真值 */
    lmmp_prime_ctx_t* ctx2 = lmmp_prime_ctx_init_(n, 1, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 14, ctx2) == false);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx2) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 2, ctx2) == true);
    TEST_CHECK(lmmp_sprp_test_ulong_(n[0], 7, ctx2) == true);
    lmmp_prime_ctx_free_(ctx2);

    /* n = 2^131 - 1（263 整除且为基底 2 强伪素数，基底 3 拒绝） */
    mp_limb_t m131[3];
    mp_size_t mn = mersenne_limbs(m131, 131);
    lmmp_prime_ctx_t* ctx3 = lmmp_prime_ctx_init_(m131, mn, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_prob_prime_n_(m131, mn, ctx3) == LMMP_PRIME_COMPOSITE);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx3, 2) == LMMP_PRIME_TRUTH_UNKNOWN);
    TEST_CHECK(lmmp_sprp_test_n_1_(m131, mn, 2, ctx3) == true);
    TEST_CHECK(lmmp_sprp_test_n_1_(m131, mn, 3, ctx3) == false);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx3, 2) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx3, 3) == LMMP_PRIME_TRUTH_NO);
    lmmp_prime_ctx_free_(ctx3);
}

TEST_CASE("prime/ctx", lucas_standard_vs_bfw_and_grh) {
    /* 1-limb 小素数（含 n == |D| 情形：5, 7, 11, 13, 17, 19） */
    const mp_limb_t small_p[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 47};
    for (size_t i = 0; i < ARRAY_SIZE(small_p); ++i) {
        mp_limb_t v = small_p[i];
        lmmp_prime_ctx_t* ctx = lmmp_prime_ctx_init_(&v, 1, LMMP_PRIME_CTX_DEFAULT);
        TEST_CHECK(lmmp_strong_lucas_test_ulong_(v, NULL) == true);
        TEST_CHECK(lmmp_strong_lucas_test_ulong_(v, ctx) == true);
        lmmp_prime_ctx_set_lucas_mode_(ctx, LMMP_PRIME_LUCAS_BFW);
        TEST_CHECK(lmmp_strong_lucas_test_ulong_(v, ctx) == true);
        TEST_CHECK(lmmp_prime_ctx_query_strong_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
        TEST_CHECK(lmmp_prime_ctx_query_bfw_lucas_(ctx) == LMMP_PRIME_TRUTH_YES);
        lmmp_prime_ctx_free_(ctx);
    }

    /* 5459 = 53 * 103：通过标准强 Lucas-Selfridge，拒绝 BFW */
    mp_limb_t sl_psp = 5459ull;
    lmmp_prime_ctx_t* ctx_sl = lmmp_prime_ctx_init_(&sl_psp, 1, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, NULL) == true);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, ctx_sl) == true);
    lmmp_prime_ctx_set_lucas_mode_(ctx_sl, LMMP_PRIME_LUCAS_BFW);
    TEST_CHECK(lmmp_strong_lucas_test_ulong_(sl_psp, ctx_sl) == false);
    TEST_CHECK(lmmp_prime_ctx_query_strong_lucas_(ctx_sl) == LMMP_PRIME_TRUTH_YES);
    TEST_CHECK(lmmp_prime_ctx_query_bfw_lucas_(ctx_sl) == LMMP_PRIME_TRUTH_NO);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_sl) == LMMP_PRIME_COMPOSITE);
    lmmp_prime_ctx_free_(ctx_sl);

    /* 2-limb 强 Lucas 单项与 GRH 标注区分 */
    mp_limb_t p_uncond[2] = {0x000000000000000dull, 0x0000000000000001ull}; /* 2^64 + 13 */
    lmmp_prime_ctx_t* ctx_u = lmmp_prime_ctx_init_(p_uncond, 2, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_strong_lucas_test_2_(p_uncond[0], p_uncond[1], ctx_u) == true);
    TEST_CHECK(lmmp_prove_prime_(p_uncond, 2, ctx_u) == LMMP_PRIME_PROVEN);
    TEST_CHECK(!lmmp_prime_ctx_uses_grh_(ctx_u));
    lmmp_prime_ctx_free_(ctx_u);

    /* 2^128 - 159（> PS_MAX，且 n-1 试除不低于 PS_MAX，必须落入 GRH-MR） */
    mp_limb_t p_grh[2] = {0xffffffffffffff61ull, 0xffffffffffffffffull};
    lmmp_prime_ctx_t* ctx_g = lmmp_prime_ctx_init_(p_grh, 2, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_prove_prime_(p_grh, 2, ctx_g) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_ctx_uses_grh_(ctx_g));
    lmmp_prime_ctx_free_(ctx_g);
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
    lmmp_prime_ctx_t* ctx2 = lmmp_prime_ctx_init_(n2, 2, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_2_1_(n2[0], n2[1], 3, ctx2) == ref_sprp_via_powmod(n2, 2, (mp_limb_t[]){3}, 1));
    TEST_CHECK(lmmp_sprp_test_2_(n2[0], n2[1], b2[0], b2[1], ctx2) == ref_sprp_via_powmod(n2, 2, b2, 2));
    lmmp_prime_ctx_free_(ctx2);

    mp_limb_t n3[3] = {0x9876543210fedcb1ull, 0x1122334455667788ull, 0x8000000000000001ull};
    mp_limb_t b3[3] = {0x123456789abcdef1ull, 0x0000000000000005ull, 0x0000000000000001ull};
    lmmp_prime_ctx_t* ctx3 = lmmp_prime_ctx_init_(n3, 3, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_sprp_test_n_1_(n3, 3, 5, ctx3) == ref_sprp_via_powmod(n3, 3, (mp_limb_t[]){5}, 1));
    TEST_CHECK(lmmp_sprp_test_n_(n3, 3, b3, 3, ctx3) == ref_sprp_via_powmod(n3, 3, b3, 3));
    lmmp_prime_ctx_free_(ctx3);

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
    lmmp_prime_ctx_t* ctx_h = lmmp_prime_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_ctx_set_sieved_hint_(ctx_h, 1000);
    TEST_CHECK(lmmp_prime_ctx_sieved_premise_(ctx_h) == 0);
    TEST_CHECK(lmmp_prime_ctx_min_factor_bound_(ctx_h) == 0);
    lmmp_prime_ctx_set_sieved_proven_(ctx_h, 500);
    TEST_CHECK(lmmp_prime_ctx_sieved_premise_(ctx_h) == 500);
    TEST_CHECK(lmmp_prime_ctx_min_factor_bound_(ctx_h) == 500);
    lmmp_prime_ctx_free_(ctx_h);

    /* 非绑定 ctx 调 lmmp_prove_prime_n_ 返回 UNKNOWN 后保留本次试除与基底 2 事实 */
    lmmp_prime_ctx_t* ctx_ub = lmmp_prime_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    mp_limb_t m521[16];
    mp_size_t m521_n = mersenne_limbs(m521, 521);
    TEST_CHECK(lmmp_prove_prime_n_(m521, m521_n, ctx_ub) == LMMP_PRIME_UNKNOWN);
    TEST_CHECK(lmmp_prime_ctx_sieved_verified_(ctx_ub) > 0);
    TEST_CHECK(lmmp_prime_ctx_query_sprp_1_(ctx_ub, 2) == LMMP_PRIME_TRUTH_YES);

    /* Proth/Riesel 绑定与非绑定 ctx（含 sh == 0 的 3*2^64-1） */
    mp_limb_t r_val[2] = {LIMB_MAX, 2ULL}; /* 3*2^64 - 1 */
    TEST_CHECK(lmmp_is_riesel_prime_(3, 64, ctx_ub) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_ub) == LMMP_PRIME_PROVEN);
    TEST_CHECK(!lmmp_prime_ctx_uses_grh_(ctx_ub));
    lmmp_prime_ctx_free_(ctx_ub);

    lmmp_prime_ctx_t* ctx_rb = lmmp_prime_ctx_init_(r_val, 2, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_is_riesel_prime_(3, 64, ctx_rb) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_rb) == LMMP_PRIME_PROVEN);
    TEST_CHECK(!lmmp_prime_ctx_uses_grh_(ctx_rb));
    lmmp_prime_ctx_free_(ctx_rb);

    mp_limb_t p_val[16];
    mp_size_t p_val_n = k2t_limbs(p_val, 521, 233, 1);
    lmmp_prime_ctx_t* ctx_pb = lmmp_prime_ctx_init_(p_val, p_val_n, LMMP_PRIME_CTX_DEFAULT);
    TEST_CHECK(lmmp_is_proth_prime_(233, 521, ctx_pb) == LMMP_PRIME_PROVEN);
    TEST_CHECK(lmmp_prime_ctx_result_(ctx_pb) == LMMP_PRIME_PROVEN);
    TEST_CHECK(!lmmp_prime_ctx_uses_grh_(ctx_pb));
    lmmp_prime_ctx_free_(ctx_pb);
}

void test_prime_ctx(void) {
    TEST_RUN("prime/ctx", bound_lifecycle_and_clear_cache);
    TEST_RUN("prime/ctx", unbound_scheme_b_same_address);
    TEST_RUN("prime/ctx", single_predicate_order_invariance);
    TEST_RUN("prime/ctx", lucas_standard_vs_bfw_and_grh);
    TEST_RUN("prime/ctx", trialdiv_block_ranges);
    TEST_RUN("prime/ctx", sprp_and_trialdiv_range_crosscheck);
}
