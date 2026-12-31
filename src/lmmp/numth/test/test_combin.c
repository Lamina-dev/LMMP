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

/* 阶乘族与因子剥离验证（无 BigInt oracle；nPr/nCr 见 test_numth_binom.cpp）：
   1. 递推链：n! == n*(n-1)!、n!! == n*(n-2)!!、H(n) == H(n-1)*n^n、
      S(n) == S(n-1)*n!（乘法全走库 mul_1/mul/factorial_）
   2. 模检查：结果 mod 32 位素数 == 逐项模乘（u64 简单循环）
   3. 写死锚点：10!=3628800、20!=2432902008176640000、9!!=945、
      10!!=3840
   4. remove 剥除恰 k 个因子（库构造）
*/

#include "cases.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "support/lmmp_test_utils.h"


TEST_CASE("numth/fac", factorial) {
    const size_t CAP = 4000;
    mp_ptr expect = alloc_limbs(CAP);
    mp_size_t elen = 0;

    // 写死锚点
    {
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_factorial_size_(10, &bits);
        mp_ptr dst = alloc_limbs(need + 2);
        lmmp_zero(dst, need + 2);
        lmmp_factorial_(dst, bits, need, 10);
        TEST_CHECK_EQ(dst[0], 3628800ull);
        TEST_CHECK_EQ(norm_len(dst + 1, need + 1), (mp_size_t)0);
        lmmp_free(dst);
    }
    {
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_factorial_size_(20, &bits);
        mp_ptr dst = alloc_limbs(need + 2);
        lmmp_zero(dst, need + 2);
        lmmp_factorial_(dst, bits, need, 20);
        TEST_CHECK_EQ(dst[0], 2432902008176640000ull);
        TEST_CHECK_EQ(norm_len(dst + 1, need + 1), (mp_size_t)0);
        lmmp_free(dst);
    }

    // 递推链 + 模检查：n! == n * (n-1)!（链跨全部中间档位）
    u32 built = 0;  // expect == built!
    expect[0] = 1;
    elen = 1;
    const u32 n_values[] = {0, 1, 2, 5, 10, 20, 50, 100, 200, 1000, 10000};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        u32 n = n_values[n_index];
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_factorial_size_(n, &bits);
        mp_ptr dst = alloc_limbs(need + 2);
        lmmp_zero(dst, need + 2);
        lmmp_factorial_(dst, bits, need, n);
        mp_size_t rn = norm_len(dst, need + 2);
        if (n == 0) {
            TEST_CHECK_EQ(dst[0], 1ull);
            lmmp_free(dst);
            continue;
        }
        for (u32 i = built + 1; i <= n; ++i) elen = chain_mul_small(expect, elen, i, CAP);
        built = n;
        TEST_CHECK(mpn_eq(dst, rn, expect, elen));

        // 模检查：n! mod p == 逐项模乘（独立 64 位计算）
        for (int pi = 0; pi < MOD_P_CNT; ++pi) {
            u64 p = MOD_P[pi];
            u64 m = 1;
            for (u32 i = 2; i <= n; ++i) m = mulmod32(m, i % p, p);
            TEST_CHECK_EQ(mod32(dst, rn, (u32)p), m);
        }
        lmmp_free(dst);
    }

    // 筛表路径（n > 65535 触发 lmmp_prime_int_table_init_ 的 mod-30 位图）：
    // 递推链过长，改用三素数独立模锚点（素数集错误必致模值不等）
    {
        u32 n = 100003;
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_factorial_size_(n, &bits);
        mp_ptr dst = alloc_limbs(need + 2);
        lmmp_zero(dst, need + 2);
        lmmp_factorial_(dst, bits, need, n);
        mp_size_t rn = norm_len(dst, need + 2);
        for (int pi = 0; pi < MOD_P_CNT; ++pi) {
            u64 p = MOD_P[pi];
            u64 m = 1;
            for (u32 i = 2; i <= n; ++i) m = mulmod32(m, i % p, p);
            TEST_CHECK_EQ(mod32(dst, rn, (u32)p), m);
        }
        lmmp_free(dst);
    }
    lmmp_free(expect);
}

TEST_CASE("numth/fac_extern", double_hyper_super_primefac) {
    // 双阶乘：n!! == n*(n-2)!! 链 + 写死锚点 9!!=945、10!!=3840
    {
        struct known_result { u32 n; u64 v; } known[] = {{0, 1ull}, {1, 1ull}, {9, 945ull}, {10, 3840ull}};
        for (size_t k_index = 0; k_index < ARRAY_SIZE(known); ++k_index) {
            const struct known_result k = known[k_index];
            mp_bitcnt_t bits = 0;
            mp_size_t need = lmmp_2factorial_size_(k.n, &bits);
            mp_ptr dst = alloc_limbs(need + 2);
            lmmp_zero(dst, need + 2);
            lmmp_2factorial_(dst, bits, need, k.n);
            TEST_CHECK_EQ(dst[0], k.v);
            TEST_CHECK_EQ(norm_len(dst + 1, need + 1), (mp_size_t)0);
            lmmp_free(dst);
        }
    }
    const size_t CAP = 512;
    mp_ptr e = alloc_limbs(CAP);
    const u32 n_values[] = {2, 3, 10, 21, 50, 107, 301};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        u32 n = n_values[n_index];
        // 链参考：从 1 起按 n 的奇偶逐项乘
        e[0] = 1;
        mp_size_t elen = 1;
        for (u32 i = (n % 2 == 0 ? 2 : 1); i <= n; i += 2)
            elen = chain_mul_small(e, elen, i, CAP);
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_2factorial_size_(n, &bits);
        mp_ptr dst = alloc_limbs(need + 2);
        lmmp_zero(dst, need + 2);
        lmmp_2factorial_(dst, bits, need, n);
        TEST_CHECK(mpn_eq(dst, need + 2, e, elen));
        lmmp_free(dst);
    }
    lmmp_free(e);

    // 257^2 覆盖奇数双阶乘的平方根边界，2*65536 覆盖偶数双阶乘的 32 位阶乘路径。
    const u32 sieve_cases[] = {66049, 131072};
    for (size_t j = 0; j < ARRAY_SIZE(sieve_cases); ++j) {
        u32 n = sieve_cases[j];
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_2factorial_size_(n, &bits);
        mp_ptr dst = alloc_limbs(need);
        mp_size_t rn = lmmp_2factorial_(dst, bits, need, n);
        for (int pi = 0; pi < MOD_P_CNT; ++pi) {
            u32 p = MOD_P[pi];
            u64 m = 1;
            for (u32 i = (n % 2 == 0 ? 2 : 1); i <= n; i += 2)
                m = mulmod32(m, i % p, p);
            TEST_CHECK_EQ(mod32(dst, rn, p), m);
        }
        lmmp_free(dst);
    }

    // hyper factorial: H(n) == H(n-1) * n^n（n^n 由库 mul 链构造）
    const size_t CAP2 = 4096;
    mp_ptr h = alloc_limbs(CAP2), t = alloc_limbs(CAP2);
    h[0] = 1;
    mp_size_t hlen = 1;
    int checked_h = 0;
    for (u32 k = 1; k <= 20; ++k) {
        // k^k：k 次乘 k
        t[0] = 1;
        mp_size_t tn = 1;
        for (u32 i = 0; i < k; ++i) tn = chain_mul_small(t, tn, k, CAP2);
        mp_ptr prod = alloc_limbs(CAP2);
        mul_sorted(prod, h, hlen, t, tn);
        hlen = norm_len(prod, hlen + tn);
        memcpy(h, prod, (size_t)hlen * 8);
        lmmp_free(prod);
        if (k == 1 || k == 3 || k == 5 || k == 8 || k == 20) {
            mp_bitcnt_t bits = 0;
            mp_size_t need = lmmp_hyperfac_size_(k, &bits);
            mp_ptr dst = alloc_limbs(need + 2);
            lmmp_zero(dst, need + 2);
            lmmp_hyperfac_(dst, bits, need, k);
            TEST_CHECK(mpn_eq(dst, need + 2, h, hlen));
            lmmp_free(dst);
            ++checked_h;
        }
    }
    TEST_CHECK_EQ(checked_h, 5);
    lmmp_free(h);
    lmmp_free(t);

    // super factorial: S(n) == S(n-1) * n!（n! 用库 factorial_，交叉）
    const size_t CAP3 = 4096;
    mp_ptr s = alloc_limbs(CAP3);
    s[0] = 1;
    mp_size_t slen = 1;
    for (u32 k = 1; k <= 30; ++k) {
        mp_bitcnt_t bits = 0;
        mp_size_t need = lmmp_factorial_size_(k, &bits);
        mp_ptr fac = alloc_limbs(need + 2);
        lmmp_zero(fac, need + 2);
        lmmp_factorial_(fac, bits, need, k);
        mp_size_t flen = norm_len(fac, need + 2);

        mp_ptr prod = alloc_limbs(CAP3);
        mul_sorted(prod, s, slen, fac, flen);
        slen = norm_len(prod, slen + flen);
        memcpy(s, prod, (size_t)slen * 8);

        if (k == 1 || k == 3 || k == 5 || k == 8 || k == 30) {
            need = lmmp_superfac_size_(k, &bits);
            mp_ptr dst = alloc_limbs(need + 2);
            lmmp_zero(dst, need + 2);
            lmmp_superfac_(dst, bits, need, k);
            TEST_CHECK(mpn_eq(dst, need + 2, s, slen));
            lmmp_free(dst);
        }
        lmmp_free(prod);
        lmmp_free(fac);
    }
    lmmp_free(s);

    // prime factorial: 素数判定用 64 位内简单试除，乘积走库链
    const size_t CAP4 = 4096;
    mp_ptr pf = alloc_limbs(CAP4);
    const u32 n_values2[] = {2, 3, 10, 20, 50, 700};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values2); ++n_index) {
        u32 n = n_values2[n_index];
        pf[0] = 1;
        mp_size_t plen = 1;
        for (u32 p = 2; p <= n; ++p)
            if (is_prime_small(p)) plen = chain_mul_small(pf, plen, p, CAP4);
        mp_size_t need = lmmp_primefac_size_(n);
        mp_ptr dst = alloc_limbs(need + 2);
        lmmp_zero(dst, need + 2);
        lmmp_primefac_(dst, need, n);
        TEST_CHECK(mpn_eq(dst, need + 2, pf, plen));
        lmmp_free(dst);
    }
    lmmp_free(pf);
}

TEST_CASE("numth/remove", remove_factors) {
    // remove：np = dp^k * 11（库 mul_1 链构造），须剥除恰 k 个因子剩 11
    const u64 dp_values[] = {2, 3, 5, 7};
    for (size_t dp_index = 0; dp_index < ARRAY_SIZE(dp_values); ++dp_index) {
        u64 dp = dp_values[dp_index];
        mp_ptr np = alloc_limbs(3), d = alloc_limbs(1);
        d[0] = dp;
        for (int k = 0; k < 4; ++k) {
            np[0] = 1;
            np[1] = 0;
            np[2] = 0;
            mp_size_t nn = 1;
            for (int i = 0; i < k; ++i) nn = chain_mul_small(np, nn, dp, 3);
            nn = chain_mul_small(np, nn, 11, 3);

            mp_size_t cnt = lmmp_remove_(np, &nn, d, 1);
            TEST_CHECK_EQ(cnt, (mp_size_t)k);
            TEST_CHECK_EQ(nn, (mp_size_t)1);
            TEST_CHECK_EQ(np[0], 11ull);
        }
        lmmp_free(np);
        lmmp_free(d);
    }
}

TEST_CASE("numth/remove", remove_powers_and_boundaries) {
    /* 跨单 limb 幂块与倍增回扫边界，包含合数、偶数以及满宽因子。 */
    const mp_limb_t factors[] = {2, 8, 1ULL << 63, 3, 5, 6, 9, 12, 65521, (1ULL << 48) + 3, LIMB_MAX};
    const unsigned exps[] = {1, 2, 3, 4, 7, 15, 16, 20, 39, 40, 41, 79, 80, 81, 119, 120, 121, 319, 320, 321};
    for (size_t i = 0; i < ARRAY_SIZE(factors); ++i) {
        mp_limb_t d = factors[i];
        for (size_t j = 0; j < ARRAY_SIZE(exps); ++j) {
            unsigned k = exps[j];
            mp_size_t cap = lmmp_pow_1_size_(d, k) + 3;
            mp_ptr np = alloc_limbs(cap);
            mp_size_t n = lmmp_pow_1_(np, cap, d, k);
            n = chain_mul_small(np, n, 11, cap);
            TEST_CHECK_EQ(lmmp_remove_1_(np, &n, d), k);
            TEST_CHECK_EQ(n, 1u);
            TEST_CHECK_EQ(np[0], 11u);
            lmmp_free(np);
        }
    }
    /* 6 的剩余因子 2 不得一并剥离。 */
    mp_limb_t a[] = {432, 0, 0};
    mp_size_t n = 3;
    TEST_CHECK_EQ(lmmp_remove_1_(a, &n, 6), 3u);
    TEST_CHECK_EQ(n, 1u);
    TEST_CHECK_EQ(a[0], 2u);

    mp_limb_t b[] = {4, 1, 0};
    n = 3;
    TEST_CHECK_EQ(lmmp_remove_1_(b, &n, 7), 0u);
    TEST_CHECK_EQ(n, 3u);
    TEST_CHECK(b[0] == 4 && b[1] == 1 && b[2] == 0);
    lmmp_zero(b, 3);
    TEST_CHECK_EQ(lmmp_remove_1_(b, &n, 3), 0u);
    TEST_CHECK_EQ(n, 3u);

    /* 单 limb 因子的高重数与多 limb 余因子同时存在。 */
    const mp_limb_t cofactor[] = {1, 0, 0, 1};
    mp_size_t cap3 = lmmp_pow_1_size_(3, 4093) + 3;
    mp_ptr pow3 = alloc_limbs(cap3);
    mp_ptr mixed = alloc_limbs(cap3 + 4);
    n = lmmp_pow_1_(pow3, cap3, 3, 4093);
    lmmp_mul_(mixed, pow3, n, cofactor, 4);
    n = norm_len(mixed, n + 4);
    TEST_CHECK_EQ(lmmp_remove_1_(mixed, &n, 3), 4093u);
    TEST_CHECK_EQ(n, 4u);
    TEST_CHECK_EQ(lmmp_cmp_(mixed, cofactor, 4), 0);
    lmmp_free(mixed);
    lmmp_free(pow3);

    /* 回扫中既有整除也有失败，最后一次失败后必须保留正确的多 limb 商。 */
    const mp_limb_t d[] = {13, 1};
    const mp_limb_t rest[] = {17, 1};
    for (unsigned k = 1; k <= 33; ++k) {
        mp_size_t cap = lmmp_pow_size_(d, 2, k) + 3;
        mp_ptr pw = alloc_limbs(cap);
        mp_ptr prod = alloc_limbs(cap + 2);
        n = lmmp_pow_(pw, cap, d, 2, k);
        lmmp_mul_(prod, pw, n, rest, 2);
        n = norm_len(prod, n + 2);
        TEST_CHECK_EQ(lmmp_remove_(prod, &n, d, 2), k);
        TEST_CHECK_EQ(n, 2u);
        TEST_CHECK(mpn_eq(prod, n, rest, 2));
        lmmp_free(prod);
        lmmp_free(pw);
    }
}

void test_combin(void) {
    TEST_RUN("numth/fac", factorial);
    TEST_RUN("numth/fac_extern", double_hyper_super_primefac);
    TEST_RUN("numth/remove", remove_factors);
    TEST_RUN("numth/remove", remove_powers_and_boundaries);
}
