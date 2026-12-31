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

/*
    brootinv 与 perfpow 家族验证（无自建 BigInt oracle）：
   1. lmmp_brootinv_：数学恒等式 [y,n] * [x,n]^k == 1 (mod B^n)（经 lmmp_powlo_ 与 lmmp_mullo_ 验证），
      覆盖 n = 1, 2, 3, 4, 5, 8, 16, 33, 64, 129 与 k = 3, 5, 7, 17, 257, 65537, 2^40+1 等。
   2. 1 limb：小范围 [2, 20000] 全量校验 + 全 24 个 q>=13 奇次幂及其 ±1 邻点 + 随机与偶次幂构造。
   3. 2 limb：覆盖平方、立方、q in [5..79] 精确幂及其 ±1、2^t 乘积、随机输入，bool 与 root 互比。
   4. n >= 3 limb：覆盖多 limb 精确幂（含复合幂次如 4/6/9/12/15、光滑数积、带大素因子偶次幂、
      定点估计、模过滤与 2-adic 提取、近幂 ±1、保留低位的近幂）、
      eqsep(dst, p) 就地降幂、以及有试除/无试除/带 sieved_bound 路径的一致性对拍。
*/

#include <string.h>

#include "cases.h"
#include "impl/longlong.h"
#include "impl/perfpow.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "support/lmmp_test_utils.h"


static mp_limb_t pow_u64_ovf(mp_limb_t base, mp_limb_t exp, bool* ovf) {
    *ovf = false;
    mp_limb_t res = 1;
    mp_limb_t b = base;
    for (;;) {
        if (exp & 1) {
            u128 p = (u128)res * b;
            if ((mp_limb_t)(p >> 64) != 0) {
                *ovf = true;
                return 0;
            }
            res = (mp_limb_t)p;
        }
        exp >>= 1;
        if (exp == 0)
            return res;
        u128 sq = (u128)b * b;
        if ((mp_limb_t)(sq >> 64) != 0) {
            *ovf = true;
            return 0;
        }
        b = (mp_limb_t)sq;
    }
}

static bool brootinv_identity_ok(mp_srcptr y, mp_srcptr x, mp_size_t n, mp_limb_t k) {
    mp_ptr xk = alloc_limbs(n);
    mp_ptr prod = alloc_limbs(n);
    mp_ptr scratch = alloc_limbs(2 * n + 4);
    lmmp_powlo_(xk, x, n, &k, 1);
    if (n == 1) {
        prod[0] = y[0] * xk[0];
    } else {
        lmmp_mullo_dc_(prod, y, xk, scratch, n);
    }
    bool ok = (prod[0] == 1);
    for (mp_size_t i = 1; i < n && ok; ++i) {
        if (prod[i] != 0)
            ok = false;
    }
    lmmp_free(xk);
    lmmp_free(prod);
    lmmp_free(scratch);
    return ok;
}

TEST_CASE("numth/brootinv", brootinv_identities) {
    u64 seed = 0x51a7c391b408e2fdull;
    const mp_size_t ns[] = {1, 2, 3, 4, 5, 7, 8, 15, 16, 33, 64, 129};
    const mp_limb_t ks[] = {
        3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 37ULL, 257ULL, 65537ULL,
        ((mp_limb_t)1 << 20) + 1ULL, ((mp_limb_t)1 << 40) + 3ULL
    };

    for (size_t ni = 0; ni < ARRAY_SIZE(ns); ++ni) {
        mp_size_t n = ns[ni];
        mp_ptr y = alloc_limbs(n);
        mp_ptr x = alloc_limbs(n);
        for (size_t ki = 0; ki < ARRAY_SIZE(ks); ++ki) {
            mp_limb_t k = ks[ki];
            /* 随机奇数 y */
            for (int iter = 0; iter < (n <= 16 ? 4 : 2); ++iter) {
                random_limbs(y, n, &seed);
                y[0] |= 1;
                lmmp_brootinv_(x, y, n, k);
                TEST_CHECK_MSG(brootinv_identity_ok(y, x, n, k), "y * x^k == 1 mod B^n");
            }
            /* 边界形态：y = 1、y = B^n - 1 */
            lmmp_zero(y, n);
            y[0] = 1;
            lmmp_brootinv_(x, y, n, k);
            TEST_CHECK_MSG(x[0] == 1 && norm_len(x, n) == 1, "brootinv(1) == 1");

            for (mp_size_t i = 0; i < n; ++i)
                y[i] = LIMB_MAX;
            lmmp_brootinv_(x, y, n, k);
            TEST_CHECK_MSG(brootinv_identity_ok(y, x, n, k), "brootinv(B^n - 1)");
        }
        lmmp_free(y);
        lmmp_free(x);
    }
}

/* 64 bit 标量验证：检查 root^k == x 且 root 非完美幂 */
static void check_perfpow_u64_exact(mp_limb_t x) {
    bool is_pp = lmmp_perfpow_ulong_(x);
    mp_limb_t sentinel = (mp_limb_t)0xDEADBEEFCAFEBABEULL;
    mp_limb_t r = sentinel;
    mp_size_t dn = 99;
    mp_limb_t k = lmmp_perfpow_root_(&r, &dn, &x, 1, true);
    TEST_CHECK_EQ(is_pp, k > 0);
    TEST_CHECK_EQ(k, lmmp_perfpow_root_(NULL, NULL, &x, 1, true));
    mp_limb_t k_any = lmmp_perfpow_root_(NULL, NULL, &x, 1, false);
    TEST_CHECK_EQ(is_pp, k_any > 0);
    if (k == 0) {
        TEST_CHECK_EQ(k_any, 0u);
        TEST_CHECK_EQ(r, sentinel);
        TEST_CHECK_EQ(dn, (mp_size_t)99);
    } else {
        TEST_CHECK_MSG(k >= 2 && k_any >= 2 && (k % k_any == 0), "find_max=false returns valid exponent divisor");
        TEST_CHECK_EQ(dn, (mp_size_t)1);
        bool ovf = false;
        mp_limb_t pw = pow_u64_ovf(r, k, &ovf);
        TEST_CHECK_MSG(!ovf && pw == x, "root^k == x");
        TEST_CHECK_MSG(!lmmp_perfpow_ulong_(r), "root is not a perfect power (maximality)");
    }
}

TEST_CASE("numth/perfpow", perfpow_ulong_exhaustive_and_edges) {
    /* 小区间 [2, 20000] 全量校验（同时用标量暴力检查不漏判） */
    for (mp_limb_t x = 2; x <= 20000; ++x) {
        check_perfpow_u64_exact(x);
        /* 验证：对 2 <= k <= 14，若 floor(x^(1/k))^k == x 则必返回 k_max >= k */
        mp_limb_t k = lmmp_perfpow_root_(NULL, NULL, &x, 1, true);
        for (mp_limb_t e = 2; e <= 14; ++e) {
            mp_limb_t rt = lmmp_nthroot_ulong_(x, e);
            bool ovf = false;
            mp_limb_t pw = pow_u64_ovf(rt, e, &ovf);
            if (!ovf && pw == x) {
                TEST_CHECK_MSG(k >= e && (k % e == 0), "maximal exponent divides by e");
            }
        }
    }

    /* 覆盖全部 2^t（2..63）、所有 q in [2..63] 的边界构造与 ±1 邻点 */
    for (unsigned t = 2; t < 64; ++t) {
        mp_limb_t v = (mp_limb_t)1 << t;
        mp_limb_t r = 0;
        mp_size_t dn = 0;
        TEST_CHECK_EQ(lmmp_perfpow_root_(&r, &dn, &v, 1, true), (mp_limb_t)t);
        TEST_CHECK_EQ(dn, (mp_size_t)1);
        TEST_CHECK_EQ(r, (mp_limb_t)2);
        check_perfpow_u64_exact(v - 1);
        if (v < LIMB_MAX)
            check_perfpow_u64_exact(v + 1);
    }

    const mp_limb_t bases[] = {
        2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 17, 19, 21, 23, 25, 27, 29, 36, 49, 64, 81, 100,
        255, 565, 1625, 7131, 65535, 2642245, 0xFFFFFFFFULL
    };
    for (size_t bi = 0; bi < ARRAY_SIZE(bases); ++bi) {
        mp_limb_t b = bases[bi];
        for (unsigned e = 2; e <= 63; ++e) {
            bool ovf = false;
            mp_limb_t v = pow_u64_ovf(b, e, &ovf);
            if (ovf)
                break;
            mp_limb_t r = 0;
            mp_size_t dn = 0;
            mp_limb_t k = lmmp_perfpow_root_(&r, &dn, &v, 1, true);
            TEST_CHECK_MSG(k >= e && (k % e == 0), "u64 constructed power detected");
            check_perfpow_u64_exact(v);
            check_perfpow_u64_exact(v - 1);
            if (v < LIMB_MAX)
                check_perfpow_u64_exact(v + 1);
        }
    }

    /* 随机 64 bit 检验 */
    u64 seed = 0x13579bdf2468ace0ull;
    for (int i = 0; i < 4000; ++i) {
        mp_limb_t x = xorshift64(&seed);
        if (x > 1)
            check_perfpow_u64_exact(x);
    }
}

static void check_perfpow_2_exact(mp_limb_t lo, mp_limb_t hi) {
    bool is_pp = lmmp_perfpow_2_(lo, hi);
    mp_limb_t sentinel = (mp_limb_t)0xFEEDFACECAFE1234ULL;
    mp_limb_t arr[2] = {lo, hi};
    mp_limb_t r2 = sentinel;
    mp_size_t dn2 = 99;
    mp_limb_t k = lmmp_perfpow_root_(&r2, &dn2, arr, 2, true);
    TEST_CHECK_EQ(is_pp, k > 0);
    TEST_CHECK_EQ(k, lmmp_perfpow_root_(NULL, NULL, arr, 2, true));
    mp_limb_t k_any = lmmp_perfpow_root_(NULL, NULL, arr, 2, false);
    TEST_CHECK_EQ(is_pp, k_any > 0);

    if (k == 0) {
        TEST_CHECK_EQ(k_any, 0u);
        TEST_CHECK_EQ(r2, sentinel);
        TEST_CHECK_EQ(dn2, (mp_size_t)99);
    } else {
        TEST_CHECK_MSG(k >= 2 && k_any >= 2 && (k % k_any == 0), "2-limb find_max=false valid exponent");
        TEST_CHECK_EQ(dn2, (mp_size_t)1);
        TEST_CHECK_MSG(!lmmp_perfpow_ulong_(r2), "2-limb root maximality");
        mp_size_t cap = lmmp_pow_1_size_(r2, k) + 3;
        mp_ptr pw = alloc_limbs(cap);
        mp_size_t pn = lmmp_pow_1_(pw, cap, r2, k);
        TEST_CHECK_MSG(pn == 2 && pw[0] == lo && pw[1] == hi, "2-limb root^k == [lo|hi]");
        lmmp_free(pw);
    }
}

TEST_CASE("numth/perfpow", perfpow_2_powers_and_random) {
    /* 2^t（t = 64..127）及其 ±1 */
    for (unsigned t = 64; t < 128; ++t) {
        mp_limb_t hi = (mp_limb_t)1 << (t - 64);
        mp_limb_t arr[2] = {0, hi};
        mp_limb_t r = 0;
        mp_size_t dn = 0;
        TEST_CHECK_EQ(lmmp_perfpow_root_(&r, &dn, arr, 2, true), (mp_limb_t)t);
        TEST_CHECK_EQ(dn, (mp_size_t)1);
        TEST_CHECK_EQ(r, (mp_limb_t)2);
        check_perfpow_2_exact(0, hi);
        check_perfpow_2_exact(1, hi);
        if (hi > 1)
            check_perfpow_2_exact(LIMB_MAX, hi - 1);
    }

    /* 覆盖全部 2 limb 素数幂（q = 2..79）及复合幂 */
    const mp_limb_t exps[] = {2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79};
    u64 seed = 0x9988776655443322ull;
    for (size_t ei = 0; ei < ARRAY_SIZE(exps); ++ei) {
        mp_limb_t e = exps[ei];
        /* 先按位长排除必然超过 2 limb 的幂，实际长度以 lmmp_pow_1_ 返回值为准。 */
        bool covered = false;
        const mp_limb_t test_bases[] = {
            3, 5, 6, 7, 9, 10, 11, 12, 15, 17, 27, 36, 100, 257, 1009, 10007, 1000003,
            (mp_limb_t)1 << 20, ((mp_limb_t)1 << 32) + 15, LIMB_MAX - 1, LIMB_MAX
        };
        for (size_t bi = 0; bi < ARRAY_SIZE(test_bases); ++bi) {
            mp_limb_t b = test_bases[bi];
            if ((mp_limb_t)(lmmp_limb_bits_(b) - 1) * e >= 128)
                continue;
            mp_size_t cap = lmmp_pow_1_size_(b, e) + 4;
            mp_ptr pw = alloc_limbs(cap);
            mp_size_t pn = lmmp_pow_1_(pw, cap, b, e);
            if (pn == 2) {
                covered = true;
                mp_limb_t r = 0;
                mp_size_t dn = 0;
                mp_limb_t k = lmmp_perfpow_root_(&r, &dn, pw, 2, true);
                TEST_CHECK_MSG(k >= e && (k % e == 0), "2-limb constructed power detected");
                check_perfpow_2_exact(pw[0], pw[1]);
                /* ±1 邻点 */
                if (pw[0] > 0)
                    check_perfpow_2_exact(pw[0] - 1, pw[1]);
                if (pw[0] < LIMB_MAX)
                    check_perfpow_2_exact(pw[0] + 1, pw[1]);
            }
            lmmp_free(pw);
        }
        TEST_CHECK_MSG(covered, "no 2-limb power constructed for exponent");
    }

    /* 随机 2 limb（含奇数与偶倍数） */
    for (int i = 0; i < 1500; ++i) {
        mp_limb_t lo = xorshift64(&seed);
        mp_limb_t hi = xorshift64(&seed);
        if (hi == 0)
            hi = 1;
        check_perfpow_2_exact(lo, hi);
    }
}

/* 通用多 limb 一致性检验：find_max=false/true、无试除路径、eqsep 就地路径全部互比 */
static void check_perfpow_n_exact(mp_srcptr p, mp_size_t n, mp_limb_t expect_min_k, bool expect_exact_k) {
    mp_limb_t k_any = lmmp_perfpow_root_(NULL, NULL, p, n, false);
    mp_size_t rcap = (n + 1) / 2;
    mp_ptr dst = alloc_limbs(rcap + 1);
    mp_limb_t canary = (mp_limb_t)0xA5A55A5A12345678ULL;
    for (mp_size_t i = 0; i <= rcap; ++i)
        dst[i] = canary;
    mp_size_t dn = 777;

    mp_limb_t k = lmmp_perfpow_root_(dst, &dn, p, n, true);
    TEST_CHECK_EQ(dst[rcap], canary); /* 不得越出 (n+1)/2 契约容量 */
    TEST_CHECK_EQ(k_any > 0, k > 0);
    TEST_CHECK_EQ(k, lmmp_perfpow_root_(NULL, NULL, p, n, true));

    /* 无试除内部核心路径与公开入口结果完全一致 */
    mp_ptr dst_nt = alloc_limbs(rcap);
    mp_size_t dn_nt = 888;
    mp_limb_t k_nt = lmmp_perfpow_n_core_(dst_nt, &dn_nt, p, n, LMMP_PERFPOW_TRIAL_NONE, 0, true);
    TEST_CHECK_EQ(k_nt, k);

    /* eqsep(dst, p) 就地路径验证 */
    mp_ptr inplace = alloc_limbs(n);
    memcpy(inplace, p, (size_t)n * sizeof(mp_limb_t));
    mp_size_t dn_ip = 999;
    mp_limb_t k_ip = lmmp_perfpow_root_(inplace, &dn_ip, inplace, n, true);
    TEST_CHECK_EQ(k_ip, k);

    if (expect_exact_k)
        TEST_CHECK_EQ(k, expect_min_k);
    else if (expect_min_k >= 2)
        TEST_CHECK_MSG(k >= expect_min_k && (k % expect_min_k == 0), "n-limb expected power");

    if (k == 0) {
        TEST_CHECK_EQ(k_any, 0u);
        TEST_CHECK_EQ(dst[0], canary);
        TEST_CHECK_EQ(dn, (mp_size_t)777);
        TEST_CHECK_EQ(dn_nt, (mp_size_t)888);
        TEST_CHECK_EQ(dn_ip, (mp_size_t)999);
        TEST_CHECK_MSG(memcmp(inplace, p, (size_t)n * sizeof(mp_limb_t)) == 0, "inplace untouched on k==0");
    } else {
        TEST_CHECK_MSG(k >= 2 && k_any >= 2 && (k % k_any == 0), "n-limb find_max=false valid exponent");
        TEST_CHECK_MSG(dn > 0 && dn <= rcap && dst[dn - 1] > 0, "valid root length");
        TEST_CHECK_EQ(dn_nt, dn);
        TEST_CHECK_EQ(dn_ip, dn);
        TEST_CHECK_MSG(memcmp(dst, dst_nt, (size_t)dn * sizeof(mp_limb_t)) == 0, "no-trial root matches");
        TEST_CHECK_MSG(memcmp(dst, inplace, (size_t)dn * sizeof(mp_limb_t)) == 0, "inplace root matches");
        /* 精确幂重建：dst^k == p */
        mp_size_t pcap = lmmp_pow_size_(dst, dn, k) + 3;
        mp_ptr pw = alloc_limbs(pcap);
        mp_size_t pn = lmmp_pow_(pw, pcap, dst, dn, k);
        TEST_CHECK_MSG(pn == n && lmmp_cmp_(pw, p, n) == 0, "n-limb root^k == p");
        lmmp_free(pw);
        /* 最大性：dst 本身不能再是完美幂 */
        TEST_CHECK_MSG(lmmp_perfpow_root_(NULL, NULL, dst, dn, false) == 0, "n-limb root maximality");
    }

    lmmp_free(dst);
    lmmp_free(dst_nt);
    lmmp_free(inplace);
}

TEST_CASE("numth/perfpow", perfpow_n_constructed_and_adversarial) {
    u64 seed = 0xabcdef0123456789ull;

    /* 1. 多 limb 精确幂（覆盖小/中/大指数、偶底/奇底、单 limb 底与多 limb 底） */
    const mp_size_t base_lens[] = {1, 2, 3, 5, 11};
    const mp_limb_t exps[] = {2, 3, 4, 5, 6, 7, 9, 11, 12, 13, 15, 17, 23, 31, 67, 131};

    for (size_t bi = 0; bi < ARRAY_SIZE(base_lens); ++bi) {
        mp_size_t bn = base_lens[bi];
        mp_ptr base = alloc_limbs(bn);
        for (size_t ei = 0; ei < ARRAY_SIZE(exps); ++ei) {
            mp_limb_t e = exps[ei];
            if (bn * (mp_size_t)e > 260)
                continue;
            for (int parity = 0; parity < 2; ++parity) {
                random_limbs(base, bn, &seed);
                if (bn == 1 && base[0] < 3)
                    base[0] = 3;
                if (parity == 0)
                    base[0] |= 1; /* 奇底 */
                else
                    base[0] &= ~(mp_limb_t)1; /* 偶底 */
                if (bn == 1 && base[0] < 2)
                    base[0] = 2;
                mp_size_t cap = lmmp_pow_size_(base, bn, e) + 4;
                mp_ptr pw = alloc_limbs(cap);
                mp_size_t pn = lmmp_pow_(pw, cap, base, bn, e);
                if (pn >= 3) {
                    check_perfpow_n_exact(pw, pn, e, false);

                    /* 近幂对抗：a^e + 1 与 a^e - 1 */
                    mp_ptr nearp = alloc_limbs(pn + 1);
                    memcpy(nearp, pw, (size_t)pn * sizeof(mp_limb_t));
                    nearp[pn] = 0;
                    add_small_inplace(nearp, pn + 1, 1);
                    mp_size_t nn = norm_len(nearp, pn + 1);
                    check_perfpow_n_exact(nearp, nn, 0, true);

                    memcpy(nearp, pw, (size_t)pn * sizeof(mp_limb_t));
                    sub_small_inplace(nearp, pn, 1);
                    nn = norm_len(nearp, pn);
                    if (nn >= 3)
                        check_perfpow_n_exact(nearp, nn, 0, true);

                    /* 2-adic 伪造对抗：保持低 l_lift limb 相同，翻转最高 limb */
                    if (pn >= 4 && e >= 3) {
                        memcpy(nearp, pw, (size_t)pn * sizeof(mp_limb_t));
                        nearp[pn - 1] ^= (mp_limb_t)1;
                        if (nearp[pn - 1] == 0)
                            nearp[pn - 1] = 1;
                        check_perfpow_n_exact(nearp, pn, 0, false);
                    }
                    lmmp_free(nearp);
                }
                lmmp_free(pw);
            }
        }
        lmmp_free(base);
    }

    /* 2. 光滑数与混合小因子构造：2^t、2^12 * 3^8 * 5^4 = 360^4、3^6 * p^9 等 */
    {
        /* 2^256 */
        mp_limb_t p256[5] = {0, 0, 0, 0, 1};
        check_perfpow_n_exact(p256, 5, 256, true);
        /* 2^256 * 81 = (2^64 * 3)^4 */
        mp_limb_t p256_81[5] = {0, 0, 0, 0, 81};
        check_perfpow_n_exact(p256_81, 5, 4, true);
        /* 2^258 * 81 = (2^129 * 9)^2 */
        mp_limb_t p258_81[5] = {0, 0, 0, 0, 324};
        check_perfpow_n_exact(p258_81, 5, 2, true);
        /* 2^257 * 81（非完美幂：gcd(257, 4) = 1） */
        mp_limb_t p257_81[5] = {0, 0, 0, 0, 162};
        check_perfpow_n_exact(p257_81, 5, 0, true);
        /* 3^12 * 5^18 * 7^24 = (3^2 * 5^3 * 7^4)^6 */
        mp_limb_t base1 = 9ULL * 125ULL * 2401ULL;
        mp_size_t cap = lmmp_pow_1_size_(base1, 6) + 3;
        mp_ptr sm = alloc_limbs(cap);
        mp_size_t smn = lmmp_pow_1_(sm, cap, base1, 6);
        TEST_CHECK_MSG(smn >= 3, "smooth power >= 3 limbs");
        check_perfpow_n_exact(sm, smn, 6, true);
        lmmp_free(sm);
    }

    /* 3. 随机奇数，验证有无试除时的结果一致 */
    {
        const mp_size_t sizes[] = {3, 4, 8, 16, 32, 64};
        for (size_t si = 0; si < ARRAY_SIZE(sizes); ++si) {
            mp_size_t n = sizes[si];
            mp_ptr x = alloc_limbs(n);
            for (int iter = 0; iter < 4; ++iter) {
                random_limbs(x, n, &seed);
                x[0] |= 1;
                check_perfpow_n_exact(x, n, 0, false);
            }
            lmmp_free(x);
        }
    }
}

TEST_CASE("numth/perfpow", perfpow_fixed_residues) {
    /* a = 2^120 + 11 + 18i 恒为奇数且模 9 余 3，故 a 不是完美幂。
       18 与所有固定模素数互素，191 个连续 i 覆盖每个 p 的全部底数余数。
       根长超过 114 bit，禁用试除，确保真幂通过对应的固定模过滤。 */
    const unsigned qs[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 41};
    for (size_t k = 0; k < ARRAY_SIZE(qs); ++k) {
        for (unsigned i = 0; i < 191; ++i) {
            mp_limb_t a[2] = {11 + 18 * i, (mp_limb_t)1 << 56};
            mp_limb_t pw[96], root[48];
            mp_size_t pn = lmmp_pow_(pw, ARRAY_SIZE(pw), a, 2, qs[k]);
            mp_size_t rn = 0;
            mp_limb_t e = lmmp_perfpow_n_core_(root, &rn, pw, pn, LMMP_PERFPOW_TRIAL_NONE, 0, true);
            TEST_CHECK_EQ(e, qs[k]);
            TEST_CHECK_EQ(rn, 2u);
            TEST_CHECK_EQ(lmmp_cmp_(a, root, 2), 0);
        }
    }
}

TEST_CASE("numth/perfpow", perfpow_n_boundaries) {
    /* 内部判定入口返回的也必须是原数的有效幂次。 */
    const mp_limb_t cube = 27;
    TEST_CHECK_EQ(lmmp_perfpow_n_core_(NULL, NULL, &cube, 1, LMMP_PERFPOW_TRIAL_NONE, 0, false), 3u);

    /* 令底数为 2^b - 1，覆盖定点精度切换、整 limb 移位和 2-adic 守卫位边界。 */
    const unsigned bits[] = {50, 51, 52, 63, 64, 65, 66, 113, 114, 115, 127, 128, 129};
    for (size_t i = 0; i < ARRAY_SIZE(bits); ++i) {
        mp_limb_t a[3] = {LIMB_MAX, LIMB_MAX, LIMB_MAX};
        mp_size_t an = (bits[i] + 63) / 64;
        a[an - 1] >>= 64 * an - bits[i];
        mp_size_t cap = lmmp_pow_size_(a, an, 3) + 3;
        mp_ptr pw = alloc_limbs(cap);
        mp_size_t pn = lmmp_pow_(pw, cap, a, an, 3);
        check_perfpow_n_exact(pw, pn, 3, false);
        if (bits[i] == 127) {
            /* 2^127 - 1 为素数，已筛上界可以取单 limb 最大值。 */
            mp_limb_t r[3];
            mp_size_t rn = 0;
            TEST_CHECK_EQ(lmmp_perfpow_n_core_(r, &rn, pw, pn, LMMP_PERFPOW_TRIAL_AUTO, LIMB_MAX, true), 3u);
            TEST_CHECK_EQ(rn, an);
            TEST_CHECK_EQ(lmmp_cmp_(r, a, an), 0);

            /*
                给立方加上 2*M1*M2*B^3，固定模余数和 2-adic 根的低 3 limb 均不变。
                新数模 9 余 3，故不可能是完美幂。无试除路径必须靠全幂比较排除该立方候选。
            */
            const mp_limb_t delta[2] = {0xFFB55DC4B0B4FC8AULL, 0x0296C9CA94D0ACAFULL};
            mp_limb_t cy = lmmp_add_(pw + 3, pw + 3, pn - 3, delta, 2);
            TEST_CHECK_EQ(cy, 0u);
            TEST_CHECK_EQ(lmmp_mod_1_(pw, pn, 9), 3u);
            check_perfpow_n_exact(pw, pn, 0, true);
        }
        lmmp_free(pw);
    }

    /* 两次开方后遇到重数 2 的因子 3，必须保留已提取的四次方及完整底数。 */
    const mp_limb_t base[] = {27, 0, 9};
    mp_limb_t fourth[12], got[7];
    mp_size_t fn = lmmp_pow_(fourth, 12, base, 3, 4);
    mp_size_t gn = 0;
    TEST_CHECK_EQ(lmmp_perfpow_root_(got, &gn, fourth, fn, true), 4u);
    TEST_CHECK_EQ(gn, 3u);
    TEST_CHECK_EQ(lmmp_cmp_(got, base, 3), 0);

    /* 65537 是短表以外的首个素数。禁用试除，使指数搜索必须进入素数缓存。 */
    mp_size_t cap = lmmp_pow_1_size_(3, 65537) + 3;
    mp_ptr pw = alloc_limbs(cap);
    mp_size_t pn = lmmp_pow_1_(pw, cap, 3, 65537);
    mp_ptr r = alloc_limbs((pn + 1) / 2);
    mp_size_t rn = 0;
    TEST_CHECK_EQ(lmmp_perfpow_root_(r, &rn, pw, pn, true), 65537u);
    TEST_CHECK_EQ(rn, 1u);
    TEST_CHECK_EQ(r[0], 3u);
    TEST_CHECK_EQ(lmmp_perfpow_n_core_(r, &rn, pw, pn, LMMP_PERFPOW_TRIAL_NONE, 0, true), 65537u);
    TEST_CHECK_EQ(rn, 1u);
    TEST_CHECK_EQ(r[0], 3u);
    lmmp_free(r);
    lmmp_free(pw);
}

TEST_CASE("numth/perfpow", perfpow_repeated_squares) {
    /* 底数恰含一个因子 3，最大幂次已知。连续提取平方根后还须提取奇次幂。 */
    const mp_limb_t exps[] = {2, 4, 8, 12, 24, 32};
    for (size_t i = 0; i < ARRAY_SIZE(exps); ++i) {
        mp_size_t bn = i == 4 ? 345 : 3;
        mp_ptr base = alloc_limbs(bn);
        lmmp_zero(base, bn);
        base[bn - 1] = 3;
        base[0] = 3; /* B ≡ 1 (mod 3)，故 B^(bn-1)+1 不含因子 3。 */
        mp_size_t cap = lmmp_pow_size_(base, bn, exps[i]) + 3;
        mp_ptr pw = alloc_limbs(cap);
        mp_size_t n = lmmp_pow_(pw, cap, base, bn, exps[i]);
        check_perfpow_n_exact(pw, n, exps[i], true);
        lmmp_free(pw);
        lmmp_free(base);
    }
}

void test_perfpow(void) {
    TEST_RUN("numth/perfpow", perfpow_repeated_squares);
    TEST_RUN("numth/brootinv", brootinv_identities);
    TEST_RUN("numth/perfpow", perfpow_ulong_exhaustive_and_edges);
    TEST_RUN("numth/perfpow", perfpow_2_powers_and_random);
    TEST_RUN("numth/perfpow", perfpow_n_constructed_and_adversarial);
    TEST_RUN("numth/perfpow", perfpow_fixed_residues);
    TEST_RUN("numth/perfpow", perfpow_n_boundaries);
}
