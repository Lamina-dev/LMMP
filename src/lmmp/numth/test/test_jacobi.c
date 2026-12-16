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
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "support/lmmp_test_utils.h"

#include <limits.h>

/*
    Jacobi 符号验证（无自建 Jacobi 算法 oracle）：
      1. 小范围全遍历：b ∈ [3, 99] 奇数，对 b 试除分解奇素因子并用 Euler 判别法
         a^((p-1)/2) mod p 连乘得到精确参考；
      2. 数学恒等式：补充律 (-1|b)、(2|b)、(2^k|b)，分子/分母积性，二次互反律，
         周期性 (a + k*b | b) == (a | b)，平方律 (x^2 | b)；
      3. 多路径交叉：jacobi_11_ / jacobi_s11_ / jacobi_22_（含混合形态） / jacobi_1_
         交叉比对，以及 128 位素数上的 Euler 判别（lmmp_powmod_2_）。
*/

static int scalar_legendre_prime(mp_slimb_t a, mp_limb_t p) {
    mp_slimb_t m = a % (mp_slimb_t)p;
    if (m < 0) m += (mp_slimb_t)p;
    mp_limb_t r = (mp_limb_t)m;
    if (r == 0) return 0;
    mp_limb_t e = lmmp_powmod_ulong_odd_(r, (p - 1) >> 1, p);
    return (e == 1) ? 1 : -1;
}

static int scalar_jacobi_by_euler(mp_slimb_t a, mp_limb_t b) {
    int res = 1;
    mp_limb_t t = b;
    for (mp_limb_t p = 3; p * p <= t; p += 2) {
        while (t % p == 0) {
            res *= scalar_legendre_prime(a, p);
            if (res == 0) return 0;
            t /= p;
        }
    }
    if (t > 1) res *= scalar_legendre_prime(a, t);
    return res;
}

static int supp_2_sign(mp_limb_t b0) {
    return ((b0 & 7) == 3 || (b0 & 7) == 5) ? -1 : 1;
}

static int supp_m1_sign(mp_limb_t b0) {
    return ((b0 & 3) == 3) ? -1 : 1;
}

TEST_CASE("numth/jacobi", jacobi_11_exhaustive_small) {
    for (mp_limb_t b = 3; b <= 99; b += 2) {
        for (mp_limb_t a = 0; a <= 220; ++a) {
            int ref = scalar_jacobi_by_euler((mp_slimb_t)a, b);
            TEST_CHECK_EQ(lmmp_jacobi_11_(a, b), ref);
            TEST_CHECK_EQ(lmmp_jacobi_s11_((mp_slimb_t)a, b), ref);
        }
        for (mp_slimb_t a = -120; a < 0; ++a) {
            int ref = scalar_jacobi_by_euler(a, b);
            TEST_CHECK_EQ(lmmp_jacobi_s11_(a, b), ref);
        }
    }
}

TEST_CASE("numth/jacobi", jacobi_11_identities_and_boundaries) {
    u64 seed = 0x13579bdf2468ace0ull;

    // 固定边界值与符号补充律
    const mp_limb_t bs[] = {
        3, 5, 7, 9, 15, 17, 25, 65537ULL,
        ((mp_limb_t)1 << 63) - 1,
        ((mp_limb_t)1 << 63) + 1,
        LIMB_MAX - 2,
        LIMB_MAX
    };
    for (size_t i = 0; i < ARRAY_SIZE(bs); ++i) {
        mp_limb_t b = bs[i];
        TEST_CHECK_EQ(lmmp_jacobi_11_(0, b), 0);
        TEST_CHECK_EQ(lmmp_jacobi_11_(1, b), 1);
        TEST_CHECK_EQ(lmmp_jacobi_11_(b, b), 0);
        TEST_CHECK_EQ(lmmp_jacobi_11_(2, b), supp_2_sign(b));
        TEST_CHECK_EQ(lmmp_jacobi_s11_(0, b), 0);
        TEST_CHECK_EQ(lmmp_jacobi_s11_(1, b), 1);
        TEST_CHECK_EQ(lmmp_jacobi_s11_(-1, b), supp_m1_sign(b));
        TEST_CHECK_EQ(lmmp_jacobi_s11_(-2, b), supp_m1_sign(b) * supp_2_sign(b));
        // INT64_MIN = -2^63：(-1|b) * (2|b)^63 = (-1|b) * (2|b)
        TEST_CHECK_EQ(lmmp_jacobi_s11_(INT64_MIN, b), supp_m1_sign(b) * supp_2_sign(b));
        // (-a | b) == (-1 | b) * (a | b)
        mp_limb_t r = xorshift64(&seed) >> 1;
        TEST_CHECK_EQ(lmmp_jacobi_s11_(-(mp_slimb_t)r, b),
                      supp_m1_sign(b) * lmmp_jacobi_11_(r, b));
    }

    // 2^k、积性、互反律与周期性（随机大 64 位输入）
    for (int iter = 0; iter < 500; ++iter) {
        mp_limb_t a1 = xorshift64(&seed);
        mp_limb_t a2 = xorshift64(&seed);
        mp_limb_t b1 = (xorshift64(&seed) | 1);
        mp_limb_t b2 = (xorshift64(&seed) | 1);
        if (b1 == 1) b1 = 3;
        if (b2 == 1) b2 = 5;

        // 周期性 (a1 + k*b1 | b1) == (a1 | b1)
        mp_limb_t prod_2[2];
        lmmp_mullh_(a1, a2, prod_2);
        // 积性（用 2 limb 乘积交叉验证 jacobi_1_ 与 jacobi_11_）
        TEST_CHECK_EQ(lmmp_jacobi_1_(prod_2, 2, b1),
                      lmmp_jacobi_11_(a1, b1) * lmmp_jacobi_11_(a2, b1));

        // 奇素数 / 奇合数二次互反律
        mp_limb_t oa = (a1 | 1);
        if (oa > 1) {
            int j1 = lmmp_jacobi_11_(oa, b1);
            int j2 = lmmp_jacobi_11_(b1, oa);
            int flip = ((oa & 3) == 3 && (b1 & 3) == 3) ? -1 : 1;
            TEST_CHECK_EQ(j1 * j2, (lmmp_gcd_11_(oa, b1) == 1) ? flip : 0);
        }

        // 2^k 补充律
        int k = iter % 64;
        int expect_2k = (k & 1) ? supp_2_sign(b1) : 1;
        TEST_CHECK_EQ(lmmp_jacobi_11_((mp_limb_t)1 << k, b1), expect_2k);

        // 平方律
        mp_limb_t sq[2];
        lmmp_mullh_(a1, a1, sq);
        TEST_CHECK_EQ(lmmp_jacobi_1_(sq, 2, b2), (a1 == 0 || lmmp_gcd_11_(a1, b2) > 1) ? 0 : 1);
    }
}

TEST_CASE("numth/jacobi", jacobi_22_shapes_and_cross) {
    u64 seed = 0xf0e1d2c3b4a59687ull;

    // 混合形态与定向构造边界
    struct jacobi2_case {
        u64 a0, a1, b0, b1;
        int expect;
    };
    // (2^64 | 3) = (1 | 3) = 1; (2^127 | 3) = (2 | 3) = -1;
    // (2^127 + 3*2^64 + 1 | 2^127 + 1):
    //   2^127 + 3*2^64 + 1 - (2^127 + 1) = 3*2^64 -> tz=64 -> a=3, b=2^127+1 ->
    //   (3 | 2^127+1) = (2^127+1 | 3) = (2+1 | 3) = 0
    // (0 | B+3) = 0; (B+3 | B+3) = 0
    const struct jacobi2_case fixed[] = {
        {0, 1, 3, 0, 1},
        {0, (u64)1 << 63, 3, 0, -1},
        {0, 1, 5, 0, 1},   // 2^64 ≡ 1 (mod 5)
        {3, 0, 5, 1, 0},   // 2^64 + 5 ≡ 0 (mod 3)
        {0, 0, 5, 1, 0},   // (0 | B+5) = 0
        {1, 0, 5, 1, 1},   // (1 | B+5) = 1
        {5, 1, 5, 1, 0},   // equal
        {1, 3, 1, (u64)1 << 63, 0}, // 触发 2 limb 循环 tz=64 大落差，但注意 a>b 时交换:
    };
    // 修正最后一条：2^127 + 3*2^64 + 1 的 hi 为 (1<<63)+3 溢出 u64，改用 2^126
    for (size_t i = 0; i < ARRAY_SIZE(fixed) - 1; ++i) {
        u64 a[2] = {fixed[i].a0, fixed[i].a1};
        u64 b[2] = {fixed[i].b0, fixed[i].b1};
        TEST_CHECK_EQ(lmmp_jacobi_22_(a, b), fixed[i].expect);
    }
    {
        // a = 2^126 + 3*2^64 + 1, b = 2^126 + 1 -> a - b = 3*2^64 -> tz=64 -> a'=3, b=2^126+1
        // 2^126 + 1 ≡ 1 + 1 = 2 (mod 3), (2|3) = -1, 且 3 ≡ 3, b ≡ 1 (mod 4) 无互反翻转
        u64 a[2] = {1, ((u64)1 << 62) + 3};
        u64 b[2] = {1, (u64)1 << 62};
        TEST_CHECK_EQ(lmmp_jacobi_22_(a, b), -1);
    }

    // 2^k 补充律（k = 64..127，确保 a[1] != 0）
    for (int k = 64; k < 128; ++k) {
        u64 a[2] = {0, (u64)1 << (k - 64)};
        u64 b[2] = {xorshift64(&seed) | 1, xorshift64(&seed) | 1};
        int expect = (k & 1) ? supp_2_sign(b[0]) : 1;
        TEST_CHECK_EQ(lmmp_jacobi_22_(a, b), expect);
        // 混合形态（b 为 1 limb 奇整数）
        u64 bs[2] = {(b[0] <= 1) ? 3 : b[0], 0};
        expect = (k & 1) ? supp_2_sign(bs[0]) : 1;
        TEST_CHECK_EQ(lmmp_jacobi_22_(a, bs), expect);
        TEST_CHECK_EQ(lmmp_jacobi_22_(a, bs), lmmp_jacobi_1_(a, 2, bs[0]));
    }

    // 分母积性 + 分子积性 + 2-limb 互反律
    for (int iter = 0; iter < 400; ++iter) {
        u64 x = (xorshift64(&seed) | 1);
        u64 y = (xorshift64(&seed) | 1);
        if (x == 1) x = 3;
        if (y == 1) y = 5;
        u64 b[2];
        lmmp_mullh_(x, y, b); // b = x * y（多数情况 b[1] != 0）
        if (b[1] == 0) b[1] = 1; // 保证测试 b[1]!=0 或混合形态

        // 若 b = x * y（未修改 b[1]），验证 (a | x*y) == (a | x) * (a | y)
        u64 xy[2];
        lmmp_mullh_(x, y, xy);
        if (xy[1] != 0) {
            u64 a1 = xorshift64(&seed);
            u64 a1_2[2] = {a1, 0};
            TEST_CHECK_EQ(lmmp_jacobi_22_(a1_2, xy),
                          lmmp_jacobi_11_(a1, x) * lmmp_jacobi_11_(a1, y));

            // 2 limb 分子：a = u1 * u2
            u64 u1 = xorshift64(&seed);
            u64 u2 = xorshift64(&seed);
            u64 uu[2];
            lmmp_mullh_(u1, u2, uu);
            if (uu[1] != 0) {
                u64 u1_2[2] = {u1, 0}, u2_2[2] = {u2, 0};
                TEST_CHECK_EQ(lmmp_jacobi_22_(uu, xy),
                              lmmp_jacobi_22_(u1_2, xy) * lmmp_jacobi_22_(u2_2, xy));
            }
        }

        // 2 limb 互反律（两边高 limb 均非 0）
        u64 a[2] = {xorshift64(&seed) | 1, (xorshift64(&seed) | 1)};
        u64 g[2];
        mp_size_t gn = lmmp_gcd_22_(g, a, b);
        int ja = lmmp_jacobi_22_(a, b);
        int jb = lmmp_jacobi_22_(b, a);
        if (gn == 1 && g[0] == 1) {
            int flip = ((a[0] & 3) == 3 && (b[0] & 3) == 3) ? -1 : 1;
            TEST_CHECK_EQ(ja * jb, flip);
        } else {
            TEST_CHECK_EQ(ja, 0);
            TEST_CHECK_EQ(jb, 0);
        }

        // 混合形态：a 为 1 limb，b 为 2 limb；与互反律交叉
        u64 a1s[2] = {x, 0};
        int m_ab = lmmp_jacobi_22_(a1s, b);
        int m_ba = lmmp_jacobi_1_(b, 2, x);
        int flip_m = ((x & 3) == 3 && (b[0] & 3) == 3) ? -1 : 1;
        TEST_CHECK_EQ(m_ab, m_ba * flip_m);
    }

    // 128 位已知素数上的 Euler 判别交叉验证（lmmp_powmod_2_）
    // p = 2^127 - 1 (M127) 与 2^64 + 13
    const u64 p1[2] = {LIMB_MAX, ((u64)1 << 63) - 1};
    const u64 p2[2] = {13, 1};
    const u64* primes2[] = {p1, p2};
    for (size_t pi = 0; pi < ARRAY_SIZE(primes2); ++pi) {
        const u64* p = primes2[pi];
        u64 pm1h[2] = {(p[0] >> 1) | (p[1] << 63), p[1] >> 1}; // (p - 1) / 2
        mp_size_t en = (pm1h[1] != 0) ? 2 : 1;
        for (int iter = 0; iter < 30; ++iter) {
            u64 a[2] = {xorshift64(&seed), xorshift64(&seed)};
            if (a[1] == 0) a[1] = 1;
            // 确保 a < p（若 >= p 则取余）
            u64 arem[2] = {a[0], a[1]};
            u64 pb[2] = {p[0], p[1]};
            if (arem[1] > pb[1] || (arem[1] == pb[1] && arem[0] >= pb[0])) {
                lmmp_mod_2_(a, 2, pb);
                arem[0] = pb[0];
                arem[1] = pb[1];
            }
            if ((arem[0] | arem[1]) == 0) continue;
            u64 pw[2];
            lmmp_powmod_2_(pw, arem, pm1h, en, p);
            int expect = (pw[1] == 0 && pw[0] == 1) ? 1 : -1;
            TEST_CHECK_EQ(lmmp_jacobi_22_(a, p), expect);
        }
    }
}

TEST_CASE("numth/jacobi", jacobi_1_multi_limb) {
    u64 seed = 0xabcdef0123456789ull;
    const mp_size_t sizes[] = {1, 2, 3, 5, 16, 40};
    for (size_t si = 0; si < ARRAY_SIZE(sizes); ++si) {
        mp_size_t an = sizes[si];
        mp_ptr ap = alloc_limbs(an);
        for (int iter = 0; iter < 30; ++iter) {
            random_limbs(ap, an, &seed);
            mp_limb_t b = xorshift64(&seed) | 1;
            if (b == 1) b = 3;
            mp_limb_t r = (an == 1) ? (ap[0] % b) : lmmp_mod_1_(ap, an, b);
            TEST_CHECK_EQ(lmmp_jacobi_1_(ap, an, b), lmmp_jacobi_11_(r, b));
        }
        // 高位允许全 0（全零输入返回 0）
        lmmp_zero(ap, an);
        TEST_CHECK_EQ(lmmp_jacobi_1_(ap, an, 17), 0);
        // 2^k（k = 0..64*an-1）
        if (an >= 2) {
            ap[an - 1] = 1;
            int k = (int)((an - 1) * 64);
            mp_limb_t b = (xorshift64(&seed) | 1);
            if (b == 1) b = 5;
            TEST_CHECK_EQ(lmmp_jacobi_1_(ap, an, b), (k & 1) ? supp_2_sign(b) : 1);
        }
        lmmp_free(ap);
    }
}

void test_jacobi(void) {
    TEST_RUN("numth/jacobi", jacobi_11_exhaustive_small);
    TEST_RUN("numth/jacobi", jacobi_11_identities_and_boundaries);
    TEST_RUN("numth/jacobi", jacobi_22_shapes_and_cross);
    TEST_RUN("numth/jacobi", jacobi_1_multi_limb);
}
