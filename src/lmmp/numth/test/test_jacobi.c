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

#include <limits.h>

#include "cases.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "numth/gcd.h"
#include "support/lmmp_test_utils.h"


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

static mp_size_t norm_limbs(mp_srcptr p, mp_size_t n) {
    while (n > 0 && p[n - 1] == 0) --n;
    return n;
}

static void random_norm_limbs(mp_ptr p, mp_size_t n, u64* seed) {
    random_limbs(p, n, seed);
    if (p[n - 1] == 0) p[n - 1] = 1;
}

TEST_CASE("numth/jacobi", jacobi_small_num_and_2) {
    u64 seed = 0x55aa33cc11ee7799ull;
    const mp_size_t sizes[] = {1, 2, 3, 4, 8, 32};
    for (size_t si = 0; si < ARRAY_SIZE(sizes); ++si) {
        mp_size_t bn = sizes[si];
        mp_ptr bp = alloc_limbs(bn);
        for (int iter = 0; iter < 30; ++iter) {
            random_norm_limbs(bp, bn, &seed);
            bp[0] |= 1;
            if (bn == 1 && bp[0] == 1) bp[0] = 3;

            TEST_CHECK_EQ(lmmp_jacobi_1n_(0, bp, bn), 0);
            TEST_CHECK_EQ(lmmp_jacobi_1n_(1, bp, bn), 1);
            TEST_CHECK_EQ(lmmp_jacobi_1n_(2, bp, bn), supp_2_sign(bp[0]));
            TEST_CHECK_EQ(lmmp_jacobi_s1n_(0, bp, bn), 0);
            TEST_CHECK_EQ(lmmp_jacobi_s1n_(-1, bp, bn), supp_m1_sign(bp[0]));
            TEST_CHECK_EQ(lmmp_jacobi_s1n_(-2, bp, bn), supp_m1_sign(bp[0]) * supp_2_sign(bp[0]));
            TEST_CHECK_EQ(lmmp_jacobi_s1n_(INT64_MIN, bp, bn), supp_m1_sign(bp[0]) * supp_2_sign(bp[0]));

            u64 a1 = xorshift64(&seed) | 1;
            if (a1 == 1) a1 = 3;
            int flip1 = ((a1 & 3) == 3 && (bp[0] & 3) == 3) ? -1 : 1;
            TEST_CHECK_EQ(lmmp_jacobi_1n_(a1, bp, bn), lmmp_jacobi_1_(bp, bn, a1) * flip1);

            u64 r = xorshift64(&seed) >> 1;
            TEST_CHECK_EQ(lmmp_jacobi_s1n_(-(mp_slimb_t)r, bp, bn),
                          supp_m1_sign(bp[0]) * lmmp_jacobi_1n_(r, bp, bn));

            u64 a2[2] = {xorshift64(&seed), xorshift64(&seed)};
            if (a2[1] == 0) a2[1] = 1;
            u64 a2o[2] = {a2[0] | 1, a2[1]};
            int flip2 = ((a2o[0] & 3) == 3 && (bp[0] & 3) == 3) ? -1 : 1;
            int j_ba = (bn == 1) ? lmmp_jacobi_22_((u64[2]){bp[0], 0}, a2o)
                     : (bn == 2) ? lmmp_jacobi_22_(bp, a2o)
                                 : lmmp_jacobi_2_(bp, bn, a2o);
            TEST_CHECK_EQ(lmmp_jacobi_2n_(a2o, bp, bn), j_ba * flip2);
            TEST_CHECK_EQ(lmmp_jacobi_2n_(a2, bp, bn), lmmp_jacobi_lehmer_(a2, 2, bp, bn));
        }
        lmmp_free(bp);
    }

    // lmmp_jacobi_2_：多 limb 分子对 2 limb 分母
    for (size_t si = 2; si < ARRAY_SIZE(sizes); ++si) {
        mp_size_t an = sizes[si];
        mp_ptr ap = alloc_limbs(an);
        for (int iter = 0; iter < 30; ++iter) {
            random_norm_limbs(ap, an, &seed);
            u64 b2[2] = {xorshift64(&seed) | 1, xorshift64(&seed)};
            if (b2[1] == 0) b2[1] = 1;
            u64 rem[2] = {b2[0], b2[1]};
            lmmp_mod_2_(ap, an, rem);
            int expect = ((rem[0] | rem[1]) == 0) ? 0 : lmmp_jacobi_22_(rem, b2);
            TEST_CHECK_EQ(lmmp_jacobi_2_(ap, an, b2), expect);
        }
        lmmp_free(ap);
    }
}

TEST_CASE("numth/jacobi", jacobi_multi_denominator) {
    /* b = 2^128+3, a = b+3。(a|b) = (3|b) = -1，截断分母则 (a|3) = 0。 */
    const mp_limb_t a[] = {6, 0, 1}, b[] = {3, 0, 1};
    TEST_CHECK_EQ(lmmp_jacobi_(a, 3, b, 3), -1);
    TEST_CHECK_EQ(lmmp_jacobi_lehmer_(a, 3, b, 3), -1);
    TEST_CHECK_EQ(lmmp_jacobi_hgcd_(a, 3, b, 3), -1);
}

TEST_CASE("numth/jacobi", jacobi_multi_cross_and_identities) {
    u64 seed = 0x2468ace13579bdf0ull;
    const mp_size_t T = JACOBI_HGCD_THRESHOLD;
    const mp_size_t tm1 = T > 3 ? T - 1 : 3;
    const mp_size_t sizes[] = {3, 4, 5, 16, 63, 64, 65, tm1, T, T + 1, 200, 500};

    // 1. 平衡、近平衡、不平衡形状下 lehmer_ / hgcd_ / jacobi_ 互比 + 互反律
    for (size_t si = 0; si < ARRAY_SIZE(sizes); ++si) {
        mp_size_t n = sizes[si];
        int reps = (n <= 65) ? 12 : 4;
        for (int iter = 0; iter < reps; ++iter) {
            mp_size_t an = n;
            mp_size_t bn = (iter % 4 == 0) ? n
                         : (iter % 4 == 1) ? LMMP_MAX(3, (4 * n) / 5)
                         : (iter % 4 == 2) ? LMMP_MAX(3, n / 10)
                                           : n;
            if (iter % 4 == 3) {
                an = LMMP_MAX(3, n / 10);
                bn = n;
            }
            mp_ptr ap = alloc_limbs(an);
            mp_ptr bp = alloc_limbs(bn);
            mp_ptr g = alloc_limbs(LMMP_MIN(an, bn));
            random_norm_limbs(ap, an, &seed);
            random_norm_limbs(bp, bn, &seed);
            ap[0] |= 1;
            bp[0] |= 1;

            int jl = lmmp_jacobi_lehmer_(ap, an, bp, bn);
            int jh = lmmp_jacobi_hgcd_(ap, an, bp, bn);
            int jd = lmmp_jacobi_(ap, an, bp, bn);
            TEST_CHECK_EQ(jl, jh);
            TEST_CHECK_EQ(jl, jd);

            // 奇多 limb 互反律
            int jba = lmmp_jacobi_(bp, bn, ap, an);
            mp_size_t gn = lmmp_gcd_(g, ap, an, bp, bn);
            if (gn == 1 && g[0] == 1) {
                int flip = ((ap[0] & 3) == 3 && (bp[0] & 3) == 3) ? -1 : 1;
                TEST_CHECK_EQ(jd * jba, flip);
            } else {
                TEST_CHECK_EQ(jd, 0);
                TEST_CHECK_EQ(jba, 0);
            }

            lmmp_free(ap);
            lmmp_free(bp);
            lmmp_free(g);
        }
    }

    // 2. 分母积性（多个单 limb 奇因子连乘构造大 b）+ 分子积性 + 周期性 + 平方律 + 2^k
    const mp_size_t factor_counts[] = {4, 20, 70, 140};
    for (size_t fi = 0; fi < ARRAY_SIZE(factor_counts); ++fi) {
        mp_size_t nf = factor_counts[fi];
        mp_ptr factors = alloc_limbs(nf);
        mp_ptr bp = alloc_limbs(nf + 1);
        mp_ptr tmp = alloc_limbs(nf + 1);
        bp[0] = 1;
        mp_size_t bn = 1;
        for (mp_size_t i = 0; i < nf; ++i) {
            mp_limb_t f = xorshift64(&seed) | 1;
            if (f == 1) f = 3;
            factors[i] = f;
            mp_limb_t cy = lmmp_mul_1_(tmp, bp, bn, f);
            if (cy != 0) tmp[bn++] = cy;
            lmmp_copy(bp, tmp, bn);
        }

        mp_size_t an = bn + 5;
        mp_ptr a1 = alloc_limbs(an);
        mp_ptr a2 = alloc_limbs(an);
        mp_ptr prod = alloc_limbs(2 * an);
        mp_ptr sq = alloc_limbs(2 * an);
        mp_ptr sum = alloc_limbs(an + bn + 1);

        random_norm_limbs(a1, an, &seed);
        random_norm_limbs(a2, an, &seed);

        int expect_prod = 1;
        for (mp_size_t i = 0; i < nf; ++i) {
            expect_prod *= lmmp_jacobi_1_(a1, an, factors[i]);
            if (expect_prod == 0) break;
        }
        int j_a1 = lmmp_jacobi_(a1, an, bp, bn);
        TEST_CHECK_EQ(j_a1, expect_prod);
        TEST_CHECK_EQ(lmmp_jacobi_lehmer_(a1, an, bp, bn), expect_prod);
        TEST_CHECK_EQ(lmmp_jacobi_hgcd_(a1, an, bp, bn), expect_prod);

        // 分子积性 (a1 * a2 | b) == (a1 | b) * (a2 | b)
        lmmp_mul_(prod, a1, an, a2, an);
        mp_size_t pn = norm_limbs(prod, 2 * an);
        TEST_CHECK_EQ(lmmp_jacobi_(prod, pn, bp, bn), j_a1 * lmmp_jacobi_(a2, an, bp, bn));

        // 周期性 (a1 + k * b | b) == (a1 | b)
        mp_limb_t k = xorshift64(&seed) | 1;
        mp_limb_t cy = lmmp_mul_1_(tmp, bp, bn, k);
        mp_size_t kn = bn;
        if (cy != 0) tmp[kn++] = cy;
        mp_size_t sn = (an >= kn) ? an : kn;
        cy = (an >= kn) ? lmmp_add_(sum, a1, an, tmp, kn) : lmmp_add_(sum, tmp, kn, a1, an);
        if (cy != 0) sum[sn++] = cy;
        TEST_CHECK_EQ(lmmp_jacobi_(sum, sn, bp, bn), j_a1);

        // 平方律 (a1^2 | b) == (gcd(a1, b) == 1 ? 1 : 0)
        lmmp_sqr_(sq, a1, an);
        mp_size_t sqn = norm_limbs(sq, 2 * an);
        TEST_CHECK_EQ(lmmp_jacobi_(sq, sqn, bp, bn), (j_a1 == 0) ? 0 : 1);

        // 2^k 补充律
        mp_size_t p2n = bn + 2;
        mp_ptr p2 = alloc_limbs(p2n);
        lmmp_zero(p2, p2n);
        int bit = (int)(xorshift64(&seed) % 64);
        p2[p2n - 1] = (mp_limb_t)1 << bit;
        TEST_CHECK_EQ(lmmp_jacobi_(p2, p2n, bp, bn), (bit & 1) ? supp_2_sign(bp[0]) : 1);

        lmmp_free(p2);
        lmmp_free(sum);
        lmmp_free(sq);
        lmmp_free(prod);
        lmmp_free(a2);
        lmmp_free(a1);
        lmmp_free(tmp);
        lmmp_free(bp);
        lmmp_free(factors);
    }

    // 3. 梅森素数 M_521 与 M_1279 上的 Euler 判别交叉验证
    const mp_limb_t mers_exp[] = {521, 1279};
    for (size_t mi = 0; mi < ARRAY_SIZE(mers_exp); ++mi) {
        mp_limb_t p_exp = mers_exp[mi];
        mp_size_t pn = (mp_size_t)((p_exp + 63) / 64);
        mp_ptr p = alloc_limbs(pn);
        mp_ptr pm1h = alloc_limbs(pn);
        mp_ptr a = alloc_limbs(pn);
        mp_ptr pw = alloc_limbs(pn);
        lmmp_zero(p, pn);
        for (mp_size_t i = 0; i < pn - 1; ++i) p[i] = LIMB_MAX;
        mp_limb_t rem_bits = p_exp - (mp_limb_t)(pn - 1) * 64;
        p[pn - 1] = (rem_bits == 64) ? LIMB_MAX : (((mp_limb_t)1 << rem_bits) - 1);
        lmmp_shr_(pm1h, p, pn, 1);
        mp_size_t en = norm_limbs(pm1h, pn);

        for (int iter = 0; iter < 12; ++iter) {
            random_norm_limbs(a, pn, &seed);
            a[pn - 1] &= p[pn - 1];
            if (a[pn - 1] == p[pn - 1] && lmmp_cmp_(a, p, pn) >= 0) a[pn - 1] >>= 1;
            mp_size_t an = norm_limbs(a, pn);
            if (an == 0) continue;
            mp_ptr a_pad = alloc_limbs(pn);
            lmmp_zero(a_pad, pn);
            lmmp_copy(a_pad, a, an);
            lmmp_powmod_odd_(pw, a_pad, pm1h, en, p, pn);
            int expect = (pw[0] == 1 && lmmp_zero_q_(pw + 1, pn - 1)) ? 1 : -1;
            TEST_CHECK_EQ(lmmp_jacobi_(a, an, p, pn), expect);
            TEST_CHECK_EQ(lmmp_jacobi_lehmer_(a, an, p, pn), expect);
            TEST_CHECK_EQ(lmmp_jacobi_hgcd_(a, an, p, pn), expect);
            lmmp_free(a_pad);
        }
        lmmp_free(pw);
        lmmp_free(a);
        lmmp_free(pm1h);
        lmmp_free(p);
    }
}

TEST_CASE("numth/jacobi", jacobi_adversarial_directed) {
    u64 seed = 0x9e3779b97f4a7c15ull;

    // 1. 大公因子（非互素，触发各路径归零返回 0）
    const mp_size_t g_sizes[] = {3, 40, 150};
    for (size_t gi = 0; gi < ARRAY_SIZE(g_sizes); ++gi) {
        mp_size_t gn = g_sizes[gi];
        mp_ptr g = alloc_limbs(gn);
        mp_ptr x = alloc_limbs(gn);
        mp_ptr y = alloc_limbs(gn);
        mp_ptr a = alloc_limbs(2 * gn);
        mp_ptr b = alloc_limbs(2 * gn);
        random_norm_limbs(g, gn, &seed);
        random_norm_limbs(x, gn, &seed);
        random_norm_limbs(y, gn, &seed);
        g[0] |= 1;
        y[0] |= 1;
        lmmp_mul_(a, g, gn, x, gn);
        lmmp_mul_(b, g, gn, y, gn);
        mp_size_t an = norm_limbs(a, 2 * gn);
        mp_size_t bn = norm_limbs(b, 2 * gn);
        TEST_CHECK_EQ(lmmp_jacobi_lehmer_(a, an, b, bn), 0);
        TEST_CHECK_EQ(lmmp_jacobi_hgcd_(a, an, b, bn), 0);
        TEST_CHECK_EQ(lmmp_jacobi_(a, an, b, bn), 0);
        lmmp_free(b);
        lmmp_free(a);
        lmmp_free(y);
        lmmp_free(x);
        lmmp_free(g);
    }

    // 2. Fibonacci 最坏连分数（压测 HGCD 回滚与部分除法 E(q)）
    const mp_limb_t fib_idx[] = {500, 3000, 9000};
    for (size_t fi = 0; fi < ARRAY_SIZE(fib_idx); ++fi) {
        mp_size_t fsz = lmmp_fibonacci_size_(fib_idx[fi]);
        mp_ptr f1 = alloc_limbs(fsz);
        mp_ptr f2 = alloc_limbs(fsz);
        mp_size_t fn1 = lmmp_fibonacci2_(f1, f2, fsz, fib_idx[fi]);
        mp_size_t fn2 = norm_limbs(f2, fn1);
        // 保证至少一方（分母）为奇数：F_n 与 F_{n-1} 至多一方为偶，若 f2 偶则取 f1 为分母
        if ((f2[0] & 1) == 1) {
            TEST_CHECK_EQ(lmmp_jacobi_lehmer_(f1, fn1, f2, fn2),
                          lmmp_jacobi_hgcd_(f1, fn1, f2, fn2));
        } else {
            TEST_CHECK_EQ(lmmp_jacobi_lehmer_(f2, fn2, f1, fn1),
                          lmmp_jacobi_hgcd_(f2, fn2, f1, fn1));
        }
        lmmp_free(f2);
        lmmp_free(f1);
    }

    // 3. 构造大商 + b ≡ 2 (mod 4) 的余类定向测试（覆盖 q mod 4 = 0,1,2,3）
    {
        mp_size_t bn = 80;
        mp_ptr b = alloc_limbs(bn);
        mp_ptr r = alloc_limbs(bn);
        mp_ptr a = alloc_limbs(bn + 2);
        mp_ptr qbuf = alloc_limbs(bn + 2);
        random_norm_limbs(b, bn, &seed);
        b[0] = (b[0] & ~(mp_limb_t)3) | 1; /* b ≡ 1 (mod 4) */
        random_norm_limbs(r, 3, &seed);
        r[0] = (r[0] & ~(mp_limb_t)3) | 2; /* r ≡ 2 (mod 4)，一步后分母成为 ≡ 2 (mod 4) */

        for (mp_limb_t q0 = 1; q0 <= 4; ++q0) {
            mp_limb_t q[2] = {q0, 1}; /* 大商 2^64 + q0，触发除法回退 */
            lmmp_mul_(qbuf, b, bn, q, 2);
            mp_size_t qbn = norm_limbs(qbuf, bn + 2);
            mp_limb_t cy = lmmp_add_(a, qbuf, qbn, r, 3);
            mp_size_t an = qbn;
            if (cy != 0) a[an++] = cy;
            TEST_CHECK_EQ(lmmp_jacobi_lehmer_(a, an, b, bn), lmmp_jacobi_hgcd_(a, an, b, bn));
        }
        lmmp_free(qbuf);
        lmmp_free(a);
        lmmp_free(r);
        lmmp_free(b);
    }

#ifdef NDEBUG
    // 4. Release 大尺寸测试：覆盖 lmmp_hgcd_apply_mod_（含缓存与 appr 模式）
    {
        mp_size_t n = HGCD_MODMUL_THRESHOLD + 64;
        mp_ptr ap = alloc_limbs(n);
        mp_ptr bp = alloc_limbs(n);
        mp_ptr g = alloc_limbs(n);
        random_norm_limbs(ap, n, &seed);
        random_norm_limbs(bp, n, &seed);
        ap[0] |= 1;
        bp[0] |= 1;
        int jab = lmmp_jacobi_hgcd_(ap, n, bp, n);
        int jba = lmmp_jacobi_hgcd_(bp, n, ap, n);
        mp_size_t gn = lmmp_gcd_(g, ap, n, bp, n);
        if (gn == 1 && g[0] == 1) {
            int flip = ((ap[0] & 3) == 3 && (bp[0] & 3) == 3) ? -1 : 1;
            TEST_CHECK_EQ(jab * jba, flip);
        } else {
            TEST_CHECK_EQ(jab, 0);
            TEST_CHECK_EQ(jba, 0);
        }
        lmmp_free(g);
        lmmp_free(bp);
        lmmp_free(ap);
    }
#endif
}

void test_jacobi(void) {
    TEST_RUN("numth/jacobi", jacobi_11_exhaustive_small);
    TEST_RUN("numth/jacobi", jacobi_11_identities_and_boundaries);
    TEST_RUN("numth/jacobi", jacobi_22_shapes_and_cross);
    TEST_RUN("numth/jacobi", jacobi_1_multi_limb);
    TEST_RUN("numth/jacobi", jacobi_small_num_and_2);
    TEST_RUN("numth/jacobi", jacobi_multi_denominator);
    TEST_RUN("numth/jacobi", jacobi_multi_cross_and_identities);
    TEST_RUN("numth/jacobi", jacobi_adversarial_directed);
}
