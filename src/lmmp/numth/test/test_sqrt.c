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

/* sqrt 家族验证（无 BigInt oracle；cbrt 见 test_numth_cbrt.cpp）：
   1. floor 恒等式：r² ≤ n < (r+1)²（(r+1)^2 经库 sqr 重建），余数恒等式
      n == r^2 + rem（库加重建）
   2. 标量档（u64）：isqrt 二分参考（64 位内）
   3. 入口互比：sqrt_1/2/3/4、sqrt_divide_（强制分治）、sqrt_newton_、
      sqrt_ 生产入口彼此一致；完全平方构造（sqr 后 ±1）命中精确语义
   4. 逆根语义：invsqrt 下近似区间 [I-1, I]（参照经 div_+sqrt_ 库链构造）
   5. perfsqr：完全平方必过过滤器、sqrtrem 余数为零判据一致
   6. 牛顿梅森残差链：na 跨越 MULMID_MODM_THRESHOLD 的大形状上 sqrt_newton_
      属于 {floor, floor+1}（此前各档 na 最多 33，从未触达梅森分支）
*/

#include <string.h>

#include "cases.h"
#include "impl/mul_plan.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "numth/bsqrt.h"
#include "support/lmmp_test_utils.h"


// u64 isqrt 简单参考（二分，64 位内）
static u64 isqrt_u64(u64 x) {
    if (x == 0) return 0;
    u64 lo = 1, hi = 0xffffffffull;
    while (lo < hi) {
        u64 mid = lo + (hi - lo + 1) / 2;
        // mid*mid <= x ？mid <= 2^32-1 ⟹ mid*mid 不溢出
        if (mid <= x / mid) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

// r² ≤ n < (r+1)²（r 为 [rs,rn]）。sqr_ 契约 sep(dst,numa)：独立缓冲；
// 长度取写入长度（mul/sqr 恒写满 na+nb/2na），比较走归一化 mpn_cmp。
static bool sqrt_floor_ok(const mp_limb_t* r, mp_size_t rn, const mp_limb_t* n, mp_size_t na) {
    mp_ptr r2 = alloc_limbs(2 * rn);
    mp_ptr rp1 = alloc_limbs(rn + 2);
    mp_ptr p1 = alloc_limbs(2 * rn + 4);
    lmmp_sqr_(r2, r, rn);                       // r^2
    lmmp_zero(rp1, rn + 2);
    memcpy(rp1, r, (size_t)rn * 8);
    add_small_inplace(rp1, rn + 2, 1);          // r+1
    mp_size_t r1n = norm_len(rp1, rn + 2);
    if (r1n == 0) r1n = 1;
    lmmp_sqr_(p1, rp1, r1n);                    // (r+1)^2（独立缓冲）
    bool ok = mpn_cmp(r2, 2 * rn, n, na) <= 0 && mpn_cmp(n, na, p1, 2 * r1n) < 0;
    lmmp_free(r2);
    lmmp_free(rp1);
    lmmp_free(p1);
    return ok;
}

// n == r^2 + rem（sqrtrem 余数恒等式）
static bool rem_sum_ok(const mp_limb_t* r, mp_size_t rn, const mp_limb_t* rem, mp_size_t remlen,
                const mp_limb_t* n, mp_size_t na, mp_size_t mx) {
    mp_ptr sq = alloc_limbs(2 * rn + 2), sum = alloc_limbs(mx);
    lmmp_sqr_(sq, r, rn);
    pad_add(sq, 2 * rn, rem, remlen, mx, sum);
    bool ok = mpn_eq(sum, mx, n, na);
    lmmp_free(sq);
    lmmp_free(sum);
    return ok;
}

TEST_CASE("numth/sqrt", sqrt_ulong_sqrt_1_sqrt_2) {
    u64 seed = 0x0bad1dea0bad2deaull;
    for (int i = 0; i < 2000; ++i) {
        u64 x = xorshift64(&seed);
        TEST_CHECK_EQ(lmmp_sqrt_ulong_(x), isqrt_u64(x));
        // sqrt_1 契约域 x >= B/4：强制顶两位置后随机
        u64 x1 = x | ((u64)3 << 62);
        mp_ptr r1 = alloc_limbs(1);
        mp_limb_t s = lmmp_sqrt_1_(r1, x1);
        TEST_CHECK_MSG(s == isqrt_u64(x1) && r1[0] == x1 - s * s, "sqrt_1 floor+rem");
        lmmp_free(r1);
    }
    // 写死角点与 IEEE-754 double 舍入边界（2^k 附近及 2^32-1 附近平方 ±1）
    TEST_CHECK_EQ(lmmp_sqrt_ulong_(0), 0u);
    TEST_CHECK_EQ(lmmp_sqrt_ulong_(1), 1u);
    TEST_CHECK_EQ(lmmp_sqrt_ulong_(3), 1u);
    TEST_CHECK_EQ(lmmp_sqrt_ulong_(4), 2u);
    TEST_CHECK_EQ(lmmp_sqrt_ulong_(UINT64_MAX), 0xffffffffull);
    for (int k = 1; k <= 31; ++k) {
        u64 base = (u64)1 << k;
        for (int d = -16; d <= 16; ++d) {
            if (d < 0 && base < (u64)(-d)) continue;
            u64 r = (d >= 0) ? (base + (u64)d) : (base - (u64)(-d));
            if (r >= ((u64)1 << 32)) continue;
            u64 sq = r * r;
            if (sq > 0) TEST_CHECK_EQ(lmmp_sqrt_ulong_(sq - 1), r - 1);
            TEST_CHECK_EQ(lmmp_sqrt_ulong_(sq), r);
            if (r > 0 && sq < UINT64_MAX) TEST_CHECK_EQ(lmmp_sqrt_ulong_(sq + 1), r);
        }
    }
    for (u64 r = 0xffffffffull - 256; r <= 0xffffffffull; ++r) {
        u64 sq = r * r;
        TEST_CHECK_EQ(lmmp_sqrt_ulong_(sq - 1), r - 1);
        TEST_CHECK_EQ(lmmp_sqrt_ulong_(sq), r);
        TEST_CHECK_EQ(lmmp_sqrt_ulong_(sq + 1), r);
        if (r == 0xffffffffull) break;
    }
    {
        mp_ptr r1 = alloc_limbs(1);
        u64 m = UINT64_MAX;
        TEST_CHECK_MSG(lmmp_sqrt_1_(r1, m) == 0xffffffffull, "sqrt_1 max");
        // (2^32-1)^2 = 2^64 - 2^33 + 1 → rem = m - s²
        TEST_CHECK_MSG(r1[0] == m - 0xffffffffull * 0xffffffffull, "sqrt_1 max rem");
        lmmp_free(r1);
    }
    // sqrt_2：随机双 limb（顶 limb >= B/4）
    for (int i = 0; i < 500; ++i) {
        mp_ptr x = alloc_limbs(2), r2 = alloc_limbs(2);
        random_limbs(x, 2, &seed);
        x[1] |= (u64)1 << 62;
        mp_limb_t s = lmmp_sqrt_2_(r2, x);
        // 契约 x >= B^2/4 ⟹ s >= 2^63；x < B^2 ⟹ s < B
        TEST_CHECK_MSG(s >= (1ull << 63), "sqrt_2 range");
        // (s+1)^2 > x >= s^2（mullh 全积比较；s 顶值时 (s+1)^2 = B^2 > x 恒真）
        mp_limb_t p[2], q[2];
        lmmp_mullh_(s, s, p);
        bool ok = lmmp_cmp_(p, x, 2) <= 0;
        if (ok) {
            if (s == UINT64_MAX) ok = true;
            else {
                lmmp_mullh_(s + 1, s + 1, q);
                ok = lmmp_cmp_(x, q, 2) < 0;
            }
        }
        TEST_CHECK_MSG(ok, "sqrt_2 floor identity");
        // 余数 = x - s^2（借位减后与 sqrt_2 写出的余数一致）
        lmmp_sub_n_(p, x, p, 2);
        TEST_CHECK_MSG(memcmp(p, r2, 16) == 0, "sqrt_2 rem value");
        lmmp_free(x);
        lmmp_free(r2);
    }
}

TEST_CASE("numth/sqrt", sqrt_3_sqrt_4_and_divide) {
    u64 seed = 0x2d7a3f1b9e5c8247ull;
    for (int shape = 0; shape < 3; ++shape) {
        const mp_size_t ns_values[] = {2, 4, 8};
        for (size_t ns_index = 0; ns_index < ARRAY_SIZE(ns_values); ++ns_index) {
            mp_size_t ns = ns_values[ns_index];  // 输入 2*ns limbs
            for (int iter = 0; iter < 4; ++iter) {
                mp_size_t na = 2 * ns;
                mp_ptr numa = alloc_limbs(na), numa2 = alloc_limbs(na),
                       dst = alloc_limbs(ns),
                       t1 = alloc_limbs(2 * ns + 2), t2 = alloc_limbs(2 * ns + 2);
                random_limbs(numa, na, &seed);
                if (shape == 1) {  // 完全平方：numa = t^2（t 顶两位置 1 保证
                    // t^2 顶 >= B/4 契约，构造后不得再改 numa）
                    mp_ptr tt = alloc_limbs(ns);
                    random_limbs(tt, ns, &seed);
                    tt[ns - 1] |= (u64)3 << 62;
                    lmmp_sqr_(numa, tt, ns);
                    lmmp_free(tt);
                } else if (shape == 2) {  // t^2 - 1
                    mp_ptr tt = alloc_limbs(ns);
                    random_limbs(tt, ns, &seed);
                    tt[ns - 1] |= (u64)3 << 62;
                    lmmp_sqr_(numa, tt, ns);
                    sub_small_inplace(numa, na, 1);
                    lmmp_free(tt);
                }
                memcpy(numa2, numa, (size_t)na * 8);

                lmmp_sqrt_divide_(dst, numa2, ns, t1, 1);  // 余数在 [numa2, ns+1]
                TEST_CHECK_MSG(sqrt_floor_ok(dst, ns, numa, na), "sqrt_divide floor");
                if (shape == 1)
                    TEST_CHECK_MSG(norm_len(numa2, ns) == 0, "perfect square rem 0");
                else
                    TEST_CHECK_MSG(norm_len(numa2, ns) > 0, "non-square rem > 0");
                // 余数恒等式 n == s² + rem
                TEST_CHECK_MSG(
                    rem_sum_ok(dst, ns, numa2, ns + 1, numa, na, 2 * ns + 4),
                    "sqrt_divide n == s^2 + rem");
                lmmp_free(numa); lmmp_free(numa2); lmmp_free(dst);
                lmmp_free(t1); lmmp_free(t2);
            }
        }
    }

    // sqrt_3_ / sqrt_4_ 特化直调：3/4 limb 输入，floor 恒等式 + 余数
    u64 seed34 = 0x34c0ffee34c0ffeeull;
    const mp_size_t na_values[] = {3, 4};
    for (size_t na_index = 0; na_index < ARRAY_SIZE(na_values); ++na_index) {
        mp_size_t na = na_values[na_index];
        for (int iter = 0; iter < 8; ++iter) {
            mp_ptr numa = alloc_limbs(na), dsts = alloc_limbs(2), dstr = alloc_limbs(4),
                   t1 = alloc_limbs(8), t2 = alloc_limbs(8);
            random_limbs(numa, na, &seed34);
            numa[na - 1] |= (u64)1 << 62;
            if (na == 3) lmmp_sqrt_3_(dsts, dstr, numa);
            else lmmp_sqrt_4_(dsts, dstr, numa);
            TEST_CHECK_MSG(sqrt_floor_ok(dsts, 2, numa, na), "sqrt_3/4 floor");
            TEST_CHECK_MSG(rem_sum_ok(dsts, 2, dstr, 3, numa, na, 12), "sqrt_3/4 rem identity");
            lmmp_free(numa); lmmp_free(dsts); lmmp_free(dstr); lmmp_free(t1); lmmp_free(t2);
        }
    }
}

TEST_CASE("numth/sqrt", sqrt_dispatcher_fractional) {
    // 生产入口 lmmp_sqrt_（nf=0 精确 floor；nf>0 [floor|round]）与强制分治互比；
    // 完全平方族（库 sqr 构造）在任意 nf 下必须精确命中 t（floor==round）
    u64 seed = 0x77aa55cc33ee1199ull;
    const mp_size_t na_values[] = {1, 2, 3, 5, 8, 16, 33};
    for (size_t na_index = 0; na_index < ARRAY_SIZE(na_values); ++na_index) {
        mp_size_t na = na_values[na_index];
        for (int family = 0; family < 3; ++family) {
            bool constructed_square = false;  // 偶数长度才可构造 t^2 恰 na limb
            mp_ptr numa = alloc_limbs(na);
            mp_ptr tt = alloc_limbs(na / 2 + 1);
            if (family == 0 || (na & 1) == 1) {
                random_limbs(numa, na, &seed);
            } else {
                // t^2 / t^2-1（库 sqr 构造；偶数长度才恰为 na limb）
                random_limbs(tt, na / 2, &seed);
                lmmp_sqr_(numa, tt, na / 2);
                if (family == 1) constructed_square = true;
                if (family == 2) sub_small_inplace(numa, na, 1);
            }
            if (norm_len(numa, na) == 0) numa[0] = 1;
            if (numa[na - 1] == 0) numa[na - 1] = 1;  // 契约 numa[na-1]!=0

            const mp_size_t nf_values[] = {0, 2, 7};
            for (size_t nf_index = 0; nf_index < ARRAY_SIZE(nf_values); ++nf_index) {
                mp_size_t nf = nf_values[nf_index];
                mp_size_t ns = nf + na / 2 + 1;
                mp_ptr ref = alloc_limbs(ns + 2), rem = alloc_limbs(ns + 2), dst = alloc_limbs(ns + 2);
                lmmp_sqrt_(ref, rem, numa, na, nf);  // 精确 sqrtrem 参考
                {  // 余数界 rem < 2*root+1（(s+1)^2 = s^2+2s+1）
                    mp_ptr two_s = alloc_limbs(ns + 2);
                    lmmp_zero(two_s, ns + 2);
                    memcpy(two_s, ref, (size_t)ns * 8);
                    lmmp_add_n_(two_s, two_s, two_s, ns + 2);  // 2s（零垫域内翻倍）
                    add_small_inplace(two_s, ns + 2, 1);
                    TEST_CHECK_MSG(mpn_cmp(rem, ns, two_s, ns + 2) < 0, "sqrt_ rem < 2s+1");
                    lmmp_free(two_s);
                }
                // floor 恒等式：ref² ≤ numa*B^(2nf) < (ref+1)²
                {
                    mp_ptr sq = alloc_limbs(2 * ns + 2), rp1 = alloc_limbs(ns + 2),
                            big = alloc_limbs(na + 2 * nf + 2), t1 = alloc_limbs(2 * ns + 4),
                            t2 = alloc_limbs(2 * ns + 4);
                    mp_size_t rn = norm_len(ref, ns);
                    lmmp_sqr_(sq, ref, rn);
                    lmmp_zero(rp1, ns + 2);
                    memcpy(rp1, ref, (size_t)rn * 8);
                    add_small_inplace(rp1, ns + 2, 1);
                    mp_size_t r1n = norm_len(rp1, ns + 2);
                    lmmp_sqr_(t2, rp1, r1n);
                    // big = numa * B^(2nf)
                    lmmp_zero(big, na + 2 * nf + 2);
                    memcpy(big + 2 * nf, numa, (size_t)na * 8);
                    TEST_CHECK_MSG(mpn_cmp(sq, 2 * rn, big, na + 2 * nf) <= 0 &&
                                       mpn_cmp(big, na + 2 * nf, t2, 2 * r1n) < 0,
                                   "sqrt_ floor identity");
                    // 余数恒等式：big == ref² + rem
                    mp_ptr sum = alloc_limbs(2 * ns + 4);
                    pad_add(sq, 2 * rn, rem, ns, 2 * ns + 4, sum);
                    TEST_CHECK_MSG(mpn_eq(sum, 2 * ns + 4, big, na + 2 * nf),
                                   "sqrt_ n == s^2 + rem");
                    lmmp_free(sq); lmmp_free(rp1); lmmp_free(big);
                    lmmp_free(t1); lmmp_free(t2); lmmp_free(sum);
                }
                // dstr=NULL 路径与带余数同值
                lmmp_sqrt_(dst, NULL, numa, na, nf);
                TEST_CHECK_MSG(memcmp(dst, ref, (size_t)ns * 8) == 0, "sqrt_ null rem");
                // nf>=2：sqrt_newton_ ∈ {floor, floor+1}；完全平方必须精确
                if (nf >= 2) {
                    mp_ptr nw = alloc_limbs(ns + 2);
                    lmmp_sqrt_newton_(nw, numa, na, nf);
                    bool ok = memcmp(nw, ref, (size_t)ns * 8) == 0;
                    if (!ok) {  // 允许恰 +1（round 语义；完全平方除外）
                        mp_ptr rp1 = alloc_limbs(ns + 2);
                        lmmp_zero(rp1, ns + 2);
                        memcpy(rp1, ref, (size_t)ns * 8);
                        add_small_inplace(rp1, ns + 2, 1);
                        ok = memcmp(nw, rp1, (size_t)ns * 8) == 0;
                        lmmp_free(rp1);
                    }
                    bool must_exact = constructed_square;
                    if (must_exact) TEST_CHECK_MSG(memcmp(nw, ref, (size_t)ns * 8) == 0,
                                                   "newton perfect square exact");
                    else TEST_CHECK_MSG(ok, "newton in {floor, floor+1}");
                    lmmp_free(nw);
                }
                lmmp_free(ref); lmmp_free(rem); lmmp_free(dst);
            }
            lmmp_free(numa);
            lmmp_free(tt);
        }
    }
}

TEST_CASE("numth/sqrt", invsqrt_newton_semantics) {
    // I-1 <= ir <= I（绝不高估）；I 经 div_+sqrt_ 库链构造
    u64 seed = 0x5eed1dea5eed1deaull;
    const mp_size_t na_values[] = {1, 3, 8};
    for (size_t na_index = 0; na_index < ARRAY_SIZE(na_values); ++na_index) {
        mp_size_t na = na_values[na_index];
        const mp_size_t ns_values[] = {4, 8};
        for (size_t ns_index = 0; ns_index < ARRAY_SIZE(ns_values); ++ns_index) {
            mp_size_t ns = ns_values[ns_index];
            if (ns == na) continue;
            mp_ptr a = alloc_limbs(na), dstis = alloc_limbs(ns + 2), isq = alloc_limbs(ns + 2),
                   nb = alloc_limbs(2 * ns + na + 4), q = alloc_limbs(2 * ns + 4);
            for (int f = 0; f < 4; ++f) {
                lmmp_zero(a, na);
                if (f < 2) {
                    random_limbs(a, na, &seed);
                    a[na - 1] |= (u64)1 << 61;
                } else if (f == 2) {
                    a[na - 1] = 0x4000000000000000ull;  // a = B^na/4 边界
                } else {
                    for (mp_size_t i = 0; i < na; ++i) a[i] = ~(u64)0;  // B^na-1
                }
                lmmp_zero(dstis, ns + 2);
                lmmp_invsqrt_newton_(dstis, ns, a, na);
                TEST_CHECK_MSG(dstis[ns] == 1, "invsqrt top limb == 1");
                // I 参照：ns>=na 时 I = floor(sqrt(B^(2ns+na)/a))；
                // ns<na 时语义不同（仅用 a 的最高 ns limb，结果量纲差
                // B^((ns-na)/2)）：改为 floor(sqrt(B^(3ns)/a_top))
                mp_size_t e, adiv;
                const mp_limb_t* ap;
                if (ns >= na) {
                    e = 2 * ns + na;
                    ap = a;
                    adiv = na;
                } else {
                    e = 3 * ns;
                    ap = a + (na - ns);
                    adiv = ns;
                }
                mp_size_t L = e + 1;
                lmmp_zero(nb, L);
                nb[L - 1] = 1;
                lmmp_div_(q, NULL, nb, L, ap, adiv);
                mp_size_t ql = L - adiv + 1;
                while (ql > 1 && q[ql - 1] == 0) --ql;
                lmmp_zero(isq, ns + 2);  // 根短于 ns+1 时高位不得混入垃圾
                lmmp_sqrt_(isq, NULL, q, ql, 0);
                // ir ∈ {I-1, I}（等长 ns+1 比较）
                mp_ptr im1 = alloc_limbs(ns + 2);
                lmmp_zero(im1, ns + 2);
                memcpy(im1, isq, (size_t)(ns + 1) * 8);
                sub_small_inplace(im1, ns + 2, 1);
                bool ok = memcmp(dstis, isq, (size_t)(ns + 1) * 8) == 0 ||
                          memcmp(dstis, im1, (size_t)(ns + 1) * 8) == 0;
                TEST_CHECK_MSG(ok, "invsqrt in {I-1, I}");
                lmmp_free(im1);
            }
            lmmp_free(a); lmmp_free(dstis); lmmp_free(isq); lmmp_free(nb); lmmp_free(q);
        }
    }
}

TEST_CASE("numth/perfsqr", perfsqr_ulong_2_and_n) {
    u64 seed = 0x1deafbee1deafbeeull;
    // 1. lmmp_perfsqr_ulong_ 与 lmmp_perfsqr_root_(NULL, ..., 1)：含 0、2^k 舍入边界与 2^32-1 边界
    TEST_CHECK_MSG(lmmp_perfsqr_ulong_(0ULL), "perfsqr_ulong(0) true");
    {
        const mp_limb_t sq1[] = {1ULL, 4ULL, 16ULL, 64ULL, 1ULL << 62, 0xFFFFFFFE00000001ULL};
        for (size_t i = 0; i < ARRAY_SIZE(sq1); ++i) {
            TEST_CHECK_MSG(lmmp_perfsqr_ulong_(sq1[i]), "perfsqr_ulong edge square true");
            TEST_CHECK_MSG(lmmp_perfsqr_root_(NULL, &sq1[i], 1), "perfsqr_root n=1 edge square true");
        }
        const mp_limb_t ns1[] = {2ULL, 3ULL, 8ULL, 32ULL, 80ULL, 1ULL << 63, 3ULL << 62,
                                 0xFFFFFFFE00000000ULL, 0xFFFFFFFE00000002ULL, LIMB_MAX};
        for (size_t i = 0; i < ARRAY_SIZE(ns1); ++i) {
            TEST_CHECK_MSG(!lmmp_perfsqr_ulong_(ns1[i]), "perfsqr_ulong edge non-square false");
            TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, &ns1[i], 1), "perfsqr_root n=1 edge non-square false");
        }
        for (int k = 1; k <= 31; ++k) {
            u64 base = (u64)1 << k;
            for (int d = -16; d <= 16; ++d) {
                if (d < 0 && base < (u64)(-d)) continue;
                u64 r = (d >= 0) ? (base + (u64)d) : (base - (u64)(-d));
                if (r >= ((u64)1 << 32)) continue;
                u64 sq = r * r;
                TEST_CHECK_MSG(lmmp_perfsqr_ulong_(sq), "perfsqr_ulong 2^k boundary square true");
                if (sq > 1) TEST_CHECK_MSG(!lmmp_perfsqr_ulong_(sq - 1), "perfsqr_ulong 2^k boundary sq-1 false");
                if (sq < UINT64_MAX && r > 0) TEST_CHECK_MSG(!lmmp_perfsqr_ulong_(sq + 1), "perfsqr_ulong 2^k boundary sq+1 false");
            }
        }
    }
    for (int i = 0; i < 200; ++i) {
        u64 r = 1 + (xorshift64(&seed) & 0xffffffffull);  // r <= 2^32-1 ⟹ r² < B
        u64 sq = r * r;
        TEST_CHECK_MSG(lmmp_perfsqr_ulong_(sq), "perfsqr_ulong square true");
        TEST_CHECK_MSG(lmmp_perfsqr_root_(NULL, &sq, 1), "perfsqr_root n=1 square true");
        if (sq > 1) {
            u64 m1 = sq - 1;
            TEST_CHECK_MSG(!lmmp_perfsqr_ulong_(m1), "perfsqr_ulong square-1 false");
            TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, &m1, 1), "perfsqr_root n=1 square-1 false");
        }
    }
    // 2. lmmp_perfsqr_2_(lo, hi)（hi > 0）与 n=3 跨 limb 2-adic 边界
    {
        const mp_limb_t sq2[][2] = {
            {0ULL, 1ULL},         // 2^64
            {0ULL, 4ULL},         // 2^66
            {1ULL << 62, 2ULL},   // 9 * 2^62 = (3 * 2^31)^2
        };
        for (size_t i = 0; i < ARRAY_SIZE(sq2); ++i) {
            TEST_CHECK_MSG(lmmp_perfsqr_2_(sq2[i][0], sq2[i][1]), "perfsqr_2 2-adic square true");
            TEST_CHECK_MSG(lmmp_perfsqr_root_(NULL, sq2[i], 2), "perfsqr_root n=2 2-adic square true");
        }
        const mp_limb_t ns2[][2] = {
            {0ULL, 2ULL},         // 2^65
            {0ULL, 80ULL},        // 16*5 * 2^64
            {1ULL << 62, 1ULL},   // 5 * 2^62
            {LIMB_MAX, LIMB_MAX}, // 2^128 - 1
        };
        for (size_t i = 0; i < ARRAY_SIZE(ns2); ++i) {
            TEST_CHECK_MSG(!lmmp_perfsqr_2_(ns2[i][0], ns2[i][1]), "perfsqr_2 2-adic non-square false");
            TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, ns2[i], 2), "perfsqr_root n=2 2-adic non-square false");
        }
        // n=2 覆盖所有前导零档位的 lmmp_sqrt_2_ 路径
        for (int s = 0; s < 32; ++s) {
            mp_limb_t r = ((mp_limb_t)1 << (32 + s)) | (xorshift64(&seed) & (((mp_limb_t)1 << (32 + s)) - 1));
            mp_limb_t sq[2];
            lmmp_sqr_(sq, &r, 1);
            TEST_CHECK_MSG(sq[1] > 0 && lmmp_perfsqr_2_(sq[0], sq[1]), "perfsqr_2 all clz shifts square true");
            TEST_CHECK_MSG(lmmp_perfsqr_root_(NULL, sq, 2), "perfsqr_root n=2 all clz shifts square true");
            mp_limb_t root[2] = {0, LIMB_MAX};
            TEST_CHECK(lmmp_perfsqr_root_(root, sq, 2));
            TEST_CHECK(root[0] == r && root[1] == 0);
            if (sq[0] > 0) {
                TEST_CHECK_MSG(!lmmp_perfsqr_2_(sq[0] - 1, sq[1]), "perfsqr_2 square-1 false");
            }
        }
        const mp_limb_t sq3[][3] = {
            {0ULL, 0ULL, 1ULL},         // 2^128
            {0ULL, 1ULL << 62, 2ULL},   // 9 * 2^126，tz==62 且 bit2==0
        };
        for (size_t i = 0; i < ARRAY_SIZE(sq3); ++i) {
            TEST_CHECK_MSG(lmmp_perfsqr_root_(NULL, sq3[i], 3), "perfsqr_root n=3 2-adic square true");
        }
        const mp_limb_t ns3[][3] = {
            {0ULL, 0ULL, 2ULL},         // 2^129
            {0ULL, 1ULL << 62, 1ULL},   // 5 * 2^126，tz==62 且 bit2==1
        };
        for (size_t i = 0; i < ARRAY_SIZE(ns3); ++i) {
            TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, ns3[i], 3), "perfsqr_root n=3 2-adic non-square false");
        }
    }
    // 3. 多 limb 完全平方（跨过二级阈值 64 limb 两侧）与平方 ±1
    const mp_size_t nt_values[] = {1, 2, 5, 17, 31, 32, 33, 40};
    for (size_t nt_index = 0; nt_index < ARRAY_SIZE(nt_values); ++nt_index) {
        mp_size_t nt = nt_values[nt_index];
        for (int iter = 0; iter < 6; ++iter) {
            mp_ptr tt = alloc_limbs(nt), sq = alloc_limbs(2 * nt);
            random_limbs(tt, nt, &seed);
            if (iter & 1)
                tt[nt - 1] = (tt[nt - 1] >> 32) | 1;
            lmmp_sqr_(sq, tt, nt);
            mp_size_t sn = norm_len(sq, 2 * nt);
            TEST_CHECK_MSG(lmmp_perfsqr_root_(NULL, sq, sn), "perfsqr_root square true");
            mp_size_t cap = sn / 2 + 1;
            mp_ptr root = alloc_limbs(cap + 1);
            lmmp_fill_n(root, cap + 1, LIMB_MAX);
            TEST_CHECK(lmmp_perfsqr_root_(root, sq, sn));
            TEST_CHECK(mpn_eq(root, cap, tt, nt));
            TEST_CHECK_EQ(root[cap], LIMB_MAX);
            if (sq[0] > 1) {
                --sq[0];
                TEST_CHECK(!lmmp_perfsqr_root_(root, sq, sn));
                TEST_CHECK_EQ(root[cap], LIMB_MAX);
                ++sq[0];
            }
            lmmp_free(root);
            if (sq[0] >= 2) {
                sq[0] -= 1;
                if (norm_len(sq, sn) == sn) {
                    TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, sq, sn), "perfsqr_root square-1 false");
                }
                sq[0] += 2;
                if (sq[0] != 0) {
                    TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, sq, sn), "perfsqr_root square+1 false");
                }
                sq[0] -= 1;
            }
            lmmp_free(tt); lmmp_free(sq);
        }
    }
    // 4. 定向构造：分别穿透 2^48-1（命中 193/641）、穿透 2^192-1（命中二级 M2）、全穿透（进入终验）
    {
        const mp_limb_t m2 = 0x23127F2EC0E73B77ULL;
        const mp_size_t nt = 40;
        const mp_size_t sn = 2 * nt;  // 80 limb >= 64
        mp_ptr tt = alloc_limbs(nt), sq = alloc_limbs(sn + 2), modx = alloc_limbs(sn + 2);
        for (int iter = 0; iter < 24; ++iter) {
            random_limbs(tt, nt, &seed);
            tt[nt - 1] |= ((mp_limb_t)1 << 63);
            lmmp_sqr_(sq, tt, nt);
            // + (2^48 - 1) * B
            memcpy(modx, sq, (size_t)sn * sizeof(mp_limb_t));
            mp_limb_t cy = lmmp_add_1_(modx + 1, modx + 1, sn - 1, 0xFFFFFFFFFFFFULL);
            mp_size_t mn = sn;
            if (cy) { modx[mn++] = cy; }
            TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, modx, mn), "perfsqr_root rejects sq + (2^48-1)*B");

            // + (B^3 - 1) * B
            memcpy(modx, sq, (size_t)sn * sizeof(mp_limb_t));
            modx[sn] = 0;
            mp_limb_t cy1 = lmmp_add_1_(modx + 4, modx + 4, sn - 4, 1);
            mp_limb_t bw1 = lmmp_sub_1_(modx + 1, modx + 1, sn - 1, 1);
            (void)bw1;
            mn = sn;
            if (cy1) { modx[mn++] = cy1; }
            TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, modx, mn), "perfsqr_root rejects sq + (B^3-1)*B");

            // + M2 * (B^3 - 1) * B
            memcpy(modx, sq, (size_t)sn * sizeof(mp_limb_t));
            modx[sn] = 0;
            mp_limb_t cy2 = lmmp_add_1_(modx + 4, modx + 4, sn - 4, m2);
            mp_limb_t bw2 = lmmp_sub_1_(modx + 1, modx + 1, sn - 1, m2);
            if (cy2 >= bw2) {
                mp_limb_t dcy = cy2 - bw2;
                mn = sn;
                if (dcy) { modx[mn++] = dcy; }
                TEST_CHECK_MSG(!lmmp_perfsqr_root_(NULL, modx, mn), "perfsqr_root rejects sq + M2*(B^3-1)*B via exact check");
            }
        }
        lmmp_free(tt); lmmp_free(sq); lmmp_free(modx);
    }
    // 5. 随机非平方：perfsqr_root_(NULL, ...) 与 sqrtrem 余数判据一致
    const mp_size_t n_values[] = {1, 2, 3, 8, 20, 64, 80};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        mp_size_t n = n_values[n_index];
        for (int iter = 0; iter < 20; ++iter) {
            mp_ptr x = alloc_limbs(n), dstr = alloc_limbs(n + 2);
            random_limbs(x, n, &seed);
            bool isp = lmmp_perfsqr_root_(NULL, x, n);
            lmmp_sqrt_(dstr, NULL, x, n, 0);
            mp_size_t sn = n / 2 + 1;
            mp_ptr sq = alloc_limbs(2 * sn + 2);
            mp_size_t rn = norm_len(dstr, sn);
            lmmp_sqr_(sq, dstr, rn);
            bool rem_zero = mpn_eq(sq, 2 * rn, x, n);
            TEST_CHECK_MSG(isp == rem_zero, "perfsqr matches sqrtrem criterion");
            lmmp_free(x); lmmp_free(dstr); lmmp_free(sq);
        }
    }
}

TEST_CASE("numth/sqrt", sqrt_newton_mersenne_residual) {
    // 牛顿逆平方根的梅森残差链：层内 ir^2*an 走梅森乘法要求 naz >= MULMID_MODM_THRESHOLD，
    // na 不超过该阈值的形状从未触达。取 na 跨越阈值的几档、nf >= 2*na，sqrt_newton_ 须属于
    // {floor, floor+1}，floor 取自带余数的精确 sqrtrem 并过 floor 恒等式
    // r^2 <= numa*B^(2nf) < (r+1)^2；另以 nf >= 64*na 经生产入口 lmmp_sqrt_ 复核牛顿分派
    u64 seed = 0xb16b00b5facefeedull;
    const mp_size_t threshold = MULMID_MODM_THRESHOLD;
    const mp_size_t na_values[] = {threshold - 1, threshold, threshold + 16, 2 * threshold};
    for (size_t na_index = 0; na_index < ARRAY_SIZE(na_values); ++na_index) {
        mp_size_t na = na_values[na_index];
        const mp_size_t nf_multipliers[] = {2, 3, 64};
        mp_ptr numa = alloc_limbs(na + 1);
        random_limbs(numa, na, &seed);
        if (numa[na - 1] == 0) numa[na - 1] = 1;
        for (size_t nf_index = 0; nf_index < ARRAY_SIZE(nf_multipliers); ++nf_index) {
            // 64 倍形状只测一档（被开方数 129*na limb）
            if (nf_multipliers[nf_index] == 64 && na != na_values[1]) continue;
            mp_size_t nf = nf_multipliers[nf_index] * na, nl = na + 2 * nf, ns = nf + na / 2 + 1;
            mp_ptr ref = alloc_limbs(ns + 2), rem = alloc_limbs(ns + 2), nw = alloc_limbs(ns + 2),
                  plus = alloc_limbs(ns + 2), big = alloc_limbs(nl);
            lmmp_zero(ref, ns + 2);
            lmmp_zero(rem, ns + 2);
            lmmp_sqrt_(ref, rem, numa, na, nf);  // 精确 sqrtrem（分治路径）
            lmmp_zero(big, 2 * nf);
            memcpy(big + 2 * nf, numa, (size_t)na * 8);  // big = numa*B^(2nf)
            TEST_CHECK_MSG(sqrt_floor_ok(ref, norm_len(ref, ns), big, nl), "exact sqrtrem floor identity");
            lmmp_zero(plus, ns + 2);
            memcpy(plus, ref, (size_t)ns * 8);
            add_small_inplace(plus, ns + 2, 1);  // floor+1

            lmmp_zero(nw, ns + 2);
            lmmp_sqrt_newton_(nw, numa, na, nf);
            // 允许恰 +1（round 语义）
            bool ok = mpn_eq(nw, ns, ref, ns) || mpn_eq(nw, ns, plus, ns);
            TEST_CHECK_MSG(ok, "sqrt_newton_ in {floor, floor+1} across mersenne residual shapes");

            if (nf_multipliers[nf_index] == 64) {
                lmmp_zero(nw, ns + 2);
                lmmp_sqrt_(nw, NULL, numa, na, nf);  // 生产入口：nf >= 64*na 必走牛顿分派
                bool entry_ok = mpn_eq(nw, ns, ref, ns) || mpn_eq(nw, ns, plus, ns);
                TEST_CHECK_MSG(entry_ok, "lmmp_sqrt_ newton dispatch in {floor, floor+1}");
            }
            lmmp_free(ref); lmmp_free(rem); lmmp_free(nw); lmmp_free(plus); lmmp_free(big);
        }
        lmmp_free(numa);
    }
}

/* 强制调用两种终验，公开入口另测仅判定与输出根。用 sqrtrem 的精确余数作判据。 */
static void check_bsqrt(mp_srcptr np, mp_size_t n, bool square, bool through_filter) {
    const mp_limb_t tag = 0x59ec7f1241d5b03aULL;
    mp_size_t m = (n + 1) / 2, cap = n / 2 + 1;
    mp_size_t s = lmmp_mersenne_size_(m, 1);
    mp_ptr ref = alloc_limbs(3 * (cap + 1) + 2 * s + 3);
    mp_ptr rem = ref + cap + 1, x = rem + cap + 1, tp = x + cap + 1;
    ref[cap] = rem[cap] = tag;
    lmmp_sqrt_(ref, rem, np, n, 0);
    TEST_CHECK(ref[cap] == tag && rem[cap] == tag);
    TEST_CHECK_EQ(lmmp_zero_q_(rem, cap) != 0, square);
    TEST_CHECK_EQ(lmmp_perfsqr_root_(NULL, np, n), square);
    for (int path = 0; path < 3; ++path) {
        if (path == 1 && n > 512)
            continue;
        lmmp_fill_n(x, cap + 1, tag);
        mp_size_t work = path == 1 ? 2 * m : 2 * s + 2;
        tp[work] = tag;
        bool ok;
        if (path == 0) {
            ok = lmmp_perfsqr_root_(x, np, n);
            /* 过滤器不写根。定向非平方必须确实到达终验。 */
            if (through_filter)
                TEST_CHECK(x[0] != tag || x[1] != tag);
        } else if (path == 1) {
            ok = lmmp_bsqrt_basecase_(x, np, n, tp);
        } else {
            ok = lmmp_bsqrt_(x, np, n, tp, s);
        }
        TEST_CHECK_EQ(ok, square);
        TEST_CHECK(x[cap] == tag && tp[work] == tag);
        if (ok) {
            TEST_CHECK_EQ(lmmp_cmp_(x, ref, cap), 0);
            if (n == 2 * m)
                TEST_CHECK_EQ(x[m], 0u);
        }
    }
    lmmp_free(ref);
}

TEST_CASE("numth/perfsqr", bsqrt_odd) {
    /* 截掉最高 limb 后仍有同一候选，逐列终验必须检查多出的高 limb。 */
    {
        mp_limb_t x[2] = {1, ((mp_limb_t)1 << 62) + 1}, np[4], out[3], tp[12];
        lmmp_sqr_(np, x, 2);
        TEST_CHECK(np[3] != 0 && np[2] != 0);
        check_bsqrt(np, 3, false, false);
        /* 终验模长恰好等于或超过输入长度，无需梅森折叠。 */
        for (mp_size_t s = 4; s <= 5; ++s) {
            TEST_CHECK(lmmp_bsqrt_(out, np, 4, tp, s));
            TEST_CHECK(out[0] == x[0] && out[1] == x[1] && out[2] == 0);
            TEST_CHECK(!lmmp_bsqrt_(out, np, 3, tp, s));
        }
    }
    const mp_size_t edges[] = {257, 511, 512, 513, 1023, 1024, 1025, 2048, 2049,
                               3002, 3072, 4095, 4096, 4097, 6144, 8192, 16384};
    u64 seed = 0xbff19c5ab1ad9461ULL;
    const mp_limb_t half = (mp_limb_t)1 << 63;
    const mp_limb_t twice_m2 = 2 * 0x23127F2EC0E73B77ULL;
    for (mp_size_t i = 0; i < 255 + ARRAY_SIZE(edges); ++i) {
        mp_size_t m = i < 255 ? i + 2 : edges[i - 255];
        mp_ptr r = alloc_limbs(3 * m);
        mp_ptr np = r + m;
        for (int j = 0; j < (m <= 256 ? 12 : 4); ++j) {
            random_limbs(r, m, &seed);
            r[0] = (r[0] & ~(mp_limb_t)3) | (j & 2 ? 3 : 1);
            if (j & 1)
                r[m - 1] = (r[m - 1] >> 32) | 1;
            if (j == 2 || j == 4) {
                lmmp_fill_n(r, m, LIMB_MAX);
                if (j == 4)
                    r[0] -= 2; /* 1 mod 4 分支本身稠密，触发多次列溢出。 */
            } else if (j >= 5 && j <= 8) {
                lmmp_zero(r, m);
                r[0] = 1;
                r[m - 1] = j == 5 ? 1 : half;
                if (j == 6)
                    (void)lmmp_sub_1_(r, r, m, 2);
                if (j == 8)
                    r[1] |= 1;
            }
            lmmp_sqr_(np, r, m);
            mp_size_t n = norm_len(np, 2 * m);
            check_bsqrt(np, n, true, false);
            if (j < 2 && m >= 6) {
                /* 加 2 B^m (B^3-1) M2，保持全部过滤余数及低 64m+1 bit。 */
                mp_limb_t cy = lmmp_add_1_(np + m + 3, np + m + 3, n - m - 3, twice_m2);
                mp_limb_t bw = lmmp_sub_1_(np + m, np + m, n - m, twice_m2);
                TEST_CHECK(cy == bw && np[n - 1] != 0);
                check_bsqrt(np, n, false, true);
            } else if (j == 2) {
                np[0] ^= 8;
                check_bsqrt(np, n, false, false);
            }
        }
        /* 任意可开 2-adic 平方根的低位，避免只在整数平方附近验证提升。 */
        random_limbs(np, 2 * m, &seed);
        np[0] = (np[0] & ~(mp_limb_t)7) | 1;
        mp_ptr rem = alloc_limbs(2 * (m + 1));
        lmmp_sqrt_(rem + m + 1, rem, np, 2 * m, 0);
        bool square = lmmp_zero_q_(rem, m + 1);
        check_bsqrt(np, 2 * m, square, false);
        lmmp_free(rem);
        lmmp_free(r);
    }
}

static void check_even_perfsqr(mp_srcptr odd_np, mp_size_t odd_n, mp_size_t z, int tz, bool square) {
    const mp_limb_t tag = 0x73c9e502841d6ba7ULL;
    mp_size_t n = z + odd_n;
    mp_ptr buf = alloc_limbs(n + 2);
    if (z > 0)
        lmmp_zero(buf, z);
    if (tz == 0) {
        lmmp_copy(buf + z, odd_np, odd_n);
    } else {
        mp_limb_t cy = lmmp_shl_(buf + z, odd_np, odd_n, tz);
        if (cy != 0)
            buf[n++] = cy;
    }
    if (n < 3) {
        lmmp_free(buf);
        return;
    }
    TEST_CHECK(buf[n - 1] != 0 && (buf[0] & 1) == 0);
    mp_size_t cap = n / 2 + 1;
    mp_ptr ref = alloc_limbs(3 * (cap + 1));
    mp_ptr rem = ref + cap + 1, out = rem + cap + 1;
    ref[cap] = rem[cap] = out[cap] = tag;
    lmmp_sqrt_(ref, rem, buf, n, 0);
    TEST_CHECK(ref[cap] == tag && rem[cap] == tag);
    TEST_CHECK_EQ(lmmp_zero_q_(rem, cap) != 0, square);
    TEST_CHECK_EQ(lmmp_perfsqr_root_(NULL, buf, n), square);
    lmmp_fill_n(out, cap + 1, tag);
    TEST_CHECK_EQ(lmmp_perfsqr_root_(out, buf, n), square);
    TEST_CHECK(out[cap] == tag);
    if (square) {
        TEST_CHECK_EQ(lmmp_cmp_(out, ref, cap), 0);
        if ((n & 1) == 0)
            TEST_CHECK_EQ(out[n / 2], 0u);
    }
    lmmp_free(ref);
    lmmp_free(buf);
}

TEST_CASE("numth/perfsqr", bsqrt_even) {
    const mp_size_t z_list[] = {0, 1, 2, 3, 4, 65};
    const int tz_list[] = {0, 2, 4, 30, 60, 62};
    const mp_limb_t sq1_roots[] = {1, 3, 17, 0x7fffffffULL, 0xffffffffULL};
    const mp_limb_t nsq1[] = {17, 41, 0x100000009ULL, LIMB_MAX - 6};
    const mp_limb_t sq2_roots[] = {0x100000001ULL, 0x123456789abcdef1ULL, LIMB_MAX};

    /* 1 与 2 limb 奇部特化路径 */
    for (size_t zi = 0; zi < ARRAY_SIZE(z_list); ++zi) {
        for (size_t ti = 0; ti < ARRAY_SIZE(tz_list); ++ti) {
            mp_size_t z = z_list[zi];
            int tz = tz_list[ti];
            if (z == 0 && tz == 0)
                continue;
            for (size_t i = 0; i < ARRAY_SIZE(sq1_roots); ++i) {
                mp_limb_t q = sq1_roots[i] * sq1_roots[i];
                check_even_perfsqr(&q, 1, z, tz, true);
            }
            for (size_t i = 0; i < ARRAY_SIZE(nsq1); ++i) {
                mp_limb_t q = nsq1[i];
                check_even_perfsqr(&q, 1, z, tz, false);
            }
            for (size_t i = 0; i < ARRAY_SIZE(sq2_roots); ++i) {
                mp_limb_t np2[2];
                lmmp_sqr_(np2, &sq2_roots[i], 1);
                check_even_perfsqr(np2, 2, z, tz, true);
                mp_limb_t cy = lmmp_add_1_(np2, np2, 2, 8);
                if (cy == 0)
                    check_even_perfsqr(np2, 2, z, tz, false);
            }
        }
    }

    u64 seed = 0x51a7e29c3b8d40f1ULL;
    const struct {
        mp_size_t z;
        int tz;
    } shapes[] = {{0, 2}, {0, 62}, {1, 0}, {1, 62}, {2, 0}, {2, 4}};

    /* 中等尺寸偶数（3 <= odd_n < PERFSQR_BSQRT_THRESHOLD） */
    const mp_size_t med_m[] = {2, 3, 17, 64};
    for (size_t mi = 0; mi < ARRAY_SIZE(med_m); ++mi) {
        mp_size_t m = med_m[mi];
        mp_ptr r = alloc_limbs(3 * m);
        mp_ptr np = r + m;
        random_limbs(r, m, &seed);
        r[0] |= 1;
        lmmp_sqr_(np, r, m);
        mp_size_t odd_n = norm_len(np, 2 * m);
        for (size_t si = 0; si < ARRAY_SIZE(shapes); ++si) {
            check_even_perfsqr(np, odd_n, shapes[si].z, shapes[si].tz, true);
            np[0] ^= 8;
            check_even_perfsqr(np, odd_n, shapes[si].z, shapes[si].tz, false);
            np[0] ^= 8;
        }
        lmmp_free(r);
    }

    /* 大尺寸偶数（odd_n >= PERFSQR_BSQRT_THRESHOLD），覆盖奇偶奇部长度与穿透过滤非平方 */
    const mp_limb_t twice_m2 = 2 * 0x23127F2EC0E73B77ULL;
    mp_size_t base_m = (PERFSQR_BSQRT_THRESHOLD + 1) / 2;
    const mp_size_t large_m[] = {base_m, base_m + 1, 2048, 2049};
    for (size_t mi = 0; mi < ARRAY_SIZE(large_m); ++mi) {
        mp_size_t m = large_m[mi];
        mp_ptr r = alloc_limbs(3 * m + 4);
        mp_ptr np = r + m;
        for (int odd_len = 0; odd_len < 2; ++odd_len) {
            random_limbs(r, m, &seed);
            r[0] |= 1;
            if (odd_len)
                r[m - 1] = (r[m - 1] >> 32) | 1;
            lmmp_sqr_(np, r, m);
            mp_size_t odd_n = norm_len(np, 2 * m);
            if (odd_n < PERFSQR_BSQRT_THRESHOLD)
                continue;
            for (size_t si = 0; si < ARRAY_SIZE(shapes); ++si)
                check_even_perfsqr(np, odd_n, shapes[si].z, shapes[si].tz, true);
            if (m >= 6) {
                /* 加 2 B^m (B^3-1) M2，保持全部过滤余数及低 64m+1 bit。 */
                mp_limb_t cy = lmmp_add_1_(np + m + 3, np + m + 3, odd_n - m - 3, twice_m2);
                mp_limb_t bw = lmmp_sub_1_(np + m, np + m, odd_n - m, twice_m2);
                TEST_CHECK(cy == bw && np[odd_n - 1] != 0);
                for (size_t si = 0; si < ARRAY_SIZE(shapes); ++si)
                    check_even_perfsqr(np, odd_n, shapes[si].z, shapes[si].tz, false);
            }
        }
        lmmp_free(r);
    }
}

void test_sqrt(void) {
    TEST_RUN("numth/perfsqr", bsqrt_odd);
    TEST_RUN("numth/perfsqr", bsqrt_even);
    TEST_RUN("numth/sqrt", sqrt_ulong_sqrt_1_sqrt_2);
    TEST_RUN("numth/sqrt", sqrt_3_sqrt_4_and_divide);
    TEST_RUN("numth/sqrt", sqrt_dispatcher_fractional);
    TEST_RUN("numth/sqrt", invsqrt_newton_semantics);
    TEST_RUN("numth/sqrt", sqrt_newton_mersenne_residual);
    TEST_RUN("numth/perfsqr", perfsqr_ulong_2_and_n);
}
