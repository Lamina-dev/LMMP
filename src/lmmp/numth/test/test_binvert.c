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

#include <string.h>

#include "cases.h"
#include "impl/mul_plan.h"
#include "impl/trialdiv.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/lmmp_test_utils.h"


// 验证 [dst,n] * [num,na] ≡ 1 (mod B^n)：库乘法取低 n limbs 应为 1 后随全零
static void verify_inverse(const mp_limb_t* num, mp_size_t na, const mp_limb_t* dst, mp_size_t n) {
    mp_ptr t = alloc_limbs(n + na + 1);
    if (na == 1) {
        lmmp_mul_1_(t, dst, n, num[0]);
    } else {
        lmmp_mul_(t, dst, n, num, na);  // 契约 na_dst=n >= na
    }
    TEST_CHECK_EQ(t[0], 1ull);
    for (mp_size_t i = 1; i < n; ++i) TEST_CHECK_EQ(t[i], 0ull);
    lmmp_free(t);
}

TEST_CASE("numth/binvert", binvert_uint_ulong) {
    u64 seed = 0x123456789abcdef0ull;
    for (int i = 0; i < 500; ++i) {
        u32 a = (u32)(xorshift64(&seed) | 1);
        u32 inv = lmmp_binvert_uint_(a);
        TEST_CHECK_MSG((mp_hlimb_t)(a * inv) == 1u, "binvert_uint inverse");

        u64 b = xorshift64(&seed) | 1;
        u64 inv64 = lmmp_binvert_ulong_(b);
        mp_limb_t iv[2];
        lmmp_mullh_(b, inv64, iv);
        TEST_CHECK_EQ(iv[0], 1ull);  // b*inv64 ≡ 1 (mod B)：低 limb 为 1 即可
    }
}

TEST_CASE("numth/binvert", binvert_ulong_x8) {
    const mp_limb_t edge[8] = {
        1ull, 3ull, 5ull, ~0ull, ~0ull - 2ull, (1ull << 63) | 1ull, (1ull << 62) | 1ull, 0x123456789abcdef1ull
    };
    mp_limb_t out[8], inplace[8];
    lmmp_binvert_ulong_x8_(out, edge);
    memcpy(inplace, edge, sizeof(edge));
    lmmp_binvert_ulong_x8_(inplace, inplace);
    for (int i = 0; i < 8; ++i) {
        TEST_CHECK_EQ(edge[i] * out[i], 1ull);
        TEST_CHECK_EQ(out[i], lmmp_binvert_ulong_(edge[i]));
        TEST_CHECK_EQ(inplace[i], out[i]);
    }

    u64 seed = 0x9e3779b97f4a7c15ull;
    for (int iter = 0; iter < 500; ++iter) {
        mp_limb_t a[8];
        for (int i = 0; i < 8; ++i) a[i] = xorshift64(&seed) | 1ull;
        lmmp_binvert_ulong_x8_(out, a);
        memcpy(inplace, a, sizeof(a));
        lmmp_binvert_ulong_x8_(inplace, inplace);
        for (int i = 0; i < 8; ++i) {
            TEST_CHECK_EQ(a[i] * out[i], 1ull);
            TEST_CHECK_EQ(out[i], lmmp_binvert_ulong_(a[i]));
            TEST_CHECK_EQ(inplace[i], out[i]);
        }
    }
}

TEST_CASE("numth/binvert", binvert_2_3_4) {
    u64 seed = 0x1020304050607080ull;
    for (int i = 0; i < 300; ++i) {
        mp_limb_t a2[2], inv2[2];
        random_limbs(a2, 2, &seed);
        a2[0] |= 1;
        lmmp_binvert_2_(inv2, a2);
        verify_inverse(a2, 2, inv2, 2);

        mp_limb_t a3[3], inv3[3];
        random_limbs(a3, 3, &seed);
        a3[0] |= 1;
        lmmp_binvert_3_(inv3, a3);
        verify_inverse(a3, 3, inv3, 3);

        mp_limb_t a4[4], inv4[4];
        random_limbs(a4, 4, &seed);
        a4[0] |= 1;
        lmmp_binvert_4_(inv4, a4);
        verify_inverse(a4, 4, inv4, 4);
    }
}

TEST_CASE("numth/binvert", binvert_n_dc) {
    u64 seed = 0x0f1e2d3c4b5a6978ull;
    const mp_size_t split = MULMID_SPLIT_THRESHOLD;
    const mp_size_t modm = MULMID_MODM_THRESHOLD;
    const mp_size_t n_values[] = {1, 2, 3, 4, 5, 10, 20, 40, 80, 120,
                                  split - 1, split, split + 1, modm - 1, modm, modm + 1,
                                  512, 768, 1024, 2048, 4095, 4096, 4097, 8192};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        mp_size_t n = n_values[n_index];
        mp_ptr a = alloc_limbs(n), inv = alloc_limbs(n), tp = alloc_limbs((5 * n + 5) / 2);
        random_limbs(a, n, &seed);
        a[0] |= 1;
        lmmp_binvert_n_dc_(inv, a, n, tp);
        verify_inverse(a, n, inv, n);
        lmmp_free(a); lmmp_free(inv); lmmp_free(tp);
    }
}

TEST_CASE("numth/binvert", binvert_n_dc_oob) {
    // 回归：高段取负前为零（not 后全 FF）时，无长度 lmmp_inc 的进位曾越过
    // 输出第 n 个 limb（越界写 dst[n]）。a=[1,0,...,0] 时各级中段恒为零，
    // 每一层取负都触发该形状；输出与 tp 后各放两个金丝雀 limb。
    const mp_size_t n_values[] = {5, 6, 7, 8, 9, 10, 16, 384, 385, 4096, 4097};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        mp_size_t n = n_values[n_index];
        mp_ptr a = alloc_limbs(n);
        mp_ptr inv = alloc_limbs(n + 2), tp = alloc_limbs((5 * n + 5) / 2 + 2);
        lmmp_zero(a, n);
        a[0] = 1;
        inv[n] = inv[n + 1] = 12345;
        tp[(5 * n + 5) / 2] = tp[(5 * n + 5) / 2 + 1] = 12345;
        lmmp_binvert_n_dc_(inv, a, n, tp);
        // a=1 的逆元就是 1
        TEST_CHECK_EQ(inv[0], 1ull);
        for (mp_size_t i = 1; i < n; ++i) TEST_CHECK_EQ(inv[i], 0ull);
        TEST_CHECK_EQ(inv[n], 12345ull);
        TEST_CHECK_EQ(inv[n + 1], 12345ull);
        TEST_CHECK_EQ(tp[(5 * n + 5) / 2], 12345ull);
        TEST_CHECK_EQ(tp[(5 * n + 5) / 2 + 1], 12345ull);
        lmmp_free(a); lmmp_free(inv); lmmp_free(tp);
    }
    // 全 1 输入覆盖 m==n 的零余数，以及 m>n 时直接取中段的路径。
    const mp_size_t modm = MULMID_MODM_THRESHOLD;
    const mp_size_t ones_values[] = {modm, lmmp_mersenne_size_(modm, 1), 4096, 8192};
    for (size_t i = 0; i < ARRAY_SIZE(ones_values); ++i) {
        mp_size_t n = ones_values[i];
        mp_ptr a = alloc_limbs(n), inv = alloc_limbs(n + 1), tp = alloc_limbs((5 * n + 5) / 2 + 1);
        for (mp_size_t j = 0; j < n; ++j) a[j] = ~(mp_limb_t)0;
        inv[n] = 12345;
        tp[(5 * n + 5) / 2] = 12345;
        lmmp_binvert_n_dc_(inv, a, n, tp);
        verify_inverse(a, n, inv, n);
        TEST_CHECK_EQ(inv[n], 12345ull);
        TEST_CHECK_EQ(tp[(5 * n + 5) / 2], 12345ull);
        lmmp_free(a); lmmp_free(inv); lmmp_free(tp);
    }
}

TEST_CASE("numth/binvert", binvert_near_balanced) {
    // 回归：4n < 5na 的平衡化分支曾以长度 n 拷贝 numa（实际只有 na 个 limb）而越界读
    u64 seed = 0xc0ffee1234567890ull;
    const mp_size_t na_values[] = {8, 40, 80};
    for (size_t na_index = 0; na_index < ARRAY_SIZE(na_values); ++na_index) {
        mp_size_t na = na_values[na_index];
        mp_size_t n = na + na / 5;
        mp_ptr a = alloc_limbs(na), inv = alloc_limbs(n);
        random_limbs(a, na, &seed);
        a[0] |= 1;
        lmmp_binvert_(inv, a, na, n);
        verify_inverse(a, na, inv, n);
        lmmp_free(a);
        lmmp_free(inv);
    }
}

TEST_CASE("numth/binvert", bninv_power2_top_limb) {
    // 回归：顶 limb 为 2 的幂时，归一化后顶 limb 恰为 2^63，曾触发
    // appr_newton 的严格大于断言失败（发布版为 assume UB）
    u64 seed = 0x9d1f2e3c4b5a6978ull;
    const mp_size_t na_values[] = {3, 8, 40};
    for (size_t na_index = 0; na_index < ARRAY_SIZE(na_values); ++na_index) {
        mp_size_t na = na_values[na_index];
        const u64 top_values[] = {1ull, 4ull, 1ull << 32, 1ull << 63};
        for (size_t top_index = 0; top_index < ARRAY_SIZE(top_values); ++top_index) {
            u64 top = top_values[top_index];
            const mp_size_t ni0_values[] = {na, na / 2};
            for (size_t ni0_index = 0; ni0_index < ARRAY_SIZE(ni0_values); ++ni0_index) {
                mp_size_t ni0 = ni0_values[ni0_index];
                mp_size_t ni = ni0 < 1 ? 1 : ni0;
                mp_ptr a = alloc_limbs(na);
                mp_ptr q = alloc_limbs(na + ni + 2);
                random_limbs(a, na, &seed);
                a[0] |= 1;
                a[na - 1] = top;
                lmmp_bninv_(q, a, na, ni);

                // 参照（库内构造）：ref = B^(2*(na+ni)) / (numa * B^ni)，
                // 文档误差 +[0|1]，放宽到 2
                mp_size_t dn = na + ni;
                mp_ptr den = alloc_limbs(dn);
                lmmp_zero(den, dn);
                memcpy(den + ni, a, (size_t)na * 8);  // numa * B^ni
                mp_size_t nn = 2 * dn + 1;
                mp_ptr numer = alloc_limbs(nn);
                lmmp_zero(numer, nn);
                numer[2 * dn] = 1;  // B^(2*(na+ni))
                mp_ptr quot = alloc_limbs(nn - dn + 1), rem = alloc_limbs(dn);
                lmmp_div_(quot, rem, numer, nn, den, dn);

                // |got - ref| <= 2
                mp_size_t ln = dn + 1;
                mp_ptr diff = alloc_limbs(ln + 1);
                mp_limb_t bw = lmmp_sub_(diff, q, ln, quot, ln);
                bool small = true;
                if (bw) {  // got < ref，反向相减
                    lmmp_sub_(diff, quot, ln, q, ln);
                }
                for (mp_size_t i = 1; i < ln; ++i) small = small && (diff[i] == 0);
                TEST_CHECK_MSG(small && diff[0] <= 2, "bninv close to reference quotient");

                lmmp_free(a); lmmp_free(q); lmmp_free(den); lmmp_free(numer);
                lmmp_free(quot); lmmp_free(rem); lmmp_free(diff);
            }
        }
    }
}

TEST_CASE("numth/binvert", binvert_unbalanced_variants) {
    u64 seed = 0xa1b2c3d4e5f60718ull;

    // unbalance_1：单 limb 底数
    const mp_size_t n_values[] = {2, 3, 5, 10, 30, 80};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        mp_size_t n = n_values[n_index];
        mp_ptr a = alloc_limbs(1), inv = alloc_limbs(n);
        a[0] = xorshift64(&seed) | 1;
        lmmp_binvert_unbalance_1_(inv, a[0], n);
        verify_inverse(a, 1, inv, n);
        lmmp_free(a); lmmp_free(inv);
    }

    // unbalance_2：双 limb 底数
    const mp_size_t n_values2[] = {3, 4, 10, 30, 80};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values2); ++n_index) {
        mp_size_t n = n_values2[n_index];
        mp_ptr a = alloc_limbs(2), inv = alloc_limbs(n);
        random_limbs(a, 2, &seed);
        a[0] |= 1;
        lmmp_binvert_unbalance_2_(inv, a, n);
        verify_inverse(a, 2, inv, n);
        lmmp_free(a); lmmp_free(inv);
    }

    // unbalance 和通用入口
    const mp_size_t n_values3[] = {3, 5, 10, 30, 80};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values3); ++n_index) {
        mp_size_t n = n_values3[n_index];
        mp_size_t na = (n + 1) / 2;
        if (na < 1) na = 1;
        if (na >= n) na = n - 1;
        mp_ptr a = alloc_limbs(na), inv = alloc_limbs(n), tp = alloc_limbs((9 * na + 5) / 2 + 1);
        random_limbs(a, na, &seed);
        a[0] |= 1;
        lmmp_binvert_unbalance_(inv, a, na, n, tp);
        verify_inverse(a, na, inv, n);

        mp_ptr inv2 = alloc_limbs(n);
        lmmp_binvert_(inv2, a, na, n);
        verify_inverse(a, na, inv2, n);
        lmmp_free(a); lmmp_free(inv); lmmp_free(inv2); lmmp_free(tp);
    }

    // 大 na 段：覆盖 mulhi 的半宽梅森折叠（na >= MUL_MERSENNE_DC_THRESHOLD）与主循环块
    const mp_size_t pair_na[] = {1200, 1200, 1500};
    const mp_size_t pair_n[] = {1500, 2600, 2000};
    for (size_t pair_index = 0; pair_index < ARRAY_SIZE(pair_na); ++pair_index) {
        mp_size_t na = pair_na[pair_index];
        mp_size_t n = pair_n[pair_index];
        mp_ptr a = alloc_limbs(na), inv = alloc_limbs(n), tp = alloc_limbs((9 * na + 5) / 2 + 1);
        random_limbs(a, na, &seed);
        a[0] |= 1;
        lmmp_binvert_unbalance_(inv, a, na, n, tp);
        verify_inverse(a, na, inv, n);
        lmmp_free(a); lmmp_free(inv); lmmp_free(tp);
    }
}

void test_binvert(void) {
    TEST_RUN("numth/binvert", binvert_uint_ulong);
    TEST_RUN("numth/binvert", binvert_ulong_x8);
    TEST_RUN("numth/binvert", binvert_2_3_4);
    TEST_RUN("numth/binvert", binvert_n_dc);
    TEST_RUN("numth/binvert", binvert_n_dc_oob);
    TEST_RUN("numth/binvert", binvert_near_balanced);
    TEST_RUN("numth/binvert", bninv_power2_top_limb);
    TEST_RUN("numth/binvert", binvert_unbalanced_variants);
}
