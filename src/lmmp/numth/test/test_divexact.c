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
#include "impl/divexact.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/lmmp_test_utils.h"


/*
    精确除法验证：被除数经库乘法构造为 q*d（保证整除），各精确除法
    变体须还原 q；并与普通除法 lmmp_div_ 交叉（商一致、余数为零）。
    binvert 逆元经 mullh 低 64 位 == 1 验证。
*/

TEST_CASE("numth/divexact", divexact_1) {
    u64 seed = 0x1111222233334444ull;
    for (mp_size_t n = 1; n <= 120; ++n) {
        for (int iter = 0; iter < 8; ++iter) {
            u64 d = xorshift64(&seed);
            if (iter % 2 == 0)
                d >>= 1;
            else
                d |= (mp_limb_t)1 << (LIMB_BITS - 1);
            d |= 1;
            u64 dinv = lmmp_binvert_ulong_(d);
            mp_limb_t iv[2];
            lmmp_mullh_(d, dinv, iv);
            TEST_CHECK_EQ(iv[0], 1ull);  // d*dinv ≡ 1 (mod B)：低 limb 为 1 即可

            // 构造 [np,nn] = [q,n]*d，交替覆盖有无最高位进位的两种形态。
            mp_ptr q = alloc_limbs(n), np = alloc_limbs(n + 2), dst = alloc_limbs(n + 1);
            random_limbs_with_top(q, n, &seed, false);
            if (iter % 2 == 0)
                q[n - 1] = 1;
            else
                q[n - 1] |= (mp_limb_t)1 << (LIMB_BITS - 1);
            u64 hi = lmmp_mul_1_(np, q, n, d);
            TEST_CHECK_EQ(hi != 0, iter % 2 != 0);
            mp_size_t nn = n;
            if (hi) np[n] = hi, nn = n + 1;
            // 哨兵：nn==n 时被调只写 n limb（dst[n] 须原样），nn>n 时
            // 恰写 nn limb、顶 limb 须被主动写 0（预置 0 会掩盖漏写）
            const mp_limb_t sent = UINT64_C(0x5a5af00dcafebeef);
            dst[n] = sent;
            mp_ptr q2 = alloc_limbs(n + 1);
            q2[n] = sent;

            lmmp_divexact_1_(dst, np, nn, d, dinv);
            TEST_CHECK_EQ(memcmp(dst, q, n * 8), 0);
            if (nn > n)
                TEST_CHECK_EQ(dst[n], 0ull);
            else
                TEST_CHECK_EQ(dst[n], sent);

            // 与普通除法交叉：余数 0、商一致（同哨兵规则：写 na limb）
            u64 rem = lmmp_div_1_(q2, np, nn, d);
            TEST_CHECK_EQ(rem, 0ull);
            TEST_CHECK_EQ(memcmp(q2, q, n * 8), 0);
            if (nn > n)
                TEST_CHECK_EQ(q2[n], 0ull);
            else
                TEST_CHECK_EQ(q2[n], sent);

            np[nn] = sent;
            lmmp_divexact_1_(np, np, nn, d, dinv);
            TEST_CHECK_EQ(memcmp(np, q, n * sizeof(*q)), 0);
            if (nn > n)
                TEST_CHECK_EQ(np[n], 0ull);
            TEST_CHECK_EQ(np[nn], sent);

            lmmp_free(q); lmmp_free(np); lmmp_free(dst); lmmp_free(q2);
        }
    }
}

TEST_CASE("numth/divexact", divexact_odd_1_basecase_borrow) {
    /* 1/3 的模商在 1 limb 时没有末次借位，在 2 limb 时最高 limb 要减去 2。 */
    const mp_limb_t np[2] = {1, 0};
    mp_limb_t dst[2] = {0, LIMB_MAX};
    mp_limb_t borrow = divexact_odd_1_basecase(dst, np, 1, 3, BINVERT_3);
    TEST_CHECK_EQ(borrow, 0u);
    TEST_CHECK_EQ(dst[0], BINVERT_3);
    TEST_CHECK_EQ(dst[1], LIMB_MAX);

    lmmp_copy(dst, np, 2);
    borrow = divexact_odd_1_basecase(dst, dst, 2, 3, BINVERT_3);
    TEST_CHECK_EQ(borrow, 1u);
    TEST_CHECK_EQ(dst[0], BINVERT_3);
    TEST_CHECK_EQ(dst[1], BINVERT_3_HI);
}

TEST_CASE("numth/divexact", divexact_2) {
    u64 seed = 0x5555666677778888ull;
    for (mp_size_t n = 3; n <= 80; ++n) {  // n=3 覆盖 3 limb 被除数最小路径
        for (int iter = 0; iter < 8; ++iter) {
            // 商实际为 n-2 个 limb；divexact_2 会写 n-1 个 limb，最高位为 0。
            mp_ptr q = alloc_limbs(n - 2), d = alloc_limbs(2), np = alloc_limbs(n),
                   dst = alloc_limbs(n - 1), dinv = alloc_limbs(2);
            random_limbs_with_top(q, n - 2, &seed, false);
            random_limbs(d, 2, &seed);
            d[0] |= 1;
            if (n == 3)
                lmmp_mul_(np, d, 2, q, 1);  // na=1<nb=2：交换操作数序保 mul_ 契约
            else
                lmmp_mul_(np, q, n - 2, d, 2);  // np = q*d（恰 n limbs）

            lmmp_binvert_2_(dinv, d);
            lmmp_divexact_2_(dst, np, n, d, dinv);
            TEST_CHECK_EQ(memcmp(dst, q, (n - 2) * 8), 0);
            TEST_CHECK_EQ(dst[n - 2], 0u);

            lmmp_free(q); lmmp_free(d); lmmp_free(np); lmmp_free(dst); lmmp_free(dinv);
        }
    }
}

TEST_CASE("numth/divexact", divexact_divide_mersenne) {
    const mp_size_t threshold = LMMP_MAX(3, MULMID_MODM_THRESHOLD);
    const mp_size_t sizes[] = {threshold - 1, threshold, threshold + 1, 4096, 4097};
    const mp_limb_t canary = UINT64_C(0x5a5af00dcafebeef);
    for (size_t i = 0; i < ARRAY_SIZE(sizes); ++i) {
        const mp_size_t qn = sizes[i], dn = qn + 1, nn = dn + qn - 1;
        mp_ptr dp = alloc_limbs(dn), qp = alloc_limbs(qn);
        mp_ptr np = alloc_limbs(nn + 1), dst = alloc_limbs(qn + 1);
        memset(dp, 0xff, qn * sizeof(*dp));
        dp[qn] = 1;
        lmmp_zero(qp, qn);
        qp[qn - 1] = 1;

        // m == qn 时梅森余数为零，qp[0] 决定是否恢复低段进位。
        for (mp_limb_t low = 0; low <= 1; ++low) {
            qp[0] = low;
            lmmp_mul_(np, dp, dn, qp, qn);
            TEST_CHECK_EQ(np[nn], 0u);
            dst[qn] = canary;
            lmmp_divexact_divide_(dst, np, nn, dp, dn);
            TEST_CHECK_EQ(memcmp(dst, qp, qn * sizeof(*qp)), 0);
            TEST_CHECK_EQ(dst[qn], canary);

            np[nn] = canary;
            lmmp_divexact_(np, np, nn, dp, dn);
            TEST_CHECK_EQ(memcmp(np, qp, qn * sizeof(*qp)), 0);
            TEST_CHECK_EQ(np[nn], canary);
        }
        lmmp_free(dp); lmmp_free(qp); lmmp_free(np); lmmp_free(dst);
    }
}

TEST_CASE("numth/divexact", divexact_basecase_divide_cross) {
    u64 seed = 0x1234432187655678ull;
    typedef struct { mp_size_t nn; mp_size_t dn; } Case;
    const Case cases[] = {
        {2, 1}, {3, 1}, {5, 2}, {10, 3}, {20, 5}, {40, 10},
        {60, 20}, {100, 30}, {150, 40}, {250, 60}, {400, 80},
        // 中尺寸多块 mu（mode 0：dn 低于梅森档）
        {2000, 500}, {5000, 900},
        // 近平衡形态（dn >= nn-dn+1）：激活 divexact_divide_ 分支
        {9, 8}, {12, 10}, {61, 41}, {100, 60}, {200, 120}
    };
    for (size_t c_index = 0; c_index < ARRAY_SIZE(cases); ++c_index) {
        const Case c = cases[c_index];
        mp_size_t nn = c.nn, dn = c.dn;
        for (int iter = 0; iter < 5; ++iter) {
            mp_ptr d = alloc_limbs(dn);
            random_limbs(d, dn, &seed);
            d[0] |= 1;

            mp_size_t qn = nn - dn + 1;
            // 生成 qn-1 个非零 limb 的商；最高位（qn-1）由库写为 0。
            mp_size_t q_actual = qn - 1;
            mp_ptr q = alloc_limbs(q_actual > 0 ? q_actual : 1);
            random_limbs_with_top(q, q_actual, &seed, false);
            mp_ptr np = alloc_limbs(nn);
            mul_sorted(np, q, q_actual, d, dn);  // np = q*d（近平衡时 q 短于 d）

            // 通用精确除法
            mp_ptr dst1 = alloc_limbs(qn + 1), np1 = alloc_limbs(nn);
            memcpy(np1, np, nn * 8);
            lmmp_divexact_(dst1, np1, nn, d, dn);
            TEST_CHECK_EQ(memcmp(dst1, q, q_actual * 8), 0);
            TEST_CHECK_EQ(dst1[q_actual], 0u);

            // 分治精确除法
            mp_ptr dst2 = alloc_limbs(qn + 1), np2 = alloc_limbs(nn);
            memcpy(np2, np, nn * 8);
            if (dn >= qn) {  // divexact_divide 要求 dn >= nn-dn+1
                lmmp_divexact_divide_(dst2, np2, nn, d, dn);
                TEST_CHECK_EQ(memcmp(dst2, q, q_actual * 8), 0);
                TEST_CHECK_EQ(dst2[q_actual], 0u);
            }

            // 朴素精确除法
            mp_ptr dst3 = alloc_limbs(qn + 1), np3 = alloc_limbs(nn);
            memcpy(np3, np, nn * 8);
            lmmp_divexact_basecase_(dst3, np3, nn, d, dn);
            TEST_CHECK_EQ(memcmp(dst3, q, q_actual * 8), 0);
            TEST_CHECK_EQ(dst3[q_actual], 0u);

            // 不平衡精确除法（自动逆元）
            mp_ptr dst4 = alloc_limbs(qn + 1), np4 = alloc_limbs(nn);
            memcpy(np4, np, nn * 8);
            lmmp_divexact_unbalance_(dst4, np4, nn, d, dn, NULL);
            TEST_CHECK_EQ(memcmp(dst4, q, q_actual * 8), 0);
            TEST_CHECK_EQ(dst4[q_actual], 0u);

            // 与普通除法交叉（用户指定对照）：商一致、余数恰为零
            mp_ptr qd = alloc_limbs(nn - dn + 2), rd = alloc_limbs(dn);
            lmmp_zero(qd, nn - dn + 2); lmmp_zero(rd, dn);
            lmmp_div_(qd, rd, np, nn, d, dn);
            TEST_CHECK_EQ(norm_len(rd, dn), (mp_size_t)0);
            TEST_CHECK(mpn_eq(qd, nn - dn + 2, q, q_actual));

            lmmp_free(d); lmmp_free(q); lmmp_free(np);
            lmmp_free(dst1); lmmp_free(np1); lmmp_free(dst2); lmmp_free(np2);
            lmmp_free(dst3); lmmp_free(np3); lmmp_free(dst4); lmmp_free(np4);
            lmmp_free(qd); lmmp_free(rd);
        }
    }
}

TEST_CASE("numth/divexact", divexact_near_equal) {
    const mp_size_t dn = 128;
    const mp_limb_t sent = UINT64_C(0x5a5af00dcafebeef);
    mp_ptr d = alloc_limbs(dn);
    mp_ptr q = alloc_limbs(dn + 1);
    mp_ptr np = alloc_limbs(2 * dn + 1);
    mp_ptr dst = alloc_limbs(dn + 2);
    memset(d, 0xff, dn * sizeof(*d));
    d[dn - 1] = 1;
    for (mp_size_t qn = dn; qn <= dn + 1; ++qn) {
        const mp_size_t nn = dn + qn - 1;
        // 低段各 limb 均为 B-1，截断除法多算 1 时，减低段最高位会向高段借位。
        memset(q, 0xff, qn * sizeof(*q));
        q[qn - 1] = 1;
        lmmp_mul_(np, q, qn, d, dn);
        TEST_CHECK_EQ(np[nn], 0u);

        dst[qn] = sent;
        lmmp_divexact_(dst, np, nn, d, dn);
        TEST_CHECK_EQ(memcmp(dst, q, qn * sizeof(*q)), 0);
        TEST_CHECK_EQ(dst[qn], sent);

        const mp_limb_t next = np[qn];
        lmmp_divexact_(np, np, nn, d, dn);
        TEST_CHECK_EQ(memcmp(np, q, qn * sizeof(*q)), 0);
        TEST_CHECK_EQ(np[qn], next);
    }
    lmmp_free(dst); lmmp_free(np); lmmp_free(q); lmmp_free(d);
}

TEST_CASE("numth/divexact", divexact_unbalanced_preinv) {
    u64 seed = 0x0a0b0c0d0e0f0102ull;
    const mp_size_t dn_values[] = {1, 2, 3, 10, 30};
    for (size_t dn_index = 0; dn_index < ARRAY_SIZE(dn_values); ++dn_index) {
        mp_size_t dn = dn_values[dn_index];
        for (mp_size_t nn = dn + 1; nn <= dn + 40; ++nn) {
            mp_ptr d = alloc_limbs(dn);
            random_limbs(d, dn, &seed);
            d[0] |= 1;
            mp_size_t qn = nn - dn + 1;
            mp_size_t q_actual = qn - 1;
            mp_ptr q = alloc_limbs(q_actual > 0 ? q_actual : 1);
            random_limbs_with_top(q, q_actual, &seed, false);
            mp_ptr np = alloc_limbs(nn);
            if (q_actual >= dn) lmmp_mul_(np, q, q_actual, d, dn);
            else lmmp_mul_(np, d, dn, q, q_actual);

            mp_ptr dinv = alloc_limbs(dn + 1);
            lmmp_binvert_(dinv, d, dn, dn);  // 关于 B^dn 的逆元
            mp_ptr dst = alloc_limbs(qn + 1), np2 = alloc_limbs(nn);
            memcpy(np2, np, nn * 8);
            lmmp_divexact_unbalance_(dst, np2, nn, d, dn, dinv);
            TEST_CHECK_EQ(memcmp(dst, q, q_actual * 8), 0);
            TEST_CHECK_EQ(dst[q_actual], 0u);

            lmmp_free(d); lmmp_free(q); lmmp_free(np); lmmp_free(dinv); lmmp_free(dst);
            lmmp_free(np2);
        }
    }
}

TEST_CASE("numth/divexact", divexact_unbalanced_mersenne_wrap) {
    const mp_size_t lengths[] = {102, 640};
    const mp_limb_t sent = 0x5a5af00dcafebeefull;
    for (size_t i = 0; i < ARRAY_SIZE(lengths); ++i) {
        mp_size_t dn = lengths[i];
        mp_size_t qn = 3 * dn - 1;
        mp_size_t nn = dn + qn - 1;
        mp_ptr d = alloc_limbs(dn);
        mp_ptr q = alloc_limbs(qn);
        mp_ptr np = alloc_limbs(nn);
        mp_ptr dst = alloc_limbs(qn + 1);

        /* 前两个商块都长 dn limb 且全 1，故乘积高段为 B^dn-2。 */
        memset(d, 0xff, dn * sizeof(*d));
        memset(q, 0xff, (qn - 1) * sizeof(*q));
        q[qn - 1] = 0;
        lmmp_mul_(np, q, qn - 1, d, dn);

        dst[qn] = sent;
        lmmp_divexact_(dst, np, nn, d, dn);
        TEST_CHECK_EQ(memcmp(dst, q, qn * sizeof(*q)), 0);
        TEST_CHECK_EQ(dst[qn], sent);

        lmmp_mul_(np, q, qn - 1, d, dn);
        const mp_limb_t next = np[qn];
        lmmp_divexact_(np, np, nn, d, dn);
        TEST_CHECK_EQ(memcmp(np, q, qn * sizeof(*q)), 0);
        TEST_CHECK_EQ(np[qn], next);

        lmmp_free(dst); lmmp_free(np); lmmp_free(q); lmmp_free(d);
    }
}

void test_divexact(void) {
    TEST_RUN("numth/divexact", divexact_1);
    TEST_RUN("numth/divexact", divexact_odd_1_basecase_borrow);
    TEST_RUN("numth/divexact", divexact_2);
    TEST_RUN("numth/divexact", divexact_divide_mersenne);
    TEST_RUN("numth/divexact", divexact_basecase_divide_cross);
    TEST_RUN("numth/divexact", divexact_near_equal);
    TEST_RUN("numth/divexact", divexact_unbalanced_preinv);
    TEST_RUN("numth/divexact", divexact_unbalanced_mersenne_wrap);
}
