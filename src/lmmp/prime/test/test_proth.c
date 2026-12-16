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

/* ============ lmmp_is_proth_prime_ / lmmp_is_riesel_prime_：确定性判决 ============

    - Proth（k*2^n+1）：
      - 小域（N < 2^64）：ref_is_prime64 穷举 + 随机，双向硬断言；
      - 2-limb 域（2^64 <= N < 2^128，覆盖 ne < 64 与 ne >= 64）及多 limb 域：
        proth_cert_g 证书器走 lmmp_powmod_ 通用梯子，与被测路径实现独立，精确 0/1；
      - 构造合数：Fermat 数、奇指数代数分解、小因子 Jacobi=0 出口。
    - Riesel（k*2^n-1）：
      - 小域（N < 2^64）：ref_is_prime64 穷举 + 随机，双向硬断言；
      - 2-limb 域：与 lmmp_is_prime_2_（及内部 lmmp_ip2_sw_、k2t_limbs + prob_prime_2_）对拍；
      - 多 limb 域：已知梅森/Riesel 素数锚点（如 2^127-1、2^521-1、2^607-1）与 lmmp_prob_prime_n_ 双向对拍；
      - 构造合数：2^(64m)-1、代数因子 3、witness 出口等。
*/

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "cases.h"
#include "prime_ref.h"

TEST_CASE("prime/proth", is_proth_prime_small) {
    u64 seed = 0x70726f7468313233ull; /* "proth123" */
    /* 穷举：奇 k ∈ [1,399] × n ∈ [1,20]（契约域 k>0 奇、n>0） */
    for (u32 k = 1; k < 400; k += 2) {
        for (u32 n = 1; n <= 20; ++n) {
            u64 N = ((u64)k << n) + 1;
            TEST_CHECK_MSG(lmmp_is_proth_prime_(k, (mp_bitcnt_t)n, NULL) == (ref_is_prime64(N) ? 1 : 0),
                           "proth small exhaustive");
        }
    }
    /* 随机：全域 32 位奇 k × n ∈ [1,32]（N < 2^64 不溢出） */
    for (int i = 0; i < 800; ++i) {
        u32 k = (u32)xorshift64(&seed) | 1;
        u32 n = 1 + (u32)(xorshift64(&seed) % 32);
        u64 N = ((u64)k << n) + 1;
        TEST_CHECK_MSG(lmmp_is_proth_prime_(k, (mp_bitcnt_t)n, NULL) == (ref_is_prime64(N) ? 1 : 0),
                       "proth small random");
    }
    /* 跨 64 位边界：ne+bitlen(kk)=64 走 ulong 档 */
    TEST_CHECK_MSG(lmmp_is_proth_prime_(1, 63, NULL) == (ref_is_prime64((1ull << 63) + 1) ? 1 : 0),
                   "proth ulong boundary 2^63+1");
    TEST_CHECK_MSG(lmmp_is_proth_prime_(3, 62, NULL) == (ref_is_prime64((3ull << 62) + 1) ? 1 : 0),
                   "proth ulong boundary 3*2^62+1");
}

TEST_CASE("prime/proth", is_proth_prime_driver) {
    u64 seed = 0x6b33706137686975ull;
    /* 中尺寸双向对拍：t=33/34 顶值 k 使 nn=2（2-limb 专路径，含 ne<64 与 ne>=64），
       96 起恒多 limb 稀疏路径；全范围精确返回 0/1 */
    const int t_values[] = {33, 34, 40, 64, 65, 96, 100, 150};
    for (size_t t_index = 0; t_index < ARRAY_SIZE(t_values); ++t_index) {
        int t = t_values[t_index];
        for (int i = 0; i < 12; ++i) {
            u32 k;
            if (i < 3) k = 3;
            else if (i < 6) k = 0xffffffffu;
            else k = (u32)(xorshift64(&seed) | 1);
            int lm = lmmp_is_proth_prime_(k, t, NULL);
            bool ce = proth_cert_g(k, t, 17);
            TEST_CHECK_MSG(lm == (ce ? 1 : 0), "proth driver exact (all >= 2^64)");
        }
    }

    /* 大尺寸：被测预筛（单梯子），命中即证书复核；抽样合数反向验证 */
    struct proth_case { int t; int cap; bool hard; } bigs[] = {
        {200, 400, true}, {384, 200, false}, {521, 150, false},
        {1000, 100, false}, {2048, 60, false},
    };
    TEST_CHECK_MSG(lmmp_is_proth_prime_(233, 521, NULL) == 1, "proth anchor 233*2^521+1 prime");
    TEST_CHECK_MSG(proth_cert_g(233, 521, 17), "proth anchor 233*2^521+1 certified");
    TEST_CHECK_MSG(lmmp_is_proth_prime_(13, 1000, NULL) == 1, "proth anchor 13*2^1000+1 prime");
    TEST_CHECK_MSG(proth_cert_g(13, 1000, 17), "proth anchor 13*2^1000+1 certified");
    for (size_t b_index = 0; b_index < ARRAY_SIZE(bigs); ++b_index) {
        const struct proth_case b = bigs[b_index];
        int found = 0;
        for (u32 k = 3; (int)k < 2 * b.cap; k += 2) {
            int r = lmmp_is_proth_prime_(k, b.t, NULL);
            TEST_CHECK_MSG(r == 0 || r == 1, "proth tri-state valid");
            if (r == 1) {
                TEST_CHECK_MSG(proth_cert_g(k, b.t, 17), "proth big prime certified");
                found++;
            } else if ((k & 63) == 3) {
                TEST_CHECK_MSG(!proth_cert_g(k, b.t, 17), "proth big composite consistent");
            }
        }
        if (b.hard) TEST_CHECK_MSG(found >= 1, "proth big prime found");
    }

    /* 完全平方 k = s^2 且 t 偶：覆盖 2-limb 与多 limb 少 1 次平方快路径（含 ks=0 与 ks>0） */
    const int sq_ts[] = {64, 96, 128, 130, 192};
    for (size_t ti = 0; ti < ARRAY_SIZE(sq_ts); ++ti) {
        int t = sq_ts[ti];
        for (u32 s = 3; s <= 31; s += 2) {
            u32 k = s * s;
            int lm = lmmp_is_proth_prime_(k, t, NULL);
            bool ce = proth_cert_g(k, t, 17);
            TEST_CHECK_MSG(lm == (ce ? 1 : 0), "proth square-k even-n matches cert");
        }
        u32 kmax = 65535u * 65535u; /* 32 bit 最大奇平方 */
        TEST_CHECK_MSG(lmmp_is_proth_prime_(kmax, t, NULL) == (proth_cert_g(kmax, t, 17) ? 1 : 0),
                       "proth max square-k even-n matches cert");
    }

    /* 跨 limb 边界：t=128 (ks=0) 与 t=170 (ks=42, s+bk>64) 下的大奇 k 乘小底数检验 */
    TEST_CHECK_MSG(lmmp_is_proth_prime_(0xfffffffdu, 128, NULL) == (proth_cert_g(0xfffffffdu, 128, 17) ? 1 : 0),
                   "proth mul1 ks=0 large k");
    TEST_CHECK_MSG(lmmp_is_proth_prime_(0xffffffffu, 170, NULL) == (proth_cert_g(0xffffffffu, 170, 17) ? 1 : 0),
                   "proth mul1 ks=42 span limb");

#ifdef NDEBUG
    /* 大尺寸整块稀疏 Montgomery REDC 档（nn=313）：绕过试除，仅 release 执行 */
    TEST_CHECK_MSG(lmmp_is_proth_prime_(3, 19968, NULL) == 0, "proth large sparse redc composite");
    TEST_CHECK_MSG(!proth_cert_g(3, 19968, 1), "proth large sparse redc cert consistent");
#endif
}

TEST_CASE("prime/proth", is_proth_prime_constructed) {
    /* Fermat 合数（k=1，已证 F6..F9 均合）：nn 覆盖 2/3/5/9 limb */
    const int t_values[] = {64, 128, 256, 512};
    for (size_t t_index = 0; t_index < ARRAY_SIZE(t_values); ++t_index) {
        int t = t_values[t_index];
        TEST_CHECK_MSG(lmmp_is_proth_prime_(1, t, NULL) == 0, "fermat composite");
    }

    /* 奇指数代数分解：2^odd ≡ -1 (mod 3) ⟹ 3 | 2^189+1 */
    TEST_CHECK_MSG(lmmp_is_proth_prime_(1, 189, NULL) == 0, "algebraic factor 3");

    /* 小因子 Jacobi=0 出口：t 偶 ⟹ 2^t ≡ 1 (mod 3)，k ≡ 2 (mod 3) 即 3 | k*2^t+1 */
    TEST_CHECK_MSG(lmmp_is_proth_prime_(5, 100, NULL) == 0, "jacobi-zero factor 3");
}

TEST_CASE("prime/riesel", is_riesel_prime_small) {
    u64 seed = 0x72696573656c3634ull; /* "riesel64" */
    /* 穷举：奇 k ∈ [1,399] × n ∈ [1,20] */
    for (u32 k = 1; k < 400; k += 2) {
        for (u32 n = 1; n <= 20; ++n) {
            u64 N = ((u64)k << n) - 1;
            TEST_CHECK_MSG(lmmp_is_riesel_prime_(k, (mp_bitcnt_t)n, NULL) == (ref_is_prime64(N) ? 1 : 0),
                           "riesel small exhaustive");
        }
    }
    /* 随机：全域 32 位奇 k × n ∈ [1,32] */
    for (int i = 0; i < 800; ++i) {
        u32 k = (u32)xorshift64(&seed) | 1;
        u32 n = 1 + (u32)(xorshift64(&seed) % 32);
        u64 N = ((u64)k << n) - 1;
        TEST_CHECK_MSG(lmmp_is_riesel_prime_(k, (mp_bitcnt_t)n, NULL) == (ref_is_prime64(N) ? 1 : 0),
                       "riesel small random");
    }
    /* 跨 64 位边界：2^64-1（合数）与 2^61-1（M61 素数） */
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 64, NULL) == 0, "riesel boundary 2^64-1 composite");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 61, NULL) == 1, "riesel anchor M61 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 62, NULL) == (ref_is_prime64((3ull << 62) - 1) ? 1 : 0),
                   "riesel ulong boundary 3*2^62-1");
}

static inline mp_size_t riesel_limbs(mp_ptr dst, int t, mp_limb_t k) {
    mp_size_t n = k2t_limbs(dst, t, k, 0);
    lmmp_dec(dst);
    while (n > 1 && dst[n - 1] == 0) n--;
    return n;
}

TEST_CASE("prime/riesel", is_riesel_prime_2_and_n) {
    u64 seed = 0x72696573656c3132ull; /* "riesel12" */
    /* 2-limb 域（ne<64 与 ne>=64 边界）：与 is_prime_2_sw_ / grhmr_ 对拍 */
    const int t2_values[] = {33, 34, 48, 63, 64, 65, 80, 95};
    for (size_t ti = 0; ti < ARRAY_SIZE(t2_values); ++ti) {
        int t = t2_values[ti];
        for (int i = 0; i < 16; ++i) {
            u32 k;
            if (i == 0) k = 1;
            else if (i == 1) k = 3;
            else if (i == 2) k = 0xffffffffu;
            else k = (u32)(xorshift64(&seed) | 1);
            mp_limb_t N[4];
            mp_size_t nn = riesel_limbs(N, t, k);
            if (nn != 2) continue;
            int r = lmmp_is_riesel_prime_(k, t, NULL);
            TEST_CHECK_MSG(r == 0 || r == 1, "riesel 2-limb tri-state valid");
            int ref = lmmp_is_prime_2_(N[0], N[1], NULL) ? 1 : 0;
            TEST_CHECK_MSG(r == ref, "riesel 2-limb matches is_prime_2");
        }
    }

    /* 2-limb 已知素数锚点（含 ne<64、ne>=64 与 M127）及 2^128-1 边界 */
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 127, NULL) == 1, "riesel anchor M127 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 128, NULL) == 0, "riesel boundary 2^128-1 composite");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(107, 40, NULL) == 1, "riesel anchor 107*2^40-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 64, NULL) == 1, "riesel anchor 3*2^64-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(67, 65, NULL) == 1, "riesel anchor 67*2^65-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 76, NULL) == 1, "riesel anchor 3*2^76-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 94, NULL) == 1, "riesel anchor 3*2^94-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(77, 100, NULL) == 1, "riesel anchor 77*2^100-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 103, NULL) == 1, "riesel anchor 3*2^103-1 prime");

    /* 多 limb 已知素数锚点：M521、M607、3*2^143-1、17*2^150-1、87*2^200-1、3*2^206-1、3*2^391-1 */
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 521, NULL) == 1, "riesel anchor M521 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 607, NULL) == 1, "riesel anchor M607 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 143, NULL) == 1, "riesel anchor 3*2^143-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(17, 150, NULL) == 1, "riesel anchor 17*2^150-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(87, 200, NULL) == 1, "riesel anchor 87*2^200-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 206, NULL) == 1, "riesel anchor 3*2^206-1 prime");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(3, 391, NULL) == 1, "riesel anchor 3*2^391-1 prime");

    /* 多 limb 与 lmmp_prob_prime_n_ 双向对拍（含 kk=1 奇数指数、s=0、s=32..63） */
    const int tn_values[] = {96, 128, 192, 256, 384, 512};
    for (size_t ti = 0; ti < ARRAY_SIZE(tn_values); ++ti) {
        int t = tn_values[ti];
        for (int i = 0; i < 16; ++i) {
            u32 k = (i == 0) ? 1u : (i == 1) ? 3u : (u32)(xorshift64(&seed) | 1);
            mp_limb_t N[32];
            mp_size_t nn = riesel_limbs(N, t, k);
            if (nn <= 2) continue;
            int r = lmmp_is_riesel_prime_(k, t, NULL);
            TEST_CHECK_MSG(r == 0 || r == 1, "riesel multi-limb tri-state valid");
            int pr = lmmp_prob_prime_n_(N, nn, NULL);
            if (r == 1)
                TEST_CHECK_MSG(pr == 2, "riesel multi-limb prime passes bpsw");
            else
                TEST_CHECK_MSG(pr == 0, "riesel multi-limb composite fails bpsw");
        }
    }

    /* 多 limb 构造合数：2^(64m)-1、3 的倍数（7*2^100-1 与 5*2^99-1）及 hbits>64 跨 limb 大 k 对拍 */
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 192, NULL) == 0, "riesel composite 2^192-1");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(1, 512, NULL) == 0, "riesel composite 2^512-1");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(7, 100, NULL) == 0, "riesel composite factor 3 (7*2^100-1)");
    TEST_CHECK_MSG(lmmp_is_riesel_prime_(5, 99, NULL) == 0, "riesel composite factor 3 (5*2^99-1)");
    {
        const struct { int t; u32 k; } span_cases[] = {
            {100, 0xffffffffu}, {100, 0xfffffffdu}, {170, 0xffffffffu}, {170, 0xfffffff9u}
        };
        for (size_t i = 0; i < ARRAY_SIZE(span_cases); ++i) {
            mp_limb_t N[16];
            mp_size_t nn = riesel_limbs(N, span_cases[i].t, span_cases[i].k);
            int r = lmmp_is_riesel_prime_(span_cases[i].k, span_cases[i].t, NULL);
            TEST_CHECK_MSG(r == 0 || r == 1, "riesel hbits>64 tri-state valid");
            int pr = lmmp_prob_prime_n_(N, nn, NULL);
            TEST_CHECK_MSG(r == 1 ? (pr == 2) : (pr == 0), "riesel hbits>64 matches bpsw");
        }
    }
}

void test_proth(void) {
    TEST_RUN("prime/proth", is_proth_prime_small);
    TEST_RUN("prime/proth", is_proth_prime_driver);
    TEST_RUN("prime/proth", is_proth_prime_constructed);
    TEST_RUN("prime/riesel", is_riesel_prime_small);
    TEST_RUN("prime/riesel", is_riesel_prime_2_and_n);
}
