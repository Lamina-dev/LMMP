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

/* 标量档素性（u32/u64）与 next/prev prime 验证：ref_is_prime64 为
   2^64 确定性 Miller-Rabin 标量参考（64 位内简单参考允许域），
   双向硬断言（不能错判）。128 位档见 test_numth_prime2.cpp，
   >128 位档见 test_numth_prime_n.cpp / test_numth_proth.cpp。 */

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "lmmp/prime.h"
#include "prime/is_prime.h"
#include "cases.h"
#include "prime_ref.h"

/* 所有 16 位输入都覆盖短表的最后一个不大于 n 的位置。 */
TEST_CASE("prime/prime", short_table_lookup) {
    u32 prev = 0;
    for (u32 n = 0; n < 65536; ++n) {
        bool prime = ref_is_prime32(n);
        if (prime) prev = n;
        TEST_CHECK_EQ(lmmp_prev_prime_ulong_(n), (mp_limb_t)prev);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(n) == prime, "uint short table");
    }
}

TEST_CASE("prime/prime", hash_mr_boundaries) {
    /* 38745611 * 464947321 通过 2 和 2361，第三基底 9363 排除它。 */
    const u64 limit = 18014668034958131ULL;
    TEST_CHECK(!lmmp_is_prime_ulong_notrial_(limit));
    const u64 starts[] = {1ULL << 32, 684630005672341ULL, limit, 1ULL << 62, 1ULL << 63};
    for (size_t i = 0; i < ARRAY_SIZE(starts); ++i) {
        for (u64 n = starts[i] - 128; n <= starts[i] + 128; ++n) {
            bool prime = ref_is_prime64(n);
            TEST_CHECK_MSG(lmmp_is_prime_ulong_(n) == prime, "ulong MR boundary");
            if (n & 1) TEST_CHECK_MSG(lmmp_is_prime_ulong_notrial_(n) == prime, "notrial MR boundary");
        }
    }
    /* d 极短时 3 位首窗不能越界。 */
    for (int t = 32; t < 64; ++t) {
        for (u64 d = 1; d <= 7 && d <= (~0ULL >> t); d += 2) {
            u64 n = (d << t) + 1;
            TEST_CHECK_MSG(lmmp_is_prime_ulong_notrial_(n) == ref_is_prime64(n), "short MR exponent");
        }
    }
}

/* 双基底交错幂，覆盖短表界、短指数及免试除入口。 */
TEST_CASE("prime/prime", is_prime_uint_ulong_notrial) {
    u64 seed = 0xfeed0912eadc23aeull;
    for (u32 n = 0; n < 10000; ++n) {
        bool expect = ref_is_prime32(n);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(n) == expect, "is_prime_uint small");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(n) == expect, "is_prime_ulong small");
    }

    for (int i = 0; i < 2000; ++i) {
        u64 n = xorshift64(&seed);
        bool expect = ref_is_prime64(n);
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(n) == expect, "is_prime_ulong random");
        if (n > 2 && (n & 1)) TEST_CHECK_MSG(lmmp_is_prime_ulong_notrial_(n) == expect, "is_prime_notrial random");
    }
}

TEST_CASE("prime/prime", is_prime_u32_tiers) {
    u64 seed = 0xc0ffee123456789ull;

    /* 2^31 档界两侧稠密扫描 */
    for (u32 n = 0x7ffffc00u; n <= 0x80000400u; n += 2) {
        u32 m = n | 1;
        bool expect = ref_is_prime32(m);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(m) == expect, "is_prime_uint 2^31 tier");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(m) == expect, "is_prime_ulong 2^31 tier");
    }

    /* u32 顶部（n>=2^31 档上端；计数式循环避免 u32 回绕死循环） */
    for (u32 j = 0; j < 128; ++j) {
        u32 m = 0xffffff01u + 2 * j;
        bool expect = ref_is_prime32(m);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(m) == expect, "is_prime_uint top tier");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(m) == expect, "is_prime_ulong top tier");
    }

    /* 短表界与 next_prime 拐角 */
    for (u32 n = 65400; n <= 65700; ++n) {
        bool expect = ref_is_prime32(n);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(n) == expect, "is_prime_uint short-table edge");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(n) == expect, "is_prime_ulong short-table edge");
    }

    /* d 退化：n-1 = 2^t（ebits=1），含 Fermat 素数 3/5/17/257/65537 与合数 2^31+1 */
    for (u32 t = 1; t <= 31; ++t) {
        u32 m = (1u << t) + 1;
        bool expect = ref_is_prime32(m);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(m) == expect, "is_prime_uint d=1");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(m) == expect, "is_prime_ulong d=1");
    }

    /* notrial 直调小奇数（覆盖基底大于输入的情形；契约域 n>2 奇） */
    for (u32 m = 3; m <= 3001; m += 2) {
        bool expect = ref_is_prime32(m);
        TEST_CHECK_MSG(lmmp_is_prime_ulong_notrial_(m) == expect, "notrial small direct");
    }

    /* 随机 u32 大样本 + 档界邻域加密 */
    lmmp_prime_ctx_t* ctx_nt = lmmp_prime_ctx_init_(NULL, 0, LMMP_PRIME_CTX_DEFAULT);
    lmmp_prime_ctx_set_sieved_hint_(ctx_nt, LIMB_MAX);
    for (int i = 0; i < 20000; ++i) {
        u32 m = (u32)(xorshift64(&seed) >> (i % 2 ? 32 : 0));
        if (i % 3 == 0) m = 0x7fffffffu - (m & 0xffffu);
        if (i % 3 == 1) m = 0xffffffffu - (m & 0xffffu);
        m |= 1;
        if (m < 3) m = 3;
        bool expect = ref_is_prime32(m);
        TEST_CHECK_MSG(lmmp_is_prime_uint_(m) == expect, "is_prime_uint random u32");
        TEST_CHECK_MSG(lmmp_is_prime_uint_ctx_(m, ctx_nt) == expect, "is_prime_uint_ctx random u32");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_(m) == expect, "is_prime_ulong random u32");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_ctx_(m, ctx_nt) == expect, "is_prime_ulong_ctx random u32");
        TEST_CHECK_MSG(lmmp_is_prime_ulong_notrial_(m) == expect, "notrial random u32");
    }
    lmmp_prime_ctx_free_(ctx_nt);

    /* next_prime u32 区段拐角：返回值与间隔无素数 */
    const u32 starts[] = {65521, 65522, 0x7ffffff0u, 0xfffff000u};
    for (size_t s_index = 0; s_index < ARRAY_SIZE(starts); ++s_index) {
        u32 s = starts[s_index];
        u32 p = (u32)lmmp_next_prime_ulong_(s);
        TEST_CHECK_MSG(p > s && ref_is_prime32(p), "next_prime u32 corner hit");
        for (u32 m = (s + 1) | 1; m < p; m += 2)
            TEST_CHECK_MSG(!ref_is_prime32(m), "next_prime u32 corner gap");
    }
}

TEST_CASE("prime/prime", next_prev_prime) {
    // 小范围穷举
    for (mp_limb_t n = 0; n < 1200; ++n) {
        mp_limb_t next = lmmp_next_prime_ulong_(n);
        if (n < 2) {
            TEST_CHECK_EQ(next, 2u);
        } else {
            bool found = false;
            for (mp_limb_t k = n + 1; k < 100000; ++k) {
                if (ref_is_prime64(k)) { TEST_CHECK_EQ(next, k); found = true; break; }
            }
            TEST_CHECK(found);
        }
        mp_limb_t p = lmmp_prev_prime_ulong_(n);
        if (n < 2) TEST_CHECK_EQ(p, 0u);
        else {
            bool found = false;
            for (mp_limb_t k = n;; --k) {
                if (ref_is_prime64(k)) { TEST_CHECK_EQ(p, k); found = true; break; }
            }
            TEST_CHECK(found);
        }
    }

    // 随机 64 位附近
    u64 seed = 0x230bc3ae812873c0ull;
    for (int i = 0; i < 60; ++i) {
        mp_limb_t n = xorshift64(&seed) | 1;
        if (n < 2) n = 2;
        mp_limb_t next = lmmp_next_prime_ulong_(n);
        TEST_CHECK_MSG(next > n, "next_prime > n");
        TEST_CHECK_MSG(ref_is_prime64(next), "next_prime is prime");
        if (next > n + 1) {
            for (mp_limb_t k = n + 1; k < next; ++k) TEST_CHECK_MSG(!ref_is_prime64(k), "next_prime no gap prime");
        }
        mp_limb_t p = lmmp_prev_prime_ulong_(n);
        TEST_CHECK_MSG(p > 0, "prev_prime nonzero for n >= 2");
        if (p > 0) {
            TEST_CHECK_MSG(ref_is_prime64(p), "prev_prime is prime");
            TEST_CHECK_MSG(p <= n, "prev_prime <= n");
            for (mp_limb_t k = p + 1; k <= n; ++k) TEST_CHECK_MSG(!ref_is_prime64(k), "prev_prime no gap prime");
        }
    }
}

TEST_CASE("prime/prime", mulmod_powmod) {
    u64 seed = 0x2cbea9127ca8019full;
    for (int i = 0; i < 400; ++i) {
        mp_limb_t mod = xorshift64(&seed) | 3;  // 避免过小且保证奇
        mp_limb_t a = xorshift64(&seed) % mod;
        mp_limb_t b = xorshift64(&seed) % mod;
        mp_limb_t q = 0;
        mp_limb_t r = lmmp_mulmod_ulong_(a, b, mod, &q);
        /* q*mod + r == a*b（mullh 独立重建全积与商积） */
        mp_limb_t prod[2], qm[2];
        lmmp_mullh_(a, b, prod);
        lmmp_mullh_(q, mod, qm);
        mp_limb_t lo = qm[0] + r;
        mp_limb_t cy = lo < qm[0] ? 1 : 0;
        mp_limb_t hi = qm[1] + cy;
        TEST_CHECK_MSG(hi == prod[1] && lo == prod[0], "mulmod relation");
        TEST_CHECK_MSG(r < mod, "mulmod rem bound");
    }

    for (int i = 0; i < 300; ++i) {
        u32 mod = (u32)(xorshift64(&seed) | 3);
        u32 base = (u32)(xorshift64(&seed) % mod);
        mp_limb_t exp = xorshift64(&seed) & 0xffff;
        u32 r = lmmp_powmod_uint_odd_(base, exp, mod);
        TEST_CHECK_EQ(r, (u32)mod_pow64(base, exp, mod));
    }

    for (int i = 0; i < 300; ++i) {
        mp_limb_t mod = xorshift64(&seed) | 3;
        mp_limb_t base = xorshift64(&seed) % mod;
        mp_limb_t exp = xorshift64(&seed) & 0xffff;
        mp_limb_t r = lmmp_powmod_ulong_odd_(base, exp, mod);
        TEST_CHECK_EQ(r, mod_pow64(base, exp, mod));
    }
}

void test_prime_uint(void) {
    TEST_RUN("prime/prime", short_table_lookup);
    TEST_RUN("prime/prime", hash_mr_boundaries);
    TEST_RUN("prime/prime", is_prime_uint_ulong_notrial);
    TEST_RUN("prime/prime", is_prime_u32_tiers);
    TEST_RUN("prime/prime", next_prev_prime);
    TEST_RUN("prime/prime", mulmod_powmod);
}
