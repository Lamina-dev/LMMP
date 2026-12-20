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

#include "impl/mod_1.h"
#include "impl/trialdiv.h"
#include "lmmp/numth.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "cases.h"
#include "support/lmmp_test_utils.h"

#include <string.h>

// 恒等式重建：q*d + r == n 且 r < d（乘法/加法全用库内路径）
static void verify_div_relation(const mp_limb_t* n, mp_size_t na, const mp_limb_t* d, mp_size_t nb,
                         const mp_limb_t* q, mp_size_t qn, const mp_limb_t* r, mp_size_t rn) {
    TEST_CHECK_MSG(mpn_cmp(r, rn, d, nb) < 0, "r < d");

    mp_ptr t = alloc_limbs(na + 1);
    if (qn >= nb)
        lmmp_mul_(t, q, qn, d, nb);
    else
        lmmp_mul_(t, d, nb, q, qn);
    // t += r：r 零垫到 na+1 长后 add_n
    mp_ptr rpad = alloc_limbs(na + 1);
    memset(rpad, 0, (size_t)(na + 1) * 8);
    memcpy(rpad, r, (size_t)rn * 8);
    lmmp_add_n_(t, t, rpad, na + 1);
    TEST_CHECK_MSG(mpn_eq(t, na + 1, n, na), "q*d+r == n");
    lmmp_free(t);
    lmmp_free(rpad);
}

TEST_CASE("div/single", div_1_mod_1) {
    u64 seed = 0x3141592653589793ull;
    for (size_t n = 1; n <= 80; ++n) {
        for (int iter = 0; iter < 10; ++iter) {
            mp_ptr a = alloc_limbs(n), q = alloc_limbs(n + 1), t = alloc_limbs(n + 1),
                   acopy = alloc_limbs(n);
            random_limbs(a, n, &seed);
            u64 x = xorshift64(&seed) | 1;

            u64 rem = lmmp_mod_1_(a, n, x);
            TEST_CHECK(rem < x);
            u64 ret_rem = lmmp_div_1_(q, a, n, x);
            TEST_CHECK_EQ(ret_rem, rem);

            // mod_preinv_1: 同一 (x) 的预备逆元版，结果与 mod_1_ 一致
            u64 k = lmmp_leading_zeros_(x);
            u64 inv = lmmp_inv_1_(x << k);
            u64 rem_pi = lmmp_mod_preinv_1_(a, n, x, inv, k);
            TEST_CHECK_EQ(rem_pi, rem);

            // 重建：q*x + rem == a
            u64 hi = lmmp_mul_1_(t, q, n, x);
            t[n] = hi;
            add_small_inplace(t, n + 1, rem);
            TEST_CHECK(mpn_eq(t, n + 1, a, n));

            // div_1_s: 归一化单精度除法（x 顶位为 1 档），结果与 div_1 一致
            if (n > 1 && x >= LIMB_B_2) {
                memcpy(acopy, a, n * 8);
                u64 qh = lmmp_div_1_s_(q, acopy, n, x);
                TEST_CHECK_EQ(acopy[0], rem);
                TEST_CHECK_EQ(qh, q[n - 1]);  // 商顶 limb
                // 商低 n-1 limbs 与 div_1 一致（div_1 已由重建验证）
                mp_ptr q2 = alloc_limbs(n + 1);
                lmmp_div_1_(q2, a, n, x);
                TEST_CHECK_EQ(memcmp(q, q2, (n - 1) * 8), 0);
                lmmp_free(q2);
            }

            lmmp_free(a); lmmp_free(q); lmmp_free(t); lmmp_free(acopy);
        }
    }
}

TEST_CASE("div/single", mod_preinv_1_boundary) {
    // 定向边界除数：x=1(k=63) / 2 的幂 / 归一化档(k=0, MSB=1) / B-1 档 / 一般奇偶
    const u64 divisors[] = {
        1, 2, 3, 5, 7, 0xFFFF, 0x100000001ull,
        1ull << 62, (1ull << 62) + 1, (1ull << 62) - 1,
        1ull << 63, (1ull << 63) + 1, (1ull << 63) - 1,
        ~0ull, ~0ull - 1ull, ~0ull - 2ull, 0x123456789ABCDEFFull,
    };
    u64 seed = 0x89ABCDEF01234567ull;
    for (size_t x_index = 0; x_index < ARRAY_SIZE(divisors); ++x_index) {
        u64 x = divisors[x_index];
        const u64 k = lmmp_leading_zeros_(x);
        const u64 inv = lmmp_inv_1_(x << k);
        for (size_t n = 1; n <= 34; ++n) {
            for (int iter = 0; iter < 6; ++iter) {
                mp_ptr a = alloc_limbs(n);
                random_limbs(a, n, &seed);
                u64 rem = lmmp_mod_1_(a, n, x);
                u64 rem_pi = lmmp_mod_preinv_1_(a, n, x, inv, k);
                TEST_CHECK_EQ(rem_pi, rem);
                TEST_CHECK(rem_pi < x);

                // 高位 0 容忍档：契约未要求归一化
                a[n - 1] = 0;
                rem = lmmp_mod_1_(a, n, x);
                rem_pi = lmmp_mod_preinv_1_(a, n, x, inv, k);
                TEST_CHECK_EQ(rem_pi, rem);
                lmmp_free(a);
            }
        }
    }
}

TEST_CASE("div/single", mod_1_cps_powers) {
    /* 检查所有归一化移位量，特别是首项恰好需要归零的 2 的幂。 */
    for (int bit = 0; bit < LIMB_BITS; ++bit) {
        const mp_limb_t d = (mp_limb_t)1 << bit;
        const mp_limb_t divisors[] = {d - 1, d, d + 1, d | (d - 1)};
        for (size_t i = 0; i < ARRAY_SIZE(divisors); ++i) {
            const mp_limb_t x = divisors[i];
            if (!x) continue;
            mp_limb_t cps[LMMP_MOD_1S_8P_CPS_SIZE];
            mp_limb_t a[LMMP_MOD_1S_8P_CPS_SIZE] = {0}, q[LMMP_MOD_1S_8P_CPS_SIZE];
            if (x < LIMB_B_8) lmmp_mod_1s_8p_cps_(cps, x);
            else lmmp_mod_1_4p_cps_(cps, x);
            const int size = x < LIMB_B_8 ? LMMP_MOD_1S_8P_CPS_SIZE : LMMP_MOD_1_4P_CPS_SIZE;
            for (int j = 2; j < size; ++j) {
                a[j - 1] = 1;
                TEST_CHECK_EQ(cps[j], lmmp_div_1_(q, a, (mp_size_t)j, x));
                a[j - 1] = 0;
            }
        }
    }
}

static void check_mod_1_all_paths(const mp_limb_t* a, mp_size_t n, u64 x, u64 expected) {
    TEST_CHECK_EQ(lmmp_mod_1_(a, n, x), expected);
    TEST_CHECK_EQ(lmmp_div_1_(NULL, a, n, x), expected);
    mp_limb_t cps[LMMP_MOD_1S_8P_CPS_SIZE];
    if (n >= 2) {
        lmmp_mod_1_1p_cps_(cps, x);
        TEST_CHECK_EQ(lmmp_mod_1_1p_(a, n, x, cps), expected);
    }
    if (x < LIMB_B_2) {
        lmmp_mod_1s_2p_cps_(cps, x);
        TEST_CHECK_EQ(lmmp_mod_1s_2p_(a, n, x, cps), expected);
    }
    if (x < LIMB_B_4) {
        lmmp_mod_1s_4p_cps_(cps, x);
        TEST_CHECK_EQ(lmmp_mod_1s_4p_(a, n, x, cps), expected);
    }
    lmmp_mod_1_4p_cps_(cps, x);
    TEST_CHECK_EQ(lmmp_mod_1_4p_(a, n, x, cps), expected);
    if (x < LIMB_B_8) {
        lmmp_mod_1s_8p_cps_(cps, x);
        TEST_CHECK_EQ(lmmp_mod_1s_8p_(a, n, x, cps), expected);
    }
    TEST_CHECK_EQ(lmmp_mod_1_chunk_(a, n, x), expected);
    if (x & 1ull) {
        mp_limb_t dinv = lmmp_binvert_ulong_(x);
        lmmp_mod_1_4p_cps_(cps, x);
        TEST_CHECK_EQ(lmmp_mod_1_pre_4p_blk_(a, n, x, cps, dinv), expected);
        TEST_CHECK_EQ(lmmp_mod_8chunk_1_(a, n, x, dinv, cps[3], cps[2]), expected);
    }
}

TEST_CASE("div/single", mod_1_multi_path_relation) {
    const u64 divisors[] = {
        1, 2, 3, 5, 7, 65537, 3ull << 62, 5ull << 59, 7ull << 55, (1ull << 48) - 1,
        LIMB_MAX / 9, LIMB_B_8 - 1, LIMB_B_8, LIMB_B_8 + 1,
        0x3333333333333334ull, LIMB_B_4 - 1, LIMB_B_4, LIMB_B_4 + 1,
        LIMB_MAX / 3, LIMB_MAX / 3 + 1, 0x5555555555555556ull,
        0x7fffffff00000001ull, LIMB_B_2 - 1, LIMB_B_2, LIMB_B_2 + 1,
        ~0ull - 2ull, ~0ull - 1ull, ~0ull, 0x123456789ABCDEFFull,
    };
// 禁用的阈值没有可分配的相邻长度，改测大输入。
#define MOD_LENGTHS(t) ((t) == MP_SIZE_MAX ? 4095 : (t) > 1 ? (t) - 1 : 1), \
                       ((t) == MP_SIZE_MAX ? 4096 : (t)), ((t) == MP_SIZE_MAX ? 4097 : (t) + 1)
    const size_t lens[] = {
        MOD_LENGTHS(MOD_1_1P_THRESHOLD), MOD_LENGTHS(MOD_1S_2P_THRESHOLD), MOD_LENGTHS(MOD_1S_4P_THRESHOLD),
        MOD_LENGTHS(MOD_1_4P_THRESHOLD), MOD_LENGTHS(MOD_1_MID_4P_THRESHOLD),
        MOD_LENGTHS(MOD_1_CHUNK_THRESHOLD), MOD_LENGTHS(MOD_1_MID_CHUNK_THRESHOLD),
        MOD_LENGTHS(MOD_1_SMALL_CHUNK_THRESHOLD), MOD_LENGTHS(MOD_1_PRE_4P_THRESHOLD),
        MOD_LENGTHS(MOD_1_PRE_CHUNK_THRESHOLD), MOD_LENGTHS(MOD_1_PRE_MID_CHUNK_THRESHOLD),
        MOD_LENGTHS(MOD_1_PRE_SMALL_CHUNK_THRESHOLD),
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 16, 17, 23, 24, 25,
        31, 32, 33, 63, 64, 65, 95, 96, 97, 127, 128, 129, 255, 256, 257, 512
    };
#undef MOD_LENGTHS
    u64 seed = 0x517CC1B727220A95ull;
    for (size_t li = 0; li < ARRAY_SIZE(lens); ++li) {
        size_t n = lens[li];
        mp_ptr a = alloc_limbs(n), q = alloc_limbs(n + 1), t = alloc_limbs(n + 1);
        for (int pat = 0; pat < 4; ++pat) {
            if (pat == 0) {
                random_limbs(a, n, &seed);
            } else if (pat == 1) {
                for (size_t j = 0; j < n; ++j) a[j] = ~0ull;
            } else if (pat == 2) {
                random_limbs(a, n, &seed);
                a[n - 1] = 0;
            } else {
                memset(a, 0, n * sizeof(*a));
            }
            for (size_t di = 0; di < ARRAY_SIZE(divisors); ++di) {
                u64 x = divisors[di];
                if (pat == 2 && (di % 4 != 0)) continue;
                u64 rem = lmmp_div_1_(q, a, n, x);
                TEST_CHECK_MSG(rem < x, "div_1 r < x");
                u64 cy = lmmp_mul_1_(t, q, n, x);
                t[n] = cy + lmmp_add_1_(t, t, n, rem);
                TEST_CHECK_MSG(mpn_eq(t, n + 1, a, n), "div_1 q*x+r == a");
                check_mod_1_all_paths(a, n, x, rem);
            }
        }
        lmmp_free(a);
        lmmp_free(q);
        lmmp_free(t);
    }
}

TEST_CASE("div/general", div_general_relation) {
    u64 seed = 0x2718281828459045ull;
    const mp_size_t sizes[][2] = {
        {2, 1}, {3, 1}, {5, 2}, {10, 3}, {20, 5}, {30, 10},
        {50, 10}, {80, 20}, {120, 30}, {200, 50}, {350, 80},
        {600, 120}, {900, 200}, {1400, 300}, {1900, 400}, {2500, 500}
    };
    for (size_t c_index = 0; c_index < ARRAY_SIZE(sizes); ++c_index) {
        const mp_size_t *c = sizes[c_index];
        mp_size_t na = c[0], nb = c[1];
        mp_ptr n = alloc_limbs(na), d = alloc_limbs(nb);
        mp_ptr q = alloc_limbs(na - nb + 1), r = alloc_limbs(nb);
        random_limbs(n, na, &seed);
        random_limbs(d, nb, &seed);  // MSB=1，除数归一化

        lmmp_div_(q, r, n, na, d, nb);
        verify_div_relation(n, na, d, nb, q, na - nb + 1, r, nb);

        lmmp_free(n); lmmp_free(d); lmmp_free(q); lmmp_free(r);
    }
}

TEST_CASE("div/normalized", div_s_normalized_relation) {
    u64 seed = 0x0badcafef00dfaceull;
    const mp_size_t sizes[][2] = {
        {3, 1}, {4, 2}, {10, 3}, {30, 10}, {60, 20}, {120, 40},
        {300, 80}, {700, 150}, {1200, 300}, {1900, 400},
        // 短商大除数路径：覆盖 nq < MUL_TOOM22_THRESHOLD 且 nb > PART_SIZE + nq 两侧边界与大尺寸
        {PART_SIZE + 1, PART_SIZE},
        {PART_SIZE + 2, PART_SIZE + 1},
        {PART_SIZE + 3, PART_SIZE + 2},
        {PART_SIZE + 4, PART_SIZE + 2},
        {PART_SIZE + 25, PART_SIZE + 19},
        {600 + 1, 600},
        {600 + 2, 600},
        {600 + 3, 600},
        {600 + 7, 600},
        {600 + 19, 600},
        {600 + 20, 600},
        {600 + 25, 600},
        {1400 + 1, 1400},
        {1400 + 12, 1400},
        {1400 + 19, 1400},
        {1400 + 24, 1400}
    };
    for (size_t c_index = 0; c_index < ARRAY_SIZE(sizes); ++c_index) {
        const mp_size_t *c = sizes[c_index];
        mp_size_t na = c[0], nb = c[1];
        mp_ptr numa = alloc_limbs(na), numb = alloc_limbs(nb), nsave = alloc_limbs(na);
        mp_ptr q = alloc_limbs(na - nb + 2);
        for (int mode = 0; mode < 4; ++mode) {
            random_limbs(numa, na, &seed);
            random_limbs(numb, nb, &seed);  // MSB=1，已归一化
            if (mode == 1 && na > nb) {
                // 触发 qh == 1
                memcpy(numa + (na - nb), numb, (size_t)nb * 8);
                numa[na - 1] = ~(u64)0;
                numb[nb - 1] = LIMB_B_2;
            } else if (mode == 2 && na > nb + 1 && nb > na - nb) {
                // 定向触发低段借位修正（除数顶 limb 极小而低段全 FF）
                memset(numb, 0xFF, (size_t)nb * 8);
                numb[nb - 1] = LIMB_B_2;
                for (mp_size_t k = 0; k < na - nb; ++k) numb[nb - 2 - k] = 0;
                memset(numa, 0, (size_t)na * 8);
                numa[na - 1] = LIMB_B_2;
            } else if (mode == 3) {
                // 全 FF 极端输入
                memset(numa, 0xFF, (size_t)na * 8);
                memset(numb, 0xFF, (size_t)nb * 8);
            }
            memcpy(nsave, numa, (size_t)na * 8);

            mp_limb_t qh = lmmp_div_s_(q, numa, na, numb, nb);
            // 完整商 = q[0..na-nb-1] ++ [qh]，余数 = [numa, nb]
            q[na - nb] = qh;
            verify_div_relation(nsave, na, numb, nb, q, na - nb + 1, numa, nb);
        }

        lmmp_free(numa); lmmp_free(numb); lmmp_free(nsave); lmmp_free(q);
    }
}

TEST_CASE("div/general", div_shortq_and_aliasing) {
    u64 seed = 0x55AA33CC99661188ull;
    const mp_size_t sizes[][2] = {
        {3, 3}, {4, 4}, {5, 3}, {258, 257}, {260, 257},
        {520, 519}, {525, 518}, {600 + 1, 600}, {600 + 2, 600},
        {600 + 7, 600}, {600 + 19, 600}, {600 + 25, 600},
        {1200 + 1, 1200}, {1200 + 15, 1200}
    };
    for (size_t c_index = 0; c_index < ARRAY_SIZE(sizes); ++c_index) {
        const mp_size_t *c = sizes[c_index];
        mp_size_t na = c[0], nb = c[1];
        mp_ptr n0 = alloc_limbs(na), d0 = alloc_limbs(nb);
        mp_ptr nbuf = alloc_limbs(na), dbuf = alloc_limbs(nb);
        mp_ptr q = alloc_limbs(na - nb + 1), r = alloc_limbs(nb);
        mp_ptr q_ref = alloc_limbs(na - nb + 1), r_ref = alloc_limbs(nb);

        for (int unnorm = 0; unnorm < 2; ++unnorm) {
            random_limbs(n0, na, &seed);
            random_limbs(d0, nb, &seed);
            if (unnorm) d0[nb - 1] >>= (xorshift64(&seed) % 63 + 1);
            if (d0[nb - 1] == 0) d0[nb - 1] = 1;

            lmmp_div_(q_ref, r_ref, n0, na, d0, nb);
            verify_div_relation(n0, na, d0, nb, q_ref, na - nb + 1, r_ref, nb);

            // eqsep: dstr == numa
            memcpy(nbuf, n0, (size_t)na * 8);
            lmmp_div_(q, nbuf, nbuf, na, d0, nb);
            TEST_CHECK(mpn_eq(q, na - nb + 1, q_ref, na - nb + 1));
            TEST_CHECK(mpn_eq(nbuf, nb, r_ref, nb));

            // eqsep: dstr == numb
            memcpy(dbuf, d0, (size_t)nb * 8);
            lmmp_div_(q, dbuf, n0, na, dbuf, nb);
            TEST_CHECK(mpn_eq(q, na - nb + 1, q_ref, na - nb + 1));
            TEST_CHECK(mpn_eq(dbuf, nb, r_ref, nb));

            // NULL 输出指针：仅求商 / 仅求余
            lmmp_div_(q, NULL, n0, na, d0, nb);
            TEST_CHECK(mpn_eq(q, na - nb + 1, q_ref, na - nb + 1));
            lmmp_div_(NULL, r, n0, na, d0, nb);
            TEST_CHECK(mpn_eq(r, nb, r_ref, nb));
        }

        lmmp_free(n0); lmmp_free(d0); lmmp_free(nbuf); lmmp_free(dbuf);
        lmmp_free(q); lmmp_free(r); lmmp_free(q_ref); lmmp_free(r_ref);
    }
}

TEST_CASE("div/mulinv", div_mulinv_paths) {
    u64 seed = 0x9e3779b97f4a7c15ull;
    typedef struct {
        mp_size_t nb, nq, ni_override;
    } MulinvCase;
    const MulinvCase cases[] = {
        /* 普通乘法档（nb < DIV_MULINV_MODM_THRESHOLD）与阈值两侧 */
        {40, 80, 0},
        {DIV_MULINV_MODM_THRESHOLD > 1 ? DIV_MULINV_MODM_THRESHOLD - 1 : 1, 1200, 0},
        {DIV_MULINV_MODM_THRESHOLD, 1200, 0},
        /* mn == nb（梅森分发与 FFT 缓存档）及奇数商/单块/1 limb 尾块 */
        {64, 64, 64},
        {128, 256, 0},
        {384, 767, 0},
        {512, 1024, 0},
        {512, 2049, 0},
        {576, 2305, 0},
        {1024, 2047, 0},
        {1024, 2048, 0},
        {1024, 4103, 0},
        /* mn > nb（非对齐尺寸） */
        {DIV_MULINV_MODM_CACHE_THRESHOLD > 1 ? DIV_MULINV_MODM_CACHE_THRESHOLD - 1 : 1, 2280, 0},
        {DIV_MULINV_MODM_CACHE_THRESHOLD, 2284, 0},
        {571, 2284, 0},
#ifdef NDEBUG
        /* Release 下覆盖大块长（含 DIV_MULINV_MUL_CACHE_THRESHOLD 及其两侧，以及 mn > nb） */
        {1728, 5184, 0},
        {DIV_MULINV_MUL_CACHE_THRESHOLD, 2 * DIV_MULINV_MUL_CACHE_THRESHOLD, DIV_MULINV_MUL_CACHE_THRESHOLD},
        {DIV_MULINV_MUL_CACHE_THRESHOLD + 64, 2 * (DIV_MULINV_MUL_CACHE_THRESHOLD + 64),
         DIV_MULINV_MUL_CACHE_THRESHOLD + 64},
#endif
    };

    for (size_t c_index = 0; c_index < ARRAY_SIZE(cases); ++c_index) {
        const mp_size_t nb = cases[c_index].nb;
        const mp_size_t nq = cases[c_index].nq;
        const mp_size_t na = nb + nq;
        const mp_size_t ni =
            cases[c_index].ni_override ? cases[c_index].ni_override : lmmp_div_inv_size_(nq, nb);

        mp_ptr n0 = alloc_limbs(na), n_work = alloc_limbs(na), n_ref = alloc_limbs(na);
        mp_ptr d = alloc_limbs(nb), inv = alloc_limbs(ni);
        mp_ptr q = alloc_limbs(nq + 1), q_ref = alloc_limbs(nq + 1);

        for (int mode = 0; mode < 4; ++mode) {
            random_limbs(n0, na, &seed);
            random_limbs(d, nb, &seed);
            if (mode == 1) {
                /* 触发 inv_prediv_ 顶 ni+1 limb 全 FF 溢出路径及 qh == 1 */
                memset(d + (nb > ni + 1 ? nb - (ni + 1) : 0), 0xFF,
                       (size_t)(nb > ni + 1 ? ni + 1 : nb) * sizeof(mp_limb_t));
                memset(n0 + nq, 0xFF, (size_t)nb * sizeof(mp_limb_t));
            } else if (mode == 2) {
                /* 精确整除（余数全 0）：覆盖 mn == nb 下 R = 0 与 t = LIMB_MAX 边界 */
                mp_ptr qt = alloc_limbs(nq);
                random_limbs(qt, nq, &seed);
                if (nq >= nb) lmmp_mul_(n0, qt, nq, d, nb);
                else lmmp_mul_(n0, d, nb, qt, nq);
                lmmp_free(qt);
            } else if (mode == 3) {
                /* 极小高位除数 + 全 FF 低段，增大试商修正次数 */
                memset(d, 0xFF, (size_t)nb * sizeof(mp_limb_t));
                d[nb - 1] = LIMB_B_2;
                memset(n0, 0xFF, (size_t)na * sizeof(mp_limb_t));
            }

            memcpy(n_work, n0, (size_t)na * sizeof(mp_limb_t));
            memcpy(n_ref, n0, (size_t)na * sizeof(mp_limb_t));
            lmmp_inv_prediv_(inv, d, nb, ni);
            mp_limb_t qh = lmmp_div_mulinv_(q, n_work, na, d, nb, inv, ni);
            mp_limb_t qh_ref = lmmp_div_s_(q_ref, n_ref, na, d, nb);
            TEST_CHECK_EQ(qh, qh_ref);
            TEST_CHECK(mpn_eq(q, nq, q_ref, nq));
            TEST_CHECK(mpn_eq(n_work, nb, n_ref, nb));
            q[nq] = qh;
            verify_div_relation(n0, na, d, nb, q, nq + 1, n_work, nb);
        }

        lmmp_free(n0);
        lmmp_free(n_work);
        lmmp_free(n_ref);
        lmmp_free(d);
        lmmp_free(inv);
        lmmp_free(q);
        lmmp_free(q_ref);
    }
}

TEST_CASE("div/basecase_divide", div_basecase_vs_divide) {
    u64 seed = 0x1020304050607080ull;
    const mp_size_t sizes[][2] = {
        {6, 3}, {10, 4}, {20, 6}, {40, 10}, {60, 20}, {100, 30}, {160, 40}, {220, 50}
    };
    for (size_t c_index = 0; c_index < ARRAY_SIZE(sizes); ++c_index) {
        const mp_size_t *c = sizes[c_index];
        mp_size_t na = c[0], nb = c[1];
        if (na < nb + 1) continue;
        mp_ptr numa1 = alloc_limbs(na);
        mp_ptr numa2 = alloc_limbs(na);
        mp_ptr numb = alloc_limbs(nb);
        mp_ptr q1 = alloc_limbs(na - nb + 1);
        mp_ptr q2 = alloc_limbs(na - nb + 1);
        random_limbs(numa1, na, &seed);
        random_limbs(numb, nb, &seed);
        memcpy(numa2, numa1, na * 8);

        mp_limb_t inv21 = lmmp_inv_2_1_(numb[nb - 1], numb[nb - 2]);
        mp_limb_t qh1 = lmmp_div_basecase_(q1, numa1, na, numb, nb, inv21);

        // basecase 自身恒等式（全部尺寸；小除数档无 divide 对照时是唯一验证）
        {
            q1[na - nb] = qh1;
            verify_div_relation(numa2, na, numb, nb, q1, na - nb + 1, numa1, nb);
        }

        // div_divide_ 的前置条件为 nb>=6 且 na>=2*nb。
        if (nb >= 6 && na >= 2 * nb) {
            mp_limb_t qh2 = lmmp_div_divide_(q2, numa2, na, numb, nb, inv21);
            TEST_CHECK_EQ(qh1, qh2);
            for (mp_size_t i = 0; i < na - nb; ++i) TEST_CHECK_EQ(q1[i], q2[i]);
            for (mp_size_t i = 0; i < nb; ++i) TEST_CHECK_EQ(numa1[i], numa2[i]);
        }

        lmmp_free(numa1); lmmp_free(numa2); lmmp_free(numb); lmmp_free(q1); lmmp_free(q2);
    }
}

/*
    inv_1 契约：inv = floor((B^2-1)/x) - B，即 x*(B+inv) ∈ (B^2-1-x, B^2-1]。
    积经 mul_1 双 limb 折算（x*B 并入高半，无溢出）。
*/
TEST_CASE("div/inv", inv_1_inv_2_1) {
    u64 seed = 0x0f0e0d0c0b0a0908ull;

    for (int i = 0; i < 500; ++i) {
        u64 x = xorshift64(&seed) | LIMB_B_2;  // inv_1_ 要求 MSB(x)=1
        u64 inv = lmmp_inv_1_(x);
        mp_limb_t prod[2];
        u64 hi = lmmp_mul_1_(prod, &x, 1, inv);
        prod[1] = hi;
        u64 p_hi = prod[1] + x;
        TEST_CHECK_EQ(p_hi, ~(u64)0);
        TEST_CHECK(prod[0] >= (u64)(0 - x));
    }

    // inv_2_1 与 div_basecase 的交叉验证已在上一用例覆盖；此处仅非零检查。
    for (int i = 0; i < 200; ++i) {
        u64 xh = xorshift64(&seed) | LIMB_B_2;
        u64 xl = xorshift64(&seed);
        mp_limb_t inv = lmmp_inv_2_1_(xh, xl);
        TEST_CHECK_MSG(inv != 0, "inv_2_1 nonzero");
    }
}

TEST_CASE("div/inv", inv_1_x8) {
    const mp_limb_t edge[8] = {
        LIMB_B_2, LIMB_B_2 + 1, ~0ull, ~0ull - 1,
        0x80000000ffffffffull, 0xffffffff00000001ull, 0xc000000000000000ull, 0x9e3779b97f4a7c15ull
    };
    mp_limb_t out[8], inplace[8];
    lmmp_inv_1_x8_(out, edge);
    memcpy(inplace, edge, sizeof(edge));
    lmmp_inv_1_x8_(inplace, inplace);
    for (int i = 0; i < 8; ++i) {
        u64 x = edge[i];
        mp_limb_t prod[2];
        prod[1] = lmmp_mul_1_(prod, &x, 1, out[i]);
        TEST_CHECK_EQ(prod[1] + x, ~(u64)0);
        TEST_CHECK(prod[0] >= (u64)(0 - x));
        TEST_CHECK_EQ(out[i], lmmp_inv_1_(x));
        TEST_CHECK_EQ(inplace[i], out[i]);
    }

    u64 seed = 0x13579bdf2468ace0ull;
    for (int iter = 0; iter < 500; ++iter) {
        mp_limb_t a[8];
        for (int i = 0; i < 8; ++i) a[i] = xorshift64(&seed) | LIMB_B_2;
        lmmp_inv_1_x8_(out, a);
        memcpy(inplace, a, sizeof(a));
        lmmp_inv_1_x8_(inplace, inplace);
        for (int i = 0; i < 8; ++i) {
            u64 x = a[i];
            mp_limb_t prod[2];
            prod[1] = lmmp_mul_1_(prod, &x, 1, out[i]);
            TEST_CHECK_EQ(prod[1] + x, ~(u64)0);
            TEST_CHECK(prod[0] >= (u64)(0 - x));
            TEST_CHECK_EQ(out[i], lmmp_inv_1_(x));
            TEST_CHECK_EQ(inplace[i], out[i]);
        }
    }
}

void test_div(void) {
    TEST_RUN("div/single", div_1_mod_1);
    TEST_RUN("div/single", mod_preinv_1_boundary);
    TEST_RUN("div/single", mod_1_cps_powers);
    TEST_RUN("div/single", mod_1_multi_path_relation);
    TEST_RUN("div/general", div_general_relation);
    TEST_RUN("div/normalized", div_s_normalized_relation);
    TEST_RUN("div/general", div_shortq_and_aliasing);
    TEST_RUN("div/mulinv", div_mulinv_paths);
    TEST_RUN("div/basecase_divide", div_basecase_vs_divide);
    TEST_RUN("div/inv", inv_1_inv_2_1);
    TEST_RUN("div/inv", inv_1_x8);
}
