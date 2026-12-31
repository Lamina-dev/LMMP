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
#include "impl/mul_ssa.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/lmmp_test_utils.h"


TEST_CASE("asm/boundary", add_nc_sub_nc_all_ones) {
    const mp_size_t n = 8;
    mp_ptr a = alloc_limbs(n);
    mp_ptr b = alloc_limbs(n);
    mp_ptr d = alloc_limbs(n);
    for (mp_size_t i = 0; i < n; ++i) {
        a[i] = UINT64_MAX;
        b[i] = 0;
    }
    b[0] = 1;

    mp_limb_t cy = lmmp_add_nc_(d, a, b, n, 1);
    TEST_CHECK_EQ(cy, 1u);
    for (mp_size_t i = 0; i < n; ++i) TEST_CHECK_EQ(d[i], (i == 0) ? 1u : 0u);

    // a - a - borrow = all ones, borrow 1
    for (mp_size_t i = 0; i < n; ++i) a[i] = UINT64_MAX;
    mp_limb_t bw = lmmp_sub_nc_(d, a, a, n, 1);
    TEST_CHECK_EQ(bw, 1u);
    for (mp_size_t i = 0; i < n; ++i) TEST_CHECK_EQ(d[i], UINT64_MAX);

    lmmp_free(a); lmmp_free(b); lmmp_free(d);
}

/*
    全 F 极值乘法写死常数：(B^n-1)*(B-1) = (B-1)(B^n-1)，limbs =
    [1, B-1, ..., B-1, B-2]；addmul/submul 用组合路径复核。
*/
TEST_CASE("asm/boundary", mul_1_addmul_submul_extremes) {
    const mp_size_t n = 6;
    mp_ptr a = alloc_limbs(n), d = alloc_limbs(n + 1), t = alloc_limbs(n + 2),
           acc = alloc_limbs(n + 1), acc2 = alloc_limbs(n + 1);
    for (mp_size_t i = 0; i < n; ++i) a[i] = UINT64_MAX;
    u64 x = UINT64_MAX;

    mp_limb_t cy = lmmp_mul_1_(d, a, n, x);
    TEST_CHECK_EQ(d[0], 1ull);
    for (mp_size_t i = 1; i < n; ++i) TEST_CHECK_EQ(d[i], UINT64_MAX);
    TEST_CHECK_EQ(cy, UINT64_MAX - 1);

    // addmul：acc(F..F) + prod == prod<<.. 组合路径
    for (mp_size_t i = 0; i < n; ++i) acc[i] = UINT64_MAX;
    acc[n] = 0;
    u64 c1 = lmmp_add_n_(t, acc, d, n) + cy;  // 进位=加进位+乘进位
    memcpy(acc2, acc, n * 8);
    acc2[n] = 0;
    u64 c2 = lmmp_addmul_1_(acc2, a, n, x);
    TEST_CHECK_EQ(memcmp(acc2, t, n * 8), 0);
    TEST_CHECK_EQ(c2, c1);

    // submul 组合路径：borrow = w_sub + hi
    u64 w = lmmp_sub_n_(t, acc, d, n);
    memcpy(acc2, acc, n * 8);
    acc2[n] = 0;
    u64 c3 = lmmp_submul_1_(acc2, a, n, x);
    TEST_CHECK_EQ(memcmp(acc2, t, n * 8), 0);
    TEST_CHECK_EQ(c3, w + cy);

    lmmp_free(a); lmmp_free(d); lmmp_free(t); lmmp_free(acc); lmmp_free(acc2);
}

TEST_CASE("asm/boundary", shl_shr_inplace) {
    u64 seed = 0x1234567890abcdeful;
    const mp_size_t n = 16;
    mp_ptr a = alloc_limbs(n), orig = alloc_limbs(n), ref = alloc_limbs(n);
    for (mp_size_t i = 0; i < n; ++i) a[i] = xorshift64(&seed);
    memcpy(orig, a, n * 8);

    // 原地调用与分离缓冲调用同结果（库内交叉；每次迭代重置源）
    const size_t s_values[] = {1, 7, 31, 63};
    for (size_t s_index = 0; s_index < ARRAY_SIZE(s_values); ++s_index) {
        size_t s = s_values[s_index];
        memcpy(a, orig, n * 8);
        mp_limb_t re = lmmp_shl_(ref, orig, n, s);
        mp_limb_t r1 = lmmp_shl_(a, a, n, s);
        TEST_CHECK_EQ(r1, re);
        TEST_CHECK_EQ(memcmp(a, ref, n * 8), 0);

        memcpy(a, orig, n * 8);
        re = lmmp_shr_(ref, orig, n, s);
        r1 = lmmp_shr_(a, a, n, s);
        TEST_CHECK_EQ(r1, re);
        TEST_CHECK_EQ(memcmp(a, ref, n * 8), 0);
    }

    lmmp_free(a); lmmp_free(orig); lmmp_free(ref);
}

// 错位重叠族公共骨架：buf 内 [G, G+n) 为 numa，dst=numa+w（w=100 表示分离块
// sep）。每次调用前重填随机源并快照，调用后校验 [dst,dst+n) 外哨兵不变。
// 期望值由分离缓冲调用（契约内路径）交叉给出。
typedef struct {
    mp_ptr buf, snap, sep, numa, src;
    size_t cap, g, n;
} overlap_buf_t;

static overlap_buf_t overlap_buf_create(mp_size_t n, size_t g) {
    overlap_buf_t ob = {.cap = n + 2 * g, .g = g, .n = n};
    ob.buf = alloc_limbs(ob.cap);
    ob.snap = alloc_limbs(ob.cap);
    ob.sep = alloc_limbs(n);
    ob.src = alloc_limbs(n);
    ob.numa = ob.buf + g;
    return ob;
}

static void overlap_buf_free(overlap_buf_t *ob) {
    lmmp_free(ob->buf);
    lmmp_free(ob->snap);
    lmmp_free(ob->sep);
    lmmp_free(ob->src);
}

static void overlap_buf_set_src(overlap_buf_t *ob) {
    u64 seed = 0x9e3779b97f4a7c15ull ^ (ob->n * 31 + ob->g);
    random_limbs(ob->src, ob->n, &seed);
}

static void overlap_buf_refill(overlap_buf_t *ob, int w) {
    for (size_t i = 0; i < ob->cap; ++i)
        ob->buf[i] = 0xA5A5DEADBEEF00F0ull ^ (i * 0x9e37u + (u64)w * 7u);
    lmmp_copy(ob->numa, ob->src, ob->n);
    lmmp_copy(ob->snap, ob->buf, ob->cap);
}

static mp_ptr overlap_buf_dst_of(const overlap_buf_t *ob, int w) {
    return w == 100 ? ob->sep : ob->numa + w;
}

static void overlap_buf_check_guard(const overlap_buf_t *ob, int w, const char *tag) {
    mp_srcptr dst = overlap_buf_dst_of(ob, w);
    for (size_t i = 0; i < ob->cap; ++i) {
        if (w != 100 && ob->buf + i >= dst && ob->buf + i < dst + ob->n)
            continue;
        if (ob->buf[i] != ob->snap[i]) {
            TEST_CHECK_MSG(false, tag);
            return;
        }
    }
}

TEST_CASE("asm/boundary", shl_shr_overlap_family) {
    // shl 要求 eqsep，shr 允许 dst <= numa。
    // 期望值取分离缓冲调用；返回值由输入 limbs 直接推出。
    for (mp_size_t n = 1; n <= 24; ++n) {
        overlap_buf_t ob = overlap_buf_create(n, 4);
        overlap_buf_set_src(&ob);

        for (size_t k = 0; k < 64; ++k) {
            mp_ptr eshl = alloc_limbs(n), eshr = alloc_limbs(n);
            mp_limb_t ret_shl = k ? (ob.src[n - 1] >> (64 - k)) : 0;
            mp_limb_t ret_shr = k ? (ob.src[0] << (64 - k)) : 0;
            lmmp_shl_(eshl, ob.src, n, k);
            lmmp_shr_(eshr, ob.src, n, k);

            const int ws_shl[] = {100, 0};  // shl 纯 eqsep：部分重叠族契约外，不做断言
            for (size_t w_index = 0; w_index < ARRAY_SIZE(ws_shl); ++w_index) {
                int w = ws_shl[w_index];
                overlap_buf_refill(&ob, w);
                mp_limb_t r = lmmp_shl_(overlap_buf_dst_of(&ob, w), ob.numa, n, k);
                TEST_CHECK_EQ(r, ret_shl);
                TEST_CHECK_EQ(memcmp(overlap_buf_dst_of(&ob, w), eshl, n * 8), 0);
                overlap_buf_check_guard(&ob, w, "shl overlap family guard");
            }
            const int ws_shr[] = {100, 0, -1, -2, -3};
            for (size_t w_index = 0; w_index < ARRAY_SIZE(ws_shr); ++w_index) {
                int w = ws_shr[w_index];
                overlap_buf_refill(&ob, w);
                mp_limb_t r = lmmp_shr_(overlap_buf_dst_of(&ob, w), ob.numa, n, k);
                TEST_CHECK_EQ(r, ret_shr);
                TEST_CHECK_EQ(memcmp(overlap_buf_dst_of(&ob, w), eshr, n * 8), 0);
                overlap_buf_check_guard(&ob, w, "shr overlap family guard");
            }
            lmmp_free(eshl);
            lmmp_free(eshr);
        }
        overlap_buf_free(&ob);
    }
}

TEST_CASE("asm/boundary", shl_shr_c_overlap_family) {
    // _c 变体的错位重叠族（c 满足契约：shl_c 的 c 高 64-k 位为 0，
    // shr_c 的 c 低 64-k 位为 0）；期望 = 分离调用 + 手工并位。
    u64 seed = 0xc0ffee1234567890ul;
    for (mp_size_t n = 2; n <= 12; ++n) {
        overlap_buf_t ob = overlap_buf_create(n, 4);
        overlap_buf_set_src(&ob);

        const size_t k_values[] = {1, 5, 32, 63};
        for (size_t k_index = 0; k_index < ARRAY_SIZE(k_values); ++k_index) {
            size_t k = k_values[k_index];
            mp_limb_t cshl = xorshift64(&seed) & (((mp_limb_t)1 << k) - 1);
            mp_limb_t cshr = (xorshift64(&seed) >> (64 - k)) << (64 - k);
            mp_limb_t ret_shl = ob.src[n - 1] >> (64 - k);
            mp_limb_t ret_shr = ob.src[0] << (64 - k);

            mp_ptr eshl = alloc_limbs(n), eshr = alloc_limbs(n);
            lmmp_shl_(eshl, ob.src, n, k);
            eshl[0] |= cshl;
            lmmp_shr_(eshr, ob.src, n, k);
            eshr[n - 1] |= cshr;

            const int ws_shl[] = {100, 0};  // shl_c 纯 eqsep，同 shl_
            for (size_t w_index = 0; w_index < ARRAY_SIZE(ws_shl); ++w_index) {
                int w = ws_shl[w_index];
                overlap_buf_refill(&ob, w);
                mp_limb_t r = lmmp_shl_c_(overlap_buf_dst_of(&ob, w), ob.numa, n, k, cshl);
                TEST_CHECK_EQ(r, ret_shl);
                TEST_CHECK_EQ(memcmp(overlap_buf_dst_of(&ob, w), eshl, n * 8), 0);
                overlap_buf_check_guard(&ob, w, "shl_c overlap family guard");
            }
            const int ws_shr[] = {100, 0, -1, -2, -3};
            for (size_t w_index = 0; w_index < ARRAY_SIZE(ws_shr); ++w_index) {
                int w = ws_shr[w_index];
                overlap_buf_refill(&ob, w);
                mp_limb_t r = lmmp_shr_c_(overlap_buf_dst_of(&ob, w), ob.numa, n, k, cshr);
                TEST_CHECK_EQ(r, ret_shr);
                TEST_CHECK_EQ(memcmp(overlap_buf_dst_of(&ob, w), eshr, n * 8), 0);
                overlap_buf_check_guard(&ob, w, "shr_c overlap family guard");
            }
            lmmp_free(eshl);
            lmmp_free(eshr);
        }
        overlap_buf_free(&ob);
    }
}

TEST_CASE("asm/boundary", div_1_by_one_and_power_of_two) {
    u64 seed = 0xf00dface12345678ull;
    const mp_size_t n_values[] = {1, 2, 5, 16};
    for (size_t n_index = 0; n_index < ARRAY_SIZE(n_values); ++n_index) {
        mp_size_t n = n_values[n_index];
        mp_ptr a = alloc_limbs(n), q = alloc_limbs(n + 1), t = alloc_limbs(n + 2);
        for (mp_size_t i = 0; i < n; ++i) a[i] = xorshift64(&seed);

        // x == 1：商等于原数，余数 0
        memcpy(q, a, n * 8);
        u64 r = lmmp_div_1_(q, q, n, 1);
        TEST_CHECK_EQ(r, 0u);
        TEST_CHECK_EQ(memcmp(q, a, n * 8), 0);

        // x 为 2 的幂：重建 q*x + r == a
        u64 x = 1ull << ((seed & 63) ? (seed & 63) : 1);
        memcpy(q, a, n * 8);
        r = lmmp_div_1_(q, q, n, x);
        TEST_CHECK(r < x);
        u64 hi = lmmp_mul_1_(t, q, n, x);
        t[n] = hi;
        u64 ovf = add_small_inplace(t, n + 1, r);
        (void)ovf;
        TEST_CHECK(mpn_eq(t, n + 1, a, n));

        lmmp_free(a); lmmp_free(q); lmmp_free(t);
    }
}

/*
    inv_1 界恒等式（积经 mul_1 双 limb 折算）；mulmod_ulong 与
    mullh + div_1 路径交叉：qq*mod + r == a*b ⟺ 商余一致。
*/
TEST_CASE("asm/boundary", inv_and_mulmod_boundary) {
    u64 seed = 0x0123456789abcdeful;
    for (int i = 0; i < 200; ++i) {
        u64 x = xorshift64(&seed) | LIMB_B_2;
        u64 inv = lmmp_inv_1_(x);
        mp_limb_t prod[2];
        u64 hi = lmmp_mul_1_(prod, &x, 1, inv);
        prod[1] = hi;
        u64 p_hi = prod[1] + x;  // x*(B+inv) 的高半（无溢出）
        TEST_CHECK_EQ(p_hi, ~(u64)0);
        TEST_CHECK(prod[0] >= (u64)(0 - x));

        u64 mod = xorshift64(&seed) | 3;
        u64 a = xorshift64(&seed) % mod;
        u64 b = xorshift64(&seed) % mod;
        u64 qq = 0;
        u64 r = lmmp_mulmod_ulong_(a, b, mod, &qq);
        mp_limb_t ab[2], q2[3];
        lmmp_mullh_(a, b, ab);
        mp_limb_t abw[2] = {ab[0], ab[1]};
        u64 r2 = lmmp_div_1_(q2, abw, 2, mod);
        TEST_CHECK_EQ(r2, r);
        TEST_CHECK_EQ(q2[0], qq);
        TEST_CHECK_EQ(norm_len(q2 + 1, 1), (mp_size_t)0);
    }
}

TEST_CASE("asm/boundary", ssa_butterfly) {
    u64 seed = 0x83d1f07ec954a62bull;
    mp_limb_t x[17], b[18], a[18], c[18], sum[17], diff[17], t[18], out[4];
    for (mp_size_t n = 1; n <= 17; ++n) {
        for (mp_size_t w = 0; w < n; ++w) {
            mp_size_t m = n - w;
            /* 逆向整 limb 覆盖四种段间状态，分别让进位或借位贯穿低段。 */
            for (mp_size_t k = 0; k < LIMB_BITS + 4; ++k) {
                mp_size_t s = k < LIMB_BITS ? k : 0;
                if (k < LIMB_BITS) {
                    for (mp_size_t i = 0; i < n; ++i) {
                        x[i] = xorshift64(&seed);
                        b[i] = xorshift64(&seed);
                    }
                } else {
                    mp_limb_t cy_in = (k - LIMB_BITS) >> 1;
                    mp_limb_t bw_in = (k - LIMB_BITS) & 1;
                    mp_limb_t high_a = cy_in ? LIMB_MAX - 1 : 0;
                    mp_limb_t high_b = bw_in ? LIMB_MAX : 2 * cy_in;
                    for (mp_size_t i = 0; i < n; ++i) {
                        x[i] = i < m ? LIMB_MAX >> 1 : high_a;
                        b[i] = i < w ? high_b : (LIMB_MAX >> 1) + !cy_in;
                    }
                }
                b[n] = s & 1;
                a[n] = c[n] = 0xa5a5a5a5a5a5a5a5ull;
                memcpy(a, x, n * sizeof(*a));
                mp_limb_t cy = lmmp_add_n_(sum, x, b, n);
                mp_limb_t bw = lmmp_sub_n_(diff + w, x, b, m);
                mp_limb_t last = w ? lmmp_sub_n_(diff, b + m, x + m, w) : 0;
                if (s) {
                    mp_limb_t hi = lmmp_shl_(diff + w, diff + w, m, s);
                    mp_limb_t lo = w ? lmmp_shl_(diff, diff, w, s) : 0;
                    lmmp_ssa_bfy_fused_(c, a, b, n, w, s, out);
                    TEST_CHECK_EQ(out[0], bw ? 0 : hi);
                    TEST_CHECK_EQ(out[1], bw ? (bw << s) - hi : 0);
                    TEST_CHECK_EQ(out[2], lo);
                    TEST_CHECK_EQ(out[3], 2 * cy + last);
                } else {
                    mp_limb_t packed = lmmp_ssa_bfy_aligned_(c, a, b, n, w);
                    TEST_CHECK_EQ(packed, 4 * bw + 2 * cy + last);
                }
                TEST_CHECK_EQ(memcmp(a, sum, n * sizeof(*a)), 0);
                TEST_CHECK_EQ(memcmp(c, diff, n * sizeof(*c)), 0);
                TEST_CHECK_EQ(a[n], 0xa5a5a5a5a5a5a5a5ull);
                TEST_CHECK_EQ(c[n], 0xa5a5a5a5a5a5a5a5ull);

                /* 高段的借位进入低段加法，高段的进位进入低段减法。 */
                memcpy(a, x, n * sizeof(*a));
                if (s)
                    lmmp_shr_(t, b, n + 1, s);
                else
                    memcpy(t, b, n * sizeof(*b));
                cy = w ? lmmp_add_n_(diff + m, x + m, t, w) : 0;
                bw = w ? lmmp_sub_n_(sum + m, x + m, t, w) : 0;
                mp_limb_t ac = lmmp_add_nc_(sum, x, t + w, m, bw);
                mp_limb_t bc = lmmp_sub_nc_(diff, x, t + w, m, cy);
                mp_limb_t kc = s ? lmmp_ssa_ibfy_fused_(c, a, b, n, w, s)
                                 : lmmp_ssa_ibfy_aligned_(c, a, b, n, w);
                TEST_CHECK_EQ(kc, 2 * ac + bc);
                TEST_CHECK_EQ(memcmp(a, sum, n * sizeof(*a)), 0);
                TEST_CHECK_EQ(memcmp(c, diff, n * sizeof(*c)), 0);
                TEST_CHECK_EQ(a[n], 0xa5a5a5a5a5a5a5a5ull);
                TEST_CHECK_EQ(c[n], 0xa5a5a5a5a5a5a5a5ull);
            }
        }
    }
}

void test_asm_boundary(void) {
    TEST_RUN("asm/boundary", ssa_butterfly);
    TEST_RUN("asm/boundary", add_nc_sub_nc_all_ones);
    TEST_RUN("asm/boundary", mul_1_addmul_submul_extremes);
    TEST_RUN("asm/boundary", shl_shr_inplace);
    TEST_RUN("asm/boundary", shl_shr_overlap_family);
    TEST_RUN("asm/boundary", shl_shr_c_overlap_family);
    TEST_RUN("asm/boundary", div_1_by_one_and_power_of_two);
    TEST_RUN("asm/boundary", inv_and_mulmod_boundary);
}
