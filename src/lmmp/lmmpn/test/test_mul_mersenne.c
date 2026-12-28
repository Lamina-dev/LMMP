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

#include "lmmp/lmmpn.h"
#include "impl/fft_ssa.h"
#include "impl/mul_plan.h"
#include "mparam.h"
#include "cases.h"
#include "support/lmmp_test_utils.h"

#include <string.h>

/*
    梅森域乘法（B^rn - 1 卷绕）验证：oracle = 全积（lmmp_mul_，大尺寸走
    FFT，与被测分治/数论路径算法族独立）+ 梅森折叠 + 全 1 零类归一化
    （B^rn-1 ≡ 0）——全库内路径，无自建算法。
*/

/* oracle：全积 + 梅森折叠 + 零类归一化（B^rn-1 -> 0）——全库内路径 */
static void mersenne_oracle(mp_ptr r, mp_size_t rn, mp_srcptr a, mp_size_t na, mp_srcptr b, mp_size_t nb,
                     mp_ptr full) {
    lmmp_zero(full, 2 * rn + 2);
    if (na >= nb)
        lmmp_mul_(full, a, na, b, nb);
    else
        lmmp_mul_(full, b, nb, a, na);
    mp_size_t pn = na + nb;
    if (pn <= rn) {
        lmmp_copy(r, full, pn);
        lmmp_zero(r + pn, rn - pn);
    } else {
        mp_limb_t cy = lmmp_add_(r, full, rn, full + rn, pn - rn);
        lmmp_inc_1(r, cy);
    }
    mp_size_t i = 0;
    while (i < rn && r[i] == ~(mp_limb_t)0) ++i;
    if (i == rn) lmmp_zero(r, rn);
}

static bool limbs_same(const mp_limb_t* x, const mp_limb_t* y, mp_size_t n) {
    return memcmp(x, y, (size_t)n * sizeof(mp_limb_t)) == 0;
}

TEST_CASE("mul/mersenne_dc", mersenne_dc_vs_oracle) {
    u64 seed = 0x51ce5eed1a2b3c4dull;
    const mp_size_t sizes[] = {2,  3,  5,  8,  13, 14, 16, 17, 31, 32, 64, 100, 256,
                               511, 512, 768, 1000, 1024, 1721, 2048, 3442};
    for (size_t rn_index = 0; rn_index < ARRAY_SIZE(sizes); ++rn_index) {
        mp_size_t rn = sizes[rn_index];
        mp_size_t shapes[6][2] = {{rn, rn}, {rn, rn / 2 + 1}, {rn, 1},
                                  {rn / 2 + 1, rn / 2 + 1}, {3 * rn / 4 + 1, rn / 4 + 1},
                                  {rn / 2, rn / 4 + 1}};  // 末形 na+nb<=rn：无卷绕路径
        for (size_t sh_index = 0; sh_index < ARRAY_SIZE(shapes); ++sh_index) {
            const mp_size_t *sh = shapes[sh_index];
            mp_size_t na = sh[0], nb = sh[1];
            if (nb > na || na > rn || na + nb <= rn / 2) continue;
            for (int mode = 0; mode < 3; ++mode) {  // 0 随机 / 1 全 1（零类卷绕）/ 2 全 0
                mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
                if (mode == 0) {
                    random_limbs(a, na, &seed);
                    random_limbs(b, nb, &seed);
                } else if (mode == 1) {
                    for (mp_size_t i = 0; i < na; ++i) a[i] = ~(mp_limb_t)0;
                    for (mp_size_t i = 0; i < nb; ++i) b[i] = ~(mp_limb_t)0;
                } else {
                    lmmp_zero(a, na);
                    lmmp_zero(b, nb);
                }
                mp_ptr r = alloc_limbs(rn), ro = alloc_limbs(rn), full = alloc_limbs(2 * rn + 2);
                lmmp_mul_mersenne_dc_(r, rn, a, na, b, nb);
                mersenne_oracle(ro, rn, a, na, b, nb, full);
                TEST_CHECK(limbs_same(ro, r, rn));

                lmmp_free(a); lmmp_free(b); lmmp_free(r); lmmp_free(ro); lmmp_free(full);
            }
        }

        /* 平方：满长 / 3/4 长（2an>rn 路径）/ rn/4+1（2an<rn 路径，须 4an>rn）
           / rn/2（2an==rn 边界）；满长另走分派入口（fft 分支仅 an==rn 满足
           rn = fft_next_size((2an+1)>>1) 前置，rn 不可行时回落 dc 亦被覆盖） */
        mp_size_t ans[4] = {rn, 3 * rn / 4 + 1, rn > 2 ? rn / 4 + 1 : rn, rn / 2};
        for (size_t an_index = 0; an_index < ARRAY_SIZE(ans); ++an_index) {
            mp_size_t an = ans[an_index];
            if (an > rn || 4 * an <= rn) continue;
            for (int mode = 0; mode < 3; ++mode) {  // 0 随机 / 1 全 1 / 2 全 0
                mp_ptr a = alloc_limbs(an);
                if (mode == 0)
                    random_limbs(a, an, &seed);
                else if (mode == 1)
                    for (mp_size_t i = 0; i < an; ++i) a[i] = ~(mp_limb_t)0;
                else
                    lmmp_zero(a, an);
                mp_ptr r = alloc_limbs(rn), ro = alloc_limbs(rn), full = alloc_limbs(2 * rn + 2);
                lmmp_sqr_mersenne_dc_(r, rn, a, an);
                mersenne_oracle(ro, rn, a, an, a, an, full);
                TEST_CHECK(limbs_same(ro, r, rn));
                if (an == rn) {
                    /* 毒化 r：防分派入口未写/部分写时沿用 dc 结果通过 */
                    for (mp_size_t i = 0; i < rn; ++i) r[i] = ~ro[i];
                    lmmp_sqr_mersenne_(r, rn, a, an);
                    TEST_CHECK(limbs_same(ro, r, rn));
                }
                lmmp_free(a); lmmp_free(r); lmmp_free(ro); lmmp_free(full);
            }
        }
    }
}

TEST_CASE("mul/mersenne_dispatch_small", mersenne_dispatch_small_operands) {
    u64 seed = 0x7c3a5f19b2d4e681ull;
    const mp_size_t sizes[] = {8, 72, 100, 300, 511, 512, 1024, 2048, 3442};
    for (size_t rn_index = 0; rn_index < ARRAY_SIZE(sizes); ++rn_index) {
        mp_size_t rn = sizes[rn_index];
        /* 分派入口小操作数直乘路径（na+nb<=rn/2）：rn/2 边界、rn/2-1（dc 前置
           违例区）、rn/4；两形 {对半, 长短}，后者含 nb>na（分派内部交换后短路） */
        const mp_size_t sums[] = {rn / 2, rn / 2 - 1, rn / 4};
        for (size_t si = 0; si < ARRAY_SIZE(sums); ++si) {
            mp_size_t sum = sums[si];
            if (sum < 2) continue;
            const mp_size_t sh[2][2] = {{sum / 2, sum - sum / 2}, {sum - 1, 1}};
            for (size_t sh_index = 0; sh_index < ARRAY_SIZE(sh); ++sh_index) {
                mp_size_t na = sh[sh_index][0], nb = sh[sh_index][1];
                for (int mode = 0; mode < 3; ++mode) {  // 0 随机 / 1 全 1 / 2 全 0
                    mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
                    if (mode == 0) {
                        random_limbs(a, na, &seed);
                        random_limbs(b, nb, &seed);
                    } else if (mode == 1) {
                        for (mp_size_t i = 0; i < na; ++i) a[i] = ~(mp_limb_t)0;
                        for (mp_size_t i = 0; i < nb; ++i) b[i] = ~(mp_limb_t)0;
                    } else {
                        lmmp_zero(a, na);
                        lmmp_zero(b, nb);
                    }
                    mp_ptr r = alloc_limbs(rn), ro = alloc_limbs(rn), full = alloc_limbs(2 * rn + 2);
                    mersenne_oracle(ro, rn, a, na, b, nb, full);
                    for (mp_size_t i = 0; i < rn; ++i) r[i] = ~ro[i];  // 毒化：直乘+补零须写满 rn
                    lmmp_mul_mersenne_(r, rn, a, na, b, nb);
                    TEST_CHECK(limbs_same(ro, r, rn));
                    lmmp_free(a); lmmp_free(b); lmmp_free(r); lmmp_free(ro); lmmp_free(full);
                }
            }
        }
        /* 平方小操作数直乘路径（4*na<=rn）：rn/4 边界、rn/4-1、rn/8 */
        const mp_size_t ans[] = {rn / 4, rn / 4 - 1, rn / 8};
        for (size_t an_index = 0; an_index < ARRAY_SIZE(ans); ++an_index) {
            mp_size_t an = ans[an_index];
            if (an < 1) continue;
            for (int mode = 0; mode < 3; ++mode) {
                mp_ptr a = alloc_limbs(an);
                if (mode == 0)
                    random_limbs(a, an, &seed);
                else if (mode == 1)
                    for (mp_size_t i = 0; i < an; ++i) a[i] = ~(mp_limb_t)0;
                else
                    lmmp_zero(a, an);
                mp_ptr r = alloc_limbs(rn), ro = alloc_limbs(rn), full = alloc_limbs(2 * rn + 2);
                mersenne_oracle(ro, rn, a, an, a, an, full);
                for (mp_size_t i = 0; i < rn; ++i) r[i] = ~ro[i];
                lmmp_sqr_mersenne_(r, rn, a, an);
                TEST_CHECK(limbs_same(ro, r, rn));
                lmmp_free(a); lmmp_free(r); lmmp_free(ro); lmmp_free(full);
            }
        }
    }
}

TEST_CASE("mul/mersenne_next_size", mersenne_next_size_props) {
    for (mp_size_t n = 1; n <= 5000; ++n) {
        mp_size_t m = lmmp_mersenne_next_size_(n);
        TEST_CHECK(m >= n);
    }
    /* fft 档（nh 越过 MODF 阈值）输出 = 2*fft_next_size(nh)：固定对齐意图，
       若退化为直接返回 n，分发入口在 rn>=FFT 阈值时回落 dc（性能回归
       不可见于正确性用例）。不断言 m 本身 fft 可行——倍乘不保可行性
       （nh=2171 可行而 2*2171=4342 不可行，fns(4342)=4344） */
    for (mp_size_t n = 8 * (MUL_MERSENNE_DC_THRESHOLD - 1) + 1; n <= 5000; n += 97) {
        if ((n + 1) >> 1 < MUL_FFT_MODF_THRESHOLD) continue;
        TEST_CHECK(lmmp_mersenne_next_size_(n) == 2 * lmmp_fft_next_size_((n + 1) >> 1));
    }
    /* 分发入口与 next_size 尺寸下的正确性 */
    u64 seed = 0x2f6e1d5a9c83b701ull;
    for (int t = 0; t < 16; ++t) {
        mp_size_t n = 3 + (mp_size_t)(xorshift64(&seed) % 900);
        mp_size_t rn = lmmp_mersenne_next_size_((n + n + 1) >> 1);
        mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
        mp_ptr r = alloc_limbs(rn), ro = alloc_limbs(rn), full = alloc_limbs(2 * rn + 2);
        random_limbs(a, n, &seed);
        random_limbs(b, n, &seed);
        if (n + n > rn / 2) {
            lmmp_mul_mersenne_(r, rn, a, n, b, n);
            mersenne_oracle(ro, rn, a, n, b, n, full);
            TEST_CHECK(limbs_same(ro, r, rn));
        }
        lmmp_free(a); lmmp_free(b); lmmp_free(r); lmmp_free(ro); lmmp_free(full);
    }
}

TEST_CASE("mul/mersenne_fft", mersenne_fft_single_limb) {
    const mp_limb_t a[] = {LIMB_MAX, 0, 1, 0x8123456789abcdefull};
    const mp_limb_t b = 0xfedcba9876543210ull;
    mp_limb_t dst[2] = {0, LIMB_MAX}, ref, full[4];
    lmmp_mul_plan_t plan = lmmp_mul_mersenne_plan_create_(1, &b, 1, 0);
    lmmp_mul_mersenne_plan_exec_(dst, a, 1, plan);
    mersenne_oracle(&ref, 1, a, 1, &b, 1, full);
    TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);

    for (size_t i = 0; i < ARRAY_SIZE(a); ++i) {
        mersenne_oracle(&ref, 1, a + i, 1, &b, 1, full);
        dst[0] = ~ref;
        lmmp_mul_mersenne_plan_exec_(dst, a + i, 1, plan);
        TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);
        dst[0] = ~ref;
        lmmp_mul_mersenne_fft_(dst, 1, a + i, 1, &b, 1);
        TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);
        mersenne_oracle(&ref, 1, a + i, 1, a + i, 1, full);
        dst[0] = ~ref;
        lmmp_sqr_mersenne_fft_(dst, 1, a + i, 1);
        TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);
    }
    lmmp_mul_plan_free_(plan);
    lmmp_mul_plan_free_(NULL);
}

TEST_CASE("mul/plan_variants", plan_rot_full_and_mullo) {
    u64 seed = 0x3b7d19f52a4c8e01ull;
    const mp_size_t rn = lmmp_fft_next_size_(256);
    const mp_size_t nb = 200;
    const mp_size_t rot = rn - 137;
    mp_ptr a = alloc_limbs(rn + 1), b = alloc_limbs(rn + 1);
    mp_ptr rotb = alloc_limbs(rn), dst = alloc_limbs(2 * rn + 2);
    mp_ptr ref = alloc_limbs(2 * rn + 2), scratch = alloc_limbs(2 * rn + 2);
    random_limbs(a, rn, &seed);
    random_limbs(b, nb, &seed);

    /* 旋转梅森计划与可变 na 执行 */
    lmmp_zero(rotb, rn);
    mp_size_t fn = LMMP_MIN(nb, rn - rot);
    lmmp_copy(rotb + rot, b, fn);
    if (nb > fn)
        lmmp_copy(rotb, b + fn, nb - fn);
    lmmp_mul_plan_t mplan = lmmp_mul_mersenne_plan_create_(rn, b, nb, rot);
    const mp_size_t nas[] = {1, 73, 137, rn};
    for (size_t i = 0; i < ARRAY_SIZE(nas); ++i) {
        mp_size_t na = nas[i];
        dst[rn] = LIMB_MAX;
        lmmp_mul_mersenne_plan_exec_(dst, a, na, mplan);
        mersenne_oracle(ref, rn, a, na, rotb, rn, scratch);
        TEST_CHECK(limbs_same(dst, ref, rn) && dst[rn] == LIMB_MAX);
    }
    lmmp_mul_plan_free_(mplan);

    /* 费马单 limb 基础正确性 */
    const mp_limb_t fa = 2, fb = LIMB_B_2;
    mp_limb_t fdst[3] = {LIMB_MAX, LIMB_MAX, LIMB_MAX};
    lmmp_mul_fermat_(fdst, 1, &fa, 1, &fb, 1);
    TEST_CHECK(fdst[0] == 0 && fdst[1] == 1 && fdst[2] == LIMB_MAX);

    /* 双域全积计划与可变 na */
    const mp_size_t hn = lmmp_fft_next_size_(256);
    lmmp_mul_plan_t fplan = lmmp_mul_fft_plan_create_(hn, b, nb);
    const mp_size_t fnas[] = {hn - nb + 1, hn, 2 * hn - nb};
    for (size_t i = 0; i < ARRAY_SIZE(fnas); ++i) {
        mp_size_t na = fnas[i];
        mp_ptr aa = alloc_limbs(na);
        random_limbs(aa, na, &seed);
        dst[na + nb] = LIMB_MAX;
        lmmp_mul_fft_plan_exec_(dst, aa, na, fplan);
        if (na >= nb)
            lmmp_mul_(ref, aa, na, b, nb);
        else
            lmmp_mul_(ref, b, nb, aa, na);
        TEST_CHECK(limbs_same(dst, ref, na + nb) && dst[na + nb] == LIMB_MAX);
        lmmp_free(aa);
    }
    lmmp_mul_plan_free_(fplan);

    /* 双域 mullo 计划 */
    const mp_size_t n = 256;
    lmmp_mul_plan_t lplan = lmmp_mullo_plan_create_(b, n);
    dst[n] = LIMB_MAX;
    lmmp_mullo_plan_exec_(dst, a, scratch, lplan);
    lmmp_mul_n_(ref, a, b, n);
    TEST_CHECK(limbs_same(dst, ref, n) && dst[n] == LIMB_MAX);
    lmmp_mul_plan_free_(lplan);

    lmmp_free(a); lmmp_free(b); lmmp_free(rotb);
    lmmp_free(dst); lmmp_free(ref); lmmp_free(scratch);
}

/* 固定半模长的缓存全乘不走短模长，另用素数取模和已知低段检查。 */
static void check_fft_product(mp_srcptr a, mp_srcptr b, mp_size_t n, mp_srcptr low) {
    mp_ptr buf = alloc_limbs(6 * n + 4);
    mp_ptr dst = buf + 1, scratch = dst + 2 * n + 2, ref = scratch + 2 * n + 1;
    lmmp_mul_plan_t plan = lmmp_mul_fft_plan_create_(lmmp_fft_next_size_(n), b, n);
    lmmp_mul_fft_plan_exec_(ref, a, n, plan);
    lmmp_mul_plan_free_(plan);

    dst[-1] = scratch[-1] = LIMB_MAX;
    dst[2 * n] = scratch[2 * n] = LIMB_B_2;
    if (a == b)
        lmmp_sqr_fft_(dst, a, n);
    else
        lmmp_mul_fft_(dst, a, n, b, n);
    TEST_CHECK_MSG(limbs_same(dst, ref, 2 * n), "FFT vs full plan");
    TEST_CHECK(mod_is_product(dst, 2 * n, a, n, b, n));
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[2 * n] == LIMB_B_2);
    if (low)
        TEST_CHECK(limbs_same(ref, low, n));

    memset(dst, 0xa5, n * sizeof(mp_limb_t));
    dst[n] = LIMB_B_2;
    lmmp_mullo_fft_(dst, a, b, n, scratch);
    TEST_CHECK_MSG(limbs_same(dst, ref, n), "low FFT vs full plan");
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[n] == LIMB_B_2);
    TEST_CHECK(scratch[-1] == LIMB_MAX && scratch[2 * n] == LIMB_B_2);

    memset(scratch, 0x5a, 2 * n * sizeof(mp_limb_t));
    lmmp_mullo_fft_(scratch, a, b, n, scratch);
    TEST_CHECK_MSG(limbs_same(scratch, ref, n), "low FFT dst == scratch");
    TEST_CHECK(scratch[-1] == LIMB_MAX && scratch[2 * n] == LIMB_B_2);

    /* 保留输出与输入同址的情形，特别是补偿仍要读取低 t 个 limb。 */
    lmmp_copy(dst, a, n);
    lmmp_mullo_fft_(dst, dst, a == b ? dst : b, n, scratch);
    TEST_CHECK(limbs_same(dst, ref, n));
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[n] == LIMB_B_2);
    TEST_CHECK(scratch[-1] == LIMB_MAX && scratch[2 * n] == LIMB_B_2);
    lmmp_free(buf);
}

static void check_fft_size(mp_size_t n, u64* seed) {
    mp_size_t h = lmmp_mul_fft_half_size_(n);
    TEST_CHECK(lmmp_fft_next_size_(h) == h);
    if (n < MULLO_DC_THRESHOLD)
        TEST_CHECK(h == lmmp_fft_next_size_(n));
    if (h < n)
        TEST_CHECK(6 * (n - h) <= h);

    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    random_limbs(a, n, seed);
    random_limbs(b, n, seed);
    check_fft_product(a, b, n, NULL);
    check_fft_product(a, a, n, NULL);
    lmmp_free(a);
    lmmp_free(b);
}

TEST_CASE("mul/fft_short", fft_short_product) {
    u64 seed = 0x3a948cf270f65b17ull;
    /* 每个升档点依次覆盖 h>n、h==n、h<n。 */
    const mp_size_t edges[] = {8172, 16336, 65440, 130848};
    for (size_t i = 0; i < ARRAY_SIZE(edges); ++i) {
        mp_size_t h = edges[i];
        for (mp_size_t n = h - 1; n <= h + 1; ++n) {
            TEST_CHECK(lmmp_mul_fft_half_size_(n) == h);
            check_fft_size(n, &seed);
        }
    }

    const mp_size_t sizes[] = {
        MULLO_DC_THRESHOLD > 1 ? MULLO_DC_THRESHOLD - 1 : 1, MULLO_DC_THRESHOLD,
        8191, 8192, 8193, 16383, 16384, 16385, 65535, 65536, 65537, 98304, 131071, 131072, 131073
    };
    for (size_t i = 0; i < ARRAY_SIZE(sizes); ++i)
        check_fft_size(sizes[i], &seed);

    /* t 为偶数。分治中的全乘或平方可进入 FFT，长补偿即使 t 本身可缩短也须用标准模长。 */
    const mp_size_t edge = 65440;
    const mp_size_t limits[] = {MULLO_DC_THRESHOLD, SQRLO_DC_THRESHOLD};
    for (size_t i = 0; i < ARRAY_SIZE(limits); ++i) {
        if (i && limits[i] == limits[0])
            continue;
        mp_size_t split = edge + (limits[i] + 1) / 2;
        for (mp_size_t n = split - 1; n <= split + 1; ++n) {
            TEST_CHECK(lmmp_mul_fft_half_size_(n) == edge);
            check_fft_size(n, &seed);
        }
    }
    check_fft_size(edge + 2048, &seed);
    TEST_CHECK(lmmp_mul_fft_half_size_(edge + 4096) == edge && lmmp_mul_fft_half_size_(8192) < 8192);
    check_fft_size(edge + 4096, &seed);
}

TEST_CASE("mul/fft_short", fft_crt_edges) {
    const mp_size_t n = 8192, h = lmmp_mul_fft_half_size_(n);
    TEST_CHECK(h < n && 6 * (n - h) <= h);
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n), low = alloc_limbs(n);
    lmmp_zero(a, n);
    lmmp_zero(b, n);
    lmmp_zero(low, n);
    check_fft_product(a, b, n, low);
    check_fft_product(a, a, n, low);

    /* H=B^h。标准模长下平方为 H，V[h]=1，X=1，低段减一得到 0。 */
    a[h / 2] = 1;
    check_fft_product(a, a, h, low);
    check_fft_product(a, a, h - 1, low);
    a[h / 2] = 0;

    /* H^2：两个输入对 H+1 取余都要保留顶 limb，x=1>L=0。 */
    a[h] = b[h] = 1;
    check_fft_product(a, a, n, low);
    check_fft_product(a, b, n, low);

    /* (H-1)(H+1)=H^2-1：X=V=0，x<L，借位一直传到输出末尾。 */
    a[h] = 0;
    memset(a, 0xff, h * sizeof(mp_limb_t));
    b[0] = 1;
    memset(low, 0xff, n * sizeof(mp_limb_t));
    check_fft_product(a, b, n, low);

    /* x=L=1 的两种情形：1 的平方 e=0，(B^n-1)^2 的 q=B^t-1、e=1。 */
    lmmp_zero(a, n);
    lmmp_zero(b, n);
    lmmp_zero(low, n);
    low[0] = a[0] = b[0] = 1;
    check_fft_product(a, b, n, low);
    check_fft_product(a, a, n, low);
    memset(a, 0xff, n * sizeof(mp_limb_t));
    memset(b, 0xff, n * sizeof(mp_limb_t));
    check_fft_product(a, b, n, low);
    check_fft_product(a, a, n, low);

    /* 同指针全乘也应得到完整的 (B^n-1)^2。 */
    mp_ptr full = alloc_limbs(2 * n);
    lmmp_mul_fft_(full, a, n, a, n);
    TEST_CHECK(limbs_same(full, low, n) && full[n] == LIMB_MAX - 1);
    TEST_CHECK(limbs_same(full + n + 1, a, n - 1));
    lmmp_free(full);

    memset(a, 0xaa, n * sizeof(mp_limb_t));
    memset(b, 0x55, n * sizeof(mp_limb_t));
    check_fft_product(a, b, n, NULL);
    check_fft_product(a, a, n, NULL);
    lmmp_free(a);
    lmmp_free(b);
    lmmp_free(low);
}

#ifdef NDEBUG
TEST_CASE("mul/fft_multilevel_recurse", fft_multilevel_recurse_smoke) {
    /* 触发至少 2 层 SSA 递归，验证 lmmp_fft_recurse_limbs_ 与线性游标 */
    const mp_size_t n = 1048576;
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    mp_ptr r1 = alloc_limbs(2 * n + 1), r2 = alloc_limbs(2 * n + 1);
    u64 seed = 0x9e3779b97f4a7c15ull;
    random_limbs(a, n, &seed);
    random_limbs(b, n, &seed);
    r1[2 * n] = LIMB_MAX;
    r2[2 * n] = LIMB_MAX;
    lmmp_mul_fft_(r1, a, n, b, n);
    lmmp_mul_plan_t plan = lmmp_mul_fft_plan_create_(lmmp_fft_next_size_(n), b, n);
    lmmp_mul_fft_plan_exec_(r2, a, n, plan);
    lmmp_mul_plan_free_(plan);
    TEST_CHECK(limbs_same(r1, r2, 2 * n) && r1[2 * n] == LIMB_MAX && r2[2 * n] == LIMB_MAX);
    lmmp_sqr_fft_(r1, a, n);
    plan = lmmp_mul_fft_plan_create_(lmmp_fft_next_size_(n), a, n);
    lmmp_mul_fft_plan_exec_(r2, a, n, plan);
    lmmp_mul_plan_free_(plan);
    TEST_CHECK(limbs_same(r1, r2, 2 * n) && r1[2 * n] == LIMB_MAX && r2[2 * n] == LIMB_MAX);
    lmmp_free(a); lmmp_free(b); lmmp_free(r1); lmmp_free(r2);
}
#endif

void test_mul_mersenne(void) {
    TEST_RUN("mul/mersenne_dc", mersenne_dc_vs_oracle);
    TEST_RUN("mul/mersenne_dispatch_small", mersenne_dispatch_small_operands);
    TEST_RUN("mul/mersenne_next_size", mersenne_next_size_props);
    TEST_RUN("mul/mersenne_fft", mersenne_fft_single_limb);
    TEST_RUN("mul/plan_variants", plan_rot_full_and_mullo);
    TEST_RUN("mul/fft_short", fft_short_product);
    TEST_RUN("mul/fft_short", fft_crt_edges);
#ifdef NDEBUG
    TEST_RUN("mul/fft_multilevel_recurse", fft_multilevel_recurse_smoke);
#endif
}
