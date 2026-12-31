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
#include "impl/mul_ssa.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/lmmp_test_utils.h"


/*
    梅森域乘法（B^rn - 1 卷绕）验证：oracle 为全积（lmmp_mul_）加梅森折叠与
    全 1 零类归一化（B^rn - 1 转为 0）。
*/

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
           / rn/2（2an==rn 边界）；满长另走分派入口，覆盖固定模长不可行时的分治路径 */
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

TEST_CASE("mul/mersenne_size", mersenne_size_props) {
    for (mp_size_t n = 1; n <= 5000; ++n) {
        mp_size_t m = lmmp_mersenne_size_(n, 1);
        TEST_CHECK(m >= n);
    }
    const mp_size_t uses[] = {1, 2, 5, MP_SIZE_MAX};
    for (size_t i = 0; i < ARRAY_SIZE(uses); ++i) {
        mp_size_t r = uses[i];
        for (mp_size_t n = 641; n <= 16384; n += 37) {
            mp_size_t m = lmmp_mersenne_size_(n, r);
            TEST_CHECK(m >= n);
            int cached = lmmp_should_cache_mersenne_(n, r);
            if (cached || n >= MUL_MERSENNE_SSA_THRESHOLD) {
                lmmp_ssa_spec_t s;
                TEST_CHECK(m == lmmp_ssa_next_mersenne_size_(n, cached ? r : 1));
                TEST_CHECK(lmmp_ssa_choose_single_(&s, m, 0, r, 0));
            } else {
                TEST_CHECK(m == lmmp_mersenne_size_(n, 1));
            }
        }
    }
    /* 分发入口与 next_size 尺寸下的正确性 */
    u64 seed = 0x2f6e1d5a9c83b701ull;
    for (int t = 0; t < 16; ++t) {
        mp_size_t n = 3 + (mp_size_t)(xorshift64(&seed) % 900);
        mp_size_t rn = lmmp_mersenne_size_((n + n + 1) >> 1, 1);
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

TEST_CASE("mul/mersenne_ssa", mersenne_ssa_single_limb) {
    const mp_limb_t a[] = {LIMB_MAX, 0, 1, 0x8123456789abcdefull};
    const mp_limb_t b = 0xfedcba9876543210ull;
    mp_limb_t dst[2] = {0, LIMB_MAX}, ref, full[4];
    lmmp_mul_plan_t plan = lmmp_mul_mersenne_plan_create_(1, &b, 1, 0, 2);
    lmmp_mul_mersenne_plan_exec_(dst, a, 1, plan);
    mersenne_oracle(&ref, 1, a, 1, &b, 1, full);
    TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);

    for (size_t i = 0; i < ARRAY_SIZE(a); ++i) {
        mersenne_oracle(&ref, 1, a + i, 1, &b, 1, full);
        dst[0] = ~ref;
        lmmp_mul_mersenne_plan_exec_(dst, a + i, 1, plan);
        TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);
        dst[0] = ~ref;
        lmmp_mul_mersenne_ssa_(dst, 1, a + i, 1, &b, 1);
        TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);
        mersenne_oracle(&ref, 1, a + i, 1, a + i, 1, full);
        dst[0] = ~ref;
        lmmp_sqr_mersenne_ssa_(dst, 1, a + i, 1);
        TEST_CHECK(dst[0] == ref && dst[1] == LIMB_MAX);
    }
    lmmp_mul_plan_free_(plan);
    lmmp_mul_plan_free_(NULL);
}

TEST_CASE("mul/plan_variants", plan_rot_full_and_mullo) {
    u64 seed = 0x3b7d19f52a4c8e01ull;
    const mp_size_t rn = lmmp_ssa_next_mersenne_size_(256, 1);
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
    lmmp_mul_plan_t mplan = lmmp_mul_mersenne_plan_create_(rn, b, nb, rot, 2);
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
    lmmp_ssa_mul_fermat_(fdst, 1, &fa, 1, &fb, 1);
    TEST_CHECK(fdst[0] == 0 && fdst[1] == 1 && fdst[2] == LIMB_MAX);

    lmmp_mul_plan_t fplan = lmmp_mul_n_plan_create_(b, nb, 3);
    for (int i = 0; i < 3; ++i) {
        random_limbs(a, nb, &seed);
        dst[2 * nb] = LIMB_MAX;
        lmmp_mul_n_plan_exec_(dst, a, fplan);
        lmmp_mul_n_(ref, a, b, nb);
        TEST_CHECK(limbs_same(dst, ref, 2 * nb) && dst[2 * nb] == LIMB_MAX);
    }
    lmmp_mul_plan_free_(fplan);

    /* 双域 mullo 计划 */
    const mp_size_t n = 256;
    lmmp_mul_plan_t lplan = lmmp_mullo_plan_create_(b, n, 2);
    dst[n] = LIMB_MAX;
    lmmp_mullo_plan_exec_(dst, a, lplan);
    lmmp_mul_n_(ref, a, b, n);
    TEST_CHECK(limbs_same(dst, ref, n) && dst[n] == LIMB_MAX);
    lmmp_mul_plan_free_(lplan);

    lmmp_free(a); lmmp_free(b); lmmp_free(rotb);
    lmmp_free(dst); lmmp_free(ref); lmmp_free(scratch);
}

/* 用等长缓存全积、素数取模和已知低段交叉检查。 */
static void check_ssa_product(mp_srcptr a, mp_srcptr b, mp_size_t n, mp_srcptr low) {
    mp_ptr buf = alloc_limbs(6 * n + 4);
    mp_ptr dst = buf + 1, scratch = dst + 2 * n + 2, ref = scratch + 2 * n + 1;
    lmmp_mul_plan_t plan = lmmp_mul_n_plan_create_(b, n, 2);
    lmmp_mul_n_plan_exec_(ref, a, plan);
    lmmp_mul_plan_free_(plan);

    dst[-1] = scratch[-1] = LIMB_MAX;
    dst[2 * n] = scratch[2 * n] = LIMB_B_2;
    if (a == b)
        lmmp_sqr_ssa_(dst, a, n);
    else
        lmmp_mul_ssa_(dst, a, n, b, n);
    TEST_CHECK_MSG(limbs_same(dst, ref, 2 * n), "SSA vs full plan");
    TEST_CHECK(mod_is_product(dst, 2 * n, a, n, b, n));
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[2 * n] == LIMB_B_2);
    if (low)
        TEST_CHECK(limbs_same(ref, low, n));

    memset(dst, 0xa5, n * sizeof(mp_limb_t));
    dst[n] = LIMB_B_2;
    lmmp_mullo_ssa_(dst, a, b, n);
    TEST_CHECK_MSG(limbs_same(dst, ref, n), "low SSA vs full plan");
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[n] == LIMB_B_2);
    TEST_CHECK(scratch[-1] == LIMB_MAX && scratch[2 * n] == LIMB_B_2);

    lmmp_copy(scratch, b, n);
    lmmp_mullo_ssa_(scratch, a, scratch, n);
    TEST_CHECK_MSG(limbs_same(scratch, ref, n), "low SSA dst == numb");
    TEST_CHECK(scratch[-1] == LIMB_MAX && scratch[2 * n] == LIMB_B_2);

    /* 保留输出与输入同址的情形，特别是补偿仍要读取低 t 个 limb。 */
    lmmp_copy(dst, a, n);
    lmmp_mullo_ssa_(dst, dst, a == b ? dst : b, n);
    TEST_CHECK(limbs_same(dst, ref, n));
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[n] == LIMB_B_2);
    TEST_CHECK(scratch[-1] == LIMB_MAX && scratch[2 * n] == LIMB_B_2);
    lmmp_free(buf);
}

static mp_size_t choose_half_size(mp_size_t n) {
    lmmp_ssa_spec_t sm, sf;
    lmmp_ssa_choose_dual_(&sm, &sf, n, n, 1, 1, 0);
    return sm.rn;
}

static void check_ssa_size(mp_size_t n, u64* seed) {
    lmmp_ssa_spec_t sm, sf;
    lmmp_ssa_choose_dual_(&sm, &sf, n, n, 1, 1, 0);
    mp_size_t h = sm.rn;
    TEST_CHECK(sm.rn == sf.rn && sm.lenw < h && sf.lenw < h);
    TEST_CHECK(h < 2 * n && (h >= n || 6 * (n - h) <= h));

    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    random_limbs(a, n, seed);
    random_limbs(b, n, seed);
    check_ssa_product(a, b, n, NULL);
    check_ssa_product(a, a, n, NULL);
    lmmp_free(a);
    lmmp_free(b);
}

/* 逐个改变源块的字内偏移，覆盖非整字预旋转、最后不足一块以及最高位。 */
TEST_CASE("mul/ssa_param", ssa_fermat_extract) {
    mp_limb_t a[193], dst[194], one = 1;
    u64 seed = 0x4829a853fdab761dull;
    for (mp_size_t rn = 128; rn < 192; ++rn) {
        random_limbs(a, rn, &seed);
        a[rn] = 1;
        if (!a[0]) a[0] = 1;
        dst[rn + 1] = LIMB_MAX;
        lmmp_ssa_mul_fermat_(dst, rn, a, rn + 1, &one, 1);
        --a[0];  /* B^rn 等于 -1。 */
        TEST_CHECK(!dst[rn] && limbs_same(dst, a, rn) && dst[rn + 1] == LIMB_MAX);
        mp_size_t na = rn / 2 + 1;
        lmmp_ssa_mul_fermat_(dst, rn, a, na, &one, 1);
        TEST_CHECK(limbs_same(dst, a, na) && lmmp_zero_q_(dst + na, rn + 1 - na));
        TEST_CHECK(dst[rn + 1] == LIMB_MAX);
    }
}

TEST_CASE("mul/ssa_param", ssa_half_roots) {
    /* N=64，K=256。以 2^64+1 为模，逆变换尚未除以 K。 */
    mp_limb_t buf[257][2];
    mp_ptr coef[256];
    lmmp_ssa_ctx_t ctx = {buf[256], 1};
    for (mp_size_t i = 0; i < 256; ++i) {
        coef[i] = buf[i];
        coef[i][0] = i + 1;
        coef[i][1] = 0;
        lmmp_ssa_sqrt2_coef_(&ctx, coef + i, 0);
        lmmp_ssa_sqrt2_coef_(&ctx, coef + i, 0);
        TEST_CHECK(coef[i][1] <= 1 && coef[i][0] == 2 * (i + 1) + coef[i][1]);
    }
    lmmp_ssa_mersenne_half_(&ctx, coef, 8, 0);
    lmmp_ssa_mersenne_half_(&ctx, coef, 8, 1);
    for (mp_size_t i = 0; i < 256; ++i)
        TEST_CHECK(coef[i][1] <= 1 && coef[i][0] == 512 * (i + 1) + coef[i][1]);
}

TEST_CASE("mul/ssa_param", ssa_param_contract) {
    /* 覆盖层数切换、缩短补偿和缓存启用边界。大尺寸只检查规格，不分配乘积。 */
    const mp_size_t cache_start = (mp_size_t)SSA_MODF_THRESHOLD * (LIMB_BITS / 2);
    const mp_size_t sizes[] = {
        5612, 5613, 5614, 5850, 8143, 8144, 8145, 9540, cache_start - 1, cache_start, cache_start + 1,
        31999, 32000, 32641, 53169, 81920, 130625, 131072, 196608, 276465, 300001, 524288,
        624439, 654047, 1048576, 2097152, 4194304, 4194305, (mp_size_t)1 << 47
    };
    for (size_t i = 0; i < ARRAY_SIZE(sizes); ++i) {
        mp_size_t n = sizes[i];
        mp_size_t ns = lmmp_ssa_next_fermat_size_(n);
        TEST_CHECK(ns >= n);
        TEST_CHECK(lmmp_ssa_next_fermat_size_(ns) == ns);
        lmmp_ssa_spec_t base[2];
        for (int sqr = 0; sqr <= 1; ++sqr) {
            lmmp_ssa_spec_t pair[2];
            lmmp_ssa_choose_dual_(pair, pair + 1, n, n, 1, 1, sqr);
            mp_size_t h = pair[0].rn;
            TEST_CHECK(h == pair[1].rn && h < 2 * n && (h >= n || 6 * (n - h) <= h));
            for (int f = 0; f < 2; ++f) {
                lmmp_ssa_spec_t s = pair[f];
                if (!sqr)
                    base[f] = s;
                else
                    TEST_CHECK(s.rn == base[f].rn && s.k == base[f].k && s.lenw == base[f].lenw);
                TEST_CHECK((s.M << s.k) == h * LIMB_BITS);
                TEST_CHECK(s.n_bits >= 2 * s.M + s.k + 2 * f && s.n_bits == s.lenw * LIMB_BITS);
                TEST_CHECK(!(s.n_bits & (((mp_size_t)1 << (s.k - 2 + f)) - 1)));
                TEST_CHECK(s.rec_limbs == lmmp_ssa_recurse_limbs_(s.lenw, sqr));
                while (s.lenw >= SSA_MODF_THRESHOLD) {
                    mp_size_t r = s.lenw;
                    lmmp_ssa_level_fermat_(&s, r);
                    TEST_CHECK(s.lenw < r);
                }
            }
        }
    }
    const mp_size_t idempotence_edges[] = {1, 2, 64, 410, 411, 479, 480, 1024, 98240, 276465, 393088};
    for (size_t i = 0; i < ARRAY_SIZE(idempotence_edges); ++i) {
        mp_size_t n = idempotence_edges[i];
        mp_size_t ns = lmmp_ssa_next_fermat_size_(n);
        TEST_CHECK(ns >= n);
        TEST_CHECK(lmmp_ssa_next_fermat_size_(ns) == ns);
    }
    u64 seed = 0xf063a531475891abull;
    check_ssa_size(53169, &seed);
    check_ssa_size(54476, &seed);
    check_ssa_size(81920, &seed);
#ifdef NDEBUG
    check_ssa_size(222745, &seed);
#endif
}

static mp_size_t find_short_edge(mp_size_t lo, mp_size_t hi) {
    for (mp_size_t n = lo; n < hi; ++n) {
        mp_size_t h = choose_half_size(n);
        if (h == n && choose_half_size(n + 1) == n)
            return n;
    }
    return 0;
}

TEST_CASE("mul/ssa_short", ssa_short_product) {
    u64 seed = 0x3a948cf270f65b17ull;
    /* 动态定位小、中、大三段内的缩短升档点，依次覆盖 h>n、h==n、h<n。 */
    const mp_size_t ranges[3][2] = {{2000, 11000}, {11000, 20000}, {60000, 140000}};
    mp_size_t large_edge = 0;
    for (size_t i = 0; i < ARRAY_SIZE(ranges); ++i) {
        mp_size_t h = find_short_edge(ranges[i][0], ranges[i][1]);
        TEST_CHECK(h != 0);
        if (!h)
            continue;
        if (i == 2)
            large_edge = h;
        for (mp_size_t n = h - 1; n <= h + 1; ++n) {
            TEST_CHECK(choose_half_size(n) == h);
            check_ssa_size(n, &seed);
        }
    }

    const mp_size_t sizes[] = {
        MULLO_DC_THRESHOLD > 1 ? MULLO_DC_THRESHOLD - 1 : 1, MULLO_DC_THRESHOLD,
        8191, 8192, 8193, 16383, 16384, 16385, 65535, 65536, 65537, 98304, 131071, 131072, 131073
    };
    for (size_t i = 0; i < ARRAY_SIZE(sizes); ++i)
        check_ssa_size(sizes[i], &seed);

    /* t 为偶数。分治中的全乘或平方可进入 SSA，长补偿即使 t 本身可缩短也须用标准模长。 */
    if (large_edge) {
        const mp_size_t limits[] = {MULLO_DC_THRESHOLD, SQRLO_DC_THRESHOLD};
        for (size_t i = 0; i < ARRAY_SIZE(limits); ++i) {
            if (i && limits[i] == limits[0])
                continue;
            mp_size_t split = large_edge + (limits[i] + 1) / 2;
            for (mp_size_t n = split - 1; n <= split + 1; ++n) {
                TEST_CHECK(choose_half_size(n) <= large_edge);
                check_ssa_size(n, &seed);
            }
        }
        check_ssa_size(large_edge + 2048, &seed);
        check_ssa_size(large_edge + 4096, &seed);
    }
    TEST_CHECK(choose_half_size(8192) < 8192);
}

TEST_CASE("mul/ssa_short", ssa_crt_edges) {
    const mp_size_t n = 8192, h = choose_half_size(n);
    TEST_CHECK(h < n && 6 * (n - h) <= h);
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n), low = alloc_limbs(n);
    lmmp_zero(a, n);
    lmmp_zero(b, n);
    lmmp_zero(low, n);
    check_ssa_product(a, b, n, low);
    check_ssa_product(a, a, n, low);

    /* H=B^h。标准模长下平方为 H，V[h]=1，X=1，低段减一得到 0。 */
    a[h / 2] = 1;
    check_ssa_product(a, a, h, low);
    check_ssa_product(a, a, h - 1, low);
    a[h / 2] = 0;

    /* H^2：两个输入对 H+1 取余都要保留顶 limb，x=1>L=0。 */
    a[h] = b[h] = 1;
    check_ssa_product(a, a, n, low);
    check_ssa_product(a, b, n, low);

    /* (H-1)(H+1)=H^2-1：X=V=0，x<L，借位一直传到输出末尾。 */
    a[h] = 0;
    memset(a, 0xff, h * sizeof(mp_limb_t));
    b[0] = 1;
    memset(low, 0xff, n * sizeof(mp_limb_t));
    check_ssa_product(a, b, n, low);

    /* x=L=1 的两种情形：1 的平方 e=0，(B^n-1)^2 的 q=B^t-1、e=1。 */
    lmmp_zero(a, n);
    lmmp_zero(b, n);
    lmmp_zero(low, n);
    low[0] = a[0] = b[0] = 1;
    check_ssa_product(a, b, n, low);
    check_ssa_product(a, a, n, low);
    memset(a, 0xff, n * sizeof(mp_limb_t));
    memset(b, 0xff, n * sizeof(mp_limb_t));
    check_ssa_product(a, b, n, low);
    check_ssa_product(a, a, n, low);

    /* 同指针全乘也应得到完整的 (B^n-1)^2。 */
    mp_ptr full = alloc_limbs(2 * n);
    lmmp_mul_ssa_(full, a, n, a, n);
    TEST_CHECK(limbs_same(full, low, n) && full[n] == LIMB_MAX - 1);
    TEST_CHECK(limbs_same(full + n + 1, a, n - 1));
    lmmp_free(full);

    memset(a, 0xaa, n * sizeof(mp_limb_t));
    memset(b, 0x55, n * sizeof(mp_limb_t));
    check_ssa_product(a, b, n, NULL);
    check_ssa_product(a, a, n, NULL);
    lmmp_free(a);
    lmmp_free(b);
    lmmp_free(low);
}

static void check_unbalance_ssa_product(mp_srcptr a, mp_size_t na, mp_srcptr b, mp_size_t nb) {
    mp_size_t nab = na + nb;
    mp_ptr buf = alloc_limbs(nab + 2 * na + 4);
    mp_ptr dst = buf + 1;
    mp_ptr ref = dst + nab + 2;
    dst[-1] = LIMB_MAX;
    dst[nab] = LIMB_B_2;
    lmmp_mul_ssa_(dst, a, na, b, nb);
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[nab] == LIMB_B_2);

    /* 将短操作数补到等长，走缓存全积，另用素数取模交叉检查。 */
    mp_ptr padded = alloc_limbs(na);
    lmmp_copy(padded, b, nb);
    lmmp_zero(padded + nb, na - nb);
    lmmp_mul_plan_t plan = lmmp_mul_n_plan_create_(padded, na, MP_SIZE_MAX);
    lmmp_mul_n_plan_exec_(ref, a, plan);
    lmmp_mul_plan_free_(plan);
    lmmp_free(padded);
    TEST_CHECK(lmmp_zero_q_(ref + nab, na - nb));
    TEST_CHECK(limbs_same(dst, ref, nab));
    TEST_CHECK(mod_is_product(dst, nab, a, na, b, nb));
    lmmp_free(buf);
}

TEST_CASE("mul/ssa_short", ssa_short_unbalance) {
    /* 禁止缩短时无需补偿。复用仅改变根层变换在模型中的权重。 */
    int changed = 0;
    for (mp_size_t n = 1024; n <= 32768; n += 31) {
        lmmp_ssa_spec_t m, f, mc, fc;
        lmmp_ssa_choose_dual_(&m, &f, n, n, 1, 0, 0);
        TEST_CHECK(m.rn >= n && m.rn == f.rn);
        lmmp_ssa_choose_dual_(&m, &f, n, n, 1, 1, 0);
        lmmp_ssa_choose_dual_(&mc, &fc, n, n, MP_SIZE_MAX, 1, 0);
        changed |= m.rn != mc.rn || m.k != mc.k || f.k != fc.k;
    }
    TEST_CHECK(changed);

    /* 2. 不平衡规格契约（覆盖奇偶 na+nb、不同比例及超大尺寸）。 */
    const struct { mp_size_t na, nb; } contract_shapes[] = {
        {5000, 2000}, {5001, 2000}, {16000, 2000}, {16385, 2001},
        {25000, 10000}, {49152, 16384}, {49153, 16384}, {65536, 4096},
        {81920, 32768}, {150000, 50000}, {196608, 65536}, {300000, 100000},
        {300000, 200000}, {393216, 131072}, {655360, 131072}, {264765, 262144},
        {(mp_size_t)1 << 47, ((mp_size_t)1 << 47) - 1023},
        {(mp_size_t)1 << 47, (mp_size_t)1 << 45},
    };
    for (size_t i = 0; i < ARRAY_SIZE(contract_shapes); ++i) {
        mp_size_t na = contract_shapes[i].na;
        mp_size_t nb = contract_shapes[i].nb;
        mp_size_t L = na + nb;
        lmmp_ssa_spec_t sm, sf;
        lmmp_ssa_choose_dual_(&sm, &sf, na, nb, 1, 1, 0);
        mp_size_t h = sm.rn;
        TEST_CHECK(h == sf.rn && h < L && sm.lenw < h && sf.lenw < h);
        if (2 * h < L) {
            mp_size_t t = L - 2 * h;
            TEST_CHECK(t > 0 && t <= nb && 3 * t <= h);
        }
    }

    /* 3. 端到端不平衡全积对拍与金丝雀检测。 */
    u64 seed = 0x7c9a3e51b2d4f608ull;
    const struct { mp_size_t na, nb; } run_shapes[] = {
        /* 两端均折叠（nb > h），含奇偶 t */
        {8193, 8191}, {8194, 8191}, {32771, 32767},
        /* 仅 numa 折叠并缩短（nb <= h < na <= 2*h），含奇偶 t */
        {5000, 2000}, {5001, 2000}, {25000, 10000},
        {49152, 16384}, {49153, 16384}, {81920, 32768}, {150000, 50000},
        /* 高比例（t <= nb 约束生效） */
        {16000, 2000}, {16385, 2001}, {65536, 4096},
#ifdef NDEBUG
        /* 长补偿（t >= MULLO_DC_THRESHOLD 且 na > nb） */
        {196608, 65536}, {300000, 100000},
#endif
    };
    for (size_t i = 0; i < ARRAY_SIZE(run_shapes); ++i) {
        mp_size_t na = run_shapes[i].na;
        mp_size_t nb = run_shapes[i].nb;
        mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
        random_limbs(a, na, &seed);
        random_limbs(b, nb, &seed);
        check_unbalance_ssa_product(a, na, b, nb);
        lmmp_free(a);
        lmmp_free(b);
    }

    /* 极端模式与共享输入指针（na > nb 且 numa == numb）。 */
    const struct { mp_size_t na, nb; } edge_shapes[] = {{49152, 16384}, {8193, 8191}};
    for (size_t i = 0; i < ARRAY_SIZE(edge_shapes); ++i) {
        mp_size_t na = edge_shapes[i].na;
        mp_size_t nb = edge_shapes[i].nb;
        mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
        lmmp_zero(a, na);
        lmmp_zero(b, nb);
        check_unbalance_ssa_product(a, na, b, nb);
        memset(a, 0xff, (size_t)na * sizeof(mp_limb_t));
        memset(b, 0xff, (size_t)nb * sizeof(mp_limb_t));
        check_unbalance_ssa_product(a, na, b, nb);
        random_limbs(a, na, &seed);
        check_unbalance_ssa_product(a, na, a, nb);
        lmmp_free(a);
        lmmp_free(b);
    }
}

#ifdef NDEBUG
TEST_CASE("mul/ssa_multilevel_recurse", ssa_multilevel_recurse_smoke) {
    /* 等长全积计划触发多层 SSA，验证 lmmp_ssa_recurse_limbs_ 与线性游标 */
    const mp_size_t n = 1048576;
    mp_ptr a = alloc_limbs(n), b = alloc_limbs(n);
    mp_ptr r1 = alloc_limbs(2 * n + 1), r2 = alloc_limbs(2 * n + 1);
    u64 seed = 0x9e3779b97f4a7c15ull;
    random_limbs(a, n, &seed);
    random_limbs(b, n, &seed);
    r1[2 * n] = LIMB_MAX;
    r2[2 * n] = LIMB_MAX;
    lmmp_mul_ssa_(r1, a, n, b, n);
    lmmp_mul_plan_t plan = lmmp_mul_n_plan_create_(b, n, 2);
    lmmp_mul_n_plan_exec_(r2, a, plan);
    lmmp_mul_plan_free_(plan);
    TEST_CHECK(limbs_same(r1, r2, 2 * n) && r1[2 * n] == LIMB_MAX && r2[2 * n] == LIMB_MAX);
    lmmp_sqr_ssa_(r1, a, n);
    plan = lmmp_mul_n_plan_create_(a, n, 2);
    lmmp_mul_n_plan_exec_(r2, a, plan);
    lmmp_mul_plan_free_(plan);
    TEST_CHECK(limbs_same(r1, r2, 2 * n) && r1[2 * n] == LIMB_MAX && r2[2 * n] == LIMB_MAX);
    lmmp_free(a); lmmp_free(b); lmmp_free(r1); lmmp_free(r2);
}
#endif

static void check_unbalance_exec_and_oracle(
    mp_srcptr a,
    mp_size_t na,
    mp_srcptr b,
    mp_size_t nb,
    int check_dispatch
) {
    mp_size_t nab = na + nb;
    mp_ptr buf = alloc_limbs(2 * nab + 6);
    mp_ptr dst = buf + 1;
    mp_ptr ref = dst + nab + 2;
    dst[-1] = LIMB_MAX;
    dst[nab] = LIMB_B_2;
    lmmp_mul_ssa_unbalance_(dst, a, na, b, nb);
    TEST_CHECK(dst[-1] == LIMB_MAX && dst[nab] == LIMB_B_2);

    lmmp_mul_ssa_(ref, a, na, b, nb);
    TEST_CHECK_MSG(limbs_same(dst, ref, nab), "mul_ssa_unbalance vs mul_ssa");
    TEST_CHECK(mod_is_product(dst, nab, a, na, b, nb));

    if (check_dispatch) {
        dst[-1] = LIMB_MAX;
        dst[nab] = LIMB_B_2;
        lmmp_mul_(dst, a, na, b, nb);
        TEST_CHECK(dst[-1] == LIMB_MAX && dst[nab] == LIMB_B_2);
        TEST_CHECK_MSG(limbs_same(dst, ref, nab), "mul_ dispatch vs mul_ssa");
    }
    lmmp_free(buf);
}

TEST_CASE("mul/ssa_unbalance", ssa_unbalance_plan_and_tails) {
    u64 seed = 0x51a7e9c302468bdfull;
    int hit_single = 0, hit_none = 0, hit_absorb = 0, hit_mersenne = 0, hit_dual = 0, hit_uncached = 0;

    /* 1. 极小合法边界（@warning na >= 3*nb）。 */
    const struct { mp_size_t na, nb; } tiny[] = {{3, 1}, {10, 1}, {100, 30}, {300, 100}};
    for (size_t i = 0; i < ARRAY_SIZE(tiny); ++i) {
        mp_size_t na = tiny[i].na, nb = tiny[i].nb;
        mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
        random_limbs(a, na, &seed);
        random_limbs(b, nb, &seed);
        check_unbalance_exec_and_oracle(a, na, b, nb, 0);
        lmmp_free(a);
        lmmp_free(b);
    }

    /* 2. 固定形状覆盖单块、多块及 mul_ 分派（na >= 3*nb）。 */
    const struct { mp_size_t na, nb; int check_disp; } shapes[] = {
        {12288, 4096, 1}, {24576, 4096, 1}, {36000, 4096, 1},
        {46284, 4096, 1}, {64307, 4096, 1}, {99942, 4096, 1},
        {49152, 16384, 1}, {101580, 16384, 1}, {149094, 16384, 1},
        {185139, 16384, 1}, {257228, 16384, 1},
        {203167, 32769, 1},
    };
    for (size_t i = 0; i < ARRAY_SIZE(shapes); ++i) {
        mp_size_t na = shapes[i].na, nb = shapes[i].nb;
        lmmp_ssa_unbal_plan_t up;
        lmmp_ssa_choose_unbal_plan_(&up, na, nb);
        if (up.use_single) {
            ++hit_single;
        } else {
            mp_size_t h = up.sm.rn;
            TEST_CHECK(h == up.sf.rn && up.sna == 2 * h - nb);
            TEST_CHECK(up.sm.lenw < h && up.sf.lenw < h);
            if (up.tail_mode == LMMP_SSA_TAIL_NONE) ++hit_none;
            else if (up.tail_mode == LMMP_SSA_TAIL_ABSORB) ++hit_absorb;
            else if (up.tail_mode == LMMP_SSA_TAIL_MERSENNE) ++hit_mersenne;
            else if (up.tail_mode == LMMP_SSA_TAIL_DUAL) ++hit_dual;
            else if (up.tail_mode == LMMP_SSA_TAIL_UNCACHED) ++hit_uncached;
        }
        mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
        random_limbs(a, na, &seed);
        random_limbs(b, nb, &seed);
        check_unbalance_exec_and_oracle(a, na, b, nb, shapes[i].check_disp);
        lmmp_free(a);
        lmmp_free(b);
    }

    /* 3. 动态构造以保证 NONE、ABSORB（奇偶）、DUAL、MERSENNE、UNCACHED 均被命中。 */
    const mp_size_t probe_nbs[] = {4096, 16384};
    for (size_t bi = 0; bi < ARRAY_SIZE(probe_nbs); ++bi) {
        mp_size_t nb = probe_nbs[bi];
        lmmp_ssa_unbal_plan_t base_up;
        lmmp_ssa_choose_unbal_plan_(&base_up, 16 * nb, nb);
        if (base_up.use_single)
            continue;
        mp_size_t sna = base_up.sna;
        mp_size_t h = base_up.sm.rn;
        const mp_size_t offsets[] = {
            0, 1, 601, 1000,
            h > nb + 256 ? h - nb - 256 : 1,
            h > nb ? h - nb : 1,
            h - nb + 1000,
            sna - 1,
        };
        for (mp_size_t q = 2; q <= 3; ++q) {
            for (size_t oi = 0; oi < ARRAY_SIZE(offsets); ++oi) {
                mp_size_t na = q * sna + offsets[oi];
                if (na < 3 * nb)
                    continue;
                lmmp_ssa_unbal_plan_t up;
                lmmp_ssa_choose_unbal_plan_(&up, na, nb);
                if (up.use_single) {
                    ++hit_single;
                } else {
                    if (up.tail_mode == LMMP_SSA_TAIL_NONE) ++hit_none;
                    else if (up.tail_mode == LMMP_SSA_TAIL_ABSORB) ++hit_absorb;
                    else if (up.tail_mode == LMMP_SSA_TAIL_MERSENNE) ++hit_mersenne;
                    else if (up.tail_mode == LMMP_SSA_TAIL_DUAL) ++hit_dual;
                    else if (up.tail_mode == LMMP_SSA_TAIL_UNCACHED) ++hit_uncached;
                }
                mp_ptr a = alloc_limbs(na), b = alloc_limbs(nb);
                random_limbs(a, na, &seed);
                random_limbs(b, nb, &seed);
                check_unbalance_exec_and_oracle(a, na, b, nb, 0);
                lmmp_free(a);
                lmmp_free(b);
            }
        }
    }

    /* 4. 极端输入模式（全 0、全 0xFF、交替位）。 */
    const mp_size_t pat_na = 101580, pat_nb = 16384;
    mp_ptr pa = alloc_limbs(pat_na), pb = alloc_limbs(pat_nb);
    lmmp_zero(pa, pat_na);
    lmmp_zero(pb, pat_nb);
    check_unbalance_exec_and_oracle(pa, pat_na, pb, pat_nb, 0);
    memset(pa, 0xff, (size_t)pat_na * sizeof(mp_limb_t));
    memset(pb, 0xff, (size_t)pat_nb * sizeof(mp_limb_t));
    check_unbalance_exec_and_oracle(pa, pat_na, pb, pat_nb, 0);
    memset(pa, 0xaa, (size_t)pat_na * sizeof(mp_limb_t));
    memset(pb, 0x55, (size_t)pat_nb * sizeof(mp_limb_t));
    check_unbalance_exec_and_oracle(pa, pat_na, pb, pat_nb, 0);
    lmmp_free(pa);
    lmmp_free(pb);

    TEST_CHECK(hit_single > 0);
    TEST_CHECK(hit_none > 0);
    TEST_CHECK(hit_absorb > 0);
    TEST_CHECK(hit_dual > 0 || hit_mersenne > 0);
    TEST_CHECK(hit_uncached > 0);
}

static void fold_mersenne_ref(mp_ptr dst, mp_srcptr src, mp_size_t sn, mp_size_t rn) {
    mp_size_t copy_n = sn <= rn ? sn : rn;
    lmmp_copy(dst, src, copy_n);
    lmmp_zero(dst + copy_n, rn - copy_n);
    while (sn > rn) {
        src += rn;
        sn -= rn;
        if (lmmp_add_(dst, dst, rn, src, sn <= rn ? sn : rn))
            lmmp_inc(dst);
    }
    mp_size_t i = 0;
    while (i < rn && dst[i] == LIMB_MAX)
        ++i;
    if (i == rn)
        lmmp_zero(dst, rn);
}

TEST_CASE("mul/mersenne_ssa", mersenne_opt_spec_and_plan) {
    u64 seed = 0x3141592653589793ull;
    const mp_size_t sizes[] = {4096, 10240, 32768, 65536, 100000, 131072};
    for (size_t i = 0; i < ARRAY_SIZE(sizes); ++i) {
        mp_size_t n = sizes[i];
        mp_size_t rn = lmmp_mersenne_size_(n, 2);
        lmmp_ssa_spec_t s;
        TEST_CHECK(rn >= n);
        TEST_CHECK(lmmp_ssa_choose_single_(&s, rn, 0, 2, 0) == 1);
        TEST_CHECK(s.rn == rn && s.lenw < rn);

        mp_size_t nb = rn / 2;
        mp_ptr a = alloc_limbs(rn), b = alloc_limbs(nb);
        mp_ptr dst = alloc_limbs(rn), ref = alloc_limbs(rn), prod = alloc_limbs(rn + nb);
        random_limbs(a, rn, &seed);
        random_limbs(b, nb, &seed);
        lmmp_mul_plan_t plan = lmmp_mul_mersenne_plan_create_(rn, b, nb, 0, 2);
        lmmp_mul_mersenne_plan_exec_(dst, a, rn, plan);
        lmmp_mul_plan_free_(plan);
        lmmp_mul_(prod, a, rn, b, nb);
        fold_mersenne_ref(ref, prod, rn + nb, rn);
        TEST_CHECK(limbs_same(dst, ref, rn));
        lmmp_free(a);
        lmmp_free(b);
        lmmp_free(dst);
        lmmp_free(ref);
        lmmp_free(prod);

        if (n == 10240 || n == 32768 || n == 65536) {
            mp_size_t rnf = lmmp_mersenne_size_(n, 1);
            a = alloc_limbs(rnf);
            b = alloc_limbs(rnf);
            dst = alloc_limbs(rnf);
            ref = alloc_limbs(rnf);
            prod = alloc_limbs(2 * rnf);
            random_limbs(a, rnf, &seed);
            random_limbs(b, rnf, &seed);

            lmmp_mul_mersenne_ssa_(dst, rnf, a, rnf, b, rnf);
            lmmp_mul_ssa_(prod, a, rnf, b, rnf);
            fold_mersenne_ref(ref, prod, 2 * rnf, rnf);
            TEST_CHECK(limbs_same(dst, ref, rnf));

            lmmp_sqr_mersenne_ssa_(dst, rnf, a, rnf);
            lmmp_sqr_ssa_(prod, a, rnf);
            fold_mersenne_ref(ref, prod, 2 * rnf, rnf);
            TEST_CHECK(limbs_same(dst, ref, rnf));

            lmmp_free(a);
            lmmp_free(b);
            lmmp_free(dst);
            lmmp_free(ref);
            lmmp_free(prod);
        }
    }

    /* 验证向上取整返回的可行模长与固定模长搜索在跳档边界附近保持一致。 */
    const mp_size_t rep_cases[] = {1, 2, MP_SIZE_MAX};
    for (size_t ri = 0; ri < ARRAY_SIZE(rep_cases); ++ri) {
        mp_size_t repeats = rep_cases[ri];
        for (mp_size_t n = 1; n <= 4096; ++n) {
            mp_size_t rn = lmmp_ssa_next_mersenne_size_(n, repeats);
            lmmp_ssa_spec_t s;
            TEST_CHECK(rn >= n);
            TEST_CHECK(lmmp_ssa_choose_single_(&s, rn, 0, repeats, 0) == 1);
            TEST_CHECK(s.rn == rn && (s.lenw < rn || rn == 1));
        }
        for (mp_size_t p = 8192; p <= 131072; p <<= 1) {
            for (mp_size_t d = 0; d <= 16; ++d) {
                mp_size_t n = p - 8 + d;
                mp_size_t rn = lmmp_ssa_next_mersenne_size_(n, repeats);
                lmmp_ssa_spec_t s;
                TEST_CHECK(rn >= n);
                TEST_CHECK(lmmp_ssa_choose_single_(&s, rn, 0, repeats, 0) == 1);
                TEST_CHECK(s.rn == rn && s.lenw < rn);
            }
        }
    }
}

void test_mul_mersenne(void) {
    TEST_RUN("mul/mersenne_dc", mersenne_dc_vs_oracle);
    TEST_RUN("mul/mersenne_dispatch_small", mersenne_dispatch_small_operands);
    TEST_RUN("mul/mersenne_size", mersenne_size_props);
    TEST_RUN("mul/mersenne_ssa", mersenne_ssa_single_limb);
    TEST_RUN("mul/mersenne_ssa", mersenne_opt_spec_and_plan);
    TEST_RUN("mul/plan_variants", plan_rot_full_and_mullo);
    TEST_RUN("mul/ssa_param", ssa_fermat_extract);
    TEST_RUN("mul/ssa_param", ssa_half_roots);
    TEST_RUN("mul/ssa_param", ssa_param_contract);
    TEST_RUN("mul/ssa_short", ssa_short_product);
    TEST_RUN("mul/ssa_short", ssa_crt_edges);
    TEST_RUN("mul/ssa_short", ssa_short_unbalance);
    TEST_RUN("mul/ssa_unbalance", ssa_unbalance_plan_and_tails);
#ifdef NDEBUG
    TEST_RUN("mul/ssa_multilevel_recurse", ssa_multilevel_recurse_smoke);
#endif
}
