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

#include "cases.h"
#include "impl/mul_ssa.h"
#include "impl/inlines.h"
#include "impl/mul_plan.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"

#include <stdlib.h>

#define MP_CANARY ((mp_limb_t)0xDEADBEEFCAFEBABEULL)

static mp_limb_t mp_rng(mp_limb_t* state) {
    mp_limb_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static void mp_fill_rand(mp_ptr p, mp_size_t n, mp_limb_t* state) {
    for (mp_size_t i = 0; i < n; ++i)
        p[i] = mp_rng(state);
}

static void mp_fill_all(mp_ptr p, mp_size_t n, mp_limb_t v) {
    for (mp_size_t i = 0; i < n; ++i)
        p[i] = v;
}

static void mp_set_canary(mp_ptr p, mp_size_t n) {
    p[n] = MP_CANARY;
    p[n + 1] = MP_CANARY ^ 1;
}

static int mp_check_canary(mp_srcptr p, mp_size_t n) {
    return p[n] == MP_CANARY && p[n + 1] == (MP_CANARY ^ 1);
}

static void mp_mul_any(mp_ptr dst, mp_srcptr a, mp_size_t na, mp_srcptr b, mp_size_t nb) {
    if (na >= nb)
        lmmp_mul_(dst, a, na, b, nb);
    else
        lmmp_mul_(dst, b, nb, a, na);
}

TEST_CASE("lmmpn/mul_partial", should_cache_model) {
    TEST_CHECK(!lmmp_plan_should_cache_(10000, 0, 500, 1000));
    TEST_CHECK(!lmmp_plan_should_cache_(10000, 1, 500, 1000));
    TEST_CHECK(!lmmp_plan_should_cache_(499, MP_SIZE_MAX, 500, 1000));
    TEST_CHECK(lmmp_plan_should_cache_(500, MP_SIZE_MAX, 500, 1000));
    TEST_CHECK(!lmmp_plan_should_cache_(999, 2, 500, 1000));
    TEST_CHECK(lmmp_plan_should_cache_(1000, 2, 500, 1000));
    /* repeats = 3: (m - 500) * 2 >= 500 <=> m >= 750 */
    TEST_CHECK(!lmmp_plan_should_cache_(749, 3, 500, 1000));
    TEST_CHECK(lmmp_plan_should_cache_(750, 3, 500, 1000));
    /* repeats = 5: (m - 500) * 4 >= 500 <=> m >= 625 */
    TEST_CHECK(!lmmp_plan_should_cache_(624, 5, 500, 1000));
    TEST_CHECK(lmmp_plan_should_cache_(625, 5, 500, 1000));
}

TEST_CASE("lmmpn/mul_partial", mul_n_and_mullo_plan) {
    mp_limb_t seed = 0x123456789ABCDEFULL;
    mp_size_t sizes[] = {
        1, 7, MUL_SSA_THRESHOLD - 1, MUL_SSA_THRESHOLD,
        MUL_N_CACHE_INF_THRESHOLD, MULLO_DC_THRESHOLD - 1, MULLO_DC_THRESHOLD,
        MULLO_CACHE_INF_THRESHOLD, SQRLO_DC_THRESHOLD - 1, SQRLO_DC_THRESHOLD, SQRLO_DC_THRESHOLD + 1
    };
    mp_size_t reps[] = {1, 2, 3, 5, MP_SIZE_MAX};
    for (size_t si = 0; si < sizeof(sizes) / sizeof(sizes[0]); ++si) {
        mp_size_t n = sizes[si];
        if (n == 0)
            continue;
        mp_ptr a = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        mp_ptr b = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        mp_ptr ref = malloc((size_t)(2 * n + 2) * sizeof(mp_limb_t));
        mp_ptr dst = malloc((size_t)(2 * n + 2) * sizeof(mp_limb_t));
        mp_ptr scr = malloc((size_t)(2 * n + 2) * sizeof(mp_limb_t));
        TEST_CHECK(a && b && ref && dst && scr);
        mp_fill_rand(a, n, &seed);
        mp_fill_rand(b, n, &seed);
        lmmp_mul_n_(ref, a, b, n);

        for (size_t ri = 0; ri < sizeof(reps) / sizeof(reps[0]); ++ri) {
            mp_size_t r = reps[ri];
            lmmp_mul_plan_t mp = NULL;
            mp_set_canary(dst, 2 * n);
            lmmp_mul_n_plan_(dst, a, b, n, r, &mp);
            TEST_CHECK(mp_check_canary(dst, 2 * n));
            TEST_CHECK(lmmp_cmp_(dst, ref, 2 * n) == 0);
            TEST_CHECK((mp != NULL) == lmmp_should_cache_mul_n_(n, r));
            if (mp != NULL) {
                mp_fill_rand(a, n, &seed);
                lmmp_mul_n_(ref, a, b, n);
                mp_set_canary(dst, 2 * n);
                lmmp_mul_n_plan_(dst, a, b, n, r, &mp);
                TEST_CHECK(mp_check_canary(dst, 2 * n));
                TEST_CHECK(lmmp_cmp_(dst, ref, 2 * n) == 0);
            }
            lmmp_mul_plan_free_(mp);

            lmmp_sqr_(ref, a, n);
            mp_set_canary(dst, n);
            lmmp_mul_plan_t square = NULL;
            lmmp_mullo_n_plan_(dst, a, a, n, NULL, r, &square);
            TEST_CHECK(square == NULL && mp_check_canary(dst, n) && lmmp_cmp_(dst, ref, n) == 0);
            lmmp_mullo_n_plan_(dst, a, a, n, scr, 1, NULL);
            TEST_CHECK(lmmp_cmp_(dst, ref, n) == 0);

            lmmp_mul_n_(ref, a, b, n);
            lmmp_mul_plan_t lp = NULL;
            mp_set_canary(dst, n);
            lmmp_mullo_n_plan_(dst, a, b, n, scr, r, &lp);
            TEST_CHECK(mp_check_canary(dst, n));
            TEST_CHECK(lmmp_cmp_(dst, ref, n) == 0);
            TEST_CHECK((lp != NULL) == lmmp_should_cache_mullo_(n, r));
            if (lp != NULL) {
                mp_fill_rand(a, n, &seed);
                lmmp_mul_n_(ref, a, b, n);
                mp_set_canary(dst, n);
                lmmp_mullo_n_plan_(dst, a, b, n, scr, r, &lp);
                TEST_CHECK(mp_check_canary(dst, n));
                TEST_CHECK(lmmp_cmp_(dst, ref, n) == 0);
            }
            lmmp_mul_plan_free_(lp);
        }
        free(a);
        free(b);
        free(ref);
        free(dst);
        free(scr);
    }
}

TEST_CASE("lmmpn/mul_partial", mul_hi_known_lo_modes) {
    mp_limb_t seed = 0xCAFEBABE11223344ULL;
    mp_size_t na_list[] = {
        1, 9, MUL_MERSENNE_DC_THRESHOLD - 1, MUL_MERSENNE_DC_THRESHOLD,
        MUL_MERSENNE_CACHE_INF_THRESHOLD, MUL_MERSENNE_SSA_THRESHOLD, 1200
    };
    for (size_t i = 0; i < sizeof(na_list) / sizeof(na_list[0]); ++i) {
        mp_size_t na = na_list[i];
        mp_size_t nb = na > 3 ? (i & 1 ? na : na - na / 3) : na;
        if (nb == 0)
            nb = 1;
        mp_ptr fixed = malloc((size_t)(na + 2) * sizeof(mp_limb_t));
        mp_ptr var = malloc((size_t)(nb + 2) * sizeof(mp_limb_t));
        mp_ptr prod = malloc((size_t)(na + nb + 2) * sizeof(mp_limb_t));
        mp_ptr lo = malloc((size_t)(nb + 2) * sizeof(mp_limb_t));
        mp_ptr dst = malloc((size_t)(na + 2) * sizeof(mp_limb_t));
        mp_ptr ref = malloc((size_t)(na + 2) * sizeof(mp_limb_t));
        TEST_CHECK(fixed && var && prod && lo && dst && ref);

        for (int pattern = 0; pattern < 3; ++pattern) {
            if (pattern == 0) {
                mp_fill_rand(fixed, na, &seed);
                mp_fill_rand(var, nb, &seed);
            } else if (pattern == 1) {
                mp_fill_all(fixed, na, LIMB_MAX);
                mp_fill_all(var, nb, LIMB_MAX);
            } else {
                mp_fill_all(fixed, na, 0);
                mp_fill_all(var, nb, 0);
                if (na > 0)
                    fixed[na - 1] = 1;
                if (nb > 0)
                    var[0] = 1;
            }
            lmmp_mul_(prod, fixed, na, var, nb);

            /* EXACT */
            lmmp_copy(lo, prod, nb);
            lmmp_mul_plan_t plan = NULL;
            mp_size_t rep = (pattern == 0) ? 2 : MP_SIZE_MAX;
            mp_set_canary(dst, na);
            lmmp_mul_hi_known_lo_(dst, fixed, na, var, nb, lo, LMMP_KNOWN_LO_EXACT, rep, &plan);
            TEST_CHECK(mp_check_canary(dst, na));
            TEST_CHECK(lmmp_cmp_(dst, prod + nb, na) == 0);
            lmmp_mul_plan_free_(plan);

            /* NEG: lo = -prod_lo mod B^nb, ref = prod_hi + [prod_lo != 0] */
            mp_limb_t nz = !lmmp_zero_q_(prod, nb);
            if (nz) {
                lmmp_not_(lo, prod, nb);
                lmmp_inc(lo);
            } else {
                lmmp_zero(lo, nb);
            }
            lmmp_copy(ref, prod + nb, na);
            if (nz)
                (void)lmmp_add_1_(ref, ref, na, 1);
            plan = NULL;
            mp_set_canary(dst, na);
            lmmp_mul_hi_known_lo_(dst, fixed, na, var, nb, lo, LMMP_KNOWN_LO_NEG, rep, &plan);
            TEST_CHECK(mp_check_canary(dst, na));
            TEST_CHECK(lmmp_cmp_(dst, ref, na) == 0);
            lmmp_mul_plan_free_(plan);
        }

        /* ONE: construct odd fixed and exact inverse mod B^nb */
        mp_fill_rand(fixed, na, &seed);
        fixed[0] |= 1;
        lmmp_binvert_(var, fixed, nb, nb);
        lmmp_mul_(prod, fixed, na, var, nb);
        lmmp_mul_plan_t plan = NULL;
        mp_set_canary(dst, na);
        lmmp_mul_hi_known_lo_(dst, fixed, na, var, nb, NULL, LMMP_KNOWN_LO_ONE, MP_SIZE_MAX, &plan);
        TEST_CHECK(mp_check_canary(dst, na));
        TEST_CHECK(lmmp_cmp_(dst, prod + nb, na) == 0);
        lmmp_mul_plan_free_(plan);

        free(fixed);
        free(var);
        free(prod);
        free(lo);
        free(dst);
        free(ref);
    }
}

TEST_CASE("lmmpn/mul_partial", mul_mid_known_lo_cases) {
    mp_limb_t seed = 0x9988776655443322ULL;
    mp_size_t na_list[] = {
        3, MULMID_SPLIT_THRESHOLD - 1, MULMID_SPLIT_THRESHOLD,
        MULMID_MODM_THRESHOLD - 1, MULMID_MODM_THRESHOLD, 513, 1024
    };
    for (size_t i = 0; i < sizeof(na_list) / sizeof(na_list[0]); ++i) {
        mp_size_t na = na_list[i];
        mp_size_t nb = (na + 1) / 2;
        mp_size_t k = na - nb;
        mp_ptr a = malloc((size_t)(na + 2) * sizeof(mp_limb_t));
        mp_ptr b = malloc((size_t)(nb + 2) * sizeof(mp_limb_t));
        mp_ptr prod = malloc((size_t)(na + nb + 2) * sizeof(mp_limb_t));
        mp_ptr dst = malloc((size_t)(k + 2) * sizeof(mp_limb_t));
        TEST_CHECK(a && b && prod && dst);

        mp_fill_rand(a, na, &seed);
        mp_fill_rand(b, nb, &seed);
        lmmp_mul_(prod, a, na, b, nb);
        mp_set_canary(dst, k);
        lmmp_mul_mid_known_lo_(dst, a, na, b, nb, prod, NULL);
        TEST_CHECK(mp_check_canary(dst, k));
        TEST_CHECK(lmmp_cmp_(dst, prod + nb, k) == 0);

        /* lo == NULL (a*b ≡ 1 mod B^nb) and all-0xFF edge */
        mp_fill_all(a, na, LIMB_MAX);
        a[0] |= 1;
        lmmp_binvert_(b, a, nb, nb);
        lmmp_mul_(prod, a, na, b, nb);
        mp_set_canary(dst, k);
        lmmp_mul_mid_known_lo_(dst, a, na, b, nb, NULL, NULL);
        TEST_CHECK(mp_check_canary(dst, k));
        TEST_CHECK(lmmp_cmp_(dst, prod + nb, k) == 0);

        free(a);
        free(b);
        free(prod);
        free(dst);
    }
}

TEST_CASE("lmmpn/mul_partial", submul_bounded_wrap) {
    mp_limb_t seed = 0x55AA33CC11224488ULL;
    mp_size_t dn_list[] = {
        4, MUL_MERSENNE_DC_THRESHOLD - 1, MUL_MERSENNE_DC_THRESHOLD,
        MUL_MERSENNE_CACHE_INF_THRESHOLD, 1024, 1501, 3001, 8193
    };
    mp_limb_t t_vals[] = {0, 1, 2, 5, 6};
    for (size_t i = 0; i < sizeof(dn_list) / sizeof(dn_list[0]); ++i) {
        mp_size_t dn = dn_list[i];
        mp_size_t qn = dn;
        mp_ptr dp = malloc((size_t)(dn + 2) * sizeof(mp_limb_t));
        mp_ptr qp = malloc((size_t)(qn + 2) * sizeof(mp_limb_t));
        mp_ptr prod = malloc((size_t)(dn + qn + 2) * sizeof(mp_limb_t));
        mp_ptr ap = malloc((size_t)(dn + qn + 2) * sizeof(mp_limb_t));
        mp_ptr rem = malloc((size_t)(dn + 2) * sizeof(mp_limb_t));
        TEST_CHECK(dp && qp && prod && ap && rem);

        mp_fill_rand(dp, dn, &seed);
        dp[dn - 1] |= LIMB_B_2;
        mp_fill_rand(qp, qn, &seed);
        lmmp_mul_(prod, dp, dn, qp, qn);

        lmmp_mul_plan_t plan = NULL;
        for (size_t ti = 0; ti < sizeof(t_vals) / sizeof(t_vals[0]); ++ti) {
            mp_limb_t t = t_vals[ti];
            mp_fill_rand(rem, dn, &seed);
            if (t == 0 && ti == 0)
                mp_fill_all(rem, dn, 0); /* R == 0 零类边界 */
            lmmp_copy(ap, prod, dn + qn);
            mp_limb_t cy = lmmp_add_n_(ap, ap, rem, dn);
            mp_limb_t hi = t + cy;
            if (hi)
                (void)lmmp_add_1_(ap + dn, ap + dn, qn, hi);

            mp_limb_t r = lmmp_submul_bounded_(ap, dp, dn, qp, qn, ti ? 1 : MP_SIZE_MAX, &plan);
            TEST_CHECK(r == t);
            TEST_CHECK(lmmp_cmp_(ap, rem, dn) == 0);
        }
        lmmp_mul_plan_free_(plan);

        free(dp);
        free(qp);
        free(prod);
        free(ap);
        free(rem);
    }
}

TEST_CASE("lmmpn/mul_partial", signed_res_and_sqrt_regression) {
    mp_limb_t seed = 0x0F1E2D3C4B5A6978ULL;
    mp_size_t na_list[] = {16, MULMID_MODM_THRESHOLD - 1, MULMID_MODM_THRESHOLD, 513};
    for (size_t i = 0; i < sizeof(na_list) / sizeof(na_list[0]); ++i) {
        mp_size_t na = na_list[i];
        mp_size_t nb = (na >> 1) + 1;
        mp_size_t nres = na + 1;
        mp_size_t exp_l = na + nb;
        mp_ptr a = malloc((size_t)(na + 2) * sizeof(mp_limb_t));
        mp_ptr b = malloc((size_t)(nb + 2) * sizeof(mp_limb_t));
        mp_ptr prod = malloc((size_t)(na + nb + 2) * sizeof(mp_limb_t));
        mp_ptr dst = malloc((size_t)(nres + 2) * sizeof(mp_limb_t));
        mp_ptr ref = malloc((size_t)(nres + 2) * sizeof(mp_limb_t));
        TEST_CHECK(a && b && prod && dst && ref);

        /* 构造接近 B^(na+nb) 的乘积：a*b = B^exp_l + delta */
        mp_fill_rand(a, na, &seed);
        a[na - 1] |= LIMB_B_2;
        lmmp_invappr_(b, a + na - nb, nb); /* 近似 B^(2*nb)/a_top */
        /* 仅用 top1=1 的情形做对拍 */
        mp_mul_any(prod, a, na, b, nb);
        (void)lmmp_add_n_(prod + nb, prod + nb, a, na + 1 - nb);
        /* 修正到窄带附近：验证与参考低 nres limb 完全一致（负则取 1 的补码） */
        if (prod[nres - 1] <= 3 || prod[nres - 1] >= LIMB_MAX - 3) {
            int ref_neg = prod[nres - 1] >= LIMB_B_2;
            lmmp_copy(ref, prod, nres);
            if (ref_neg)
                (void)lmmp_sub_1_(ref, ref, nres, 1);
            mp_set_canary(dst, nres);
            int neg = lmmp_mul_signed_res_(dst, a, na, b, nb, nres, exp_l, 1);
            TEST_CHECK(mp_check_canary(dst, nres));
            TEST_CHECK(neg == ref_neg);
            TEST_CHECK(lmmp_cmp_(dst, ref, nres) == 0);
        }

        free(a);
        free(b);
        free(prod);
        free(dst);
        free(ref);
    }

    /* sqrmul 回归：覆盖 invsqrt_newton_ 中 nsqr > mn 的路径 */
    mp_size_t nr = 300;
    mp_size_t naz = 180;
    mp_size_t nres = naz + nr + 1;
    mp_size_t exp_l = naz + 2 * nr;
    mp_ptr a = malloc((size_t)(naz + 2) * sizeof(mp_limb_t));
    mp_ptr isr = malloc((size_t)(nr + 4) * sizeof(mp_limb_t));
    mp_ptr dp = malloc((size_t)(nres + 2) * sizeof(mp_limb_t));
    mp_ptr sq = malloc((size_t)(2 * nr + 4) * sizeof(mp_limb_t));
    mp_ptr prod = malloc((size_t)(2 * nr + 2 + naz + 2) * sizeof(mp_limb_t));
    TEST_CHECK(a && isr && dp && sq && prod);
    mp_fill_rand(a, naz, &seed);
    a[naz - 1] |= LIMB_B_4;
    lmmp_invsqrt_newton_(isr, nr, a, naz);
    lmmp_sqr_(sq, isr, nr + 1);
    mp_mul_any(prod, sq, 2 * nr + 2, a, naz);
    int ref_neg = prod[nres - 1] >= LIMB_B_2;
    if (ref_neg)
        (void)lmmp_sub_1_(prod, prod, nres, 1);
    mp_set_canary(dp, nres);
    int neg = lmmp_sqrmul_signed_res_(dp, isr, nr + 1, a, naz, nres, exp_l);
    TEST_CHECK(mp_check_canary(dp, nres));
    TEST_CHECK(neg == ref_neg);
    TEST_CHECK(lmmp_cmp_(dp, prod, nres) == 0);

    free(a);
    free(isr);
    free(dp);
    free(sq);
    free(prod);
}

TEST_CASE("lmmpn/mul_partial", sqr_hi_known_lo) {
    mp_limb_t seed = 0x91b1cda2c1345a7dULL;
    const mp_size_t dc = SQR_MERSENNE_DC_THRESHOLD, ssa = SQR_MERSENNE_SSA_THRESHOLD;
    const mp_size_t edges[] = {dc > 1 ? dc - 1 : 1, dc, dc + 1, ssa > 1 ? ssa - 1 : 1,
                               ssa, ssa + 1, 1023, 1024, 1025, 2049, 4097, 8192};
    bool aligned = false, padded = false, borrow = false;
    for (mp_size_t i = 0; i < 512 + sizeof(edges) / sizeof(edges[0]); ++i) {
        mp_size_t n = i < 512 ? i + 1 : edges[i - 512];
        mp_size_t s = lmmp_mersenne_size_(n, 1);
        mp_ptr a = malloc((6 * n + 4) * sizeof(mp_limb_t));
        TEST_CHECK(a != NULL);
        mp_ptr ref = a + n, dst = ref + 2 * n, tp = dst + n + 2;
        for (int j = 0; j < 8; ++j) {
            if (j < 3) {
                mp_fill_all(a, n, j == 1 ? LIMB_MAX : 0);
                if (j == 2)
                    a[0] = LIMB_MAX;
            } else {
                mp_fill_rand(a, n, &seed);
            }
            lmmp_sqr_(ref, a, n);
            if (n >= SQR_MERSENNE_DC_THRESHOLD && (s & 1) == 0 && s >= SQR_MERSENNE_DC_THRESHOLD && s < 2 * n) {
                aligned |= s == n;
                padded |= s > n;
                if (!borrow && s == n) {
                    lmmp_sqr_mersenne_(tp, s, a, n);
                    borrow = lmmp_cmp_(tp, ref, n) < 0;
                }
            }
            mp_set_canary(dst, n);
            mp_set_canary(tp, 2 * n);
            lmmp_sqr_hi_known_lo_(dst, a, n, ref, tp);
            TEST_CHECK_EQ(lmmp_cmp_(dst, ref + n, n), 0);
            TEST_CHECK(mp_check_canary(dst, n) && mp_check_canary(tp, 2 * n));
        }
        free(a);
    }
    TEST_CHECK(aligned && padded && borrow);
}

TEST_CASE("lmmpn/mul_partial", mullo_plan_shortened) {
    mp_limb_t seed = 0x3c6ef372fe94f82bULL;
    mp_size_t std_n = MULLO_DC_THRESHOLD;
    for (mp_size_t c = MULLO_DC_THRESHOLD; c < MULLO_DC_THRESHOLD + 16384; ++c) {
        lmmp_ssa_spec_t sm, sf;
        lmmp_ssa_choose_dual_(&sm, &sf, c, c, MP_SIZE_MAX, 1, 0);
        if (sm.rn >= c) {
            std_n = c;
            break;
        }
    }
    const mp_size_t sizes[] = {
        MULLO_DC_THRESHOLD - 1, MULLO_DC_THRESHOLD, std_n,
        8192, 8193, 16384, 16385, 25000
#ifdef NDEBUG
        , 69536
#endif
    };
    bool saw_short = false, saw_std = false;
    for (size_t si = 0; si < sizeof(sizes) / sizeof(sizes[0]); ++si) {
        mp_size_t n = sizes[si];
        lmmp_ssa_spec_t sm, sf;
        lmmp_ssa_choose_dual_(&sm, &sf, n, n, MP_SIZE_MAX, 1, 0);
        mp_size_t hn = sm.rn;
        if (hn < n)
            saw_short = true;
        else
            saw_std = true;
        mp_ptr a = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        mp_ptr b = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        mp_ptr b_copy = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        mp_ptr ref = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        mp_ptr dst = malloc((size_t)(n + 2) * sizeof(mp_limb_t));
        TEST_CHECK(a && b && b_copy && ref && dst);

        /* 随机输入：创建后立即覆写 b，确保 comp_lo 独立拷贝生效且可多次复用。 */
        mp_fill_rand(b, n, &seed);
        lmmp_copy(b_copy, b, n);
        lmmp_mul_plan_t plan = lmmp_mullo_plan_create_(b, n, MP_SIZE_MAX);
        mp_fill_all(b, n, (mp_limb_t)0x5555555555555555ULL);
        for (int iter = 0; iter < 2; ++iter) {
            mp_fill_rand(a, n, &seed);
            lmmp_mullo_ssa_(ref, a, b_copy, n);
            mp_set_canary(dst, n);
            lmmp_mullo_plan_exec_(dst, a, plan);
            TEST_CHECK(mp_check_canary(dst, n));
            TEST_CHECK_EQ(lmmp_cmp_(dst, ref, n), 0);
        }
        lmmp_mul_plan_free_(plan);

        /* 边界输入：覆盖 ssa_low_crt_ 中 x == lo 且 e = 0 / e = 1 的借位分支。 */
        if (n <= 25000) {
            for (int pat = 0; pat < 3; ++pat) {
                mp_fill_all(a, n, pat == 0 ? 0 : LIMB_MAX);
                mp_fill_all(b, n, pat == 1 ? LIMB_MAX : 0);
                if (pat != 1)
                    b[0] = 1;
                if (pat == 0)
                    a[0] = 1;
                lmmp_copy(b_copy, b, n);
                lmmp_mullo_ssa_(ref, a, b_copy, n);
                plan = lmmp_mullo_plan_create_(b, n, MP_SIZE_MAX);
                mp_fill_all(b, n, (mp_limb_t)0xAAAAAAAAAAAAAAAAULL);
                mp_set_canary(dst, n);
                lmmp_mullo_plan_exec_(dst, a, plan);
                TEST_CHECK(mp_check_canary(dst, n));
                TEST_CHECK_EQ(lmmp_cmp_(dst, ref, n), 0);
                lmmp_mul_plan_free_(plan);
            }
        }
        free(a);
        free(b);
        free(b_copy);
        free(ref);
        free(dst);
    }
    TEST_CHECK(saw_short && saw_std);
}

void test_mul_partial(void) {
    TEST_RUN("lmmpn/mul_partial", sqr_hi_known_lo);
    TEST_RUN("lmmpn/mul_partial", mullo_plan_shortened);
    TEST_RUN("lmmpn/mul_partial", should_cache_model);
    TEST_RUN("lmmpn/mul_partial", mul_n_and_mullo_plan);
    TEST_RUN("lmmpn/mul_partial", mul_hi_known_lo_modes);
    TEST_RUN("lmmpn/mul_partial", mul_mid_known_lo_cases);
    TEST_RUN("lmmpn/mul_partial", submul_bounded_wrap);
    TEST_RUN("lmmpn/mul_partial", signed_res_and_sqrt_regression);
}
