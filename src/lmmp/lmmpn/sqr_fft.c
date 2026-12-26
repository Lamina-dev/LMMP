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

#include "impl/fft_ssa.h"
#include "impl/inlines.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"


static void lmmp_sqr_fermat_recurse_(mp_ptr* pc1, mp_size_t K0, mp_size_t rn, mp_ptr scratch) {
    if (rn < MUL_FFT_MODF_THRESHOLD) {
        mp_ptr temp_mul = scratch;
        for (mp_size_t i = 0; i < K0; ++i) {
            lmmp_sqr_(temp_mul, pc1[i], rn + 1);
            mp_limb_t maxc = lmmp_sub_n_(pc1[i], temp_mul, temp_mul + rn, rn) + temp_mul[rn * 2];
            pc1[i][rn] = 0;
            lmmp_inc_1(pc1[i], maxc);
        }
    } else {
        mp_size_t N = rn * LIMB_BITS;
        mp_size_t k = lmmp_fft_best_k_(rn);
        mp_size_t K = ((mp_size_t)1) << k;
        lmmp_debug_assert(!(N & (K - 1)));
        mp_size_t M = N >> k;
        mp_size_t n = 2 * M + k + 2;

        n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
        n = (((n - 1) >> k) + 1) << k;

        mp_size_t lenw = n / LIMB_BITS;
        mp_size_t nlen = lenw + 1;
        mp_size_t level_limbs = (((nlen + 1) << k) + nlen);

        lmmp_fft_ctx_t ctx = {scratch, lenw};
        mp_ptr* pfca = (mp_ptr*)(scratch + nlen);
        for (mp_size_t i = 0; i < K; ++i) pfca[i] = (mp_ptr)(pfca + K) + i * nlen;
        mp_ptr next_scratch = scratch + level_limbs;

        for (mp_size_t j = 0; j < K0; ++j) {
            mp_ptr numa = pc1[j];

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_fft_extract_coef_(pfca[i], numa, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_fft_shl_coef_(&ctx, pfca + i, i * n >> k);
            }
            lmmp_fft_(&ctx, pfca, k, n >> (k - 1));

            lmmp_sqr_fermat_recurse_(pfca, K, lenw, next_scratch);

            lmmp_ifft_(&ctx, pfca, k, n >> (k - 1));

            lmmp_mul_fermat_recombine_(&ctx, numa, pfca, K, k, n, M, rn);
        }
    }
}

void lmmp_sqr_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na) {
    mp_size_t N = rn * LIMB_BITS;
    mp_size_t k = lmmp_fft_best_k_(rn);
    mp_size_t K = ((mp_size_t)1) << k;
    lmmp_debug_assert(!(N & (K - 1)));
    mp_size_t M = N >> k;
    mp_size_t n = 2 * M + k + 2;

    n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
    n = (((n - 1) >> k) + 1) << k;

    mp_size_t lenw = n / LIMB_BITS;
    mp_size_t nlen = lenw + 1;
    mp_size_t top_limbs = (((nlen + 1) << k) + nlen);
    mp_size_t rec_limbs = lmmp_fft_recurse_limbs_(lenw, 0);

    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(top_limbs + rec_limbs, mp_limb_t);
    lmmp_fft_ctx_t ctx = {work, lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);
    mp_size_t narest = na * LIMB_BITS;

    for (mp_size_t i = 0; i < K; ++i) {
        pfca[i] = (mp_ptr)(pfca + K) + i * nlen;
        if (narest > 0) {
            mp_size_t coeflen = M + (i == K - 1);
            coeflen = LMMP_MIN(narest, coeflen);
            narest -= coeflen;
            lmmp_fft_extract_coef_(pfca[i], numa, M * i, coeflen, lenw);
            if (i > 0)
                lmmp_fft_shl_coef_(&ctx, pfca + i, i * n >> k);
        } else {
            lmmp_zero(pfca[i], nlen);
        }
    }
    lmmp_fft_(&ctx, pfca, k, n >> (k - 1));

    lmmp_sqr_fermat_recurse_(pfca, K, lenw, work + top_limbs);

    lmmp_ifft_(&ctx, pfca, k, n >> (k - 1));
    lmmp_mul_fermat_recombine_(&ctx, dst, pfca, K, k, n, M, rn);

    if (dst[rn] && !lmmp_zero_q_(dst, rn)) {
        dst[rn] = 0;
        lmmp_dec(dst);
    }
    TEMP_FREE;
}

void lmmp_sqr_mersenne_fft_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na) {
    mp_size_t N = rn * LIMB_BITS;
    mp_size_t k = lmmp_fft_best_k_(rn);
    mp_size_t K = ((mp_size_t)1) << k;
    lmmp_debug_assert(!(N & (K - 1)));
    mp_size_t M = N >> k;
    mp_size_t n = 2 * M + k;

    n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
    n = (((n - 1) >> (k - 1)) + 1) << (k - 1);

    mp_size_t lenw = n / LIMB_BITS;
    mp_size_t nlen = lenw + 1;
    mp_size_t top_limbs = (((nlen + 1) << k) + nlen);
    mp_size_t rec_limbs = lmmp_fft_recurse_limbs_(lenw, 0);

    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(top_limbs + rec_limbs, mp_limb_t);
    lmmp_fft_ctx_t ctx = {work, lenw};
    mp_ptr* pfca = (mp_ptr*)(work + nlen);
    mp_size_t narest = na * LIMB_BITS;

    for (mp_size_t i = 0; i < K; ++i) {
        pfca[i] = (mp_ptr)(pfca + K) + i * nlen;
        if (narest > 0) {
            mp_size_t coeflen = LMMP_MIN(narest, M);
            narest -= coeflen;
            lmmp_fft_extract_coef_(pfca[i], numa, M * i, coeflen, lenw);
        } else {
            lmmp_zero(pfca[i], nlen);
        }
    }
    lmmp_fft_(&ctx, pfca, k, n >> (k - 1));

    lmmp_sqr_fermat_recurse_(pfca, K, lenw, work + top_limbs);

    lmmp_ifft_(&ctx, pfca, k, n >> (k - 1));
    lmmp_mul_mersenne_recombine_(&ctx, dst, pfca, K, k, M, rn);
    TEMP_FREE;
}

void lmmp_sqr_fft_(mp_ptr dst, mp_srcptr numa, mp_size_t na) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(dst != NULL && numa != NULL);
    mp_size_t hn = lmmp_fft_next_size_(na);
    lmmp_debug_assert(na <= hn);
    TEMP_DECL;
    mp_ptr tp = TALLOC_TYPE(hn + 1, mp_limb_t);

    lmmp_sqr_mersenne_fft_(dst, hn, numa, na);
    lmmp_sqr_fermat_(tp, hn, numa, na);

    mp_limb_t cy = lmmp_shr1add_nc_(dst, dst, tp, hn, tp[hn]);
    cy <<= LIMB_BITS - 1;
    dst[hn - 1] += cy;
    if (dst[hn - 1] < cy)
        lmmp_inc(dst);

    if (na == hn) {
        cy = tp[hn] + lmmp_sub_n_(dst + hn, dst, tp, hn);
        lmmp_dec_1(dst, cy);
    } else {
        cy = lmmp_sub_n_(dst + hn, dst, tp, 2 * na - hn);
        cy = tp[hn] + lmmp_sub_nc_(tp + 2 * na - hn, dst + 2 * na - hn, tp + 2 * na - hn, 2 * hn - (2 * na), cy);
        cy = lmmp_sub_1_(dst, dst, 2 * na, cy);
    }
    TEMP_FREE;
}
