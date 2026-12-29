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


void lmmp_sqr_fermat_recurse_(mp_ptr* pc1, mp_size_t K0, mp_size_t rn, mp_ptr scratch) {
    if (rn < MUL_FFT_MODF_THRESHOLD) {
        mp_ptr temp_mul = scratch;
        for (mp_size_t i = 0; i < K0; ++i) {
            lmmp_sqr_(temp_mul, pc1[i], rn + 1);
            mp_limb_t maxc = lmmp_sub_n_(pc1[i], temp_mul, temp_mul + rn, rn) + temp_mul[rn * 2];
            pc1[i][rn] = 0;
            lmmp_inc_1(pc1[i], maxc);
        }
    } else {
        lmmp_fft_spec_t level;
        lmmp_fft_level_(&level, rn, 1);
        mp_size_t k = level.k, K = (mp_size_t)1 << k;
        mp_size_t M = level.M, n_bits = level.n_bits, lenw = level.lenw;
        mp_size_t nlen = lenw + 1;
        /* 一个交换槽，随后为 K 个指针和 K 个系数，各点平方共用下一层工作区。 */
        mp_size_t level_limbs = ((nlen + 1) << k) + nlen;

        lmmp_fft_ctx_t ctx = {scratch, lenw};
        mp_ptr* pfca = (mp_ptr*)(scratch + nlen);
        for (mp_size_t i = 0; i < K; ++i)
            pfca[i] = (mp_ptr)(pfca + K) + i * nlen;
        mp_ptr next_scratch = scratch + level_limbs;

        for (mp_size_t j = 0; j < K0; ++j) {
            mp_ptr numa = pc1[j];

            for (mp_size_t i = 0; i < K; ++i) {
                lmmp_fft_extract_coef_(pfca[i], numa, M * i, M + (i == K - 1), lenw);
                if (i > 0)
                    lmmp_fft_shl_coef_(&ctx, pfca + i, i * n_bits >> k);
            }
            lmmp_fft_(&ctx, pfca, k, n_bits >> (k - 1));

            lmmp_sqr_fermat_recurse_(pfca, K, lenw, next_scratch);

            lmmp_ifft_(&ctx, pfca, k, n_bits >> (k - 1));

            lmmp_mul_fermat_recombine_(&ctx, numa, pfca, K, k, n_bits, M, rn);
        }
    }
}

void lmmp_sqr_fermat_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na) {
    lmmp_fft_spec_t s;
    lmmp_fft_default_(&s, rn, 1, 1);
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(lmmp_fft_pair_limbs_(&s, 1), mp_limb_t);
    lmmp_fft_pair_mul_(dst, numa, na, numa, na, &s, work, 1, 1);
    TEMP_FREE;
}

void lmmp_sqr_mersenne_fft_(mp_ptr dst, mp_size_t rn, mp_srcptr numa, mp_size_t na) {
    lmmp_fft_spec_t s;
    if (!lmmp_fft_choose_mersenne_(&s, rn, 1, 1))
        lmmp_fft_default_(&s, rn, 0, 1);
    TEMP_DECL;
    mp_ptr work = TALLOC_TYPE(lmmp_fft_pair_limbs_(&s, 1), mp_limb_t);
    lmmp_fft_pair_mul_(dst, numa, na, numa, na, &s, work, 0, 1);
    TEMP_FREE;
}
