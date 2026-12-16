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

#include "impl/longlong.h"
#include "impl/mod_1.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"

static inline void mod_1_cps_fill(mp_ptr cps, mp_limb_t x, int n_pows) {
    lmmp_param_assert(x > 0);
    int k = 0;
    mp_limb_t d;
    clz_shl_u64(d, x, k);
    mp_limb_t bi = lmmp_inv_1_(d);
    cps[0] = bi;
    cps[1] = (mp_limb_t)k;
    mp_limb_t cur = _bpow_step_((mp_limb_t)1 << k, d, bi);
    cps[2] = cur >> k;
    for (int i = 1; i < n_pows; ++i) {
        cur = _bpow_step_(cur, d, bi);
        cps[2 + i] = cur >> k;
    }
}

void lmmp_mod_1_1p_cps_(mp_ptr cps, mp_limb_t x) {
    mod_1_cps_fill(cps, x, 2);
}

void lmmp_mod_1s_2p_cps_(mp_ptr cps, mp_limb_t x) {
    lmmp_param_assert(x <= LIMB_MAX / 2);
    mod_1_cps_fill(cps, x, 3);
}

void lmmp_mod_1s_4p_cps_(mp_ptr cps, mp_limb_t x) {
    lmmp_param_assert(x <= LIMB_MAX / 4);
    mod_1_cps_fill(cps, x, 5);
}

void lmmp_mod_1_4p_cps_(mp_ptr cps, mp_limb_t x) {
    mod_1_cps_fill(cps, x, 6);
}

void lmmp_mod_1s_8p_cps_(mp_ptr cps, mp_limb_t x) {
    lmmp_param_assert(x <= LIMB_MAX / 8);
    mod_1_cps_fill(cps, x, 9);
}

mp_limb_t lmmp_mod_1s_8p_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps) {
    lmmp_param_assert(na >= 1);
    lmmp_param_assert(numa != NULL);
    lmmp_param_assert(x > 0 && x <= LIMB_MAX / 8);
    lmmp_param_assert(cps != NULL);

    const int k = (int)cps[1];
    const mp_limb_t d = x << k;
    mp_limb_t q, rem;
    if (na == 1) {
        mp_limb_t rl = numa[0];
        _udiv_qrnnd_preinv(q, rem, rl >> (LIMB_BITS - k), rl << k, d, cps[0]);
        (void)q;
        return rem >> k;
    }

    const mp_limb_t B1 = cps[2], B2 = cps[3], B3 = cps[4], B4 = cps[5];
    const mp_limb_t B5 = cps[6], B6 = cps[7], B7 = cps[8], B8 = cps[9], B9 = cps[10];
    mp_limb_t rh = 0, rl = 0;
    mp_size_t i = na;
    mp_size_t r = i & 7;

    if (r == 0) {
        u128 p1 = (u128)numa[i - 7] * B1 + numa[i - 8];
        u128 p2 = (u128)numa[i - 6] * B2;
        u128 p3 = (u128)numa[i - 5] * B3;
        u128 p4 = (u128)numa[i - 4] * B4;
        u128 p5 = (u128)numa[i - 3] * B5;
        u128 p6 = (u128)numa[i - 2] * B6;
        u128 p7 = (u128)numa[i - 1] * B7;
        u128 slo = (u128)(mp_limb_t)p1 + (mp_limb_t)p2 + (mp_limb_t)p3 + (mp_limb_t)p4 +
                   (mp_limb_t)p5 + (mp_limb_t)p6 + (mp_limb_t)p7;
        u128 shi = (p1 >> 64) + (p2 >> 64) + (p3 >> 64) + (p4 >> 64) + (p5 >> 64) + (p6 >> 64) +
                   (p7 >> 64) + (slo >> 64);
        rl = (mp_limb_t)slo;
        rh = (mp_limb_t)shi;
        i -= 8;
    } else if (r == 1) {
        rl = numa[--i];
    } else if (r == 2) {
        rh = numa[i - 1];
        rl = numa[i - 2];
        i -= 2;
    } else {
        u128 slo = numa[i - r], shi = 0;
        for (mp_size_t j = 1; j < r; ++j) {
            u128 p = (u128)numa[i - r + j] * cps[1 + j];
            slo += (mp_limb_t)p;
            shi += (p >> 64);
        }
        shi += (slo >> 64);
        rl = (mp_limb_t)slo;
        rh = (mp_limb_t)shi;
        i -= r;
    }

    while (i >= 8) {
        i -= 8;
        u128 p1 = (u128)numa[i + 1] * B1 + numa[i];
        u128 p2 = (u128)numa[i + 2] * B2;
        u128 p3 = (u128)numa[i + 3] * B3;
        u128 p4 = (u128)numa[i + 4] * B4;
        u128 p5 = (u128)numa[i + 5] * B5;
        u128 p6 = (u128)numa[i + 6] * B6;
        u128 p7 = (u128)numa[i + 7] * B7;
        u128 p8 = (u128)rl * B8;
        u128 p9 = (u128)rh * B9;
        u128 slo = (u128)(mp_limb_t)p1 + (mp_limb_t)p2 + (mp_limb_t)p3 + (mp_limb_t)p4 +
                   (mp_limb_t)p5 + (mp_limb_t)p6 + (mp_limb_t)p7 + (mp_limb_t)p8 + (mp_limb_t)p9;
        u128 shi = (p1 >> 64) + (p2 >> 64) + (p3 >> 64) + (p4 >> 64) + (p5 >> 64) + (p6 >> 64) +
                   (p7 >> 64) + (p8 >> 64) + (p9 >> 64) + (slo >> 64);
        rl = (mp_limb_t)slo;
        rh = (mp_limb_t)shi;
    }

    u128 fin = (u128)rh * B1 + rl;
    rl = (mp_limb_t)fin;
    rh = (mp_limb_t)(fin >> 64);
    _udiv_qrnnd_preinv(q, rem, (rh << k) | (rl >> (LIMB_BITS - k)), rl << k, d, cps[0]);
    (void)q;
    return rem >> k;
}

#if 0
// 占位：x64/arm64 内核齐备后再接入，届时退役 arch/*/mod_1.S 和 generic/div.c 里的 lmmp_mod_1_
mp_limb_t lmmp_mod_1_pre_4p_blk_(mp_srcptr numa, mp_size_t na, mp_limb_t x, mp_srcptr cps) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(numa != NULL);
    lmmp_param_assert(x > 0);
    lmmp_param_assert(cps != NULL);

    if (na == 1) return numa[0] % x;
    if (na < MOD_1_PRE_4P_THRESHOLD) return lmmp_mod_preinv_1_(numa, na, x, cps[0], cps[1]);
    if (na >= MOD_1_PRE_CHUNK_THRESHOLD) {
        return lmmp_mod_8chunk_1_(numa, na, x, cps[7], cps[3], cps[2]);
    }
    if (x <= LIMB_MAX / 4) return lmmp_mod_1s_4p_(numa, na, x, cps);
    if (x <= LIMB_MAX / 2) return lmmp_mod_1s_2p_(numa, na, x, cps);
    return lmmp_mod_1_1p_(numa, na, x, cps);
}

mp_limb_t lmmp_mod_1_(mp_srcptr numa, mp_size_t na, mp_limb_t x) {
    lmmp_param_assert(na > 0);
    lmmp_param_assert(numa != NULL);
    lmmp_param_assert(x > 0);

    if (na == 1) return numa[0] % x;
    if ((x & (x - 1)) == 0) return numa[0] & (x - 1);

    if (x <= LIMB_MAX / 4) {
        if (na < MOD_1S_4P_THRESHOLD) {
            int k = 0;
            mp_limb_t d;
            clz_shl_u64(d, x, k);
            return lmmp_mod_preinv_1_(numa, na, x, lmmp_inv_1_(d), (mp_limb_t)k);
        }
        if (na >= MOD_1_SMALL_CHUNK_THRESHOLD) return lmmp_mod_1_chunk_(numa, na, x);
        mp_limb_t cps[LMMP_MOD_1S_4P_CPS_SIZE];
        lmmp_mod_1s_4p_cps_(cps, x);
        return lmmp_mod_1s_4p_(numa, na, x, cps);
    }

    if (na >= MOD_1_CHUNK_THRESHOLD) return lmmp_mod_1_chunk_(numa, na, x);

    if (x <= LIMB_MAX / 2) {
        if (na < MOD_1S_2P_THRESHOLD) {
            int k = 0;
            mp_limb_t d;
            clz_shl_u64(d, x, k);
            return lmmp_mod_preinv_1_(numa, na, x, lmmp_inv_1_(d), (mp_limb_t)k);
        }
        mp_limb_t cps[LMMP_MOD_1S_2P_CPS_SIZE];
        lmmp_mod_1s_2p_cps_(cps, x);
        return lmmp_mod_1s_2p_(numa, na, x, cps);
    }

    // x >= B / 2 (MSB == 1, k == 0)
    if (na >= MOD_1_4P_THRESHOLD) {
        mp_limb_t cps[LMMP_MOD_1_4P_CPS_SIZE];
        lmmp_mod_1_4p_cps_(cps, x);
        return lmmp_mod_1_4p_(numa, na, x, cps);
    }
    if (na >= MOD_1_1P_THRESHOLD) {
        mp_limb_t cps[LMMP_MOD_1_1P_CPS_SIZE];
        lmmp_mod_1_1p_cps_(cps, x);
        return lmmp_mod_1_1p_(numa, na, x, cps);
    }
    return lmmp_mod_preinv_1_(numa, na, x, lmmp_inv_1_(x), 0);
}
#endif
