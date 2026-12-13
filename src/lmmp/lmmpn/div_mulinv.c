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

#include "impl/inlines.h"
#include "mparam.h"
#include "impl/mul_cache.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"


void lmmp_inv_prediv_(mp_ptr dst, mp_srcptr numa, mp_size_t na, mp_size_t ni) {
    lmmp_param_assert(na >= ni);
    lmmp_param_assert(ni > 0);
    lmmp_param_assert(dst != NULL && numa != NULL);
    lmmp_param_assert(numa[na - 1] >= LIMB_B_2);
    TEMP_DECL;
    mp_limb_t cy;
    mp_ptr restrict tp = TALLOC_TYPE(ni + 1, mp_limb_t);

    /* 取 [numa,na] 最高 ni+1 个 limb 并向上加 1，使所得近似倒数严格不超过精确倒数 */
    if (na == ni) {
        lmmp_copy(tp + 1, numa, ni);
        tp[0] = 1;
        cy = 0;
    } else {
        cy = lmmp_add_1_(tp, numa + na - (ni + 1), ni + 1, 1);
    }
    if (cy) {
        /* 最高 ni+1 个 limb 全为 B-1，加 1 溢出为 B^(ni+1)，对应近似倒数整数部分为 B^ni */
        lmmp_zero(dst, ni);
    } else {
        mp_ptr restrict invappr = TALLOC_TYPE(ni + 1, mp_limb_t);
        lmmp_invappr_(invappr, tp, ni + 1);
        lmmp_copy(dst, invappr + 1, ni);
    }
    TEMP_FREE;
}

mp_limb_t lmmp_div_mulinv_(
    mp_ptr    restrict    dstq,
    mp_ptr    restrict    numa,
    mp_size_t               na,
    mp_srcptr restrict    numb,
    mp_size_t               nb,
    mp_srcptr restrict invappr,
    mp_size_t               ni
) {
    lmmp_param_assert(na >= nb && nb >= ni);
    lmmp_param_assert(ni > 0);
    lmmp_param_assert(dstq != NULL && numa != NULL);
    lmmp_param_assert(invappr != NULL && numb != NULL);
    lmmp_param_assert(numb[nb - 1] >= LIMB_B_2);
    mp_size_t nq = na - nb, ntp = LMMP_MIN(ni, nq) + nb;
    mp_limb_t qh;
    TEMP_DECL;
    mp_ptr restrict tp = TALLOC_TYPE(ntp, mp_limb_t);

    numa += nq;
    dstq += nq;

    qh = lmmp_cmp_(numa, numb, nb) >= 0;
    if (qh) {
        lmmp_sub_n_(numa, numa, numb, nb);
    }

    fft_gr_cache mersenne_ctx;
    int mersenne_flag = 0;
    fft_cache fft_ctx;
    int fft_flag = 0;
    /* 至少存在两块完整 ni 块时才值得初始化变换缓存，单块或一满块加一尾块均不缓存 */
    int can_cache = (nq >> 1) >= ni;

    while (nq) {
        if (nq < ni) {
            invappr += ni - nq;
            ni = nq;
            can_cache = 0;
        }
        numa -= ni;
        dstq -= ni;
        nq -= ni;

        mp_size_t mn, wn;
        mp_limb_t cy, r;

        /* 估商：[dstq,ni] = floor([numa+nb,ni] * (B^ni + [invappr,ni]) / B^ni) */
        if (!can_cache || ni < DIV_MULINV_MUL_CACHE_THRESHOLD) {
            lmmp_mul_n_(tp, numa + nb, invappr, ni);
        } else {
            if (fft_flag == 0) {
                mp_size_t hn = lmmp_fft_next_size_(ni);
                lmmp_mul_fft_cache_init_(tp, hn, numa + nb, ni, invappr, ni, &fft_ctx);
                fft_flag = 1;
            } else {
                lmmp_mul_fft_cache_(tp, numa + nb, &fft_ctx);
            }
        }
        cy = lmmp_add_n_(dstq, tp + ni, numa + nb, ni);
        lmmp_debug_assert(cy == 0);

        /*
        计算块余数 R = A - q*D，其中 A = [numa,nb+ni] < D*B^ni、D = [numb,nb]、q = [dstq,ni]。
        由 inv_prediv 误差界知 0 <= R < 6.2*B^nb < B^(nb+1)。
        档位先行：缓存档取 fft 可行尺寸（仅 fft 支持缓存），分发档取梅森细粒度尺寸。
        */
        mn = nb >= DIV_MULINV_MODM_CACHE_THRESHOLD ? lmmp_fft_next_size_(nb)
                                                   : lmmp_mersenne_next_size_(nb);
        if (nb < DIV_MULINV_MODM_THRESHOLD || mn >= nb + ni || ni < MUL_TOOM22_THRESHOLD) {
            lmmp_mul_(tp, numb, nb, dstq, ni);  // [tp,nb+ni] = D*q，高 ni limb 与 A 高段相消
            r = numa[nb] - tp[nb];
            cy = lmmp_sub_n_(numa, numa, tp, nb);
        } else {
            // 0 < wn <= ni <= nb <= mn < nb + ni；将 A 拆为 A_h*B^mn + A_l
            wn = nb + ni - mn;
            mp_limb_t r0 = (mn == nb) ? (numa[0] - dstq[0] * numb[0]) : 0;

            // tp = q*D mod (B^mn - 1)（中档与无法复用的尾块走分发入口，循环体复用仅 fft 缓存）
            if (!can_cache || nb < DIV_MULINV_MODM_CACHE_THRESHOLD) {
                lmmp_mul_mersenne_(tp, mn, dstq, ni, numb, nb);
            } else if (mersenne_flag == 0) {
                lmmp_mul_mersenne_cache_init_(tp, mn, dstq, ni, numb, nb, &mersenne_ctx);
                mersenne_flag = 1;
            } else {
                lmmp_mul_mersenne_cache_(tp, dstq, &mersenne_ctx);
            }

            // tp = (q*D - A_h) mod (B^mn - 1) ≡ A_l - R (mod B^mn - 1)，半归一化表示（零记为 B^mn - 1）
            cy = lmmp_sub_nc_(tp, tp, numa + mn, wn, 1);
            if (cy && mn > wn)
                cy = lmmp_sub_1_(tp + wn, tp + wn, mn - wn, 1);
            if (!cy)
                lmmp_inc(tp);

            if (mn == nb) {
                /*
                环长 mn == nb 时，令 z = [numa,nb] - cy ∈ [0, B^nb - 1]，满足 z ≡ R (mod B^nb - 1)。
                由 0 <= R < 6.2*B^nb 得 R = z + t*(B^nb - 1)，其中 t ∈ {-1, 0, ..., 6}：
                  - t == -1（即无符号 LIMB_MAX）仅当 R = 0 且 z = B^nb - 1（cy = 0）；
                  - 否则 0 <= t <= 6，R = (z - t) + t*B^nb。
                取模 B 得 t ≡ numa[0] - cy - r0 (mod B)，因 B = 2^64 > 7 可唯一还原 t。
                */
                cy = lmmp_sub_n_(numa, numa, tp, nb);
                mp_limb_t t = numa[0] - cy - r0;
                if (t == LIMB_MAX) {
                    lmmp_zero(numa, nb);
                    r = 0;
                } else {
                    mp_limb_t corr = cy + t;
                    mp_limb_t bw = corr ? lmmp_sub_1_(numa, numa, nb, corr) : 0;
                    r = t - bw;
                }
                cy = 0;
            } else {
                /*
                环长 mn > nb 时，因 0 <= R < 6.2*B^nb << B^mn - B^nb，
                当且仅当 A_l < R（或 A_l = R 且 tp = B^mn - 1）时 [numa+nb,mn-nb] < [tp+nb,mn-nb]；
                此时加 1 使 tp = A_l - R + B^mn（tp[mn] 置 0 防连续进位越界）。
                */
                if (lmmp_cmp_(numa + nb, tp + nb, mn - nb) < 0) {
                    tp[mn] = 0;
                    lmmp_inc(tp);
                }
                r = numa[nb] - tp[nb];
                cy = lmmp_sub_n_(numa, numa, tp, nb);
            }
        }

        // 修正低估商：至多执行数次
        while ((r -= cy) || lmmp_cmp_(numa, numb, nb) >= 0) {
            lmmp_inc(dstq);
            cy = lmmp_sub_n_(numa, numa, numb, nb);
        }
    }

    if (mersenne_flag == 1)
        lmmp_fft_gr_cache_free_(&mersenne_ctx);
    if (fft_flag == 1)
        lmmp_fft_cache_free_(&fft_ctx);
    TEMP_FREE;
    return qh;
}
