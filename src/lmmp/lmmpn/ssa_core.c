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

#include "impl/mul_ssa.h"
#include "impl/lmmp_macro.h"
#include "mparam.h"

LMMP_STATIC_ASSERT(sizeof(mp_ptr) == sizeof(mp_limb_t), "pointer and limb size must match");

void lmmp_ssa_extract_coef_(mp_ptr dst, mp_srcptr numa, mp_size_t bitoffset, mp_size_t bits, mp_size_t lenw) {
    mp_size_t shr = bitoffset & (LIMB_BITS - 1);
    mp_size_t offset = bitoffset / LIMB_BITS;
    mp_size_t lena = (bitoffset + bits - 1) / LIMB_BITS - offset + 1;
    mp_size_t endp = (bits - 1) / LIMB_BITS;

    lmmp_shr_(dst, numa + offset, lena, shr);
    dst[endp] &= LIMB_MAX >> (-bits & (LIMB_BITS - 1));
    lmmp_zero(dst + endp + 1, lenw - endp);
}

void lmmp_ssa_shl_coef_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t shl) {
    mp_size_t lenw = ctx->lenw;
    mp_size_t w = shl / LIMB_BITS;
    shl &= LIMB_BITS - 1;
    mp_ptr src = *coef;
    mp_ptr dst = ctx->temp_coef;
    mp_limb_t cc, rd;

    if (w >= lenw) {
        w -= lenw;
        if (shl) {
            lmmp_shl_(dst, src + lenw - w, w + 1, shl);
            rd = dst[w];
            cc = lmmp_shlnot_(dst + w, src, lenw - w, shl);
        } else {
            if (w)
                lmmp_copy(dst, src + lenw - w, w);
            rd = src[lenw];
            lmmp_not_(dst + w, src, lenw - w);
            cc = 0;
        }
        dst[lenw] = 0;
        ++cc;
        lmmp_inc_1(dst, cc);

        if (++rd == 0)
            lmmp_inc(dst + w + 1);
        else
            lmmp_inc_1(dst + w, rd);
    } else {
        if (shl) {
            lmmp_shlnot_(dst, src + lenw - w, w + 1, shl);
            rd = ~dst[w];
            cc = lmmp_shl_(dst + w, src, lenw - w, shl);
        } else {
            if (w)
                lmmp_not_(dst, src + lenw - w, w);
            rd = src[lenw];
            lmmp_copy(dst + w, src, lenw - w);
            cc = 0;
        }
        dst[lenw] = 2;
        lmmp_inc_1(dst, 3);
        lmmp_dec_1(dst, cc);

        if (++rd == 0)
            lmmp_dec(dst + w + 1);
        else
            lmmp_dec_1(dst + w, rd);

        cc = dst[lenw];
        dst[lenw] = dst[0] < cc;
        lmmp_dec_1(dst, cc - dst[lenw]);
    }

    ctx->temp_coef = src;
    *coef = dst;
}

void lmmp_ssa_shr_coef_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t shr) {
    lmmp_ssa_shl_coef_(ctx, coef, 2 * ctx->lenw * LIMB_BITS - shr);
}

void lmmp_ssa_sqrt2_coef_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t shl) {
    /* 令 z = 2^(N/2)，则 z^2 = -1，故 [2^(N/4) * (1 - z)]^2 = 2。
       第二次移位交换指针后 x 仍留在交换槽中，直接在 y 上完成 x - y。 */
    mp_size_t lenw = ctx->lenw;
    mp_size_t n_bits = lenw * LIMB_BITS;
    lmmp_debug_assert(shl < 2 * n_bits);
    shl += n_bits / 4;
    if (shl >= 2 * n_bits)
        shl -= 2 * n_bits;
    if (shl)
        lmmp_ssa_shl_coef_(ctx, coef, shl);
    mp_ptr x = *coef;
    lmmp_ssa_shl_coef_(ctx, coef, n_bits / 2);
    mp_ptr y = *coef;
    /* 2^N == -1 (mod 2^N + 1)，低段借位也要加回；修正量范围 [-1, 2]。 */
    mp_slimb_t d = (mp_slimb_t)y[lenw] - (mp_slimb_t)x[lenw] + (mp_slimb_t)lmmp_sub_n_(y, x, y, lenw);
    y[lenw] = 0;
    if (d < 0) {
        if (!y[0] && lmmp_zero_q_(y, lenw))
            y[lenw] = 1;
        else
            lmmp_dec(y);
    } else if (d) {
        lmmp_inc_1(y, (mp_limb_t)d);
    }
}

void lmmp_ssa_bfy_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w) {
    mp_ptr numa = coef[0];
    mp_ptr numb = coef[wing];
    mp_ptr numc = ctx->temp_coef;
    mp_size_t shl = w & (LIMB_BITS - 1);
    w /= LIMB_BITS;
    mp_size_t lenw = ctx->lenw;

    mp_slimb_t acyo = 0, scyo = 0;
    mp_limb_t shlcyo = 0, chp = 0, chn = 0;
    mp_limb_t out[4]; /* 融合内核返回 {chp, chn, shlcyo, (acyo << 1) | scyo} */
    if (shl) {
        lmmp_ssa_bfy_fused_(numc, numa, numb, lenw, w, shl, out);
        chp = out[0];
        chn = out[1];
        shlcyo = out[2];
        acyo = (mp_slimb_t)(out[3] >> 1);
        scyo = (mp_slimb_t)(out[3] & 1);
    } else {
        for (mp_size_t off = 0; off < lenw - w; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(lenw - w - off, PART_SIZE);
            scyo = lmmp_sub_nc_(numc + w + off, numa + off, numb + off, cursize, scyo);
            acyo = lmmp_add_nc_(numa + off, numa + off, numb + off, cursize, acyo);
        }
        chn = (mp_limb_t)scyo;
        scyo = 0;
        for (mp_size_t off = lenw - w; off < lenw; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(lenw - off, PART_SIZE);
            scyo = lmmp_sub_nc_(numc + off - (lenw - w), numb + off, numa + off, cursize, scyo);
            acyo = lmmp_add_nc_(numa + off, numa + off, numb + off, cursize, acyo);
        }
    }

    numc[w] += shlcyo;
    scyo = -scyo + numb[lenw] - numa[lenw];
    acyo += numa[lenw] + numb[lenw];

    numa[lenw] = numa[0] < (mp_limb_t)acyo;
    lmmp_dec_1(numa, acyo - numa[lenw]);

    numc[lenw] = 1;
    ++chn;
    if (scyo > 0) {
        lmmp_inc_1(numc + w, (mp_limb_t)scyo << shl);
    } else if (scyo < 0) {
        if (scyo == -2 && shl == LIMB_BITS - 1)
            lmmp_dec(numc + w + 1);
        else
            lmmp_dec_1(numc + w, (mp_limb_t)(-scyo) << shl);
    }
    chp += numc[lenw];

    if (chn >= chp) {
        numc[lenw] = 0;
        lmmp_inc_1(numc, chn - chp);
    } else {
        chp -= chn;
        numc[lenw] = numc[0] < chp;
        lmmp_dec_1(numc, chp - numc[lenw]);
    }

    coef[wing] = numc;
    ctx->temp_coef = numb;
}

void lmmp_ssa_ibfy_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w) {
    mp_ptr numa = coef[0];
    mp_ptr numb = coef[wing];
    mp_ptr numc = ctx->temp_coef;
    mp_size_t shr = w & (LIMB_BITS - 1);
    w /= LIMB_BITS;
    mp_size_t lenw = ctx->lenw;

    mp_slimb_t bcyo = 0, acyo = 0, ah;
    mp_limb_t shrcyo = shr ? numb[0] << (LIMB_BITS - shr) : 0;
    if (shr) {
        mp_limb_t kc = lmmp_ssa_ibfy_fused_(numc, numa, numb, lenw, w, shr);
        acyo = (mp_slimb_t)(kc >> 1);
        bcyo = (mp_slimb_t)(kc & 1);
    } else {
        for (mp_size_t off = lenw - w; off < lenw; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(lenw - off, PART_SIZE);
            bcyo = lmmp_add_nc_(numc + off, numa + off, numb + off - (lenw - w), cursize, bcyo);
            acyo = lmmp_sub_nc_(numa + off, numa + off, numb + off - (lenw - w), cursize, acyo);
        }
        for (mp_size_t off = 0; off < lenw - w; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(lenw - w - off, PART_SIZE);
            bcyo = lmmp_sub_nc_(numc + off, numa + off, numb + w + off, cursize, bcyo);
            acyo = lmmp_add_nc_(numa + off, numa + off, numb + w + off, cursize, acyo);
        }
    }

    acyo += numb[lenw] >> shr;
    bcyo = -bcyo - (numb[lenw] >> shr);

    acyo -= numa[lenw - w - 1] < shrcyo;
    numa[lenw - w - 1] -= shrcyo;
    numc[lenw - w - 1] += shrcyo;
    bcyo += numc[lenw - w - 1] < shrcyo;

    ah = numa[lenw];

    numa[lenw] += 1;
    if (w == 0) {
        numa[lenw] += acyo;
    } else if (acyo < 0) {
        lmmp_dec(numa + lenw - w);
    } else {
        lmmp_inc_1(numa + lenw - w, acyo);
    }
    acyo = numa[lenw] - 1;
    if (acyo < 0) {
        numa[lenw] = 0;
        lmmp_inc(numa);
    } else {
        numa[lenw] = numa[0] < (mp_limb_t)acyo;
        lmmp_dec_1(numa, acyo - numa[lenw]);
    }

    numc[lenw] = ah + 2;
    if (w == 0) {
        numc[lenw] += bcyo;
    } else if (bcyo > 0) {
        lmmp_inc(numc + lenw - w);
    } else {
        lmmp_dec_1(numc + lenw - w, -bcyo);
    }
    bcyo = numc[lenw] - 2;
    if (bcyo <= 0) {
        numc[lenw] = 0;
        lmmp_inc_1(numc, -bcyo);
    } else {
        numc[lenw] = numc[0] < (mp_limb_t)bcyo;
        lmmp_dec_1(numc, bcyo - numc[lenw]);
    }

    coef[wing] = numc;
    ctx->temp_coef = numb;
}

static void ssa_b1(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t dis, mp_size_t k, mp_size_t w, mp_size_t w0) {
    if (k == 1) {
        lmmp_ssa_bfy_(ctx, coef, dis, w0);
    } else {
        k -= 2;
        mp_size_t Kq = dis << k;
        for (mp_size_t i = 0; i < Kq; i += dis) {
            lmmp_ssa_bfy_(ctx, coef + i, 2 * Kq, i * w + w0);
            lmmp_ssa_bfy_(ctx, coef + i + Kq, 2 * Kq, (i + Kq) * w + w0);
            lmmp_ssa_bfy_(ctx, coef + i, Kq, 2 * (i * w + w0));
            lmmp_ssa_bfy_(ctx, coef + i + Kq * 2, Kq, 2 * (i * w + w0));
        }
        if (k > 0) {
            ssa_b1(ctx, coef, dis, k, 4 * w, 4 * w0);
            ssa_b1(ctx, coef + Kq, dis, k, 4 * w, 4 * w0);
            ssa_b1(ctx, coef + Kq * 2, dis, k, 4 * w, 4 * w0);
            ssa_b1(ctx, coef + Kq * 3, dis, k, 4 * w, 4 * w0);
        }
    }
}

static void ssa_4(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    if (k == 1) {
        lmmp_ssa_bfy_(ctx, coef, 1, 0);
    } else {
        k -= 2;
        mp_size_t Kq = ((mp_size_t)1) << k;
        for (mp_size_t i = 0; i < Kq; ++i) {
            lmmp_ssa_bfy_(ctx, coef + i, Kq * 2, i * w);
            lmmp_ssa_bfy_(ctx, coef + i + Kq, Kq * 2, (i + Kq) * w);
            lmmp_ssa_bfy_(ctx, coef + i, Kq, 2 * i * w);
            lmmp_ssa_bfy_(ctx, coef + i + 2 * Kq, Kq, 2 * i * w);
        }
        if (k > 0) {
            ssa_4(ctx, coef, k, w * 4);
            ssa_4(ctx, coef + Kq, k, w * 4);
            ssa_4(ctx, coef + 2 * Kq, k, w * 4);
            ssa_4(ctx, coef + 3 * Kq, k, w * 4);
        }
    }
}

void lmmp_ssa_fwd_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    mp_size_t k1 = k >> 1;
    k -= k1;
    mp_size_t Kp = ((mp_size_t)1) << k;
    mp_size_t Kq = ((mp_size_t)1) << k1;

    for (mp_size_t i = 0; i < Kp; ++i)
        ssa_b1(ctx, coef + i, Kp, k1, w, i * w);
    for (mp_size_t i = 0; i < Kq; ++i)
        ssa_4(ctx, coef + Kp * i, k, w * Kq);
}

static void ssa_inv_b1(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t dis, mp_size_t k, mp_size_t w, mp_size_t w0) {
    if (k == 1) {
        lmmp_ssa_ibfy_(ctx, coef, dis, w0);
    } else {
        k -= 2;
        mp_size_t Kq = dis << k;
        if (k > 0) {
            ssa_inv_b1(ctx, coef, dis, k, 4 * w, 4 * w0);
            ssa_inv_b1(ctx, coef + Kq, dis, k, 4 * w, 4 * w0);
            ssa_inv_b1(ctx, coef + Kq * 2, dis, k, 4 * w, 4 * w0);
            ssa_inv_b1(ctx, coef + Kq * 3, dis, k, 4 * w, 4 * w0);
        }
        for (mp_size_t i = 0; i < Kq; i += dis) {
            lmmp_ssa_ibfy_(ctx, coef + i, Kq, 2 * (i * w + w0));
            lmmp_ssa_ibfy_(ctx, coef + i + Kq * 2, Kq, 2 * (i * w + w0));
            lmmp_ssa_ibfy_(ctx, coef + i, 2 * Kq, i * w + w0);
            lmmp_ssa_ibfy_(ctx, coef + i + Kq, 2 * Kq, (i + Kq) * w + w0);
        }
    }
}

static void ssa_inv_4(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    if (k == 1) {
        lmmp_ssa_ibfy_(ctx, coef, 1, 0);
    } else {
        k -= 2;
        mp_size_t Kq = ((mp_size_t)1) << k;
        if (k > 0) {
            ssa_inv_4(ctx, coef, k, w * 4);
            ssa_inv_4(ctx, coef + Kq, k, w * 4);
            ssa_inv_4(ctx, coef + 2 * Kq, k, w * 4);
            ssa_inv_4(ctx, coef + 3 * Kq, k, w * 4);
        }
        for (mp_size_t i = 0; i < Kq; ++i) {
            lmmp_ssa_ibfy_(ctx, coef + i, Kq, 2 * i * w);
            lmmp_ssa_ibfy_(ctx, coef + i + 2 * Kq, Kq, 2 * i * w);
            lmmp_ssa_ibfy_(ctx, coef + i, Kq * 2, i * w);
            lmmp_ssa_ibfy_(ctx, coef + i + Kq, Kq * 2, (i + Kq) * w);
        }
    }
}

void lmmp_ssa_inv_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    mp_size_t k1 = k >> 1;
    k -= k1;
    mp_size_t Kp = ((mp_size_t)1) << k;
    mp_size_t Kq = ((mp_size_t)1) << k1;

    for (mp_size_t i = 0; i < Kq; ++i)
        ssa_inv_4(ctx, coef + Kp * i, k, w * Kq);
    for (mp_size_t i = 0; i < Kp; ++i)
        ssa_inv_b1(ctx, coef + i, Kp, k1, w, i * w);
}

void lmmp_ssa_mersenne_half_(lmmp_ssa_ctx_t* ctx, mp_ptr* coef, mp_size_t k, int inverse) {
    /* w = 4*N/K 为奇数。最外层旋转指数为 i*w/2，两个子变换的步长均为整数 w。
       正变换在差支补乘 sqrt(2)，逆变换在合并前补乘 sqrt(2)/2。 */
    mp_size_t n_bits = ctx->lenw * LIMB_BITS;
    mp_size_t wing = (mp_size_t)1 << (k - 1);
    mp_size_t w = 2 * n_bits / wing;
    lmmp_debug_assert((w & 1) && !(2 * n_bits % wing));
    if (inverse) {
        lmmp_ssa_inv_(ctx, coef, k - 1, w);
        lmmp_ssa_inv_(ctx, coef + wing, k - 1, w);
    }
    for (mp_size_t i = 0; i < wing; ++i) {
        mp_size_t shift = i * w / 2;
        if (inverse) {
            if (i & 1)
                lmmp_ssa_sqrt2_coef_(ctx, coef + i + wing, 2 * n_bits - 1);
            lmmp_ssa_ibfy_(ctx, coef + i, wing, shift);
        } else {
            lmmp_ssa_bfy_(ctx, coef + i, wing, shift);
            if (i & 1)
                lmmp_ssa_sqrt2_coef_(ctx, coef + i + wing, 0);
        }
    }
    if (!inverse) {
        lmmp_ssa_fwd_(ctx, coef, k - 1, w);
        lmmp_ssa_fwd_(ctx, coef + wing, k - 1, w);
    }
}

void lmmp_ssa_fermat_recombine_(
    lmmp_ssa_ctx_t* ctx,
    mp_ptr          dst,
    mp_ptr*         pfca,
    mp_size_t       K,
    mp_size_t       k,
    mp_size_t       n_bits,
    mp_size_t       M,
    mp_size_t       rn
) {
    mp_size_t rhead = 0, nlen = ctx->lenw + 1;
    mp_slimb_t borrow = 0, maxc = 0;
    mp_size_t odd = (n_bits & (K - 1)) != 0;

    for (mp_size_t i = 0; i < K; ++i) {
        /* 逆扭转同时除以 K；1/sqrt(2) = sqrt(2)/2。 */
        mp_size_t shift = (i * n_bits >> k) + k;
        if (i & odd)
            lmmp_ssa_sqrt2_coef_(ctx, pfca + i, 2 * n_bits - 1 - shift);
        else
            lmmp_ssa_shr_coef_(ctx, pfca + i, shift);
        mp_ptr nums = pfca[i];

        if (nums[nlen - 1]) {
            lmmp_dec(nums);
            --nums[nlen - 1];
        }
        if (nums[nlen - 1] == 0 && nums[nlen - 2] >> (LIMB_BITS - 1)) {
            lmmp_dec(nums);
            --nums[nlen - 1];
        }

        if (borrow) {
            mp_size_t brshift = borrow - 1 + n_bits - M;
            mp_size_t bshl = brshift & (LIMB_BITS - 1);
            brshift /= LIMB_BITS;
            --nums[nlen - 1];
            lmmp_dec_1(nums + brshift, (mp_limb_t)1 << bshl);
            ++nums[nlen - 1];
        }
        borrow = -nums[nlen - 1];
        nums[nlen - 1] = 0;

        mp_size_t roffset = i * M;
        mp_size_t shl = roffset & (LIMB_BITS - 1);
        roffset /= LIMB_BITS;

        if (shl)
            lmmp_shl_(nums, nums, nlen, shl);

        if (i == 0) {
            rhead = LMMP_MIN(nlen, rn);
            lmmp_copy(dst, nums, rhead);
        } else if (roffset + nlen <= rn) {
            lmmp_add_(dst + roffset, nums, nlen, dst + roffset, rhead - roffset);
            rhead = roffset + nlen;
        } else {
            maxc += lmmp_add_(dst + roffset, nums, rn - roffset, dst + roffset, rhead - roffset);
            maxc -= lmmp_sub_(dst, dst, rn, nums + rn - roffset, nlen + roffset - rn);
            rhead = rn;
        }
    }

    if (borrow) {
        mp_size_t cyshift = borrow - 1 + n_bits - M;
        mp_size_t cshl = cyshift & (LIMB_BITS - 1);
        cyshift /= LIMB_BITS;
        maxc += lmmp_add_1_(dst + cyshift, dst + cyshift, rn - cyshift, (mp_limb_t)1 << cshl);
    }

    if (maxc > 0) {
        dst[rn] = dst[0] < (mp_limb_t)maxc;
        lmmp_dec_1(dst, maxc - dst[rn]);
    } else {
        dst[rn] = 0;
        lmmp_inc_1(dst, -maxc);
    }
}

void lmmp_ssa_mersenne_recombine_(
    lmmp_ssa_ctx_t* ctx,
    mp_ptr          dst,
    mp_ptr*         pfca,
    mp_size_t       K,
    mp_size_t       k,
    mp_size_t       M,
    mp_size_t       rn
) {
    mp_size_t rhead = 0, maxc = 0, nlen = ctx->lenw + 1;

    for (mp_size_t i = 0; i < K; ++i) {
        lmmp_ssa_shr_coef_(ctx, pfca + i, k);
        mp_ptr nums = pfca[i];

        if (nums[nlen - 1]) {
            lmmp_dec(nums);
            lmmp_debug_assert(nums[nlen - 1] == 1);
            nums[nlen - 1] = 0;
        }

        mp_size_t roffset = i * M;
        mp_size_t shl = roffset & (LIMB_BITS - 1);
        roffset /= LIMB_BITS;

        if (shl)
            lmmp_shl_(nums, nums, nlen, shl);

        if (i == 0) {
            rhead = LMMP_MIN(nlen, rn);
            lmmp_copy(dst, nums, rhead);
        } else if (roffset + nlen <= rn) {
            lmmp_add_(dst + roffset, nums, nlen, dst + roffset, rhead - roffset);
            rhead = roffset + nlen;
        } else {
            maxc += lmmp_add_(dst + roffset, nums, rn - roffset, dst + roffset, rhead - roffset);
            maxc += lmmp_add_(dst, dst, rn, nums + rn - roffset, nlen + roffset - rn);
            rhead = rn;
        }
    }

    if (!lmmp_add_1_(dst, dst, rn, 1 + maxc))
        lmmp_dec(dst);
}
