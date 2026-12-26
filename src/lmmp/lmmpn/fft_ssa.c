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
#include "impl/lmmp_macro.h"
#include "mparam.h"

LMMP_STATIC_ASSERT(sizeof(mp_ptr) == sizeof(mp_limb_t), "pointer and limb size must match");


// ((mp_size_t)3 << (2 * (n) - 5)) + 1 是预计算的阈值，n是对应的k值
// 该阈值是 k 层递归安全展开的最小规模，表尾大尺寸段沿用此规则
#define _FFT_TABLE_ENTRY(n) {((mp_size_t)3 << (2 * (n) - 5)) + 1, (n)}
#define _FFT_TABLE_ENTRY4(n) \
    _FFT_TABLE_ENTRY(n), _FFT_TABLE_ENTRY((n) + 1), _FFT_TABLE_ENTRY((n) + 2), _FFT_TABLE_ENTRY((n) + 3)

// 表的最大行数（含哨兵行），仅调优模式安装候选表时使用
#define FFT_TABLE_MAX_ROWS 68

// best_k_(next_size_(n)) = best_k_(n)
// table[i+1][0]-1 必须是 2^(table[i][1]-LOG2_LIMB_BITS) 的整数倍
// LOG2_LIMB_BITS：每个 limb 的比特数的2对数，为 log2(64) = 6
static const mp_size_t lmmp_fft_table_[][2] = {
    {0, 6},
    {1715, 7},
    {1755, 6},
    {1915, 7},
    {2163, 6},
    {2197, 7},
    {2933, 8},
    {3021, 7},
    {3315, 8},
    {3565, 7},
    {3699, 8},
    {4073, 7},
    {4211, 8},
    {7145, 9},
    {8145, 8},
    {8745, 9},
    {14281, 10},
    {16289, 9},
    {20441, 10},
    {24481, 9},
    {26585, 10},
    {28593, 11},
    {32545, 10},
    {32641, 9},
    {34753, 10},
    {53169, 11},
    {65313, 10},
    {73601, 11},
    {98113, 12},
    {130625, 11},
    {196449, 12},
    {261697, 11},
    {294625, 12},
    {392769, 13},
    {523265, 12},
    {654913, 11},
    {917281, 13},
    {1047553, 11},
    {1600001, 12},
    {1834561, 14},
    {2095105, 12},
    _FFT_TABLE_ENTRY4(13),
    _FFT_TABLE_ENTRY4(17),
    _FFT_TABLE_ENTRY4(21),
    _FFT_TABLE_ENTRY4(25),
    {(mp_size_t)-1, 127}};

// 非调优模式：查询表即编译期常量默认表，零额外开销

mp_size_t lmmp_fft_best_k_(mp_size_t n) {
    mp_size_t k = 0;
    while (n >= lmmp_fft_table_[k + 1][0]) ++k;
    return lmmp_fft_table_[k][1];
}

mp_size_t lmmp_fft_next_size_(mp_size_t n) {
    mp_size_t k = lmmp_fft_best_k_(n);
    lmmp_debug_assert(k >= LOG2_LIMB_BITS);
    k -= LOG2_LIMB_BITS;
    n = (((n - 1) >> k) + 1) << k;
    return n;
}

mp_size_t lmmp_fft_recurse_limbs_(mp_size_t rn, int nsqr) {
    mp_size_t total = 0;
    while (rn >= MUL_FFT_MODF_THRESHOLD) {
        mp_size_t N = rn * LIMB_BITS;
        mp_size_t k = lmmp_fft_best_k_(rn);
        mp_size_t M = N >> k;
        mp_size_t n = 2 * M + k + 2;
        n = (n + LIMB_BITS - 1) & (-LIMB_BITS);
        n = (((n - 1) >> k) + 1) << k;
        mp_size_t lenw = n / LIMB_BITS;
        mp_size_t nlen = lenw + 1;
        total += (((nlen + 1) << (k + nsqr)) + nlen);
        rn = lenw;
    }
    return total + 2 * (rn + 1);
}

void lmmp_fft_extract_coef_(mp_ptr dst, mp_srcptr numa, mp_size_t bitoffset, mp_size_t bits, mp_size_t lenw) {
    mp_size_t shr = bitoffset & (LIMB_BITS - 1), offset = bitoffset / LIMB_BITS;

    mp_size_t lena = (bitoffset + bits - 1) / LIMB_BITS - offset + 1, endp = (bits - 1) / LIMB_BITS;

    lmmp_shr_(dst, numa + offset, lena, shr);  // shr=0 时函数内即整段拷贝

    dst[endp] &= LIMB_MAX >> (-bits & (LIMB_BITS - 1));

    lmmp_zero(dst + endp + 1, lenw - endp);
}

void lmmp_fft_shl_coef_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t shl) {
    mp_size_t l = ctx->lenw;        // 系数的机器字长度
    mp_size_t w = shl / LIMB_BITS;  // 左移的机器字数量
    shl &= LIMB_BITS - 1;           // 剩余的比特偏移（0~LIMB_BITS-1）
    mp_ptr src = *coef;             // 源系数数组
    mp_ptr dst = ctx->temp_coef;    // 目标临时数组
    mp_limb_t cc, rd;               // 进位变量（cc=carry, rd=read）

    if (w >= l) {
        w -= l;
        if (shl) {
            lmmp_shl_(dst, src + l - w, w + 1, shl);
            rd = dst[w];
            cc = lmmp_shlnot_(dst + w, src, l - w, shl);
        } else {
            if (w)
                lmmp_copy(dst, src + l - w, w);
            rd = src[l];
            lmmp_not_(dst + w, src, l - w);
            cc = 0;
        }
        dst[l] = 0;
        ++cc;
        lmmp_inc_1(dst, cc);

        if (++rd == 0)
            lmmp_inc(dst + w + 1);
        else
            lmmp_inc_1(dst + w, rd);
    } else {
        if (shl) {
            lmmp_shlnot_(dst, src + l - w, w + 1, shl);
            rd = ~dst[w];
            cc = lmmp_shl_(dst + w, src, l - w, shl);
        } else {
            if (w)
                lmmp_not_(dst, src + l - w, w);
            rd = src[l];

            lmmp_copy(dst + w, src, l - w);
            cc = 0;
        }
        dst[l] = 2;
        lmmp_inc_1(dst, 3);
        lmmp_dec_1(dst, cc);

        if (++rd == 0)
            lmmp_dec(dst + w + 1);
        else
            lmmp_dec_1(dst + w, rd);

        cc = dst[l];
        dst[l] = dst[0] < cc;
        lmmp_dec_1(dst, cc - dst[l]);
    }

    ctx->temp_coef = src;
    *coef = dst;
}

void lmmp_fft_shr_coef_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t shr) {
    lmmp_fft_shl_coef_(ctx, coef, 2 * ctx->lenw * LIMB_BITS - shr);
}

void lmmp_fft_bfy_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w) {
    mp_ptr numa = coef[0];                // 系数a
    mp_ptr numb = coef[wing];             // 系数b
    mp_ptr numc = ctx->temp_coef;         // 临时数组（存储a-b<<w）
    mp_size_t shl = w & (LIMB_BITS - 1);  // 比特级左移量
    w /= LIMB_BITS;                       // 机器字级左移量
    mp_size_t l = ctx->lenw;              // 系数长度（机器字）

    mp_slimb_t acyo = 0, scyo = 0;
    mp_limb_t shlcyo = 0, chp = 0, chn = 0;
    mp_limb_t out[4];  // fft 融合内核出参 {chp, chn, shlcy2, (acyo<<1)|scyo}
    if (shl) {
        lmmp_fft_bfy_fused_(numc, numa, numb, l, w, shl, out);
        chp = out[0];
        chn = out[1];
        shlcyo = out[2];
        acyo = (mp_slimb_t)(out[3] >> 1);
        scyo = (mp_slimb_t)(out[3] & 1);
    } else {
        for (mp_size_t off = 0; off < l - w; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(l - w - off, PART_SIZE);
            scyo = lmmp_sub_nc_(numc + w + off, numa + off, numb + off, cursize, scyo);
            acyo = lmmp_add_nc_(numa + off, numa + off, numb + off, cursize, acyo);
        }
        chn = (mp_limb_t)scyo;  // shl=0: ch = 0 - scyo
        scyo = 0;
        for (mp_size_t off = l - w; off < l; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(l - off, PART_SIZE);
            scyo = lmmp_sub_nc_(numc + off - (l - w), numb + off, numa + off, cursize, scyo);
            acyo = lmmp_add_nc_(numa + off, numa + off, numb + off, cursize, acyo);
        }
    }

    numc[w] += shlcyo;                 // 左移进位加到numc[w]
    scyo = -scyo + numb[l] - numa[l];  // 调整借位（包含最高位）
    acyo += numa[l] + numb[l];         // 调整进位（包含最高位）

    numa[l] = numa[0] < (mp_limb_t)(acyo);
    lmmp_dec_1(numa, acyo - numa[l]);

    numc[l] = 1;
    ++chn;
    if (scyo > 0)
        lmmp_inc_1(numc + w, (mp_limb_t)scyo << shl);
    else if (scyo < 0) {
        if (scyo == -2 && shl == LIMB_BITS - 1)
            lmmp_dec(numc + w + 1);
        else
            lmmp_dec_1(numc + w, (mp_limb_t)(-scyo) << shl);
    }
    chp += numc[l];

    if (chn >= chp) {
        numc[l] = 0;
        lmmp_inc_1(numc, chn - chp);
    } else {
        chp -= chn;
        numc[l] = numc[0] < chp;
        lmmp_dec_1(numc, chp - numc[l]);
    }

    coef[wing] = numc;
    ctx->temp_coef = numb;
}

void lmmp_ifft_bfy_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t wing, mp_size_t w) {
    mp_ptr numa = coef[0];
    mp_ptr numb = coef[wing];
    mp_ptr numc = ctx->temp_coef;
    mp_size_t shr = w & (LIMB_BITS - 1);
    w /= LIMB_BITS;
    mp_size_t l = ctx->lenw;

    mp_slimb_t bcyo = 0, acyo = 0, ah;
    mp_limb_t shrcyo = shr ? numb[0] << (LIMB_BITS - shr) : 0;
    mp_limb_t kc;  // ifft 融合内核的打包进位 (acyo<<1)|bcyo
    if (shr) {
        kc = lmmp_ifft_bfy_fused_(numc, numa, numb, l, w, shr);
        acyo = (mp_slimb_t)(kc >> 1);
        bcyo = (mp_slimb_t)(kc & 1);
    } else {
        for (mp_size_t off = l - w; off < l; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(l - off, PART_SIZE);
            bcyo = lmmp_add_nc_(numc + off, numa + off, numb + off - (l - w), cursize, bcyo);
            acyo = lmmp_sub_nc_(numa + off, numa + off, numb + off - (l - w), cursize, acyo);
        }
        for (mp_size_t off = 0; off < l - w; off += PART_SIZE) {
            mp_size_t cursize = LMMP_MIN(l - w - off, PART_SIZE);
            bcyo = lmmp_sub_nc_(numc + off, numa + off, numb + w + off, cursize, bcyo);
            acyo = lmmp_add_nc_(numa + off, numa + off, numb + w + off, cursize, acyo);
        }
    }

    acyo += numb[l] >> shr;
    bcyo = -bcyo - (numb[l] >> shr);

    acyo -= numa[l - w - 1] < shrcyo;
    numa[l - w - 1] -= shrcyo;
    numc[l - w - 1] += shrcyo;
    bcyo += numc[l - w - 1] < shrcyo;

    ah = numa[l];

    numa[l] += 1;
    if (w == 0)
        numa[l] += acyo;
    else {
        if (acyo < 0)
            lmmp_dec(numa + l - w);
        else
            lmmp_inc_1(numa + l - w, acyo);
    }
    acyo = numa[l] - 1;
    if (acyo < 0) {
        numa[l] = 0;
        lmmp_inc(numa);
    } else {
        numa[l] = numa[0] < (mp_limb_t)acyo;
        lmmp_dec_1(numa, acyo - numa[l]);
    }

    numc[l] = ah + 2;
    if (w == 0)
        numc[l] += bcyo;
    else {
        if (bcyo > 0)
            lmmp_inc(numc + l - w);
        else
            lmmp_dec_1(numc + l - w, -bcyo);
    }
    bcyo = numc[l] - 2;
    if (bcyo <= 0) {
        numc[l] = 0;
        lmmp_inc_1(numc, -bcyo);
    } else {
        numc[l] = numc[0] < (mp_limb_t)bcyo;
        lmmp_dec_1(numc, bcyo - numc[l]);
    }

    coef[wing] = numc;
    ctx->temp_coef = numb;
}

static void lmmp_fft_b1_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t dis, mp_size_t k, mp_size_t w, mp_size_t w0) {
    if (k == 1)
        lmmp_fft_bfy_(ctx, coef, dis, w0);
    else {
        k -= 2;
        mp_size_t Kq = dis << k;
        for (mp_size_t i = 0; i < Kq; i += dis) {
            lmmp_fft_bfy_(ctx, coef + i, 2 * Kq, i * w + w0);
            lmmp_fft_bfy_(ctx, coef + i + Kq, 2 * Kq, (i + Kq) * w + w0);
            lmmp_fft_bfy_(ctx, coef + i, Kq, 2 * (i * w + w0));
            lmmp_fft_bfy_(ctx, coef + i + Kq * 2, Kq, 2 * (i * w + w0));
        }
        if (k > 0) {
            lmmp_fft_b1_(ctx, coef, dis, k, 4 * w, 4 * w0);
            lmmp_fft_b1_(ctx, coef + Kq, dis, k, 4 * w, 4 * w0);
            lmmp_fft_b1_(ctx, coef + Kq * 2, dis, k, 4 * w, 4 * w0);
            lmmp_fft_b1_(ctx, coef + Kq * 3, dis, k, 4 * w, 4 * w0);
        }
    }
}

static void lmmp_fft_4_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    if (k == 1)
        lmmp_fft_bfy_(ctx, coef, 1, 0);
    else {
        k -= 2;
        mp_size_t Kq = ((mp_size_t)1) << k;
        for (mp_size_t i = 0; i < Kq; ++i) {
            lmmp_fft_bfy_(ctx, coef + i, Kq * 2, i * w);
            lmmp_fft_bfy_(ctx, coef + i + Kq, Kq * 2, (i + Kq) * w);
            lmmp_fft_bfy_(ctx, coef + i, Kq, 2 * i * w);
            lmmp_fft_bfy_(ctx, coef + i + 2 * Kq, Kq, 2 * i * w);
        }
        if (k > 0) {
            lmmp_fft_4_(ctx, coef, k, w * 4);
            lmmp_fft_4_(ctx, coef + Kq, k, w * 4);
            lmmp_fft_4_(ctx, coef + 2 * Kq, k, w * 4);
            lmmp_fft_4_(ctx, coef + 3 * Kq, k, w * 4);
        }
    }
}

void lmmp_fft_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    mp_size_t k1 = k >> 1;
    k -= k1;
    mp_size_t Kp = ((mp_size_t)1) << k;
    mp_size_t Kq = ((mp_size_t)1) << k1;

    for (mp_size_t i = 0; i < Kp; ++i) lmmp_fft_b1_(ctx, coef + i, Kp, k1, w, i * w);

    for (mp_size_t i = 0; i < Kq; ++i) lmmp_fft_4_(ctx, coef + Kp * i, k, w * Kq);
}

static void lmmp_ifft_b1_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t dis, mp_size_t k, mp_size_t w, mp_size_t w0) {
    if (k == 1)
        lmmp_ifft_bfy_(ctx, coef, dis, w0);
    else {
        k -= 2;
        mp_size_t Kq = dis << k;
        if (k > 0) {
            lmmp_ifft_b1_(ctx, coef, dis, k, 4 * w, 4 * w0);
            lmmp_ifft_b1_(ctx, coef + Kq, dis, k, 4 * w, 4 * w0);
            lmmp_ifft_b1_(ctx, coef + Kq * 2, dis, k, 4 * w, 4 * w0);
            lmmp_ifft_b1_(ctx, coef + Kq * 3, dis, k, 4 * w, 4 * w0);
        }
        for (mp_size_t i = 0; i < Kq; i += dis) {
            lmmp_ifft_bfy_(ctx, coef + i, Kq, 2 * (i * w + w0));
            lmmp_ifft_bfy_(ctx, coef + i + Kq * 2, Kq, 2 * (i * w + w0));
            lmmp_ifft_bfy_(ctx, coef + i, 2 * Kq, i * w + w0);
            lmmp_ifft_bfy_(ctx, coef + i + Kq, 2 * Kq, (i + Kq) * w + w0);
        }
    }
}

static void lmmp_ifft_4_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    if (k == 1)
        lmmp_ifft_bfy_(ctx, coef, 1, 0);
    else {
        k -= 2;
        mp_size_t Kq = ((mp_size_t)1) << k;
        if (k > 0) {
            lmmp_ifft_4_(ctx, coef, k, w * 4);
            lmmp_ifft_4_(ctx, coef + Kq, k, w * 4);
            lmmp_ifft_4_(ctx, coef + 2 * Kq, k, w * 4);
            lmmp_ifft_4_(ctx, coef + 3 * Kq, k, w * 4);
        }
        for (mp_size_t i = 0; i < Kq; ++i) {
            lmmp_ifft_bfy_(ctx, coef + i, Kq, 2 * i * w);
            lmmp_ifft_bfy_(ctx, coef + i + 2 * Kq, Kq, 2 * i * w);
            lmmp_ifft_bfy_(ctx, coef + i, Kq * 2, i * w);
            lmmp_ifft_bfy_(ctx, coef + i + Kq, Kq * 2, (i + Kq) * w);
        }
    }
}

void lmmp_ifft_(lmmp_fft_ctx_t* ctx, mp_ptr* coef, mp_size_t k, mp_size_t w) {
    mp_size_t k1 = k >> 1;
    k -= k1;
    mp_size_t Kp = ((mp_size_t)1) << k;
    mp_size_t Kq = ((mp_size_t)1) << k1;

    for (mp_size_t i = 0; i < Kq; ++i) lmmp_ifft_4_(ctx, coef + Kp * i, k, w * Kq);

    for (mp_size_t i = 0; i < Kp; ++i) lmmp_ifft_b1_(ctx, coef + i, Kp, k1, w, i * w);
}

void lmmp_mul_fermat_recombine_(
    lmmp_fft_ctx_t* ctx,
    mp_ptr          dst,
    mp_ptr*        pfca,
    mp_size_t         K,
    mp_size_t         k,
    mp_size_t         n,
    mp_size_t         M,
    mp_size_t        rn
) {
    mp_size_t rhead = 0, nlen = ctx->lenw + 1;
    mp_slimb_t borrow = 0, maxc = 0;

    for (mp_size_t i = 0; i < K; ++i) {
        lmmp_fft_shr_coef_(ctx, pfca + i, (i * n >> k) + k);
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
            mp_size_t brshift = borrow - 1 + n - M;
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
            // 重组先写入 [dst,rn]，最高 limb 在处理进位时写入。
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
        mp_size_t cyshift = borrow - 1 + n - M;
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

void lmmp_mul_mersenne_recombine_(
    lmmp_fft_ctx_t* ctx,
    mp_ptr          dst,
    mp_ptr*        pfca,
    mp_size_t         K,
    mp_size_t         k,
    mp_size_t         M,
    mp_size_t        rn
) {
    mp_size_t rhead = 0, maxc = 0, nlen = ctx->lenw + 1;

    for (mp_size_t i = 0; i < K; ++i) {
        lmmp_fft_shr_coef_(ctx, pfca + i, k);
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
