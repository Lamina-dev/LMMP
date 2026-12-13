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

#include "impl/lmmp_macro.h"
#include "impl/prime_table.h"
#include "numth/is_prime.h"

/*
    [SWbound, 2^128) 范围内的 GRH 条件确定性 Miller-Rabin 素性测试：
    依据 Table A 分段显式素数基底上界（b <= 112 取 c = 0.190，113 <= b <= 128 取
    c = 0.195；以 m = 2 纯整数查表，188 B，最多 242 个素数基底 <= 1531），
    与 3 链交错 5 乘小基底 2-bit 固定窗幂循环实现。
*/

/* m = 2 纯整数查表，覆盖位长 b in [82..128] */
static const uchar grh_cnt_m2[47 * 4] = {
    110, 111, 111, 112, 113, 114, 114, 114, 115, 115, 116, 117, 118, 119, 119, 120,
    121, 121, 121, 122, 123, 124, 124, 124, 125, 125, 126, 126, 127, 127, 128, 128,
    129, 129, 130, 131, 132, 132, 133, 133, 135, 135, 136, 136, 137, 137, 137, 138,
    138, 139, 139, 139, 141, 141, 141, 143, 145, 145, 145, 146, 146, 146, 147, 148,
    150, 150, 150, 150, 152, 154, 154, 154, 154, 154, 155, 156, 156, 157, 157, 158,
    159, 160, 160, 161, 162, 162, 162, 163, 164, 165, 166, 166, 167, 168, 168, 168,
    169, 170, 172, 172, 173, 174, 175, 175, 177, 177, 177, 179, 180, 180, 180, 180,
    181, 183, 184, 185, 186, 186, 187, 188, 189, 189, 189, 189, 194, 195, 195, 196,
    197, 197, 198, 199, 200, 201, 202, 203, 203, 204, 204, 205, 205, 205, 206, 207,
    209, 210, 211, 213, 214, 214, 216, 216, 217, 217, 217, 217, 217, 218, 219, 219,
    220, 221, 221, 221, 222, 222, 223, 223, 224, 226, 227, 228, 229, 231, 232, 232,
    233, 233, 234, 236, 238, 239, 239, 240, 240, 241, 241, 242,
};
/* 表以 (b-82)*4 + j 索引，必须恰好覆盖位长 [82,128] */
LMMP_STATIC_ASSERT(sizeof(grh_cnt_m2) == (128 - 82 + 1) * 4, "grh_cnt_m2 must cover bit lengths 82..128");

static inline int grh_prime_count(ulong hi) {
    int lz = lmmp_leading_zeros_(hi);
    int b = 128 - lz;  /* n >= SWbound 时 b in [82..128] */
    uint j = (uint)((hi >> (b - 67)) & 3U);
    lmmp_debug_assert(b >= 82 && b <= 128);
    return grh_cnt_m2[((b - 82) << 2) | (int)j];
}

int lmmp_ip2_small_3ch_mr_(
    const ip2_small_ctx* ctx, u128 d, int ebits, slong t, int cnt, int* m1_out
) {
    const u128 n = ctx->n, ninv = ctx->ninv, R2 = ctx->R2;
    const int top_bits = ((ebits - 1) & 1) + 1;
    const uint w0 = ebits >= 2 ? (uint)(d >> (ebits - top_bits)) : 1U;
    int i = 1;

    lmmp_debug_assert(cnt <= 242); /* prime_short_table[i]^3 < 2^33 */

    for (; i + 2 < cnt; i += 3) {
        ulong b1 = prime_short_table[i];
        ulong b2 = prime_short_table[i + 1];
        ulong b3 = prime_short_table[i + 2];
        ulong t1[4], t2[4], t3[4];
        t1[1] = b1; t1[2] = b1 * b1; t1[3] = t1[2] * b1;
        t2[1] = b2; t2[2] = b2 * b2; t2[3] = t2[2] * b2;
        t3[1] = b3; t3[2] = b3 * b3; t3[3] = t3[2] * b3;

        u128 v1 = ip2_mont_to_mont1_(t1[w0], R2, n, ninv);
        u128 v2 = ip2_mont_to_mont1_(t2[w0], R2, n, ninv);
        u128 v3 = ip2_mont_to_mont1_(t3[w0], R2, n, ninv);
        if (ebits > 2) {
            for (int bit = ebits - top_bits - 2; bit >= 0; bit -= 2) {
                uint w = (uint)((d >> bit) & 3);
                v1 = mont2_sqr(v1, n, ninv);
                v2 = mont2_sqr(v2, n, ninv);
                v3 = mont2_sqr(v3, n, ninv);
                v1 = mont2_sqr(v1, n, ninv);
                v2 = mont2_sqr(v2, n, ninv);
                v3 = mont2_sqr(v3, n, ninv);
                if (w) {
                    v1 = ip2_mul_plain_small_(v1, t1[w], ctx);
                    v2 = ip2_mul_plain_small_(v2, t2[w], ctx);
                    v3 = ip2_mul_plain_small_(v3, t3[w], ctx);
                }
            }
        }
        if (!ip2_mont_sprp_stage2_(v1, t, ctx->one, ctx->m_1, n, ninv, m1_out)) return 0;
        if (!ip2_mont_sprp_stage2_(v2, t, ctx->one, ctx->m_1, n, ninv, m1_out)) return 0;
        if (!ip2_mont_sprp_stage2_(v3, t, ctx->one, ctx->m_1, n, ninv, m1_out)) return 0;
    }
    if (i + 1 < cnt) {
        ulong b1 = prime_short_table[i];
        ulong b2 = prime_short_table[i + 1];
        ulong t1[4], t2[4];
        t1[1] = b1; t1[2] = b1 * b1; t1[3] = t1[2] * b1;
        t2[1] = b2; t2[2] = b2 * b2; t2[3] = t2[2] * b2;
        u128 v1 = ip2_mont_to_mont1_(t1[w0], R2, n, ninv);
        u128 v2 = ip2_mont_to_mont1_(t2[w0], R2, n, ninv);
        if (ebits > 2) {
            for (int bit = ebits - top_bits - 2; bit >= 0; bit -= 2) {
                uint w = (uint)((d >> bit) & 3);
                v1 = mont2_sqr(v1, n, ninv);
                v2 = mont2_sqr(v2, n, ninv);
                v1 = mont2_sqr(v1, n, ninv);
                v2 = mont2_sqr(v2, n, ninv);
                if (w) {
                    v1 = ip2_mul_plain_small_(v1, t1[w], ctx);
                    v2 = ip2_mul_plain_small_(v2, t2[w], ctx);
                }
            }
        }
        if (!ip2_mont_sprp_stage2_(v1, t, ctx->one, ctx->m_1, n, ninv, m1_out)) return 0;
        if (!ip2_mont_sprp_stage2_(v2, t, ctx->one, ctx->m_1, n, ninv, m1_out)) return 0;
        i += 2;
    }
    if (i < cnt) {
        ulong b = prime_short_table[i];
        ulong tbl[4];
        tbl[1] = b; tbl[2] = b * b; tbl[3] = tbl[2] * b;
        u128 v = ip2_mont_to_mont1_(tbl[w0], R2, n, ninv);
        if (ebits > 2) {
            for (int bit = ebits - top_bits - 2; bit >= 0; bit -= 2) {
                uint w = (uint)((d >> bit) & 3);
                v = mont2_sqr(v, n, ninv);
                v = mont2_sqr(v, n, ninv);
                if (w) v = ip2_mul_plain_small_(v, tbl[w], ctx);
            }
        }
        if (!ip2_mont_sprp_stage2_(v, t, ctx->one, ctx->m_1, n, ninv, m1_out)) return 0;
    }
    return 1;
}

int lmmp_is_prime_2_grhmr_(mp_limb_t lo, mp_limb_t hi) {
    lmmp_param_assert(hi > 0 && (lo & 1) == 1);
    u128 n = ((u128)hi << 64) | lo;
    if (n < LMMP_IP2_SWBOUND) return -1;

    ip2_small_ctx ctx;
    ctx.n = n;
    if (!lmmp_ip2_mont_sprp2_(lo, hi, &ctx.ninv, &ctx.R2, NULL)) return 0;

    u128 nm1 = n - 1;
    slong t;
    u128 d = ip2_factor_2adic_(nm1, &t);
    int ebits = ip2_bitlen_(d);

    ctx.one = ip2_mont_to_mont1_(1, ctx.R2, n, ctx.ninv);
    ctx.m_1 = ip2_mont_to_mont2_(nm1, ctx.R2, n, ctx.ninv);
    ip2_init_small_ctx_(&ctx);

    int cnt = grh_prime_count(hi);
    return lmmp_ip2_small_3ch_mr_(&ctx, d, ebits, t, cnt, NULL);
}
