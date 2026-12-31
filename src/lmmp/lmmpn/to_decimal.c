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
#include "impl/lmmp_macro.h"
#include "impl/lmmp_sync.h"
#include "impl/str_conv.h"
#include "impl/tmp_alloc.h"
#include "impl/vmem.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"


LMMP_VECT_CONSERVATIVE

mp_size_t lmmp_to_decimal_len_(mp_srcptr numa, mp_size_t na) {
    int mslbits = 0;
    if (numa) {
        do {
            if (na == 0)
                return 1;
        } while (numa[--na] == 0);
        mslbits = lmmp_limb_bits_(numa[na]);
    }
    return lmmp_mulh_(na * LIMB_BITS + mslbits, lmmp_bases_table[DEC_BASE - 2].inv_lg_base) + 1;
}

typedef struct {
    mp_basepow_t pow[LIMB_BITS];   // 元数据，仅锁内写；读者以 acquire top 为界读
    lmmp_hardware_buffer_t small_buffer;  // 仅锁内写
    size_t small_used;             // 仅锁内写
    int small_layers;              // 仅锁内写
    _Atomic int top;               // 已构建并发布最高层下标，-1 表示未初始化
} dec_pow_ctx_t;

static dec_pow_ctx_t dec_pow_ctx_g = {
    .top = -1,
};
LMMP_MUTEX_DEFINE(dec_pow_lock);

/**
 * @brief 将最初几层放在同一处映射中，较大的后续层单独申请。
 */
static mp_ptr dec_pow_alloc_layer_(int k, size_t bytes) {
    dec_pow_ctx_t* ctx = &dec_pow_ctx_g;
    const size_t capacity = 4 * lmmp_vmem_page_size;
    const size_t offset = (ctx->small_used + LMMP_MAX_ALIGN - 1) & ~(size_t)(LMMP_MAX_ALIGN - 1);
    if (k != ctx->small_layers || bytes > capacity - offset)
        return lmmp_alloc_hardware(bytes);

    ctx->small_used = offset + bytes;
    mp_byte_t* base = lmmp_grow_hardware_buffer(&ctx->small_buffer, ctx->small_used, capacity);
    ++ctx->small_layers;
    return (mp_ptr)(base + offset);
}

// 初始化第 0 层：10^19 = lmmp_bases_table[DEC_BASE-2].large_base
static void dec_pow_init_(void) {
    mp_basepow_t* p0 = &dec_pow_ctx_g.pow[0];
    p0->p = dec_pow_alloc_layer_(0, sizeof(mp_limb_t));
    p0->p[0] = lmmp_bases_table[DEC_BASE - 2].large_base;
    p0->np = 1;
    p0->zeros = 0;
    p0->digits = lmmp_bases_table[DEC_BASE - 2].digits_in_limb;
    int cnt = lmmp_leading_zeros_(p0->p[0]);
    if ((p0->norm_cnt = cnt))
        lmmp_shl_(p0->p, p0->p, 1, cnt);
    p0->invp = NULL;
    p0->ni = 0;
    p0->base = DEC_BASE;
    lmmp_store_release(&dec_pow_ctx_g.top, 0);
}

/*
 * 由第 k-1 层平方构建第 k 层：pow[k] = pow[k-1]^2 = 10^(19*2^k)。
 * 设第 k-1 层真值 T = v * B^zeros（v 为剥离尾部零 limb 后的奇 limb 数），
 * v 的尾零 bit 数 = 19*2^(k-1) mod 64 < 64，故 v^2 的尾零 limb 至多 1 个，
 * 剥离后新 zeros = 2*zeros + 剥离数 = floor(19*2^k / 64)。
 */
static void dec_pow_extend_(int k) {
    mp_basepow_t* pre = &dec_pow_ctx_g.pow[k - 1];
    mp_size_t np = pre->np;
    TEMP_DECL;
    // buf 布局：[v: np（非归一化真值）| sq: 2np（平方结果）]
    mp_ptr buf = TALLOC_TYPE(3 * np + 2, mp_limb_t);
    mp_ptr v = buf, sq = buf + np;

    lmmp_copy(v, pre->p, np);
    if (pre->norm_cnt)
        lmmp_shr_(v, v, np, pre->norm_cnt);
    lmmp_sqr_(sq, v, np);

    mp_size_t nq = 2 * np;
    nq -= sq[nq - 1] == 0;
    mp_size_t zeros = 2 * pre->zeros;
    while (sq[0] == 0) {
        ++zeros;
        ++sq;
        --nq;
    }

    mp_basepow_t* cur = &dec_pow_ctx_g.pow[k];
    mp_size_t ni = nq < DIV_MULINV_L_THRESHOLD ? 0 : lmmp_div_inv_size_(nq + zeros, nq);
    const size_t pow_bytes = lmmp_alloc_bytes(nq, sizeof(mp_limb_t));
    const size_t inv_bytes = lmmp_alloc_bytes(ni, sizeof(mp_limb_t));
    if (inv_bytes > SIZE_MAX - pow_bytes)
        lmmp_mem_oom(SIZE_MAX);
    cur->p = dec_pow_alloc_layer_(k, pow_bytes + inv_bytes);
    lmmp_copy(cur->p, sq, nq);
    int cnt = lmmp_leading_zeros_(cur->p[nq - 1]);
    if ((cur->norm_cnt = cnt))
        lmmp_shl_(cur->p, cur->p, nq, cnt);
    cur->np = nq;
    cur->zeros = zeros;
    cur->digits = (mp_size_t)lmmp_bases_table[DEC_BASE - 2].digits_in_limb << k;
    cur->base = DEC_BASE;
    cur->ni = ni;
    cur->invp = ni == 0 ? NULL : cur->p + nq;
    if (ni != 0)
        lmmp_inv_prediv_(cur->invp, cur->p, nq, ni);

    TEMP_FREE;
}

mp_basepow_t* lmmp_dec_pow_table_(mp_size_t grps, int* ctop) {
    lmmp_param_assert(grps > 1 && ctop != NULL);
    // 最高有效层：2^need <= grps，即 need = floor(log2(grps))
    int need = lmmp_limb_bits_((mp_limb_t)grps) - 1;
    /* 稳态快路径：已发布到 need 则无锁直读；否则进锁逐层构建（锁内再查一次）。 */
    if (lmmp_load_acquire(&dec_pow_ctx_g.top) < need) {
        lmmp_mutex_lock(&dec_pow_lock);
        if (lmmp_load_acquire(&dec_pow_ctx_g.top) < 0)
            dec_pow_init_();
        /* 先建完第 k 层（数据+元数据）再 release 推 top，读者不会看到半建层。 */
        for (int k = lmmp_load_acquire(&dec_pow_ctx_g.top) + 1; k <= need; ++k) {
            dec_pow_extend_(k);
            lmmp_store_release(&dec_pow_ctx_g.top, k);
        }
        lmmp_mutex_unlock(&dec_pow_lock);
    }
    *ctop = need;
    return dec_pow_ctx_g.pow;
}

void lmmp_dec_pow_table_free_(void) {
    lmmp_mutex_lock(&dec_pow_lock);
    const int top = lmmp_load_acquire(&dec_pow_ctx_g.top);
    if (top >= 0) {
        for (int i = dec_pow_ctx_g.small_layers; i <= top; ++i) {
            mp_basepow_t* pow = &dec_pow_ctx_g.pow[i];
            lmmp_free_hardware(pow->p, lmmp_alloc_bytes(pow->np + pow->ni, sizeof(mp_limb_t)));
        }
        lmmp_free_hardware_buffer(&dec_pow_ctx_g.small_buffer);
        dec_pow_ctx_g.small_used = 0;
        dec_pow_ctx_g.small_layers = 0;
        lmmp_store_release(&dec_pow_ctx_g.top, -1);
    }
    lmmp_mutex_unlock(&dec_pow_lock);
}

mp_size_t lmmp_to_decimal_(char* dst, mp_srcptr numa, mp_size_t na) {
    lmmp_param_assert(dst != NULL && numa != NULL);
    do {
        if (na == 0)
            return 0;
    } while (numa[--na] == 0);
    ++na;

    if (na < TO_STR_BASEPOW_THRESHOLD)
        return lmmp_to_str_basecase_((mp_byte_t*)dst, numa, na, DEC_BASE, '0');

    // 获取全局幂表（首次使用时才构建）
    mp_size_t digits = lmmp_to_str_len_(numa, na, DEC_BASE);
    mp_size_t grps = (digits - 1) / lmmp_bases_table[DEC_BASE - 2].digits_in_limb + 1;
    int ctop;
    mp_basepow_t* pows = lmmp_dec_pow_table_(grps, &ctop);

    TEMP_DECL;
    // numa 拷贝空间（多 1 limb 预留规整移位）+ 各层商空间
    mp_size_t alloc = na + 1;
    for (int i = 1; i <= ctop; ++i)
        alloc += pows[i].np + pows[i].zeros + 1;
    mp_ptr tp = TALLOC_TYPE(alloc, mp_limb_t);

    lmmp_copy(tp, numa, na);
    digits = lmmp_to_str_divide_((mp_byte_t*)dst, tp, na, pows + ctop, tp + na + 1, '0');

    TEMP_FREE;
    return digits;
}
