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
#include "impl/longlong.h"
#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/trialdiv_internal.h"


#define MAX_T ((mp_limb_t)0xffffffffffff)

/* 块数的理论上限：全部奇素数的乘积不到 2^94548（θ(65535) < 65535），而每个
 * 满块的积都不小于 2^48，所以满块至多 1970 个，再加最后一个乘不满的块，总共
 * 不会超过 1971 个。表以这个上限保留虚拟地址。 */
#define TRIALDIV_BLK_MAX ((mp_qlimb_t)1971)

/* 闭块前 t <= MAX_T，再乘一个 <= 65535 的素数不得溢出 64 位；
   块数上限按“满块积 >= 2^48、奇素数总积 < 2^94548”推导（见上注），
   且 bn 以 ushort 存储。 */
LMMP_STATIC_ASSERT((u128)MAX_T * 0xffffu < ((u128)1 << 64), "block product must not overflow before close");
LMMP_STATIC_ASSERT((mp_limb_t)TRIALDIV_BLK_MAX * 48 >= 94548, "block capacity must cover all odd primes < 2^16");
LMMP_STATIC_ASSERT(TRIALDIV_BLK_MAX <= 0xffff, "block count is stored in ushort");

typedef struct {
    lmmp_hardware_buffer_t storage;  // 仅锁内写
    _Atomic mp_qlimb_t bn;           // 已初始化位置：已闭块数
    _Atomic mp_qlimb_t ready_cnt;    // 已打包覆盖的素数计数（>=cnt 即可无锁读）
    mp_qlimb_t pi;                   // 打包游标：下一素数下标（仅锁内）
    mp_limb_t t;                     // 开块部分积（仅锁内，扩容后恒 1）
} trialdiv_table;

static trialdiv_table G = {
    .pi = 1, .t = 1,
};
LMMP_MUTEX_DEFINE(trialdiv_lock);

/**
 * @brief 把已凑满的一批开块（1..8 块）写入 blks[*bn_io..]，并一次算齐全部预处理字段
 * @note 满 8 块时用 lmmp_inv_1_x8_ 与 lmmp_binvert_ulong_x8_ 批量求逆，随后 2 路交错推进
 *       _bpow_step_ 计算幂表；本函数不更新原子游标 G.bn。
 */
static void trialdiv_flush_batch_(
    mp_qlimb_t* bn_io, const mp_limb_t* ts, const mp_qlimb_t* p0s, const mp_qlimb_t* pns, int n
) {
    lmmp_debug_assert(n >= 1 && n <= 8);
    const mp_qlimb_t bn = *bn_io;
    lmmp_debug_assert(bn + (mp_qlimb_t)n <= TRIALDIV_BLK_MAX);
    const size_t bytes = ((size_t)bn + (size_t)n) * sizeof(trialdiv_blk);
    trialdiv_blk* blks = lmmp_grow_hardware_buffer(&G.storage, bytes, TRIALDIV_BLK_MAX * sizeof(trialdiv_blk));

    mp_limb_t ms[8], invs[8], dinvs[8];
    int ks[8];
    for (int i = 0; i < n; ++i) clz_shl_u64(ms[i], ts[i], ks[i]);
    if (n == 8) {
        lmmp_inv_1_x8_(invs, ms);
        lmmp_binvert_ulong_x8_(dinvs, ts);
    } else {
        for (int i = 0; i < n; ++i) {
            invs[i] = lmmp_inv_1_(ms[i]);
            dinvs[i] = lmmp_binvert_ulong_(ts[i]);
        }
    }
    for (int i = 0; i < n; ++i) {
        trialdiv_blk* b = &blks[bn + i];
        b->t = ts[i];
        b->dinv = dinvs[i];
        b->p0 = p0s[i];
        b->pn = pns[i];
        b->cps[0] = invs[i];
        b->cps[1] = (mp_limb_t)ks[i];
        // t 是大于 1 的奇数。将 floor((B^2-1)/(t*2^k)) 右移 64-k 位即得 floor(B/t)。
        mp_limb_t q = ((mp_limb_t)1 << ks[i]) + _u128high((u128)invs[i] << ks[i]);
        b->cps[2] = 0 - q * ts[i];
    }
    int i = 0;
    for (; i + 1 < n; i += 2) {
        mp_limb_t r0 = blks[bn + i].cps[2] << ks[i];
        mp_limb_t r1 = blks[bn + i + 1].cps[2] << ks[i + 1];
        for (int j = 3; j < LMMP_MOD_1S_4P_CPS_SIZE; ++j) {
            r0 = _bpow_step_(r0, ms[i], invs[i]);
            r1 = _bpow_step_(r1, ms[i + 1], invs[i + 1]);
            blks[bn + i].cps[j] = r0 >> ks[i];
            blks[bn + i + 1].cps[j] = r1 >> ks[i + 1];
        }
    }
    if (i < n) {
        mp_limb_t r = blks[bn + i].cps[2] << ks[i];
        for (int j = 3; j < LMMP_MOD_1S_4P_CPS_SIZE; ++j) {
            r = _bpow_step_(r, ms[i], invs[i]);
            blks[bn + i].cps[j] = r >> ks[i];
        }
    }
    *bn_io = (mp_qlimb_t)(bn + (mp_qlimb_t)n);
}

/**
 * @brief 打包素数，把下标 [1,cnt) 内的奇素数全部收进闭块
 * @param cnt <=N 的素数个数，即 lmmp_prime_cnt16_(N) 的返回值（含素数 2）
 * @note 素数逐个乘进开块，乘积一超过 MAX_T 就闭一块。盖住 cnt 之后，如果
 *       开块乘积还没满，会继续乘到满块才停。故表中存储的均是完整块，块的
 *       划分与 N 无关，扩容永远是纯追加，开块也从不跨调用留存。素数表用尽时
 *       最后一块无法乘满，自动闭合。
 */
static void trialdiv_extend_(mp_qlimb_t cnt) {
    mp_qlimb_t bn = lmmp_load_acquire(&G.bn);
    mp_qlimb_t cur_p0 = G.pi;
    mp_limb_t ts[8];
    mp_qlimb_t p0s[8], pns[8];
    int batch_n = 0;

    while (G.pi < cnt || G.t > 1) {
        if (G.pi == PRIME_SHORT_TABLE_SIZE) {
            ts[batch_n] = G.t;
            p0s[batch_n] = cur_p0;
            pns[batch_n] = (mp_qlimb_t)(G.pi - cur_p0);
            ++batch_n;
            G.t = 1;
            break;
        }
        G.t *= prime_short_table[G.pi++];
        if (G.t > MAX_T) {
            ts[batch_n] = G.t;
            p0s[batch_n] = cur_p0;
            pns[batch_n] = (mp_qlimb_t)(G.pi - cur_p0);
            ++batch_n;
            cur_p0 = G.pi;
            G.t = 1;
            if (batch_n == 8) {
                trialdiv_flush_batch_(&bn, ts, p0s, pns, 8);
                batch_n = 0;
            }
        }
    }
    if (batch_n > 0) trialdiv_flush_batch_(&bn, ts, p0s, pns, batch_n);
    lmmp_debug_assert(G.t == 1);
    /* 块乘满才闭并按批落盘，先发布 G.bn 再发布 G.ready_cnt，读者据此无锁直读。 */
    lmmp_store_release(&G.bn, bn);
    lmmp_store_release(&G.ready_cnt, G.pi);
}

mp_qlimb_t lmmp_trialdiv_prepare_blocks_(
    mp_qlimb_t cnt, const trialdiv_blk** blks_out, const trialdiv_gm64** gm_out
) {
    lmmp_param_assert(cnt <= PRIME_SHORT_TABLE_SIZE);
    lmmp_param_assert(blks_out != NULL && gm_out != NULL);
    if (lmmp_load_acquire(&G.ready_cnt) < cnt) {
        lmmp_mutex_lock(&trialdiv_lock);
        if (lmmp_load_acquire(&G.ready_cnt) < cnt)
            trialdiv_extend_(cnt);
        lmmp_mutex_unlock(&trialdiv_lock);
    }
    const trialdiv_blk* blks = G.storage.data;
    const mp_qlimb_t bn = lmmp_load_acquire(&G.bn);

    /* 用满块前缀：块含 <=N 素数 ⟺ p0 < cnt（p0 升序，首块越界即停） */
    mp_qlimb_t un = 0;
    /* FIXME: 未来若拓展至更宽素数试除，使用二分搜索可能更好 */
    while (un < bn && blks[un].p0 < cnt) ++un;
    const mp_qlimb_t gm_cnt = un ? (mp_qlimb_t)(blks[un - 1].p0 + blks[un - 1].pn) : cnt;
    *blks_out = blks;
    *gm_out = lmmp_trialdiv_gm64_get_(gm_cnt);
    return un;
}

bool lmmp_trialdiv_range_(mp_srcptr restrict np, mp_size_t nn, mp_qlimb_t start_pi, mp_qlimb_t N) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 0);
    lmmp_param_assert(start_pi >= 1);

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1 || start_pi >= cnt) return false; /* 待测区间为空 */

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    mp_qlimb_t un = lmmp_trialdiv_prepare_blocks_(cnt, &blks, &gm);

    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &blks[i];
        mp_qlimb_t e = (mp_qlimb_t)(b->p0 + b->pn);
        if (e <= start_pi) continue;
        mp_qlimb_t j = b->p0 >= start_pi ? b->p0 : start_pi;
        mp_limb_t r = lmmp_mod_1_pre_4p_blk_(np, nn, b->t, b->cps, b->dinv);
        if (r == 0) return true;
        mp_limb_t hit = 0;
        for (; j < e; ++j)
            hit |= (mp_limb_t)(r * gm[j].inv <= gm[j].bound);
        if (hit) return true;
    }
    return false;
}

void lmmp_trialdiv_table_free_(void) {
    lmmp_mutex_lock(&trialdiv_lock);
    lmmp_free_hardware_buffer(&G.storage);
    lmmp_store_release(&G.bn, 0);
    lmmp_store_release(&G.ready_cnt, 0);
    G.pi = 1;
    G.t = 1;
    lmmp_mutex_unlock(&trialdiv_lock);
}

const mp_limb_t r35711_mask_map[19] = {
    (mp_limb_t)(0x93cf359a5b74dee9), (mp_limb_t)(0x6badd25dadb36966), (mp_limb_t)(0x6ed3cd279e4bb4b6),
    (mp_limb_t)(0xb66d6cd35ba6bb59), (mp_limb_t)(0xc976b2cde59a4f3c), (mp_limb_t)(0x34de792dd2f9a6b7),
    (mp_limb_t)(0xb34d6e96ede59b4b), (mp_limb_t)(0xcf3696793ef259ad), (mp_limb_t)(0xf4b34b669add25fa),
    (mp_limb_t)(0xfa4bb5966d2cd2f9), (mp_limb_t)(0x59a4f7c9e696cf35), (mp_limb_t)(0x2d9a7b76976b2cdb),
    (mp_limb_t)(0xd659f4bb49e7b2cd), (mp_limb_t)(0xcf259a7b34d6e93e), (mp_limb_t)(0xadd65dacb36b66d3),
    (mp_limb_t)(0xd2dd279e4b3cb769), (mp_limb_t)(0x696cdb5ba4bb5d66), (mp_limb_t)(0x77b2eda59acf3c96),
    (mp_limb_t)(0x0000000000000001)};

/* 掩码表按模 3*5*7*11 = 1155 的余数索引，总位宽必须覆盖全部余数。 */
LMMP_STATIC_ASSERT(sizeof(r35711_mask_map) / sizeof(mp_limb_t) * LIMB_BITS >= 3 * 5 * 7 * 11,
                   "r35711 mask must cover 1155 residues");
