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

#include "impl/trialdiv.h"
#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/lmmp_sync.h"
#include "impl/longlong.h"
#include "impl/prime_table.h"
#include "impl/redc.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"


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

/* 进程共享：块内全部字段在建块时一次算齐，已开放的块永不改写。 */
typedef struct trialdiv_blk {
    mp_limb_t t;     // 素数块积，也即除数
    mp_limb_t inv;   // lmmp_inv_1_(t<<k)
    mp_limb_t dinv;  // t*dinv==1 mod B
    mp_limb_t r2;    // B^2 mod t
    mp_limb_t base;  // B mod t
    mp_qlimb_t p0;   // 块首素数在 prime_short_table 的下标
    mp_qlimb_t pn;   // 块内素数个数
    mp_byte_t k;     // lmmp_leading_zeros_(t)
} trialdiv_blk;

typedef struct {
    lmmp_hardware_buffer_t storage;  // 仅锁内写
    _Atomic mp_qlimb_t bn;               // 已初始化位置：已闭块数
    _Atomic mp_qlimb_t ready_cnt;        // 已打包覆盖的素数计数（>=cnt 即可无锁读）
    mp_qlimb_t pi;                       // 打包游标：下一素数下标（仅锁内）
    mp_limb_t t;                         // 开块部分积（仅锁内，扩容后恒 1）
} trialdiv_table;

static trialdiv_table G = {
    .pi = 1, .t = 1,
};
LMMP_MUTEX_DEFINE(trialdiv_lock);

/**
 * @brief 把已凑满的一批开块（1..8 块）写入 blks[*bn_io..]，并一次算齐全部预处理字段
 * @note 满 8 块时用 lmmp_inv_1_x8_ 与 lmmp_binvert_ulong_x8_ 批量求逆，随后 2 路交错推进
 *       _bpow_step_ 计算 base 与 r2（共用第一拍 r1 = B mod t）；本函数不更新原子游标 G.bn。
 */
static void trialdiv_flush_batch_(
    mp_qlimb_t* bn_io, const mp_limb_t* ts, const mp_qlimb_t* p0s, const mp_qlimb_t* pns, int n
) {
    lmmp_debug_assert(n >= 1 && n <= 8);
    const mp_qlimb_t bn = *bn_io;
    lmmp_debug_assert(bn + (mp_qlimb_t)n <= TRIALDIV_BLK_MAX);
    const size_t bytes = ((size_t)bn + (size_t)n) * sizeof(trialdiv_blk);
    trialdiv_blk* blks = lmmp_grow_hardware_buffer(&G.storage, bytes, TRIALDIV_BLK_MAX * sizeof(trialdiv_blk));

    if (n == 8) {
        mp_limb_t ms[8], invs[8], dinvs[8];
        int ks[8];
        for (int i = 0; i < 8; ++i) clz_shl_u64(ms[i], ts[i], ks[i]);
        lmmp_inv_1_x8_(invs, ms);
        lmmp_binvert_ulong_x8_(dinvs, ts);
        for (int i = 0; i < 8; i += 2) {
            mp_limb_t m0 = ms[i + 0], inv0 = invs[i + 0];
            mp_limb_t m1 = ms[i + 1], inv1 = invs[i + 1];
            int k0 = ks[i + 0], k1 = ks[i + 1];
            mp_limb_t r1_0 = _bpow_step_((mp_limb_t)1 << k0, m0, inv0);
            mp_limb_t r1_1 = _bpow_step_((mp_limb_t)1 << k1, m1, inv1);
            mp_limb_t r2_0 = _bpow_step_(r1_0, m0, inv0);
            mp_limb_t r2_1 = _bpow_step_(r1_1, m1, inv1);

            trialdiv_blk* b0 = &blks[bn + (mp_qlimb_t)i + 0];
            b0->t = ts[i + 0];
            b0->inv = inv0;
            b0->dinv = dinvs[i + 0];
            b0->r2 = r2_0 >> k0;
            b0->base = r1_0 >> k0;
            b0->p0 = p0s[i + 0];
            b0->pn = pns[i + 0];
            b0->k = (mp_byte_t)k0;

            trialdiv_blk* b1 = &blks[bn + (mp_qlimb_t)i + 1];
            b1->t = ts[i + 1];
            b1->inv = inv1;
            b1->dinv = dinvs[i + 1];
            b1->r2 = r2_1 >> k1;
            b1->base = r1_1 >> k1;
            b1->p0 = p0s[i + 1];
            b1->pn = pns[i + 1];
            b1->k = (mp_byte_t)k1;
        }
    } else {
        for (int i = 0; i < n; ++i) {
            mp_limb_t m;
            int k = 0;
            clz_shl_u64(m, ts[i], k);
            mp_limb_t inv = lmmp_inv_1_(m);
            mp_limb_t r1 = _bpow_step_((mp_limb_t)1 << k, m, inv);
            mp_limb_t r2 = _bpow_step_(r1, m, inv);

            trialdiv_blk* b = &blks[bn + (mp_qlimb_t)i];
            b->t = ts[i];
            b->inv = inv;
            b->dinv = lmmp_binvert_ulong_(ts[i]);
            b->r2 = r2 >> k;
            b->base = r1 >> k;
            b->p0 = p0s[i];
            b->pn = pns[i];
            b->k = (mp_byte_t)k;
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

typedef mp_limb_t (*trialdiv_fn)(mp_srcptr np, mp_size_t nn, const trialdiv_blk* b);

static mp_limb_t trialdiv_preinv_(mp_srcptr np, mp_size_t nn, const trialdiv_blk* b) {
    return lmmp_mod_preinv_1_(np, nn, b->t, b->inv, b->k);
}

static mp_limb_t trialdiv_chunk4_(mp_srcptr np, mp_size_t nn, const trialdiv_blk* b) {
    return lmmp_mod_4chunk_1_(np, nn, b->t, b->dinv, b->r2, b->base);
}

static mp_limb_t trialdiv_chunk8_(mp_srcptr np, mp_size_t nn, const trialdiv_blk* b) {
    return lmmp_mod_8chunk_1_(np, nn, b->t, b->dinv, b->r2, b->base);
}

/* 确保块表与 64 位 GM 表至少覆盖 <= N 所在完整块，返回可用块数 un */
static inline mp_qlimb_t trialdiv_prepare_blocks_(
    mp_qlimb_t cnt, const trialdiv_blk** blks_out, const trialdiv_gm64** gm_out
) {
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
    mp_qlimb_t un = trialdiv_prepare_blocks_(cnt, &blks, &gm);

    trialdiv_fn fn;
    if (nn < TRIALDIV_PREINV_THRESHOLD)
        fn = trialdiv_preinv_;
    else if (nn < TRIALDIV_K8_THRESHOLD)
        fn = trialdiv_chunk4_;
    else
        fn = trialdiv_chunk8_;

    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &blks[i];
        mp_qlimb_t e = (mp_qlimb_t)(b->p0 + b->pn);
        if (e <= start_pi) continue;
        mp_qlimb_t j = b->p0 >= start_pi ? b->p0 : start_pi;
        mp_limb_t r = fn(np, nn, b);
        if (r == 0) return true;
        mp_limb_t hit = 0;
        for (; j < e; ++j)
            hit |= (mp_limb_t)(r * gm[j].inv <= gm[j].bound);
        if (hit) return true;
    }
    return false;
}

bool lmmp_trialdiv_2_range_(mp_limb_t lo, mp_limb_t hi, mp_qlimb_t start_pi, mp_qlimb_t N) {
    lmmp_param_assert(hi > 0);
    lmmp_param_assert(start_pi >= 1);

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1 || start_pi >= cnt) return false;

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    mp_qlimb_t un = trialdiv_prepare_blocks_(cnt, &blks, &gm);

    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &blks[i];
        mp_qlimb_t e = (mp_qlimb_t)(b->p0 + b->pn);
        if (e <= start_pi) continue;
        mp_qlimb_t j = b->p0 >= start_pi ? b->p0 : start_pi;
        /* 两次单 limb 蒙域约减算出 r ≡ n * B^(-2) (mod t)，与 t 互素故 p|r ⟺ p|n */
        mp_limb_t r0 = mont1_redc((u128)lo, b->t, b->dinv);
        mp_limb_t r = mont1_redc((u128)hi + r0, b->t, b->dinv);
        mp_limb_t hit = 0;
        for (; j < e; ++j)
            hit |= (mp_limb_t)(r * gm[j].inv <= gm[j].bound);
        if (hit) return true;
    }
    return false;
}

void lmmp_trialdiv_2_extract_(mp_ptr restrict q, mp_ptr restrict F, mp_qlimb_t N) {
    lmmp_param_assert(q != NULL && F != NULL);
    lmmp_param_assert((q[0] | q[1]) != 0 && (q[0] & 1) == 1);

    mp_limb_t q0 = q[0], q1 = q[1];
    mp_limb_t f0 = F[0], f1 = F[1];
    if (f1 > q1 || (f1 == q1 && f0 >= q0)) return;

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1) return;

    const trialdiv_blk* blks;
    const trialdiv_gm64* gm;
    mp_qlimb_t un = trialdiv_prepare_blocks_(cnt, &blks, &gm);

    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &blks[i];
        mp_limb_t r = mont1_redc((u128)q0, b->t, b->dinv);
        if (q1 != 0) r = mont1_redc((u128)q1 + r, b->t, b->dinv);

        mp_qlimb_t j = b->p0, e = (mp_qlimb_t)(b->p0 + b->pn);
        mp_limb_t hit = 0;
        for (mp_qlimb_t k = j; k < e; ++k)
            hit |= (mp_limb_t)(r * gm[k].inv <= gm[k].bound);
        if (!hit) continue;

        /* 块内已除尽前面素数后，其余素数与前面素数互素，故块初余数 r 对余下素数仍保持整除性 */
        for (; j < e; ++j) {
            if (r * gm[j].inv > gm[j].bound) continue;
            mp_limb_t p = prime_short_table[j];
            mp_limb_t inv = gm[j].inv;
            mp_limb_t bound = gm[j].bound;
            for (;;) {
                if (q1 == 0) {
                    mp_limb_t x0 = q0 * inv;
                    if (x0 > bound) break;
                    q0 = x0;
                } else {
                    mp_limb_t x0 = q0 * inv;
                    mp_limb_t c0 = (mp_limb_t)(((u128)x0 * p) >> 64);
                    if (q1 < c0) break;
                    mp_limb_t x1 = (q1 - c0) * inv;
                    if (x1 > bound) break;
                    q0 = x0;
                    q1 = x1;
                }
                u128 f = (((u128)f1 << 64) | f0) * p;
                f0 = (mp_limb_t)f;
                f1 = (mp_limb_t)(f >> 64);
            }
            if (f1 > q1 || (f1 == q1 && f0 >= q0)) {
                q[0] = q0;
                q[1] = q1;
                F[0] = f0;
                F[1] = f1;
                return;
            }
        }
    }
    q[0] = q0;
    q[1] = q1;
    F[0] = f0;
    F[1] = f1;
}

static inline mp_limb_t trialdiv_k2n_finish_(
    mp_limb_t r, const trialdiv_blk* b, mp_limb_t k0, mp_limb_t k1, int sign
) {
    const mp_limb_t t = b->t, dinv = b->dinv;
    mp_limb_t rem = mont1_redc((u128)r * k0, t, dinv);
    if (k1) {
        mp_limb_t r_next = mont1_mul(r, b->r2, t, dinv);
        mp_limb_t rem1 = mont1_redc((u128)r_next * k1, t, dinv);
        mp_limb_t diff = t - rem1;
        rem = (rem >= diff) ? (rem - diff) : (rem + rem1);
    }
    if (sign > 0) return (rem + 1 == t) ? 0 : (rem + 1);
    return (rem == 0) ? (t - 1) : (rem - 1);
}

static inline mp_limb_t trialdiv_k2n_blk_rem_(
    const trialdiv_blk* b, mp_bitcnt_t w, int wbits, mp_limb_t k0, mp_limb_t k1, int sign
) {
    const mp_limb_t t = b->t, dinv = b->dinv;
    mp_limb_t r;
    if (w == 0) {
        r = b->base;
    } else {
        r = b->r2; /* w 最高位为 1 -> 蒙域下的 B^1 */
        for (int bit = wbits - 2; bit >= 0; bit--) {
            r = mont1_mul(r, r, t, dinv);
            if ((w >> bit) & 1) r = mont1_mul(r, b->r2, t, dinv);
        }
    }
    return trialdiv_k2n_finish_(r, b, k0, k1, sign);
}

static inline bool trialdiv_blk_hit_(mp_limb_t rem, const trialdiv_blk* b, const trialdiv_gm64* gm) {
    if (rem == 0) return true;
    mp_limb_t hit = 0;
    for (mp_qlimb_t j = b->p0, e = (mp_qlimb_t)(b->p0 + b->pn); j < e; ++j)
        hit |= (mp_limb_t)(rem * gm[j].inv <= gm[j].bound);
    return hit != 0;
}

bool lmmp_trialdiv_k2n_pm1_(mp_limb_t k, mp_bitcnt_t n, int sign, mp_qlimb_t N) {
    lmmp_param_assert(k > 0 && n > 0 && (sign == 1 || sign == -1));

    mp_qlimb_t cnt = lmmp_prime_cnt16_(N);
    if (cnt <= 1) return false;

    if (n >= 4) {
        static const mp_byte_t pow2_mod5[4] = {1, 2, 4, 3};
        mp_hlimb_t r3 = (mp_hlimb_t)(((k % 3) * ((n & 1) ? 2u : 1u) + (sign > 0 ? 1u : 2u)) % 3);
        if (r3 == 0) return true;
        mp_hlimb_t r5 = (mp_hlimb_t)(((k % 5) * pow2_mod5[n & 3] + (sign > 0 ? 1u : 4u)) % 5);
        if (r5 == 0) return true;
    }

    if (lmmp_load_acquire(&G.ready_cnt) < cnt) {
        lmmp_mutex_lock(&trialdiv_lock);
        if (lmmp_load_acquire(&G.ready_cnt) < cnt)
            trialdiv_extend_(cnt);
        lmmp_mutex_unlock(&trialdiv_lock);
    }
    const trialdiv_blk* blks = G.storage.data;
    const mp_qlimb_t bn = lmmp_load_acquire(&G.bn);

    mp_qlimb_t un = 0;
    while (un < bn && blks[un].p0 < cnt) ++un;
    const mp_qlimb_t gm_cnt = un ? (mp_qlimb_t)(blks[un - 1].p0 + blks[un - 1].pn) : cnt;
    const trialdiv_gm64* gm = lmmp_trialdiv_gm64_get_(gm_cnt);

    mp_bitcnt_t w = n >> 6;
    mp_bitcnt_t s = n & 63;
    mp_limb_t k0 = k << s;
    mp_limb_t k1 = s ? (k >> (64 - s)) : 0;
    int wbits = w ? (int)lmmp_limb_bits_(w) : 0;

    mp_qlimb_t i = 0;
    if (w >= 20) {
        for (; i + 1 < un; i += 2) {
            const trialdiv_blk* b0 = &blks[i];
            const trialdiv_blk* b1 = &blks[i + 1];
            const mp_limb_t t0 = b0->t, dinv0 = b0->dinv;
            const mp_limb_t t1 = b1->t, dinv1 = b1->dinv;
            mp_limb_t r0 = b0->r2;
            mp_limb_t r1 = b1->r2;
            for (int bit = wbits - 2; bit >= 0; bit--) {
                r0 = mont1_mul(r0, r0, t0, dinv0);
                r1 = mont1_mul(r1, r1, t1, dinv1);
                if ((w >> bit) & 1) {
                    r0 = mont1_mul(r0, b0->r2, t0, dinv0);
                    r1 = mont1_mul(r1, b1->r2, t1, dinv1);
                }
            }
            mp_limb_t rem0 = trialdiv_k2n_finish_(r0, b0, k0, k1, sign);
            mp_limb_t rem1 = trialdiv_k2n_finish_(r1, b1, k0, k1, sign);
            if (trialdiv_blk_hit_(rem0, b0, gm) || trialdiv_blk_hit_(rem1, b1, gm)) return true;
        }
    }
    for (; i < un; ++i) {
        mp_limb_t rem = trialdiv_k2n_blk_rem_(&blks[i], w, wbits, k0, k1, sign);
        if (trialdiv_blk_hit_(rem, &blks[i], gm)) return true;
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
