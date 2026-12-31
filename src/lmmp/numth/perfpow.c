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
#include "impl/mod_1.h"
#include "impl/perfpow.h"
#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "numth/perfpow_internal.h"


#define PERFPOW_MAX_FACTORS 256

/* 记录原数中的幂次，最后统一除以最大幂次来重建底数。 */
typedef struct {
    mp_qlimb_t p[PERFPOW_MAX_FACTORS];
    mp_limb_t e[PERFPOW_MAX_FACTORS];
    unsigned count;
} perfpow_factors;

/**
 * @brief 计算 [cur,cn] * p^e 并写回 cur
 * @param cur 当前余因子缓冲区，输入长 cn，输出覆盖为乘积
 * @param cn 当前余因子的 limb 长度
 * @param p 单 limb 素因子
 * @param e 素因子幂次
 * @param tmp 临时幂缓冲，容量为 cap
 * @param cap 临时幂缓冲容量（至少容纳 p^e 的 lmmp_pow_1_size_ 上界）
 * @return 去除前导零后的乘积 limb 长度
 */
static mp_size_t perfpow_mul_pow1(mp_ptr cur, mp_size_t cn, mp_limb_t p, mp_limb_t e, mp_ptr tmp, mp_size_t cap) {
    mp_size_t pn = lmmp_pow_1_(tmp, cap, p, e);
    TEMP_DECL;
    mp_size_t prod_n = cn + pn;
    mp_ptr prod = TALLOC_TYPE(prod_n, mp_limb_t);
    if (cn >= pn)
        lmmp_mul_(prod, cur, cn, tmp, pn);
    else
        lmmp_mul_(prod, tmp, pn, cur, cn);
    prod_n = perfpow_trim(prod, prod_n);
    lmmp_copy(cur, prod, prod_n);
    TEMP_FREE;
    return prod_n;
}

/**
 * @brief 将已剥离的素因子乘回余因子，重建最大幂次对应的底数
 * @param dst 底数输出缓冲区
 * @param dn 输出底数的实际 limb 长度
 * @param s 完成降幂后的状态
 * @param fac 原数的素因子及重数，每个重数均须能被 s->k 整除
 */
static LMMP_NOINLINE void perfpow_write_root(
    mp_ptr dst, mp_size_t* dn, const perfpow_state* s, const perfpow_factors* fac
) {
    if (fac->count == 0) {
        lmmp_copy(dst, s->cur, s->cn);
        *dn = s->cn;
        return;
    }
    TEMP_DECL;
    mp_size_t work_cap = s->cn + 1;
    for (unsigned i = 0; i < fac->count; ++i) {
        mp_limb_t e_div = fac->e[i] / s->k;
        lmmp_debug_assert(e_div > 0 && fac->e[i] % s->k == 0);
        work_cap += lmmp_pow_1_size_(fac->p[i], e_div) + 3;
    }
    mp_ptr work = TALLOC_TYPE(2 * work_cap, mp_limb_t);
    mp_ptr scratch = work + work_cap;
    lmmp_copy(work, s->cur, s->cn);
    mp_size_t wn = s->cn;
    for (unsigned i = 0; i < fac->count; ++i) {
        mp_limb_t e_div = fac->e[i] / s->k;
        if (fac->p[i] == 2) {
            mp_size_t w_limbs = (mp_size_t)(e_div >> 6);
            unsigned sbits = (unsigned)(e_div & 63);
            if (w_limbs > 0) {
                lmmp_copy(work + w_limbs, work, wn);
                lmmp_zero(work, w_limbs);
                wn += w_limbs;
            }
            if (sbits > 0) {
                mp_limb_t cy = lmmp_shl_(work + w_limbs, work + w_limbs, wn - w_limbs, sbits);
                if (cy != 0)
                    work[wn++] = cy;
            }
        } else {
            wn = perfpow_mul_pow1(work, wn, fac->p[i], e_div, scratch, work_cap);
        }
    }
    lmmp_copy(dst, work, wn);
    *dn = wn;
    TEMP_FREE;
}

/**
 * @brief 在已知重数允许时连续提取平方根
 * @param s 更新余因子、累计幂次 k 和剩余指数约束 g
 * @param root 平方根缓冲区，长度至少为 cn/2+1 个 limb，可为 NULL
 * @note root 为 NULL 时仅判定，首次命中只将 k 加倍，保留原余因子。
 *       求最大幂次时即使不输出底数也需要提供 root。
 */
static void perfpow_extract_squares(perfpow_state* s, mp_ptr root) {
    while (s->cn >= 3 && (s->g & 1) == 0) {
        if (!lmmp_perfsqr_root_(root, s->cur, s->cn)) {
            /* 余因子不是平方，后续只需考虑奇数指数。 */
            if (s->g != 0)
                s->g >>= lmmp_tailing_zeros_(s->g);
            break;
        }
        s->k *= 2;
        if (root == NULL)
            return;
        s->cn = perfpow_trim(root, s->cn / 2 + 1);
        lmmp_copy(s->cur, root, s->cn);
        s->g >>= 1;
    }
}

/**
 * @brief 按试除选项与当前状态确定本次试除的素数上界
 * @param limit 试除请求值（支持 LMMP_PERFPOW_TRIAL_AUTO 与 LMMP_PERFPOW_TRIAL_NONE）
 * @param s 当前降幂状态
 * @return 实际请求的试除上界（不超过 MP_QLIMB_MAX）
 */
static mp_qlimb_t perfpow_trial_bound(mp_hlimb_t limit, const perfpow_state* s) {
    if (limit != LMMP_PERFPOW_TRIAL_AUTO)
        return limit > MP_QLIMB_MAX ? MP_QLIMB_MAX : (mp_qlimb_t)limit;
    if (s->g != 0)
        return 101;
    return s->cn <= 8 ? 223 : 1237;
}

/**
 * @brief 试除小奇素数，用各素因子的重数约束后续可提取的奇数指数
 * @param s 当前降幂状态，进入时已排除偶数指数
 * @param fac 记录原数中各素因子的重数，无需重建底数时可为 NULL
 * @param res 保存当前余因子的试除块余数，余因子变化时清空
 * @param limit 试除上界，支持 LMMP_PERFPOW_TRIAL_AUTO 和 LMMP_PERFPOW_TRIAL_NONE
 * @param bound 已排除的素因子上界，仅在完整处理全部请求块后提高
 */
static void perfpow_trial(
    perfpow_state* s, perfpow_factors* fac, perfpow_residues* res, mp_hlimb_t limit, mp_limb_t* bound
) {
    mp_qlimb_t last = perfpow_trial_bound(limit, s);
    if (last < 3 || *bound >= last)
        return;

    const trialdiv_gm64* gm;
    mp_qlimb_t cnt = lmmp_prime_cnt16_(last);
    mp_qlimb_t un = lmmp_trialdiv_prepare_blocks_(cnt, &res->blks, &gm);
    for (mp_qlimb_t i = 0; i < un; ++i) {
        const trialdiv_blk* b = &res->blks[i];
        mp_limb_t r = lmmp_mod_1_pre_4p_blk_(s->cur, s->cn, b->t, b->cps, b->dinv);
        mp_qlimb_t end = (mp_qlimb_t)(b->p0 + b->pn);
        mp_limb_t hit = 0;
        for (mp_qlimb_t j = b->p0; j < end; ++j)
            hit |= (mp_limb_t)(r * gm[j].inv <= gm[j].bound);
        if (!hit) {
            if (i == res->count && i < PERFPOW_HARVEST_MAX_BLKS) {
                res->rem[i] = r;
                ++res->count;
                res->last_p = prime_short_table[end - 1];
            }
            continue;
        }

        /* 同一块内素数互异，除尽一个素因子不改变其余素数的整除性。 */
        res->count = 0;
        for (mp_qlimb_t j = b->p0; j < end; ++j) {
            if (r * gm[j].inv > gm[j].bound)
                continue;
            if (fac != NULL && fac->count == PERFPOW_MAX_FACTORS)
                return;
            mp_qlimb_t p = prime_short_table[j];
            /* 只剩奇数指数。重数为 1 或 2 时保留当前余因子，供已提取的幂次重建底数。 */
            mp_limb_t cube = (mp_limb_t)p * p * p;
            if (lmmp_mod_1_(s->cur, s->cn, cube) != 0) {
                s->g = 1;
                return;
            }
            mp_limb_t v = lmmp_remove_1_(s->cur, &s->cn, p);
            lmmp_debug_assert(v >= 3);
            if (fac != NULL) {
                fac->p[fac->count] = p;
                fac->e[fac->count++] = v * s->k;
            }
            mp_limb_t odd = v >> lmmp_tailing_zeros_(v);
            s->g = s->g == 0 ? odd : lmmp_gcd_11_(s->g, odd);
            if (s->g == 1 || s->cn <= 2)
                return;
        }
    }
    const trialdiv_blk* b = &res->blks[un - 1];
    *bound = prime_short_table[b->p0 + b->pn - 1];
}

/**
 * @brief 在余因子降至 1 或 2 limb 后结合指数约束 g 完成收尾降幂
 * @param s 当前降幂状态，要求 s->cn <= 2 且 s->g != 1
 * @param write_root 是否需要把调整后的余因子底数写回 s->cur
 * @note 余因子的最大幂次可能大于原数仍允许提取的幂次，仅在需要输出底数时补乘差额。
 */
static void perfpow_finish_small(perfpow_state* s, bool write_root) {
    mp_ptr cur = s->cur;
    if (s->cn == 1 && cur[0] == 1) {
        lmmp_debug_assert(s->g > 0);
        s->k *= s->g;
        return;
    }

    mp_limb_t r;
    mp_limb_t k = s->cn == 1 ? lmmp_perfpow_root_ulong_(&r, cur[0])
                             : lmmp_perfpow_root_2_(&r, cur[0], cur[1]);
    mp_limb_t extra = s->g == 0 ? k : lmmp_gcd_11_(s->g, k);
    s->k *= extra;
    if (!write_root || extra == 1)
        return;
    if (extra == k) {
        cur[0] = r;
        s->cn = 1;
    } else {
        mp_limb_t e = k / extra;
        mp_size_t cap = lmmp_pow_1_size_(r, e) + 3;
        TEMP_DECL;
        mp_ptr tmp = TALLOC_TYPE(cap, mp_limb_t);
        s->cn = lmmp_pow_1_(tmp, cap, r, e);
        lmmp_copy(cur, tmp, s->cn);
        TEMP_FREE;
    }
}

/**
 * @brief 调用 1 或 2 limb 内部入口提取最大幂次，并在需要时写入底数长度
 * @param dst 可选底数输出指针（仅需 1 limb；传 NULL 表示不输出底数）
 * @param dn 底数长度输出指针（dst 非空且命中时写入 1）
 * @param p 输入整数指针
 * @param n 输入 limb 长度（1 或 2）
 * @return 最大幂次 k>=2；非完美幂返回 1
 */
static inline mp_limb_t perfpow_root_small(mp_ptr dst, mp_size_t* dn, mp_srcptr p, mp_size_t n) {
    mp_limb_t k = n == 1 ? lmmp_perfpow_root_ulong_(dst, p[0]) : lmmp_perfpow_root_2_(dst, p[0], p[1]);
    if (k > 1 && dst != NULL)
        *dn = 1;
    return k;
}

mp_limb_t lmmp_perfpow_n_core_(
    mp_ptr dst, mp_size_t* dn,
    mp_srcptr p, mp_size_t n,
    mp_hlimb_t trial_limit,
    mp_limb_t sieved_bound,
    bool find_max
) {
    lmmp_param_assert(p != NULL && n > 0 && p[n - 1] > 0);
    lmmp_param_assert(n > 1 || p[0] > 1);
    lmmp_param_assert(dst == NULL || (find_max && dn != NULL));

    if (n <= 2) {
        mp_limb_t k = perfpow_root_small(find_max ? dst : NULL, dn, p, n);
        return k > 1 ? k : 0;
    }

    mp_size_t zeros = 0;
    while (p[zeros] == 0)
        ++zeros;
    unsigned shift = (unsigned)lmmp_tailing_zeros_(p[zeros]);
    mp_limb_t tz = (mp_limb_t)zeros * LIMB_BITS + shift;
    if (tz == 1)
        return 0;

    TEMP_DECL;
    mp_size_t cn = n - zeros;
    mp_ptr cur = TALLOC_TYPE(cn + 2, mp_limb_t);
    if (shift == 0)
        lmmp_copy(cur, p + zeros, cn);
    else {
        lmmp_shr_(cur, p + zeros, cn, shift);
        cn = perfpow_trim(cur, cn);
    }

    perfpow_state s = {cur, cn, 1, tz};
    perfpow_factors fac;
    fac.count = 0;
    if (tz != 0) {
        fac.p[0] = 2;
        fac.e[0] = tz;
        fac.count = 1;
    }

    /* 只判定时不保存根。求最大幂次时即使 dst == NULL 也要继续对根降幂。 */
    bool write_root = find_max && dst != NULL;
    mp_ptr root = find_max && cn >= 3 ? TALLOC_TYPE(cn / 2 + 2, mp_limb_t) : NULL;
    perfpow_extract_squares(&s, root);
    if (s.cn >= 3 && s.g != 1 && (find_max || s.k == 1)) {
        perfpow_residues res;
        res.count = 0;
        perfpow_trial(&s, write_root ? &fac : NULL, &res, trial_limit, &sieved_bound);
        if (s.cn >= 3 && s.g != 1)
            lmmp_perfpow_odd_(&s, root, &res, sieved_bound);
    }
    if (s.cn <= 2 && s.g != 1)
        perfpow_finish_small(&s, write_root);
    if (write_root && s.k > 1)
        perfpow_write_root(dst, dn, &s, &fac);
    TEMP_FREE;
    return s.k > 1 ? s.k : 0;
}

mp_limb_t lmmp_perfpow_root_(mp_ptr dst, mp_size_t* dn, mp_srcptr p, mp_size_t n, bool find_max) {
    lmmp_param_assert(p != NULL && n > 0 && p[n - 1] > 0);
    lmmp_param_assert(n > 1 || p[0] > 1);
    lmmp_param_assert(dst == NULL || (find_max && dn != NULL));
    if (n <= 2) {
        mp_limb_t k = perfpow_root_small(find_max ? dst : NULL, dn, p, n);
        return k > 1 ? k : 0;
    }
    return lmmp_perfpow_n_core_(dst, dn, p, n, LMMP_PERFPOW_TRIAL_AUTO, 0, find_max);
}
