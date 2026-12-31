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

#include "impl/prime_table.h"
#include "impl/tmp_alloc.h"
#include "impl/trialdiv.h"
#include "prime/prime_ctx_n.h"


/* 清空当前整数的数学事实与结论，保留公共前提与配置 */
static void prime_ctx_clear_current_info_(lmmp_prime_n_ctx_t* ctx) {
    prime_ctx_info_t* cur = &ctx->current;
    cur->result = LMMP_PRIME_UNKNOWN;
    cur->mr_total = 0;
    cur->mr_full = 0;
    cur->n_lo = ctx->np != NULL ? ctx->np[0] : 0;
    cur->sieved_after = 0;
    cur->sieved_through = 0;
    cur->sieved_premise = ctx->common_sieved_proven;
    cur->v2_nm1 = -1;
    cur->is_square = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->two = prime_fact_(2, LMMP_PRIME_TRUTH_UNKNOWN, PRIME_LEVEL_UNKNOWN);
    cur->has_external_facts = false;
    cur->last_dabs = 0;
    cur->last_j = 0;
    cur->sprp2_m1 = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->lucas_std = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->lucas_bfw = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->sprp1_cnt = 0;
}

/* 释放 SSA 变换缓存并使各级计算缓存失效（保留 arena/pp 堆容量供复用） */
static void prime_ctx_invalidate_cache_values_(lmmp_prime_n_ctx_t* ctx) {
    if (ctx->cache.mc_ready) {
        lmmp_mont_free_(&ctx->cache.mc);
        ctx->cache.mc_ready = false;
    }
    ctx->cache.roots = ctx->cache.phase = ctx->cache.group = 0;
}

lmmp_prime_n_ctx_t* lmmp_prime_n_ctx_init_(mp_srcptr np, mp_size_t nn, unsigned flags) {
    if (np == NULL) {
        lmmp_param_assert(nn == 0);
    } else {
        lmmp_param_assert(nn >= 3);
        lmmp_param_assert(np[nn - 1] > 0);
    }
    lmmp_param_assert((flags & ~(unsigned)LMMP_PRIME_CTX_KEEP_PROOF) == 0);

    lmmp_prime_n_ctx_t* ctx = (lmmp_prime_n_ctx_t*)lmmp_alloc(sizeof(lmmp_prime_n_ctx_t));
    memset(ctx, 0, sizeof(*ctx));
    ctx->np = np;
    ctx->nn = nn;
    ctx->flags = flags;
    ctx->effort = LMMP_PRIME_EFFORT_DEFAULT;
    ctx->source = LMMP_PRIME_SOURCE_GENERAL;
    ctx->lucas_mode = LMMP_PRIME_LUCAS_STANDARD;
    prime_ctx_clear_current_info_(ctx);
    return ctx;
}

void lmmp_prime_n_ctx_reset_(lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    prime_ctx_clear_current_info_(ctx);
    prime_ctx_invalidate_cache_values_(ctx);
}

void lmmp_prime_n_ctx_clear_cache_(lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    prime_ctx_invalidate_cache_values_(ctx);
    if (ctx->cache.arena != NULL) {
        lmmp_free(ctx->cache.arena);
        ctx->cache.arena = NULL;
    }
    ctx->cache.cap_limbs = 0;
    ctx->cache.prod = NULL;
    ctx->cache.root_c = ctx->cache.root_g = NULL;
    ctx->cache.d = NULL;
    ctx->cache.u = NULL;
    ctx->cache.bs = NULL;
    ctx->cache.b2 = NULL;
    if (ctx->cache.pp != NULL) {
        lmmp_free(ctx->cache.pp);
        ctx->cache.pp = NULL;
    }
    ctx->cache.pp_cap = 0;
    ctx->cache.nn = 0;
}

void lmmp_prime_n_ctx_free_(lmmp_prime_n_ctx_t* ctx) {
    if (ctx == NULL) return;
    lmmp_prime_n_ctx_clear_cache_(ctx);
    lmmp_free(ctx);
}

void lmmp_prime_n_ctx_set_effort_(lmmp_prime_n_ctx_t* ctx, lmmp_prime_effort_t effort) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)effort <= LMMP_PRIME_EFFORT_THOROUGH);
    ctx->effort = effort;
}

void lmmp_prime_n_ctx_set_source_(lmmp_prime_n_ctx_t* ctx, lmmp_prime_source_t source) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)source <= LMMP_PRIME_SOURCE_UNTRUSTED);
    ctx->source = source;
}

void lmmp_prime_n_ctx_set_lucas_mode_(lmmp_prime_n_ctx_t* ctx, lmmp_prime_lucas_mode_t mode) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)mode <= LMMP_PRIME_LUCAS_BFW);
    ctx->lucas_mode = mode;
}

void lmmp_prime_n_ctx_set_sieved_hint_(lmmp_prime_n_ctx_t* ctx, mp_limb_t bound) {
    lmmp_param_assert(ctx != NULL);
    if (bound > ctx->common_sieved_hint) ctx->common_sieved_hint = bound;
}

void lmmp_prime_n_ctx_set_sieved_proven_(lmmp_prime_n_ctx_t* ctx, mp_limb_t bound) {
    lmmp_param_assert(ctx != NULL);
    if (bound > ctx->common_sieved_proven) ctx->common_sieved_proven = bound;
    if (bound > ctx->current.sieved_premise) ctx->current.sieved_premise = bound;
}

int lmmp_prime_n_ctx_result_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.result;
}

mp_limb_t lmmp_prime_n_ctx_sieved_verified_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_after == 0 ? ctx->current.sieved_through : 0;
}

mp_limb_t lmmp_prime_n_ctx_sieved_premise_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_premise;
}

mp_limb_t lmmp_prime_n_ctx_min_factor_bound_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    const prime_ctx_info_t* cur = &ctx->current;
    if (cur->sieved_premise < cur->sieved_after) return cur->sieved_premise;
    return cur->sieved_through > cur->sieved_premise ? cur->sieved_through : cur->sieved_premise;
}

int lmmp_prime_n_ctx_query_square_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.is_square;
}

int lmmp_prime_n_ctx_query_sprp_1_(const lmmp_prime_n_ctx_t* ctx, mp_limb_t base) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert(base >= 2);
    if (ctx->np) return prime_ctx_infer_(&ctx->current, base, NULL).mr;
    if (base == 2) return ctx->current.two.mr;
    for (mp_qlimb_t i = 0; i < ctx->current.sprp1_cnt; ++i) {
        if (ctx->current.sprp1[i].base == base) {
            return ctx->current.sprp1[i].mr;
        }
    }
    if (ctx->current.two.mr == LMMP_PRIME_TRUTH_YES && LMMP_POW2_Q(base)) {
        return LMMP_PRIME_TRUTH_YES;
    }
    return LMMP_PRIME_TRUTH_UNKNOWN;
}

int lmmp_prime_n_ctx_query_strong_lucas_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.lucas_std;
}

int lmmp_prime_n_ctx_query_bfw_lucas_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.lucas_bfw;
}

mp_ssize_t lmmp_prime_n_ctx_v2_nm1_(const lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.v2_nm1;
}

void prime_ctx_enter_n_(lmmp_prime_n_ctx_t* ctx, mp_srcptr np, mp_size_t nn) {
    if (ctx == NULL) return;
    if (ctx->np != NULL) {
        lmmp_param_assert(ctx->np == np);
        lmmp_param_assert(ctx->nn == nn);
    } else {
        lmmp_prime_n_ctx_reset_(ctx);
        ctx->current.n_lo = np[0];
    }
}

void prime_ctx_record_composite_(lmmp_prime_n_ctx_t* ctx) {
    if (ctx == NULL) return;
    ctx->current.result = LMMP_PRIME_COMPOSITE;
}

void prime_ctx_record_probable_(lmmp_prime_n_ctx_t* ctx, int r1, int rn) {
    if (ctx == NULL) return;
    lmmp_debug_assert(r1 >= 0 && rn >= 0);
    if (ctx->current.result == LMMP_PRIME_UNKNOWN) {
        ctx->current.result = LMMP_PRIME_PROBABLE;
    }
    ctx->current.mr_total += r1 + rn;
    ctx->current.mr_full += rn;
}

void prime_ctx_record_sieved_(lmmp_prime_n_ctx_t* ctx, mp_qlimb_t start_pi, mp_qlimb_t bound) {
    if (ctx == NULL) return;
    prime_ctx_info_t* cur = &ctx->current;
    /* 同一整数的试除目标固定，两个多 limb 入口共用同一段。 */
    lmmp_debug_assert(start_pi >= 1 && start_pi <= PRIME_SHORT_TABLE_SIZE);
    lmmp_debug_assert(cur->sieved_through == 0);
    cur->sieved_after = start_pi == 1 ? 0 : prime_short_table[start_pi - 1];
    cur->sieved_through = bound;
}

bool prime_ctx_trial_n_(lmmp_prime_n_ctx_t* ctx, mp_srcptr np, mp_size_t nn) {
    /* 单轮基底 2 MR 约 O(nn*M(nn))，每块试除约 O(nn)。按成本模型取
       16*nn^2 + 150，从 64 limb 起饱和至 65535。 */
    mp_qlimb_t target = nn >= 64 ? 65535 : (mp_qlimb_t)(16 * nn * nn + 150);
    mp_limb_t eff = prime_ctx_effective_sieved_(ctx);
    if (eff >= target) return false;
    mp_qlimb_t start_pi = eff < 3 ? 1 : lmmp_prime_cnt16_((mp_qlimb_t)eff);
    if (lmmp_trialdiv_range_(np, nn, start_pi, target)) {
        prime_ctx_record_composite_(ctx);
        return true;
    }
    prime_ctx_record_sieved_(ctx, start_pi, target);
    return false;
}

void prime_ctx_record_square_(lmmp_prime_n_ctx_t* ctx, bool is_sq) {
    if (ctx == NULL) return;
    ctx->current.is_square = is_sq ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
}

void prime_ctx_record_v2_nm1_(lmmp_prime_n_ctx_t* ctx, mp_bitcnt_t v2) {
    if (ctx == NULL) return;
    ctx->current.v2_nm1 = (mp_ssize_t)v2;
}

void prime_ctx_record_sprp_1_(lmmp_prime_n_ctx_t* ctx, mp_limb_t base, bool pass) {
    if (ctx == NULL) return;
    prime_ctx_merge_(ctx, prime_fact_(base, pass, PRIME_LEVEL_UNKNOWN));
}

void prime_ctx_record_lucas_(lmmp_prime_n_ctx_t* ctx, int std_ok, int bfw_ok) {
    if (ctx == NULL) return;
    if (std_ok >= 0) {
        ctx->current.lucas_std = std_ok ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
        if (!std_ok) prime_ctx_record_composite_(ctx);
    }
    if (bfw_ok >= 0) {
        ctx->current.lucas_bfw = bfw_ok ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
        if (!bfw_ok) prime_ctx_record_composite_(ctx);
    }
}

void prime_ctx_prepare_n_(lmmp_prime_n_ctx_t* ctx, mp_srcptr np, mp_size_t nn) {
    lmmp_debug_assert(ctx != NULL);
    lmmp_debug_assert(nn > 2);

    prime_ctx_cachen_t* cn = &ctx->cache;
    /* 取得根后各段可能已经换位。同一整数重入不能再按固定偏移覆盖它们。 */
    if (cn->nn == nn && cn->mc_ready) return;
    prime_ctx_invalidate_cache_values_(ctx);
    cn->nn = nn;
    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_size_t need = mn + 8 * nn;
    if (need > cn->cap_limbs) {
        cn->arena = (mp_ptr)lmmp_realloc(cn->arena, lmmp_alloc_bytes(need, sizeof(mp_limb_t)));
        cn->cap_limbs = need;
    }
    cn->prod = cn->arena + mn;
    cn->d = cn->prod + 2 * nn;
    cn->u = cn->d + nn;
    cn->bs = cn->u + nn;
    cn->b2 = cn->bs + nn;
    cn->root_c = cn->b2 + nn;
    cn->root_g = cn->root_c + nn;
    lmmp_mont_init_(&cn->mc, np, nn, cn->arena, 1, cn->prod);
    cn->mc_ready = true;
    ipn_sdiv_init_(&cn->sd, np, nn);

    /* 奇数减一不借位，t>=1 故 n>>t 与 (n-1)>>t 相等。 */
    mp_size_t z = 0;
    mp_limb_t lo = np[0] - 1;
    while (!lo) lo = np[++z];
    cn->t = (mp_bitcnt_t)z * LIMB_BITS + lmmp_tailing_zeros_(lo);
    cn->dn = nn - z;
    lmmp_shr_(cn->d, np + z, cn->dn, cn->t % LIMB_BITS);
    while (!cn->d[cn->dn - 1]) --cn->dn;
    cn->dbits = (cn->dn - 1) * LIMB_BITS + lmmp_limb_bits_(cn->d[cn->dn - 1]);
    prime_ctx_record_v2_nm1_(ctx, cn->t);
}

mp_ptr prime_ctx_ensure_pp_(lmmp_prime_n_ctx_t* ctx, mp_size_t ppn) {
    lmmp_debug_assert(ctx != NULL);
    prime_ctx_cachen_t* cn = &ctx->cache;
    if (ppn > cn->pp_cap) {
        cn->pp = (mp_ptr)lmmp_realloc(cn->pp, lmmp_alloc_bytes(ppn, sizeof(mp_limb_t)));
        cn->pp_cap = ppn;
    }
    return cn->pp;
}

int lmmp_prove_prime_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_n_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 2);
    lmmp_param_assert(np[nn - 1] > 0);

    prime_ctx_enter_n_(ctx, np, nn);
    if ((np[0] & 1) == 0) {
        prime_ctx_record_composite_(ctx);
        return LMMP_PRIME_COMPOSITE;
    }
    if (ctx != NULL) {
        if (ctx->current.result == LMMP_PRIME_COMPOSITE) return LMMP_PRIME_COMPOSITE;
        if (ctx->current.result == LMMP_PRIME_PROVEN) return LMMP_PRIME_PROVEN;
    }

    if (prime_ctx_trial_n_(ctx, np, nn)) return LMMP_PRIME_COMPOSITE;

    /* 基底 2 单项通过时，与旧根不相容仍可证明合数。 */
    if (!lmmp_ipn_sprp_1_entered_(np, nn, 2, ctx) ||
        (ctx && ctx->current.result == LMMP_PRIME_COMPOSITE))
        return LMMP_PRIME_COMPOSITE;

    return LMMP_PRIME_UNKNOWN;
}
