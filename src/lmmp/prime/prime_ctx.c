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

#include "prime/prime_ctx.h"
#include "impl/prime_table.h"
#include "impl/trialdiv.h"


/* 清空当前整数的数学事实与结论，保留公共前提与配置 */
static void prime_ctx_clear_current_info_(lmmp_prime_ctx_t* ctx) {
    prime_ctx_info_t* cur = &ctx->current;
    cur->result = LMMP_PRIME_UNKNOWN;
    cur->has_probable = false;
    cur->prob_effort = LMMP_PRIME_EFFORT_FAST;
    cur->prob_source = LMMP_PRIME_SOURCE_GENERAL;
    cur->uses_grh = false;
    cur->n_gt_u64 = (ctx->nn >= 2);
    cur->n_lo = (ctx->np != NULL && ctx->nn == 1) ? ctx->np[0] : 0;
    cur->sieved_verified = 0;
    cur->sieved_premise = ctx->common_sieved_proven;
    cur->v2_nm1 = -1;
    cur->is_square = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->sprp2 = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->sprp2_m1 = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->lucas_std = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->lucas_bfw = LMMP_PRIME_TRUTH_UNKNOWN;
    cur->sprp1_cnt = 0;
}

/* 释放 FFT 变换缓存并使各级计算缓存失效（保留 arena/pp 堆容量供复用） */
static void prime_ctx_invalidate_cache_values_(lmmp_prime_ctx_t* ctx) {
    if (ctx->cache.cn.mc_ready) {
        lmmp_mont_free_(&ctx->cache.cn.mc);
        ctx->cache.cn.mc_ready = false;
    }
    ctx->cache.cn.sdiv_ready = false;
    ctx->cache.cn.nm1_ready = false;
    ctx->cache.tier = 0;
}

lmmp_prime_ctx_t* lmmp_prime_ctx_init_(mp_srcptr np, mp_size_t nn, unsigned flags) {
    if (np == NULL) {
        lmmp_param_assert(nn == 0);
    } else {
        lmmp_param_assert(nn > 0);
        if (nn > 1) lmmp_param_assert(np[nn - 1] > 0);
    }
    lmmp_param_assert((flags & ~(unsigned)LMMP_PRIME_CTX_KEEP_PROOF) == 0);

    lmmp_prime_ctx_t* ctx = (lmmp_prime_ctx_t*)lmmp_alloc(sizeof(lmmp_prime_ctx_t));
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

void lmmp_prime_ctx_reset_(lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    prime_ctx_clear_current_info_(ctx);
    prime_ctx_invalidate_cache_values_(ctx);
}

void lmmp_prime_ctx_clear_cache_(lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    prime_ctx_invalidate_cache_values_(ctx);
    if (ctx->cache.cn.arena != NULL) {
        lmmp_free(ctx->cache.cn.arena);
        ctx->cache.cn.arena = NULL;
    }
    ctx->cache.cn.cap_limbs = 0;
    ctx->cache.cn.prod = NULL;
    ctx->cache.cn.nm1 = NULL;
    ctx->cache.cn.d = NULL;
    ctx->cache.cn.u = NULL;
    ctx->cache.cn.bs = NULL;
    ctx->cache.cn.b2 = NULL;
    if (ctx->cache.cn.pp != NULL) {
        lmmp_free(ctx->cache.cn.pp);
        ctx->cache.cn.pp = NULL;
    }
    ctx->cache.cn.pp_cap = 0;
    ctx->cache.cn.nn = 0;
}

void lmmp_prime_ctx_free_(lmmp_prime_ctx_t* ctx) {
    if (ctx == NULL) return;
    lmmp_prime_ctx_clear_cache_(ctx);
    lmmp_free(ctx);
}

void lmmp_prime_ctx_set_effort_(lmmp_prime_ctx_t* ctx, lmmp_prime_effort_t effort) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)effort <= LMMP_PRIME_EFFORT_THOROUGH);
    ctx->effort = effort;
}

void lmmp_prime_ctx_set_source_(lmmp_prime_ctx_t* ctx, lmmp_prime_source_t source) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)source <= LMMP_PRIME_SOURCE_UNTRUSTED);
    ctx->source = source;
}

void lmmp_prime_ctx_set_lucas_mode_(lmmp_prime_ctx_t* ctx, lmmp_prime_lucas_mode_t mode) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert((unsigned)mode <= LMMP_PRIME_LUCAS_BFW);
    ctx->lucas_mode = mode;
}

void lmmp_prime_ctx_set_sieved_hint_(lmmp_prime_ctx_t* ctx, mp_limb_t bound) {
    lmmp_param_assert(ctx != NULL);
    if (bound > ctx->common_sieved_hint) ctx->common_sieved_hint = bound;
}

void lmmp_prime_ctx_set_sieved_proven_(lmmp_prime_ctx_t* ctx, mp_limb_t bound) {
    lmmp_param_assert(ctx != NULL);
    if (bound > ctx->common_sieved_proven) ctx->common_sieved_proven = bound;
    if (bound > ctx->current.sieved_premise) ctx->current.sieved_premise = bound;
}

int lmmp_prime_ctx_result_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.result;
}

bool lmmp_prime_ctx_uses_grh_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.uses_grh;
}

mp_limb_t lmmp_prime_ctx_sieved_verified_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_verified;
}

mp_limb_t lmmp_prime_ctx_sieved_premise_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_premise;
}

mp_limb_t lmmp_prime_ctx_min_factor_bound_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.sieved_verified >= ctx->current.sieved_premise
         ? ctx->current.sieved_verified
         : ctx->current.sieved_premise;
}

int lmmp_prime_ctx_query_square_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.is_square;
}

int lmmp_prime_ctx_query_sprp_1_(const lmmp_prime_ctx_t* ctx, mp_limb_t base) {
    lmmp_param_assert(ctx != NULL);
    lmmp_param_assert(base >= 2);
    if (base == 2) return ctx->current.sprp2;
    for (mp_qlimb_t i = 0; i < ctx->current.sprp1_cnt; ++i) {
        if (ctx->current.sprp1[i].base == base) {
            return ctx->current.sprp1[i].pass ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
        }
    }
    if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_YES && LMMP_POW2_Q(base)) {
        if (ctx->current.n_gt_u64 || (ctx->current.n_lo > 3 && base <= ctx->current.n_lo - 2)) {
            return LMMP_PRIME_TRUTH_YES;
        }
    }
    return LMMP_PRIME_TRUTH_UNKNOWN;
}

int lmmp_prime_ctx_query_strong_lucas_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.lucas_std;
}

int lmmp_prime_ctx_query_bfw_lucas_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.lucas_bfw;
}

mp_ssize_t lmmp_prime_ctx_v2_nm1_(const lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(ctx != NULL);
    return ctx->current.v2_nm1;
}

void prime_ctx_enter_1_(lmmp_prime_ctx_t* ctx, mp_limb_t n) {
    if (ctx == NULL) return;
    if (ctx->np != NULL) {
        lmmp_param_assert(ctx->nn == 1);
        lmmp_param_assert(ctx->np[0] == n);
    } else {
        lmmp_prime_ctx_reset_(ctx);
        ctx->current.n_gt_u64 = false;
        ctx->current.n_lo = n;
    }
}

void prime_ctx_enter_2_(lmmp_prime_ctx_t* ctx, mp_limb_t lo, mp_limb_t hi) {
    if (ctx == NULL) return;
    if (ctx->np != NULL) {
        lmmp_param_assert(ctx->nn == 2);
        lmmp_param_assert(ctx->np[0] == lo);
        lmmp_param_assert(ctx->np[1] == hi);
    } else {
        lmmp_prime_ctx_reset_(ctx);
        ctx->current.n_gt_u64 = true;
        ctx->current.n_lo = lo;
    }
}

void prime_ctx_enter_n_(lmmp_prime_ctx_t* ctx, mp_srcptr np, mp_size_t nn) {
    if (ctx == NULL) return;
    if (ctx->np != NULL) {
        lmmp_param_assert(ctx->np == np);
        lmmp_param_assert(ctx->nn == nn);
    } else {
        lmmp_prime_ctx_reset_(ctx);
        ctx->current.n_gt_u64 = true;
        ctx->current.n_lo = np[0];
    }
}

void prime_ctx_record_composite_(lmmp_prime_ctx_t* ctx) {
    if (ctx == NULL) return;
    ctx->current.result = LMMP_PRIME_COMPOSITE;
    ctx->current.uses_grh = false;
}

void prime_ctx_record_proven_(lmmp_prime_ctx_t* ctx, bool used_grh) {
    if (ctx == NULL) return;
    if (ctx->current.result == LMMP_PRIME_PROVEN && !ctx->current.uses_grh) return;
    ctx->current.result = LMMP_PRIME_PROVEN;
    ctx->current.uses_grh = used_grh;
}

void prime_ctx_record_probable_(
    lmmp_prime_ctx_t* ctx, lmmp_prime_effort_t effort, lmmp_prime_source_t source
) {
    if (ctx == NULL) return;
    if (ctx->current.result == LMMP_PRIME_UNKNOWN) {
        ctx->current.result = LMMP_PRIME_PROBABLE;
    }
    if (!ctx->current.has_probable) {
        ctx->current.has_probable = true;
        ctx->current.prob_effort = effort;
        ctx->current.prob_source = source;
    } else {
        if (effort > ctx->current.prob_effort) ctx->current.prob_effort = effort;
        if (source > ctx->current.prob_source) ctx->current.prob_source = source;
    }
}

void prime_ctx_record_sieved_verified_(lmmp_prime_ctx_t* ctx, mp_limb_t bound) {
    if (ctx == NULL) return;
    if (bound > ctx->current.sieved_verified) ctx->current.sieved_verified = bound;
}

void prime_ctx_record_square_(lmmp_prime_ctx_t* ctx, bool is_sq) {
    if (ctx == NULL) return;
    ctx->current.is_square = is_sq ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
}

void prime_ctx_record_v2_nm1_(lmmp_prime_ctx_t* ctx, mp_bitcnt_t v2) {
    if (ctx == NULL) return;
    ctx->current.v2_nm1 = (mp_ssize_t)v2;
}

void prime_ctx_record_sprp2_(lmmp_prime_ctx_t* ctx, bool pass, int m1) {
    if (ctx == NULL) return;
    ctx->current.sprp2 = pass ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
    if (m1 >= 0) {
        ctx->current.sprp2_m1 = m1 ? LMMP_PRIME_TRUTH_YES : LMMP_PRIME_TRUTH_NO;
    }
    if (!pass) prime_ctx_record_composite_(ctx);
}

void prime_ctx_record_sprp_1_(lmmp_prime_ctx_t* ctx, mp_limb_t base, bool pass) {
    if (ctx == NULL) return;
    if (base == 2) {
        prime_ctx_record_sprp2_(ctx, pass, -1);
        return;
    }
    for (mp_qlimb_t i = 0; i < ctx->current.sprp1_cnt; ++i) {
        if (ctx->current.sprp1[i].base == base) {
            ctx->current.sprp1[i].pass = pass ? 1 : 0;
            if (!pass) prime_ctx_record_composite_(ctx);
            return;
        }
    }
    if (ctx->current.sprp1_cnt < PRIME_CTX_SPRP1_CAP) {
        ctx->current.sprp1[ctx->current.sprp1_cnt].base = base;
        ctx->current.sprp1[ctx->current.sprp1_cnt].pass = pass ? 1 : 0;
        ctx->current.sprp1_cnt++;
    }
    if (!pass) prime_ctx_record_composite_(ctx);
}

void prime_ctx_record_lucas_(lmmp_prime_ctx_t* ctx, int std_ok, int bfw_ok) {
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

void prime_ctx_prepare_n_(lmmp_prime_ctx_t* ctx, mp_srcptr np, mp_size_t nn) {
    lmmp_debug_assert(ctx != NULL);
    lmmp_debug_assert(nn > 2);

    prime_ctx_cachen_t* cn = &ctx->cache.cn;
    if (ctx->cache.tier != 3 || cn->nn != nn) {
        if (cn->mc_ready) {
            lmmp_mont_free_(&cn->mc);
            cn->mc_ready = false;
        }
        cn->sdiv_ready = false;
        cn->nm1_ready = false;
        cn->nn = nn;
    }

    mp_size_t mn = lmmp_mont_need_(nn, 1);
    mp_size_t need = mn + 8 * nn;
    if (need > cn->cap_limbs) {
        if (cn->mc_ready) {
            lmmp_mont_free_(&cn->mc);
            cn->mc_ready = false;
        }
        cn->arena = (mp_ptr)lmmp_realloc(cn->arena, (size_t)need * sizeof(mp_limb_t));
        cn->cap_limbs = need;
    }

    cn->prod = cn->arena + mn;
    cn->nm1 = cn->prod + 2 * nn;
    cn->d = cn->nm1 + nn;
    cn->u = cn->d + nn;
    cn->bs = cn->u + nn;
    cn->b2 = cn->bs + nn;

    if (!cn->mc_ready) {
        lmmp_mont_init_(&cn->mc, np, nn, cn->arena, 1, cn->prod);
        cn->mc_ready = true;
    }
    if (!cn->sdiv_ready) {
        ipn_sdiv_init_(&cn->sd, np, nn);
        cn->sdiv_ready = true;
    }
    if (!cn->nm1_ready) {
        lmmp_copy(cn->nm1, np, nn);
        lmmp_dec(cn->nm1);
        mp_size_t z = 0;
        while (cn->nm1[z] == 0) z++;
        mp_bitcnt_t t = (mp_bitcnt_t)z * LIMB_BITS + lmmp_tailing_zeros_(cn->nm1[z]);
        mp_size_t dn = nn - z;
        while (dn > 0 && cn->nm1[z + dn - 1] == 0) dn--;
        lmmp_shr_(cn->d, cn->nm1 + z, dn, t % LIMB_BITS);
        while (dn > 0 && cn->d[dn - 1] == 0) dn--;
        cn->t = t;
        cn->dn = dn;
        cn->dbits = (mp_bitcnt_t)(dn - 1) * LIMB_BITS + lmmp_limb_bits_(cn->d[dn - 1]);
        cn->nm1_ready = true;
        prime_ctx_record_v2_nm1_(ctx, t);
    }
    ctx->cache.tier = 3;
}

mp_ptr prime_ctx_ensure_pp_(lmmp_prime_ctx_t* ctx, mp_size_t ppn) {
    lmmp_debug_assert(ctx != NULL);
    prime_ctx_cachen_t* cn = &ctx->cache.cn;
    if (ppn > cn->pp_cap) {
        cn->pp = (mp_ptr)lmmp_realloc(cn->pp, (size_t)ppn * sizeof(mp_limb_t));
        cn->pp_cap = ppn;
    }
    return cn->pp;
}

void prime_ctx_prepare_1_(lmmp_prime_ctx_t* ctx, mp_limb_t n) {
    lmmp_debug_assert(ctx != NULL);
    if (ctx->cache.tier == 1 && ctx->cache.c1.n == n) return;
    if (ctx->cache.cn.mc_ready) {
        lmmp_mont_free_(&ctx->cache.cn.mc);
        ctx->cache.cn.mc_ready = false;
    }
    prime_ctx_cache1_t* c1 = &ctx->cache.c1;
    c1->n = n;
    c1->ninv = lmmp_binvert_ulong_(n);
#if defined(LMMP_ASM_X64) && (defined(__GNUC__) || defined(__clang__))
    _udiv128by64to64_(1, 0, n, &c1->one);
    _udiv128by64to64_(c1->one, 0, n, &c1->R2);
#else
    c1->R2 = mont1_R2(n);
    c1->one = mont1_redc(c1->R2, n, c1->ninv);
#endif
    c1->m1 = n - c1->one;
    ctz_shr_u64(c1->d, n - 1, c1->t);
    c1->ebits = lmmp_limb_bits_(c1->d);
    c1->loose = (n < ((mp_limb_t)1 << 62));
    ctx->cache.tier = 1;
    prime_ctx_record_v2_nm1_(ctx, c1->t);
}

void prime_ctx_prepare_2_(lmmp_prime_ctx_t* ctx, mp_limb_t lo, mp_limb_t hi) {
    lmmp_debug_assert(ctx != NULL);
    u128 n = ((u128)hi << 64) | lo;
    if (ctx->cache.tier == 2 && ctx->cache.c2.n == n) return;
    if (ctx->cache.cn.mc_ready) {
        lmmp_mont_free_(&ctx->cache.cn.mc);
        ctx->cache.cn.mc_ready = false;
    }
    prime_ctx_cache2_t* c2 = &ctx->cache.c2;
    c2->n = n;
    lmmp_ip2_mont_preinv_(&c2->ninv, &c2->R2, n);
    c2->one = ip2_mont_to_mont1_(1, c2->R2, n, c2->ninv);
    c2->m1 = ip2_mont_to_mont2_(n - 1, c2->R2, n, c2->ninv);
    c2->d = ip2_factor_2adic_(n - 1, &c2->t);
    c2->ebits = ip2_bitlen_(c2->d);
    ctx->cache.tier = 2;
    prime_ctx_record_v2_nm1_(ctx, (mp_bitcnt_t)c2->t);
}

int lmmp_prove_prime_n_(mp_srcptr np, mp_size_t nn, lmmp_prime_ctx_t* ctx) {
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

    mp_limb_t u = (mp_limb_t)(nn > 65535 ? 65535 : nn);
    mp_limb_t tb = u * u * 16 + 150;
    mp_qlimb_t target = (mp_qlimb_t)(tb > 65535 ? 65535 : tb);
    mp_limb_t eff = prime_ctx_effective_sieved_(ctx);
    if (eff < target) {
        mp_qlimb_t start_pi = (eff < 3) ? 1 : lmmp_prime_cnt16_((mp_qlimb_t)eff);
        if (lmmp_trialdiv_range_(np, nn, start_pi, target)) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        prime_ctx_record_sieved_verified_(ctx, target);
    }

    if (ctx == NULL || ctx->current.sprp2 == LMMP_PRIME_TRUTH_UNKNOWN) {
        if (!lmmp_ipn_sprp_1_entered_(np, nn, 2, ctx)) {
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
    } else if (ctx->current.sprp2 == LMMP_PRIME_TRUTH_NO) {
        prime_ctx_record_composite_(ctx);
        return LMMP_PRIME_COMPOSITE;
    }

    return LMMP_PRIME_UNKNOWN;
}

int lmmp_prob_prime_(mp_srcptr np, mp_size_t nn, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 0);
    if (nn > 1) lmmp_param_assert(np[nn - 1] > 0);

    if (nn == 1) {
        return lmmp_is_prime_ulong_ctx_(np[0], ctx) ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    if (nn == 2) {
        return lmmp_prob_prime_2_(np[0], np[1], ctx);
    }
    return lmmp_prob_prime_n_(np, nn, ctx);
}

int lmmp_prove_prime_(mp_srcptr np, mp_size_t nn, lmmp_prime_ctx_t* ctx) {
    lmmp_param_assert(np != NULL);
    lmmp_param_assert(nn > 0);
    if (nn > 1) lmmp_param_assert(np[nn - 1] > 0);

    if (nn == 1) {
        return lmmp_is_prime_ulong_ctx_(np[0], ctx) ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    if (nn == 2) {
        if ((np[0] & 1) == 0) {
            prime_ctx_enter_2_(ctx, np[0], np[1]);
            prime_ctx_record_composite_(ctx);
            return LMMP_PRIME_COMPOSITE;
        }
        return lmmp_is_prime_2_(np[0], np[1], ctx) ? LMMP_PRIME_PROVEN : LMMP_PRIME_COMPOSITE;
    }
    return lmmp_prove_prime_n_(np, nn, ctx);
}
