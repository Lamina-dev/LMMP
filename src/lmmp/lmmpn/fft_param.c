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

#include <math.h>

#include "impl/fft_ssa.h"
#include "impl/inlines.h"
#include "impl/longlong.h"
#include "mparam.h"

/*
    SSA 选参模型（Model S）。K = 2^k，lenw 为扩展系数的 limb 数，
    T = MUL_FFT_MODF_THRESHOLD。FFT_SSA_B 为每个系数的附加开销（折合 limb），
    半位旋转的附加开销按蝶形遍数计。

    W_leaf(lenw) = FFT_SSA_LAMBDA * lenw * sqrt(lenw)
    W_pt(lenw)   = lenw < T ? W_leaf(lenw) : max(W_leaf(T - 1), W_F(lenw))
    W            = K * ((k + C0 + half * C_half) * (lenw + FFT_SSA_B) + W_pt(lenw))

    W_F(lenw) 为普通费马变换的最小候选代价。双域共用半模长 h，代价为两域之和。
    h < n 时另需补算低 t = 2*(n - h) 个 limb。短补偿按 C_comp * t * sqrt(t)
    估价，长补偿按标准半模长的双域代价估价。代价相等时保留先枚举的候选。
*/

#define FFT_SSA_C0   2.0
#define FFT_SSA_HALF 1.25
#define FFT_SSA_COMP 1.75

enum {
    FFT_CACHE_BITS = 6,
    FFT_CACHE_SIZE = 1 << FFT_CACHE_BITS
};

/**
 * @brief 单次双域选参内使用的直接映射求解缓存
 */
typedef struct {
    mp_size_t rn[FFT_CACHE_SIZE];   /* 缓存键：目标模长（limb），0 表示空项 */
    mp_size_t k[FFT_CACHE_SIZE];    /* 对应的最优 FFT 层数 k */
    double    cost[FFT_CACHE_SIZE]; /* 对应的普通费马最小估计代价 */
} fft_cache_t;

/**
 * @brief 双域候选规格与其综合估计代价
 */
typedef struct {
    lmmp_fft_spec_t m;    /* 梅森域规格 */
    lmmp_fft_spec_t f;    /* 费马域规格 */
    double          cost; /* 两域代价与缩短补偿代价之和 */
} fft_choice_t;

static void fft_spec(lmmp_fft_spec_t* s, mp_size_t rn, mp_size_t k, int fermat, int half) {
    mp_size_t sh = k - LOG2_LIMB_BITS;
    lmmp_debug_assert(!(rn & (((mp_size_t)1 << sh) - 1)));
    mp_size_t M = rn >> sh;
    mp_size_t grain = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << (k - 1 + fermat - half));
    mp_size_t n_bits = (2 * M + k + 2 * fermat + grain - 1) & ~(grain - 1);
    *s = (lmmp_fft_spec_t){rn, k, M, n_bits, n_bits / LIMB_BITS, 0};
}

static inline double fft_leaf_cost(mp_size_t lenw) {
    return FFT_SSA_LAMBDA * (double)lenw * sqrtf((float)lenw);
}

static inline fft_cache_t* fft_cache_init(fft_cache_t* cache, mp_size_t n) {
    if (n < (mp_size_t)MUL_FFT_MODF_THRESHOLD * (LIMB_BITS / 2))
        return NULL;
    memset(cache->rn, 0, sizeof(cache->rn));
    return cache;
}

static double fft_solve_fermat(fft_cache_t* cache, mp_size_t n, mp_size_t* out_k);

static inline double fft_lookup(fft_cache_t* cache, mp_size_t n, mp_size_t* out_k) {
    if (!cache)
        return fft_solve_fermat(NULL, n, out_k);
    mp_size_t i = (n * 0x9e3779b97f4a7c15ULL) >> (LIMB_BITS - FFT_CACHE_BITS);
    if (cache->rn[i] == n) {
        *out_k = cache->k[i];
        return cache->cost[i];
    }
    double cost = fft_solve_fermat(cache, n, out_k);
    cache->rn[i] = n;
    cache->k[i] = *out_k;
    cache->cost[i] = cost;
    return cost;
}

static inline double fft_point_cost(fft_cache_t* cache, mp_size_t lenw) {
    if (lenw < MUL_FFT_MODF_THRESHOLD)
        return fft_leaf_cost(lenw);
    mp_size_t k;
    double cost = fft_lookup(cache, lenw, &k);
    double floor_w = fft_leaf_cost(MUL_FFT_MODF_THRESHOLD - 1);
    return cost < floor_w ? floor_w : cost;
}

static double fft_solve_fermat(fft_cache_t* cache, mp_size_t n, mp_size_t* out_k) {
    mp_size_t best_k = LOG2_LIMB_BITS;
    double best_w = INFINITY;

    mp_size_t k_lo = LOG2_LIMB_BITS;
    mp_size_t k_hi = 52;
    if (n > ((mp_size_t)1 << 18)) {
        mp_size_t l2 = (mp_size_t)(LIMB_BITS - 1 - lmmp_leading_zeros_(n));
        mp_size_t k_mid = (l2 + LOG2_LIMB_BITS) >> 1;
        k_lo = k_mid > LOG2_LIMB_BITS + 5 ? k_mid - 5 : LOG2_LIMB_BITS;
        k_hi = k_mid + 5 < 52 ? k_mid + 5 : 52;
    }

    for (mp_size_t k = k_lo; k <= k_hi; ++k) {
        mp_size_t sh = k - LOG2_LIMB_BITS;
        mp_size_t M = ((n - 1) >> sh) + 1;
        mp_size_t rn_a = M << sh;
        mp_size_t grain = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << k);
        mp_size_t n_bits = (2 * M + k + 2 + grain - 1) & ~(grain - 1);
        mp_size_t lenw = n_bits >> LOG2_LIMB_BITS;
        if (lenw >= rn_a) {
            if (best_w < INFINITY && k > best_k + 2)
                break;
            continue;
        }
        double scale = (double)((mp_size_t)1 << k);
        double w_xfm = (k + FFT_SSA_C0) * ((double)lenw + FFT_SSA_B);
        double lower = lenw < MUL_FFT_MODF_THRESHOLD ? 0.0 : fft_leaf_cost(MUL_FFT_MODF_THRESHOLD - 1);
        if (scale * (w_xfm + lower) >= best_w)
            continue;
        double cost = scale * (w_xfm + fft_point_cost(cache, lenw));
        if (cost < best_w) {
            best_w = cost;
            best_k = k;
        }
    }

    if (best_w == INFINITY) {
        mp_size_t n_bits = (2 * n + LOG2_LIMB_BITS + 2 + LIMB_BITS - 1) & ~(LIMB_BITS - 1);
        mp_size_t lenw = n_bits >> LOG2_LIMB_BITS;
        double w_xfm = (best_k + FFT_SSA_C0) * ((double)lenw + FFT_SSA_B);
        best_w = (double)((mp_size_t)1 << best_k) * (w_xfm + fft_leaf_cost(lenw));
    }
    *out_k = best_k;
    return best_w;
}

static inline mp_size_t fft_best_k(fft_cache_t* cache, mp_size_t n) {
    mp_size_t k;
    fft_lookup(cache, n, &k);
    return k;
}

mp_size_t lmmp_fft_best_k_(mp_size_t n) {
    lmmp_param_assert(n > 0);
    return fft_best_k(NULL, n);
}

static inline mp_size_t fft_round(mp_size_t n, mp_size_t k) {
    lmmp_debug_assert(k >= LOG2_LIMB_BITS);
    k -= LOG2_LIMB_BITS;
    return (((n - 1) >> k) + 1) << k;
}

mp_size_t lmmp_fft_next_size_(mp_size_t n) {
    lmmp_param_assert(n > 0);
    return fft_round(n, fft_best_k(NULL, n));
}

void lmmp_fft_level_(lmmp_fft_spec_t* s, mp_size_t rn, int fermat) {
    lmmp_param_assert(s != NULL && rn > 0);
    fft_spec(s, rn, fft_best_k(NULL, rn), fermat, 0);
}

static mp_size_t fft_recurse_limbs(fft_cache_t* cache, mp_size_t rn, int sqr) {
    mp_size_t total = 0;
    while (rn >= MUL_FFT_MODF_THRESHOLD) {
        lmmp_fft_spec_t s;
        fft_spec(&s, rn, fft_best_k(cache, rn), 1, 0);
        lmmp_debug_assert(s.lenw < rn);
        mp_size_t nlen = s.lenw + 1;
        total += ((nlen + 1) << (s.k + !sqr)) + nlen;
        rn = s.lenw;
    }
    return total + 2 * (rn + 1);
}

mp_size_t lmmp_fft_recurse_limbs_(mp_size_t rn, int sqr) {
    lmmp_param_assert(rn > 0);
    return fft_recurse_limbs(NULL, rn, sqr);
}

void lmmp_fft_default_(lmmp_fft_spec_t* s, mp_size_t rn, int fermat, int sqr) {
    lmmp_param_assert(s != NULL && rn > 0);
    lmmp_fft_level_(s, rn, fermat);
    s->rec_limbs = lmmp_fft_recurse_limbs_(s->lenw, sqr);
}

static int fft_feasible(fft_cache_t* cache, mp_size_t rn) {
    while (rn >= MUL_FFT_MODF_THRESHOLD) {
        lmmp_fft_spec_t child;
        mp_size_t k = fft_best_k(cache, rn);
        if (fft_round(rn, k) != rn)
            return 0;
        fft_spec(&child, rn, k, 1, 0);
        if (child.lenw >= rn)
            return 0;
        rn = child.lenw;
    }
    return 1;
}

static double fft_spec_cost_scaled(
          fft_cache_t*         cache,
    const lmmp_fft_spec_t*         s,
          int                 fermat,
          double           xfm_scale,
          double            pt_scale
) {
    mp_size_t grain_ord = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << (s->k - 1 + fermat));
    int is_half = (s->n_bits & (grain_ord - 1)) != 0;
    double passes = (s->k + FFT_SSA_C0 + (is_half ? FFT_SSA_HALF : 0.0)) * xfm_scale;
    double w_xfm = passes * ((double)s->lenw + FFT_SSA_B);
    return (double)((mp_size_t)1 << s->k) * (w_xfm + pt_scale * fft_point_cost(cache, s->lenw));
}

static double fft_spec_cost(fft_cache_t* cache, const lmmp_fft_spec_t* s, int fermat) {
    return fft_spec_cost_scaled(cache, s, fermat, 1.0, 1.0);
}

static void fft_pair(fft_choice_t* pair, mp_size_t h, mp_size_t k) {
    fft_spec(&pair->m, h, k, 0, 0);
    fft_spec(&pair->f, h, k, 1, 0);
}

static double fft_pair_cost(fft_cache_t* cache, const fft_choice_t* pair) {
    return fft_spec_cost(cache, &pair->m, 0) + fft_spec_cost(cache, &pair->f, 1);
}

static double fft_comp_cost(fft_cache_t* cache, mp_size_t t) {
    if (t == 0)
        return 0.0;
    if (t < MULLO_DC_THRESHOLD)
        return FFT_SSA_COMP * (double)t * sqrtf((float)t);

    fft_choice_t pair;
    mp_size_t k = fft_best_k(cache, t);
    mp_size_t h_comp = fft_round(t, k);
    fft_pair(&pair, h_comp, h_comp == t ? k : fft_best_k(cache, h_comp));
    return fft_pair_cost(cache, &pair);
}

/*
    令 K = 2^k，L = na + nb，n = ceil(L / 2)。对齐到 j*K 比特时，费马域最多容纳
    M = j*K/2 - ceil((k+2)/2) 比特，此时梅森域也落在同一档。
    半模长 h = M*K/LIMB_BITS = j*period - guard (limb)。
    对 k0 - 1 至 k0 + 1 的每个 k，取严格小于 n 的最近档尾 h。
    令 t = L - 2*h。补偿工作区要求 t <= nb 且 3*t <= h（等长时等价于 d <= n/7）。
*/
static void fft_initial(fft_cache_t* cache, fft_choice_t* best, mp_size_t L, mp_size_t nb, mp_size_t k0) {
    mp_size_t n = (L + 1) >> 1;
    mp_size_t h0 = fft_round(n, k0);
    fft_pair(best, h0, h0 == n ? k0 : fft_best_k(cache, h0));
    best->cost = fft_pair_cost(cache, best);

    mp_size_t k_lo = k0 > LOG2_LIMB_BITS ? k0 - 1 : LOG2_LIMB_BITS;
    mp_size_t k_hi = k0 + 1;
    for (mp_size_t k = k_lo; k <= k_hi; ++k) {
        mp_size_t step = (mp_size_t)1 << (k - LOG2_LIMB_BITS);
        mp_size_t period = step << (k - 1);
        mp_size_t guard = ((k + 3) >> 1) * step;
        mp_size_t d = ((n - 1 + guard) & (period - 1)) + 1;
        if (n > d) {
            mp_size_t h = n - d;
            mp_size_t t = L - 2 * h;
            if (t <= nb && t <= h / 3 && fft_best_k(cache, h) == k) {
                fft_choice_t trial;
                fft_pair(&trial, h, k);
                if (trial.m.lenw < h && trial.f.lenw < h) {
                    trial.cost = fft_pair_cost(cache, &trial) + fft_comp_cost(cache, t);
                    if (trial.cost < best->cost)
                        *best = trial;
                }
            }
        }
    }
}

static void fft_try_pair(fft_cache_t* cache, fft_choice_t* best, mp_size_t L, mp_size_t nb, mp_size_t km, mp_size_t kf) {
    mp_size_t n = (L + 1) >> 1;
    mp_size_t step = (mp_size_t)1 << (LMMP_MAX(km, kf) - LOG2_LIMB_BITS);
    mp_size_t sizes[5] = {(n + step - 1) & ~(step - 1)};
    int count = 1;

    for (int f = 0; f <= 1; ++f) {
        mp_size_t k = f ? kf : km;
        mp_size_t unit = (mp_size_t)1 << (k - LOG2_LIMB_BITS);
        mp_size_t guard = ((k + 1 + 2 * f) / 2) * unit;
        for (int half = 0; half <= 1; ++half) {
            mp_size_t grain = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << (k - 1 + f - half));
            mp_size_t period = (grain / 2) * unit;
            mp_size_t edge = (n - 1 + guard) & ~(period - 1);
            if (edge <= guard)
                continue;
            mp_size_t h = (edge - guard) & ~(step - 1);
            if (h == 0 || h >= n)
                continue;
            mp_size_t t = L - 2 * h;
            if (t > nb || t > h / 3)
                continue;
            int i = 0;
            while (i < count && sizes[i] != h) ++i;
            if (i == count)
                sizes[count++] = h;
        }
    }

    for (int i = 0; i < count; ++i) {
        mp_size_t h = sizes[i];
        if (h >= L)
            continue;
        fft_choice_t trial;
        mp_size_t t = h < n ? L - 2 * h : 0;
        trial.cost = fft_comp_cost(cache, t);
        int ok = 1;
        for (int f = 0; f <= 1; ++f) {
            lmmp_fft_spec_t* s = f ? &trial.f : &trial.m;
            mp_size_t k = f ? kf : km;
            lmmp_fft_spec_t alt;
            fft_spec(s, h, k, f, 0);
            fft_spec(&alt, h, k, f, 1);
            int valid = (s->lenw < h) && fft_feasible(cache, s->lenw);
            double price = valid ? fft_spec_cost(cache, s, f) : INFINITY;
            if (alt.lenw < s->lenw && alt.lenw < h && fft_feasible(cache, alt.lenw)) {
                double half_price = fft_spec_cost(cache, &alt, f);
                if (!valid || half_price < price) {
                    *s = alt;
                    price = half_price;
                    valid = 1;
                }
            }
            if (!valid) {
                ok = 0;
                break;
            }
            trial.cost += price;
        }
        if (ok && trial.cost < best->cost)
            *best = trial;
    }
}

static void fft_choose_unbal_core(fft_cache_t* cache, fft_choice_t* best, mp_size_t na, mp_size_t nb) {
    mp_size_t L = na + nb;
    mp_size_t n = (L + 1) >> 1;
    mp_size_t k0 = fft_best_k(cache, n);
    fft_initial(cache, best, L, nb, k0);
    mp_size_t k_lo = k0 > LOG2_LIMB_BITS ? k0 - 1 : LOG2_LIMB_BITS;
    mp_size_t k_hi = k0 + 4;
    for (mp_size_t k = k_lo; k <= k_hi; ++k) {
        fft_try_pair(cache, best, L, nb, k, k);
        if (k > LOG2_LIMB_BITS) {
            fft_try_pair(cache, best, L, nb, k - 1, k);
            fft_try_pair(cache, best, L, nb, k, k - 1);
        }
    }
}

void lmmp_fft_choose_unbalance_(lmmp_fft_spec_t* sm, lmmp_fft_spec_t* sf, mp_size_t na, mp_size_t nb, int sqr) {
    lmmp_param_assert(sm != NULL && sf != NULL && nb > 0 && na >= nb);
    mp_size_t n = (na + nb + 1) >> 1;
    fft_cache_t storage;
    fft_cache_t* cache = fft_cache_init(&storage, n);
    fft_choice_t best;
    fft_choose_unbal_core(cache, &best, na, nb);
    *sm = best.m;
    *sf = best.f;
    sm->rec_limbs = fft_recurse_limbs(cache, sm->lenw, sqr);
    sf->rec_limbs = fft_recurse_limbs(cache, sf->lenw, sqr);
}

void lmmp_fft_choose_(lmmp_fft_spec_t* sm, lmmp_fft_spec_t* sf, mp_size_t n, int sqr) {
    lmmp_param_assert(sm != NULL && sf != NULL && n > 0);
    lmmp_fft_choose_unbalance_(sm, sf, n, n, sqr);
}

static int fft_choose_single_fixed(
    fft_cache_t*         cache,
    lmmp_fft_spec_t*       out,
    mp_size_t                h,
    int                 fermat,
    double           xfm_scale
) {
    mp_size_t k0 = fft_best_k(cache, h);
    mp_size_t k_lo = k0 > LOG2_LIMB_BITS ? k0 - 1 : LOG2_LIMB_BITS;
    mp_size_t k_hi = k0 + 4;
    double best_cost = INFINITY;
    int found = 0;

    for (mp_size_t k = k_lo; k <= k_hi; ++k) {
        mp_size_t sh = k - LOG2_LIMB_BITS;
        if (h & (((mp_size_t)1 << sh) - 1))
            continue;
        lmmp_fft_spec_t s0, s1;
        fft_spec(&s0, h, k, fermat, 0);
        if (s0.lenw < h && fft_feasible(cache, s0.lenw)) {
            double cost = fft_spec_cost_scaled(cache, &s0, fermat, xfm_scale, 1.0);
            if (cost < best_cost) {
                *out = s0;
                best_cost = cost;
                found = 1;
            }
        }
        fft_spec(&s1, h, k, fermat, 1);
        if (s1.lenw < s0.lenw && s1.lenw < h && fft_feasible(cache, s1.lenw)) {
            double cost = fft_spec_cost_scaled(cache, &s1, fermat, xfm_scale, 1.0);
            if (cost < best_cost) {
                *out = s1;
                best_cost = cost;
                found = 1;
            }
        }
    }
    return found;
}

static inline double fft_repeats_xfm_scale(mp_size_t repeats) {
    return repeats == MP_SIZE_MAX
        ? (2.0 / 3.0)
        : (2.0 * (double)repeats + 1.0) / (3.0 * (double)repeats);
}

int lmmp_fft_choose_fixed_(lmmp_fft_spec_t* sm, lmmp_fft_spec_t* sf, mp_size_t h, mp_size_t repeats) {
    lmmp_param_assert(sm != NULL && sf != NULL && h > 0 && repeats > 0);
    double xfm_scale = fft_repeats_xfm_scale(repeats);
    fft_cache_t storage;
    fft_cache_t* cache = fft_cache_init(&storage, h);
    if (!fft_choose_single_fixed(cache, sm, h, 0, xfm_scale) ||
        !fft_choose_single_fixed(cache, sf, h, 1, xfm_scale))
        return 0;
    sm->rec_limbs = fft_recurse_limbs(cache, sm->lenw, 0);
    sf->rec_limbs = fft_recurse_limbs(cache, sf->lenw, 0);
    return 1;
}

int lmmp_fft_choose_mersenne_(lmmp_fft_spec_t* s, mp_size_t rn, mp_size_t repeats, int sqr) {
    lmmp_param_assert(s != NULL && rn > 0 && repeats > 0);
    double xfm_scale = fft_repeats_xfm_scale(repeats);
    fft_cache_t storage;
    fft_cache_t* cache = fft_cache_init(&storage, rn);
    if (!fft_choose_single_fixed(cache, s, rn, 0, xfm_scale))
        return 0;
    s->rec_limbs = fft_recurse_limbs(cache, s->lenw, sqr);
    return 1;
}

mp_size_t lmmp_fft_mersenne_next_size_(mp_size_t n, mp_size_t repeats) {
    lmmp_param_assert(n > 0 && repeats > 0);
    double xfm_scale = fft_repeats_xfm_scale(repeats);
    fft_cache_t storage;
    fft_cache_t* cache = fft_cache_init(&storage, n);
    mp_size_t k0 = fft_best_k(cache, n);
    mp_size_t best_rn = fft_round(n, k0);
    double best_cost = INFINITY;

    mp_size_t k_lo = k0 > LOG2_LIMB_BITS ? k0 - 1 : LOG2_LIMB_BITS;
    mp_size_t k_hi = k0 + 4;
    for (mp_size_t k = k_lo; k <= k_hi; ++k) {
        mp_size_t rn = fft_round(n, k);
        lmmp_fft_spec_t s0, s1;
        fft_spec(&s0, rn, k, 0, 0);
        if (s0.lenw < rn && fft_feasible(cache, s0.lenw)) {
            double cost = fft_spec_cost_scaled(cache, &s0, 0, xfm_scale, 1.0);
            if (cost < best_cost) {
                best_cost = cost;
                best_rn = rn;
            }
        }
        fft_spec(&s1, rn, k, 0, 1);
        if (s1.lenw < s0.lenw && s1.lenw < rn && fft_feasible(cache, s1.lenw)) {
            double cost = fft_spec_cost_scaled(cache, &s1, 0, xfm_scale, 1.0);
            if (cost < best_cost) {
                best_cost = cost;
                best_rn = rn;
            }
        }
    }
    return best_rn;
}

static void fft_add_cand(mp_size_t* cands, int* ncands, int max_cands, mp_size_t h) {
    for (int i = 0; i < *ncands; ++i)
        if (cands[i] == h)
            return;
    if (*ncands < max_cands)
        cands[(*ncands)++] = h;
}

static double fft_tail_uncached_cost(fft_cache_t* cache, mp_size_t a, mp_size_t b) {
    if (((a + b) >> 1) >= MUL_FFT_THRESHOLD && 4 * b >= MUL_FFT_THRESHOLD) {
        fft_choice_t tc;
        if (a < 6 * b) {
            fft_choose_unbal_core(cache, &tc, a, b);
            return tc.cost;
        }
        fft_choose_unbal_core(cache, &tc, 3 * b, b);
        return ((double)a / (3.0 * (double)b)) * tc.cost;
    }
    if (b < MUL_FFT_MODF_THRESHOLD)
        return ((double)a / (double)b) * fft_leaf_cost(b);
    double scale = 2.0;
    if (MUL_FFT_THRESHOLD > MUL_FFT_MODF_THRESHOLD && b < MUL_FFT_THRESHOLD) {
        scale = 1.0 + (double)(b - MUL_FFT_MODF_THRESHOLD) /
                      (double)(MUL_FFT_THRESHOLD - MUL_FFT_MODF_THRESHOLD);
    }
    return scale * ((double)a / (double)b) * fft_point_cost(cache, b);
}

void lmmp_fft_choose_unbal_plan_(lmmp_fft_unbal_plan_t* out, mp_size_t na, mp_size_t nb) {
    lmmp_param_assert(out != NULL && nb > 0 && na >= nb);
    mp_size_t L = na + nb;
    mp_size_t n = (L + 1) >> 1;
    fft_cache_t storage;
    fft_cache_t* cache = fft_cache_init(&storage, n);

    fft_choice_t c1;
    fft_choose_unbal_core(cache, &c1, na, nb);
    out->use_single = 1;
    out->tail_mode = LMMP_FFT_TAIL_NONE;
    out->sna = 0;
    out->sm = c1.m;
    out->sf = c1.f;
    double best_cost = c1.cost;

    mp_size_t h_l3 = (mp_size_t)(L3_CACHE_SIZE / 4);
    mp_size_t h_lo = nb + LMMP_MAX((mp_size_t)1, nb >> 1);
    mp_size_t h_cap = LMMP_MAX(2 * nb + (nb >> 3), LMMP_MIN(4 * nb, h_l3));
    mp_size_t h_hi = LMMP_MIN(h_cap, n);

    if (h_hi >= h_lo) {
        enum { MAX_CANDS = 96 };
        mp_size_t cands[MAX_CANDS];
        int ncands = 0;

        mp_size_t kmin = fft_best_k(cache, h_lo);
        mp_size_t kmax = fft_best_k(cache, h_hi);
        mp_size_t k_lo = kmin > LOG2_LIMB_BITS ? kmin - 1 : LOG2_LIMB_BITS;
        mp_size_t k_hi = kmax + 4;
        for (mp_size_t k = k_lo; k <= k_hi; ++k) {
            mp_size_t unit = (mp_size_t)1 << (k - LOG2_LIMB_BITS);
            for (int f = 0; f <= 1; ++f) {
                mp_size_t guard = ((k + 1 + 2 * f) / 2) * unit;
                for (int half = 0; half <= 1; ++half) {
                    mp_size_t grain = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << (k - 1 + f - half));
                    mp_size_t period = (grain / 2) * unit;
                    mp_size_t j_hi = (h_hi + guard) / period;
                    mp_size_t j_lo = (h_lo + guard + period - 1) / period;
                    if (j_lo < 1)
                        j_lo = 1;
                    mp_size_t j_start = j_hi > 2 ? j_hi - 2 : 1;
                    if (j_start < j_lo)
                        j_start = j_lo;
                    for (mp_size_t j = j_start; j <= j_hi; ++j) {
                        mp_size_t h = j * period - guard;
                        if (h >= h_lo && h <= h_hi)
                            fft_add_cand(cands, &ncands, MAX_CANDS, h);
                    }
                }
            }
        }

        for (mp_size_t c = 2; c <= 6; ++c) {
            mp_size_t sna_c = (na + c - 1) / c;
            mp_size_t h_c = (sna_c + nb + 1) >> 1;
            if (h_c >= h_lo && h_c <= h_hi) {
                mp_size_t h_r = fft_round(h_c, fft_best_k(cache, h_c));
                if (h_r <= h_hi)
                    fft_add_cand(cands, &ncands, MAX_CANDS, h_r);
            }
        }

        for (int i = 0; i < ncands; ++i) {
            mp_size_t h = cands[i];
            mp_size_t sna = 2 * h - nb;
            if (sna == 0 || sna >= na)
                continue;
            mp_size_t q = na / sna;
            mp_size_t r = na % sna;
            if (q < 1)
                continue;

            mp_size_t c_est = q >= 2 ? q : 2;
            double xfm_scale = (2.0 * (double)c_est + 1.0) / (3.0 * (double)c_est);
            lmmp_fft_spec_t sm, sf;
            if (!fft_choose_single_fixed(cache, &sm, h, 0, xfm_scale) ||
                !fft_choose_single_fixed(cache, &sf, h, 1, xfm_scale))
                continue;

            double c_create = fft_spec_cost_scaled(cache, &sm, 0, 1.0 / 3.0, 0.0) +
                              fft_spec_cost_scaled(cache, &sf, 1, 1.0 / 3.0, 0.0);
            double c_exec_m = fft_spec_cost_scaled(cache, &sm, 0, 2.0 / 3.0, 1.0);
            double c_exec_f = fft_spec_cost_scaled(cache, &sf, 1, 2.0 / 3.0, 1.0);
            double c_exec = c_exec_m + c_exec_f;

            lmmp_fft_tail_mode_t tail_mode;
            double c_tail;
            if (r == 0) {
                if (q < 2)
                    continue;
                tail_mode = LMMP_FFT_TAIL_NONE;
                c_tail = 0.0;
            } else {
                tail_mode = LMMP_FFT_TAIL_UNCACHED;
                c_tail = fft_tail_uncached_cost(cache, LMMP_MAX(r, nb), LMMP_MIN(r, nb));
                if (q >= 2 && r <= nb && r <= h / 3) {
                    double c_abs = fft_comp_cost(cache, r);
                    if (c_abs < c_tail) {
                        c_tail = c_abs;
                        tail_mode = LMMP_FFT_TAIL_ABSORB;
                    }
                }
                if (r + nb <= h) {
                    if (c_exec_m < c_tail) {
                        c_tail = c_exec_m;
                        tail_mode = LMMP_FFT_TAIL_MERSENNE;
                    }
                } else {
                    if (c_exec < c_tail) {
                        c_tail = c_exec;
                        tail_mode = LMMP_FFT_TAIL_DUAL;
                    }
                }
            }

            double total = c_create + (double)q * c_exec + c_tail;
            if (total < best_cost) {
                best_cost = total;
                out->use_single = 0;
                out->tail_mode = tail_mode;
                out->sna = sna;
                out->sm = sm;
                out->sf = sf;
            }
        }
    }

    out->sm.rec_limbs = fft_recurse_limbs(cache, out->sm.lenw, 0);
    out->sf.rec_limbs = fft_recurse_limbs(cache, out->sf.lenw, 0);
}
