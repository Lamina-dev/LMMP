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

#include "impl/mul_ssa.h"
#include "impl/inlines.h"
#include "impl/lmmp_macro.h"
#include "impl/longlong.h"
#include "mparam.h"

/*
    SSA 选参模型（Model S）。K = 2^k，lenw 为扩展系数的 limb 数，
    T = SSA_MODF_THRESHOLD。SSA_B 为每个系数的附加开销（折合 limb），
    半位旋转的附加开销按蝶形遍数计。

    W_leaf(lenw) = SSA_LAMBDA * lenw * sqrt(lenw)
    W_pt(lenw)   = lenw < T ? W_leaf(lenw) : max(W_leaf(T - 1), W_F(lenw))
    W            = K * ((k + C0 + half * C_half) * (lenw + SSA_B) + W_pt(lenw))

    W_F(lenw) 为普通费马变换的最小候选代价。双域共用半模长 h，代价为两域之和。
    h < n 时另需补算低 t = 2*(n - h) 个 limb。短补偿按 C_comp * t * sqrt(t)
    估价，长补偿按禁止缩短的双域代价估价。复用 r 次仅将根层变换代价乘以 (2r+1)/(3r)，点乘与补偿不变。
    代价相等时保留先枚举的候选。
*/

#define SSA_C0   2.0
#define SSA_HALF 1.25
#define SSA_COMP 1.75

enum {
    SSA_CACHE_BITS = 6,
    SSA_CACHE_SIZE = 1 << SSA_CACHE_BITS
};

/**
 * @brief 单次双域选参内使用的直接映射求解缓存
 */
typedef struct {
    mp_size_t rn[SSA_CACHE_SIZE];   /* 缓存键：目标模长（limb），0 表示空项 */
    mp_size_t k[SSA_CACHE_SIZE];    /* 对应的最优 SSA 层数 k */
    double    cost[SSA_CACHE_SIZE]; /* 对应的普通费马最小估计代价 */
} ssa_cache_t;

/**
 * @brief 双域候选规格与其综合估计代价
 */
typedef struct {
    lmmp_ssa_spec_t m;    /* 梅森域规格 */
    lmmp_ssa_spec_t f;    /* 费马域规格 */
    double          cost; /* 两域代价与缩短补偿代价之和 */
} ssa_choice_t;

/**
 * @brief 按模长 rn 与层数 k 生成单域 SSA 变换规格。
 * @param s 输出规格指针
 * @param rn 模长（limb），须按 2^(k - LOG2_LIMB_BITS) 对齐
 * @param k SSA 层数，变换点数 K = 2^k
 * @param fermat 费马域取 1，梅森域取 0
 * @param half 启用半位旋转取 1，普通旋转取 0
 */
static void ssa_spec(lmmp_ssa_spec_t* s, mp_size_t rn, mp_size_t k, int fermat, int half) {
    mp_size_t sh = k - LOG2_LIMB_BITS;
    lmmp_debug_assert(!(rn & (((mp_size_t)1 << sh) - 1)));
    mp_size_t M = rn >> sh;
    mp_size_t grain = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << (k - 1 + fermat - half));
    mp_size_t n_bits = (2 * M + k + 2 * fermat + grain - 1) & ~(grain - 1);
    *s = (lmmp_ssa_spec_t){rn, k, M, n_bits, n_bits / LIMB_BITS, 0};
}

static inline double ssa_leaf_cost(mp_size_t lenw) {
    return SSA_LAMBDA * (double)lenw * sqrtf((float)lenw);
}

static inline ssa_cache_t* ssa_cache_init(ssa_cache_t* cache, mp_size_t n) {
    if (n < (mp_size_t)SSA_MODF_THRESHOLD * (LIMB_BITS / 2))
        return NULL;
    memset(cache->rn, 0, sizeof(cache->rn));
    return cache;
}

static double ssa_solve_fermat(ssa_cache_t* cache, mp_size_t n, mp_size_t* out_k);

static LMMP_NOINLINE double ssa_lookup(ssa_cache_t* cache, mp_size_t n, mp_size_t* out_k) {
    if (!cache)
        return ssa_solve_fermat(NULL, n, out_k);
    mp_size_t i = (n * 0x9e3779b97f4a7c15ULL) >> (LIMB_BITS - SSA_CACHE_BITS);
    if (cache->rn[i] == n) {
        *out_k = cache->k[i];
        return cache->cost[i];
    }
    double cost = ssa_solve_fermat(cache, n, out_k);
    cache->rn[i] = n;
    cache->k[i] = *out_k;
    cache->cost[i] = cost;
    return cost;
}

static inline double ssa_point_cost(ssa_cache_t* cache, mp_size_t lenw) {
    if (lenw < SSA_MODF_THRESHOLD)
        return ssa_leaf_cost(lenw);
    mp_size_t k;
    double cost = ssa_lookup(cache, lenw, &k);
    double floor_w = ssa_leaf_cost(SSA_MODF_THRESHOLD - 1);
    return cost < floor_w ? floor_w : cost;
}

/**
 * @brief 在 Model S 下求解普通费马变换的最优层数与最小估计代价。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param n 目标模长（limb）
 * @param out_k 输出最优 SSA 层数 k
 * @return 最小估计代价
 */
static double ssa_solve_fermat(ssa_cache_t* cache, mp_size_t n, mp_size_t* out_k) {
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
        double w_xfm = (k + SSA_C0) * ((double)lenw + SSA_B);
        double lower = lenw < SSA_MODF_THRESHOLD ? 0.0 : ssa_leaf_cost(SSA_MODF_THRESHOLD - 1);
        if (scale * (w_xfm + lower) >= best_w)
            continue;
        double cost = scale * (w_xfm + ssa_point_cost(cache, lenw));
        if (cost < best_w) {
            best_w = cost;
            best_k = k;
        }
    }

    if (best_w == INFINITY) {
        mp_size_t n_bits = (2 * n + LOG2_LIMB_BITS + 2 + LIMB_BITS - 1) & ~(LIMB_BITS - 1);
        mp_size_t lenw = n_bits >> LOG2_LIMB_BITS;
        double w_xfm = (best_k + SSA_C0) * ((double)lenw + SSA_B);
        best_w = (double)((mp_size_t)1 << best_k) * (w_xfm + ssa_leaf_cost(lenw));
    }
    *out_k = best_k;
    return best_w;
}

static inline mp_size_t ssa_best_k(ssa_cache_t* cache, mp_size_t n) {
    mp_size_t k;
    ssa_lookup(cache, n, &k);
    return k;
}

static inline mp_size_t ssa_round(mp_size_t n, mp_size_t k) {
    lmmp_debug_assert(k >= LOG2_LIMB_BITS);
    k -= LOG2_LIMB_BITS;
    return (((n - 1) >> k) + 1) << k;
}

mp_size_t lmmp_ssa_next_fermat_size_(mp_size_t n) {
    return ssa_round(n, ssa_best_k(NULL, n));
}

void lmmp_ssa_level_fermat_(lmmp_ssa_spec_t* s, mp_size_t rn) {
    lmmp_param_assert(s != NULL && rn > 0);
    ssa_spec(s, rn, ssa_best_k(NULL, rn), 1, 0);
}

static mp_size_t ssa_recurse_limbs(ssa_cache_t* cache, mp_size_t rn, int sqr) {
    mp_size_t total = 0;
    while (rn >= SSA_MODF_THRESHOLD) {
        lmmp_ssa_spec_t s;
        ssa_spec(&s, rn, ssa_best_k(cache, rn), 1, 0);
        lmmp_debug_assert(s.lenw < rn);
        mp_size_t nlen = s.lenw + 1;
        total += ((nlen + 1) << (s.k + !sqr)) + nlen;
        rn = s.lenw;
    }
    return total + 2 * (rn + 1);
}

mp_size_t lmmp_ssa_recurse_limbs_(mp_size_t rn, int sqr) {
    lmmp_param_assert(rn > 0);
    return ssa_recurse_limbs(NULL, rn, sqr);
}

/**
 * @brief 检查模长 rn 及其递归子问题是否满足普通费马对齐并严格缩小。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param rn 待检查模长（limb）
 * @return 递归全程可行返回 1，否则返回 0
 */
static int ssa_feasible(ssa_cache_t* cache, mp_size_t rn) {
    while (rn >= SSA_MODF_THRESHOLD) {
        lmmp_ssa_spec_t child;
        mp_size_t k = ssa_best_k(cache, rn);
        if (ssa_round(rn, k) != rn)
            return 0;
        ssa_spec(&child, rn, k, 1, 0);
        if (child.lenw >= rn)
            return 0;
        rn = child.lenw;
    }
    return 1;
}

/**
 * @brief 计算单个 SSA 规格在给定变换权重与点乘权重下的估计代价。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param s 单域变换规格指针
 * @param fermat 费马域取 1，梅森域取 0
 * @param xfm_scale 根层变换遍数权重
 * @param pt_scale 点乘代价权重
 * @return 加权估计代价
 */
static double ssa_spec_cost_scaled(
          ssa_cache_t*    cache,
    const lmmp_ssa_spec_t*    s,
          int            fermat,
          double      xfm_scale,
          double       pt_scale
) {
    mp_size_t grain_ord = LMMP_MAX(LIMB_BITS, (mp_size_t)1 << (s->k - 1 + fermat));
    int is_half = (s->n_bits & (grain_ord - 1)) != 0;
    double passes = (s->k + SSA_C0 + (is_half ? SSA_HALF : 0.0)) * xfm_scale;
    double w_xfm = passes * ((double)s->lenw + SSA_B);
    return (double)((mp_size_t)1 << s->k) * (w_xfm + pt_scale * ssa_point_cost(cache, s->lenw));
}

static void ssa_choose_dual_core(
    ssa_cache_t* cache, ssa_choice_t* best, mp_size_t na, mp_size_t nb, double scale, int allow_shorten, int sqr
);

/**
 * @brief 估算缩短双域方案中低 t 个 limb 补偿计算的代价。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param t 补偿长度（limb），0 表示无补偿
 * @param sqr 平方取 1，乘法取 0
 * @return 补偿估计代价
 */
static double ssa_comp_cost(ssa_cache_t* cache, mp_size_t t, int sqr) {
    if (t == 0)
        return 0.0;
    if (t < (sqr ? SQRLO_DC_THRESHOLD : MULLO_DC_THRESHOLD))
        return SSA_COMP * (double)t * sqrtf((float)t);

    ssa_choice_t pair;
    ssa_choose_dual_core(cache, &pair, t, t, 1.0, 0, sqr);
    return pair.cost;
}

static inline double ssa_repeats_xfm_scale(mp_size_t repeats) {
    return repeats == MP_SIZE_MAX
        ? (2.0 / 3.0)
        : (2.0 * (double)repeats + 1.0) / (3.0 * (double)repeats);
}

/* 两域共享 h。除向上对齐外，逐域检查普通与半位旋转的最近档尾。
   缩短时每轮均补低 t = L - 2*h 个 limb，须满足 t <= nb 且 3*t <= h。 */
/**
 * @brief 在给定两域层数 (km, kf) 下枚举共享半模长候选并更新最优解。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param best 当前最优候选，找到更优解时就地更新
 * @param L 总乘积长度 na + nb（limb）
 * @param nb 较短操作数长度（limb）
 * @param km 梅森域候选层数
 * @param kf 费马域候选层数
 * @param scale 根层变换代价复用权重
 * @param allow_shorten 是否允许缩短双域并附加低段补偿
 * @param sqr 平方取 1，乘法取 0
 */
static void ssa_try_pair(
    ssa_cache_t*  cache,
    ssa_choice_t*  best,
    mp_size_t         L,
    mp_size_t        nb,
    mp_size_t        km,
    mp_size_t        kf,
    double        scale,
    int   allow_shorten,
    int             sqr
) {
    mp_size_t n = (L + 1) >> 1;
    mp_size_t step = (mp_size_t)1 << (LMMP_MAX(km, kf) - LOG2_LIMB_BITS);
    mp_size_t sizes[5] = {(n + step - 1) & ~(step - 1)};
    int count = 1;

    for (int f = 0; allow_shorten && f <= 1; ++f) {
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
        ssa_choice_t trial;
        mp_size_t t = h < n ? L - 2 * h : 0;
        trial.cost = 0.0;
        int ok = 1;
        for (int f = 0; f <= 1; ++f) {
            lmmp_ssa_spec_t* s = f ? &trial.f : &trial.m;
            mp_size_t k = f ? kf : km;
            lmmp_ssa_spec_t alt;
            ssa_spec(s, h, k, f, 0);
            ssa_spec(&alt, h, k, f, 1);
            int valid = (s->lenw < h || h == 1) && ssa_feasible(cache, s->lenw);
            double price = valid ? ssa_spec_cost_scaled(cache, s, f, scale, 1.0) : INFINITY;
            if (alt.lenw < s->lenw && alt.lenw < h && ssa_feasible(cache, alt.lenw)) {
                double half_price = ssa_spec_cost_scaled(cache, &alt, f, scale, 1.0);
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
        /* 补偿代价非负。两域已不占优时，跳过长补偿子问题的选参。 */
        if (ok && trial.cost < best->cost) {
            trial.cost += ssa_comp_cost(cache, t, sqr);
            if (trial.cost < best->cost)
                *best = trial;
        }
    }
}

/**
 * @brief 枚举双域层数组合与半模长候选，选出综合估计代价最低的方案。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param best 输出最优双域候选及估计代价
 * @param na 较长操作数长度（limb）
 * @param nb 较短操作数长度（limb）
 * @param scale 根层变换代价复用权重
 * @param allow_shorten 是否允许缩短双域并附加低段补偿
 * @param sqr 平方取 1，乘法取 0
 */
static void ssa_choose_dual_core(
    ssa_cache_t*  cache,
    ssa_choice_t*  best,
    mp_size_t        na,
    mp_size_t        nb,
    double        scale,
    int   allow_shorten,
    int             sqr
) {
    mp_size_t L = na + nb;
    mp_size_t n = (L + 1) >> 1;
    mp_size_t k0 = ssa_best_k(cache, n);
    best->cost = INFINITY;
    mp_size_t k_lo = k0 > LOG2_LIMB_BITS ? k0 - 1 : LOG2_LIMB_BITS;
    mp_size_t k_hi = k0 + 4;
    for (mp_size_t k = k_lo; k <= k_hi; ++k) {
        ssa_try_pair(cache, best, L, nb, k, k, scale, allow_shorten, sqr);
        if (k > LOG2_LIMB_BITS) {
            ssa_try_pair(cache, best, L, nb, k - 1, k, scale, allow_shorten, sqr);
            ssa_try_pair(cache, best, L, nb, k, k - 1, scale, allow_shorten, sqr);
        }
    }
}

void lmmp_ssa_choose_dual_(
    lmmp_ssa_spec_t* sm,
    lmmp_ssa_spec_t* sf,
    mp_size_t        na,
    mp_size_t        nb,
    mp_size_t   repeats,
    int   allow_shorten,
    int             sqr
) {
    lmmp_param_assert(sm != NULL && sf != NULL && nb > 0 && na >= nb && repeats > 0);
    mp_size_t n = (na + nb + 1) >> 1;
    ssa_cache_t storage;
    ssa_cache_t* cache = ssa_cache_init(&storage, n);
    ssa_choice_t best;
    ssa_choose_dual_core(cache, &best, na, nb, ssa_repeats_xfm_scale(repeats), allow_shorten, sqr);
    lmmp_debug_assert(best.cost < INFINITY);
    *sm = best.m;
    *sf = best.f;
    sm->rec_limbs = ssa_recurse_limbs(cache, sm->lenw, sqr);
    sf->rec_limbs = ssa_recurse_limbs(cache, sf->lenw, sqr);
}

/**
 * @brief 在固定模长或向上取整模式下搜索单域 SSA 最优规格。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param out 输出最优单域规格
 * @param n 目标模长或模长下界（limb）
 * @param fermat 费马域取 1，梅森域取 0
 * @param scale 根层变换代价复用权重
 * @param round_up 向上取整查询取 1，固定模长查询取 0
 * @return 找到可行规格返回 1，否则返回 0
 */
static int ssa_search_single(
    ssa_cache_t*        cache,
    lmmp_ssa_spec_t*      out,
    mp_size_t               n,
    int                fermat,
    double              scale,
    int              round_up
) {
    mp_size_t k0 = ssa_best_k(cache, n);
    mp_size_t k_lo = k0 > LOG2_LIMB_BITS ? k0 - 1 : LOG2_LIMB_BITS;
    double best = INFINITY;
    for (mp_size_t k = k_lo; k <= k0 + 4; ++k) {
        mp_size_t rn = ssa_round(n, k);
        if (!round_up && rn != n)
            continue;
        if (round_up && rn != n) {
            /* 防止 rn 跨越 ssa_best_k 跳档后，二次固定搜索窗口遗漏当前 k。 */
            mp_size_t k_rn = ssa_best_k(cache, rn);
            if (k + 1 < k_rn || k > k_rn + 4)
                continue;
        }
        lmmp_ssa_spec_t s;
        mp_size_t ordinary = 0;
        for (int half = 0; half <= 1; ++half) {
            ssa_spec(&s, rn, k, fermat, half);
            if (half && s.lenw == ordinary)
                continue;
            ordinary = s.lenw;
            /* 单 limb 直接做叶点乘，无需递归缩小。 */
            if ((s.lenw >= rn && rn != 1) || !ssa_feasible(cache, s.lenw))
                continue;
            double cost = ssa_spec_cost_scaled(cache, &s, fermat, scale, 1.0);
            if (cost < best) {
                best = cost;
                *out = s;
            }
        }
    }
    return best < INFINITY;
}

int lmmp_ssa_choose_single_(lmmp_ssa_spec_t* s, mp_size_t rn, int fermat, mp_size_t repeats, int sqr) {
    lmmp_param_assert(s != NULL && rn > 0 && repeats > 0);
    double xfm_scale = ssa_repeats_xfm_scale(repeats);
    ssa_cache_t storage;
    ssa_cache_t* cache = ssa_cache_init(&storage, rn);
    if (!ssa_search_single(cache, s, rn, fermat, xfm_scale, 0))
        return 0;
    s->rec_limbs = ssa_recurse_limbs(cache, s->lenw, sqr);
    return 1;
}

mp_size_t lmmp_ssa_next_mersenne_size_(mp_size_t n, mp_size_t repeats) {
    lmmp_param_assert(n > 0 && repeats > 0);
    ssa_cache_t storage;
    ssa_cache_t* cache = ssa_cache_init(&storage, n);
    lmmp_ssa_spec_t best = {0};
    int feasible = ssa_search_single(cache, &best, n, 0, ssa_repeats_xfm_scale(repeats), 1);
    lmmp_assert(feasible);
    return best.rn;
}

static void ssa_add_cand(mp_size_t* cands, int* ncands, int max_cands, mp_size_t h) {
    for (int i = 0; i < *ncands; ++i)
        if (cands[i] == h)
            return;
    if (*ncands < max_cands)
        cands[(*ncands)++] = h;
}

/**
 * @brief 估算不平衡多块计划中交由无缓存 lmmp_mul_ 处理的尾块代价。
 * @param cache 单次选参内使用的直接映射缓存，可为 NULL
 * @param a 尾块较长操作数长度（limb）
 * @param b 尾块较短操作数长度（limb）
 * @return 尾块估计代价
 */
static double ssa_tail_uncached_cost(ssa_cache_t* cache, mp_size_t a, mp_size_t b) {
    if (((a + b) >> 1) >= MUL_SSA_THRESHOLD && 4 * b >= MUL_SSA_THRESHOLD) {
        ssa_choice_t tc;
        if (a < 3 * b) {
            ssa_choose_dual_core(cache, &tc, a, b, 1.0, 1, 0);
            return tc.cost;
        }
        ssa_choose_dual_core(cache, &tc, 3 * b, b, 1.0, 1, 0);
        return ((double)a / (3.0 * (double)b)) * tc.cost;
    }
    if (b < SSA_MODF_THRESHOLD)
        return ((double)a / (double)b) * ssa_leaf_cost(b);
    double scale = 2.0;
    if (MUL_SSA_THRESHOLD > SSA_MODF_THRESHOLD && b < MUL_SSA_THRESHOLD) {
        scale = 1.0 + (double)(b - SSA_MODF_THRESHOLD) /
                      (double)(MUL_SSA_THRESHOLD - SSA_MODF_THRESHOLD);
    }
    return scale * ((double)a / (double)b) * ssa_point_cost(cache, b);
}

void lmmp_ssa_choose_unbal_plan_(lmmp_ssa_unbal_plan_t* out, mp_size_t na, mp_size_t nb) {
    lmmp_param_assert(out != NULL && nb > 0 && na >= nb);
    mp_size_t L = na + nb;
    mp_size_t n = (L + 1) >> 1;
    ssa_cache_t storage;
    ssa_cache_t* cache = ssa_cache_init(&storage, n);

    ssa_choice_t c1;
    ssa_choose_dual_core(cache, &c1, na, nb, 1.0, 1, 0);
    out->use_single = 1;
    out->tail_mode = LMMP_SSA_TAIL_NONE;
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

        mp_size_t kmin = ssa_best_k(cache, h_lo);
        mp_size_t kmax = ssa_best_k(cache, h_hi);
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
                            ssa_add_cand(cands, &ncands, MAX_CANDS, h);
                    }
                }
            }
        }

        for (mp_size_t c = 2; c <= 6; ++c) {
            mp_size_t sna_c = (na + c - 1) / c;
            mp_size_t h_c = (sna_c + nb + 1) >> 1;
            if (h_c >= h_lo && h_c <= h_hi) {
                mp_size_t h_r = ssa_round(h_c, ssa_best_k(cache, h_c));
                if (h_r <= h_hi)
                    ssa_add_cand(cands, &ncands, MAX_CANDS, h_r);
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
            lmmp_ssa_spec_t sm, sf;
            if (!ssa_search_single(cache, &sm, h, 0, xfm_scale, 0) ||
                !ssa_search_single(cache, &sf, h, 1, xfm_scale, 0))
                continue;

            double c_create = ssa_spec_cost_scaled(cache, &sm, 0, 1.0 / 3.0, 0.0) +
                              ssa_spec_cost_scaled(cache, &sf, 1, 1.0 / 3.0, 0.0);
            double c_exec_m = ssa_spec_cost_scaled(cache, &sm, 0, 2.0 / 3.0, 1.0);
            double c_exec_f = ssa_spec_cost_scaled(cache, &sf, 1, 2.0 / 3.0, 1.0);
            double c_exec = c_exec_m + c_exec_f;

            /* 尾块代价非负，主块已不占优时无需枚举尾块。 */
            double blocks = c_create + (double)q * c_exec;
            if (blocks >= best_cost)
                continue;
            lmmp_ssa_tail_mode_t tail_mode;
            double c_tail;
            if (r == 0) {
                if (q < 2)
                    continue;
                tail_mode = LMMP_SSA_TAIL_NONE;
                c_tail = 0.0;
            } else {
                tail_mode = LMMP_SSA_TAIL_UNCACHED;
                c_tail = ssa_tail_uncached_cost(cache, LMMP_MAX(r, nb), LMMP_MIN(r, nb));
                if (q >= 2 && r <= nb && r <= h / 3) {
                    double c_abs = ssa_comp_cost(cache, r, 0);
                    if (c_abs < c_tail) {
                        c_tail = c_abs;
                        tail_mode = LMMP_SSA_TAIL_ABSORB;
                    }
                }
                if (r + nb <= h) {
                    if (c_exec_m < c_tail) {
                        c_tail = c_exec_m;
                        tail_mode = LMMP_SSA_TAIL_MERSENNE;
                    }
                } else {
                    if (c_exec < c_tail) {
                        c_tail = c_exec;
                        tail_mode = LMMP_SSA_TAIL_DUAL;
                    }
                }
            }

            double total = blocks + c_tail;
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

    out->sm.rec_limbs = ssa_recurse_limbs(cache, out->sm.lenw, 0);
    out->sf.rec_limbs = ssa_recurse_limbs(cache, out->sf.lenw, 0);
}
