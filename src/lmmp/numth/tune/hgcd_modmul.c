/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  This library is free software: you can redistribute it and/or modify it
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

#include "mparam.h"
#include "impl/inlines.h"
#include "impl/mul_cache.h"
#include "numth/gcd.h"
#include "numth/tune/gcd_tune.h"
#include "tune/runner.h"

/*
Tune target: HGCD_MODMUL_THRESHOLD, HGCD_MODMUL_CACHE_THRESHOLD。
Dispatch: HGCD 的两次矩阵应用各按应用前的规模选择路径。
Forced paths: 直接比较普通、梅森及缓存方案，并按矩阵应用前的规模分组。
Equivalence: 对照路径使用相同输入。
Scoring: 联合计算稳定点上各分派方案的损失。
Oracle: 逐点核对两路矩阵应用的结果。
*/

/* 与 hgcd.c 的 lmmp_hgcd_adjust_、lmmp_hgcd_apply_mod_ 同步。调优时只替换
   子递归矩阵的应用方式，保留乘法分派、模长取整和缓存的创建与释放。 */

static void mul_adjust_term(mp_ptr dst, mp_srcptr operand, mp_size_t p, mp_srcptr term,
                            mp_size_t len, mp_size_t mn, mp_size_t capacity) {
    if (len == 0) {
        lmmp_zero(dst, capacity);
        return;
    }
    lmmp_gcd_mul_(dst, operand, p, term, len);
    lmmp_zero(dst + p + len, mn - len);
}

static bool apply_adjust_component(mp_ptr dst, mp_srcptr high, mp_size_t hn0, mp_srcptr add, mp_srcptr sub,
                                   mp_size_t n, mp_size_t p, mp_size_t mn) {
    lmmp_copy(dst + p, high, hn0);
    lmmp_zero(dst + p + hn0, n - p - hn0);
    lmmp_copy(dst, add, p);
    if (lmmp_add_(dst + p, dst + p, n - p, add + p, mn) != 0) return false;
    return lmmp_sub_(dst, dst, n, sub, p + mn) == 0;
}

static mp_size_t tune_hgcd_adjust(
    lmmp_hgcd_matrix_t*  M1,
    int                  detsign,
    mp_ptr               dap,
    mp_ptr               dbp,
    mp_size_t*           blen,
    mp_srcptr            ha,
    mp_srcptr            hb,
    mp_size_t            hn0,
    mp_srcptr            ap,
    mp_srcptr            bp,
    mp_size_t            n,
    mp_size_t            p,
    lmmp_hgcd_scratch_t* sc
) {
    mp_size_t mn = lmmp_gcd_matrix_maxlen_(M1);
    mp_size_t mark = sc->used;
    mp_size_t N = p + mn + 1;
    mp_ptr t0 = lmmp_hgcd_salloc_(sc, N);
    mp_ptr t1 = lmmp_hgcd_salloc_(sc, N);
    mp_ptr t2 = lmmp_hgcd_salloc_(sc, N);
    mp_ptr t3 = lmmp_hgcd_salloc_(sc, N);
    /* 长度前提（由子递归的下限不变量保证，防御性检查） */
    if (n - p < mn || n < p + mn) {
        *blen = 0;
        sc->used = mark;
        return 0;
    }

    /* det 由穿线符号跟踪（构造保证 = ±1）。乘积仅写 [0, p+n_ij)，
       后续加减按 mn 定长读取 [p, p+mn)，元素较短时须补零。 */
    mul_adjust_term(t0, ap, p, M1->m[1][1], M1->n[1][1], mn, N);
    mul_adjust_term(t1, ap, p, M1->m[1][0], M1->n[1][0], mn, N);
    mul_adjust_term(t2, bp, p, M1->m[0][1], M1->n[0][1], mn, N);
    mul_adjust_term(t3, bp, p, M1->m[0][0], M1->n[0][0], mn, N);

    mp_ptr adda = detsign > 0 ? t0 : t2, suba = detsign > 0 ? t2 : t0;
    mp_ptr addb = detsign > 0 ? t3 : t1, subb = detsign > 0 ? t1 : t3;
    if (!apply_adjust_component(dap, ha, hn0, adda, suba, n, p, mn) ||
        !apply_adjust_component(dbp, hb, hn0, addb, subb, n, p, mn)) {
        sc->used = mark;
        return 0;
    }

    mp_size_t la = n, lb = n;
    while (la > 0 && dap[la - 1] == 0) --la;
    while (lb > 0 && dbp[lb - 1] == 0) --lb;
    mp_size_t rn = la > lb ? la : lb;
    lmmp_zero(dap + la, rn - la);
    lmmp_zero(dbp + lb, rn - lb);
    *blen = lb;
    sc->used = mark;
    return rn;
}

static inline mp_size_t tune_hgcd_bound(mp_size_t an, mp_size_t bn, mp_size_t m00, mp_size_t m01,
                                        mp_size_t m10, mp_size_t m11) {
    /* 结果 limb 上界：new_a < B^min(an-m00, bn-m10)+1 等 */
    mp_size_t un = (an > m00 ? an - m00 : 1);
    if (bn - m10 < un) un = bn > m10 ? bn - m10 : 1;
    mp_size_t vn = (an > m01 ? an - m01 : 1);
    if (bn > m11 && bn - m11 < vn) vn = bn - m11;
    mp_size_t nn = un > vn ? un : vn;
    ++nn;

    return nn;
}

static void tune_hgcd_fold_mod(mp_ptr dst, mp_srcptr src, mp_size_t sn, mp_size_t rn) {
    lmmp_copy(dst, src, sn <= rn ? sn : rn);
    lmmp_zero(dst + (sn <= rn ? sn : rn), rn - (sn <= rn ? sn : rn));
    while (sn > rn) {
        src += rn;
        sn -= rn;
        mp_limb_t cy = lmmp_add_(dst, dst, rn, src, sn <= rn ? sn : rn);
        if (cy != 0) {
            lmmp_inc(dst);
        }
    }
}

/**
 * @brief 模 B^rn-1 梅森乘法版矩阵应用：
 *        new = adj(M1)*(a;b)，经 4 次模乘与模减精确重构
 * @param M1 子递归累积的矩阵（只读，各元素长度为 M1->n 个limb，M1->n<rn）
 * @param detsign det(M1) 的符号，[1|-1]
 * @param dap 分量 a 输出数组（写入 rn_out 个limb，rn_out 为返回值；返回 0 时内容无效）
 * @param dbp 分量 b 输出数组（写入 rn_out 个limb）
 * @param ap 源完整较大分量（只读，长度为 n 个limb）
 * @param bp 源完整较小分量（只读，长度为 n 个limb）
 * @param n ap,bp 的公共长度
 * @param sc 临时空间（6*rn 个limb；FFT 缓存上下文另行经由库内临时池分配）
 * @return 合入后的公共长度 rn_out（两分量真实长度最大值）；0 表示过冲
 * @warning M1!=NULL, dap!=NULL, dbp!=NULL, sc!=NULL, sep([dap|dbp],[ap|bp]),
 *          n>0, M1->n>1, ap[n-1]>0
 * @note 真值满足 0 <= new < B^nn <= B^(rn-1)（nn 为下方推导的界），
 *       过冲（new < 0）时模结果回绕为接近 rn 长度，据此刻检测并返回 0。
 *       数对经梅森折叠到 rn limb 参与模乘；矩阵元素以原始长度 M1->n 直接参与
 *      （M1->n<rn 保证落在模内）。fa/fb 各被两个矩阵元素乘，经
 *       lmmp_mul_mersenne_cache_ 系列复用其前向 FFT 变换
 */
static void apply_mod_products(lmmp_hgcd_matrix_t* M1, mp_srcptr fa, mp_srcptr fb, mp_size_t rn,
                               int use_cache, mp_ptr t11, mp_ptr t01, mp_ptr t00, mp_ptr t10) {
    mp_size_t m00 = M1->n[0][0], m01 = M1->n[0][1], m10 = M1->n[1][0], m11 = M1->n[1][1];
    mp_size_t ml1 = LMMP_MAX(m00, m01), ml2 = LMMP_MAX(m10, m11);
    lmmp_zero(M1->m[0][0] + m00, ml1 - m00);
    lmmp_zero(M1->m[0][1] + m01, ml1 - m01);
    lmmp_zero(M1->m[1][0] + m10, ml2 - m10);
    lmmp_zero(M1->m[1][1] + m11, ml2 - m11);
    if (use_cache) {
        fft_gr_cache ca, cb;
        lmmp_mul_mersenne_cache_init_(t11, rn, M1->m[1][1], ml2, fa, rn, &ca);
        lmmp_mul_mersenne_cache_(t10, M1->m[1][0], &ca);
        lmmp_mul_mersenne_cache_init_(t01, rn, M1->m[0][1], ml1, fb, rn, &cb);
        lmmp_mul_mersenne_cache_(t00, M1->m[0][0], &cb);
        lmmp_fft_gr_cache_free_(&ca);
        lmmp_fft_gr_cache_free_(&cb);
    } else {
        lmmp_mul_mersenne_(t11, rn, fa, rn, M1->m[1][1], ml2);
        lmmp_mul_mersenne_(t10, rn, fa, rn, M1->m[1][0], ml2);
        lmmp_mul_mersenne_(t01, rn, fb, rn, M1->m[0][1], ml1);
        lmmp_mul_mersenne_(t00, rn, fb, rn, M1->m[0][0], ml1);
    }
}

static mp_size_t tune_hgcd_apply_mod(
    lmmp_hgcd_matrix_t*  M1,
    int                  detsign,
    mp_ptr               dap,
    mp_ptr               dbp,
    mp_size_t*           blen,
    mp_srcptr            ap,
    mp_srcptr            bp,
    mp_size_t            n,
    int                  use_cache,
    lmmp_hgcd_scratch_t* sc
) {
    mp_size_t mark = sc->used;
    mp_size_t bn = lmmp_gcd_norm_(bp, n);
    mp_size_t nn = tune_hgcd_bound(n, bn, M1->n[0][0], M1->n[0][1], M1->n[1][0], M1->n[1][1]);
    mp_size_t rn = use_cache ? lmmp_fft_next_size_(nn + 1) : lmmp_mersenne_next_size_(nn + 1);
    if (rn <= lmmp_gcd_matrix_maxlen_(M1) || rn > n + 1) {
        *blen = 0;
        sc->used = mark;
        return 0;
    }

    mp_ptr fa = lmmp_hgcd_salloc_(sc, rn), fb = lmmp_hgcd_salloc_(sc, rn);
    tune_hgcd_fold_mod(fa, ap, n, rn);
    tune_hgcd_fold_mod(fb, bp, bn, rn);
    mp_ptr t11 = lmmp_hgcd_salloc_(sc, rn), t01 = lmmp_hgcd_salloc_(sc, rn);
    mp_ptr t00 = lmmp_hgcd_salloc_(sc, rn), t10 = lmmp_hgcd_salloc_(sc, rn);
    apply_mod_products(M1, fa, fb, rn, use_cache, t11, t01, t00, t10);

    /* 模减 x - y (mod B^rn-1)。借位时减 1，将加 B^rn 改为加 B^rn-1。 */
    mp_ptr va = detsign > 0 ? t11 : t01, sa = detsign > 0 ? t01 : t11;
    mp_ptr vb = detsign > 0 ? t00 : t10, sb = detsign > 0 ? t10 : t00;
    if (lmmp_sub_n_(va, va, sa, rn)) lmmp_dec(va);
    if (lmmp_sub_n_(vb, vb, sb, rn)) lmmp_dec(vb);

    mp_size_t alen = lmmp_gcd_norm_(va, rn), lb = lmmp_gcd_norm_(vb, rn);
    mp_size_t rn_out = alen > lb ? alen : lb;
    if (alen > nn || lb > nn || rn_out == 0) {
        *blen = 0;
        sc->used = mark;
        return 0;
    }
    *blen = lb;
    lmmp_copy(dap, va, alen);
    lmmp_zero(dap + alen, rn_out - alen);
    lmmp_copy(dbp, vb, lb);
    lmmp_zero(dbp + lb, rn_out - lb);
    sc->used = mark;
    return rn_out;
}

enum { ADJUST, MERSENNE, CACHE, PATH_COUNT };
enum { FIRST, SECOND, STAGE_COUNT };
enum { MIN_N = 45, MAX_N = 16384, CACHE_MIN = 256 };

static const char program[] = "tune_numth_hgcd_modmul";
static const char low_parameter[] = "HGCD_MODMUL_THRESHOLD";
static const char cache_parameter[] = "HGCD_MODMUL_CACHE_THRESHOLD";

typedef struct {
    lmmp_hgcd_matrix_t matrix;
    lmmp_hgcd_scratch_t scratch;
    mp_ptr a, b, ha, hb, matrix_buf, out_a, out_b, ref_a, ref_b;
    mp_size_t n, p, hn;
    int det;
} hgcd_input;

typedef struct {
    hgcd_input* input;
    int path;
} hgcd_bench;

typedef struct {
    int n, stage;
    double adjust_ratios[GCD_TUNE_MAX_ROUNDS], cache_ratios[GCD_TUNE_MAX_ROUNDS];
} point;

static mp_size_t apply(hgcd_input* in, int path, mp_ptr a, mp_ptr b, mp_size_t* bn) {
    if (path == ADJUST)
        return tune_hgcd_adjust(&in->matrix, in->det, a, b, bn, in->ha, in->hb, in->hn,
                                in->a, in->b, in->n, in->p, &in->scratch);
    return tune_hgcd_apply_mod(&in->matrix, in->det, a, b, bn, in->a, in->b, in->n, path == CACHE, &in->scratch);
}

static mp_limb_t call_apply(void* opaque) {
    hgcd_bench* bench = opaque;
    hgcd_input* in = bench->input;
    mp_size_t bn = 0;
    mp_size_t n = apply(in, bench->path, in->out_a, in->out_b, &bn);
    return n ? n ^ bn ^ in->out_a[0] ^ in->out_b[0] : 0;
}

static bool reduce_high(hgcd_input* in, mp_size_t n, mp_size_t p) {
    mp_size_t high_n = n - p;
    if (lmmp_zero_q_(in->b + p, high_n) || lmmp_cmp_(in->a + p, in->b + p, high_n) <= 0)
        return false;

    in->n = n;
    in->p = p;
    lmmp_copy(in->ha, in->a + p, high_n);
    lmmp_copy(in->hb, in->b + p, high_n);
    lmmp_gcd_matrix_init_buf_(&in->matrix, in->matrix_buf, high_n + 2);
    in->hn = lmmp_hgcd_core_(&in->matrix, in->ha, in->hb, high_n, &in->scratch, &in->det, 0);
    return in->hn > 0;
}

static bool accepted(const hgcd_input* in, mp_size_t n, mp_size_t bn) {
    return n > 0 && n < in->n && bn > lmmp_gcd_matrix_maxlen_(&in->matrix);
}

/* 近似模式在阶段 B 复合矩阵后直接返回，数对停在阶段 B 开始前。
   用此数对复现精确模式的阶段 B，包含生产递归核的阶段 A 和桥接步进。 */
static bool prepare(hgcd_input* in, int target, int stage, mp_limb_t seed) {
    int parent = stage == FIRST ? target : LMMP_MAX(HGCD_RECURSE_THRESHOLD + 1, (4 * (target - 1) + 2) / 3);
    for (unsigned attempt = 0; attempt < 12; ++attempt) {
        mp_size_t root = parent + (stage == SECOND ? attempt / 4 : 0);
        fill_random(in->a, root, seed + 2 * attempt);
        fill_random(in->b, root, seed + 2 * attempt + 1);
        if (lmmp_cmp_(in->a, in->b, root) < 0)
            LMMP_SWAP(in->a, in->b, mp_ptr);

        mp_size_t p = root / 2;
        if (stage == SECOND) {
            int det = 1;
            lmmp_gcd_matrix_init_buf_(&in->matrix, in->matrix_buf, root + 2);
            mp_size_t n = lmmp_hgcd_core_(&in->matrix, in->a, in->b, root, &in->scratch, &det, 1);
            mp_size_t floor = root / 2 + 2;
            if (n != (mp_size_t)target || n > 3 * root / 4 + 1 || n <= floor + 2)
                continue;
            p = 2 * floor - n + 1;
        }

        /* 修补路径需要精确高位数对。三条路径在同一矩阵与原数对上对拍和计时。 */
        if (reduce_high(in, target, p)) {
            mp_size_t bn = 0;
            mp_size_t n = apply(in, ADJUST, in->ref_a, in->ref_b, &bn);
            if (accepted(in, n, bn))
                return true;
        }
    }
    return false;
}

static bool check_paths(hgcd_input* in, mp_size_t* mersenne_n, mp_size_t* cache_n) {
    const lmmp_hgcd_matrix_t* m = &in->matrix;
    mp_size_t bound = tune_hgcd_bound(in->n, lmmp_gcd_norm_(in->b, in->n), m->n[0][0], m->n[0][1],
                                      m->n[1][0], m->n[1][1]);
    *mersenne_n = lmmp_mersenne_next_size_(bound + 1);
    *cache_n = lmmp_fft_next_size_(bound + 1);

    mp_size_t ref_bn = 0;
    mp_size_t ref_n = lmmp_hgcd_adjust_(&in->matrix, in->det, in->ref_a, in->ref_b, &ref_bn, in->ha, in->hb,
                                       in->hn, in->a, in->b, in->n, in->p, &in->scratch);
    if (!accepted(in, ref_n, ref_bn))
        return false;
    for (int path = ADJUST; path < PATH_COUNT; ++path) {
        if (path == CACHE && in->n < CACHE_MIN)
            continue;
        mp_size_t bn = 0;
        mp_size_t n = apply(in, path, in->out_a, in->out_b, &bn);
        if (n != ref_n || bn != ref_bn || lmmp_cmp_(in->out_a, in->ref_a, n) ||
            lmmp_cmp_(in->out_b, in->ref_b, n)) {
            fprintf(stderr, "matrix application mismatch: path=%d n=%llu p=%llu mod_lengths=%llu,%llu\n",
                    path, (unsigned long long)in->n, (unsigned long long)in->p,
                    (unsigned long long)*mersenne_n, (unsigned long long)*cache_n);
            return false;
        }
    }
    return true;
}

static bool measure_paths(hgcd_input* in, int path, point* row, unsigned round, mp_size_t mod_n,
                          const lmmp_tune_options* options) {
    hgcd_bench mersenne = {in, MERSENNE}, other = {in, path};
    double* ratio = path == ADJUST ? &row->adjust_ratios[round] : &row->cache_ratios[round];
    gcd_tune_pair pair;
    if (!gcd_tune_measure(call_apply, &mersenne, &other, options, &pair, ratio))
        return false;

    lmmp_tune_verbosef(options, "%u %c %d %llu %llu %llu %s %llu %.6f %.6f %.6f %.4f %.4f %u %d\n", round + 1,
           row->stage == FIRST ? 'A' : 'B', row->n, (unsigned long long)in->p,
           (unsigned long long)lmmp_gcd_matrix_maxlen_(&in->matrix), (unsigned long long)lmmp_gcd_norm_(in->b, in->n),
           path == ADJUST ? "adjust" : "cache", (unsigned long long)mod_n, pair.low_us, pair.high_us, *ratio,
           pair.low_mad, pair.high_mad, pair.retries, pair.stable);
    return true;
}

static bool run_point(point* row, unsigned round, bool measure, const lmmp_tune_options* options,
                      unsigned* checked, unsigned* skipped) {
    mp_size_t cap = (4 * (mp_size_t)row->n + 2) / 3 + 8;
    /* 阶段 B 的最小父尺寸可再重试加 2，矩阵元素还需预留 2 limb。 */
    cap = LMMP_MAX(cap, HGCD_RECURSE_THRESHOLD + 5);
    mp_size_t scratch_n = lmmp_hgcd_scratch_size_(cap);
    mp_ptr storage = alloc_limbs(12 * cap + scratch_n);
    hgcd_input in = {.a = storage, .b = storage + cap, .ha = storage + 2 * cap, .hb = storage + 3 * cap,
                     .out_a = storage + 4 * cap, .out_b = storage + 5 * cap,
                     .ref_a = storage + 6 * cap, .ref_b = storage + 7 * cap, .matrix_buf = storage + 8 * cap,
                     .scratch = {storage + 12 * cap, scratch_n, 0}};
    mp_limb_t seed = options->seed + ((mp_limb_t)round << 32) + 64 * (mp_limb_t)row->n + 32 * row->stage;
    bool ok = true;
    if (prepare(&in, row->n, row->stage, seed)) {
        mp_size_t mersenne_n, cache_n;
        ok = check_paths(&in, &mersenne_n, &cache_n);
        if (ok && measure)
            ok = measure_paths(&in, ADJUST, row, round, mersenne_n, options) &&
                 (row->n < CACHE_MIN || measure_paths(&in, CACHE, row, round, cache_n, options));
        *checked += ok;
    } else {
        ++*skipped;
        if (row->stage == FIRST)
            ok = false;
    }
    if (!ok)
        fprintf(stderr, "hgcd check or measurement failed at stage %c n=%d\n",
                row->stage == FIRST ? 'A' : 'B', row->n);
    lmmp_free(storage);
    return ok;
}

/* 得到分派在两个阈值处的损失差。每对候选的评分为两项之和。 */
static double low_cost(double loss[][MAX_N + 2], unsigned n) {
    return loss[ADJUST][n] - loss[MERSENNE][n];
}

static double cache_cost(double loss[][MAX_N + 2], unsigned n) {
    return loss[MERSENNE][n] + loss[CACHE][MAX_N + 1] - loss[CACHE][n];
}

static void report_hgcd_stage(const lmmp_tune_options* options, double loss[][MAX_N + 2], unsigned count,
                              unsigned points, unsigned cache_points, int stage, unsigned best_low,
                              unsigned best_cache, double best, unsigned low_min, unsigned low_max,
                              unsigned cache_min, unsigned cache_max) {
    const char* label = stage == FIRST ? "A" : stage == SECOND ? "B" : "joint";
    const double scale = 100. / points;
    const double current = (low_cost(loss, HGCD_MODMUL_THRESHOLD) + cache_cost(loss, HGCD_MODMUL_CACHE_THRESHOLD)) * scale;
    const double adjust_only = loss[ADJUST][MAX_N + 1] * scale;
    const double current_low = (low_cost(loss, HGCD_MODMUL_THRESHOLD) + cache_cost(loss, MAX_N + 1)) * scale;
    unsigned best_fixed_cache = LMMP_MAX(HGCD_MODMUL_THRESHOLD, CACHE_MIN);
    for (unsigned cache = best_fixed_cache + 1; cache <= MAX_N + 1; ++cache)
        if (cache_cost(loss, cache) < cache_cost(loss, best_fixed_cache)) best_fixed_cache = cache;
    const double fixed_pair = (low_cost(loss, HGCD_MODMUL_THRESHOLD) + cache_cost(loss, best_fixed_cache)) * scale;
    lmmp_tune_verbosef(options, "# stage=%s points=%u cache_points=%u best=%u,%u loss_pct=%.5f within_0.1pp_low=%u..%u "
                       "within_0.1pp_cache=%u..%u current=%u,%u current_loss_pct=%.5f\n",
                       label, points, cache_points, best_low, best_cache, best, low_min, low_max, cache_min, cache_max,
                       HGCD_MODMUL_THRESHOLD, HGCD_MODMUL_CACHE_THRESHOLD, current);
    lmmp_tune_verbosef(options, "# stage=%s adjust_only_loss_pct=%.5f current_low_no_cache_loss_pct=%.5f "
                       "current_low_best_cache=%u current_low_best_cache_loss_pct=%.5f\n",
                       label, adjust_only, current_low, best_fixed_cache, fixed_pair);
    if (stage == STAGE_COUNT) {
        char canonical[144], flat[120], losses[96];
        snprintf(canonical, sizeof(canonical), "recommended joint (%s,%s) = (%u,%u)",
                 low_parameter, cache_parameter, best_low, best_cache);
        snprintf(flat, sizeof(flat), "flat range   low=%u..%u cache=%u..%u (within 0.10 pp, all near-optimal pairs)",
                 low_min, low_max, cache_min, cache_max);
        snprintf(losses, sizeof(losses), "loss         %.5f%% recommended, %.5f%% current", best, current);
        const char* const details[] = {flat, losses};
        const lmmp_tune_result_text report = {
            .details = details, .detail_count = ARRAY_SIZE(details), .canonical = canonical,
            .stable_points = points, .total_points = count, .available = true,
        };
        lmmp_tune_print_result_text(&report);
    }
}

static void recommend(const lmmp_tune_options* options, const point* rows, unsigned count, unsigned rounds, int stage) {
    double (*loss)[MAX_N + 2] = lmmp_alloc(PATH_COUNT * sizeof(*loss));
    memset(loss, 0, PATH_COUNT * sizeof(*loss));
    unsigned points = 0, cache_points = 0;
    for (unsigned i = 0; i < count; ++i) {
        const point* row = &rows[i];
        if (stage != STAGE_COUNT && row->stage != stage) continue;
        double adjust = gcd_tune_median(row->adjust_ratios, rounds);
        double cache = gcd_tune_median(row->cache_ratios, rounds);
        if (adjust <= 0 || (row->n >= CACHE_MIN && cache <= 0)) continue;
        double fastest = LMMP_MIN(1., adjust);
        if (cache > 0) fastest = LMMP_MIN(fastest, cache);
        unsigned k = row->n + 1;
        loss[ADJUST][k] += adjust / fastest - 1.;
        loss[MERSENNE][k] += 1. / fastest - 1.;
        if (cache > 0) {
            loss[CACHE][k] += cache / fastest - 1.;
            ++cache_points;
        }
        ++points;
    }

    const char* label = stage == FIRST ? "A" : stage == SECOND ? "B" : "joint";
    if (!points || !cache_points) {
        lmmp_tune_verbosef(options, "stage=%s insufficient stable points\n", label);
        if (stage == STAGE_COUNT)
            lmmp_tune_print_unavailable("insufficient stable HGCD measurements, including cache", points, count);
        lmmp_free(loss);
        return;
    }
    for (int path = ADJUST; path < PATH_COUNT; ++path)
        for (int n = 1; n <= MAX_N + 1; ++n) loss[path][n] += loss[path][n - 1];
    double scale = 100. / points;
    unsigned best_low = MIN_N, best_cache = CACHE_MIN, prefix_low = MIN_N;
    double best = INFINITY;
    for (unsigned cache = MIN_N; cache <= MAX_N + 1; ++cache) {
        if (low_cost(loss, cache) < low_cost(loss, prefix_low)) prefix_low = cache;
        if (cache < CACHE_MIN) continue;
        double candidate = (low_cost(loss, prefix_low) + cache_cost(loss, cache)) * scale;
        if (candidate < best) {
            best = candidate;
            best_low = prefix_low;
            best_cache = cache;
        }
    }

    unsigned low_min = best_low, low_max = best_low, cache_min = best_cache, cache_max = best_cache;
    double suffix_cache = INFINITY, prefix_cost = INFINITY;
    for (unsigned low = MAX_N + 1; low >= MIN_N; --low) {
        if (low >= CACHE_MIN) suffix_cache = LMMP_MIN(suffix_cache, cache_cost(loss, low));
        if ((low_cost(loss, low) + suffix_cache) * scale <= best + 0.1) {
            low_min = LMMP_MIN(low_min, low);
            low_max = LMMP_MAX(low_max, low);
        }
    }
    for (unsigned cache = MIN_N; cache <= MAX_N + 1; ++cache) {
        prefix_cost = LMMP_MIN(prefix_cost, low_cost(loss, cache));
        if (cache >= CACHE_MIN && (prefix_cost + cache_cost(loss, cache)) * scale <= best + 0.1) {
            cache_min = LMMP_MIN(cache_min, cache);
            cache_max = LMMP_MAX(cache_max, cache);
        }
    }
    report_hgcd_stage(options, loss, count, points, cache_points, stage, best_low, best_cache, best,
                      low_min, low_max, cache_min, cache_max);
    lmmp_free(loss);
}

static void configure_options(lmmp_tune_options* options, void* opaque) {
    (void)opaque;
    options->min_ms = 0.20;
    options->max_retry = 1;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    const unsigned rounds = *(const unsigned*)opaque;
    if (HGCD_MODMUL_THRESHOLD < MIN_N || HGCD_MODMUL_THRESHOLD > MAX_N + 1 ||
        HGCD_MODMUL_CACHE_THRESHOLD < CACHE_MIN || HGCD_MODMUL_CACHE_THRESHOLD > MAX_N + 1 ||
        HGCD_MODMUL_THRESHOLD > HGCD_MODMUL_CACHE_THRESHOLD) {
        fputs("current HGCD thresholds are outside the ordered candidate grid\n", stderr);
        return EXIT_FAILURE;
    }

    point* rows = lmmp_alloc((MAX_N - MIN_N + 1) * STAGE_COUNT * sizeof(*rows));
    unsigned count = 0;
    for (int n = MIN_N; n <= MAX_N; ++n) {
        int step = n <= 144 ? 1 : n <= 320 ? 4 : n <= 768 ? 8 : n <= 1536 ? 32 : n <= 6144 ? 64 : 256;
        if (n % step != 0 && abs(n - HGCD_MODMUL_THRESHOLD) > 1 && abs(n - HGCD_MODMUL_CACHE_THRESHOLD) > 1)
            continue;
        if (n > HGCD_RECURSE_THRESHOLD)
            rows[count++] = (point){.n = n, .stage = FIRST};
        rows[count++] = (point){.n = n, .stage = SECOND};
    }
    lmmp_tune_verbosef(options,
                       "# round stage n p matrix_n bn path modulus_n mersenne_us path_us path_over_mersenne "
                       "mersenne_mad path_mad retries stable\n");
    lmmp_tune_progress_begin(progress, "HGCD stages and rounds", count * LMMP_MAX(1U, rounds));
    bool ok = true;
    for (unsigned round = 0; round < LMMP_MAX(1U, rounds) && ok; ++round) {
        unsigned checked = 0, skipped = 0;
        for (unsigned i = 0; i < count && ok; ++i) {
            ok = run_point(&rows[i], round, rounds != 0, options, &checked, &skipped);
            if (ok) lmmp_tune_progress_step(progress, "round=%u n=%d", round + 1, rows[i].n);
        }
        lmmp_tune_verbosef(options, "# round=%u checks_passed=%u stage_B_skipped=%u\n", round + 1, checked, skipped);
    }
    lmmp_tune_progress_finish(progress);
    if (ok && rounds)
        for (int stage = FIRST; stage <= STAGE_COUNT; ++stage)
            recommend(options, rows, count, rounds, stage);
    if (ok && !rounds)
        lmmp_tune_print_unavailable("correctness checks passed in --rounds 0 mode", 0, 0);
    lmmp_free(rows);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char** argv) {
    unsigned rounds = 5;
    static const char* const help[] = {"  --rounds N        odd scan count, default 5; 0 checks results only"};
    const lmmp_tune_param_value parameters[] = {
        {"HGCD_MODMUL_THRESHOLD", (double)HGCD_MODMUL_THRESHOLD, (double)HGCD_MODMUL_THRESHOLD, false, false},
        {"HGCD_MODMUL_CACHE_THRESHOLD", (double)HGCD_MODMUL_CACHE_THRESHOLD, (double)HGCD_MODMUL_CACHE_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = program, .consumer = "First and second HGCD matrix application",
        .params = parameters, .param_count = ARRAY_SIZE(parameters),
        .candidates = "45..16385 and 256..16385, step 1; low <= cache",
        .inputs = "45..16384 limb segmented grid and current boundaries +/-1",
    };
    const lmmp_tune_app app = {
        .spec = &spec, .run = run_tuning,
        .configure_options = configure_options,
        .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = gcd_tune_parse_rounds, .option_context = &rounds,
    };
    return lmmp_tune_main(argc, argv, &app, &rounds);
}
