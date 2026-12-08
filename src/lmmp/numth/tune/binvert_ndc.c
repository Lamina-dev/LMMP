/**
 *  Copyright (C) 2026 HJimmyK (Jericho Knox)
 *
 *  This file is part of LMMP.
 *
 *  LMMP is free software: you can redistribute it and/or modify it
 *  under the terms of the GNU Lesser General Public License as
 *  published by the Free Software Foundation, either version 3 of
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

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/kernels.h"
#include "tune/params.h"
#include "tune/runner.h"

/*
Tune target: BINVERT_N_DC_SPLIT_THRESHOLD and BINVERT_N_DC_MODM_THRESHOLD.
Dispatch: Each recursion level selects full, split or Mersenne from the two lower bounds.
Forced paths: The step wrappers use the same arithmetic as production, with the low inverse
already available.
Equivalence: Compare split and Mersenne against full in alternating pairs.
Predict a root's time from its anchored entry time plus the per-level deltas.
Scoring: Score ordered threshold pairs jointly, with each root weighted equally.
Oracle: Check the recommendation or an explicit candidate through the full entry.
*/
enum {
    MIN_NODE = 5,
    ROOT_MAX_N = 16384,
    ROOT_CAP = 256,
    NODE_CAP = 1024,
    MAX_LEVELS = 16,
    SPLIT_CAND_MAX = 32,
    MODM_CAND_MIN = 192,
    MODM_CAND_MAX = 768,
    MODM_CAND_STEP = 16,
    SPLIT_CAND_CAP = SPLIT_CAND_MAX - MIN_NODE + 2,
    MODM_CAND_CAP = (MODM_CAND_MAX - MODM_CAND_MIN) / MODM_CAND_STEP + 2,
    GT_BASE_POINTS = 8,
    GT_CAP = GT_BASE_POINTS + 4 * 3,
    DETAIL_CAP = GT_CAP + 5,
    DETAIL_LEN = 224
};

typedef enum { RUNG_FULL = 0, RUNG_SPLIT = 1, RUNG_MODM = 2 } rung_kind;

typedef void (*rung_fn)(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);

static const rung_fn rung_table[3] = {lmmp_tune_bn_full_, lmmp_tune_bn_split_, lmmp_tune_bn_modm_};

typedef struct {
    mp_size_t split, modm;
} thresholds;

/* 单档直测：numa 是 n limb 的操作数 A，xlo 是 A 低半的参考逆元，只读 */
typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr xlo;
    mp_size_t n;
    mp_ptr tp;
    rung_kind rung;
} step_context;

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t n;
    mp_ptr tp;
    thresholds bound;
} entry_context;

typedef struct {
    mp_size_t n;
    double delta[3];
    bool stable;
} node_entry;

typedef struct {
    mp_size_t n;
    mp_size_t level_count;
    unsigned node_idx[MAX_LEVELS];
    rung_kind deployed[MAX_LEVELS];
    double base_us;
    bool stable;
    bool usable;
} root_entry;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, ref, prod, tp, work;
    node_entry nodes[NODE_CAP];
    unsigned node_count;
    root_entry roots[ROOT_CAP];
    unsigned root_count;
    mp_size_t cand_split[SPLIT_CAND_CAP];
    unsigned split_count;
    mp_size_t cand_modm[MODM_CAND_CAP];
    unsigned modm_count;
    double scores_split[SPLIT_CAND_CAP];
    unsigned long counts_split[SPLIT_CAND_CAP];
    double scores_modm[MODM_CAND_CAP];
    unsigned long counts_modm[MODM_CAND_CAP];
    thresholds saved;
    thresholds best;
    thresholds probe;
    bool have_probe;
    double current_loss;
    unsigned stable_roots;
    unsigned stable_nodes;
    bool have_joint;
    lmmp_tune_run_spec* spec;
} tune_state;

/* ---------- 候选轴 ---------- */

static void build_axis(mp_size_t* arr, unsigned* count, mp_size_t lo, mp_size_t hi, mp_size_t step,
                       mp_size_t current) {
    for (mp_size_t v = lo; v <= hi; v += step) {
        if (v > current && (*count == 0 || arr[*count - 1] < current))
            arr[(*count)++] = current;
        arr[(*count)++] = v;
    }
    if (arr[*count - 1] < current)
        arr[(*count)++] = current;
}

static void build_candidates(tune_state* state) {
    build_axis(state->cand_split, &state->split_count, MIN_NODE, SPLIT_CAND_MAX, 1, state->saved.split);
    build_axis(state->cand_modm, &state->modm_count, MODM_CAND_MIN, MODM_CAND_MAX, MODM_CAND_STEP,
               state->saved.modm);
}

/* ---------- 分派镜像与递归梯子 ---------- */

static rung_kind rung_for(mp_size_t n, thresholds t) {
    if (n < t.split) return RUNG_FULL;
    if (n < t.modm) return RUNG_SPLIT;
    return RUNG_MODM;
}

static unsigned add_node(tune_state* state, mp_size_t s) {
    for (unsigned i = 0; i < state->node_count; ++i)
        if (state->nodes[i].n == s) return i;
    if (state->node_count >= NODE_CAP) return state->node_count;
    state->nodes[state->node_count] = (node_entry){.n = s};
    return state->node_count++;
}

static int build_roots(tune_state* state) {
    for (mp_size_t n = MIN_NODE; n <= ROOT_MAX_N;) {
        if (state->root_count >= ROOT_CAP) return EXIT_FAILURE;
        root_entry* root = &state->roots[state->root_count++];
        root->n = n;
        for (mp_size_t s = n; s >= MIN_NODE && root->level_count < MAX_LEVELS; s = (s + 1) / 2) {
            root->node_idx[root->level_count] = add_node(state, s);
            if (root->node_idx[root->level_count] >= NODE_CAP) return EXIT_FAILURE;
            root->deployed[root->level_count] = rung_for(s, state->saved);
            ++root->level_count;
        }
        if (n < 64)
            n += 1;
        else if (n < MODM_CAND_MIN)
            n += 16;
        else if (n <= MODM_CAND_MAX)
            /* 同时采样候选尺寸和下一奇数，覆盖梅森模长取整的差异。 */
            n += n % MODM_CAND_STEP == 0 ? 1 : MODM_CAND_STEP - 1;
        else if (n == MODM_CAND_MAX + 1)
            n = MODM_CAND_MAX + 64;
        else if (n < 2048)
            n += 64;
        else
            n += 512;
    }
    state->spec->total_points = state->root_count + state->node_count * 2 + GT_CAP;
    return EXIT_SUCCESS;
}

/* ---------- 缓冲与生命周期 ---------- */

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved.split < MIN_NODE || state->saved.split >= state->saved.modm) {
        fputs("invalid current binvert thresholds\n", stderr);
        return EXIT_FAILURE;
    }
    build_candidates(state);
    const mp_size_t cap = ROOT_MAX_N;
    state->storage = alloc_limbs(8 * cap);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    mp_ptr p = state->storage;
    state->numa = p; p += cap;
    state->ref = p; p += cap;
    state->prod = p; p += 2 * cap;
    state->tp = p; p += 3 * cap;
    state->work = p;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    lmmp_tune_BINVERT_N_DC_SPLIT_THRESHOLD = state->saved.split;
    lmmp_tune_BINVERT_N_DC_MODM_THRESHOLD = state->saved.modm;
    if (state->storage != NULL) lmmp_free(state->storage);
}

/* ---------- 路径回调 ---------- */

static void bind_noop(void* opaque) {
    (void)opaque;
}

static void bind_entry(void* opaque) {
    entry_context* context = opaque;
    lmmp_tune_BINVERT_N_DC_SPLIT_THRESHOLD = context->bound.split;
    lmmp_tune_BINVERT_N_DC_MODM_THRESHOLD = context->bound.modm;
}

static void reset_step(void* opaque) {
    step_context* context = opaque;
    lmmp_zero(context->dst, context->n);
    lmmp_copy(context->dst, context->xlo, (context->n + 1) / 2);
}

static void reset_entry(void* opaque) {
    entry_context* context = opaque;
    lmmp_zero(context->dst, context->n);
}

static mp_limb_t call_step(void* opaque) {
    step_context* context = opaque;
    rung_table[context->rung](context->dst, context->numa, context->n, context->tp);
    mp_size_t h = (context->n + 1) / 2;
    return context->dst[h] ^ context->dst[context->n - 1];
}

static mp_limb_t call_entry(void* opaque) {
    entry_context* context = opaque;
    lmmp_binvert_n_dc_(context->dst, context->numa, context->n, context->tp);
    return context->dst[0] ^ context->dst[context->n - 1];
}

/* ---------- 正确性 ---------- */

static void fill_input(tune_state* state, mp_size_t n, unsigned long long seed) {
    fill_random(state->numa, n, (mp_limb_t)(seed + 8 * n + 1));
    state->numa[0] |= 1;
}

static void reference_inverse(tune_state* state, mp_size_t n) {
    bind_entry(&(entry_context){.bound = state->saved});
    lmmp_zero(state->ref, n);
    lmmp_binvert_n_dc_(state->ref, state->numa, n, state->tp);
}

static int check_identity(mp_srcptr numa, mp_srcptr x, mp_size_t n, mp_ptr prod) {
    lmmp_mul_n_(prod, numa, x, n);
    if (prod[0] != 1) return 0;
    for (mp_size_t i = 1; i < n; ++i)
        if (prod[i] != 0) return 0;
    return 1;
}

static int check_rung(tune_state* state, mp_size_t n, rung_kind rung) {
    mp_size_t h = (n + 1) / 2;
    lmmp_zero(state->work, n);
    lmmp_copy(state->work, state->ref, h);
    rung_table[rung](state->work, state->numa, n, state->tp);
    return lmmp_cmp_(state->work, state->ref, n) == 0;
}

static int check_entry(tune_state* state, mp_size_t n, thresholds bound) {
    bind_entry(&(entry_context){.bound = bound});
    lmmp_zero(state->work, n);
    lmmp_binvert_n_dc_(state->work, state->numa, n, state->tp);
    int ok = lmmp_cmp_(state->work, state->ref, n) == 0 &&
             check_identity(state->numa, state->work, n, state->prod);
    bind_entry(&(entry_context){.bound = state->saved});
    return ok;
}

/* ---------- 测量 ---------- */

static int measure_rung(tune_state* state, node_entry* node, rung_kind rung, const lmmp_tune_options* options) {
    step_context full = {.dst = state->work, .numa = state->numa, .xlo = state->ref, .n = node->n,
                         .tp = state->tp, .rung = RUNG_FULL};
    step_context other = full;
    other.rung = rung;
    const lmmp_tune_bench full_bench = {
        .bind = bind_noop, .reset = reset_step, .call = call_step, .context = &full};
    const lmmp_tune_bench other_bench = {
        .bind = bind_noop, .reset = reset_step, .call = call_step, .context = &other};
    double full_us, full_mad, other_us, other_mad;
    unsigned retries;
    bool stable;
    if (!lmmp_tune_measure_pair(&full_bench, &other_bench, options, &full_us, &full_mad, &other_us, &other_mad,
                                &retries, &stable))
        return EXIT_FAILURE;
    node->delta[rung] = other_us - full_us;
    node->stable &= stable;
    lmmp_tune_verbosef(options, "node n=%llu rung=%d us=%.6f full_us=%.6f delta=%.6f mad=%.6f full_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)node->n, (int)rung, other_us, full_us, node->delta[rung],
                       other_mad, full_mad, retries, stable);
    return EXIT_SUCCESS;
}

static int measure_node(tune_state* state, unsigned idx, const lmmp_tune_options* options) {
    node_entry* node = &state->nodes[idx];
    const mp_size_t n = node->n;
    fill_input(state, n, options->seed);
    reference_inverse(state, n);
    if (!check_identity(state->numa, state->ref, n, state->prod)) {
        fprintf(stderr, "reference inverse identity mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    for (int rung = 0; rung < 3; ++rung) {
        if (!check_rung(state, n, (rung_kind)rung)) {
            fprintf(stderr, "rung %d mismatch at n=%llu\n", rung, (unsigned long long)n);
            return EXIT_FAILURE;
        }
    }
    node->stable = true;
    for (int rung = RUNG_SPLIT; rung <= RUNG_MODM; ++rung) {
        if (measure_rung(state, node, (rung_kind)rung, options) != EXIT_SUCCESS)
            return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

static int measure_root(tune_state* state, unsigned idx, const lmmp_tune_options* options) {
    root_entry* root = &state->roots[idx];
    const mp_size_t n = root->n;
    fill_input(state, n, options->seed);
    reference_inverse(state, n);
    if (!check_identity(state->numa, state->ref, n, state->prod)) {
        fprintf(stderr, "root inverse identity mismatch at n=%llu\n", (unsigned long long)n);
        return EXIT_FAILURE;
    }
    entry_context context = {.dst = state->work, .numa = state->numa, .n = n, .tp = state->tp, .bound = state->saved};
    const lmmp_tune_bench bench = {
        .bind = bind_entry, .reset = reset_entry, .call = call_entry, .context = &context};
    double mad;
    unsigned retries;
    if (!lmmp_tune_measure(&bench, options, &root->base_us, &mad, &retries)) return EXIT_FAILURE;
    root->stable = mad <= options->mad_limit;
    lmmp_tune_verbosef(options, "root n=%llu base_us=%.6f mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)n, root->base_us, mad, retries, root->stable);
    return EXIT_SUCCESS;
}

/* ---------- 评分 ---------- */

static void mark_usable(tune_state* state) {
    for (unsigned r = 0; r < state->root_count; ++r) {
        root_entry* root = &state->roots[r];
        root->usable = root->stable;
        for (mp_size_t i = 0; i < root->level_count && root->usable; ++i) {
            const node_entry* node = &state->nodes[root->node_idx[i]];
            root->usable = node->stable;
        }
        if (root->usable) ++state->stable_roots;
    }
}

/* 预测耗时按该根现值基线归一化：绝对耗时会让大尺寸根主导均值，把中间区的差异稀释掉 */
static double predicted_ratio(const tune_state* state, const root_entry* root, thresholds cand) {
    double total = root->base_us;
    for (mp_size_t i = 0; i < root->level_count; ++i) {
        const node_entry* node = &state->nodes[root->node_idx[i]];
        total += node->delta[rung_for(node->n, cand)] - node->delta[root->deployed[i]];
    }
    return root->base_us > 0.0 ? total / root->base_us : 1.0;
}

static void accumulate_axes(tune_state* state) {
    for (unsigned r = 0; r < state->root_count; ++r) {
        const root_entry* root = &state->roots[r];
        if (!root->usable) continue;
        for (unsigned i = 0; i < state->split_count; ++i) {
            thresholds cand = {state->cand_split[i], state->saved.modm};
            if (cand.split >= cand.modm) continue;
            state->scores_split[i] += predicted_ratio(state, root, cand);
            ++state->counts_split[i];
        }
        for (unsigned i = 0; i < state->modm_count; ++i) {
            thresholds cand = {state->saved.split, state->cand_modm[i]};
            if (cand.split >= cand.modm) continue;
            state->scores_modm[i] += predicted_ratio(state, root, cand);
            ++state->counts_modm[i];
        }
    }
}

static void find_joint(tune_state* state) {
    if (state->stable_roots == 0) return;
    state->best = state->saved;
    state->have_joint = true;
    double best_sum = (double)state->stable_roots;
    for (unsigned a = 0; a < state->split_count; ++a) {
        for (unsigned b = 0; b < state->modm_count; ++b) {
            thresholds cand = {state->cand_split[a], state->cand_modm[b]};
            if (cand.split >= cand.modm) continue;
            double sum = 0.0;
            for (unsigned r = 0; r < state->root_count; ++r) {
                if (state->roots[r].usable)
                    sum += predicted_ratio(state, &state->roots[r], cand);
            }
            if (sum < best_sum) {
                best_sum = sum;
                state->best = cand;
            }
        }
    }
}

static void joint_loss(tune_state* state) {
    double best_sum = 0.0, cur_sum = 0.0;
    for (unsigned r = 0; r < state->root_count; ++r) {
        if (!state->roots[r].usable) continue;
        best_sum += predicted_ratio(state, &state->roots[r], state->best);
        cur_sum += predicted_ratio(state, &state->roots[r], state->saved);
    }
    state->current_loss = best_sum > 0.0 ? (cur_sum - best_sum) / best_sum * 100.0 : 0.0;
}

/* ---------- 地面真值 ---------- */

static void add_boundary_points(mp_size_t* points, unsigned* count, mp_size_t threshold) {
    if (threshold > ROOT_MAX_N + 1) return;
    for (mp_size_t n = threshold - 1; n <= threshold + 1; ++n) {
        if (n < MIN_NODE || n > ROOT_MAX_N) continue;
        unsigned pos = 0;
        while (pos < *count && points[pos] < n) ++pos;
        if (pos < *count && points[pos] == n) continue;
        memmove(points + pos + 1, points + pos, (*count - pos) * sizeof(*points));
        points[pos] = n;
        ++*count;
    }
}

static int ground_truth(tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress,
                        char details[][DETAIL_LEN], unsigned* detail_count) {
    mp_size_t points[GT_CAP] = {16, 40, 128, 384, 512, 768, 2048, 8192};
    unsigned point_count = GT_BASE_POINTS;
    const thresholds comparison = state->have_probe ? state->probe : state->best;
    add_boundary_points(points, &point_count, state->saved.split);
    add_boundary_points(points, &point_count, state->saved.modm);
    add_boundary_points(points, &point_count, comparison.split);
    add_boundary_points(points, &point_count, comparison.modm);
    for (unsigned i = 0; i < point_count; ++i) {
        const mp_size_t n = points[i];
        fill_input(state, n, options->seed);
        reference_inverse(state, n);
        if (!check_entry(state, n, comparison) || !check_entry(state, n, state->saved)) {
            fprintf(stderr, "ground-truth inverse mismatch at n=%llu\n", (unsigned long long)n);
            return EXIT_FAILURE;
        }
        entry_context rec = {.dst = state->work, .numa = state->numa, .n = n, .tp = state->tp, .bound = comparison};
        entry_context cur = {.dst = state->work, .numa = state->numa, .n = n, .tp = state->tp, .bound = state->saved};
        const lmmp_tune_bench rec_bench = {
            .bind = bind_entry, .reset = reset_entry, .call = call_entry, .context = &rec};
        const lmmp_tune_bench cur_bench = {
            .bind = bind_entry, .reset = reset_entry, .call = call_entry, .context = &cur};
        double rec_us, rec_mad, cur_us, cur_mad;
        unsigned retries;
        bool stable;
        if (!lmmp_tune_measure_pair(&rec_bench, &cur_bench, options, &rec_us, &rec_mad, &cur_us, &cur_mad, &retries,
                                    &stable)) {
            fprintf(stderr, "ground-truth measurement failed at n=%llu\n", (unsigned long long)n);
            return EXIT_FAILURE;
        }
        const double ratio = cur_us > 0.0 ? rec_us / cur_us : 0.0;
        snprintf(details[*detail_count], DETAIL_LEN, "ground n=%-6llu rec/cur=%.4f stable=%d",
                 (unsigned long long)n, ratio, stable);
        ++*detail_count;
        lmmp_tune_verbosef(options, "ground n=%llu rec_us=%.6f cur_us=%.6f ratio=%.6f stable=%d\n",
                           (unsigned long long)n, rec_us, cur_us, ratio, stable);
        lmmp_tune_progress_step(progress, "ground n=%llu", (unsigned long long)n);
    }
    return EXIT_SUCCESS;
}

/* ---------- 结果输出 ---------- */

static void append_axis(char* detail, const char* name, const mp_size_t* candidates, unsigned count,
                        const double* scores, const unsigned long* counts, mp_size_t current,
                        const tune_state* state) {
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d(
        name, scores, counts, 0, (int)count - 1, 0, state->stable_roots, state->root_count);
    if (!result.available) {
        snprintf(detail, DETAIL_LEN, "axis %-30s unavailable", name);
    } else {
        snprintf(detail, DETAIL_LEN, "axis %-30s rec=%-5llu cur=%-5llu flat=[%llu,%llu]%s", name,
                 (unsigned long long)candidates[(unsigned)result.recommended], (unsigned long long)current,
                 (unsigned long long)candidates[(unsigned)result.flat_low],
                 (unsigned long long)candidates[(unsigned)result.flat_high], result.at_boundary ? " edge" : "");
    }
}

static int finish_tuning(tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    accumulate_axes(state);
    find_joint(state);
    char details[DETAIL_CAP][DETAIL_LEN];
    unsigned detail_count = 0;
    append_axis(details[detail_count++], "BINVERT_N_DC_SPLIT_THRESHOLD", state->cand_split, state->split_count,
                state->scores_split, state->counts_split, state->saved.split, state);
    append_axis(details[detail_count++], "BINVERT_N_DC_MODM_THRESHOLD", state->cand_modm, state->modm_count,
                state->scores_modm, state->counts_modm, state->saved.modm, state);
    char canonical[DETAIL_LEN];
    if (state->have_joint) {
        joint_loss(state);
        snprintf(details[detail_count++], DETAIL_LEN, "joint best (%llu,%llu) loss=+0.000 pp",
                 (unsigned long long)state->best.split, (unsigned long long)state->best.modm);
        snprintf(details[detail_count++], DETAIL_LEN, "current    (%llu,%llu) loss=%+.3f pp",
                 (unsigned long long)state->saved.split, (unsigned long long)state->saved.modm, state->current_loss);
        snprintf(canonical, sizeof(canonical),
                 "recommended joint (BINVERT_N_DC_SPLIT_THRESHOLD,BINVERT_N_DC_MODM_THRESHOLD) = (%llu,%llu)",
                 (unsigned long long)state->best.split, (unsigned long long)state->best.modm);
    }
    if (state->have_probe)
        snprintf(details[detail_count++], DETAIL_LEN, "ground vs  (%llu,%llu)",
                 (unsigned long long)state->probe.split, (unsigned long long)state->probe.modm);
    if ((state->have_joint || state->have_probe) &&
        ground_truth(state, options, progress, details, &detail_count) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    lmmp_tune_progress_sync_total(progress);
    lmmp_tune_progress_finish(progress);
    const char* detail_ptrs[DETAIL_CAP];
    for (unsigned i = 0; i < detail_count; ++i) detail_ptrs[i] = details[i];
    const lmmp_tune_result_text text = {
        .details = detail_ptrs,
        .detail_count = detail_count,
        .canonical = state->have_joint ? canonical : NULL,
        .available = state->have_joint,
        .reason = state->have_joint ? NULL : "no stable measurement points",
        .stable_points = state->stable_roots,
        .total_points = state->root_count,
        .quality_scope = "stable roots; each axis holds the other threshold at current",
    };
    lmmp_tune_print_result_text(&text);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (unsigned i = 0; i < state->node_count; ++i) {
        if (measure_node(state, i, options) != EXIT_SUCCESS) return EXIT_FAILURE;
        const node_entry* node = &state->nodes[i];
        if (node->stable) ++state->stable_nodes;
        for (int rung = RUNG_SPLIT; rung <= RUNG_MODM; ++rung)
            lmmp_tune_progress_step(progress, "node n=%llu rung=%d", (unsigned long long)node->n, rung);
    }
    for (unsigned i = 0; i < state->root_count; ++i) {
        if (measure_root(state, i, options) != EXIT_SUCCESS) return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "root n=%llu", (unsigned long long)state->roots[i].n);
    }
    mark_usable(state);
    lmmp_tune_verbosef(options, "summary stable_roots=%u/%u stable_nodes=%u/%u\n", state->stable_roots,
                       state->root_count, state->stable_nodes, state->node_count);
    return finish_tuning(state, options, progress);
}

static bool parse_option(void* opaque, const char* option, const char* value) {
    tune_state* state = opaque;
    if (strcmp(option, "--candidate") != 0) {
        fprintf(stderr, "unknown option '%s'\n", option);
        return false;
    }
    unsigned long long values[2];
    const char* p = value;
    for (unsigned i = 0; i < ARRAY_SIZE(values); ++i) {
        char* end;
        errno = 0;
        values[i] = strtoull(p, &end, 10);
        const char delimiter = i == 0 ? ',' : '\0';
        if (*p < '0' || *p > '9' || errno != 0 || *end != delimiter) {
            fprintf(stderr, "--candidate requires SPLIT,MODM with %d <= SPLIT < MODM\n", MIN_NODE);
            return false;
        }
        p = end + 1;
    }
    if (values[0] < MIN_NODE || values[0] >= values[1]) {
        fprintf(stderr, "--candidate requires SPLIT,MODM with %d <= SPLIT < MODM\n", MIN_NODE);
        return false;
    }
    state->probe = (thresholds){(mp_size_t)values[0], (mp_size_t)values[1]};
    state->have_probe = true;
    return true;
}

static const lmmp_tune_param_value params[] = {
    {.name = "BINVERT_N_DC_SPLIT_THRESHOLD",
     .default_value = (double)BINVERT_N_DC_SPLIT_THRESHOLD,
     .current_value = (double)BINVERT_N_DC_SPLIT_THRESHOLD},
    {.name = "BINVERT_N_DC_MODM_THRESHOLD",
     .default_value = (double)BINVERT_N_DC_MODM_THRESHOLD,
     .current_value = (double)BINVERT_N_DC_MODM_THRESHOLD},
};

static char probe_line[DETAIL_LEN];

static const char* const extra_info[] = {
    "ladder=ceil(n/2) is threshold-independent; candidates only change each node's rung",
    "oracle=each rung matches the reference inverse; bound entries also satisfy a*x==1",
    probe_line,
};

static const char* const extra_help[] = {
    "  --candidate SPLIT,MODM compare these thresholds against current through the full entry",
};

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    if (state->have_probe)
        snprintf(probe_line, sizeof(probe_line), "candidate=(%llu,%llu) replaces the joint best in ground truth",
                 (unsigned long long)state->probe.split, (unsigned long long)state->probe.modm);
    else
        snprintf(probe_line, sizeof(probe_line), "candidate=none; ground truth compares the joint best with current");
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    lmmp_tune_run_spec spec = {
        .program = "tune_numth_binvert_ndc",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_binvert_n_dc_ per-level rung dispatch",
        .params = params,
        .param_count = ARRAY_SIZE(params),
        .candidates = "SPLIT 5..32 step 1; MODM 192..768 step 16; include current",
        .inputs = "root n=5..16384 ladder; per-node rung steps at ceil-halved sizes",
        .limitation = "score is a per-root normalized prediction; ground truth cross-checks the full entry",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .extra_help = extra_help,
        .extra_help_count = ARRAY_SIZE(extra_help),
        .option_fn = parse_option,
        .option_context = &state,
        .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    state.spec = &spec;
    state.saved = (thresholds){lmmp_tune_BINVERT_N_DC_SPLIT_THRESHOLD, lmmp_tune_BINVERT_N_DC_MODM_THRESHOLD};
    if (build_roots(&state) != EXIT_SUCCESS) {
        fputs("binvert tuning grid exceeds capacity\n", stderr);
        return EXIT_FAILURE;
    }
    return lmmp_tune_main(argc, argv, &app, &state);
}
