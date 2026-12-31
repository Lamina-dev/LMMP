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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "impl/lmmp_macro.h"
#include "impl/mul_ssa.h"
#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"


/*
Tune target: MUL_MERSENNE_FERMAT_THRESHOLD.
Dispatch: Each recursive level in mrs_mul_core switches its mod B^n + 1
half-domain product to lmmp_ssa_mul_fermat_ when n >= threshold and feasible.
Forced paths: Coarse scan binds candidate thresholds on the full dc entry; fine
scan binds one representative threshold per recursive path class.
Equivalence: Within each fine-scan level, thresholds in the same path class
execute identical recursive splits; settled low/high intervals without extra
deep/upper paths are interpolated linearly.
Scoring: Coarse scan locates a +/-128 window; fine scan scores every integer
candidate in that window equally over rn = 2*n, 4*n, 8*n.
Oracle: Default and bound dc outputs must match no-fermat dc and a full-product
Mersenne fold.
*/
enum {
    MIN_N = 256, MAX_N = 4096, STEP_N = 128,
    CAND_MIN = 128, CAND_MAX = 2048, COARSE_STEP = 64,
    FINE_HALF_WIDTH = 128, FINE_LEVELS = 3, FINE_MAX_SHIFTS = 1, FINE_EDGE_MARGIN = 16,
    FINE_MAX_RN = (1 << FINE_LEVELS) * CAND_MAX, MAX_COARSE_CANDS = CAND_MAX / COARSE_STEP + 1,
    FINE_CAP = 2 * FINE_HALF_WIDTH + 1, REF_DISABLE = 1u << 20
};
LMMP_STATIC_ASSERT(2 * FINE_HALF_WIDTH < 3 * CAND_MIN, "fine window too wide for the per-point path classes");

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_srcptr numb;
    mp_size_t rn;
    mp_size_t bind_threshold;
} measure_context;

typedef struct {
    mp_ptr out, ref_out, oracle_out, full;
} work_buffers;

typedef struct {
    double low_us, high_us, extra_us;
    bool deep, upper, measured, stable;
} fine_point;

typedef struct {
    const lmmp_tune_options* options;
    lmmp_tune_progress* progress;
    const work_buffers* work;
    mp_ptr numa;
    mp_size_t saved_threshold;
    int level;
    mp_size_t cand_min, cand_max;
    mp_size_t ns[FINE_CAP];
    fine_point pts[FINE_CAP];
    unsigned count, stable, unstable;
} fine_scan;

typedef struct {
    mp_ptr storage, full, numa;
    work_buffers work;
    mp_size_t cands[MAX_COARSE_CANDS];
    int cand_count;
    double coarse_scores[MAX_COARSE_CANDS];
    unsigned long coarse_counts[MAX_COARSE_CANDS];
    double fine_scores[CAND_MAX + 1];
    unsigned long fine_counts[CAND_MAX + 1];
    mp_size_t saved_threshold;
    unsigned coarse_stable, coarse_unstable, fine_stable, fine_unstable;
    bool threshold_saved;
} tune_state;

static void bind_threshold(void* opaque) {
    measure_context* context = opaque;
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = context->bind_threshold;
}

static void reset_output(void* opaque) {
    measure_context* context = opaque;
    lmmp_zero(context->dst, context->rn);
}

static mp_limb_t call_dc(void* opaque) {
    measure_context* context = opaque;
    lmmp_mul_mersenne_dc_(context->dst, context->rn, context->numa, context->rn, context->numb, context->rn);
    return context->dst[0] + context->dst[context->rn - 1];
}

static void mersenne_oracle(mp_ptr r, mp_size_t rn, mp_srcptr a, mp_srcptr b, mp_ptr full) {
    lmmp_zero(full, 2 * rn + 2);
    lmmp_mul_n_(full, a, b, rn);
    const mp_limb_t cy = lmmp_add_n_(r, full, full + rn, rn);
    lmmp_inc_1(r, cy);
    mp_size_t i = 0;
    while (i < rn && r[i] == ~(mp_limb_t)0) ++i;
    if (i == rn) lmmp_zero(r, rn);
}

static int fermat_usable(mp_size_t n) {
    lmmp_ssa_spec_t spec;
    return lmmp_ssa_choose_single_(&spec, n, 1, 1, 0);
}

static int build_coarse(mp_size_t* cands) {
    int count = 0;
    for (mp_size_t c = CAND_MIN; c <= CAND_MAX; c += COARSE_STEP)
        if (fermat_usable(c))
            cands[count++] = c;
    return count;
}

static int best_index(const double* scores, const unsigned long* counts, int cand_count) {
    int best = 0;
    for (int i = 1; i < cand_count; ++i)
        if (counts[i] && scores[i] / counts[i] < scores[best] / counts[best])
            best = i;
    return best;
}

static int scan_coarse(tune_state* state, mp_size_t rn, const lmmp_tune_options* options) {
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = state->saved_threshold;
    lmmp_mul_mersenne_dc_(state->work.out, rn, state->numa, rn, state->numa, rn);
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = REF_DISABLE;
    lmmp_mul_mersenne_dc_(state->work.ref_out, rn, state->numa, rn, state->numa, rn);
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = state->saved_threshold;
    mersenne_oracle(state->work.oracle_out, rn, state->numa, state->numa, state->work.full);
    if (lmmp_cmp_(state->work.out, state->work.ref_out, rn) != 0 ||
        lmmp_cmp_(state->work.out, state->work.oracle_out, rn) != 0) {
        fprintf(stderr, "mersenne fermat result mismatch at rn=%llu\n", (unsigned long long)rn);
        return EXIT_FAILURE;
    }

    measure_context ref_ctx = {.dst = state->work.ref_out, .numa = state->numa, .numb = state->numa,
                               .rn = rn, .bind_threshold = REF_DISABLE};
    lmmp_tune_bench ref_bench = {.bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &ref_ctx};
    double ref_us, ref_mad;
    unsigned ref_retries;
    if (!lmmp_tune_measure(&ref_bench, options, &ref_us, &ref_mad, &ref_retries))
        return EXIT_FAILURE;
    const bool ref_stable = ref_mad <= options->mad_limit;
    lmmp_tune_verbosef(options, "# coarse rn=%llu ref_us=%.6f ref_mad=%.6f retries=%u stable=%d\n",
                       (unsigned long long)rn, ref_us, ref_mad, ref_retries, ref_stable);

    for (int ci = 0; ci < state->cand_count; ++ci) {
        measure_context ctx = {.dst = state->work.out, .numa = state->numa, .numb = state->numa,
                               .rn = rn, .bind_threshold = state->cands[ci]};
        lmmp_tune_bench bench = {.bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &ctx};
        double us, mad;
        unsigned retries;
        if (!lmmp_tune_measure(&bench, options, &us, &mad, &retries))
            return EXIT_FAILURE;
        const bool stable = mad <= options->mad_limit && ref_stable;
        if (stable) ++state->coarse_stable;
        else ++state->coarse_unstable;
        lmmp_tune_verbosef(options, "# deployed rn=%llu T=%llu us=%.6f mad=%.6f ratio=%.4f retries=%u stable=%d\n",
                           (unsigned long long)rn, (unsigned long long)state->cands[ci], us, mad, us / ref_us,
                           retries, stable);
        state->coarse_scores[ci] += us;
        ++state->coarse_counts[ci];
    }
    return EXIT_SUCCESS;
}

static int verify_fine_gates(fine_scan* scan, mp_size_t rn, const mp_size_t* gates, int count) {
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = REF_DISABLE;
    lmmp_mul_mersenne_dc_(scan->work->ref_out, rn, scan->numa, rn, scan->numa, rn);
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = scan->saved_threshold;
    mersenne_oracle(scan->work->oracle_out, rn, scan->numa, scan->numa, scan->work->full);
    if (lmmp_cmp_(scan->work->ref_out, scan->work->oracle_out, rn) != 0) {
        fprintf(stderr, "mersenne fermat ref/oracle mismatch at rn=%llu\n", (unsigned long long)rn);
        return EXIT_FAILURE;
    }
    for (int gi = 0; gi < count; ++gi) {
        lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = gates[gi];
        lmmp_mul_mersenne_dc_(scan->work->out, rn, scan->numa, rn, scan->numa, rn);
        if (lmmp_cmp_(scan->work->out, scan->work->ref_out, rn) != 0) {
            lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = scan->saved_threshold;
            fprintf(stderr, "mersenne fermat result mismatch at rn=%llu T=%llu\n", (unsigned long long)rn,
                    (unsigned long long)gates[gi]);
            return EXIT_FAILURE;
        }
    }
    lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = scan->saved_threshold;
    return EXIT_SUCCESS;
}

static int measure_fine_idx(void* opaque, unsigned index) {
    fine_scan* scan = opaque;
    const mp_size_t n = scan->ns[index];
    const mp_size_t rn = ((mp_size_t)1 << scan->level) * n;
    fine_point* pt = &scan->pts[index];
    pt->deep = n >= 2 * scan->cand_min && (n & 1) == 0 && n >= MUL_MERSENNE_DC_THRESHOLD && fermat_usable(n / 2);
    pt->upper = scan->level >= 2 && 2 * n < scan->cand_max && fermat_usable(2 * n);
    const mp_size_t extra_gate = pt->deep ? n / 2 : 2 * n + 1;
    fill_random(scan->numa, rn, (mp_limb_t)(scan->options->seed + 4 * rn + 2));

    const mp_size_t gates[4] = {scan->saved_threshold, n + 1, n, extra_gate};
    if (verify_fine_gates(scan, rn, gates, (pt->deep || pt->upper) ? 4 : 3) != EXIT_SUCCESS)
        return EXIT_FAILURE;

    measure_context low_ctx = {.dst = scan->work->out, .numa = scan->numa, .numb = scan->numa, .rn = rn, .bind_threshold = n + 1};
    measure_context high_ctx = low_ctx;
    high_ctx.bind_threshold = n;
    lmmp_tune_bench low_bench = {.bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &low_ctx};
    lmmp_tune_bench high_bench = {.bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &high_ctx};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, scan->options, &pt->low_us, &low_mad,
                                &pt->high_us, &high_mad, &retries, &pt->stable))
        return EXIT_FAILURE;

    if (pt->deep || pt->upper) {
        measure_context extra_ctx = low_ctx;
        extra_ctx.bind_threshold = extra_gate;
        lmmp_tune_bench extra_bench = {.bind = bind_threshold, .reset = reset_output, .call = call_dc, .context = &extra_ctx};
        double extra_mad;
        unsigned extra_retries;
        if (!lmmp_tune_measure(&extra_bench, scan->options, &pt->extra_us, &extra_mad, &extra_retries))
            return EXIT_FAILURE;
        pt->stable = pt->stable && extra_mad <= scan->options->mad_limit;
    }
    pt->measured = true;
    if (pt->stable) ++scan->stable;
    else ++scan->unstable;
    lmmp_tune_verbosef(scan->options, "# fine n=%llu level=%d rn=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f stable=%d\n",
                       (unsigned long long)n, scan->level, (unsigned long long)rn, pt->low_us, low_mad,
                       pt->high_us, high_mad, pt->stable);
    lmmp_tune_progress_step(scan->progress, "fine n=%llu layer=%d", (unsigned long long)n, scan->level);
    return EXIT_SUCCESS;
}

static int fine_winner(const fine_point* pt, double margin) {
    if (!pt->stable || pt->deep || pt->upper) return 0;
    if (pt->low_us > (1.0 + margin) * pt->high_us) return 1;
    if (pt->high_us > (1.0 + margin) * pt->low_us) return -1;
    return 0;
}

static bool fine_interval_settled(const void* opaque, unsigned left, unsigned mid, unsigned right) {
    const fine_scan* scan = opaque;
    const double margin = fmax(0.03, scan->options->mad_limit);
    const int winner = fine_winner(&scan->pts[mid], margin);
    return winner != 0 && fine_winner(&scan->pts[left], margin) == winner &&
           fine_winner(&scan->pts[right], margin) == winner;
}

static void score_fine_level(const fine_scan* scan, double* scores, unsigned long* counts) {
    unsigned left = 0, right = 0;
    for (unsigned i = 0; i < scan->count; ++i) {
        double low_us, high_us, extra_us = 0.0;
        bool deep = false, upper = false;
        if (scan->pts[i].measured) {
            left = i;
            if (!scan->pts[i].stable) continue;
            low_us = scan->pts[i].low_us;
            high_us = scan->pts[i].high_us;
            extra_us = scan->pts[i].extra_us;
            deep = scan->pts[i].deep;
            upper = scan->pts[i].upper;
        } else {
            if (right <= left) {
                right = left + 1;
                while (!scan->pts[right].measured) ++right;
            }
            const double frac = (double)(scan->ns[i] - scan->ns[left]) / (double)(scan->ns[right] - scan->ns[left]);
            low_us = scan->pts[left].low_us + frac * (scan->pts[right].low_us - scan->pts[left].low_us);
            high_us = scan->pts[left].high_us + frac * (scan->pts[right].high_us - scan->pts[left].high_us);
        }
        const mp_size_t n = scan->ns[i];
        for (mp_size_t c = scan->cand_min; c <= scan->cand_max; ++c) {
            double us = c <= n ? high_us : low_us;
            if (deep && c <= n / 2) us = extra_us;
            if (upper && c > 2 * n) us = extra_us;
            scores[c] += us;
            ++counts[c];
        }
    }
}

static int scan_fine_windows(tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress,
                             mp_size_t* lower, mp_size_t* upper) {
    mp_size_t window_lo = *lower, window_hi = *upper;
    for (int shifts = 0;; ++shifts) {
        memset(state->fine_scores, 0, sizeof(state->fine_scores));
        memset(state->fine_counts, 0, sizeof(state->fine_counts));
        state->fine_stable = 0;
        state->fine_unstable = 0;
        lmmp_tune_verbosef(options, "# phase=fine window=%llu..%llu step=1 (shift %d of %d)\n",
                           (unsigned long long)window_lo, (unsigned long long)window_hi, shifts, FINE_MAX_SHIFTS);
        for (int level = 1; level <= FINE_LEVELS; ++level) {
            fine_scan scan = {.options = options, .progress = progress, .work = &state->work, .numa = state->numa,
                              .saved_threshold = state->saved_threshold, .level = level,
                              .cand_min = window_lo, .cand_max = window_hi};
            for (mp_size_t n = window_lo; n <= window_hi; ++n) {
                if (!fermat_usable(n) || ((mp_size_t)1 << level) * n > FINE_MAX_RN) continue;
                scan.ns[scan.count++] = n;
            }
            if (lmmp_tune_sample_grid(scan.count, options->full_grid, &scan, measure_fine_idx,
                                      fine_interval_settled) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            score_fine_level(&scan, state->fine_scores, state->fine_counts);
            state->fine_stable += scan.stable;
            state->fine_unstable += scan.unstable;
        }
        if (state->fine_stable == 0 || shifts >= FINE_MAX_SHIFTS) break;
        mp_size_t best = window_lo;
        while (best < window_hi && state->fine_counts[best] == 0) ++best;
        for (mp_size_t c = best + 1; c <= window_hi; ++c)
            if (state->fine_counts[c] && state->fine_scores[c] / state->fine_counts[c] <
                                         state->fine_scores[best] / state->fine_counts[best])
                best = c;
        if (best <= window_lo + FINE_EDGE_MARGIN && window_lo > CAND_MIN) {
            window_hi = window_lo;
            window_lo = window_lo > CAND_MIN + FINE_HALF_WIDTH ? window_lo - FINE_HALF_WIDTH : CAND_MIN;
        } else if (best + FINE_EDGE_MARGIN >= window_hi && window_hi < CAND_MAX) {
            window_lo = window_hi;
            window_hi = window_hi + FINE_HALF_WIDTH < CAND_MAX ? window_hi + FINE_HALF_WIDTH : CAND_MAX;
        } else {
            break;
        }
    }
    *lower = window_lo;
    *upper = window_hi;
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->cand_count = build_coarse(state->cands);
    const mp_size_t stride = FINE_MAX_RN + 4;
    state->storage = alloc_limbs(4 * stride);
    state->full = alloc_limbs(2 * FINE_MAX_RN + 2);
    if (state->storage == NULL || state->full == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->work = (work_buffers){
        .out = state->numa + stride,
        .ref_out = state->numa + 2 * stride,
        .oracle_out = state->numa + 3 * stride,
        .full = state->full,
    };
    state->saved_threshold = lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD;
    state->threshold_saved = true;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->threshold_saved) lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD = state->saved_threshold;
    if (state->full != NULL) lmmp_free(state->full);
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (mp_size_t rn = MIN_N; rn <= MAX_N; rn += STEP_N) {
        fill_random(state->numa, rn, (mp_limb_t)(options->seed + 4 * rn));
        if (scan_coarse(state, rn, options) != EXIT_SUCCESS) return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "coarse rn=%llu", (unsigned long long)rn);
    }
    const mp_size_t center = state->cands[best_index(state->coarse_scores, state->coarse_counts, state->cand_count)];
    mp_size_t window_lo = center > CAND_MIN + FINE_HALF_WIDTH ? center - FINE_HALF_WIDTH : CAND_MIN;
    mp_size_t window_hi = center + FINE_HALF_WIDTH < CAND_MAX ? center + FINE_HALF_WIDTH : CAND_MAX;
    lmmp_tune_verbosef(options, "# coarse_recommended=%llu\n", (unsigned long long)center);
    if (scan_fine_windows(state, options, progress, &window_lo, &window_hi) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    lmmp_tune_progress_finish(progress);
    lmmp_tune_report_scores(options, "MUL_MERSENNE_FERMAT_THRESHOLD", state->fine_scores, state->fine_counts,
                            (int)window_lo, (int)window_hi, 1, (int)state->saved_threshold,
                            state->fine_stable, state->fine_stable + state->fine_unstable, NULL, NULL);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameters[] = {
        {"MUL_MERSENNE_FERMAT_THRESHOLD", (double)MUL_MERSENNE_FERMAT_THRESHOLD,
         (double)lmmp_tune_MUL_MERSENNE_FERMAT_THRESHOLD, false, false},
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_lmmpn_mersenne_fermat",
        .binding_mode = "runtime-branch",
        .consumer = "Half-domain product in mrs_mul_core",
        .params = parameters,
        .param_count = ARRAY_SIZE(parameters),
        .candidates = "coarse 128..2048 step 64 (usable); fine step 1 in +/-128 window",
        .inputs = "coarse rn=256..4096 step 128 (balanced); fine rn=2n,4n,8n",
        .adaptive = true,
    };
    const lmmp_tune_app app = {
        .spec = &spec, .prepare = prepare_tuning, .run = run_tuning, .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
