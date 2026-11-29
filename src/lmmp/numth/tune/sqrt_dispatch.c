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

#include <stdio.h>
#include <stdlib.h>

#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"

/*
Tune target: SQRT_INVNEWTON_K_THRESHOLD.
Dispatch: lmmp_sqrt_ uses the Newton inverse-square-root arm when nf >= K*na and
the divide arm otherwise. The dispatch is read once.
Forced paths: low calls the extracted divide arm; high calls lmmp_sqrt_newton_.
Complete-entry checks bind K=0 and K=never at every point.
Equivalence: both backends use independent thresholds, so the extracted arms
match the deployed paths.
Scoring: mean selected-path loss relative to the faster arm at each point.
Oracle: floor identities, low/high relation, and complete-entry comparison.
*/
enum {
    NA_COUNT = 20,
    R_MAX = 48,
    CANDIDATE_MAX = R_MAX,
    MAX_NA = 1024,
    MAX_NL = MAX_NA * (1 + 2 * R_MAX),
    MAX_NS = MAX_NL / 2 + 2,
    NEVER_K = 1 << 20
};

static const mp_size_t na_values[NA_COUNT] = {1, 2, 3, 4, 6, 8, 12, 16, 24, 32,
                                              48, 64, 96, 128, 192, 256, 384, 512, 768, 1024};

typedef struct {
    mp_ptr dst;
    mp_srcptr numa;
    mp_size_t na, nf, ns;
    mp_ptr work;
    int newton;
} arm_context;

typedef struct {
    mp_ptr storage;
    mp_ptr numa, dst_low, dst_high, dst_entry, work;
    mp_ptr sq, t, u, big, sa, sb;
    double excess[CANDIDATE_MAX + 1];
    double abs_sum[CANDIDATE_MAX + 1];
    unsigned long counts[CANDIDATE_MAX + 1];
    mp_size_t saved_k;
    unsigned stable_inputs;
    unsigned unstable_inputs;
} tune_state;

static unsigned valid_point_count(void) {
    unsigned count = 0;
    for (int i = 0; i < NA_COUNT; ++i) {
        for (mp_size_t r = 1; r <= R_MAX; ++r) {
            const mp_size_t na = na_values[i];
            const mp_size_t nf = r * na;
            const mp_size_t nl = na + 2 * nf;
            if (nl > 4 && nf >= 2) ++count;
        }
    }
    return count;
}

static void arm_divide(mp_ptr dsts, mp_srcptr numa, mp_size_t na, mp_size_t nf, mp_ptr work) {
    const mp_size_t nl = na + 2 * nf;
    int nsh = lmmp_leading_zeros_(numa[na - 1]) / 2;
    const mp_size_t ns = (nl + 1) / 2;
    mp_ptr numa2 = work, tp = work + 2 * ns;
    lmmp_zero(numa2, 2 * nf);
    lmmp_shl_(numa2 + 2 * ns - na, numa, na, nsh * 2);
    if (nl & 1) {
        numa2[2 * nf] = 0;
        nsh += LIMB_BITS / 2;
    } else {
        dsts[ns] = 0;
    }
    lmmp_sqrt_divide_(dsts, numa2, ns, tp, 0);
    if (nsh) lmmp_shr_(dsts, dsts, ns, nsh);
}

static void bind_never(void* opaque) { (void)opaque; lmmp_tune_SQRT_INVNEWTON_K_THRESHOLD = NEVER_K; }
static void bind_always(void* opaque) { (void)opaque; lmmp_tune_SQRT_INVNEWTON_K_THRESHOLD = 0; }

static void reset_output(void* opaque) {
    arm_context* context = opaque;
    lmmp_zero(context->dst, context->ns);
}

static mp_limb_t call_arm(void* opaque) {
    arm_context* context = opaque;
    if (context->newton)
        lmmp_sqrt_newton_(context->dst, context->numa, context->na, context->nf);
    else
        arm_divide(context->dst, context->numa, context->na, context->nf, context->work);
    return context->dst[0] ^ context->dst[context->ns - 1];
}

static int check_floor(const tune_state* b, mp_srcptr s, mp_size_t ns, mp_srcptr numa, mp_size_t na, mp_size_t nf) {
    mp_size_t rn = ns;
    while (rn > 0 && s[rn - 1] == 0) --rn;
    if (rn == 0) return 0;
    const mp_size_t nl = na + 2 * nf;
    const mp_size_t l = 2 * rn + 2 > nl ? 2 * rn + 2 : nl;
    lmmp_sqr_(b->sq, s, rn);
    lmmp_zero(b->t, 2 * rn + 2);
    lmmp_copy(b->t, b->sq, 2 * rn);
    b->u[rn] = lmmp_shl_(b->u, s, rn, 1);
    lmmp_add_(b->t, b->t, 2 * rn, b->u, rn + 1);
    lmmp_add_1_(b->t, b->t, 2 * rn + 2, 1);
    lmmp_zero(b->big, l);
    lmmp_copy(b->big + 2 * nf, numa, na);
    lmmp_zero(b->sa, l);
    lmmp_zero(b->sb, l);
    lmmp_copy(b->sa, b->sq, 2 * rn);
    lmmp_copy(b->sb, b->big, l);
    if (lmmp_cmp_(b->sa, b->sb, l) > 0) return 0;
    lmmp_zero(b->sa, l);
    lmmp_zero(b->sb, l);
    lmmp_copy(b->sa, b->big, l);
    lmmp_copy(b->sb, b->t, 2 * rn + 2);
    return lmmp_cmp_(b->sa, b->sb, l) < 0;
}

static int check_rounded(const tune_state* b, mp_srcptr high, mp_srcptr low, mp_size_t ns) {
    if (lmmp_cmp_(high, low, ns) == 0) return 1;
    lmmp_copy(b->t, low, ns);
    lmmp_add_1_(b->t, b->t, ns, 1);
    return lmmp_cmp_(high, b->t, ns) == 0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    const mp_size_t l_oracle = 2 * MAX_NS + 2;
    state->storage = alloc_limbs(MAX_NA + 3 * (MAX_NS + 2) + (7 * MAX_NS / 2 + 2) + 2 * (2 * MAX_NS + 4) +
                                 (MAX_NS + 4) + 3 * l_oracle);
    if (state->storage == NULL) {
        fputs("cannot allocate tune buffers\n", stderr);
        return EXIT_FAILURE;
    }
    state->numa = state->storage;
    state->dst_low = state->storage + MAX_NA;
    state->dst_high = state->dst_low + MAX_NS + 2;
    state->dst_entry = state->dst_high + MAX_NS + 2;
    state->work = state->dst_entry + MAX_NS + 2;
    state->sq = state->work + 7 * MAX_NS / 2 + 2;
    state->t = state->sq + 2 * MAX_NS + 4;
    state->u = state->t + 2 * MAX_NS + 4;
    state->big = state->u + MAX_NS + 4;
    state->sa = state->big + l_oracle;
    state->sb = state->sa + l_oracle;
    state->saved_k = lmmp_tune_SQRT_INVNEWTON_K_THRESHOLD;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* state = opaque;
    if (state->saved_k != 0) lmmp_tune_SQRT_INVNEWTON_K_THRESHOLD = state->saved_k;
    if (state->storage != NULL) lmmp_free(state->storage);
}

static int measure_point_at(tune_state* state,
                            mp_size_t na,
                            mp_size_t r,
                            const lmmp_tune_options* options,
                            double* low_us,
                            double* high_us,
                            bool* stable) {
    const mp_size_t nf = r * na, ns = nf + na / 2 + 1;
    fill_random(state->numa, na, (mp_limb_t)(options->seed + 8 * nf + na));
    if ((na + r) % 3 == 1)
        state->numa[na - 1] >>= 2;
    else if ((na + r) % 3 == 2)
        state->numa[na - 1] >>= 32;
    arm_context low_context = {.dst = state->dst_low, .numa = state->numa, .na = na, .nf = nf, .ns = ns,
                               .work = state->work, .newton = 0};
    arm_context high_context = low_context;
    high_context.dst = state->dst_high;
    high_context.newton = 1;
    lmmp_zero(state->dst_low, ns);
    lmmp_zero(state->dst_high, ns);
    arm_divide(state->dst_low, state->numa, na, nf, state->work);
    lmmp_sqrt_newton_(state->dst_high, state->numa, na, nf);
    bind_never(NULL);
    lmmp_zero(state->dst_entry, ns);
    lmmp_sqrt_(state->dst_entry, NULL, state->numa, na, nf);
    int ok = lmmp_cmp_(state->dst_entry, state->dst_low, ns) == 0;
    bind_always(NULL);
    lmmp_zero(state->dst_entry, ns);
    lmmp_sqrt_(state->dst_entry, NULL, state->numa, na, nf);
    ok = ok && lmmp_cmp_(state->dst_entry, state->dst_high, ns) == 0;
    ok = ok && check_floor(state, state->dst_low, ns, state->numa, na, nf) &&
         check_rounded(state, state->dst_high, state->dst_low, ns);
    lmmp_tune_SQRT_INVNEWTON_K_THRESHOLD = state->saved_k;
    if (!ok) {
        fprintf(stderr, "sqrt dispatch arm mismatch at na=%llu nf=%llu\n", (unsigned long long)na,
                (unsigned long long)nf);
        return EXIT_FAILURE;
    }
    const lmmp_tune_bench low_bench = {
        .bind = bind_never, .reset = reset_output, .call = call_arm, .context = &low_context};
    const lmmp_tune_bench high_bench = {
        .bind = bind_always, .reset = reset_output, .call = call_arm, .context = &high_context};
    double low_mad, high_mad;
    unsigned retries;
    if (!lmmp_tune_measure_pair(&low_bench, &high_bench, options, low_us, &low_mad, high_us, &high_mad, &retries,
                                stable)) {
        fprintf(stderr, "measurement failed at na=%llu nf=%llu\n", (unsigned long long)na, (unsigned long long)nf);
        return EXIT_FAILURE;
    }
    lmmp_tune_verbosef(options,
                       "point na=%llu nf=%llu r=%llu low_us=%.6f low_mad=%.6f high_us=%.6f high_mad=%.6f "
                       "retries=%u stable=%d\n",
                       (unsigned long long)na, (unsigned long long)nf, (unsigned long long)r, *low_us, low_mad,
                       *high_us, high_mad, retries, *stable);
    return EXIT_SUCCESS;
}

static void finish_tuning(const tune_state* state, const lmmp_tune_options* options, lmmp_tune_progress* progress) {
    int best = 1;
    for (int k = 2; k <= CANDIDATE_MAX; ++k)
        if (state->counts[k] != 0 &&
            state->excess[k] / (double)state->counts[k] < state->excess[best] / (double)state->counts[best])
            best = k;
    for (int k = 1; k <= CANDIDATE_MAX; ++k) {
        if (state->counts[k] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_loss=%.6f mean_us=%.6f points=%lu\n", k,
                               state->excess[k] / (double)state->counts[k],
                               state->abs_sum[k] / (double)state->counts[k], state->counts[k]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u\n", state->stable_inputs, state->unstable_inputs);
    lmmp_tune_progress_finish(progress);
    if (state->stable_inputs == 0) {
        const lmmp_tune_result_text result = {.available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_text(&result);
        return;
    }
    const double best_score = state->excess[best] / (double)state->counts[best];
    int flat_low = best, flat_high = best;
    while (flat_low > 1 && state->counts[flat_low - 1] != 0 &&
           state->excess[flat_low - 1] / (double)state->counts[flat_low - 1] <= best_score + 0.01)
        --flat_low;
    while (flat_high < CANDIDATE_MAX && state->counts[flat_high + 1] != 0 &&
           state->excess[flat_high + 1] / (double)state->counts[flat_high + 1] <= best_score + 0.01)
        ++flat_high;
    char recommended[96], flat[128], canonical[96];
    snprintf(recommended, sizeof(recommended), "recommended  %d", best);
    snprintf(flat, sizeof(flat), "flat range   %d..%d (average loss <= best + 1.00 pp)", flat_low, flat_high);
    snprintf(canonical, sizeof(canonical), "recommended SQRT_INVNEWTON_K_THRESHOLD = %d", best);
    const char* details[] = {recommended, flat};
    const lmmp_tune_result_text result = {.details = details,
                                          .detail_count = ARRAY_SIZE(details),
                                          .canonical = canonical,
                                          .available = true,
                                          .stable_points = state->stable_inputs,
                                          .total_points = valid_point_count()};
    lmmp_tune_print_result_text(&result);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* state = opaque;
    for (int na_index = 0; na_index < NA_COUNT; ++na_index) {
        const mp_size_t na = na_values[na_index];
        for (mp_size_t r = 1; r <= R_MAX; ++r) {
            const mp_size_t nf = r * na, nl = na + 2 * nf;
            if (nl <= 4 || nf < 2) continue;
            double low_us, high_us;
            bool stable;
            if (measure_point_at(state, na, r, options, &low_us, &high_us, &stable) != EXIT_SUCCESS)
                return EXIT_FAILURE;
            if (!stable) {
                ++state->unstable_inputs;
                lmmp_tune_progress_step(progress, "na=%llu nf=%llu unstable", (unsigned long long)na,
                                        (unsigned long long)nf);
                continue;
            }
            const double best_us = low_us < high_us ? low_us : high_us;
            for (int k = 1; k <= CANDIDATE_MAX; ++k) {
                const double chosen = nf >= (mp_size_t)k * na ? high_us : low_us;
                state->excess[k] += chosen / best_us - 1.0;
                state->abs_sum[k] += chosen;
                ++state->counts[k];
            }
            ++state->stable_inputs;
            lmmp_tune_progress_step(progress, "na=%llu nf=%llu", (unsigned long long)na, (unsigned long long)nf);
        }
    }
    finish_tuning(state, options, progress);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "SQRT_INVNEWTON_K_THRESHOLD",
        .default_value = (double)SQRT_INVNEWTON_K_THRESHOLD,
        .current_value = (double)lmmp_tune_SQRT_INVNEWTON_K_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_sqrt_dispatch",
        .binding_mode = "runtime-branch",
        .consumer = "lmmp_sqrt_ newton versus divide dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "1..48 step 1",
        .inputs = "20 na columns x integer ratio nf/na=1..48",
        .total_points = valid_point_count(),
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; extracted arms are cross-checked through the full entry",
        "scoring=mean selected-path loss relative to the faster arm",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .prepare = prepare_tuning,
        .run = run_tuning,
        .cleanup = cleanup_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
