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

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "lmmp/lmmpn.h"
#include "lmmp/prime.h"
#include "mparam.h"
#include "numth/ele_mul.h"
#include "numth/tune/product_threshold.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: FACTORS_MUL_N_THRESHOLD.
Dispatch: factor products use the basecase below the threshold and recursive
factor multiplication at or above it.
Forced paths: each candidate interval compares the current threshold against a
candidate chosen at the start of that interval.
Equivalence: candidates inside one recursive-dispatch interval share a path.
Scoring: mean candidate/current elapsed-time ratio per factor shape, aggregated
with equal weight per stable input.
Oracle: every measured candidate product must match the reference product.
*/
enum { CANDIDATE_MAX = 96, MAX_FACTORS = 96, RESULT_CAPACITY = 512 };

typedef mp_size_t (*factor_mul)(mp_ptr, mp_size_t, fac_ptr, mp_hlimb_t);

typedef struct {
    const char* name;
    factor_mul mul;
    bool short_variant;
    bool square;
} factor_shape;

typedef struct {
    factor_mul mul;
    const fac_t* input;
    fac_ptr pool;
    fac_ptr next;
    mp_ptr dst;
    mp_size_t rn;
    mp_hlimb_t n;
    mp_size_t threshold;
} factor_context;

typedef struct {
    fac_t fac[MAX_FACTORS];
    fac_t pool[LMMP_TUNE_BATCH_COPIES * MAX_FACTORS];
    mp_limb_t expected[RESULT_CAPACITY], dst[RESULT_CAPACITY];
    factor_context baseline;
    factor_context candidate;
    product_tune_pair pair;
    product_tune_scores shape_scores[4];
    mp_size_t current;
} tune_state;

static const factor_shape shapes[] = {
    {"factorial", lmmp_factors_mul_, false, false},
    {"factorial_squared", lmmp_factors_mul_, false, true},
    {"double_factorial", NULL, true, false},
    {"double_factorial_squared", NULL, true, true},
};

static mp_size_t factors_mul_ushort(mp_ptr dst, mp_size_t rn, fac_ptr fac, mp_hlimb_t n) {
    return lmmp_factors_mul_ushort_(dst, rn, fac, (mp_qlimb_t)n);
}

static void bind_threshold(void* opaque) {
    factor_context* context = opaque;
    lmmp_tune_FACTORS_MUL_N_THRESHOLD = context->threshold;
}

static void reset_batch(void* opaque, mp_size_t count) {
    factor_context* context = opaque;
    context->next = context->pool;
    for (mp_size_t i = 0; i < count; ++i) memcpy(context->pool + i * context->n, context->input,
                                                context->n * sizeof(*context->input));
}

static mp_size_t run_product(factor_context* context) {
    fac_ptr fac = context->next;
    context->next += context->n;
    return context->mul(context->dst, context->rn, fac, context->n);
}

static mp_limb_t call_product(void* opaque) {
    factor_context* context = opaque;
    const mp_size_t rn = run_product(context);
    return context->dst[0] ^ context->dst[rn - 1] ^ rn;
}

static mp_hlimb_t factorial_exponent(mp_hlimb_t n, mp_hlimb_t prime) {
    mp_hlimb_t exponent = 0;
    while ((n /= prime) != 0) exponent += n;
    return exponent;
}

static void fill_factors(fac_ptr fac, const mp_hlimb_t* primes, mp_hlimb_t n, const factor_shape* shape) {
    const mp_hlimb_t last_prime = primes[n - 1];
    for (mp_hlimb_t i = 0; i < n; ++i) {
        const mp_hlimb_t prime = primes[i];
        mp_hlimb_t exponent = factorial_exponent(last_prime, prime);
        if (shape->short_variant) exponent -= factorial_exponent(last_prime / 2, prime);
        fac[i] = (fac_t){prime, exponent << shape->square};
    }
}

static mp_size_t reference_product(mp_ptr dst, const fac_t* fac, mp_hlimb_t n, unsigned shift, bool odd_only) {
    dst[0] = 1;
    mp_size_t rn = 1;
    for (mp_hlimb_t i = 0; i < n; ++i) {
        mp_hlimb_t exponent = fac[i].j >> shift;
        if (odd_only) exponent &= 1;
        for (mp_hlimb_t e = 0; e < exponent; ++e) {
            dst[rn] = lmmp_mul_1_(dst, dst, rn, fac[i].f);
            rn += dst[rn] != 0;
        }
    }
    return rn;
}

static void find_path_starts(bool* starts, const fac_t* fac, mp_hlimb_t n, mp_size_t rn, bool short_variant) {
    mp_limb_t odd[RESULT_CAPACITY];
    for (unsigned shift = 0;; ++shift) {
        mp_hlimb_t remaining = 0;
        for (mp_hlimb_t i = 0; i < n; ++i) remaining += (fac[i].j >> shift) != 0;
        if (remaining <= PRODUCT_TUNE_MIN) return;
        if (!short_variant || rn < 20) starts[remaining] = true;
        if (short_variant) {
            mp_size_t odd_n = reference_product(odd, fac, n, shift, true);
            if (odd_n == 1 && odd[0] == 1) odd_n = 0;
            rn = ((rn - odd_n) >> 1) + 1;
        }
    }
}

static bool check_product(void* opaque, mp_srcptr expected, mp_size_t expected_n) {
    factor_context* context = opaque;
    bind_threshold(context);
    reset_batch(context, 1);
    return run_product(context) == expected_n && lmmp_cmp_(context->dst, expected, expected_n) == 0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->baseline = (factor_context){.input = state->fac,
                                       .pool = state->pool,
                                       .dst = state->dst,
                                       .threshold = lmmp_tune_FACTORS_MUL_N_THRESHOLD};
    state->candidate = state->baseline;
    state->pair = (product_tune_pair){
        .baseline = {.bind = bind_threshold, .reset_batch = reset_batch, .call = call_product,
                     .context = &state->baseline},
        .candidate = {.bind = bind_threshold, .reset_batch = reset_batch, .call = call_product,
                      .context = &state->candidate},
        .current = state->baseline.threshold,
        .threshold = &state->candidate.threshold,
        .check = check_product,
    };
    state->current = state->baseline.threshold;
    if (state->current < PRODUCT_TUNE_MIN || state->current > CANDIDATE_MAX) {
        fprintf(stderr, "FACTORS_MUL_N_THRESHOLD must be in [%d,%d]\n", PRODUCT_TUNE_MIN, CANDIDATE_MAX);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) { (void)opaque; }

static int measure_shape(tune_state* state,
                         const factor_shape* shape,
                         const mp_hlimb_t* primes,
                         const lmmp_tune_options* options) {
    product_tune_scores* scores = NULL;
    for (unsigned i = 0; i < ARRAY_SIZE(shapes); ++i)
        if (&shapes[i] == shape) scores = &state->shape_scores[i];
    const factor_mul mul = shape->mul != NULL ? shape->mul : factors_mul_ushort;
    state->baseline.mul = state->candidate.mul = mul;
    for (mp_hlimb_t n = PRODUCT_TUNE_MIN + 1; n <= MAX_FACTORS; ++n) {
        fill_factors(state->fac, primes, n, shape);
        const mp_size_t expected_n = reference_product(state->expected, state->fac, n, 0, false);
        state->baseline.n = state->candidate.n = n;
        state->baseline.rn = state->candidate.rn = expected_n + 2;
        bool starts[CANDIDATE_MAX + 1] = {0};
        find_path_starts(starts, state->fac, n, state->baseline.rn, shape->short_variant);
        const product_tune_input point = {shape->name, n, state->baseline.rn, state->expected, expected_n, starts};
        if (!measure_product_input(&state->pair, &point, CANDIDATE_MAX, options, scores)) return EXIT_FAILURE;
    }
    trace_product_scores(options, "FACTORS_MUL_N_THRESHOLD", shape->name, scores, CANDIDATE_MAX);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context) {
    tune_state* state = context;
    mp_hlimb_t primes[MAX_FACTORS], prime = 2;
    for (mp_hlimb_t i = 0; i < MAX_FACTORS; ++i) {
        prime = (mp_hlimb_t)lmmp_next_prime_ulong_(prime);
        primes[i] = prime;
    }
    for (unsigned i = 0; i < ARRAY_SIZE(shapes); ++i) {
        if (measure_shape(state, &shapes[i], primes, options) != EXIT_SUCCESS) return EXIT_FAILURE;
        lmmp_tune_progress_step(progress, "shape=%s", shapes[i].name);
    }
    lmmp_tune_progress_finish(progress);
    double joint_scores[PRODUCT_TUNE_MAX + 1] = {0};
    unsigned stable_total = 0, unstable_total = 0;
    for (unsigned i = 0; i < ARRAY_SIZE(shapes); ++i) {
        stable_total += state->shape_scores[i].stable;
        unstable_total += state->shape_scores[i].unstable;
        for (int t = PRODUCT_TUNE_MIN; t <= CANDIDATE_MAX; ++t) joint_scores[t] += state->shape_scores[i].scores[t];
    }
    if (stable_total == 0) {
        const lmmp_tune_result_text result = {.available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_text(&result);
        return EXIT_SUCCESS;
    }
    unsigned long counts[PRODUCT_TUNE_MAX + 1] = {0};
    for (int t = PRODUCT_TUNE_MIN; t <= CANDIDATE_MAX; ++t) counts[t] = stable_total;
    const lmmp_tune_result_1d joint = lmmp_tune_compute_result_1d(
        "FACTORS_MUL_N_THRESHOLD", joint_scores, counts, PRODUCT_TUNE_MIN, CANDIDATE_MAX, (int)state->current,
        stable_total, stable_total + unstable_total);
    char lines[4][160];
    const char* details[4];
    for (unsigned i = 0; i < ARRAY_SIZE(shapes); ++i) {
        describe_product_shape(lines[i], sizeof(lines[i]), shapes[i].name, &state->shape_scores[i], CANDIDATE_MAX,
                               state->current);
        details[i] = lines[i];
    }
    if (!joint.available) {
        const lmmp_tune_result_text result = {.available = false, .reason = "joint recommendation unavailable"};
        lmmp_tune_print_result_text(&result);
        return EXIT_SUCCESS;
    }
    char recommended[96], flat[128], canonical[96];
    snprintf(recommended, sizeof(recommended), "joint        %.0f", joint.recommended);
    snprintf(flat, sizeof(flat), "flat range   %.0f..%.0f (mean ratio <= best * 1.01)", joint.flat_low,
             joint.flat_high);
    snprintf(canonical, sizeof(canonical), "recommended FACTORS_MUL_N_THRESHOLD = %.0f", joint.recommended);
    const char* all_details[6] = {details[0], details[1], details[2], details[3], recommended, flat};
    const lmmp_tune_result_text result = {.details = all_details,
                                          .detail_count = ARRAY_SIZE(all_details),
                                          .canonical = canonical,
                                          .available = true,
                                          .stable_points = stable_total,
                                          .total_points = stable_total + unstable_total};
    lmmp_tune_print_result_text(&result);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    const lmmp_tune_param_value parameter = {
        .name = "FACTORS_MUL_N_THRESHOLD",
        .default_value = (double)FACTORS_MUL_N_THRESHOLD,
        .current_value = (double)lmmp_tune_FACTORS_MUL_N_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_factors_mul_n",
        .binding_mode = "runtime-branch",
        .consumer = "factor product recursive dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "4..96 step 1",
        .inputs = "4 factor shapes x n=5..96",
        .total_points = ARRAY_SIZE(shapes),
    };
    static const char* const extra_info[] = {
        "score=mean candidate/current ratio, equally weighted per stable input",
        "oracle=every measured candidate product matches the reference product",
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
