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

#include "lmmp/lmmpn.h"
#include "mparam.h"
#include "numth/ele_mul.h"
#include "numth/tune/product_threshold.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"


/*
Tune target: ELEM_MUL_BASECASE_THRESHOLD.
Dispatch: element product uses the basecase below the threshold and the recursive
path at or above it.
Forced paths: each candidate interval compares the current threshold against a
candidate chosen at the start of that interval.
Equivalence: all candidates inside one recursive-dispatch interval share the
same path, so one paired measurement covers the whole interval.
Scoring: mean candidate/current elapsed-time ratio per shape, aggregated with
equal weight per stable input.
Oracle: every measured candidate product must match the reference product.
*/
enum { MAX_ELEMENTS = 160, CANDIDATE_MAX = MAX_ELEMENTS + 1 };

typedef struct {
    const char* name;
    unsigned min_bits, max_bits;
} element_shape;

typedef struct {
    mp_limb_t* input;
    mp_ptr dst;
    mp_ptr scratch;
    mp_size_t n;
    mp_size_t threshold;
} element_context;

typedef struct {
    mp_limb_t input[MAX_ELEMENTS];
    mp_limb_t expected[MAX_ELEMENTS], dst[MAX_ELEMENTS], scratch[MAX_ELEMENTS];
    element_context baseline;
    element_context candidate;
    product_tune_pair pair;
    product_tune_scores shape_scores[3];
    mp_size_t current;
} tune_state;

static const element_shape shapes[] = {
    {"packed_33_to_48_bits", 33, 48},
    {"packed_49_to_64_bits", 49, 64},
    {"full_width", 64, 64},
};

static void bind_threshold(void* opaque) {
    element_context* context = opaque;
    lmmp_tune_ELEM_MUL_BASECASE_THRESHOLD = context->threshold;
}

static void reset(void* opaque) { (void)opaque; }

static mp_size_t run_product(const element_context* context) {
    return lmmp_elem_mul_ulong_(context->dst, context->input, context->n, context->scratch);
}

static mp_limb_t call_product(void* opaque) {
    const element_context* context = opaque;
    const mp_size_t rn = run_product(context);
    return context->dst[0] ^ context->dst[rn - 1] ^ rn;
}

static void fill_elements(mp_limb_t* input, mp_size_t n, const element_shape* shape, mp_limb_t seed) {
    fill_random(input, n, seed);
    for (mp_size_t i = 0; i < n; ++i) {
        const unsigned bits = shape->min_bits + (unsigned)(input[i] % (shape->max_bits - shape->min_bits + 1));
        input[i] = (input[i] >> (LIMB_BITS - bits)) | ((mp_limb_t)1 << (bits - 1)) | 1;
    }
}

static void find_path_starts(bool* starts, mp_size_t n) {
    for (mp_size_t low = n, high = n; high >= PRODUCT_TUNE_MIN; low /= 2, high = (high + 1) / 2) {
        starts[high + 1] = true;
        if (low >= PRODUCT_TUNE_MIN) starts[low + 1] = true;
    }
}

static bool check_product(void* opaque, mp_srcptr expected, mp_size_t expected_n) {
    element_context* context = opaque;
    bind_threshold(context);
    return run_product(context) == expected_n && lmmp_cmp_(context->dst, expected, expected_n) == 0;
}

static int prepare_tuning(void* opaque) {
    tune_state* state = opaque;
    state->baseline = (element_context){.input = state->input,
                                       .dst = state->dst,
                                       .scratch = state->scratch,
                                       .threshold = lmmp_tune_ELEM_MUL_BASECASE_THRESHOLD};
    state->candidate = state->baseline;
    state->pair = (product_tune_pair){
        .baseline = {.bind = bind_threshold, .reset = reset, .call = call_product, .context = &state->baseline},
        .candidate = {.bind = bind_threshold, .reset = reset, .call = call_product, .context = &state->candidate},
        .current = state->baseline.threshold,
        .threshold = &state->candidate.threshold,
        .check = check_product,
    };
    state->current = state->baseline.threshold;
    if (state->current < PRODUCT_TUNE_MIN || state->current > CANDIDATE_MAX) {
        fprintf(stderr, "ELEM_MUL_BASECASE_THRESHOLD must be in [%d,%d]\n", PRODUCT_TUNE_MIN, CANDIDATE_MAX);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) { (void)opaque; }

static int measure_shape(tune_state* state, const element_shape* shape, const lmmp_tune_options* options) {
    product_tune_scores* scores = NULL;
    for (unsigned i = 0; i < ARRAY_SIZE(shapes); ++i)
        if (&shapes[i] == shape) scores = &state->shape_scores[i];
    for (mp_size_t n = PRODUCT_TUNE_MIN; n <= MAX_ELEMENTS; n += n < 96 ? 1 : 4) {
        fill_elements(state->input, n, shape, (mp_limb_t)options->seed + n);
        state->baseline.n = state->candidate.n = n;
        bool starts[CANDIDATE_MAX + 1] = {0};
        find_path_starts(starts, n);
        lmmp_tune_ELEM_MUL_BASECASE_THRESHOLD = n + 1;
        const mp_size_t expected_n = lmmp_elem_mul_ulong_(state->expected, state->input, n, state->scratch);
        const product_tune_input point = {shape->name, n, expected_n, state->expected, expected_n, starts};
        if (!measure_product_input(&state->pair, &point, CANDIDATE_MAX, options, scores)) return EXIT_FAILURE;
    }
    trace_product_scores(options, "ELEM_MUL_BASECASE_THRESHOLD", shape->name, scores, CANDIDATE_MAX);
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context) {
    tune_state* state = context;
    for (unsigned i = 0; i < ARRAY_SIZE(shapes); ++i) {
        if (measure_shape(state, &shapes[i], options) != EXIT_SUCCESS) return EXIT_FAILURE;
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
        "ELEM_MUL_BASECASE_THRESHOLD", joint_scores, counts, PRODUCT_TUNE_MIN, CANDIDATE_MAX, (int)state->current,
        stable_total, stable_total + unstable_total);
    char lines[3][160];
    const char* details[3];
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
    snprintf(canonical, sizeof(canonical), "recommended ELEM_MUL_BASECASE_THRESHOLD = %.0f", joint.recommended);
    const char* joint_details[5] = {details[0], details[1], details[2], recommended, flat};
    const lmmp_tune_result_text result = {.details = joint_details,
                                          .detail_count = ARRAY_SIZE(joint_details),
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
        .name = "ELEM_MUL_BASECASE_THRESHOLD",
        .default_value = (double)ELEM_MUL_BASECASE_THRESHOLD,
        .current_value = (double)lmmp_tune_ELEM_MUL_BASECASE_THRESHOLD,
        .is_double = false,
    };
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_elem_mul_basecase",
        .binding_mode = "runtime-branch",
        .consumer = "element product recursive dispatch",
        .params = &parameter,
        .param_count = 1,
        .candidates = "4..161 step 1",
        .inputs = "3 factor-bit shapes x n=4..160",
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
