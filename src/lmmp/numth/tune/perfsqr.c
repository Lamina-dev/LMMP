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

#include <stdlib.h>
#include <string.h>

#include "lmmp/lmmp.h"
#include "lmmp/lmmpn.h"
#include "lmmp/numth.h"
#include "mparam.h"
#include "support/perf.h"
#include "tune/params.h"
#include "tune/runner.h"
#include "tune/simple.h"


/*
Tune target: PERFSQR_SQRT_THRESHOLD 或 PERFSQR_BSQRT_THRESHOLD。
Dispatch: 奇数通过模过滤后，按输入长度依次使用逐列、sqrtrem 和双变量提升。
Forced paths: 所测阈值分别绑定为 n+1 和 n，另一阈值移出测量范围。
Equivalence: 终验不递归调用完全平方判定，计入过滤与临时内存分配。
Scoring: 仅判定和输出根两种模式的耗时等权，两个模式都稳定才计分。
Oracle: 核对判定结果、原根和补零。
*/
enum { SMALL_MAX = 128, LARGE_MIN = 1024, LARGE_STEP = 63, LARGE_MAX = LARGE_MIN + 128 * LARGE_STEP };

typedef struct {
    bool large;
    mp_size_t saved[2], n;
    mp_ptr np, expected, dst, root;
    lmmp_tune_run_spec spec;
    lmmp_tune_param_value param;
    lmmp_tune_simple_1d grid;
    double scores[LARGE_MAX + 2];
    unsigned long counts[LARGE_MAX + 2];
} tune_state;

static void bind_path(tune_state* t, mp_size_t threshold) {
    lmmp_tune_PERFSQR_SQRT_THRESHOLD = t->large ? 3 : threshold;
    lmmp_tune_PERFSQR_BSQRT_THRESHOLD = t->large ? threshold : MP_SIZE_MAX;
}

static void bind_low(void* opaque) {
    tune_state* t = opaque;
    bind_path(t, t->n + 1);
}

static void bind_high(void* opaque) {
    tune_state* t = opaque;
    bind_path(t, t->n);
}

static void reset_output(void* opaque) {
    tune_state* t = opaque;
    lmmp_fill_n(t->dst, t->n / 2 + 1, LIMB_MAX);
}

static mp_limb_t call_perfsqr(void* opaque) {
    tune_state* t = opaque;
    return lmmp_perfsqr_root_(t->root, t->np, t->n);
}

static bool check_path(const lmmp_tune_bench* bench) {
    tune_state* t = bench->context;
    bench->bind(t);
    bench->reset(t);
    if (!bench->call(t))
        return false;
    return t->root == NULL || lmmp_cmp_(t->root, t->expected, t->n / 2 + 1) == 0;
}

static int measure_point(void* opaque, const lmmp_tune_options* options, mp_size_t n,
                         double* low_us, double* high_us, bool* stable) {
    tune_state* t = opaque;
    t->n = n;
    mp_size_t m = (n + 1) / 2;
    fill_random(t->expected, m, options->seed + n);
    t->expected[0] |= 1;
    if (n & 1)
        t->expected[m - 1] >>= 32;
    else
        t->expected[m] = 0;
    lmmp_sqr_(t->np, t->expected, m);
    const lmmp_tune_bench low = {.bind = bind_low, .reset = reset_output, .call = call_perfsqr, .context = t};
    lmmp_tune_bench high = low;
    high.bind = bind_high;
    *low_us = *high_us = 0;
    *stable = true;
    for (unsigned root = 0; root < 2; ++root) {
        t->root = root ? t->dst : NULL;
        if (!check_path(&low) || !check_path(&high)) {
            fprintf(stderr, "perfsqr result mismatch at n=%llu\n", (unsigned long long)n);
            return EXIT_FAILURE;
        }
        double a, b, ma, mb;
        unsigned retries;
        bool ok;
        if (!lmmp_tune_measure_pair(&low, &high, options, &a, &ma, &b, &mb, &retries, &ok))
            return EXIT_FAILURE;
        lmmp_tune_verbosef(options, "point n=%llu root=%u low_us=%.6f high_us=%.6f mad=%.5f,%.5f retries=%u stable=%d\n",
                           (unsigned long long)n, root, a, b, ma, mb, retries, ok);
        *low_us += 0.5 * a;
        *high_us += 0.5 * b;
        *stable = *stable && ok;
    }
    return EXIT_SUCCESS;
}

static bool parse_option(void* opaque, const char* option, const char* value) {
    tune_state* t = opaque;
    if (strcmp(option, "--axis") || !value || (strcmp(value, "small") && strcmp(value, "large"))) {
        fputs("expected --axis small or --axis large\n", stderr);
        return false;
    }
    t->large = strcmp(value, "large") == 0;
    return true;
}

static int prepare_metadata(void* opaque) {
    tune_state* t = opaque;
    t->saved[0] = lmmp_tune_PERFSQR_SQRT_THRESHOLD;
    t->saved[1] = lmmp_tune_PERFSQR_BSQRT_THRESHOLD;
    mp_size_t current = t->saved[t->large];
    t->param.name = t->large ? "PERFSQR_BSQRT_THRESHOLD" : "PERFSQR_SQRT_THRESHOLD";
    t->param.default_value = (double)(t->large ? PERFSQR_BSQRT_THRESHOLD : PERFSQR_SQRT_THRESHOLD);
    t->param.current_value = (double)current;
    int min = t->large ? LARGE_MIN : 3, max = t->large ? LARGE_MAX : SMALL_MAX;
    int step = t->large ? LARGE_STEP : 1;
    t->grid = (lmmp_tune_simple_1d){
        .parameter = t->param.name, .measure_point = measure_point,
        .min_n = min, .max_n = max, .step_n = step,
        .candidate_min = min, .candidate_max = max + 1, .candidate_step = 1,
        .current = current > (mp_size_t)max ? max + 1 : (int)current,
    };
    t->spec.inputs = t->large ? "odd squares, n=1024..9088 step 63" : "odd squares, n=3..128 step 1";
    t->spec.candidates = t->large ? "1024..9089" : "3..129";
    t->spec.total_points = (max - min) / step + 1;
    return EXIT_SUCCESS;
}

static int prepare_tuning(void* opaque) {
    tune_state* t = opaque;
    mp_size_t n = t->grid.max_n;
    t->np = alloc_limbs(2 * n + 4);
    if (t->np == NULL)
        return EXIT_FAILURE;
    t->expected = t->np + n + 1;
    t->dst = t->expected + n / 2 + 1;
    return EXIT_SUCCESS;
}

static void cleanup_tuning(void* opaque) {
    tune_state* t = opaque;
    lmmp_tune_PERFSQR_SQRT_THRESHOLD = t->saved[0];
    lmmp_tune_PERFSQR_BSQRT_THRESHOLD = t->saved[1];
    if (t->np != NULL)
        lmmp_free(t->np);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* opaque) {
    tune_state* t = opaque;
    return lmmp_tune_run_simple_1d(&t->grid, options, progress, t, t->scores, t->counts);
}

int main(int argc, char** argv) {
    tune_state state = {0};
    state.spec = (lmmp_tune_run_spec){
        .program = "tune_numth_perfsqr", .binding_mode = "runtime-branch",
        .consumer = "lmmp_perfsqr_root_ (odd inputs, boolean and root output)",
        .params = &state.param, .param_count = 1, .adaptive = true,
        .limitation = "Current values above the grid are scored as max_n+1. Use --full-grid near SSA steps.",
    };
    static const char* const help[] = {
        "  --axis small|large  columns vs sqrtrem (default) or sqrtrem vs lifting",
    };
    const lmmp_tune_app app = {
        .spec = &state.spec, .extra_help = help, .extra_help_count = ARRAY_SIZE(help),
        .option_fn = parse_option, .option_context = &state, .prepare_metadata = prepare_metadata,
        .prepare = prepare_tuning, .cleanup = cleanup_tuning, .run = run_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
