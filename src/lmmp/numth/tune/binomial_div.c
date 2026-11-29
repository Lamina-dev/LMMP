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

#include "combin_tune.h"
#include "tune/runner.h"

/*
Tune target: BINOMIAL_DIV_K_THRESHOLD in K*nPr_n > 128*fac_n.
Dispatch: the binomial kernel chooses div or factor decomposition. The gate is
read once per call.
Forced paths: both bindings enter lmmp_nCr_ with fixed threshold pairs.
Equivalence: threshold values are read once at the entry, so both force rules
represent the deployed path.
Scoring: mean selected-path loss relative to the faster path.
Oracle: both forced paths must match, hit counters must match, and canaries must
remain intact.
*/
enum { MAX_R = 131072, FIRST_K = 36, LAST_K = 128 };

static const uint n_values[] = {65536, 98304, 131072, 196608, 262144, 393216,
                                 524288, 786432, 1048576, 1572864, 2097152};
static const unsigned k_levels[] = {48, 56, 62, 68, 69, 70, 71, 72, 74, 80, 88, 96, 104, 112};

typedef struct {
    binomial_tune_options current;
    lmmp_tune_param_value parameters[2];
    char candidates[64];
    unsigned first, last;
    double scores[257];
    unsigned stable;
    unsigned unstable;
    unsigned attempted;
} tune_state;

static uint r_for_k(uint n, uint low, uint high, unsigned k) {
    while (low < high) {
        const uint mid = low + (high - low) / 2;
        mp_size_t nPr_n, fac_n;
        binomial_div_lengths(n, mid, &nPr_n, &fac_n);
        if (k * nPr_n > 128 * fac_n)
            low = mid + 1;
        else
            high = mid;
    }
    return low;
}

static void configure_options(lmmp_tune_options* options, void* context) {
    (void)context;
    options->samples = 3;
    options->min_ms = 2.0;
    options->max_retry = 1;
}

static void prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    state->parameters[0] = (lmmp_tune_param_value){.name = "BINOMIAL_DIV_K_THRESHOLD",
                                                 .default_value = (double)BINOMIAL_DIV_K_THRESHOLD,
                                                 .current_value = (double)state->current.div_k};
    state->parameters[1] = (lmmp_tune_param_value){.name = "BINOMIAL_RN_BASECASE_THRESHOLD",
                                                 .default_value = (double)BINOMIAL_RN_BASECASE_THRESHOLD,
                                                 .current_value = (double)state->current.rn_threshold};
    state->first = state->current.div_k < FIRST_K ? (unsigned)state->current.div_k : FIRST_K;
    state->last = state->current.div_k > LAST_K ? (unsigned)state->current.div_k : LAST_K;
    snprintf(state->candidates, sizeof(state->candidates), "%u..%u step 1", state->first, state->last);
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context) {
    tune_state* state = context;
    const unsigned first = state->first, last = state->last;
    unsigned long counts[257] = {0};
    for (unsigned i = 0; i < ARRAY_SIZE(n_values); ++i) {
        const uint n = n_values[i], high = n / 2 < MAX_R ? n / 2 : MAX_R;
        const uint low = binomial_r_for_rn(n, 4, high, state->current.rn_threshold);
        uint previous = 0;
        for (unsigned j = 0; j < ARRAY_SIZE(k_levels); ++j) {
            const uint r = r_for_k(n, low, high, k_levels[j]);
            if (r == previous) continue;
            previous = r;
            const combin_tune_input input = combin_input(true, n, r);
            if (input.rn < state->current.rn_threshold) continue;
            mp_size_t nPr_n, fac_n;
            binomial_div_lengths(n, r, &nPr_n, &fac_n);
            const combin_tune_binding div = {LMMP_TUNE_NCR_DIV, state->current.rn_threshold, 256};
            const combin_tune_binding factor = {LMMP_TUNE_NCR_FACTOR, state->current.rn_threshold, 0};
            combin_tune_times times;
            if (!combin_measure("div_factor", binomial_entry(), &input, div, factor, options, &times))
                return EXIT_FAILURE;
            ++state->attempted;
            lmmp_tune_verbosef(options, "lengths n=%u r=%u nPr_n=%llu fac_n=%llu\n", n, r,
                               (unsigned long long)nPr_n, (unsigned long long)fac_n);
            if (!times.stable) {
                ++state->unstable;
                lmmp_tune_progress_step(progress, "n=%u r=%u unstable", n, r);
                continue;
            }
            ++state->stable;
            for (unsigned k = first; k <= last; ++k) {
                state->scores[k] += combin_loss(times, k * nPr_n > 128 * fac_n);
                ++counts[k];
            }
            lmmp_tune_progress_step(progress, "n=%u r=%u", n, r);
        }
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u attempted=%u\n", state->stable, state->unstable,
                       state->attempted);
    lmmp_tune_progress_sync_total(progress);
    lmmp_tune_progress_finish(progress);
    if (state->stable == 0) {
        const lmmp_tune_result_text result = {.available = false, .reason = "no stable measurement points"};
        lmmp_tune_print_result_text(&result);
        return EXIT_SUCCESS;
    }
    int best = (int)first;
    for (unsigned k = first + 1; k <= last; ++k)
        if (counts[k] != 0 && state->scores[k] / (double)counts[k] < state->scores[best] / (double)counts[best])
            best = (int)k;
    const double best_loss = state->scores[best] / (double)counts[best];
    int flat_low = best, flat_high = best;
    while (flat_low > (int)first && counts[flat_low - 1] != 0 &&
           state->scores[flat_low - 1] / (double)counts[flat_low - 1] <= best_loss + 0.001)
        --flat_low;
    while (flat_high < (int)last && counts[flat_high + 1] != 0 &&
           state->scores[flat_high + 1] / (double)counts[flat_high + 1] <= best_loss + 0.001)
        ++flat_high;
    char recommended[96], flat[128], canonical[96];
    snprintf(recommended, sizeof(recommended), "recommended  %d", best);
    snprintf(flat, sizeof(flat), "flat range   %d..%d (average loss <= best + 0.10 pp)", flat_low, flat_high);
    snprintf(canonical, sizeof(canonical), "recommended BINOMIAL_DIV_K_THRESHOLD = %d", best);
    const char* details[] = {recommended, flat};
    const lmmp_tune_result_text result = {.details = details,
                                          .detail_count = ARRAY_SIZE(details),
                                          .canonical = canonical,
                                          .available = true,
                                          .stable_points = state->stable,
                                          .total_points = state->attempted};
    lmmp_tune_print_result_text(&result);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    state.current = binomial_current();
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_binomial_div",
        .binding_mode = "runtime-branch",
        .consumer = "binomial div versus factor dispatch",
        .params = state.parameters,
        .param_count = ARRAY_SIZE(state.parameters),
        .candidates = state.candidates,
        .inputs = "11 n values x up to 14 r levels",
        .total_points = ARRAY_SIZE(n_values) * ARRAY_SIZE(k_levels),
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; both gates are read once at entry",
        "oracle=forced paths and hit counters match",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .configure_options = configure_options,
        .option_fn = binomial_option,
        .option_context = &state.current,
        .prepare_metadata = prepare_metadata,
        .run = run_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
