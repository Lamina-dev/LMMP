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
#include "numth/ele_mul.h"
#include "tune/runner.h"

/*
Tune target: BINOMIAL_RN_BASECASE_THRESHOLD.
Dispatch: the binomial kernel uses basecase below the threshold and the larger
div or factor path at or above it. The threshold is read once per call.
Forced paths: basecase binds rn=rn+1; the other binding uses the deployed path.
Equivalence: both gates are read once at entry, so the forced and deployed paths
agree.
Scoring: mean selected-path loss relative to the faster path.
Oracle: forced paths, hit counters, and canaries must match; a separate
verification set checks the recommendation at unchanged deployed call sites.
*/
enum { FIRST_RN = 8, LAST_RN = 144, MAX_FACTOR_N = 2097152 };

static const mp_hlimb_t n_values[] = {512, 2048, 4095, 4096, 8192, 32768, 65535,
                                 65536, 131072, 524288, 2097152, 0x10000003, MP_HLIMB_MAX};
static const unsigned rn_levels[] = {6, 8, 12, 16, 17, 18, 19, 20, 22, 24, 28, 32,
                                     36, 40, 48, 56, 64, 80, 96, 112, 128, 144, 160};

typedef struct {
    binomial_tune_options current;
    lmmp_tune_param_value parameters[2];
    double scores[257];
    unsigned long counts[257];
    double by_group[3][257];
    unsigned group_counts[3];
    unsigned stable;
    unsigned unstable;
    unsigned attempted;
} tune_state;

static lmmp_tune_combin_path binomial_large_path(const combin_tune_input* input, mp_size_t div_k) {
    if (input->n <= NCR_SHORT_LIMIT) return LMMP_TUNE_NCR_FACTOR;
    mp_size_t nPr_n, fac_n;
    binomial_div_lengths(input->n, input->r, &nPr_n, &fac_n);
    return div_k * nPr_n > 128 * fac_n ? LMMP_TUNE_NCR_DIV : LMMP_TUNE_NCR_FACTOR;
}

static lmmp_tune_combin_path binomial_path(const combin_tune_input* input, binomial_tune_options binding) {
    return input->rn < binding.rn_threshold ? LMMP_TUNE_NCR_BASECASE : binomial_large_path(input, binding.div_k);
}

static bool factor_path_measurable(const combin_tune_input* input, const lmmp_tune_options* options) {
    if (input->n <= NCR_SHORT_LIMIT)
        return true;
    if (input->n > MAX_FACTOR_N) {
        lmmp_tune_verbosef(options, "skipped n=%u r=%u: factor exceeds grid bound\n", input->n, input->r);
        return false;
    }
    /* 每个不同的奇素因数至少占一位。此范围内宽素因数的指数至多为 1，
       所以只需检查第一次调用是否会把它们交给窄因子批乘分支。 */
    fac_ptr factors = lmmp_alloc(sizeof(*factors) * LIMB_BITS * input->rn);
    const mp_hlimb_t count = lmmp_factors_ratio_(factors, input->n, input->n - input->r, input->r);
    bool measurable = true;
    if (count <= lmmp_tune_FACTORS_MUL_N_THRESHOLD)
        for (mp_hlimb_t i = 0; i < count; ++i)
            if (factors[i].f > MP_QLIMB_MAX) {
                measurable = false;
                break;
            }
    lmmp_free(factors);
    if (!measurable)
        lmmp_tune_verbosef(options, "skipped n=%u r=%u: wide factor would enter narrow batch multiplication\n",
                           input->n, input->r);
    return measurable;
}

static bool verify(unsigned candidate, binomial_tune_options current, const lmmp_tune_options* options) {
    static const mp_hlimb_t verify_n[] = {3072, 5120, 16384, 49152, 98304, 786432, 1572864, 0x20000001};
    const binomial_tune_options tuned = {candidate, current.div_k};
    const binomial_tune_options deployed = {BINOMIAL_RN_BASECASE_THRESHOLD, BINOMIAL_DIV_K_THRESHOLD};
    const mp_size_t low = candidate < deployed.rn_threshold ? candidate : deployed.rn_threshold;
    const mp_size_t high = candidate > deployed.rn_threshold ? candidate : deployed.rn_threshold;
    const mp_size_t lengths[] = {low, (low + high) / 2, high, high + 16};
    unsigned measured = 0;
    for (unsigned i = 0; i < ARRAY_SIZE(verify_n); ++i) {
        const mp_hlimb_t n = verify_n[i], min_r = n <= NCR_SHORT_LIMIT ? ODD_FACTORIAL_SIZE : 4;
        mp_hlimb_t previous = 0;
        for (unsigned j = 0; j < ARRAY_SIZE(lengths); ++j) {
            const mp_hlimb_t r = binomial_r_for_rn(n, min_r, n / 2, lengths[j]);
            if (r == previous) continue;
            previous = r;
            const combin_tune_input input = combin_input(true, n, r);
            const lmmp_tune_combin_path old_path = binomial_path(&input, deployed);
            const lmmp_tune_combin_path new_path = binomial_path(&input, tuned);
            if (old_path == new_path) continue;
            if ((old_path == LMMP_TUNE_NCR_FACTOR || new_path == LMMP_TUNE_NCR_FACTOR) &&
                !factor_path_measurable(&input, options)) continue;
            const combin_tune_binding old = {old_path, deployed.rn_threshold, deployed.div_k};
            const combin_tune_binding next = {new_path, tuned.rn_threshold, tuned.div_k};
            combin_tune_times times;
            if (!combin_measure("verify", binomial_entry(), &input, old, next, options, &times)) return false;
            measured += times.stable;
        }
    }
    lmmp_tune_verbosef(options, "verification stable=%u low=compiled_defaults high=joint_candidate\n", measured);
    return true;
}

static void configure_options(lmmp_tune_options* options, void* context) {
    (void)context;
    options->samples = 3;
    options->min_ms = 2.0;
    options->max_retry = 1;
}

static bool basecase_option(void* opaque, const char* option, const char* value) {
    binomial_tune_options* current = opaque;
    binomial_tune_options parsed = *current;
    if (!binomial_option(&parsed, option, value)) return false;
    if (strcmp(option, "--rn-threshold") == 0 && parsed.rn_threshold < FIRST_RN) {
        fprintf(stderr, "%s requires an integer in [%d,256]\n", option, FIRST_RN);
        return false;
    }
    *current = parsed;
    return true;
}

static int prepare_metadata(void* opaque) {
    tune_state* state = opaque;
    state->parameters[0] = (lmmp_tune_param_value){.name = "BINOMIAL_RN_BASECASE_THRESHOLD",
                                                 .default_value = (double)BINOMIAL_RN_BASECASE_THRESHOLD,
                                                 .current_value = (double)state->current.rn_threshold};
    state->parameters[1] = (lmmp_tune_param_value){.name = "BINOMIAL_DIV_K_THRESHOLD",
                                                 .default_value = (double)BINOMIAL_DIV_K_THRESHOLD,
                                                 .current_value = (double)state->current.div_k};
    return EXIT_SUCCESS;
}

static int run_tuning(lmmp_tune_options* options, lmmp_tune_progress* progress, void* context) {
    tune_state* state = context;
    const unsigned first = FIRST_RN;
    const unsigned last = state->current.rn_threshold > LAST_RN ? (unsigned)state->current.rn_threshold : LAST_RN;
    const char* groups[] = {"ushort_factor", "uint_div", "uint_factor"};
    for (unsigned i = 0; i < ARRAY_SIZE(n_values); ++i) {
        const mp_hlimb_t n = n_values[i], min_r = n <= NCR_SHORT_LIMIT ? ODD_FACTORIAL_SIZE : 4;
        mp_hlimb_t previous = 0;
        for (unsigned j = 0; j < ARRAY_SIZE(rn_levels); ++j) {
            const mp_hlimb_t r = binomial_r_for_rn(n, min_r, n / 2, rn_levels[j]);
            const combin_tune_input input = combin_input(true, n, r);
            if (r == previous || input.rn < rn_levels[j]) continue;
            previous = r;
            const lmmp_tune_combin_path large = binomial_large_path(&input, state->current.div_k);
            if (large == LMMP_TUNE_NCR_FACTOR && !factor_path_measurable(&input, options))
                continue;
            const unsigned group = n <= NCR_SHORT_LIMIT ? 0 : (large == LMMP_TUNE_NCR_DIV ? 1 : 2);
            const combin_tune_binding basecase = {LMMP_TUNE_NCR_BASECASE, input.rn + 1, state->current.div_k};
            const combin_tune_binding other = {large, 0, state->current.div_k};
            combin_tune_times times;
            if (!combin_measure(groups[group], binomial_entry(), &input, basecase, other, options, &times))
                return EXIT_FAILURE;
            ++state->attempted;
            if (!times.stable) {
                ++state->unstable;
                lmmp_tune_progress_step(progress, "n=%u rn=%llu unstable", n, (unsigned long long)input.rn);
                continue;
            }
            ++state->stable;
            ++state->group_counts[group];
            for (unsigned candidate = first; candidate <= last; ++candidate) {
                const double loss = combin_loss(times, input.rn < candidate);
                state->scores[candidate] += loss;
                state->by_group[group][candidate] += loss;
                ++state->counts[candidate];
            }
            lmmp_tune_progress_step(progress, "n=%u rn=%llu", n, (unsigned long long)input.rn);
        }
    }
    for (unsigned g = 0; g < 3; ++g) {
        if (state->group_counts[g] != 0)
            lmmp_tune_verbosef(options, "group=%s stable=%u\n", groups[g], state->group_counts[g]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u attempted=%u\n", state->stable, state->unstable,
                       state->attempted);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_absolute(
        "BINOMIAL_RN_BASECASE_THRESHOLD", state->scores, state->counts, (int)first, (int)last,
        (int)state->current.rn_threshold, state->stable, state->attempted, 0.001, "average loss <= best + 0.10 pp");
    if (result.available && !result.at_boundary && !verify((unsigned)result.recommended, state->current, options))
        return EXIT_FAILURE;
    lmmp_tune_progress_sync_total(progress);
    lmmp_tune_progress_finish(progress);
    lmmp_tune_print_result_1d(&result);
    return EXIT_SUCCESS;
}

int main(int argc, char** argv) {
    tune_state state = {0};
    state.current = binomial_current();
    const lmmp_tune_run_spec spec = {
        .program = "tune_numth_binomial_basecase",
        .binding_mode = "runtime-branch",
        .consumer = "binomial basecase versus deployed div/factor path",
        .params = state.parameters,
        .param_count = ARRAY_SIZE(state.parameters),
        .candidates = "8..max(current_rn,144) step 1",
        .inputs = "13 n columns x up to 23 rn levels",
        .limitation = "wide factors must pass the factor-multiplication path contract",
        .total_points = ARRAY_SIZE(n_values) * ARRAY_SIZE(rn_levels),
    };
    static const char* const extra_info[] = {
        "forced_root_equivalence=all; both gates are read once at entry",
        "oracle=forced paths, hit counters, canaries, and a separate verification set",
    };
    const lmmp_tune_app app = {
        .spec = &spec,
        .extra_info = extra_info,
        .extra_info_count = ARRAY_SIZE(extra_info),
        .configure_options = configure_options,
        .option_fn = basecase_option,
        .option_context = &state.current,
        .prepare_metadata = prepare_metadata,
        .run = run_tuning,
    };
    return lmmp_tune_main(argc, argv, &app, &state);
}
