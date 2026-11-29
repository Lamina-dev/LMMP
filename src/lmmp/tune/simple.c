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

#include "tune/simple.h"

#include <stdlib.h>

int lmmp_tune_run_simple_1d(const lmmp_tune_simple_1d* spec,
                            lmmp_tune_options* options,
                            lmmp_tune_progress* progress,
                            void* context,
                            double* scores,
                            unsigned long* counts) {
    unsigned stable_points = 0;
    unsigned unstable_points = 0;
    for (mp_size_t n = spec->min_n; n <= spec->max_n; n += spec->step_n) {
        double low_us, high_us;
        bool stable;
        if (spec->measure_point(context, options, n, &low_us, &high_us, &stable) != EXIT_SUCCESS)
            return EXIT_FAILURE;
        if (!stable) {
            ++unstable_points;
            lmmp_tune_progress_step(progress, "n=%llu unstable", (unsigned long long)n);
            continue;
        }
        lmmp_tune_score_point_step(scores, counts, spec->candidate_min, spec->candidate_max, spec->candidate_step, n,
                                   0, low_us, high_us);
        ++stable_points;
        lmmp_tune_progress_step(progress, "n=%llu", (unsigned long long)n);
    }

    const int step = spec->candidate_step > 0 ? spec->candidate_step : 1;
    for (int candidate = spec->candidate_min; candidate <= spec->candidate_max; candidate += step) {
        if (counts[candidate] != 0)
            lmmp_tune_verbosef(options, "candidate=%d mean_us=%.6f points=%lu\n", candidate,
                               scores[candidate] / (double)counts[candidate], counts[candidate]);
    }
    lmmp_tune_verbosef(options, "summary stable=%u unstable=%u\n", stable_points, unstable_points);
    lmmp_tune_progress_finish(progress);
    const lmmp_tune_result_1d result = lmmp_tune_compute_result_1d_step(
        spec->parameter, scores, counts, spec->candidate_min, spec->candidate_max, step, spec->current,
        stable_points, spec->point_count);
    lmmp_tune_print_result_1d(&result);
    return EXIT_SUCCESS;
}
