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

#include "tune/runner.h"

#include <stdlib.h>

static void print_info_param_(const lmmp_tune_param_value* param) {
    const char* role = param->fixed ? " role=fixed" : "";
    if (param->is_double)
        printf("parameter=%s default=%.10g current=%.10g%s\n", param->name, param->default_value, param->current_value,
               role);
    else
        printf("parameter=%s default=%.0f current=%.0f%s\n", param->name, param->default_value, param->current_value,
               role);
}

static void print_info_(const lmmp_tune_run_spec* spec, const lmmp_tune_app* app) {
    printf("program=%s\n", spec->program);
    printf("binding_mode=%s\n", spec->binding_mode != NULL ? spec->binding_mode : "runtime-branch");
    if (spec->consumer != NULL) printf("consumer=%s\n", spec->consumer);
    for (unsigned i = 0; i < spec->param_count; ++i) print_info_param_(&spec->params[i]);
    if (spec->candidates != NULL) printf("candidate_range=%s\n", spec->candidates);
    if (spec->inputs != NULL) printf("input_range=%s\n", spec->inputs);
    if (spec->limitation != NULL) printf("limitation=%s\n", spec->limitation);
    if (spec->total_points != 0)
        printf("input_points=%u\n", spec->total_points);
    else
        puts("input_points=dynamic");
    if (spec->adaptive) puts("grid_sampling=adaptive (use --full-grid for exhaustive measurement)");
    for (unsigned i = 0; i < app->extra_info_count; ++i) puts(app->extra_info[i]);
    lmmp_tune_print_env(stdout, "");
}

static void print_current_(const lmmp_tune_run_spec* spec) {
    for (unsigned i = 0; i < spec->param_count; ++i) {
        const lmmp_tune_param_value* param = &spec->params[i];
        if (param->fixed) continue;
        if (param->is_double)
            lmmp_tune_print_current_double(param->name, param->default_value, param->current_value);
        else
            lmmp_tune_print_current(param->name, (unsigned long long)param->default_value,
                                    (unsigned long long)param->current_value);
    }
}

static void print_help_(const lmmp_tune_app* app, const lmmp_tune_options* defaults) {
    lmmp_tune_usage(app->spec->program, defaults);
    for (unsigned i = 0; i < app->extra_help_count; ++i) puts(app->extra_help[i]);
}

int lmmp_tune_main(int argc, char** argv, const lmmp_tune_app* app, void* context) {
    if (app == NULL || app->spec == NULL || app->run == NULL) {
        fputs("invalid tune application description\n", stderr);
        return EXIT_FAILURE;
    }

    lmmp_tune_options options;
    lmmp_tune_options_init(&options);
    if (app->configure_options != NULL) app->configure_options(&options, context);
    const lmmp_tune_options defaults = options;
    const bool parsed = app->option_fn == NULL
                            ? lmmp_tune_parse(argc, argv, &options)
                            : lmmp_tune_parse_ex(argc, argv, &options, app->option_fn, app->option_context);
    if (!parsed) return EXIT_FAILURE;
    if (options.action == LMMP_TUNE_HELP) {
        print_help_(app, &defaults);
        return EXIT_SUCCESS;
    }

    lmmp_set_abort_fn(lmmp_tune_abort);
    lmmp_global_init();
    if (app->prepare_metadata != NULL && app->prepare_metadata(context) != EXIT_SUCCESS) {
        lmmp_global_deinit();
        return EXIT_FAILURE;
    }
    if (options.action == LMMP_TUNE_INFO) {
        print_info_(app->spec, app);
        lmmp_global_deinit();
        return EXIT_SUCCESS;
    }
    if (options.action == LMMP_TUNE_CURRENT) {
        print_current_(app->spec);
        lmmp_global_deinit();
        return EXIT_SUCCESS;
    }

    int result = EXIT_SUCCESS;
    if (app->prepare != NULL && app->prepare(context) != EXIT_SUCCESS) {
        result = EXIT_FAILURE;
        goto finish;
    }
    lmmp_tune_progress progress;
    if (!lmmp_tune_run_begin(&options, app->spec, &progress)) {
        result = EXIT_FAILURE;
        goto finish;
    }
    result = app->run(&options, &progress, context);
    lmmp_tune_run_end(&options, &progress);

finish:
    if (app->cleanup != NULL) app->cleanup(context);
    lmmp_global_deinit();
    return result;
}
