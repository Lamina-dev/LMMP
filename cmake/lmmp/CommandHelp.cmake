#  Copyright (C) 2026 HJimmyK (Jericho Knox)
#
#  This file is part of LMMP.
#
#  LMMP is free software: you can redistribute it and/or modify it
#  under the terms of the GNU Lesser General Public License as
#  published by the Free Software Foundation, either version 3 of
#  the License, or (at your option) any later version.
#
#  This library is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public
#  License along with this library.  If not, see
#  <https://www.gnu.org/licenses/>.
#
#  SPDX-License-Identifier: LGPL-3.0-or-later

set(LMMP_HELP_help [=[
Usage:
  lmmp_config help
  lmmp_config help <command>
  lmmp_config <command> --help

General help lists commands. Command help shows the syntax, options and examples.
]=])

set(LMMP_HELP_init [=[
Usage: lmmp_config init <name> [settings]

Create and select a new build. The name can contain letters, digits, hyphens and
underscores and must start with a letter or digit. The default output directory
is dist/lmmp/<name>/. CMake generates the build files when first needed.
For available settings, run lmmp_config set --help.

Examples:
  lmmp_config init release
  lmmp_config init debug --build-type Debug --tests ON
]=])

set(LMMP_HELP_builds [=[
Usage: lmmp_config builds

List the builds in this checkout. An asterisk marks the current build.
Use 'lmmp_config switch <name>' to select a build from the list.
]=])

set(LMMP_HELP_status [=[
Usage: lmmp_config status

Show the current build name, build type, build directory and output directory.
Use 'lmmp_config options' to see its other settings.
]=])

set(LMMP_HELP_switch [=[
Usage: lmmp_config switch <name>

Select an existing build for subsequent commands. Its configuration, generated
build files and artifacts remain available when switching back to it.

Example:
  lmmp_config switch release
]=])

set(LMMP_HELP_fork [=[
Usage: lmmp_config fork <name> [settings]

Create a build with the current build's settings, including its output directory.
Supply settings to override specific inherited values. Use 'switch' to select
the new build after creating it. For available overrides, run lmmp_config set --help.

When the chosen output directory is shared, enter y to accept the risk of
overwriting files, n to choose another directory, or Enter to cancel. A new
path that is also shared triggers the same prompt.

Examples:
  lmmp_config fork debug --build-type Debug
  lmmp_config fork bench --output-dir "dist/bench output"
  lmmp_config switch debug
]=])

set(LMMP_HELP_rename [=[
Usage: lmmp_config rename <name>

Rename the current build and its build directory. The configured output
directory stays at its saved path. CMake regenerates the build files when
needed. If the destination is an existing build, y deletes that build
directory and uses its name. Enter or n cancels the rename.

Example:
  lmmp_config rename release-gcc
]=])

set(LMMP_HELP_options [=[
Usage: lmmp_config options

List the saved LMMP settings and their values for the current build.
Use 'lmmp_config set --help' for the accepted setting names and values.
]=])

set(LMMP_HELP_set [=[
Usage:
  lmmp_config set <key> <value> [settings]
  lmmp_config set --set <NAME>=<value> [settings]

Change settings in the current build, configure, then build the public library.
Use a short key such as build-type, its flag form --build-type, or a full
CMake option name. Multiple settings can be applied in one command.

A generator or compiler change regenerates the CMake build files in this build.
A change to a shared output directory asks you to confirm the overwrite risk.

Examples:
  lmmp_config set build-type Debug --asm GENERIC
  lmmp_config set --output-dir "dist/debug output"
  lmmp_config set --set LMMP_DEBUG_ASSERT_CHECK=ON
]=])

set(LMMP_HELP_targets [=[
Usage:
  lmmp_config targets [type] [--module <name>] [--names-only]
  lmmp_config targets --list [-a] [module] [type]

Refresh the current build's target list through CMake. Target types are
library, perf, tune, test and example. Test and example targets appear when
enabled in this build.

  --list           Show targets by source directory, including libraries.
                   Show up to five targets per directory, then ... if needed.
  -a               Show every matching target in the tree.
  --module <name>  Filter by module. Tree view also accepts a bare module name.
  --type <type>    Filter by type. A bare type name works too.
  --names-only     Print full target names, one per line, in the flat view.

Examples:
  lmmp_config targets --list numth
  lmmp_config targets --list perf
  lmmp_config targets --list -a numth perf
  lmmp_config targets perf --module numth --names-only
]=])

set(LMMP_HELP_build [=[
Usage: lmmp_config build [target ...]

Build the public library by default. Select specific targets by their full
names, unique short names or type:short-name. Select groups by type or
type_module. Several selectors can be passed together. The build tool reuses
up-to-date artifacts and dependencies from the current build.

Examples:
  lmmp_config build trialdiv
  lmmp_config build tune:trialdiv tune_lmmpn_mul_toom22
  lmmp_config build perf_numth
]=])

set(LMMP_HELP_run [=[
Usage: lmmp_config run <target> [-- <arguments> ...]

Build and run one executable target. Select it by its full name, unique
short name or type:short-name. Arguments after -- go to the executable.

Examples:
  lmmp_config run trialdiv -- --info
  lmmp_config run trialdiv -- --help
]=])

set(LMMP_HELP_test [=[
Usage: lmmp_config test [module]

Build and run tests through CTest. Specify a module to run its test target,
or omit it to run all test modules. The command enables tests for this
invocation and keeps the saved tests setting.

Examples:
  lmmp_config test
  lmmp_config test numth
]=])

set(LMMP_HELP_debug [=[
Usage: lmmp_config debug [target ...]

Set the current build's default build type to Debug and compile. Without
a target, build the public library. Use the selectors from 'build --help'
to compile specific programs. Use 'set --help' to find the assertion settings.

Example:
  lmmp_config debug trialdiv
]=])

set(LMMP_HELP_release [=[
Usage: lmmp_config release [target ...]

Set the current build's default build type to Release and compile. Without
a target, build the public library. Use the selectors from 'build --help'
to compile specific programs.

Example:
  lmmp_config release trialdiv
]=])

function(lmmp_help_settings)
    message("Settings (use the flags below or --set NAME=VALUE):")
    foreach(option IN LISTS LMMP_OPTION_NAMES)
        if(DEFINED KEY_${option})
            set(label "--${KEY_${option}} <value> (${option})")
        else()
            set(label "--set ${option}=<value>")
        endif()
        set(type "${TYPE_${option}}")
        lmmp_option_choices("${type}" choices)
        if(type STREQUAL "bool")
            set(choices ON OFF)
        endif()
        set(values "")
        if(choices)
            string(JOIN ", " list ${choices})
            set(values " Values: ${list}.")
        endif()
        set(default "${DEFAULT_${option}}")
        if(NOT default STREQUAL "")
            string(APPEND values " Default: ${default}.")
        endif()
        message("  ${label}\n      ${DESCRIPTION_${option}}.${values}")
    endforeach()
endfunction()

function(lmmp_help command)
    if(command STREQUAL "")
        message([=[
LMMP build command

  lmmp_config                               Open the terminal menu
  lmmp_config init <name> [settings]         Create and select a build
  lmmp_config builds                         List builds
  lmmp_config status                         Show the current build
  lmmp_config switch <name>                  Select a build
  lmmp_config fork <name> [settings]         Copy settings into a new build
  lmmp_config rename <name>                  Rename the current build
  lmmp_config options                        Show current settings
  lmmp_config set <key> <value> [settings]   Apply settings and build the public library
  lmmp_config targets [type] [--module m]    List available targets
  lmmp_config build [target ...]             Build the given targets or the public library
  lmmp_config run <target> [-- args ...]     Build and run an executable
  lmmp_config test [module]                  Build and run tests
  lmmp_config debug|release [target ...]     Change type in the current build and compile

Use 'lmmp_config <command> --help' or 'lmmp_config help <command>' for details.
]=])
        return()
    endif()
    if(NOT DEFINED LMMP_HELP_${command})
        message(FATAL_ERROR "Unknown command '${command}'. Run 'lmmp_config help'.")
    endif()
    message("${LMMP_HELP_${command}}")
    if(command STREQUAL "set")
        lmmp_help_settings()
    endif()
endfunction()
