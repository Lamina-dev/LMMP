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

cmake_minimum_required(VERSION 3.20)

function(lmmp_build_help)
    message("LMMP target build tool")
    message("")
    message("Usage:")
    message("  cmake -P cmake/lmmp/build.cmake -- build -B <dir> -t <selector> [--yes]")
    message("")
    message("Arguments:")
    message("  -B, --build-dir <dir>          Configured build tree; defaults to 'build'")
    message("  -t, --target <selector>        Target type, module, or exact target name")
    message("  -y, --yes                      Build without the confirmation prompt")
    message("  -h, --help                     Show this help")
    message("")
    message("Selectors:")
    message("  library                        All library targets")
    message("  perf                           All performance targets")
    message("  tune                           All tune targets")
    message("  test                           All enabled test targets")
    message("  example                        All enabled example targets")
    message("  perf_numth                     All performance targets in module numth")
    message("  tune_numth                     All tune targets in module numth")
    message("  tune_numth_trialdiv            One exact target")
    message("")
    message("Discover targets:")
    message("  cmake -P cmake/lmmp/config.cmake -- list targets -B build")
    message("  cmake -P cmake/lmmp/config.cmake -- list targets -B build --type tune")
endfunction()

if(CMAKE_ARGC LESS 5 OR CMAKE_ARGV4 STREQUAL "help"
        OR CMAKE_ARGV4 STREQUAL "-h" OR CMAKE_ARGV4 STREQUAL "--help")
    lmmp_build_help()
    return()
endif()
if(NOT CMAKE_ARGV4 STREQUAL "build")
    message(FATAL_ERROR "Unknown command '${CMAKE_ARGV4}'. Run 'help' for usage.")
endif()

set(LMMP_BUILD_DIR build)
set(LMMP_TARGET "")
set(LMMP_ASSUME_YES FALSE)
math(EXPR _last_arg "${CMAKE_ARGC} - 1")
set(_i 5)
while(_i LESS_EQUAL _last_arg)
    set(_arg "${CMAKE_ARGV${_i}}")
    if(_arg STREQUAL "-B" OR _arg STREQUAL "--build-dir")
        math(EXPR _i "${_i} + 1")
        if(_i GREATER _last_arg)
            message(FATAL_ERROR "${_arg} requires a directory.")
        endif()
        set(LMMP_BUILD_DIR "${CMAKE_ARGV${_i}}")
    elseif(_arg STREQUAL "-t" OR _arg STREQUAL "--target")
        math(EXPR _i "${_i} + 1")
        if(_i GREATER _last_arg)
            message(FATAL_ERROR "${_arg} requires a target selector.")
        endif()
        set(LMMP_TARGET "${CMAKE_ARGV${_i}}")
    elseif(_arg STREQUAL "-y" OR _arg STREQUAL "--yes")
        set(LMMP_ASSUME_YES TRUE)
    elseif(_arg STREQUAL "-h" OR _arg STREQUAL "--help")
        lmmp_build_help()
        return()
    else()
        message(FATAL_ERROR "Unknown argument '${_arg}'. Run 'help' for usage.")
    endif()
    math(EXPR _i "${_i} + 1")
endwhile()

if(LMMP_TARGET STREQUAL "")
    message(FATAL_ERROR "A target selector is required. Run 'help' for usage.")
endif()
if(NOT EXISTS "${LMMP_BUILD_DIR}/CMakeCache.txt")
    message(FATAL_ERROR
        "No configured build tree found at '${LMMP_BUILD_DIR}'.\n"
        "Run: cmake -P cmake/lmmp/config.cmake -- configure -B ${LMMP_BUILD_DIR}")
endif()

set(_manifest "${LMMP_BUILD_DIR}/lmmp-targets.txt")
if(NOT EXISTS "${_manifest}")
    message(FATAL_ERROR
        "No target catalog found at '${_manifest}'.\n"
        "Reconfigure the build tree: cmake -P cmake/lmmp/config.cmake -- configure -B ${LMMP_BUILD_DIR}")
endif()

file(READ "${_manifest}" _contents)
string(REPLACE "\r" "" _contents "${_contents}")
string(REPLACE "\n" ";" _records "${_contents}")

set(_selected_targets)
foreach(_record IN LISTS _records)
    if(_record STREQUAL "")
        continue()
    endif()
    string(REPLACE "|" ";" _fields "${_record}")
    list(LENGTH _fields _field_count)
    if(NOT _field_count EQUAL 6)
        message(FATAL_ERROR "Invalid target catalog entry: ${_record}")
    endif()
    list(GET _fields 0 _target_name)
    if(_target_name STREQUAL "${LMMP_TARGET}")
        list(APPEND _selected_targets "${_target_name}")
    endif()
endforeach()

if(NOT _selected_targets)
    if(LMMP_TARGET MATCHES "^(library|test|example|perf|tune)(_([a-z0-9]+))?$")
        set(_selector_type "${CMAKE_MATCH_1}")
        set(_selector_module "${CMAKE_MATCH_3}")
        foreach(_record IN LISTS _records)
            if(_record STREQUAL "")
                continue()
            endif()
            string(REPLACE "|" ";" _fields "${_record}")
            list(GET _fields 0 _target_name)
            list(GET _fields 1 _target_type)
            list(GET _fields 2 _target_module)
            if(NOT _target_type STREQUAL "${_selector_type}")
                continue()
            endif()
            if(NOT _selector_module STREQUAL "" AND NOT _target_module STREQUAL "${_selector_module}")
                continue()
            endif()
            list(APPEND _selected_targets "${_target_name}")
        endforeach()
    else()
        message(FATAL_ERROR
            "Unknown target selector '${LMMP_TARGET}'.\n"
            "Use a type, '<type>_<module>', or an exact target name. Run 'help' for usage.")
    endif()
endif()

list(REMOVE_DUPLICATES _selected_targets)
list(SORT _selected_targets)
list(LENGTH _selected_targets _target_count)
if(_target_count EQUAL 0)
    message(FATAL_ERROR
        "No LMMP targets matched '${LMMP_TARGET}' in '${LMMP_BUILD_DIR}'.\n"
        "Run: cmake -P cmake/lmmp/config.cmake -- list targets -B ${LMMP_BUILD_DIR}")
endif()

message("${_target_count} LMMP targets selected:")
foreach(_target IN LISTS _selected_targets)
    message("  ${_target}")
endforeach()

if(NOT LMMP_ASSUME_YES)
    message("Build these targets? [y/N]")
    if(CMAKE_HOST_WIN32)
        execute_process(COMMAND cmd.exe /D /V:ON /C "set reply=& set /p reply=& echo(!reply!"
            OUTPUT_VARIABLE reply OUTPUT_STRIP_TRAILING_WHITESPACE)
    else()
        execute_process(COMMAND /bin/sh -c [=[IFS= read -r reply; printf '%s' "$reply"]=]
            OUTPUT_VARIABLE reply OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()
    string(TOLOWER "${reply}" reply)
    if(NOT reply STREQUAL "y" AND NOT reply STREQUAL "yes")
        message("Build cancelled.")
        return()
    endif()
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}" --build "${LMMP_BUILD_DIR}" --target ${_selected_targets}
    COMMAND_ERROR_IS_FATAL ANY)
