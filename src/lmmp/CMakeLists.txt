#  Copyright (C) 2026 HJimmyK (Jericho Knox)
#
#  This file is part of LMMP.
#
#  LMMP is free software: you can redistribute it and/or modify it
#  under the terms of the GNU Lesser General Public License as
#  published by the Free Software Foundation; either version 3 of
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

set(LIBLMMP_VERSION "4.3.0")

set(LMMP_MODULES allocator lmmp lmmpn mprand numth prime secret)

if(LMMP_BUILD_TESTS AND NOT LMMP_TARGET_SYSTEM STREQUAL "WIN")
    find_package(Threads REQUIRED)
endif()
set(LMMP_BACKEND generic)
if(LMMP_ASM_ENABLED)
    set(LMMP_BACKEND "${LMMP_ASM_ARCH}")
endif()

set(LMMP_GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
set(LMMP_TUNE_GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated-tune")
set(mparam "#ifndef LMMP_MPARAM_H\n#define LMMP_MPARAM_H\n")
set(tune_mparam "#ifndef LMMP_MPARAM_H\n#define LMMP_MPARAM_H\n")
set(param_names)
set(asm_sources)
set(library_sources)
set(public_exports)
set(tune_param_includes)
foreach(module IN LISTS LMMP_MODULES)
    file(GLOB ${module}_sources CONFIGURE_DEPENDS "${module}/*.c")
    list(APPEND library_sources ${${module}_sources})

    # 一个模块的架构实现整体替换其 generic 实现。
    file(GLOB module_asm CONFIGURE_DEPENDS "${module}/arch/${LMMP_BACKEND}/*.S")
    if(module_asm)
        list(APPEND asm_sources ${module_asm})
        if(LMMP_TARGET_SYSTEM STREQUAL "WIN" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${module}/arch/extern.def")
            list(APPEND public_exports "${module}/arch/extern.def")
        endif()
    else()
        file(GLOB module_generic CONFIGURE_DEPENDS "${module}/arch/generic/*.c")
        list(APPEND library_sources ${module_generic})
    endif()

    file(GLOB param_headers CONFIGURE_DEPENDS "${module}/arch/${LMMP_BACKEND}/mparam.h")
    if(param_headers)
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${param_headers})
        file(READ "${param_headers}" module_params)
        string(REGEX MATCHALL "#[ \t]*define[ \t]+[A-Za-z_][A-Za-z_0-9]*" definitions "${module_params}")
        foreach(definition IN LISTS definitions)
            string(REGEX REPLACE ".*[ \t]" "" name "${definition}")
            if(name IN_LIST param_names)
                message(FATAL_ERROR "Duplicate machine parameter ${name} in ${param_headers}")
            endif()
            list(APPEND param_names "${name}")
        endforeach()
        string(APPEND mparam "\n${module_params}")
        string(APPEND tune_mparam "\n${module_params}")
    endif()
    file(GLOB tune_param_headers CONFIGURE_DEPENDS "${module}/arch/tune/mparam.h")
    if(tune_param_headers)
        string(APPEND tune_param_includes "\n#include \"${module}/arch/tune/mparam.h\"")
    endif()
endforeach()
if(LMMP_ASM_ENABLED AND NOT asm_sources)
    message(FATAL_ERROR "No LMMP assembly sources for backend ${LMMP_BACKEND}")
endif()
list(APPEND library_sources ${asm_sources})
string(APPEND mparam "\n#endif\n")
string(APPEND tune_mparam "\n#ifdef LMMP_TUNE${tune_param_includes}\n#endif\n#endif\n")
file(GENERATE OUTPUT "${LMMP_GENERATED_DIR}/mparam.h" CONTENT "${mparam}")
file(GENERATE OUTPUT "${LMMP_TUNE_GENERATED_DIR}/mparam.h" CONTENT "${tune_mparam}")

function(lmmp_shared_library target output_name)
    add_library(${target} SHARED ${library_sources} ${ARGN})
    set_target_properties(${target} PROPERTIES OUTPUT_NAME "${output_name}")
    target_include_directories(${target}
        PUBLIC "${PROJECT_SOURCE_DIR}/include"
        PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${LMMP_GENERATED_DIR}")
    target_compile_definitions(${target} PRIVATE
        LMMP_VERSION_STR="${LIBLMMP_VERSION}")
    if(LMMP_TARGET_SYSTEM STREQUAL "WIN")
        target_compile_definitions(${target} PRIVATE LIBLMMP_EXPORTS)
        set_target_properties(${target} PROPERTIES PREFIX "")
    elseif(LMMP_TARGET_SYSTEM STREQUAL "LIN")
        target_link_libraries(${target} PRIVATE m)
    endif()
    lmmp_target_setup(${target} library)
    get_target_property(_lmmp_profile ${target} LMMP_BUILD_TYPE)
    target_compile_definitions(${target} PRIVATE LMMP_BUILD_TYPE_STR="${_lmmp_profile}")
endfunction()

lmmp_shared_library(liblmmp lmmp ${public_exports})
add_library(lmmp ALIAS liblmmp)
set_target_properties(liblmmp PROPERTIES
    C_VISIBILITY_PRESET hidden
    VERSION ${LIBLMMP_VERSION}
    SOVERSION 1)
get_target_property(_lmmp_catalog_profile liblmmp LMMP_BUILD_TYPE)
file(RELATIVE_PATH _lmmp_catalog_source "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}")
lmmp_catalog_target(liblmmp library core "${_lmmp_catalog_profile}" "${_lmmp_catalog_source}" default)

if(LMMP_OUTPUT_DIR)
    file(GLOB public_headers CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/include/lmmp/*.h")
    add_custom_command(TARGET liblmmp POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory "${OUTPUT_BIN}/include/lmmp"
        COMMAND ${CMAKE_COMMAND} -E copy ${public_headers} "${OUTPUT_BIN}/include/lmmp"
        VERBATIM)
endif()

lmmp_shared_library(liblmmp_internal lmmp_internal)
set_target_properties(liblmmp_internal PROPERTIES
    C_VISIBILITY_PRESET default
    EXCLUDE_FROM_ALL TRUE)
target_compile_definitions(liblmmp_internal PRIVATE LMMP_INTERNAL_BUILD)
target_compile_definitions(liblmmp_internal INTERFACE LMMP_INTERNAL_USE)
get_target_property(_lmmp_catalog_profile liblmmp_internal LMMP_BUILD_TYPE)
lmmp_catalog_target(liblmmp_internal library core "${_lmmp_catalog_profile}" "${_lmmp_catalog_source}" excluded)
if(LMMP_TARGET_SYSTEM STREQUAL "WIN")
    if(CMAKE_C_SIMULATE_ID STREQUAL "MSVC")
        set_target_properties(liblmmp_internal PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
    else()
        target_link_options(liblmmp_internal PRIVATE -Wl,--export-all-symbols)
    endif()
endif()

add_library(liblmmp_tune_internal SHARED ${library_sources} tune/params.c tune/kernels.c)
set_target_properties(liblmmp_tune_internal PROPERTIES
    OUTPUT_NAME "lmmp_tune_internal"
    C_VISIBILITY_PRESET default
    EXCLUDE_FROM_ALL TRUE)
target_include_directories(liblmmp_tune_internal
    PUBLIC "${PROJECT_SOURCE_DIR}/include"
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${LMMP_TUNE_GENERATED_DIR}")
target_compile_definitions(liblmmp_tune_internal PRIVATE
    LMMP_VERSION_STR="${LIBLMMP_VERSION}"
    LMMP_INTERNAL_BUILD
    LMMP_TUNE)
if(LMMP_TARGET_SYSTEM STREQUAL "WIN")
    target_compile_definitions(liblmmp_tune_internal PRIVATE LIBLMMP_EXPORTS)
    set_target_properties(liblmmp_tune_internal PROPERTIES PREFIX "")
elseif(LMMP_TARGET_SYSTEM STREQUAL "LIN")
    target_link_libraries(liblmmp_tune_internal PRIVATE m)
endif()
lmmp_target_setup(liblmmp_tune_internal library)
get_target_property(_lmmp_tune_profile liblmmp_tune_internal LMMP_BUILD_TYPE)
target_compile_definitions(liblmmp_tune_internal PRIVATE LMMP_BUILD_TYPE_STR="${_lmmp_tune_profile}")
if(LMMP_TARGET_SYSTEM STREQUAL "WIN")
    if(CMAKE_C_SIMULATE_ID STREQUAL "MSVC")
        set_target_properties(liblmmp_tune_internal PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
    else()
        target_link_options(liblmmp_tune_internal PRIVATE -Wl,--export-all-symbols)
    endif()
endif()
get_target_property(_lmmp_catalog_profile liblmmp_tune_internal LMMP_BUILD_TYPE)
lmmp_catalog_target(liblmmp_tune_internal library core "${_lmmp_catalog_profile}" "${_lmmp_catalog_source}" excluded)

function(lmmp_add_program target group)
    add_executable(${target} ${ARGN})
    target_include_directories(${target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${LMMP_GENERATED_DIR}")
    if(group STREQUAL "tune")
        target_link_libraries(${target} PRIVATE liblmmp_tune_internal)
        target_sources(${target} PRIVATE
            "${CMAKE_CURRENT_SOURCE_DIR}/tune/common.c"
            "${CMAKE_CURRENT_SOURCE_DIR}/tune/report.c"
            "${CMAKE_CURRENT_SOURCE_DIR}/tune/runner.c"
            "${CMAKE_CURRENT_SOURCE_DIR}/tune/simple.c")
        target_include_directories(${target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tune")
    else()
        target_link_libraries(${target} PRIVATE liblmmp_internal)
    endif()
    if(LMMP_TARGET_SYSTEM STREQUAL "LIN")
        target_link_libraries(${target} PRIVATE m)
    endif()
    lmmp_target_setup(${target} ${group})
    get_target_property(_lmmp_program_profile ${target} LMMP_BUILD_TYPE)
    target_compile_definitions(${target} PRIVATE LMMP_BUILD_TYPE_STR="${_lmmp_program_profile}")
endfunction()

if(LMMP_BUILD_TESTS AND LMMP_TARGET_SYSTEM STREQUAL "WIN")
    get_filename_component(compiler_bin "${CMAKE_C_COMPILER}" DIRECTORY)
endif()

set(program_targets "")
foreach(module IN LISTS LMMP_MODULES)
    if(LMMP_BUILD_TESTS)
        file(GLOB tests CONFIGURE_DEPENDS "${module}/test/*.c")
        if("${CMAKE_CURRENT_SOURCE_DIR}/${module}/test/main.c" IN_LIST tests)
            set(target "test_${module}")
            lmmp_add_program(${target} test ${tests} support/test.c)
            if(LMMP_TARGET_SYSTEM STREQUAL "WIN")
                add_test(NAME ${target} COMMAND ${CMAKE_COMMAND} -E env
                    "PATH=${compiler_bin};$ENV{PATH}" $<TARGET_FILE:${target}>)
            else()
                if(module STREQUAL "lmmp")
                    target_link_libraries(${target} PRIVATE Threads::Threads)
                endif()
                add_test(NAME ${target} COMMAND ${target})
            endif()
            get_target_property(_lmmp_catalog_profile ${target} LMMP_BUILD_TYPE)
            file(RELATIVE_PATH _lmmp_test_source "${PROJECT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/${module}/test")
            lmmp_catalog_target(${target} test ${module} "${_lmmp_catalog_profile}" "${_lmmp_test_source}" default)
        endif()
    endif()

    foreach(kind IN ITEMS perf tune)
        file(GLOB programs CONFIGURE_DEPENDS "${module}/${kind}/*.c")
        foreach(program IN LISTS programs)
            get_filename_component(name "${program}" NAME_WE)
            set(target "${kind}_${module}_${name}")
            lmmp_add_program(${target} ${kind} "${program}")
            set_target_properties(${target} PROPERTIES EXCLUDE_FROM_ALL TRUE)
            if(NOT LMMP_TARGET_SYSTEM STREQUAL "WIN")
                target_compile_definitions(${target} PRIVATE _POSIX_C_SOURCE=200809L)
            endif()
            get_target_property(_lmmp_catalog_profile ${target} LMMP_BUILD_TYPE)
            file(RELATIVE_PATH _lmmp_program_source "${PROJECT_SOURCE_DIR}" "${program}")
            lmmp_catalog_target(${target} ${kind} ${module} "${_lmmp_catalog_profile}" "${_lmmp_program_source}" excluded)
            string(APPEND program_targets "${target}\n")
        endforeach()
    endforeach()
endforeach()

file(GENERATE OUTPUT "${PROJECT_BINARY_DIR}/lmmp-programs.txt" CONTENT "${program_targets}")
