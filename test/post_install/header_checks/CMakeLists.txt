#  This file is part of t8code.
#  t8code is a C library to manage a collection (a forest) of multiple
#  connected adaptive space-trees of general element types in parallel.
#
#  Copyright (C) 2026 the developers
#
#  t8code is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 2 of the License, or
#  (at your option) any later version.
#
#  t8code is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with t8code; if not, write to the Free Software Foundation, Inc.,
#  51 Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.

# Post-install header check for the installed t8code headers.
#
# For every public header, this generates:
#   - one translation unit that includes the header twice
#     (self-containment + include guard check)
# plus
#   - one translation unit that includes all headers together
#     (headers coexist: no conflicting declarations, macro clashes, order issues)
#   - a trivial main()
# and links everything into one executable, so non-inline definitions in
# headers show up as "multiple definition" link errors.
#
# The check is the build itself: if header_check compiles and links, it passes.
# T8CODE is found by the parent CMakeLists.txt.

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
set(HEADER_CHECK_PACKAGE       "T8CODE"      CACHE STRING "Package name passed to find_package()")
set(HEADER_CHECK_TARGET        "T8CODE::T8"  CACHE STRING "Imported target whose headers are checked")
# Matched against the header path relative to the include dir, e.g.
# "t8_foo.h", "t8_cmesh/t8_cmesh.h", "t8_schemes/sub/bar.hxx".
# "^t8(_|\\.h$)" = everything starting with "t8_" (files and folders) plus t8.h
set(HEADER_CHECK_INCLUDE_REGEX "^t8(_|\\.h$)" CACHE STRING "Regex selecting this library's headers")
set(HEADER_CHECK_EXCLUDE_REGEX "/detail/"     CACHE STRING "Regex of headers to skip (empty = check all)")
set(HEADER_CHECK_CXX_STANDARD  "20"           CACHE STRING "Minimum C++ standard the headers must support")
# Include dirs of the target that are not checked, e.g. the installed test
# helpers, which need GoogleTest.
set(HEADER_CHECK_EXCLUDE_DIR_REGEX "/include/test/?$" CACHE STRING "Regex of include dirs not to check")

# ---------------------------------------------------------------------------
# Find the installed package (normally already done by the parent project)
# ---------------------------------------------------------------------------
if(NOT TARGET ${HEADER_CHECK_TARGET})
  find_package(${HEADER_CHECK_PACKAGE} CONFIG REQUIRED)
endif()

if(NOT TARGET ${HEADER_CHECK_TARGET})
  message(FATAL_ERROR "Package ${HEADER_CHECK_PACKAGE} does not provide target ${HEADER_CHECK_TARGET}")
endif()

get_target_property(inc_dirs ${HEADER_CHECK_TARGET} INTERFACE_INCLUDE_DIRECTORIES)
if(NOT inc_dirs)
  message(FATAL_ERROR "${HEADER_CHECK_TARGET} has no INTERFACE_INCLUDE_DIRECTORIES")
endif()

# ---------------------------------------------------------------------------
# Collect installed public headers
# ---------------------------------------------------------------------------
set(all_headers)
foreach(dir IN LISTS inc_dirs)
  if(NOT IS_DIRECTORY "${dir}")
    continue()
  endif()
  if(HEADER_CHECK_EXCLUDE_DIR_REGEX AND dir MATCHES "${HEADER_CHECK_EXCLUDE_DIR_REGEX}")
    message(STATUS "Header check: skipping include dir ${dir}")
    continue()
  endif()
  # Glob all headers, then keep only this library's (the include dir may also
  # contain headers of other libraries installed into the same prefix)
  file(GLOB_RECURSE headers RELATIVE "${dir}" CONFIGURE_DEPENDS
       "${dir}/*.h"
       "${dir}/*.hh"
       "${dir}/*.hpp"
       "${dir}/*.hxx")
  list(FILTER headers INCLUDE REGEX "${HEADER_CHECK_INCLUDE_REGEX}")
  if(HEADER_CHECK_EXCLUDE_REGEX)
    list(FILTER headers EXCLUDE REGEX "${HEADER_CHECK_EXCLUDE_REGEX}")
  endif()
  list(APPEND all_headers ${headers})
  if(headers)
    # Remember where the checked public t8code headers live;
    # these dirs must stay non-system
    list(APPEND t8code_include_dirs "${dir}")
  endif()
endforeach()

list(REMOVE_DUPLICATES all_headers)
list(SORT all_headers)

list(LENGTH all_headers num_headers)
if(num_headers EQUAL 0)
  message(FATAL_ERROR
    "No headers matching '${HEADER_CHECK_INCLUDE_REGEX}' found in: ${inc_dirs}\n"
    "Either the install is broken or HEADER_CHECK_INCLUDE_REGEX is wrong.")
endif()
message(STATUS "Header check: ${num_headers} public headers")

# ---------------------------------------------------------------------------
# Generate sources
# file(CONFIGURE) only rewrites files whose content changed, so
# re-configuring does not trigger needless rebuilds.
# ---------------------------------------------------------------------------
# Must not be named like the executable, which is written to the same dir
set(gen_dir "${CMAKE_CURRENT_BINARY_DIR}/generated_header_tests")
set(sources)
set(all_in_one_content "// All public headers in one translation unit\n")

foreach(header IN LISTS all_headers)
  string(MAKE_C_IDENTIFIER "${header}" id)
  set(src "${gen_dir}/${id}.cpp")
  file(CONFIGURE OUTPUT "${src}" @ONLY CONTENT
"#include <@header@>
#include <@header@> // second include: include guard / #pragma once check
")
  list(APPEND sources "${src}")
  string(APPEND all_in_one_content "#include <${header}>\n")
endforeach()

file(CONFIGURE OUTPUT "${gen_dir}/all_headers.cpp" @ONLY CONTENT "${all_in_one_content}")
file(CONFIGURE OUTPUT "${gen_dir}/main.cpp"        @ONLY CONTENT "int main() { return 0; }\n")

list(APPEND sources "${gen_dir}/all_headers.cpp" "${gen_dir}/main.cpp")

# ---------------------------------------------------------------------------
# Build target: part of the normal build, so a header problem fails the
# build just as it would in a downstream project.
# ---------------------------------------------------------------------------
add_executable(header_check ${sources})
target_link_libraries(header_check PRIVATE ${HEADER_CHECK_TARGET})

set_target_properties(header_check PROPERTIES
  CXX_STANDARD            ${HEADER_CHECK_CXX_STANDARD}
  CXX_STANDARD_REQUIRED   ON
  CXX_EXTENSIONS          OFF
  # unity builds would merge the translation units again, contradicting
  # the idea of testing each header separately.
  UNITY_BUILD             OFF
  # Pass the include dirs of imported targets with -I instead of -isystem, so
  # that warnings in t8code's headers are not hidden (see the block below for
  # the dependencies' include dirs).
  NO_SYSTEM_FROM_IMPORTED ON
)

target_compile_options(header_check PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic -Werror>
  $<$<CXX_COMPILER_ID:MSVC>:/W4 /WX /permissive- /Zc:__cplusplus>)

# ---------------------------------------------------------------------------
# Treat the include dirs of all dependencies as system dirs.
#
# NO_SYSTEM_FROM_IMPORTED (see above) makes the compiler report warnings in
# t8code's headers. As a side effect, it does the same for the headers of all
# dependencies (VTK, OpenCASCADE, MPI, ...), so a warning inside e.g. VTK would
# fail the check. To avoid that, we collect the include dirs of T8CODE::T8 and
# of all targets it links against, and add them again as SYSTEM dirs, except
# the dirs that contain the headers we check.
# (Note: GCC and Clang treat a dir with both -I and -isystem as a system dir.)
# ---------------------------------------------------------------------------

# Returns (as out_var) the include dirs of root_target and of all targets it
# links against, directly or indirectly. Example for T8CODE::T8:
#   T8CODE::T8 -> SC::SC, P4EST::P4EST, MPI::MPI_C, VTK::IOXML, ...
#   VTK::IOXML -> VTK::CommonCore, ...
# yields the include dirs of all of these targets.
function(header_check_collect_include_dirs root_target out_var)

  # Breadth-first walk through the dependency graph.
  # 'targets' holds every target found so far. We walk through it by index and
  # append newly found dependencies at the end, so the list is at the same time
  # the work list (entries after 'index') and the list of visited targets
  # (which prevents visiting a target twice, e.g. in dependency cycles).
  set(targets ${root_target})
  set(include_dirs)

  set(index 0)
  list(LENGTH targets num_targets)
  while(index LESS num_targets)
    list(GET targets ${index} current)
    math(EXPR index "${index} + 1")

    # 1. Collect the include dirs of the current target.
    #    We use get_property() rather than get_target_property(): for an unset
    #    property it returns an empty value instead of "<var>-NOTFOUND".
    foreach(property INTERFACE_INCLUDE_DIRECTORIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES)
      get_property(dirs TARGET ${current} PROPERTY ${property})
      list(APPEND include_dirs ${dirs})
    endforeach()

    # 2. Add the targets the current target links against to the list.
    #    INTERFACE_LINK_LIBRARIES may contain:
    #      - target names, e.g. "VTK::CommonCore"           -> added
    #      - "$<LINK_ONLY:target>" (static libraries)       -> unwrapped, added
    #      - library files, e.g. "/usr/lib/libTKernel.so"   -> skipped
    #      - linker flags, e.g. "-lpthread"                 -> skipped
    #      - other generator expressions                    -> skipped
    #    Only existing targets that are not in the list yet are added.
    get_property(dependencies TARGET ${current} PROPERTY INTERFACE_LINK_LIBRARIES)
    foreach(dependency IN LISTS dependencies)
      if(dependency MATCHES "^\\$<LINK_ONLY:([^>]+)>$")
        set(dependency "${CMAKE_MATCH_1}")
      endif()
      if(TARGET "${dependency}" AND NOT dependency IN_LIST targets)
        list(APPEND targets ${dependency})
      endif()
    endforeach()

    # The list may have grown, so update the loop bound.
    list(LENGTH targets num_targets)
  endwhile()

  # Clean up the collected dirs:
  #  - Keep only absolute paths. This drops unevaluated generator expressions
  #    and relative entries that some packages (e.g. VTK) export.
  #  - Normalize them, so different spellings of the same dir compare equal:
  #    get_filename_component(ABSOLUTE) resolves "." and "..", collapses "//"
  #    and drops a trailing "/".
  #  - Remove duplicates.
  set(result)
  foreach(dir IN LISTS include_dirs)
    if(IS_ABSOLUTE "${dir}")
      get_filename_component(dir "${dir}" ABSOLUTE)
      list(APPEND result "${dir}")
    endif()
  endforeach()
  list(REMOVE_DUPLICATES result)
  set(${out_var} ${result} PARENT_SCOPE)
endfunction()

# ---------------------------------------------------------------------------

# Call helper function to collect system include directories.
header_check_collect_include_dirs(${HEADER_CHECK_TARGET} system_include_dirs)

# Remove the dirs containing the public t8code headers from the list: they must 
# stay normal -I dirs, otherwise warnings in t8code's headers would be hidden.
# This also matters if a dependency exports the same dir, e.g. when sc and
# p4est are installed into the same prefix as t8code.
foreach(dir IN LISTS t8code_include_dirs)
  get_filename_component(dir "${dir}" ABSOLUTE)   # same normalization as above
  list(REMOVE_ITEM system_include_dirs "${dir}")
endforeach()

# Add the remaining dirs as SYSTEM dirs (-isystem) and print them, so it is
# visible in the configure output which dirs are excluded from the check.
if(system_include_dirs)
  list(JOIN system_include_dirs "\n  " dirs_str)
  message(STATUS "Header check: treating dependency include dirs as system dirs:\n  ${dirs_str}")
  target_include_directories(header_check SYSTEM PRIVATE ${system_include_dirs})
endif()

# ---------------------------------------------------------------------------
# CTest entry: the real check already happened when header_check was built.
# Running the (empty) executable only lists the check in the CTest summary.
# ---------------------------------------------------------------------------
add_test(NAME t8code_post_install_header_check COMMAND header_check)
set_tests_properties(t8code_post_install_header_check PROPERTIES LABELS "post_install;headers")