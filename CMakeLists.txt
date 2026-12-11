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

cmake_minimum_required( VERSION 3.19 )

include( cmake/GitProjectVersion.cmake )

project(
    T8CODE
    DESCRIPTION "Parallel algorithms and data structures for tree-based AMR with arbitrary element shapes."
    LANGUAGES C CXX
    VERSION "${T8CODE_VERSION_MAJOR}.${T8CODE_VERSION_MINOR}.${T8CODE_VERSION_PATCH}"
    )

include( GNUInstallDirs)
include( CTest )
include( CMakeDependentOption )

option( T8CODE_BUILD_AS_SHARED_LIBRARY "Whether t8code should be built as a shared or a static library" ON )
option( T8CODE_BUILD_PEDANTIC "Compile t8code with `-pedantic` as done in the Github CI." OFF )
option( T8CODE_BUILD_WALL "Compile t8code with `-Wall` as done in the Github CI." OFF )
option( T8CODE_BUILD_WERROR "Compile t8code with `-Werror` as done in the Github CI." OFF )
option( T8CODE_BUILD_WEXTRA "Compile t8code with extra warnings as done in the Github CI." OFF )
option( T8CODE_EXPORT_COMPILE_COMMANDS "Export the compile commands as json. Can be used by IDEs for code completion (e.g. intellisense, clangd)" OFF )

option( T8CODE_BUILD_TESTS "Build t8code's automated tests" ON )
cmake_dependent_option( T8CODE_BUILD_TPL_TESTS "Build the tests from libsc and p4est" OFF "T8CODE_BUILD_TESTS" OFF )

option( T8CODE_BUILD_EXAMPLES "Build t8code's examples" ON )
cmake_dependent_option( T8CODE_BUILD_TPL_EXAMPLES "Build the examples from libsc and p4est" OFF "T8CODE_BUILD_EXAMPLES" OFF )

option( T8CODE_BUILD_TUTORIALS "Build t8code's tutorials" ON )
option( T8CODE_BUILD_BENCHMARKS "Build t8code's benchmarks" ON )
option( T8CODE_BUILD_MESH_HANDLE "Build t8code's mesh handle" OFF )
option( T8CODE_BUILD_FORTRAN_INTERFACE "Build t8code's Fortran interface" OFF )

option( T8CODE_ENABLE_MPI "Enable t8code's features which rely on MPI" ON )
option( T8CODE_ENABLE_VTK "Enable t8code's features which rely on VTK" OFF )
option( T8CODE_ENABLE_OCC "Enable t8code's features which rely on OpenCASCADE" OFF )
option( T8CODE_ENABLE_EIGEN "Enable t8code's features which rely on Eigen" OFF )
option( T8CODE_ENABLE_GMSH "Enable t8code's features which rely on Gmsh" OFF )

option( T8CODE_USE_SYSTEM_SC "Use system-installed sc library" OFF )
option( T8CODE_USE_SYSTEM_P4EST "Use system-installed p4est library" OFF )
cmake_dependent_option( T8CODE_USE_SYSTEM_EIGEN "Use system-installed Eigen library" OFF "T8CODE_ENABLE_EIGEN" OFF )
cmake_dependent_option( T8CODE_USE_SYSTEM_GMSH "Use system-installed Gmsh library" OFF "T8CODE_ENABLE_GMSH" OFF )

option( T8CODE_BUILD_DOCUMENTATION "Build t8code's documentation" OFF )
cmake_dependent_option( T8CODE_BUILD_DOCUMENTATION_SPHINX "Build t8code's documentation using sphinx" OFF "T8CODE_BUILD_DOCUMENTATION" OFF )

# Parallel tests are launched as
#   ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${T8CODE_NUM_PROCS_PARALLEL_TESTS} ${MPIEXEC_PREFLAGS} <test> ${MPIEXEC_POSTFLAGS}
# The launcher can be customized via the standard FindMPI variables, e.g. -DMPIEXEC_PREFLAGS=--oversubscribe.
set(T8CODE_NUM_PROCS_PARALLEL_TESTS 4 CACHE STRING "Number of MPI processes used by the parallel tests (only relevant if build with MPI). CTest reserves this many slots of the ctest -j budget for each parallel test.")

include(cmake/PostInstallTests.cmake)

# Reading the option T8CODE_TEST_LEVEL: Possible choices are T8_TEST_LEVEL_FULL, T8_TEST_LEVEL_MEDIUM, or T8_TEST_LEVEL_BASIC. Default is T8_TEST_LEVEL_FULL.
set(T8CODE_TEST_LEVEL "T8_TEST_LEVEL_FULL" CACHE STRING "Test level: T8_TEST_LEVEL_FULL for full tests, T8_TEST_LEVEL_MEDIUM for less thorough tests, T8_TEST_LEVEL_BASIC for minimal tests. (WARNING: Use with care.)")
set_property(CACHE T8CODE_TEST_LEVEL PROPERTY STRINGS "T8_TEST_LEVEL_FULL" "T8_TEST_LEVEL_MEDIUM" "T8_TEST_LEVEL_BASIC")

# Parse string T8CODE_TEST_LEVEL into integer T8_TEST_LEVEL_INT for easier usage within the code.
if(T8CODE_TEST_LEVEL STREQUAL "T8_TEST_LEVEL_BASIC" )
    set(T8_TEST_LEVEL_INT 2)
elseif(T8CODE_TEST_LEVEL STREQUAL "T8_TEST_LEVEL_MEDIUM" )
    set(T8_TEST_LEVEL_INT 1)
elseif(T8CODE_TEST_LEVEL STREQUAL "T8_TEST_LEVEL_FULL" )
    set(T8_TEST_LEVEL_INT 0)
else()
    message( FATAL_ERROR "Invalid string for T8CODE_TEST_LEVEL: ${T8CODE_TEST_LEVEL}. Valid options are T8_TEST_LEVEL_FULL, T8_TEST_LEVEL_MEDIUM, or T8_TEST_LEVEL_BASIC.")
endif()

# Set a default build type if none was specified
set(default_build_type "Release")

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to '${default_build_type}' as none was specified.")
  set(CMAKE_BUILD_TYPE "${default_build_type}" CACHE
      STRING "Choose the type of build. Build types available: Release Debug RelWithDebInfo" FORCE)
endif()
# Set the possible values of build type for cmake-gui
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo")

if( CMAKE_BUILD_TYPE STREQUAL "Debug" )
  # Option to generate code coverage target.
  option( T8CODE_CODE_COVERAGE "Enable code coverage reporting" OFF)
  if(T8CODE_CODE_COVERAGE)
    include(./cmake/CodeCoverage.cmake)
  endif()
endif()

set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

if( T8CODE_BUILD_FORTRAN_INTERFACE )
    enable_language( Fortran )
endif()

if( T8CODE_ENABLE_MPI )
    if( T8CODE_BUILD_FORTRAN_INTERFACE )
      find_package( MPI 3.0 COMPONENTS C Fortran REQUIRED )
    else()
      find_package( MPI 3.0 COMPONENTS C REQUIRED )
    endif()
    set (gtest_disable_mpi OFF CACHE INTERNAL "disable gtest mpi support" FORCE)

    if( NOT MPIEXEC_EXECUTABLE )
        message( FATAL_ERROR "MPIEXEC was not found" )
    endif()
    set( SC_ENABLE_MPI ON CACHE INTERNAL "enable mpi support in libsc" FORCE)
else()
    set( gtest_disable_mpi ON CACHE INTERNAL "disable gtest mpi support" FORCE)
endif()

# Rpath options necessary for shared library install to work correctly in user projects.
# Compute the relative Rpath for proper library installation
set(libPath ${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_INSTALL_LIBDIR}) # Library directory)
cmake_path(RELATIVE_PATH libPath
    BASE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${CMAKE_INSTALL_BINDIR} # Binary directory
    OUTPUT_VARIABLE relativeRpath
)

set(CMAKE_INSTALL_RPATH_USE_LINK_PATH true)

if(APPLE)
    set(CMAKE_MACOSX_RPATH true)
    set(CMAKE_INSTALL_RPATH @loader_path @loader_path/${relativeRpath})
elseif(UNIX)
    set(CMAKE_INSTALL_RPATH $ORIGIN $ORIGIN/${relativeRpath})
endif()

############################################ ThirdParty ############################################

# Override default for this libsc option
set( BUILD_SHARED_LIBS ON CACHE BOOL "Build libsc as a shared library" )

# Prevent `libsc` and `p4est` from overwriting the default install prefix.
set(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT FALSE)

# Set some variables for the thirdparty libraries
set( gtest_force_shared_crt ON CACHE INTERNAL "" FORCE )
set( P4EST_BUILD_EXAMPLES ${T8CODE_BUILD_TPL_EXAMPLES} )
set( P4EST_BUILD_TESTING ${T8CODE_BUILD_TPL_TESTS} )
set( SC_BUILD_EXAMPLES ${T8CODE_BUILD_TPL_EXAMPLES} )
set( SC_BUILD_TESTING ${T8CODE_BUILD_TPL_TESTS} )

# When executing CMake tests for some thirdparty libraries like sc, i.e. check_c_source_compiles/check_cxx_source_compiles and others
# we need to ignore the -Werror option, since these tests often produce warnings (see check_mpicommshared.cmake from sc for example).
# If theses warnings are interpreted as errors, the test fails even though we want it to pass.
# This behaviour caused a serious bug and did not initialize our shared memory. See https://github.com/DLR-AMR/t8code/issues/1985.
set( T8CODE_OLD_CMAKE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS}" )
if (WIN32 AND NOT MINGW)
    set(CMAKE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS} /w" )
else()
    set(CMAKE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS} -w" )
endif()

# Do the same for the normal build flags to suppress warnings from the thirdparty library
set(ORIGINAL_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
set(ORIGINAL_C_FLAGS   "${CMAKE_C_FLAGS}")
if (WIN32 AND NOT MINGW)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /w" CACHE STRING "" FORCE)
    set(CMAKE_C_FLAGS   "${CMAKE_C_FLAGS}   /w" CACHE STRING "" FORCE)
else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -w" CACHE STRING "" FORCE)
    set(CMAKE_C_FLAGS   "${CMAKE_C_FLAGS}   -w" CACHE STRING "" FORCE)
endif()

# Eigen is only downloaded if it is enabled and no system-installed Eigen should be used.
if( T8CODE_ENABLE_EIGEN AND NOT T8CODE_USE_SYSTEM_EIGEN )
    set( T8CODE_FETCH_EIGEN ON )
else()
    set( T8CODE_FETCH_EIGEN OFF )
endif()

# Gmsh is only downloaded if it is enabled and no system-installed Gmsh should be used.
if( T8CODE_ENABLE_GMSH AND NOT T8CODE_USE_SYSTEM_GMSH )
    set( T8CODE_FETCH_GMSH ON )
    # Configure a minimal Gmsh: DEFAULT=OFF disables all optional modules, then only the mesh module
    # (Delaunay triangulation via gmsh::algorithm) and HXT (constrained 3D Delaunay) are enabled.
    # Gmsh is built as a shared library, the gmsh executable links against it instead of recompiling all sources.
    set( DEFAULT OFF CACHE INTERNAL "Build a minimal Gmsh" FORCE )
    set( ENABLE_MESH ON CACHE BOOL "Enable the Gmsh mesh module" FORCE )
    set( ENABLE_HXT ON CACHE BOOL "Enable Gmsh's HXT library for constrained 3D Delaunay" FORCE )
    set( ENABLE_BUILD_DYNAMIC ON CACHE BOOL "Build the Gmsh shared library" FORCE )
else()
    set( T8CODE_FETCH_GMSH OFF )
endif()

# Capture the list of variables before adding the thirdparty libraries to mark the added ones as advanced.
get_cmake_property(_vars_before_thirdparty VARIABLES )

# Populate the thirdparty libraries
include (cmake/thirdparty.cmake)

# Capture the list of variables after adding thirdparty libraries
get_cmake_property(_vars_after_thirdparty VARIABLES)

# Find variables that exist after but not before
set(_new_thirdparty_vars)
foreach(_var IN LISTS _vars_after_thirdparty)
    list(FIND _vars_before_thirdparty "${_var}" _index)
    if(_index EQUAL -1)
        list(APPEND _new_thirdparty_vars ${_var})
    endif()
endforeach()

# Mark the new variables as advanced
if(_new_thirdparty_vars)
    mark_as_advanced(FORCE ${_new_thirdparty_vars})
endif()

# Reactivate previous CMAKE_REQUIRED_FLAGS and CMAKE_C/CXX_FLAGS
set( CMAKE_REQUIRED_FLAGS "${T8CODE_OLD_CMAKE_REQUIRED_FLAGS}" )
unset( T8CODE_OLD_CMAKE_REQUIRED_FLAGS )
set(CMAKE_CXX_FLAGS "${ORIGINAL_CXX_FLAGS}" CACHE STRING "" FORCE)
set(CMAKE_C_FLAGS   "${ORIGINAL_C_FLAGS}"   CACHE STRING "" FORCE)
unset (ORIGINAL_CXX_FLAGS)
unset (ORIGINAL_C_FLAGS)

############################################ End of ThirdParty ############################################


if( T8CODE_ENABLE_VTK )
    find_package( VTK REQUIRED COMPONENTS
        IOXML CommonExecutionModel CommonDataModel
        IOGeometry IOXMLParser IOParallelXML IOPLY
        ParallelMPI FiltersCore vtksys CommonCore zlib IOLegacy)
    if(VTK_FOUND)
        message("Found VTK")
    endif (VTK_FOUND)
endif( T8CODE_ENABLE_VTK )

if( T8CODE_ENABLE_OCC )
    # We have to exclude the CMake package registry, because OpenCASCADE decided to register the build folder
    # in the registry and not the install directory. Therefore, t8code would try to look up the OCCT folder in the registry,
    # would find the build folder and would try to link against it. Linking against a build folder does not work and therefore
    # automatic searching for OCCT would fail. This happens only for self-built OCCT, since CMake then sets the registry.
    # Other installations like apt are unaffected, since they do not rely on CMake.
    find_package( OpenCASCADE CONFIG NO_CMAKE_PACKAGE_REGISTRY
        COMPONENTS FoundationClasses ModelingData ModelingAlgorithms )
    if( NOT OpenCASCADE_FOUND )
        message( FATAL_ERROR "OpenCASCADE not found. If it is installed in a custom location, "
            "pass its installation prefix with -DOpenCASCADE_ROOT=<prefix> or -DCMAKE_PREFIX_PATH=<prefix>. "
            "On Debian and Ubuntu, OpenCASCADE's CMake configuration is part of the package occt-misc, "
            "which has to be installed in addition to the libocct-*-dev packages. "
            "To build t8code without OpenCASCADE, set -DT8CODE_ENABLE_OCC=OFF." )
    endif()
    # Checked here and not via find_package, since OpenCASCADE's version file only accepts exact version matches.
    # 7.2 is the first version we support.
    if( OpenCASCADE_VERSION VERSION_LESS 7.2 )
        message( FATAL_ERROR "t8code requires OpenCASCADE 7.2 or newer, but found ${OpenCASCADE_VERSION} in ${OpenCASCADE_DIR}." )
    endif()
    message("Found OpenCASCADE ${OpenCASCADE_VERSION}: ${OpenCASCADE_DIR}")
endif( T8CODE_ENABLE_OCC )

if ( T8CODE_USE_SYSTEM_SC )
    find_package( SC REQUIRED )
elseif( T8CODE_ENABLE_MPI )
    ########################## Fix for OpenMPI ############################################
    # OpenMPI sometimes has a mismatch between their C and CXX interface which produces a warning in SC.
    # The warning makes t8codes build fail when Werror is activated. This fix checks if t8code
    # is linked against OpenMPI and then suppresses that Werror treats this warning as error.
    # The warning is still displayed while compiling.
    # We compile a test program mich checks if a OpenMPI specific macro is defined and then apply the fix.
    # The checks link MPI::MPI_C, so that they find mpi.h also without an MPI compiler wrapper.
    # They skip the MPI C++ bindings, which MPI::MPI_C does not provide.

    include(CheckIncludeFile)
    include(CMakePushCheckState)
    cmake_push_check_state()
    set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_C)
    set(CMAKE_REQUIRED_DEFINITIONS -DOMPI_SKIP_MPICXX=1 -DMPICH_SKIP_MPICXX=1)

    # Check if mpi.h is available
    check_include_file("mpi.h" MPI_HEADER_FOUND)

    if(MPI_HEADER_FOUND)
        # Create a temporary C++ source file to check for OpenMPI-specific macros
        include(CheckCXXSourceCompiles)
        check_cxx_source_compiles("
        #include <mpi.h>
        #ifndef OPEN_MPI
        #error 'Not OpenMPI'
        #endif
        int main() { return 0; }" HAS_OPENMPI)

        if(HAS_OPENMPI)
            message(STATUS "OpenMPI detected via mpi.h")
            # Suppress warning
            target_compile_options(SC::SC INTERFACE -Wno-error=cast-function-type)
        endif()
    else()
        message(WARNING "mpi.h not found!")
    endif()
    cmake_pop_check_state()
    ########################## End of fix for OpenMPI ############################################
endif()


if ( T8CODE_USE_SYSTEM_P4EST )
    find_package( P4EST REQUIRED )
endif()

if ( T8CODE_USE_SYSTEM_EIGEN )
    find_package( Eigen3 REQUIRED NO_MODULE )
endif()

if ( T8CODE_USE_SYSTEM_GMSH )
    find_package( gmsh REQUIRED CONFIG )
elseif( T8CODE_ENABLE_GMSH )
    # The fetched Gmsh names its shared library target 'shared'. Provide the same target name as an installed Gmsh.
    add_library( gmsh::shared ALIAS shared )
endif()

add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/src )

if( T8CODE_BUILD_MESH_HANDLE )
  add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/mesh_handle )
endif()

if ( T8CODE_BUILD_TESTS )
    add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/test )
endif()

if ( T8CODE_BUILD_TUTORIALS )
    add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/tutorials )
endif()

if ( T8CODE_BUILD_EXAMPLES )
    add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/example )
endif()

if ( T8CODE_BUILD_BENCHMARKS )
    add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/benchmarks )
endif()

if ( T8CODE_BUILD_DOCUMENTATION )
    add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/doc )
endif()

if( T8CODE_BUILD_FORTRAN_INTERFACE )
    add_subdirectory( ${CMAKE_CURRENT_LIST_DIR}/api/t8_fortran_interface )

    if( NOT T8CODE_ENABLE_MPI )
        message( FATAL_ERROR "Fortran API only available when MPI is enabled." )
    endif()
endif()

include (cmake/CPackConfig.cmake)
