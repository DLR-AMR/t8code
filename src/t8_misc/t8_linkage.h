/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element classes in parallel.

  Copyright (C) 2026 the developers

  t8code is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2 of the License, or
  (at your option) any later version.

  t8code is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with t8code; if not, write to the Free Software Foundation, Inc.,
  51 Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/** \file t8_linkage.h
 * Query at runtime which optional libraries t8code was built with.
 * These functions report the configuration of the linked t8code library.
 * Projects that link t8code via CMake can use the T8_ENABLE_* macros instead,
 * these functions are meant for bindings to other languages, such as T8code.jl.
 * Therefore, we also do not need a hxx version of this file.
 * The functions are runtime on purpose, so that they are part of the .so. A t8_config.h
 * could be out of date with the .so.
 */

#pragma once

#include <t8.h>

T8_EXTERN_C_BEGIN ();

/** Query whether t8code was built with MPI.
 * \return True if t8code was configured with -DT8CODE_ENABLE_MPI=ON, false otherwise.
 */
int
t8_is_mpi_enabled (void);

/** Query whether t8code was built with VTK.
 * \return True if t8code was configured with -DT8CODE_ENABLE_VTK=ON, false otherwise.
 */
int
t8_is_vtk_enabled (void);

/** Query the VTK version t8code was built with.
 * \return The VTK version as "MAJOR.MINOR" if t8code was configured with -DT8CODE_ENABLE_VTK=ON, NULL otherwise.
 */
const char *
t8_get_vtk_version_used (void);

/** Query whether t8code was built with OpenCASCADE.
 * \return True if t8code was configured with -DT8CODE_ENABLE_OCC=ON, false otherwise.
 */
int
t8_is_occ_enabled (void);

/** Query the OpenCASCADE version t8code was built with.
 * \return The OpenCASCADE version as "MAJOR.MINOR" if t8code was configured with -DT8CODE_ENABLE_OCC=ON, NULL otherwise.
 */
const char *
t8_get_occ_version_used (void);

/** Query whether t8code was built with Eigen.
 * \return True if t8code was configured with -DT8CODE_ENABLE_EIGEN=ON, false otherwise.
 */
int
t8_is_eigen_enabled (void);

T8_EXTERN_C_END ();
