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

/** \file t8_linkage.c
 * Implements functions declared in \ref t8_linkage.h.
 */

#include <t8_misc/t8_linkage.h>

int
t8_is_mpi_enabled (void)
{
#if T8_ENABLE_MPI
  return 1;
#else
  return 0;
#endif
}

int
t8_is_vtk_enabled (void)
{
#if T8_ENABLE_VTK
  return 1;
#else
  return 0;
#endif
}

const char *
t8_get_vtk_version_used (void)
{
#if T8_ENABLE_VTK
  return T8_VTK_VERSION_USED;
#else
  return NULL;
#endif
}

int
t8_is_occ_enabled (void)
{
#if T8_ENABLE_OCC
  return 1;
#else
  return 0;
#endif
}

const char *
t8_get_occ_version_used (void)
{
#if T8_ENABLE_OCC
  return T8_OCC_VERSION_USED;
#else
  return NULL;
#endif
}

int
t8_is_eigen_enabled (void)
{
#if T8_ENABLE_EIGEN
  return 1;
#else
  return 0;
#endif
}
