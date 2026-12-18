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

/* Check that the runtime queries in t8_linkage.h match the
 * T8_ENABLE_* macros t8code was compiled with. */

#include <gtest/gtest.h>
#include <t8_misc/t8_linkage.h>

TEST (t8_gtest_linkage, mpi)
{
#if T8_ENABLE_MPI
  EXPECT_TRUE (t8_is_mpi_enabled ());
#else
  EXPECT_FALSE (t8_is_mpi_enabled ());
#endif
}

TEST (t8_gtest_linkage, vtk)
{
#if T8_ENABLE_VTK
  EXPECT_TRUE (t8_is_vtk_enabled ());
#else
  EXPECT_FALSE (t8_is_vtk_enabled ());
#endif
}

TEST (t8_gtest_linkage, occ)
{
#if T8_ENABLE_OCC
  EXPECT_TRUE (t8_is_occ_enabled ());
#else
  EXPECT_FALSE (t8_is_occ_enabled ());
#endif
}

TEST (t8_gtest_linkage, vtk_version)
{
#if T8_ENABLE_VTK
  EXPECT_STREQ (t8_get_vtk_version_used (), T8_VTK_VERSION_USED);
#else
  EXPECT_EQ (t8_get_vtk_version_used (), nullptr);
#endif
}

TEST (t8_gtest_linkage, occ_version)
{
#if T8_ENABLE_OCC
  EXPECT_STREQ (t8_get_occ_version_used (), T8_OCC_VERSION_USED);
#else
  EXPECT_EQ (t8_get_occ_version_used (), nullptr);
#endif
}

TEST (t8_gtest_linkage, eigen)
{
#if T8_ENABLE_EIGEN
  EXPECT_TRUE (t8_is_eigen_enabled ());
#else
  EXPECT_FALSE (t8_is_eigen_enabled ());
#endif
}
