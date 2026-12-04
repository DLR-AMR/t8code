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

#include <cmath>
#include <vector>
#include <t8_cmesh/t8_cmesh.hxx>
#include <t8_cmesh/t8_cmesh_helpers.h>
#include <t8_cmesh/t8_cmesh_healpix/t8_geometry_healpix.hxx>

/**
 * @brief Helper struct for joining healpix elements for t8_cmesh_set_join.
 */
struct t8_healpix_join
{
  /** ID of tree 1 */
  t8_gloidx_t tree1;

  /** Index of face 1 */
  int face1;

  /** ID of tree 2 */
  t8_gloidx_t tree2;

  /** Index of face 2 */
  int face2;

  /** Orientation for face 1 and face 2 */
  int orient;
};

struct t8_healpix_join healpix_joins[24]
  = { { 1, 3, 0, 1, 0 },   { 2, 3, 1, 1, 0 },  { 3, 1, 0, 3, 0 },  { 3, 3, 2, 1, 0 },

      { 4, 1, 0, 0, 0 },   { 4, 3, 3, 2, 0 },  { 5, 1, 1, 0, 0 },  { 5, 3, 0, 2, 0 },

      { 6, 1, 2, 0, 0 },   { 6, 3, 1, 2, 0 },  { 7, 1, 3, 0, 0 },  { 7, 3, 2, 2, 0 },

      { 8, 1, 5, 0, 0 },   { 8, 3, 4, 2, 0 },  { 9, 0, 8, 2, 0 },  { 9, 1, 6, 0, 0 },

      { 9, 3, 5, 2, 0 },   { 10, 0, 9, 2, 0 }, { 10, 1, 7, 0, 0 }, { 10, 3, 6, 2, 0 },

      { 11, 0, 10, 2, 0 }, { 11, 1, 4, 0, 0 }, { 11, 2, 8, 0, 0 }, { 11, 3, 7, 2, 0 }

    };

/**
 * The main logic for the HEALPix topology.
 * Refer to: https://healpix.sourceforge.io/credits.php
 *
 * Registers the HEALPix geometry and sets up a 12-tree base coarse mesh consisting
 * of quadrilateral faces. It explicitly establishes $O(1)$ manual
 * face connectivity between neighboring trees according to the HEALPix adjacency table
 * before committing the mesh.
 *
 * @param[in] comm The MPI communicator used to manage parallel partitioning/commit.
 * @param[in] eclass The eclass that should be assigned
 * @param[in] sphere_outer_radius The outer radius of the sphere.
 * @param[in] sphere_inner_radius The inner radius of the sphere
 * @return t8_cmesh_t A committed coarse mesh object containing the HEALPix base structure as a surface.
 */
t8_cmesh_t
t8_healpix_init (sc_MPI_Comm comm, t8_eclass eclass, double sphere_outer_radius, double sphere_inner_radius)
{

  t8_cmesh_t cmesh;
  t8_cmesh_init (&cmesh);

  const int ntrees = 12;

  /* Register geometry and retain the pointer */
  t8_cmesh_register_geometry<t8_geometry_healpix> (cmesh, sphere_outer_radius, sphere_inner_radius);
  // If the mesh has no depth, set the class to quads to remove unnecessary elements
  for (int itree = 0; itree < ntrees; itree++) {
    t8_cmesh_set_tree_class (cmesh, itree, eclass);
  }

  /* Explicit O(1) manual face joining */
  for (size_t i = 0; i < 24; ++i) {
    t8_cmesh_set_join (cmesh, healpix_joins[i].tree1, healpix_joins[i].tree2, healpix_joins[i].face1,
                       healpix_joins[i].face2, healpix_joins[i].orient);
  }

  t8_cmesh_commit (cmesh, comm);
  return cmesh;
}

/**
 * Creates and initializes a new coarse mesh (cmesh) with HEALPix topology.
 *
 * Registers the HEALPix geometry and sets up a 12-tree base coarse mesh consisting
 * of quadrilateral faces (`T8_ECLASS_QUAD`). It explicitly establishes $O(1)$ manual
 * face connectivity between neighboring trees according to the HEALPix adjacency table
 * before committing the mesh.
 *
 * @param[in] comm The MPI communicator used to manage parallel partitioning/commit.
 * @param[in] surface_outer_radius The outer radius of the sphere.
 * @param[in] surface_inner_radius The inner radius of the sphere
 * @return t8_cmesh_t A committed coarse mesh object containing the HEALPix base structure as a surface.
 */
t8_cmesh_t
t8_cmesh_new_healpix_surface (sc_MPI_Comm comm, double surface_outer_radius, double surface_inner_radius)
{
  t8_cmesh_t cmesh = t8_healpix_init (comm, T8_ECLASS_QUAD, surface_outer_radius, surface_inner_radius);
  return cmesh;
}

/**
 * Creates and initializes a new coarse mesh (cmesh) with HEALPix topology.
 *
 * Registers the HEALPix geometry and sets up a 12-tree base coarse mesh consisting
 * of quadrilateral faces (`T8_ECLASS_HEX`). It explicitly establishes $O(1)$ manual
 * face connectivity between neighboring trees according to the HEALPix adjacency table
 * before committing the mesh.
 *
 * @param[in] comm The MPI communicator used to manage parallel partitioning/commit.
 * @param[in] sphere_radius The radius of the sphere.
 * @return t8_cmesh_t A committed coarse mesh object containing the HEALPix base structure as a sphere.
 */
t8_cmesh_t
t8_cmesh_new_healpix_shell (sc_MPI_Comm comm, double shell_radius)
{
  t8_cmesh_t cmesh = t8_healpix_init (comm, T8_ECLASS_HEX, shell_radius, shell_radius);
  return cmesh;
}
