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

/** \file t8_forest_aspect_ratio.cxx
 *  Implementation of the aspect ratio functions declared in \ref t8_forest_aspect_ratio.hxx.
 */

#include <t8.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_eclass/t8_eclass.h>
#include "t8_forest_aspect_ratio.hxx"
#include <t8_schemes/t8_scheme.hxx>
#include <t8_forest/t8_forest_geometrical.h> /* For the element coordinates, centroid and face areas. */
#include <t8_vector/t8_vec.hxx>
#include <algorithm>
#include <array>
#include <numbers>
#include <cmath>
#include <limits>

static constexpr std::array<double, T8_ECLASS_COUNT> t8_forest_aspect_ratio_ideal_values = {
  0.0,                                               /* T8_ECLASS_ZERO / VERTEX (invalid) */
  0.0,                                               /* T8_ECLASS_LINE (invalid) */
  2.0,                                               /* T8_ECLASS_QUAD */
  2.0 * std::numbers::sqrt3,                         /* T8_ECLASS_TRIANGLE */
  2.0,                                               /* T8_ECLASS_HEX */
  2.0 * (std::numbers::sqrt2 * std::numbers::sqrt3), /* T8_ECLASS_TET */
  2.0 / 3.0 + 4.0 * std::numbers::inv_sqrt3,         /* T8_ECLASS_PRISM */
  std::numbers::sqrt2 * (1.0 + std::numbers::sqrt3), /* T8_ECLASS_PYRAMID */
};

/** Compute L_max * |boundary(E)| / (d * |E|) for the ideal element E of a given shape,
 *  with L_max the longest edge of the ideal element, |boundary(E)| the measure of the element boundary,
 *  d the spatial dimension, and |E| the measure of the element volume.
 *  We divide by this value so that the ideal element has an aspect ratio of 1.
 *  \param [in] shape The shape of the element. Must be 2D or 3D.
 *  \return           The value for the ideal element of \a shape.
 */
static double
t8_forest_aspect_ratio_ideal_value (const t8_element_shape_t shape)
{
  if (shape < T8_ECLASS_QUAD || shape >= T8_ECLASS_COUNT) {
    SC_ABORT_NOT_REACHED ();
  }
  return t8_forest_aspect_ratio_ideal_values[shape];
}

/** Compute the area of a triangle given by its three corner coordinates.
 *  We use it to compute the volume of a 3D element, see \ref t8_forest_element_aspect_ratio.
 *  t8_forest.cxx has a similar function but it is static, and it works on a different data layout.
 *  \param [in] a, b, c The corners of the triangle.
 *  \return             The area of the triangle.
 */
static double
t8_forest_aspect_ratio_triangle_area (const t8_3D_vec &a, const t8_3D_vec &b, const t8_3D_vec &c)
{
  t8_3D_vec ab, ac, cross;
  t8_diff (b, a, ab);
  t8_diff (c, a, ac);
  t8_cross_3D (ab, ac, cross);
  return 0.5 * t8_norm (cross);
}

/** Compute the volume of a tetrahedron given by its 4 corner coordinates.
 *  We use it to compute the volume of a 3D element, see \ref t8_forest_element_aspect_ratio.
 *  t8_forest.cxx has a similar function, but it is static, and it works on a different data layout.
 *  \param [in] a, b, c, d The corners of the tetrahedron.
 *  \return                 The volume of the tetrahedron.
 */
static double
t8_forest_aspect_ratio_tet_volume (const t8_3D_vec &a, const t8_3D_vec &b, const t8_3D_vec &c, const t8_3D_vec &d)
{
  t8_3D_vec ab, ac, ad, cross;
  t8_diff (b, a, ab);
  t8_diff (c, a, ac);
  t8_diff (d, a, ad);
  t8_cross_3D (ab, ac, cross);
  return std::fabs (t8_dot (cross, ad)) / 6.0;
}

/* We use these functions of t8_forest_geometrical.h:
 * - t8_forest_element_coordinate for the corners of the element,
 * - t8_forest_element_linear_centroid for the center of the element (the mean of its corners),
 * - t8_forest_element_face_area for the perimeter (2D) or surface area (3D) of the element.
 * We do not use these functions of t8_forest_geometrical.h:
 * - t8_forest_element_volume for the area (2D) or volume (3D) of the element: For
 *   quads and hexes, it computes the area or volume of the parallelogram or parallelepiped, but the aspect ratio
 *   has to measure exactly the elements that are not. For example, the trapezoid with the corners (0,0), (1,0), (0,1), (0.5,1)
 *   has the area 0.75, but t8_forest_element_volume return 1 or 0.5, depending on which corner is corner 0. The aspect ratio would then be
 *   1.01 or 2.02 instead of 1.35. Therefore, we compute the area or volume manually below. This is exact for all convex elements with flat faces.
 * - t8_forest_element_diam for the length of the longest edge: It approximates the diameter as twice the average distance of the corners
 *   to the centroid, which is not the longest edge. The quotient of both also depends on the shape (sqrt(2) for a square, 1.005 for a 10 x 1 rectangle),
 *   so the aspect ratio would no longer match the aspect ratio of the definition explained above.
 */
double
t8_forest_element_aspect_ratio (t8_forest_t forest, t8_locidx_t ltreeid, const t8_element_t *element)
{
  T8_ASSERT (t8_forest_is_committed (forest));
  const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, ltreeid);
  const t8_scheme *scheme = t8_forest_get_scheme (forest);
  T8_ASSERT (scheme->element_is_valid (tree_class, element));

  /* The shape of an element can differ from the class of its tree (a pyramid tree also contains tets), so we ask the scheme. */
  const t8_element_shape_t shape = scheme->element_get_shape (tree_class, element);
  const int dim = t8_eclass_to_dimension[shape];
  if (dim < 2) {
    /* Vertices and lines cannot be distorted. */
    return 1.0;
  }

  /* Compute the corner coordinates and the center (mean of the corners) of the element. */
  const int num_corners = scheme->element_get_num_corners (tree_class, element);
  T8_ASSERT (0 < num_corners && num_corners <= T8_ECLASS_MAX_CORNERS);
  std::array<t8_3D_vec, T8_ECLASS_MAX_CORNERS> corners;
  for (int icorner = 0; icorner < num_corners; ++icorner) {
    t8_forest_element_coordinate (forest, ltreeid, element, icorner, corners[icorner].data ());
  }
  t8_3D_vec center;
  t8_forest_element_linear_centroid (forest, ltreeid, element, center.data ());
  /* We loop over the faces of the element (the edges in 2D) to compute
   *  - the length of the longest edge. Every edge of the element lies on a face.
   *    In 3D each edge lies on two faces and is visited twice, which does not change the maximum.
   *  - the measure of the boundary (perimeter in 2D, surface area in 3D) with t8_forest_element_face_area.
   *  - the measure of the element (area in 2D, volume in 3D). We decompose the element into
   *    one triangle (2D) or tetrahedron (3D) per face (quad faces: two tetrahedra) with the center as apex.
   *    This is exact for convex elements with flat faces.
   *    We ask the scheme for the corners of each face, since the face numbering can depend on the element type. */
  double longest_edge = 0.0;
  double boundary = 0.0;
  double measure = 0.0;
  const int num_faces = scheme->element_get_num_faces (tree_class, element);
  for (int iface = 0; iface < num_faces; ++iface) {
    boundary += t8_forest_element_face_area (forest, ltreeid, element, iface);

    const t8_element_shape_t face_shape = scheme->element_get_face_shape (tree_class, element, iface);
    const int num_face_corners = t8_eclass_num_vertices[face_shape];
    T8_ASSERT (num_face_corners <= T8_ECLASS_MAX_CORNERS_2D);
    std::array<int, T8_ECLASS_MAX_CORNERS_2D> face_corners;
    for (int iface_corner = 0; iface_corner < num_face_corners; ++iface_corner) {
      face_corners[iface_corner] = scheme->element_get_face_corner (tree_class, element, iface, iface_corner);
      T8_ASSERT (0 <= face_corners[iface_corner] && face_corners[iface_corner] < num_corners);
    }

    switch (face_shape) {
    case T8_ECLASS_LINE: {
      /* The faces of a 2D element are its edges. */
      const t8_3D_vec &a = corners[face_corners[0]];
      const t8_3D_vec &b = corners[face_corners[1]];
      longest_edge = std::max (longest_edge, t8_dist (a, b));
      measure += t8_forest_aspect_ratio_triangle_area (center, a, b);
      break;
    }
    case T8_ECLASS_TRIANGLE: {
      const t8_3D_vec &a = corners[face_corners[0]];
      const t8_3D_vec &b = corners[face_corners[1]];
      const t8_3D_vec &c = corners[face_corners[2]];
      longest_edge = std::max ({ longest_edge, t8_dist (a, b), t8_dist (b, c), t8_dist (c, a) });
      measure += t8_forest_aspect_ratio_tet_volume (center, a, b, c);
      break;
    }
    case T8_ECLASS_QUAD: {
      const t8_3D_vec &a = corners[face_corners[0]];
      const t8_3D_vec &b = corners[face_corners[1]];
      const t8_3D_vec &c = corners[face_corners[2]];
      const t8_3D_vec &d = corners[face_corners[3]];
      longest_edge = std::max ({ longest_edge, t8_dist (a, b), t8_dist (b, d), t8_dist (d, c), t8_dist (c, a) });
      /* The face corners are in z-order (c and d are opposite of a and b). We split the face into two triangles along diag AD and diag BC
         and use the average volume of both splits. For a flat face, both splits give the same volume. For a warped face, the average does not depend on the corner numbering. */
      const double volume_split_ad
        = t8_forest_aspect_ratio_tet_volume (center, a, b, d) + t8_forest_aspect_ratio_tet_volume (center, a, d, c);
      const double volume_split_bc
        = t8_forest_aspect_ratio_tet_volume (center, a, b, c) + t8_forest_aspect_ratio_tet_volume (center, b, d, c);
      measure += 0.5 * (volume_split_ad + volume_split_bc);
      break;
    }
    default:
      SC_ABORT_NOT_REACHED ();
    }
  }

  if (!(measure > 0.0)) {
    /* The element is degenerate (zero area or volume). */
    return std::numeric_limits<double>::infinity ();
  }
  return longest_edge * boundary / (dim * measure * t8_forest_aspect_ratio_ideal_value (shape));
}

/** Compute the normalized quality of an aspect ratio for \ref t8_forest_aspect_ratio_measure.
 *  \param [in] aspect_ratio  An aspect ratio.
 *  \return                   The normalized quality 1/AR: 1 for an ideal element, 0 for a degenerate element.
 */
static double
t8_forest_aspect_ratio_normalized_quality (const double aspect_ratio)
{
  return 1.0 / aspect_ratio;
}

const t8_forest_quality_measure t8_forest_aspect_ratio_measure
  = { "aspect_ratio", t8_forest_element_aspect_ratio, t8_forest_aspect_ratio_normalized_quality };
