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

/** \file t8_forest_aspect_ratio.hxx
 * Measure the aspect ratio of the elements of a forest.
 *
 * The aspect ratio (AR) measures how much an element differs from the ideal (regular) element shape.
 *
 *  AR = L_max * |boundary(E)| / (d * |E|) / c_shape,
 *
 * where L_max is the longest edge of the element E, |boundary(E)| the perimeter (2D) or the surface area (3D),
 * |E| its area (2D) or volume (3D), and d the dimension.
 * The constant c_shape is chosen so that the ideal element has AR = 1.
 * d * |E| / |boundary(E)| is the inradius of triangles, squares, tetrahedra and cubes, so AR is the longest edge
 * divided by the inradius, normalized to 1.
 *
 * Ideal elements (AR = 1):
 *  - triangle: equilateral triangle,
 *  - quad:     square,
 *  - tet:      regular tetrahedron,
 *  - hex:      cube,
 *  - prism:    right prism over an equilateral triangle whose edges all have the same length,
 *  - pyramid:  square pyramid whose edges all have the same length.
 *
 * The more distorted (stretched, sheared or flattened) an element is, the larger its AR.
 * A degenerate element (zero area/volume) has AR = infinity.
 * AR >= 1 holds for triangles, quads, tets, hexes and prisms. Pyramids are an exception: a pyramid that is taller
 * than the ideal one can have AR < 1.
 * For straight-sided triangles, flat quads and tetrahedra this is the same definition as the "aspect ratio" of the
 * Verdict library, which ParaView's "Mesh Quality" filter uses. Values can therefore be cross-checked there.
 *
 * The aspect ratio is computed from the corner coordinates of the element.
 * Curved geometries are therefore treated as if the element had straight edges between the corner points.
 * For faces that are not flat (warped quad faces), the surface area is approximated by two triangles, as in
 * \ref t8_forest_element_face_area, and the volume by the average of the two possible splits into two triangles.
 *
 * To evaluate the aspect ratio on all elements of a forest, use \ref t8_forest_aspect_ratio_measure with the
 * functions in \ref t8_forest_mesh_quality.hxx. They compute the aspect ratios as per element data, statistics
 * with a gmsh-style histogram of the normalized quality 1/AR, print them, and write them to vtu files for ParaView:
 * \code
 * const std::vector<double> aspect_ratios = t8_forest_compute_element_quality (forest, t8_forest_aspect_ratio_measure);
 * const t8_forest_quality_stats stats
 *   = t8_forest_compute_quality_stats (forest, t8_forest_aspect_ratio_measure, aspect_ratios);
 * t8_forest_print_quality_stats (t8_forest_aspect_ratio_measure, stats);
 * t8_forest_write_vtk_quality (forest, "my_forest", t8_forest_aspect_ratio_measure, aspect_ratios);
 * \endcode
 */

#pragma once

#include <t8.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_mesh_quality/t8_forest_mesh_quality.hxx>

/** Compute the aspect ratio of a single element.
 *  See the file description for a definition. Vertices and lines cannot be distorted, so their aspect ratio is 1.
 *  \param [in] forest  The forest. Must be committed.
 *  \param [in] ltreeid The forest local id of the tree in which the element is.
 *  \param [in] element The element.
 *  \return             The aspect ratio of \a element. It is 1 for an ideal element and >= 1 for all shapes except
 *                      pyramids (see the file description). Larger values mean a more distorted element.
 *                      It is infinity for a degenerate element.
 */
double
t8_forest_element_aspect_ratio (t8_forest_t forest, t8_locidx_t ltreeid, const t8_element_t *element);

/** The aspect ratio as a quality measure for the functions in \ref t8_forest_mesh_quality.hxx.
 *  Its name is "aspect_ratio", its element function is \ref t8_forest_element_aspect_ratio, and its normalized
 *  quality is 1/AR: 1 for an ideal element, 0 for a degenerate element (slightly above 1 for some pyramids).
 */
extern const t8_forest_quality_measure t8_forest_aspect_ratio_measure;
