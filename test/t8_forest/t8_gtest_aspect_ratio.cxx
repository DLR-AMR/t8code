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

/**
 * \file t8_gtest_aspect_ratio.cxx
 * Tests for the aspect ratio in \ref t8_forest_aspect_ratio.hxx, evaluated with the functions in \ref t8_forest_mesh_quality.hxx.
 *
 * Every test builds a forest whose elements have an aspect ratio (AR) that we know analytically,
 * and compares the computed aspect ratios and statistics with it.
 * The expected values are derived by hand from the definition
 *  AR = L_max * |boundary(E)| / (d * |E|) / c_shape
 * (see \ref t8_forest_aspect_ratio.hxx), not by calling the tested functions.
 *
 * The tests are:
 *  - ideal_elements:       One tree that is the ideal element of its class. Its aspect ratio must be 1.
 *  - reference_elements:   One tree that is the reference element of its class, uniformly refined.
 *                            Uniform refinement of a reference element only creates scaled copies of it, so all elements of one shape have the same AR.
 *  - distorted_quads:      Rectangles and a parallelogram with known aspect ratios, a rotated square in 3D,
 *                            and the statistics and output function of a forest with different aspect ratios.
 *  - stretched_hex:        A 4 x 2 x 1 box.
 * This is a serial test.
 */

#include <gtest/gtest.h>
#include <t8.h>
#include <t8_forest/t8_forest_mesh_quality/t8_forest_aspect_ratio.hxx>
#include <t8_forest/t8_forest_mesh_quality/t8_forest_mesh_quality.hxx>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh.hxx>
#include <t8_forest/t8_forest_general.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_geometry/t8_geometry_with_vertices.h>
#include <t8_geometry/t8_geometry_implementations/t8_geometry_linear.hxx>
#include <t8_element/t8_element.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_gtest_macros.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <tuple>
#include <vector>

/** Build a uniformly refined forest with the default scheme and linear geometry.
 *  \param [in] eclass          The class of all trees.
 *  \param [in] trees_vertices  For each tree, the coordinates of its vertices (3 doubles per vertex).
 *  \param [in] level           The uniform refinement level of the forest.
 *  \return                     The committed forest. Must be destroyed with \ref t8_forest_unref.
 */
static t8_forest_t
t8_test_forest_from_vertices (const t8_eclass_t eclass, const std::vector<std::vector<double>> &trees_vertices,
                              const int level)
{
  const int num_vertices = t8_eclass_num_vertices[eclass];
  t8_cmesh_t cmesh;
  t8_cmesh_init (&cmesh);
  t8_cmesh_register_geometry<t8_geometry_linear> (cmesh);
  for (size_t itree = 0; itree < trees_vertices.size (); ++itree) {
    T8_ASSERT (trees_vertices[itree].size () == static_cast<size_t> (num_vertices * 3));
    const t8_gloidx_t gtree_id = static_cast<t8_gloidx_t> (itree);
    t8_cmesh_set_tree_class (cmesh, gtree_id, eclass);
    t8_cmesh_set_tree_vertices (cmesh, gtree_id, trees_vertices[itree].data (), num_vertices);
  }
  t8_cmesh_commit (cmesh, sc_MPI_COMM_WORLD);
  return t8_forest_new_uniform (cmesh, t8_scheme_new_default (), level, 0, sc_MPI_COMM_WORLD);
}

/** Compute the histogram bin that an aspect ratio belongs to, as documented for
 *  \ref t8_forest_quality_stats::histogram, i.e. bin i holds the normalized quantity 1/AR in [i/N, (i+1)/N).
 *  \param [in] aspect_ratio An aspect ratio >= 1. Should not be close to a bin boundary.
 *  \return                  The bin of \a aspect_ratio.
 */
static int
t8_test_histogram_bin (const double aspect_ratio)
{
  const int bin = static_cast<int> (T8_FOREST_QUALITY_NUM_BINS / aspect_ratio);
  return std::min (bin, T8_FOREST_QUALITY_NUM_BINS - 1);
}

/** Check the aspect ratio of every element of a serial forest and the statistics of the forest.
 *  \param [in] forest    A committed forest whose elements are all on this process.
 *  \param [in] expected_ar Function (ltreeid, elements_shape) -> expected aspect ratio of an element.
 */
template <typename TExpectedAspectRatio>
static void
t8_test_check_forest (t8_forest_t forest, TExpectedAspectRatio expected_ar)
{
  const t8_scheme *scheme = t8_forest_get_scheme (forest);
  double expected_sum = 0.0;
  double expected_min = std::numeric_limits<double>::infinity ();
  double expected_max = -std::numeric_limits<double>::infinity ();
  std::array<t8_gloidx_t, T8_FOREST_QUALITY_NUM_BINS> expected_histogram {};

  /* Check every element and compute the expected statistics from the expected values. */
  const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees (forest);
  for (t8_locidx_t itree = 0; itree < num_local_trees; ++itree) {
    const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, itree);
    const t8_locidx_t num_elements_in_tree = t8_forest_get_tree_num_leaf_elements (forest, itree);
    for (t8_locidx_t ielem = 0; ielem < num_elements_in_tree; ++ielem) {
      const t8_element_t *element = t8_forest_get_leaf_element_in_tree (forest, itree, ielem);
      const t8_element_shape_t shape = scheme->element_get_shape (tree_class, element);
      const double expected = expected_ar (itree, shape);
      EXPECT_NEAR (t8_forest_element_aspect_ratio (forest, itree, element), expected, T8_PRECISION_SQRT_EPS)
        << "Tree " << itree << ", element " << ielem << ", shape " << t8_eclass_to_string[shape];
      expected_sum += expected;
      expected_min = std::min (expected_min, expected);
      expected_max = std::max (expected_max, expected);
      ++expected_histogram[t8_test_histogram_bin (expected)];
    }
  }

  /* Serial test: the local elements are all elements. */
  const t8_gloidx_t num_elements = t8_forest_get_global_num_leaf_elements (forest);
  ASSERT_EQ (num_elements, t8_forest_get_local_num_leaf_elements (forest));
  ASSERT_GT (num_elements, 0);
  const double expected_average = expected_sum / num_elements;

  const std::vector<double> element_aspect_ratios
    = t8_forest_compute_element_quality (forest, t8_forest_aspect_ratio_measure);
  const t8_forest_quality_stats stats
    = t8_forest_compute_quality_stats (forest, t8_forest_aspect_ratio_measure, element_aspect_ratios);
  EXPECT_EQ (stats.num_elements, num_elements);
  EXPECT_NEAR (stats.average, expected_average, T8_PRECISION_SQRT_EPS);
  EXPECT_NEAR (stats.min, expected_min, T8_PRECISION_SQRT_EPS);
  EXPECT_NEAR (stats.max, expected_max, T8_PRECISION_SQRT_EPS);
  for (int ibin = 0; ibin < T8_FOREST_QUALITY_NUM_BINS; ++ibin) {
    EXPECT_EQ (stats.histogram[ibin], expected_histogram[ibin]) << "Histogram bin " << ibin;
  }
}

/** The vertices of the ideal element of a class, with the same orientation as the reference element.
 *  \param [in] eclass An element class.
 *  \return            The coordinates of the vertices (3 doubles per vertex).
 */
static std::vector<double>
t8_test_ideal_vertices (const t8_eclass_t eclass)
{
  const double sqrt3 = std::sqrt (3.0);
  switch (eclass) {
  case T8_ECLASS_VERTEX:
    return { 0.0, 0.0, 0.0 };
  case T8_ECLASS_LINE:
    return { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0 };
  case T8_ECLASS_QUAD:
    return { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0 };
  case T8_ECLASS_TRIANGLE:
    return { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, sqrt3 / 2.0, 0.0 };
  case T8_ECLASS_HEX:
    return { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0,
             0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0 };
  case T8_ECLASS_TET:
    return { 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 };
  case T8_ECLASS_PRISM:
    return { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, sqrt3 / 2.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, sqrt3 / 2.0, 1.0 };
  case T8_ECLASS_PYRAMID:
    return { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.5, 0.5, 1.0 / std::sqrt (2.0) };
  default:
    SC_ABORT_NOT_REACHED ();
  }
  return {};
}

struct t8_gtest_aspect_ratio_ideal: public testing::TestWithParam<t8_eclass_t>
{
 protected:
  void
  SetUp () override
  {
    eclass = GetParam ();
    forest = t8_test_forest_from_vertices (eclass, { t8_test_ideal_vertices (eclass) }, 0);
  }
  void
  TearDown () override
  {
    t8_forest_unref (&forest);
  }
  t8_eclass_t eclass;
  t8_forest_t forest;
};

TEST_P (t8_gtest_aspect_ratio_ideal, ideal_elements)
{
  ASSERT_EQ (t8_forest_get_global_num_leaf_elements (forest), 1);
  t8_test_check_forest (forest, [] (t8_locidx_t, t8_element_shape_t) { return 1.0; });
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_mesh_quality, t8_gtest_aspect_ratio_ideal, AllEclasses, print_eclass);

/** The aspect ratio of every element of a give shape in a uniformly refined reference element.
 *  \param [in] shape An element shape.
 *  \return           The aspect ratio, computed by hand.
 */
static double
t8_test_reference_aspect_ratio (const t8_element_shape_t shape)
{
  const double sqrt2 = std::sqrt (2.0);
  const double sqrt3 = std::sqrt (3.0);
  const double sqrt6 = std::sqrt (6.0);
  switch (shape) {
  case T8_ECLASS_VERTEX:
  case T8_ECLASS_LINE:
    return 1.0;  // Vertices and lines cannot be distorted
  case T8_ECLASS_QUAD:
  case T8_ECLASS_HEX:
    return 1.0;  // Squares and cubes cannot be distorted
  case T8_ECLASS_TRIANGLE:
    return sqrt2 * (2 + sqrt2) / (2 * 0.5) / (2 * sqrt3);
  case T8_ECLASS_TET:
    return sqrt3 * (1 + sqrt2) / (3 * (1.0 / 6.0)) / (2 * sqrt6);
  case T8_ECLASS_PRISM:
    return sqrt2 * (3 + sqrt2) / (3 * 0.5) / (2.0 / 3.0 + 4.0 / sqrt3);
  case T8_ECLASS_PYRAMID:
    return sqrt3 * (2 + sqrt2) / (3 * (1.0 / 3.0)) / (sqrt2 * (1 + sqrt3));
  default:
    SC_ABORT_NOT_REACHED ();
  }
  return 0.0;
}

struct t8_gtest_aspect_ratio_reference: public testing::TestWithParam<std::tuple<t8_eclass_t, int>>
{
 protected:
  void
  SetUp () override
  {
    eclass = std::get<0> (GetParam ());
    level = std::get<1> (GetParam ());
    const int num_vertices = t8_eclass_num_vertices[eclass];
    const std::vector<double> vertices (&t8_element_corner_ref_coords[eclass][0][0],
                                        &t8_element_corner_ref_coords[eclass][0][0] + 3 * num_vertices);
    forest = t8_test_forest_from_vertices (eclass, { vertices }, level);
  }
  void
  TearDown () override
  {
    t8_forest_unref (&forest);
  }
  t8_eclass_t eclass;
  int level;
  t8_forest_t forest;
};

/** Lambda to print the eclass and the level of a test case. */
static auto print_eclass_and_level = [] (const testing::TestParamInfo<std::tuple<t8_eclass_t, int>> &info) {
  return std::string (t8_eclass_to_string[std::get<0> (info.param)]) + "_level_"
         + std::to_string (std::get<1> (info.param));
};

TEST_P (t8_gtest_aspect_ratio_reference, reference_elements)
{
  t8_test_check_forest (forest,
                        [] (t8_locidx_t, t8_element_shape_t shape) { return t8_test_reference_aspect_ratio (shape); });
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_mesh_quality, t8_gtest_aspect_ratio_reference,
                          testing::Combine (AllEclasses, testing::Range (0, 3)), print_eclass_and_level);

/** Vertices of a parallelogram in Z-order: origin, origin + a, origin + b, origin + a + b.
 * \param [in] origin, a, b  The origin and the two edge vectors.
 * \return                   The coordinates of the 4 vertices.
 */
static std::vector<double>
t8_test_parallelogram (const std::array<double, 3> &origin, const std::array<double, 3> &a,
                       const std::array<double, 3> &b)
{
  std::vector<double> vertices;
  for (const double factor_b : { 0.0, 1.0 }) {
    for (const double factor_a : { 0.0, 1.0 }) {
      for (int dim = 0; dim < 3; ++dim) {
        vertices.push_back (origin[dim] + factor_a * a[dim] + factor_b * b[dim]);
      }
    }
  }
  return vertices;
}

TEST (t8_gtest_mesh_quality, distorted_quads)
{
  const double sqrt2 = std::sqrt (2.0);
  const double sqrt6 = std::sqrt (6.0);
  /* A square with edge length 3 in the plane spanned by the orthonormal vectors
   * u = (1, 1, 0) / sqrt(2) and v = (-1, 1, 2) / sqrt(6), i.e. rotated in 3D, scaled and translated. */
  const std::array<double, 3> u = { 3 / sqrt2, 3 / sqrt2, 0 };
  const std::array<double, 3> v = { -3 / sqrt6, 3 / sqrt6, 6 / sqrt6 };

  /* For a parallelogram with edges a >= b and angle alpha:
   * AR = L_max * perimeter / (2 * area) / 2 = a * 2 (a + b) / (4 a b sin (alpha)) = (a + b) / (2 b sin (alpha)). */
  const std::vector<std::vector<double>> trees_vertices = {
    t8_test_parallelogram ({ 1, 2, 3 }, u, v), /* rotated square:    AR = 1         */
    t8_test_parallelogram ({ 0, 0, 0 }, { 1, 0, 0 }, { 1 / sqrt2, 1 / sqrt2, 0 }), /* rhombus, 45 deg: AR = sqrt(2) */
    t8_test_parallelogram ({ 0, 0, 0 }, { 2, 0, 0 }, { 0, 1, 0 }),  /* 2 x 1 rectangle:   AR = 3/2       */
    t8_test_parallelogram ({ 0, 0, 0 }, { 10, 0, 0 }, { 0, 1, 0 }), /* 10 x 1 rectangle:  AR = 11/2      */
  };
  const std::array<double, 4> expected_per_tree = { 1.0, sqrt2, 1.5, 5.5 };

  /* Uniform refinement of a parallelogram creates parallelograms that are similar to it. */
  const int level = 2;
  t8_forest_t forest = t8_test_forest_from_vertices (T8_ECLASS_QUAD, trees_vertices, level);
  ASSERT_EQ (t8_forest_get_num_local_trees (forest), static_cast<t8_locidx_t> (expected_per_tree.size ()));

  t8_test_check_forest (forest, [&] (t8_locidx_t itree, t8_element_shape_t) { return expected_per_tree[itree]; });

  const t8_forest_quality_measure &measure = t8_forest_aspect_ratio_measure;
  const std::vector<double> element_aspect_ratios = t8_forest_compute_element_quality (forest, measure);
  const t8_forest_quality_stats stats = t8_forest_compute_quality_stats (forest, measure, element_aspect_ratios);
  EXPECT_EQ (stats.num_elements, 4 * (1 << (2 * level)));
  EXPECT_NEAR (stats.min, 1.0, T8_PRECISION_SQRT_EPS);
  EXPECT_NEAR (stats.max, 5.5, T8_PRECISION_SQRT_EPS);
  EXPECT_NEAR (stats.average, (1.0 + sqrt2 + 1.5 + 5.5) / 4, T8_PRECISION_SQRT_EPS);

  /* The bins of 1/AR = 1, 0.71, 0.67 and 0.18 are 9, 7, 6 and 1. */
  for (int ibin = 0; ibin < T8_FOREST_QUALITY_NUM_BINS; ++ibin) {
    const bool is_filled = ibin == 9 || ibin == 7 || ibin == 6 || ibin == 1;
    EXPECT_EQ (stats.histogram[ibin], is_filled ? (1 << (2 * level)) : 0) << "Histogram bin " << ibin;
  }

  /* Output cannot be checked, but functions should run without errors. */
  t8_forest_print_quality_stats (measure, stats);
  EXPECT_TRUE (
    t8_forest_write_vtk_quality (forest, "t8_gtest_aspect_ratio_distorted_quads", measure, element_aspect_ratios));

  t8_forest_unref (&forest);
}

TEST (t8_gtest_mesh_quality, stretched_hex)
{
  const std::vector<std::vector<double>> trees_vertices
    = { { 0, 0, 0, 4, 0, 0, 0, 2, 0, 4, 2, 0, 0, 0, 1, 4, 0, 1, 0, 2, 1, 4, 2, 1 } };
  t8_forest_t forest = t8_test_forest_from_vertices (T8_ECLASS_HEX, trees_vertices, 1);
  t8_test_check_forest (forest, [] (t8_locidx_t, t8_element_shape_t) { return 7.0 / 3.0; });
  t8_forest_unref (&forest);
}
