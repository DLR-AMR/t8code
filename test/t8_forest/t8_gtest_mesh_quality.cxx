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
 * \file t8_gtest_mesh_quality.cxx
 * Tests for the general functions in \ref t8_forest_mesh_quality.hxx.
 * They must work for every quality measure, so we test them with measures whose values we know,
 * not with the aspect ratio (which is tested in t8_gtest_aspect_ratio.cxx).
 *
 * The forest is the unit square, uniformly refined to level 2. Its 16 elements are squares, and the x-coordinates
 * of their centroids are 1/8, 3/8, 5/8 and 7/8 (four elements each). All measures are computed from these
 * x-coordinates.
 *
 * This is a serial test: we assume that all elements are on this process.
 */

#include <gtest/gtest.h>
#include <t8.h>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_geometrical.h>
#include <t8_forest/t8_forest_mesh_quality/t8_forest_mesh_quality.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <array>
#include <limits>
#include <string>
#include <vector>

/** Measure: the x-coordinate of the centroid of an element.
 * \param [in] forest   The forest.
 * \param [in] ltreeid  The forest local id of the tree in which the element is.
 * \param [in] element  The element.
 * \return              The x-coordinate of the centroid of \a element: 1/8, 3/8, 5/8 or 7/8.
 */
static double
t8_test_centroid_x (t8_forest_t forest, t8_locidx_t ltreeid, const t8_element_t *element)
{
  double centroid[3];
  t8_forest_element_linear_centroid (forest, ltreeid, element, centroid);
  return centroid[0];
}

/** Measure whose normalized quality lies partly outside [0, 1].
 * \param [in] forest   The forest.
 * \param [in] ltreeid  The forest local id of the tree in which the element is.
 * \param [in] element  The element.
 * \return              4 * (x - 1/2) for the x-coordinate x of the centroid: -1.5, -0.5, 0.5 or 1.5.
 */
static double
t8_test_shifted_centroid_x (t8_forest_t forest, t8_locidx_t ltreeid, const t8_element_t *element)
{
  return 4.0 * (t8_test_centroid_x (forest, ltreeid, element) - 0.5);
}

/** Measure that is infinite for some elements, like the aspect ratio of a degenerate element.
 * \param [in] forest   The forest.
 * \param [in] ltreeid  The forest local id of the tree in which the element is.
 * \param [in] element  The element.
 * \return              Infinity for the x-coordinate x < 1/2 of the centroid, otherwise 1/x: 8/5 or 8/7.
 */
static double
t8_test_infinite_left (t8_forest_t forest, t8_locidx_t ltreeid, const t8_element_t *element)
{
  const double x = t8_test_centroid_x (forest, ltreeid, element);
  return x < 0.5 ? std::numeric_limits<double>::infinity () : 1.0 / x;
}

/** Normalized quality that is the value itself.
 * \param [in] value  A value of the measure.
 * \return            \a value.
 */
static double
t8_test_identity (const double value)
{
  return value;
}

/** Normalized quality that is the inverse of the value, as for the aspect ratio.
 * \param [in] value  A value of the measure.
 * \return            1 / \a value.
 */
static double
t8_test_inverse (const double value)
{
  return 1.0 / value;
}

/** Test fixture with the unit square, uniformly refined to level 2. */
class t8_gtest_mesh_quality: public testing::Test {
 protected:
  void
  SetUp () override
  {
    t8_cmesh_t cmesh;
    t8_cmesh_init (&cmesh);
    t8_cmesh_new_from_class (cmesh, T8_ECLASS_QUAD, sc_MPI_COMM_WORLD);
    forest = t8_forest_new_uniform (cmesh, t8_scheme_new_default (), 2, 0, sc_MPI_COMM_WORLD);
    ASSERT_EQ (t8_forest_get_local_num_leaf_elements (forest), 16);
  }

  void
  TearDown () override
  {
    t8_forest_unref (&forest);
  }

  /** Check the statistics of a measure.
   * \param [in] measure           The quality measure.
   * \param [in] expected_min      The expected minimum.
   * \param [in] expected_max      The expected maximum.
   * \param [in] expected_average  The expected average.
   * \param [in] expected_histogram The expected histogram.
   */
  void
  check_stats (const t8_forest_quality_measure &measure, const double expected_min, const double expected_max,
               const double expected_average,
               const std::array<t8_gloidx_t, T8_FOREST_QUALITY_NUM_BINS> &expected_histogram)
  {
    const std::vector<double> element_values = t8_forest_compute_element_quality (forest, measure);
    ASSERT_EQ (element_values.size (), 16u);
    const t8_forest_quality_stats stats = t8_forest_compute_quality_stats (forest, measure, element_values);
    EXPECT_EQ (stats.num_elements, 16);
    EXPECT_DOUBLE_EQ (stats.min, expected_min);
    EXPECT_DOUBLE_EQ (stats.max, expected_max);
    EXPECT_DOUBLE_EQ (stats.average, expected_average);
    EXPECT_EQ (stats.histogram, expected_histogram);

    /* We cannot check the output here, but the functions must run without errors. */
    t8_forest_print_quality_stats (measure, stats);
    const std::string fileprefix = std::string ("t8_gtest_mesh_quality_") + measure.name;
    EXPECT_TRUE (t8_forest_write_vtk_quality (forest, fileprefix.c_str (), measure, element_values));
  }

  t8_forest_t forest; /**< The forest of the test. */
};

/** The per element data must hold the value of every local element, in the order of the forest. */
TEST_F (t8_gtest_mesh_quality, element_values)
{
  const t8_forest_quality_measure measure = { "centroid_x", t8_test_centroid_x, t8_test_identity };
  const std::vector<double> element_values = t8_forest_compute_element_quality (forest, measure);
  ASSERT_EQ (element_values.size (), static_cast<size_t> (t8_forest_get_local_num_leaf_elements (forest)));
  for (t8_locidx_t itree = 0; itree < t8_forest_get_num_local_trees (forest); ++itree) {
    for (t8_locidx_t ielem = 0; ielem < t8_forest_get_tree_num_leaf_elements (forest, itree); ++ielem) {
      const t8_element_t *element = t8_forest_get_leaf_element_in_tree (forest, itree, ielem);
      const t8_locidx_t element_index = t8_forest_get_tree_element_offset (forest, itree) + ielem;
      EXPECT_EQ (element_values[element_index], t8_test_centroid_x (forest, itree, element));
    }
  }
}

/** Values in [0, 1]: the qualities 1/8, 3/8, 5/8 and 7/8 lie in the bins 1, 3, 6 and 8. */
TEST_F (t8_gtest_mesh_quality, stats)
{
  const t8_forest_quality_measure measure = { "centroid_x", t8_test_centroid_x, t8_test_identity };
  check_stats (measure, 0.125, 0.875, 0.5, { 0, 4, 0, 4, 0, 0, 4, 0, 4, 0 });
}

/** Qualities below 0 must be counted in the first bin and qualities above 1 in the last bin. */
TEST_F (t8_gtest_mesh_quality, quality_outside_unit_interval)
{
  const t8_forest_quality_measure measure = { "shifted_centroid_x", t8_test_shifted_centroid_x, t8_test_identity };
  check_stats (measure, -1.5, 1.5, 0.0, { 8, 0, 0, 0, 0, 4, 0, 0, 0, 4 });
}

/** Infinite values (quality 0) must be counted in the first bin, and the output functions must handle them. */
TEST_F (t8_gtest_mesh_quality, infinite_values)
{
  const double infinity = std::numeric_limits<double>::infinity ();
  const t8_forest_quality_measure measure = { "infinite_left", t8_test_infinite_left, t8_test_inverse };
  check_stats (measure, 8.0 / 7.0, infinity, infinity, { 8, 0, 0, 0, 0, 0, 4, 0, 4, 0 });
}

/** Values of ghost elements after the local ones must be ignored. */
TEST_F (t8_gtest_mesh_quality, ghost_values_are_ignored)
{
  const t8_forest_quality_measure measure = { "centroid_x", t8_test_centroid_x, t8_test_identity };
  std::vector<double> element_values = t8_forest_compute_element_quality (forest, measure);
  const t8_forest_quality_stats stats = t8_forest_compute_quality_stats (forest, measure, element_values);
  element_values.insert (element_values.end (), { -100.0, 100.0 });
  const t8_forest_quality_stats stats_with_ghosts = t8_forest_compute_quality_stats (forest, measure, element_values);
  EXPECT_EQ (stats_with_ghosts.num_elements, stats.num_elements);
  EXPECT_EQ (stats_with_ghosts.min, stats.min);
  EXPECT_EQ (stats_with_ghosts.max, stats.max);
  EXPECT_EQ (stats_with_ghosts.average, stats.average);
  EXPECT_EQ (stats_with_ghosts.histogram, stats.histogram);
  EXPECT_TRUE (t8_forest_write_vtk_quality (forest, "t8_gtest_mesh_quality_ghosts", measure, element_values));
}
