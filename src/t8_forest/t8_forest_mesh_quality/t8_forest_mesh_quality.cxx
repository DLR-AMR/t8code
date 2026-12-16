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

/** \file t8_forest_mesh_quality.cxx
 *  Implementation of the functions declared in \ref t8_forest_mesh_quality.hxx.
 */

#include <t8.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_io.h> /* For t8_forest_write_vtk_ext. */
#include <t8_vtk/t8_vtk.h>          /* For t8_vtk_data_field_t. */
#include "t8_forest_mesh_quality.hxx"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

/** Compute the histogram bin of a normalized quality, see \ref t8_forest_quality_stats::histogram.
 *  \param [in] quality The normalized quality.
 *  \return             The bin in [0, T8_FOREST_QUALITY_NUM_BINS - 1] that \a quality belongs to.
 */
static int
t8_forest_quality_bin (const double quality)
{
  T8_ASSERT (!std::isnan (quality));
  constexpr int num_bins = T8_FOREST_QUALITY_NUM_BINS;
  /* The normalized quality should lie in [0, 1], but it can be slightly outside because of rounding errors,
   * or by definition of the measure (e.g. for pyramids, see t8_forest_aspect_ratio.hxx).
   * We clamp before casting to int, so that these elements end up in the first or last bin. */
  const double scaled_quality = std::clamp (num_bins * quality, 0.0, num_bins - 1.0);
  return static_cast<int> (scaled_quality);
}

std::vector<double>
t8_forest_compute_element_quality (t8_forest_t forest, const t8_forest_quality_measure &measure)
{
  T8_ASSERT (t8_forest_is_committed (forest));
  T8_ASSERT (measure.element_value != nullptr);
  std::vector<double> element_values;
  element_values.reserve (t8_forest_get_local_num_leaf_elements (forest));

  /* Loop over the local leaf elements in the order in which they are stored in the forest. */
  const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees (forest);
  for (t8_locidx_t itree = 0; itree < num_local_trees; ++itree) {
    const t8_locidx_t num_elements_in_tree = t8_forest_get_tree_num_leaf_elements (forest, itree);
    for (t8_locidx_t ielement = 0; ielement < num_elements_in_tree; ++ielement) {
      const t8_element_t *element = t8_forest_get_leaf_element_in_tree (forest, itree, ielement);
      element_values.push_back (measure.element_value (forest, itree, element));
    }
  }
  T8_ASSERT (element_values.size () == static_cast<size_t> (t8_forest_get_local_num_leaf_elements (forest)));
  return element_values;
}

t8_forest_quality_stats
t8_forest_compute_quality_stats (t8_forest_t forest, const t8_forest_quality_measure &measure,
                                 const std::vector<double> &element_values)
{
  T8_ASSERT (t8_forest_is_committed (forest));
  T8_ASSERT (measure.normalized_quality != nullptr);
  /* The vector may also contain the values of the ghost elements after the local ones. We ignore them. */
  const size_t num_local_elements = t8_forest_get_local_num_leaf_elements (forest);
  SC_CHECK_ABORT (element_values.size () >= num_local_elements, "There must be one value for each local leaf element.");

  /* Compute the statistics of the process local elements. */
  double local_sum = 0.0;
  double local_min = std::numeric_limits<double>::infinity ();
  double local_max = -std::numeric_limits<double>::infinity ();
  std::array<t8_gloidx_t, T8_FOREST_QUALITY_NUM_BINS> local_histogram {};
  for (size_t ielement = 0; ielement < num_local_elements; ++ielement) {
    const double value = element_values[ielement];
    local_sum += value;
    local_min = std::min (local_min, value);
    local_max = std::max (local_max, value);
    ++local_histogram[t8_forest_quality_bin (measure.normalized_quality (value))];
  }

  /* Combine the results of all processes. */
  const sc_MPI_Comm comm = t8_forest_get_mpicomm (forest);
  t8_forest_quality_stats stats;
  double global_sum;
  int mpiret = sc_MPI_Allreduce (&local_sum, &global_sum, 1, sc_MPI_DOUBLE, sc_MPI_SUM, comm);
  SC_CHECK_MPI (mpiret);
  mpiret = sc_MPI_Allreduce (&local_min, &stats.min, 1, sc_MPI_DOUBLE, sc_MPI_MIN, comm);
  SC_CHECK_MPI (mpiret);
  mpiret = sc_MPI_Allreduce (&local_max, &stats.max, 1, sc_MPI_DOUBLE, sc_MPI_MAX, comm);
  SC_CHECK_MPI (mpiret);
  mpiret = sc_MPI_Allreduce (local_histogram.data (), stats.histogram.data (), T8_FOREST_QUALITY_NUM_BINS,
                             T8_MPI_GLOIDX, sc_MPI_SUM, comm);
  SC_CHECK_MPI (mpiret);

  /* Every element is counted in exactly one bin. */
  stats.num_elements = 0;
  for (const t8_gloidx_t count : stats.histogram) {
    stats.num_elements += count;
  }
  T8_ASSERT (stats.num_elements == t8_forest_get_global_num_leaf_elements (forest));

  if (stats.num_elements > 0) {
    stats.average = global_sum / stats.num_elements;
  }
  else {
    stats.min = 0.0;
    stats.max = 0.0;
    stats.average = 0.0;
  }
  return stats;
}

void
t8_forest_print_quality_stats (const t8_forest_quality_measure &measure, const t8_forest_quality_stats &stats)
{
  constexpr int num_bins = T8_FOREST_QUALITY_NUM_BINS;

  t8_global_productionf ("Quality measure \"%s\" of the %" T8_GLOIDX_FORMAT " leaf elements of the forest:\n",
                         measure.name, stats.num_elements);
  if (stats.num_elements == 0) {
    return;
  }
  t8_global_productionf ("  minimum: %.4f\n", stats.min);
  t8_global_productionf ("  maximum: %.4f\n", stats.max);
  t8_global_productionf ("  average: %.4f\n", stats.average);
  t8_global_productionf ("  Distribution of the normalized quality (1 = ideal, 0 = degenerate):\n");
  for (int ibin = 0; ibin < num_bins; ++ibin) {
    const double lower = static_cast<double> (ibin) / num_bins;
    const double upper = static_cast<double> (ibin + 1) / num_bins;
    /* The last bin also contains the quality 1. */
    const char *upper_relation = (ibin == num_bins - 1) ? "<=" : "< ";
    const double percentage = 100.0 * stats.histogram[ibin] / stats.num_elements;
    t8_global_productionf ("    %.2f <= quality %s %.2f: %10" T8_GLOIDX_FORMAT " elements (%6.2f %%)\n", lower,
                           upper_relation, upper, stats.histogram[ibin], percentage);
  }
}

int
t8_forest_write_vtk_quality (t8_forest_t forest, const char *fileprefix, const t8_forest_quality_measure &measure,
                             const std::vector<double> &element_values)
{
  T8_ASSERT (t8_forest_is_committed (forest));
  T8_ASSERT (measure.normalized_quality != nullptr);
  /* The vector may also contain the values of the ghost elements after the local ones. We ignore them. */
  const size_t num_local_elements = t8_forest_get_local_num_leaf_elements (forest);
  SC_CHECK_ABORT (element_values.size () >= num_local_elements, "There must be one value for each local leaf element.");

  /* vtu files cannot store infinity. Like the Verdict library, we write +-1e30 instead. */
  constexpr double max_abs_value = 1e30;
  std::vector<double> values (num_local_elements);
  std::vector<double> qualities (num_local_elements);
  for (size_t ielement = 0; ielement < num_local_elements; ++ielement) {
    values[ielement] = std::clamp (element_values[ielement], -max_abs_value, max_abs_value);
    qualities[ielement] = measure.normalized_quality (element_values[ielement]);
  }

  /* One scalar per element for each data field. */
  std::array<t8_vtk_data_field_t, 2> data_fields;
  data_fields[0].type = T8_VTK_SCALAR;
  snprintf (data_fields[0].description, T8_VTK_MAX_STRING_LENGTH, "%s", measure.name);
  data_fields[0].data = values.data ();
  data_fields[1].type = T8_VTK_SCALAR;
  snprintf (data_fields[1].description, T8_VTK_MAX_STRING_LENGTH, "%s_quality", measure.name);
  data_fields[1].data = qualities.data ();

  /* Write the same data as t8_forest_write_vtk, plus the two data fields. */
  const int write_treeid = 1;
  const int write_mpirank = 1;
  const int write_level = 1;
  const int write_element_id = 1;
  const int write_ghosts = 0;
  const int write_curved = 0;
  const int do_not_use_API = 0;
  return t8_forest_write_vtk_ext (forest, fileprefix, write_treeid, write_mpirank, write_level, write_element_id,
                                  write_ghosts, write_curved, do_not_use_API, static_cast<int> (data_fields.size ()),
                                  data_fields.data ());
}
