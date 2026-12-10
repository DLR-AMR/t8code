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

/** \file t8_forest_mesh_quality.hxx
 * Evaluate a quality measure on all elements of a forest, e.g. the aspect ratio of \ref t8_forest_aspect_ratio.hxx.
 *
 * A quality measure is described by a \ref t8_forest_quality_measure. It consists of its name, a function that computes
 * the measure of a single element, and a function that maps a value of the measure to the normalized quality
 * in [0, 1], where 1 is ideal and 0 is degenerate (most mesh generators, e.g. gmsh, report the quality in this form).
 * The functions in this file only use these three members, so they work for every quality measure:
 *  - \ref t8_forest_compute_element_quality computes the measure of every local leaf element as per element data,
 *  - \ref t8_forest_compute_quality_stats computes the global minimum, maximum, average and a histogram,
 *  - \ref t8_forest_print_quality_stats prints these statistics,
 *  - \ref t8_forest_write_vtk_quality writes the forest to vtu files with the measure as cell data, e.g. for ParaView.
 * To add a new quality measure, implement its element function and its normalized quality and define a
 * \ref t8_forest_quality_measure for it, as \ref t8_forest_aspect_ratio.hxx does with
 * \ref t8_forest_aspect_ratio_measure.
 *
 * The forest itself does not store the values of the measure. \ref t8_forest_compute_element_quality returns them as
 * per element data: a vector with one entry per process-local leaf element, in the order in which t8code stores the
 * leaf elements. This is the layout that t8code uses for all per element data, e.g. in \ref t8_forest_write_vtk_ext,
 * \ref t8_forest_ghost_exchange_data and \ref t8_forest_partition_data. Compute it once and pass it to the
 * statistics and output functions.
 *
 * Example:
 * \code
 * const t8_forest_quality_measure &measure = t8_forest_aspect_ratio_measure;
 * const std::vector<double> aspect_ratios = t8_forest_compute_element_quality (forest, measure);
 * const t8_forest_quality_stats stats = t8_forest_compute_quality_stats (forest, measure, aspect_ratios);
 * t8_forest_print_quality_stats (measure, stats);
 * t8_forest_write_vtk_quality (forest, "my_forest", measure, aspect_ratios);
 * \endcode
 */

#pragma once

#include <t8.h>
#include <t8_forest/t8_forest_general.h>

#include <array>
#include <vector>

/** Number of bins of the histogram in \ref t8_forest_quality_stats.
 * The bins divide the normalized quality in [0, 1] into equally sized intervals, as in gmsh's quality output:
 * 0.0 <= quality < 0.1, 0.1 <= quality < 0.2, ..., 0.9 <= quality <= 1.0.
 */
inline constexpr int T8_FOREST_QUALITY_NUM_BINS = 10;

/** Description of a quality measure for the elements of a forest, see the file description. */
struct t8_forest_quality_measure
{
  /** Name of the measure, e.g. "aspect_ratio". \ref t8_forest_print_quality_stats prints it, and
   * \ref t8_forest_write_vtk_quality uses it as the name of the cell data. */
  const char *name;
  /** Function that computes the measure of a single element. Its arguments are the forest (committed), the forest
   * local id of the tree in which the element is, and the element. It may return infinity (e.g. for degenerate
   * elements), but not NaN. */
  double (*element_value) (t8_forest_t forest, t8_locidx_t ltreeid, const t8_element_t *element);
  /** Function that maps a value of the measure to the normalized quality: 1 for an ideal and 0 for a degenerate
   * element. For the aspect ratio AR, this is 1/AR. Values outside [0, 1] are allowed. The histogram counts them in
   * its first or last bin. */
  double (*normalized_quality) (double value);
};

/** Global statistics of a quality measure on all leaf elements of a forest.
 * See \ref t8_forest_compute_quality_stats.
 */
struct t8_forest_quality_stats
{
  t8_gloidx_t num_elements; /**< Global number of leaf elements in the forest. */
  double min;               /**< Smallest value of the measure (0 if the forest is empty). */
  double max;               /**< Largest value of the measure (0 if the forest is empty). */
  double average;           /**< Arithmetic mean of the values of the measure (0 if the forest is empty). */
  /** histogram[i] is the global number of elements whose normalized quality lies in [i / N, (i + 1) / N),
   * with N = \ref T8_FOREST_QUALITY_NUM_BINS. The first bin also contains the elements with a normalized quality
   * below 0, the last bin the elements with a normalized quality of 1 or more.
   * The sum of all bins is \a num_elements. */
  std::array<t8_gloidx_t, T8_FOREST_QUALITY_NUM_BINS> histogram;
};

/** Compute a quality measure for every process-local leaf element of a forest, as per element data.
 * Entry i of the result belongs to the i-th local leaf element: first come the elements of local tree 0,
 * then those of local tree 1, and so on. The element with index \a ielement in local tree \a ltreeid therefore
 * has the index t8_forest_get_tree_element_offset (forest, ltreeid) + ielement.
 * This function is not collective. Ghost elements are not included.
 * \param [in] forest   The forest. Must be committed.
 * \param [in] measure  The quality measure.
 * \return              The values of \a measure for the local leaf elements, with
 *                      t8_forest_get_local_num_leaf_elements (forest) entries.
 */
std::vector<double>
t8_forest_compute_element_quality (t8_forest_t forest, const t8_forest_quality_measure &measure);

/** Compute statistics (minimum, maximum, average and a histogram of the normalized quality) of a quality measure
 * on all leaf elements of a forest.
 * This function is collective: it must be called on all processes of the forest's communicator, and every process
 * receives the global result.
 * \param [in] forest           The forest. Must be committed.
 * \param [in] measure          The quality measure. Its normalized quality is used for the histogram.
 * \param [in] element_values   The values of \a measure for the local leaf elements of \a forest, as returned by
 *                              \ref t8_forest_compute_element_quality. Values of ghost elements after the local
 *                              ones are ignored.
 * \return                      The global statistics.
 */
t8_forest_quality_stats
t8_forest_compute_quality_stats (t8_forest_t forest, const t8_forest_quality_measure &measure,
                                 const std::vector<double> &element_values);

/** Print statistics of a quality measure: the minimum, maximum and average, and a gmsh-style histogram that shows
 * how many elements (and which percentage) lie in each range of the normalized quality.
 * The output is only printed on rank 0. This function is not collective, but \a stats is usually the result
 * of the collective function \ref t8_forest_compute_quality_stats.
 * \param [in] measure  The quality measure of the statistics. Its name is printed.
 * \param [in] stats    The statistics to print.
 */
void
t8_forest_print_quality_stats (const t8_forest_quality_measure &measure, const t8_forest_quality_stats &stats);

/** Write a forest in parallel vtu format, with a quality measure of each element as cell data.
 * Besides the data that \ref t8_forest_write_vtk writes (tree id, level, MPI rank and element id),
 * two cell data fields are written:
 *   - The value of the measure, named like the measure (e.g. "aspect_ratio").
 *   - The normalized quality (1 = ideal, 0 = degenerate) as in the histogram, named like the measure with the
 *     suffix "_quality" (e.g. "aspect_ratio_quality").
 * vtu files cannot store infinity, so infinite values are written as +-1e30, as the Verdict library
 * (used by ParaView's "Mesh Quality" filter) does.
 * This function is collective.
 * \param [in] forest           The forest. Must be committed.
 * \param [in] fileprefix       The prefix of the files. The master file is fileprefix.pvtu, and the process
 *                              with rank r writes the file fileprefix_r.vtu.
 * \param [in] measure          The quality measure. Its name is used for the cell data.
 * \param [in] element_values   The values of \a measure for the local leaf elements of \a forest, as returned by
 *                              \ref t8_forest_compute_element_quality. Values of ghost elements after the local
 *                              ones are ignored.
 * \return                      True if successful, false if not (process local).
 */
int
t8_forest_write_vtk_quality (t8_forest_t forest, const char *fileprefix, const t8_forest_quality_measure &measure,
                             const std::vector<double> &element_values);
