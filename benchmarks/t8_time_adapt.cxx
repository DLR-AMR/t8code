/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element types in parallel.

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

/** \file t8_time_adapt.cxx
 * Times \ref t8_forest_adapt for several adaptation patterns and element classes.
 * The callbacks are cheap, so the time is dominated by the adaptation routine itself.
 * For each case the number of resulting elements and the sum of their levels are printed, so that the results of
 * two versions of t8code can be compared.
 */

#include <t8.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_profiling.h>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_schemes/t8_scheme.hxx>
#include <sc_options.h>

#include <algorithm>
#include <vector>

/** The adaptation patterns. */
enum t8_time_adapt_mode {
  T8_TIME_ADAPT_MIXED,       /**< Refine, coarsen or keep, depending on the local element id. */
  T8_TIME_ADAPT_REMOVE,      /**< Remove every 7th element. */
  T8_TIME_ADAPT_REC_REFINE,  /**< Refine recursively up to a target level. */
  T8_TIME_ADAPT_REC_COARSEN, /**< Coarsen recursively down to a target level. */
  T8_TIME_ADAPT_RAND_REFINE, /**< Refine recursively, decided per element by a hash. */
  T8_TIME_ADAPT_RAND_COARSEN /**< Coarsen recursively, decided per family by a hash. */
};

/** The user data of the adapted forest. */
struct t8_time_adapt_params
{
  t8_time_adapt_mode mode; /**< The adaptation pattern. */
  int target_level;        /**< The target level of the recursive patterns. */
};

/** A pseudo-random number computed from the element alone, so that the decision does not depend on the order in which
 * the elements are visited or on the partition. */
static unsigned
t8_time_adapt_hash (const t8_scheme *scheme, const t8_eclass_t tree_class, const t8_locidx_t tree,
                    const t8_element_t *element)
{
  const int level = scheme->element_get_level (tree_class, element);
  unsigned long long hash = scheme->element_get_linear_id (tree_class, element, level);
  hash = hash * 0x9E3779B97F4A7C15ULL + (unsigned long long) level * 0xBF58476D1CE4E5B9ULL + (unsigned long long) tree;
  hash ^= hash >> 31;
  hash *= 0x94D049BB133111EBULL;
  hash ^= hash >> 29;
  return (unsigned) hash;
}

static int
t8_time_adapt_callback (t8_forest_t forest, [[maybe_unused]] t8_forest_t forest_from, t8_locidx_t which_tree,
                        t8_eclass_t tree_class, t8_locidx_t lelement_id, const t8_scheme *scheme, const int is_family,
                        [[maybe_unused]] const int num_elements, t8_element_t *elements[])
{
  const t8_time_adapt_params *params = (const t8_time_adapt_params *) t8_forest_get_user_data (forest);
  const int level = scheme->element_get_level (tree_class, elements[0]);
  switch (params->mode) {
  case T8_TIME_ADAPT_MIXED:
    if (is_family && lelement_id % 3 == 1) {
      return -1;
    }
    return lelement_id % 3 == 0 ? 1 : 0;
  case T8_TIME_ADAPT_REMOVE:
    return lelement_id % 7 == 3 ? -2 : 0;
  case T8_TIME_ADAPT_REC_REFINE:
    return level < params->target_level ? 1 : 0;
  case T8_TIME_ADAPT_REC_COARSEN:
    return (is_family && level > params->target_level) ? -1 : 0;
  case T8_TIME_ADAPT_RAND_REFINE:
    return (level < params->target_level && t8_time_adapt_hash (scheme, tree_class, which_tree, elements[0]) % 3 != 0)
             ? 1
             : 0;
  case T8_TIME_ADAPT_RAND_COARSEN:
    return (is_family && level > 1 && t8_time_adapt_hash (scheme, tree_class, which_tree, elements[0]) % 5 != 0) ? -1
                                                                                                                 : 0;
  }
  return 0;
}

/** The sum of the levels of all leaf elements of \a forest on all processes. */
static long long
t8_time_adapt_level_sum (t8_forest_t forest)
{
  long long local_sum = 0;
  const t8_scheme *scheme = t8_forest_get_scheme (forest);
  for (t8_locidx_t itree = 0; itree < t8_forest_get_num_local_trees (forest); itree++) {
    const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, itree);
    for (t8_locidx_t ielement = 0; ielement < t8_forest_get_tree_num_leaf_elements (forest, itree); ielement++) {
      local_sum += scheme->element_get_level (tree_class, t8_forest_get_leaf_element_in_tree (forest, itree, ielement));
    }
  }
  long long global_sum = 0;
  const int mpiret
    = sc_MPI_Allreduce (&local_sum, &global_sum, 1, sc_MPI_LONG_LONG_INT, sc_MPI_SUM, t8_forest_get_mpicomm (forest));
  SC_CHECK_MPI (mpiret);
  return global_sum;
}

/** Adapt \a forest_from, which is not consumed, and return the new forest.
 * \param [out] time The runtime of t8_forest_adapt, maximum over all processes. */
static t8_forest_t
t8_time_adapt_once (t8_forest_t forest_from, t8_time_adapt_params *params, const int recursive, double *time)
{
  t8_forest_t forest;
  t8_forest_ref (forest_from);
  t8_forest_init (&forest);
  t8_forest_set_adapt (forest, forest_from, t8_time_adapt_callback, recursive);
  t8_forest_set_user_data (forest, params);
  t8_forest_set_profiling (forest, 1);
  t8_forest_commit (forest);
  double local_time = t8_forest_profile_get_adapt_time (forest);
  const int mpiret = sc_MPI_Allreduce (&local_time, time, 1, sc_MPI_DOUBLE, sc_MPI_MAX, t8_forest_get_mpicomm (forest));
  SC_CHECK_MPI (mpiret);
  return forest;
}

/** Adapt \a forest_from \a repetitions times and print the minimum and median runtime and a checksum of the result. */
static void
t8_time_adapt_case (const char *name, const t8_eclass_t eclass, t8_forest_t forest_from, t8_time_adapt_params params,
                    const int recursive, const int repetitions)
{
  std::vector<double> times;
  t8_forest_t forest = nullptr;
  for (int irep = 0; irep < repetitions; irep++) {
    if (forest != nullptr) {
      t8_forest_unref (&forest);
    }
    double time;
    forest = t8_time_adapt_once (forest_from, &params, recursive, &time);
    times.push_back (time);
  }
  std::sort (times.begin (), times.end ());
  const long long level_sum = t8_time_adapt_level_sum (forest);
  t8_global_essentialf (
    "RESULT %-8s %-14s in=%lld out=%lld levelsum=%lld min=%.6f median=%.6f\n", t8_eclass_to_string[eclass], name,
    (long long) t8_forest_get_global_num_leaf_elements (forest_from),
    (long long) t8_forest_get_global_num_leaf_elements (forest), level_sum, times[0], times[times.size () / 2]);
  t8_forest_unref (&forest);
}

/** Run all cases for one element class on a hypercube at uniform level \a level. */
static void
t8_time_adapt_eclass (const t8_eclass_t eclass, const int level, const int repetitions)
{
  const t8_scheme *scheme = t8_scheme_new_default ();
  t8_cmesh_t cmesh;
  t8_cmesh_init (&cmesh);
  t8_cmesh_new_hypercube (&cmesh, eclass, sc_MPI_COMM_WORLD, 0, 0, 0);
  t8_scheme_ref (const_cast<t8_scheme *> (scheme));
  t8_cmesh_ref (cmesh);
  t8_forest_t fine = t8_forest_new_uniform (cmesh, scheme, level, 0, sc_MPI_COMM_WORLD);
  t8_forest_t coarse = t8_forest_new_uniform (cmesh, scheme, level - 3, 0, sc_MPI_COMM_WORLD);

  t8_time_adapt_case ("mixed", eclass, fine, { T8_TIME_ADAPT_MIXED, 0 }, 0, repetitions);
  t8_time_adapt_case ("remove", eclass, fine, { T8_TIME_ADAPT_REMOVE, 0 }, 0, repetitions);
  t8_time_adapt_case ("rec_refine", eclass, coarse, { T8_TIME_ADAPT_REC_REFINE, level }, 1, repetitions);
  t8_time_adapt_case ("rec_coarsen", eclass, fine, { T8_TIME_ADAPT_REC_COARSEN, level - 3 }, 1, repetitions);

  /* A forest with holes. */
  double time;
  t8_time_adapt_params remove_params { T8_TIME_ADAPT_REMOVE, 0 };
  t8_forest_t holes = t8_time_adapt_once (fine, &remove_params, 0, &time);
  t8_time_adapt_case ("holes_mixed", eclass, holes, { T8_TIME_ADAPT_MIXED, 0 }, 0, repetitions);
  t8_time_adapt_case ("holes_rcoarsen", eclass, holes, { T8_TIME_ADAPT_REC_COARSEN, level - 3 }, 1, repetitions);

  /* A non-uniform forest. */
  t8_time_adapt_params rand_params { T8_TIME_ADAPT_RAND_REFINE, level };
  t8_forest_t nonuniform = t8_time_adapt_once (coarse, &rand_params, 1, &time);
  t8_time_adapt_case ("rand_rcoarsen", eclass, nonuniform, { T8_TIME_ADAPT_RAND_COARSEN, 0 }, 1, repetitions);

  t8_forest_unref (&nonuniform);
  t8_forest_unref (&holes);
  t8_forest_unref (&fine);
  t8_forest_unref (&coarse);
}

int
main (int argc, char **argv)
{
  int mpiret = sc_MPI_Init (&argc, &argv);
  SC_CHECK_MPI (mpiret);
  sc_init (sc_MPI_COMM_WORLD, 1, 1, NULL, SC_LP_ESSENTIAL);
  t8_init (SC_LP_ESSENTIAL);

  int helpme = 0;
  int repetitions = 5;
  int eclass_int = -1;
  int level_shift = 0;
  sc_options_t *opt = sc_options_new (argv[0]);
  sc_options_add_switch (opt, 'h', "help", &helpme, "Display a short help message.");
  sc_options_add_int (opt, 'r', "repetitions", &repetitions, 5, "How often each case is timed.");
  sc_options_add_int (opt, 'e', "eclass", &eclass_int, -1,
                      "Only run this element class (2 quad, 3 triangle, 4 hex, 5 tet, 6 prism, 7 pyramid).");
  sc_options_add_int (opt, 'l', "level-shift", &level_shift, 0,
                      "Subtract this from the default levels, which give 0.5 to 6 million elements per class.");
  const int parsed = sc_options_parse (t8_get_package_id (), SC_LP_ERROR, opt, argc, argv);

  if (helpme || parsed < 0 || repetitions < 1) {
    sc_options_print_usage (t8_get_package_id (), SC_LP_ERROR, opt, NULL);
  }
  else {
    const struct
    {
      t8_eclass_t eclass;
      int level;
    } cases[] = { { T8_ECLASS_QUAD, 11 }, { T8_ECLASS_TRIANGLE, 10 }, { T8_ECLASS_HEX, 7 },
                  { T8_ECLASS_TET, 6 },   { T8_ECLASS_PRISM, 6 },     { T8_ECLASS_PYRAMID, 6 } };
    for (const auto &c : cases) {
      if (eclass_int < 0 || eclass_int == c.eclass) {
        t8_time_adapt_eclass (c.eclass, std::max (c.level - level_shift, 3), repetitions);
      }
    }
  }

  sc_options_destroy (opt);
  sc_finalize ();
  mpiret = sc_MPI_Finalize ();
  SC_CHECK_MPI (mpiret);
  return 0;
}
