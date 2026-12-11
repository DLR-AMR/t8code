/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element classes in parallel.

  Copyright (C) 2025 the developers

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

/** \file t8_gtest_macros.hxx
* Provide macros for instantiating parameterized tests
*/

#ifndef T8_GTEST_MACROS_HXX
#define T8_GTEST_MACROS_HXX

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <iostream>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_gtest_memory_macros.hxx>
#include <t8_gtest_schemes.hxx>

/**
 * lambda to pass to an INSTANTIATE_TEST_SUITE_P to print the current cmesh_example_base
 *
 */
inline auto print_eclass
  = [] (const testing::TestParamInfo<t8_eclass> &info) { return t8_eclass_to_string[info.param]; };

/** Convert a std::variant to a gtest type list (testing::Types), such that typed tests can run on all alternatives of
 * a variant.
 * \tparam TVariant A std::variant.
 */
template <typename TVariant>
struct variant_to_types;

/** Specialization of \ref variant_to_types for std::variant.
 * \tparam Ts The alternatives of the variant.
 */
template <typename... Ts>
struct variant_to_types<std::variant<Ts...>>
{
  using type = ::testing::Types<Ts...>; /**< The testing types. */
};

/** All eclass schemes that can be held by a t8_scheme, as a gtest type list for typed tests. */
using all_eclass_schemes = variant_to_types<t8_scheme::scheme_var>::type;

/** Define a lambda to beautify gtest output for tuples <<scheme, eclass>, level>.
 * This will set the correct level and cmesh name as part of the test case name. */
auto pretty_print_eclass_scheme_and_level
  = [] (const testing::TestParamInfo<std::tuple<std::tuple<int, t8_eclass_t>, int>> &info) {
      std::string scheme = t8_scheme_to_string[std::get<0> (std::get<0> (info.param))];
      std::string eclass = t8_eclass_to_string[std::get<1> (std::get<0> (info.param))];
      std::string level = std::string ("_level_") + std::to_string (std::get<1> (info.param));
      return scheme + "_" + eclass + level;
    };

/**
 * Initializes everything needed for the t8code testsuite.
 * MPI is initialized with MPI_COMM_WORLD and SC with loglevel SC_LP_PRODUCTION.
 * \param [in] argc Number of command-line arguments.
 * \param [in] argv Array of command-line argument strings.
 * \param [in] log_threshold    The log threshold used to initialize t8code.
 */
void
t8_testsuite_init (int *argc, char ***argv, int log_threshold);

/**
 * Finalizes everything needed in the t8code testsuite.
 */
void
t8_testsuite_finalize ();

/**
 * Returns the attribute package id of the t8code testsuite.
 * \return The package id.
 */
int
t8_testsuite_get_package_id ();

/**
 * Number of points to use in tests
 *
 */
#if T8_TEST_LEVEL_INT >= 2
#define T8_NUM_SAMPLE_POINTS 500
#elif T8_TEST_LEVEL_INT >= 1
#define T8_NUM_SAMPLE_POINTS 1000
#else
#define T8_NUM_SAMPLE_POINTS 10000
#endif

/** Google test range for parametrized covering all eclasses. */
#define AllEclasses testing::Range (T8_ECLASS_ZERO, T8_ECLASS_COUNT)
/** Google test range for parametrized covering all 2 dimensional eclasses. */
#define AllEclasses2D testing::Values (T8_ECLASS_QUAD, T8_ECLASS_TRIANGLE)

/** Call \a func once for every eclass, in the order of the eclasses, with a compile-time constant of the eclass.
 * \tparam TFunc A callable that takes a `std::integral_constant<t8_eclass_t, TEclass>`.
 * \param [in,out] func The callable.
 */
template <typename TFunc>
void
t8_test_for_each_eclass (TFunc &&func)
{
  [&]<std::size_t... TIndices> (std::index_sequence<TIndices...>) {
    (func (std::integral_constant<t8_eclass_t, static_cast<t8_eclass_t> (TIndices)> {}), ...);
  }(std::make_index_sequence<static_cast<std::size_t> (T8_ECLASS_COUNT)> {});
}

/** Call \a func once for every scheme collection of \ref t8_scheme_collections, in the order of the list, with a
 * `std::type_identity` of the collection.
 * \tparam TFunc A callable that takes a `std::type_identity<TCollection>`.
 * \param [in,out] func The callable.
 */
template <typename TFunc>
void
t8_test_for_each_collection (TFunc &&func)
{
  [&]<typename... TCollections> (std::type_identity<std::tuple<TCollections...>>) {
    (func (std::type_identity<TCollections> {}), ...);
  }(std::type_identity<t8_scheme_collections> {});
}

/** Fixture for death tests in serial test executables. Death tests abort the process, which is only safe if exactly
 * one process runs: The "threadsafe" death test style re-executes the test binary instead of forking an MPI process.
 * The tests are skipped if the executable runs on more than one process. Name the suites that derive from this
 * fixture `..._DeathTest`.
 */
class t8_gtest_serial_death_test: public ::testing::Test {
 protected:
  /** Select the threadsafe death test style and skip the test if more than one process runs. */
  void
  SetUp () override
  {
    GTEST_FLAG_SET (death_test_style, "threadsafe");
    int mpisize = 0;
    const int mpiret = sc_MPI_Comm_size (sc_MPI_COMM_WORLD, &mpisize);
    SC_CHECK_MPI (mpiret);
    if (mpisize != 1) {
      GTEST_SKIP () << "Death tests run only on one process.";
    }
  }
};

#endif /* T8_GTEST_MACROS_HXX */
