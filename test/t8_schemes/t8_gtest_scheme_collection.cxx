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

/** \file t8_gtest_scheme_collection.cxx
 * Tests the compile-time scheme collections, the list of compiled collections, the collection index and
 * t8_scheme_new<TScheme> (): The requirements on collections are checked at compile time, the schemes of
 * t8_scheme_new are compared with the schemes of the standard constructors, and a forest on a scheme of
 * t8_scheme_new is compared with a forest on the scheme of the standard constructor.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_builder.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_schemes/t8_standalone/t8_standalone.hxx>
#include <t8_schemes/t8_subelement/t8_subelement.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_schemes.hxx>
#include <variant>
#include <vector>

/** True if the eclass schemes \a Ts can form a \ref t8_scheme_collection. */
template <typename... Ts>
constexpr bool is_collection = requires { typename t8_scheme_collection<Ts...>; };

/** True if \ref t8_scheme_new<T> () is a valid expression, that is if \a T is a collection that is listed in
 * \ref t8_scheme_collections. */
template <typename T>
constexpr bool can_create = requires { t8_scheme_new<T> (); };

/** Test the compile-time requirements: The three collections satisfy \ref T8SchemeCollection, other types do not;
 * eclass schemes in a wrong order and a wrong number of eclass schemes do not form a collection; only the listed
 * collections can be used with t8_scheme_new; the collection indices are 0, 1 and 2. All checks are static_asserts.
 */
TEST (gtest_scheme_collection, static_requirements)
{
  static_assert (T8SchemeCollection<t8_default_collection>);
  static_assert (T8SchemeCollection<t8_standalone_collection>);
  static_assert (T8SchemeCollection<t8_subelement_collection>);
  static_assert (!T8SchemeCollection<int>);
  static_assert (!T8SchemeCollection<std::tuple<>>);
  static_assert (!T8SchemeCollection<t8_default_scheme_quad>);

  static_assert (
    is_collection<t8_default_scheme_vertex, t8_default_scheme_line, t8_default_scheme_quad, t8_default_scheme_tri,
                  t8_default_scheme_hex, t8_default_scheme_tet, t8_default_scheme_prism, t8_default_scheme_pyramid>);
  /* Quad and triangle are swapped. */
  static_assert (
    !is_collection<t8_default_scheme_vertex, t8_default_scheme_line, t8_default_scheme_tri, t8_default_scheme_quad,
                   t8_default_scheme_hex, t8_default_scheme_tet, t8_default_scheme_prism, t8_default_scheme_pyramid>);
  /* The pyramid is missing. */
  static_assert (
    !is_collection<t8_default_scheme_vertex, t8_default_scheme_line, t8_default_scheme_quad, t8_default_scheme_tri,
                   t8_default_scheme_hex, t8_default_scheme_tet, t8_default_scheme_prism>);
  /* A type that is no eclass scheme. */
  static_assert (
    !is_collection<int, t8_default_scheme_line, t8_default_scheme_quad, t8_default_scheme_tri, t8_default_scheme_hex,
                   t8_default_scheme_tet, t8_default_scheme_prism, t8_default_scheme_pyramid>);

  /* The mixture of default and standalone schemes of the tutorial is a collection, but it is not listed. */
  using mixed_collection
    = t8_scheme_collection<t8_default_scheme_vertex, t8_default_scheme_line, t8_standalone_scheme<T8_ECLASS_QUAD>,
                           t8_default_scheme_tri, t8_standalone_scheme<T8_ECLASS_HEX>, t8_default_scheme_tet,
                           t8_default_scheme_prism, t8_default_scheme_pyramid>;
  static_assert (T8SchemeCollection<mixed_collection>);
  static_assert (!can_create<mixed_collection>);
  static_assert (!can_create<int>);
  static_assert (can_create<t8_default_collection>);
  static_assert (can_create<t8_standalone_collection>);
  static_assert (can_create<t8_subelement_collection>);

  static_assert (t8_scheme_num_collections == 3);
  static_assert (t8_scheme_collection_index_v<t8_default_collection> == 0);
  static_assert (t8_scheme_collection_index_v<t8_standalone_collection> == 1);
  static_assert (t8_scheme_collection_index_v<t8_subelement_collection> == 2);
  static_assert (t8_scheme_collection_index_v<mixed_collection> == t8_scheme_num_collections);
  SUCCEED ();
}

/** Test that the eclass schemes of the three collections are what the standard constructors use for the eclasses:
 * t8_eclass_scheme_of gives the scheme for the eclass and the scheme reports the eclass.
 */
TEST (gtest_scheme_collection, eclass_scheme_of_has_the_eclass)
{
  t8_test_for_each_collection ([] (auto collection) {
    using collection_type = typename decltype (collection)::type;
    t8_test_for_each_eclass ([] (auto eclass) {
      constexpr t8_eclass_t eclass_value = decltype (eclass)::value;
      using eclass_scheme = t8_eclass_scheme_of<collection_type, eclass_value>;
      static_assert (T8EclassScheme<eclass_scheme>);
      EXPECT_EQ (eclass_scheme::get_eclass (), eclass_value);
    });
  });
}

/** Test that a scheme of t8_scheme_new<TScheme> () knows its collection index, which is the position of the collection
 * in \ref t8_scheme_collections, and holds eight eclass schemes, of which the eclass scheme type of every eclass
 * is the one that t8_eclass_scheme_of gives.
 */
TEST (gtest_scheme_collection, scheme_new_has_index_and_eclass_schemes)
{
  size_t num_visited = 0;
  t8_test_for_each_collection ([&num_visited] (auto collection) {
    using collection_type = typename decltype (collection)::type;
    const t8_scheme *scheme = t8_scheme_new<collection_type> ();
    EXPECT_TRUE (scheme->has_collection_index ());
    EXPECT_EQ (scheme->get_collection_index (), num_visited);
    EXPECT_EQ (scheme->get_num_eclass_schemes (), static_cast<size_t> (T8_ECLASS_COUNT));
    t8_test_for_each_eclass ([scheme] (auto eclass) {
      constexpr t8_eclass_t eclass_value = decltype (eclass)::value;
      using eclass_scheme = t8_eclass_scheme_of<collection_type, eclass_value>;
      EXPECT_TRUE (scheme->check_eclass_scheme_type<eclass_scheme> (eclass_value));
    });
    scheme->unref ();
    ++num_visited;
  });
  EXPECT_EQ (num_visited, t8_scheme_num_collections);
}

/** Return true if the schemes \a a and \a b hold the same eclass scheme type for \a eclass, checked for all eclass
 * scheme types that a scheme can hold.
 * \param [in] a, b     The schemes.
 * \param [in] eclass   The eclass.
 * \return True if for every eclass scheme type either both or none hold it.
 */
template <typename... TSchemes>
static bool
same_eclass_scheme_type (const t8_scheme *a, const t8_scheme *b, const t8_eclass_t eclass,
                         std::type_identity<std::variant<TSchemes...>>)
{
  return ((a->check_eclass_scheme_type<TSchemes> (eclass) == b->check_eclass_scheme_type<TSchemes> (eclass)) && ...);
}

/** Test that the schemes of t8_scheme_new<t8_default_collection>, <t8_standalone_collection> and
 * <t8_subelement_collection> hold the same eclass scheme types as those of t8_scheme_new_default, _standalone and
 * _subelement, for every eclass and all 14 eclass scheme types. Catches a collection that drifts from the standard
 * constructor, which is still built by the scheme builder.
 */
TEST (gtest_scheme_collection, collections_match_standard_constructors)
{
  const t8_scheme *standard[3] = { t8_scheme_new_default (), t8_scheme_new_standalone (), t8_scheme_new_subelement () };
  const t8_scheme *from_collection[3]
    = { t8_scheme_new<t8_default_collection> (), t8_scheme_new<t8_standalone_collection> (),
        t8_scheme_new<t8_subelement_collection> () };
  for (int icollection = 0; icollection < 3; ++icollection) {
    ASSERT_EQ (standard[icollection]->get_num_eclass_schemes (),
               from_collection[icollection]->get_num_eclass_schemes ());
    for (int ieclass = T8_ECLASS_ZERO; ieclass < T8_ECLASS_COUNT; ++ieclass) {
      EXPECT_TRUE (same_eclass_scheme_type (standard[icollection], from_collection[icollection],
                                            static_cast<t8_eclass_t> (ieclass),
                                            std::type_identity<t8_scheme::scheme_var> {}))
        << collection_names[icollection] << " " << t8_eclass_to_string[ieclass];
    }
    standard[icollection]->unref ();
    from_collection[icollection]->unref ();
  }
}

/** Test that the schemes of the three standard constructors and a scheme of the scheme builder have no collection
 * index, until the constructors are switched to t8_scheme_new.
 */
TEST (gtest_scheme_collection, standard_schemes_have_no_collection_index)
{
  for (int icollection = 0; icollection < 3; ++icollection) {
    const t8_scheme *scheme = create_collection (icollection);
    EXPECT_FALSE (scheme->has_collection_index ()) << collection_names[icollection];
    scheme->unref ();
  }

  t8_scheme_builder builder;
  builder.add_eclass_scheme<t8_default_scheme_vertex> ();
  builder.add_eclass_scheme<t8_default_scheme_line> ();
  builder.add_eclass_scheme<t8_default_scheme_quad> ();
  builder.add_eclass_scheme<t8_default_scheme_tri> ();
  builder.add_eclass_scheme<t8_default_scheme_hex> ();
  builder.add_eclass_scheme<t8_default_scheme_tet> ();
  builder.add_eclass_scheme<t8_default_scheme_prism> ();
  builder.add_eclass_scheme<t8_default_scheme_pyramid> ();
  const t8_scheme *built = builder.build_scheme ();
  EXPECT_FALSE (built->has_collection_index ());
  built->unref ();
}

/** Create a uniform forest on the full hybrid cmesh (hexahedron, pyramid, prism and tetrahedron).
 * \param [in] scheme The scheme. The forest takes ownership of this reference.
 * \param [in] level  The uniform refinement level.
 * \return The forest.
 */
static t8_forest_t
new_hybrid_forest (const t8_scheme *scheme, const int level)
{
  t8_cmesh_t cmesh;
  t8_cmesh_init (&cmesh);
  t8_cmesh_new_full_hybrid (cmesh, sc_MPI_COMM_WORLD);
  return t8_forest_new_uniform (cmesh, scheme, level, 0, sc_MPI_COMM_WORLD);
}

/** Test that a uniform forest on a scheme of t8_scheme_new<TScheme> has the same number of leaves, and for every leaf
 * the same tree, level and linear id, as a uniform forest on the scheme of the standard constructor. The test covers
 * the default and the standalone collection on a cmesh of all 3D eclasses at level 2. It shows that a scheme of
 * t8_scheme_new is a complete scheme for the type-erased forest code.
 */
TEST (gtest_scheme_collection, forest_equivalence)
{
  const int level = 2;
  for (int icollection = 0; icollection < 2; ++icollection) {
    const t8_scheme *standard = create_collection (icollection);
    const t8_scheme *from_collection
      = icollection == 0 ? t8_scheme_new<t8_default_collection> () : t8_scheme_new<t8_standalone_collection> ();
    t8_forest_t forest_standard = new_hybrid_forest (standard, level);
    t8_forest_t forest_collection = new_hybrid_forest (from_collection, level);

    ASSERT_EQ (t8_forest_get_local_num_leaf_elements (forest_standard),
               t8_forest_get_local_num_leaf_elements (forest_collection));
    ASSERT_EQ (t8_forest_get_num_local_trees (forest_standard), t8_forest_get_num_local_trees (forest_collection));
    const t8_scheme *scheme_standard = t8_forest_get_scheme (forest_standard);
    const t8_scheme *scheme_collection = t8_forest_get_scheme (forest_collection);
    for (t8_locidx_t itree = 0; itree < t8_forest_get_num_local_trees (forest_standard); ++itree) {
      const t8_eclass_t tree_class = t8_forest_get_tree_class (forest_standard, itree);
      ASSERT_EQ (t8_forest_get_tree_num_leaf_elements (forest_standard, itree),
                 t8_forest_get_tree_num_leaf_elements (forest_collection, itree));
      for (t8_locidx_t ileaf = 0; ileaf < t8_forest_get_tree_num_leaf_elements (forest_standard, itree); ++ileaf) {
        const t8_element_t *leaf_standard = t8_forest_get_leaf_element_in_tree (forest_standard, itree, ileaf);
        const t8_element_t *leaf_collection = t8_forest_get_leaf_element_in_tree (forest_collection, itree, ileaf);
        const int leaf_level = scheme_standard->element_get_level (tree_class, leaf_standard);
        ASSERT_EQ (leaf_level, scheme_collection->element_get_level (tree_class, leaf_collection));
        EXPECT_EQ (scheme_standard->element_get_linear_id (tree_class, leaf_standard, leaf_level),
                   scheme_collection->element_get_linear_id (tree_class, leaf_collection, leaf_level));
      }
    }
    t8_forest_unref (&forest_standard);
    t8_forest_unref (&forest_collection);
  }
}

/** Death test suite for the collection index. Runs only in the serial test executable. */
class gtest_scheme_collection_DeathTest: public t8_gtest_serial_death_test {};

/** Test that get_collection_index aborts for a scheme of a standard constructor, which has no collection index. The
 * abort is an SC_CHECK_ABORT and happens in Debug and Release builds.
 */
TEST_F (gtest_scheme_collection_DeathTest, get_collection_index_aborts_without_index)
{
  EXPECT_DEATH (
    {
      const t8_scheme *scheme = t8_scheme_new_default ();
      scheme->get_collection_index ();
    },
    "");
}
