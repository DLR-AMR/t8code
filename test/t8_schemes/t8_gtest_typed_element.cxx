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

/** \file t8_gtest_typed_element.cxx
 * Tests the core of \ref t8_typed_element and \ref t8_scheme::visit: The value properties and the sizes of all 24
 * typed elements, root and the bounds, the members for the level, the family and the linear id compared with the
 * type-erased functions of the scheme on the same elements, and the visit of all pairs of collection and eclass.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_builder.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_schemes/t8_standalone/t8_standalone.hxx>
#include <t8_schemes/t8_subelement/t8_subelement.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_typed_elements.hxx>
#include <algorithm>
#include <array>
#include <cstring>
#include <span>
#include <type_traits>
#include <vector>

/** Deduce the collection and the eclass of a typed element from a span of const typed elements.
 * \tparam TScheme The collection.
 * \tparam TEclass The eclass.
 * \return True if the deduced collection is the default collection.
 */
template <T8SchemeCollection TScheme, t8_eclass_t TEclass>
constexpr bool
deduced_collection_is_default (std::span<const t8_typed_element<TScheme, TEclass>>)
{
  return std::is_same_v<TScheme, t8_default_collection>;
}

/** Deduce the eclass of a typed element from a span of const typed elements.
 * \tparam TScheme The collection.
 * \tparam TEclass The eclass.
 * \return The deduced eclass.
 */
template <T8SchemeCollection TScheme, t8_eclass_t TEclass>
constexpr t8_eclass_t
deduced_eclass (std::span<const t8_typed_element<TScheme, TEclass>>)
{
  return TEclass;
}

/** Test that the default triangle in the default and in the standalone collection gives two distinct typed element
 * types with one value type, that the collection and the eclass are deduced from a span of const typed elements, and
 * that a typed element is trivially copyable and an aggregate that can be created by braces.
 */
TEST (gtest_typed_element, value_properties_and_deduction)
{
  using default_triangle = t8_typed_element<t8_default_collection, T8_ECLASS_TRIANGLE>;
  using standalone_triangle = t8_typed_element<t8_standalone_collection, T8_ECLASS_TRIANGLE>;
  static_assert (!std::is_same_v<default_triangle, standalone_triangle>);
  static_assert (std::is_same_v<default_triangle::value_type, standalone_triangle::value_type>);
  static_assert (std::is_same_v<default_triangle::eclass_scheme_type, standalone_triangle::eclass_scheme_type>);

  const std::array<default_triangle, 2> triangles { default_triangle::root (), default_triangle::root () };
  static_assert (deduced_collection_is_default (std::span<const default_triangle> {}));
  static_assert (deduced_eclass (std::span<const default_triangle> {}) == T8_ECLASS_TRIANGLE);
  EXPECT_TRUE (deduced_collection_is_default (std::span<const default_triangle> (triangles)));
  EXPECT_EQ (deduced_eclass (std::span<const standalone_triangle> {}), T8_ECLASS_TRIANGLE);

  static_assert (std::is_trivially_copyable_v<default_triangle>);
  static_assert (std::is_aggregate_v<default_triangle>);
  static_assert (std::is_standard_layout_v<default_triangle>);
  static_assert (std::is_trivially_destructible_v<default_triangle>);
  const default_triangle brace_constructed { default_triangle::value_type {} };
  EXPECT_EQ (sizeof (brace_constructed), sizeof (default_triangle::value_type));
}

/** Test the sizes of the typed elements of the 3 collections and 8 eclasses against the table of the design (the
 * sizes of the elements of the eclass schemes), that all are at most 24 bytes, and that none is larger than a
 * \ref t8_element_buffer.
 */
TEST (gtest_typed_element, sizes_match_the_design_table)
{
  /* The standalone vertex stores a std::array<int32_t, 0> and a level. The size of a zero-length std::array depends on
   * the standard library (1 byte with libstdc++, 4 bytes with libc++), so we compute it instead of hard-coding it. */
  struct standalone_vertex_layout
  {
    std::array<int32_t, 0> coords;
    uint8_t level;
  };
  constexpr size_t vertex_size = sizeof (standalone_vertex_layout);
  constexpr size_t expected_sizes[3][T8_ECLASS_COUNT] = { { 1, 8, 24, 12, 24, 16, 20, 20 },
                                                          { vertex_size, 8, 12, 12, 16, 16, 20, 20 },
                                                          { vertex_size, 8, 20, 20, 16, 16, 20, 20 } };
  size_t max_size = 0;
  t8_test_for_each_collection ([&] (auto collection) {
    using collection_type = typename decltype (collection)::type;
    t8_test_for_each_eclass ([&] (auto eclass) {
      constexpr t8_eclass_t eclass_value = decltype (eclass)::value;
      using typed_element = t8_typed_element<collection_type, eclass_value>;
      const size_t expected = expected_sizes[t8_scheme_collection_index_v<collection_type>][eclass_value];
      EXPECT_EQ (sizeof (typed_element), expected)
        << collection_names[t8_scheme_collection_index_v<collection_type>] << " " << t8_eclass_to_string[eclass_value];
      EXPECT_EQ (alignof (typed_element), alignof (typename typed_element::value_type));
      EXPECT_LE (sizeof (typed_element), sizeof (t8_element_buffer));
      max_size = std::max (max_size, sizeof (typed_element));
    });
  });
  EXPECT_EQ (max_size, 24u);
}

/** Fixture for typed tests over all 24 typed elements (3 collections times 8 eclasses). */
template <typename T>
class gtest_typed_element_pairs: public ::testing::Test {
 protected:
  /** Create the scheme of the collection of the typed element. */
  void
  SetUp () override
  {
    scheme = t8_test_new_typed_scheme<T> ();
  }

  /** Unref the scheme. */
  void
  TearDown () override
  {
    scheme->unref ();
  }

  const t8_scheme *scheme; /**< The scheme of the tests. */
};

TYPED_TEST_SUITE (gtest_typed_element_pairs, all_typed_elements, t8_test_typed_element_names);

/** Test that root () equals the root that the type-erased set_to_root writes into an unprepared buffer (filled with
 * 0xFF), including the semantic fields, and that the compile-time bounds max_level and max_num_children equal the
 * runtime values of the scheme.
 */
TYPED_TEST (gtest_typed_element_pairs, root_and_bounds_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  t8_element_buffer buffer;
  std::memset (&buffer, 0xFF, sizeof (buffer));
  this->scheme->set_to_root (eclass, t8_element_buffer_get (buffer));
  t8_test_expect_same_element (this->scheme, eclass, typed_element::root (), t8_element_buffer_get (buffer), 0);

  EXPECT_EQ (typed_element::max_level, this->scheme->get_maxlevel (eclass));
  EXPECT_EQ (typed_element::max_num_children, this->scheme->get_max_num_children (eclass));
  EXPECT_EQ (typed_element::root ().get_level (), 0);
}

/** Test that get_level, get_child_id, get_num_children, get_linear_id, from_linear_id and is_equal agree with the
 * type-erased functions on all elements of the uniform refinement of the root (see \ref t8_test_typed_level).
 */
TYPED_TEST (gtest_typed_element_pairs, level_id_and_equality_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  const int level = t8_test_typed_level<typed_element> ();
  const std::vector<typed_element> elements = t8_test_uniform_typed_elements<typed_element> (this->scheme, level);
  ASSERT_FALSE (elements.empty ());

  for (size_t ielement = 0; ielement < elements.size (); ++ielement) {
    const typed_element &element = elements[ielement];
    EXPECT_EQ (element.get_level (), level);
    EXPECT_EQ (element.get_child_id (), this->scheme->element_get_child_id (eclass, element.handle ()));
    EXPECT_EQ (element.get_num_children (), this->scheme->element_get_num_children (eclass, element.handle ()));
    EXPECT_EQ (element.get_linear_id (level), static_cast<t8_linearidx_t> (ielement));
    EXPECT_EQ (element.get_linear_id (level - 1),
               this->scheme->element_get_linear_id (eclass, element.handle (), level - 1));
    EXPECT_TRUE (element.is_equal (element));

    /* from_linear_id gives the same element as the type-erased set_linear_id. */
    const typed_element from_id = typed_element::from_linear_id (level, static_cast<t8_linearidx_t> (ielement));
    t8_test_expect_same_element (this->scheme, eclass, from_id, element.handle (), level);

    const size_t next = (ielement + 1) % elements.size ();
    EXPECT_EQ (element.is_equal (elements[next]),
               this->scheme->element_is_equal (eclass, element.handle (), elements[next].handle ()));
  }
}

/** Test that get_parent, get_child and get_nca agree with the type-erased functions on all elements of the uniform
 * refinement of the root: The erased results are written into element buffers.
 */
TYPED_TEST (gtest_typed_element_pairs, parent_child_and_nca_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  const int level = t8_test_typed_level<typed_element> ();
  const std::vector<typed_element> elements = t8_test_uniform_typed_elements<typed_element> (this->scheme, level);

  for (size_t ielement = 0; ielement < elements.size (); ++ielement) {
    const typed_element &element = elements[ielement];
    t8_element_buffer parent_buffer;
    std::memset (&parent_buffer, 0xFF, sizeof (parent_buffer));
    this->scheme->element_get_parent (eclass, element.handle (), t8_element_buffer_get (parent_buffer));
    t8_test_expect_same_element (this->scheme, eclass, element.get_parent (), t8_element_buffer_get (parent_buffer),
                                 level - 1);

    const int num_children = this->scheme->element_get_num_children (eclass, element.handle ());
    for (int ichild = 0; ichild < num_children; ++ichild) {
      t8_element_buffer child_buffer;
      std::memset (&child_buffer, 0xFF, sizeof (child_buffer));
      this->scheme->element_get_child (eclass, element.handle (), ichild, t8_element_buffer_get (child_buffer));
      t8_test_expect_same_element (this->scheme, eclass, element.get_child (ichild),
                                   t8_element_buffer_get (child_buffer), level + 1);
    }

    const typed_element &other = elements[(ielement + 3) % elements.size ()];
    t8_element_buffer nca_buffer;
    std::memset (&nca_buffer, 0xFF, sizeof (nca_buffer));
    this->scheme->element_get_nca (eclass, element.handle (), other.handle (), t8_element_buffer_get (nca_buffer));
    t8_test_expect_same_element (this->scheme, eclass, element.get_nca (other), t8_element_buffer_get (nca_buffer), 0);
  }
}

/** Test get_children and are_family against the type-erased functions on all elements of the uniform refinement of the
 * root: get_children into a separate span and in place (the element is the first element of the span), the children
 * form a family, and a family with two swapped children gives the same answer as the type-erased function.
 */
TYPED_TEST (gtest_typed_element_pairs, children_and_family_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  const int level = t8_test_typed_level<typed_element> () - 1;
  const std::vector<typed_element> elements = t8_test_uniform_typed_elements<typed_element> (this->scheme, level);

  for (const typed_element &element : elements) {
    const int num_children = this->scheme->element_get_num_children (eclass, element.handle ());
    std::array<t8_element_buffer, typed_element::max_num_children> buffers;
    std::array<t8_element_t *, typed_element::max_num_children> pointers = t8_element_buffer_pointers (buffers);
    for (t8_element_buffer &buffer : buffers) {
      std::memset (&buffer, 0xFF, sizeof (buffer));
    }
    this->scheme->element_get_children (eclass, element.handle (), num_children, pointers.data ());

    /* Into a separate span, whose bytes are all set: the output is not read and needs no preparation. */
    std::vector<typed_element> children = t8_test_poisoned_typed_elements<typed_element> (num_children, 0xFF);
    element.get_children (children);
    /* In place: the element is the first entry of the span. */
    std::vector<typed_element> in_place = t8_test_poisoned_typed_elements<typed_element> (num_children, 0x5A);
    in_place[0] = element;
    in_place[0].get_children (in_place);
    for (int ichild = 0; ichild < num_children; ++ichild) {
      t8_test_expect_same_element (this->scheme, eclass, children[ichild], pointers[ichild], level + 1);
      t8_test_expect_same_element (this->scheme, eclass, in_place[ichild], pointers[ichild], level + 1);
    }

    /* Family: the children of an element form a family, a family with two swapped children is compared with the
     * type-erased answer. */
    const std::vector<const t8_element_t *> erased_family (pointers.begin (), pointers.begin () + num_children);
    EXPECT_TRUE (typed_element::are_family (children));
    EXPECT_TRUE (this->scheme->elements_are_family (eclass, erased_family.data ()));
    if (num_children > 1) {
      std::vector<typed_element> swapped = children;
      std::swap (swapped[0], swapped[1]);
      std::vector<const t8_element_t *> erased_swapped = erased_family;
      std::swap (erased_swapped[0], erased_swapped[1]);
      EXPECT_EQ (typed_element::are_family (swapped),
                 this->scheme->elements_are_family (eclass, erased_swapped.data ()));
    }
  }
}

/** Test get_num_children and get_children with the subelement type for the eclass schemes that have subelements: For
 * all valid subelement types of the root, the typed functions give the same number of children and the same children
 * as the type-erased functions. For other eclass schemes the test checks nothing.
 */
TYPED_TEST (gtest_typed_element_pairs, subelement_children_with_type_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  if constexpr (requires { typed_element::eclass_scheme_type::subelement_get_number_of_valid_types (); }) {
    const typed_element root = typed_element::root ();
    const int num_types = typed_element::eclass_scheme_type::subelement_get_number_of_valid_types ();
    for (int type = 1; type <= num_types; ++type) {
      const int num_children = root.get_num_children (type);
      EXPECT_EQ (num_children, this->scheme->element_get_num_children (eclass, root.handle (), type));
      ASSERT_LE (num_children, typed_element::max_num_children);

      std::array<t8_element_buffer, typed_element::max_num_children> buffers;
      std::array<t8_element_t *, typed_element::max_num_children> pointers = t8_element_buffer_pointers (buffers);
      for (t8_element_buffer &buffer : buffers) {
        std::memset (&buffer, 0xFF, sizeof (buffer));
      }
      this->scheme->element_get_children (eclass, root.handle (), num_children, pointers.data (), type);
      std::vector<typed_element> children = t8_test_poisoned_typed_elements<typed_element> (num_children, 0xFF);
      root.get_children (children, type);
      for (int ichild = 0; ichild < num_children; ++ichild) {
        t8_test_expect_same_element (this->scheme, eclass, children[ichild], pointers[ichild], 1);
      }
    }
  }
  else {
    GTEST_SKIP () << "This eclass scheme has no subelement types.";
  }
}

/** Test \ref t8_scheme::visit with a capturing visitor on a scheme of t8_scheme_new for every collection and every
 * eclass: The visitor is called exactly once for every pair, with the typed element of the collection and the eclass
 * of the call, and the result of the visitor is returned by visit.
 */
TEST (gtest_typed_element, visit_calls_every_pair_once_with_the_right_type)
{
  std::array<int, t8_scheme_num_pairs> num_calls {};
  t8_test_for_each_collection ([&] (auto collection) {
    using collection_type = typename decltype (collection)::type;
    const t8_scheme *scheme = t8_scheme_new<collection_type> ();
    for (int ieclass = T8_ECLASS_ZERO; ieclass < T8_ECLASS_COUNT; ++ieclass) {
      const int result = scheme->visit (static_cast<t8_eclass_t> (ieclass), [&] (auto type) {
        using typed_element = typename decltype (type)::type;
        EXPECT_TRUE ((std::is_same_v<typename typed_element::scheme_type, collection_type>) );
        EXPECT_EQ (typed_element::eclass, static_cast<t8_eclass_t> (ieclass));
        const size_t pair = t8_scheme_collection_index_v<collection_type> * T8_ECLASS_COUNT + typed_element::eclass;
        ++num_calls[pair];
        return 17 + static_cast<int> (pair);
      });
      EXPECT_EQ (result,
                 17 + static_cast<int> (t8_scheme_collection_index_v<collection_type> * T8_ECLASS_COUNT + ieclass));
    }
    scheme->unref ();
  });
  for (size_t ipair = 0; ipair < t8_scheme_num_pairs; ++ipair) {
    EXPECT_EQ (num_calls[ipair], 1) << "pair " << ipair;
  }
}

/** Test that typed code that runs inside \ref t8_scheme::visit agrees with the type-erased calls on the same scheme:
 * For the uniform elements of every pair, the typed parent, the typed children and the typed linear id are the same
 * elements and numbers as those of the type-erased functions of the scheme that called visit.
 */
TEST (gtest_typed_element, typed_code_inside_visit_matches_the_scheme)
{
  t8_test_for_each_collection ([&] (auto collection) {
    using collection_type = typename decltype (collection)::type;
    const t8_scheme *scheme = t8_scheme_new<collection_type> ();
    for (int ieclass = T8_ECLASS_ZERO; ieclass < T8_ECLASS_COUNT; ++ieclass) {
      const t8_eclass_t eclass = static_cast<t8_eclass_t> (ieclass);
      scheme->visit (eclass, [&] (auto type) {
        using typed_element = typename decltype (type)::type;
        const int level = t8_test_typed_level<typed_element> ();
        const std::vector<typed_element> elements = t8_test_uniform_typed_elements<typed_element> (scheme, level);
        for (size_t ielement = 0; ielement < elements.size (); ++ielement) {
          const typed_element &element = elements[ielement];
          EXPECT_EQ (element.get_linear_id (level), static_cast<t8_linearidx_t> (ielement));
          t8_element_buffer parent_buffer;
          scheme->element_get_parent (eclass, element.handle (), t8_element_buffer_get (parent_buffer));
          t8_test_expect_same_element (scheme, eclass, element.get_parent (), t8_element_buffer_get (parent_buffer),
                                       level - 1);

          const int num_children = scheme->element_get_num_children (eclass, element.handle ());
          std::array<t8_element_buffer, typed_element::max_num_children> buffers;
          std::array<t8_element_t *, typed_element::max_num_children> pointers = t8_element_buffer_pointers (buffers);
          scheme->element_get_children (eclass, element.handle (), num_children, pointers.data ());
          std::vector<typed_element> children (num_children, typed_element::root ());
          element.get_children (children);
          for (int ichild = 0; ichild < num_children; ++ichild) {
            t8_test_expect_same_element (scheme, eclass, children[ichild], pointers[ichild], level + 1);
          }
        }
        return 0;
      });
    }
    scheme->unref ();
  });
}

/** Death test suite for the typed element. Runs only in the serial test executable. */
class gtest_typed_element_DeathTest: public t8_gtest_serial_death_test {};

/** Test that visit aborts for a scheme of the standard constructor t8_scheme_new_default, which has no collection
 * index. The abort happens in Debug and Release builds.
 */
TEST_F (gtest_typed_element_DeathTest, visit_aborts_for_standard_constructor_scheme)
{
  EXPECT_DEATH (
    {
      const t8_scheme *scheme = t8_scheme_new_default ();
      scheme->visit (T8_ECLASS_QUAD, [] (auto) { return 0; });
    },
    "");
}

/** Test that visit aborts for a scheme of the scheme builder, which has no collection index. The abort happens in Debug
 * and Release builds.
 */
TEST_F (gtest_typed_element_DeathTest, visit_aborts_for_builder_scheme)
{
  EXPECT_DEATH (
    {
      t8_scheme_builder builder;
      builder.add_eclass_scheme<t8_default_scheme_vertex> ();
      builder.add_eclass_scheme<t8_default_scheme_line> ();
      builder.add_eclass_scheme<t8_default_scheme_quad> ();
      builder.add_eclass_scheme<t8_default_scheme_tri> ();
      builder.add_eclass_scheme<t8_default_scheme_hex> ();
      builder.add_eclass_scheme<t8_default_scheme_tet> ();
      builder.add_eclass_scheme<t8_default_scheme_prism> ();
      builder.add_eclass_scheme<t8_default_scheme_pyramid> ();
      const t8_scheme *scheme = builder.build_scheme ();
      scheme->visit (T8_ECLASS_QUAD, [] (auto) { return 0; });
    },
    "");
}

#if T8_ENABLE_DEBUG
/** Call get_children of a quad with a span of 3 elements instead of 4. */
static void
get_children_with_too_small_span ()
{
  using quad = t8_typed_element<t8_default_collection, T8_ECLASS_QUAD>;
  std::array<quad, 3> too_few;
  too_few.fill (quad::root ());
  quad::root ().get_children (too_few);
}

/** Test that get_children aborts in a Debug build if the size of the span is not the number of children. */
TEST_F (gtest_typed_element_DeathTest, get_children_span_size_mismatch)
{
  EXPECT_DEATH (get_children_with_too_small_span (), "");
}
#endif
