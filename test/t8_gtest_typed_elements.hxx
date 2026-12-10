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

/** \file t8_gtest_typed_elements.hxx
 * Helpers for the tests of \ref t8_typed_element. They provide the list of all typed elements as a gtest type list,
 * test names, test levels, schemes and uniform elements, and a comparison of a typed element with a type-erased
 * element.
 */

#ifndef T8_GTEST_TYPED_ELEMENTS_HXX
#define T8_GTEST_TYPED_ELEMENTS_HXX

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_gtest_schemes.hxx>
#include <t8_gtest_element_semantic_fields.hxx>
#include <cstddef>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

/** Convert a sequence of pair numbers to a gtest type list of the typed elements of the pairs.
 * \tparam TSequence A `std::index_sequence`.
 */
template <typename TSequence>
struct t8_test_pairs_to_types;

/** Specialization of \ref t8_test_pairs_to_types for an index sequence.
 * \tparam TPairs The numbers of the pairs.
 */
template <std::size_t... TPairs>
struct t8_test_pairs_to_types<std::index_sequence<TPairs...>>
{
  using type = ::testing::Types<t8_scheme_pair_typed_element<TPairs>...>; /**< The testing types. */
};

/** All 24 typed elements (3 collections times 8 eclasses) as a gtest type list for typed tests. */
using all_typed_elements = t8_test_pairs_to_types<std::make_index_sequence<t8_scheme_num_pairs>>::type;

/** Name generator for typed tests over \ref all_typed_elements. It gives the name of the collection and of the eclass. */
struct t8_test_typed_element_names
{
  /** Get the name of a type of the type list.
   * \tparam T The typed element.
   * \return The name `<collection>_<eclass>`.
   */
  template <typename T>
  static std::string
  GetName (int)
  {
    return std::string (collection_names[t8_scheme_collection_index_v<typename T::scheme_type>]) + "_"
           + t8_eclass_to_string[T::eclass];
  }
};

/** The refinement level of the uniform elements in the tests of a typed element: It is chosen such that the tests
 * cover a few hundred elements at most: level 2 for vertices, 5 for lines, 3 for 2D eclasses and 2 for 3D eclasses.
 * \tparam T The typed element.
 * \return The level.
 */
template <typename T>
constexpr int
t8_test_typed_level ()
{
  constexpr int dimension = t8_eclass_to_dimension[T::eclass];
  return dimension == 0 ? 2 : dimension == 1 ? 5 : dimension == 2 ? 3 : 2;
}

/** Create the scheme for the tests of a typed element. It is the only way that typed tests create schemes: The scheme
 * of t8_scheme_new<TScheme> knows its collection index, which \ref t8_scheme::visit needs.
 * \tparam T The typed element.
 * \return A new scheme. The caller unrefs it.
 */
template <typename T>
const t8_scheme *
t8_test_new_typed_scheme ()
{
  return t8_scheme_new<typename T::scheme_type> ();
}

/** Create all elements of a level of the uniform refinement of the root, in the order of their linear ids. The
 * elements are written by the type-erased function set_linear_id of \a scheme, so that they do not depend on the
 * typed members that the tests check.
 * \tparam T The typed element.
 * \param [in] scheme The scheme, as created by \ref t8_test_new_typed_scheme.
 * \param [in] level  The level of the elements.
 * \return The elements.
 */
template <typename T>
std::vector<T>
t8_test_uniform_typed_elements (const t8_scheme *scheme, const int level)
{
  const T root = T::root ();
  const t8_linearidx_t num_elements = scheme->element_count_leaves (T::eclass, root.handle (), level);
  std::vector<T> elements;
  elements.reserve (num_elements);
  for (t8_linearidx_t id = 0; id < num_elements; ++id) {
    T element = T::root ();
    scheme->element_set_linear_id (T::eclass, element.handle (), level, id);
    elements.push_back (element);
  }
  return elements;
}

/** Create all elements of a level of the uniform refinement of the root, followed by all their children (elements of
 * the next level). The children are written by the type-erased function get_children of \a scheme.
 * \tparam T The typed element.
 * \param [in] scheme The scheme, as created by \ref t8_test_new_typed_scheme.
 * \param [in] level  The level of the first elements.
 * \return The elements of \a level in the order of their linear ids, then their children.
 */
template <typename T>
std::vector<T>
t8_test_uniform_typed_elements_with_children (const t8_scheme *scheme, const int level)
{
  std::vector<T> elements = t8_test_uniform_typed_elements<T> (scheme, level);
  const std::size_t num_uniform = elements.size ();
  for (std::size_t ielement = 0; ielement < num_uniform; ++ielement) {
    const int num_children = scheme->element_get_num_children (T::eclass, elements[ielement].handle ());
    std::vector<T> children (num_children, T::root ());
    std::vector<t8_element_t *> pointers (num_children);
    for (int ichild = 0; ichild < num_children; ++ichild) {
      pointers[ichild] = children[ichild].handle ();
    }
    scheme->element_get_children (T::eclass, elements[ielement].handle (), num_children, pointers.data ());
    elements.insert (elements.end (), children.begin (), children.end ());
  }
  return elements;
}

/** Expect that a typed element and a type-erased element are the same element: They are equal according to
 * element_is_equal of the scheme, have the same level and linear id, and have the same semantic fields. The comparison
 * is never bytewise, since the elements may differ in padding.
 * \tparam T The typed element.
 * \param [in] scheme The scheme.
 * \param [in] eclass The eclass of the elements.
 * \param [in] typed  The typed element.
 * \param [in] erased The type-erased element, an element of \a eclass of \a scheme.
 * \param [in] level  The level at which the linear ids are compared, at most the level of the elements.
 */
template <typename T>
void
t8_test_expect_same_element (const t8_scheme *scheme, const t8_eclass_t eclass, const T &typed,
                             const t8_element_t *erased, const int level)
{
  EXPECT_TRUE (scheme->element_is_equal (eclass, typed.handle (), erased));
  EXPECT_EQ (typed.get_level (), scheme->element_get_level (eclass, erased));
  EXPECT_EQ (typed.get_linear_id (level), scheme->element_get_linear_id (eclass, erased, level));
  EXPECT_EQ (t8_test_semantic_fields (typed.value), t8_test_semantic_fields (scheme, eclass, erased));
}

/** A vector of typed elements whose bytes are all set to a value, as the output span of a member that must not read or
 * need a prepared output (get_children, get_children_at_face).
 * \tparam T The typed element.
 * \param [in] count The number of elements.
 * \param [in] byte The value of every byte.
 * \return The vector.
 */
template <typename T>
std::vector<T>
t8_test_poisoned_typed_elements (const std::size_t count, const unsigned char byte)
{
  std::vector<T> elements (count, T::root ());
  if (count > 0) {
    std::memset (static_cast<void *> (elements.data ()), byte, count * sizeof (T));
  }
  return elements;
}

#endif /* !T8_GTEST_TYPED_ELEMENTS_HXX */
