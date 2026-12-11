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

/** \file t8_gtest_typed_element_mpi.cxx
 * Tests the batch MPI members of \ref t8_typed_element (MPI_Pack, MPI_Unpack and MPI_Pack_size) against the type-erased
 * functions of the scheme: The packed bytes and positions are the same, and a typed pack followed by a typed or a
 * type-erased unpack gives the elements back.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_typed_elements.hxx>
#include <cstring>
#include <span>
#include <vector>

/** Typed test fixture over all 24 typed elements: It holds the scheme of the collection. */
template <typename T>
class gtest_typed_element_mpi: public ::testing::Test {
 protected:
  /** Create the scheme. */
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

  /** The numbers of elements of the tests: none, one, around the chunk size of 64, and many chunks. */
  static constexpr size_t counts[6] = { 0, 1, 63, 64, 65, 1000 };

  const t8_scheme *scheme; /**< The scheme of the tests. */
};

TYPED_TEST_SUITE (gtest_typed_element_mpi, all_typed_elements, t8_test_typed_element_names);

/** Create \a count elements by repeating the uniform elements of the test level cyclically.
 * \tparam T The typed element.
 * \param [in] scheme The scheme.
 * \param [in] count  The number of elements.
 * \return The elements.
 */
template <typename T>
static std::vector<T>
make_elements (const t8_scheme *scheme, const size_t count)
{
  const std::vector<T> uniform = t8_test_uniform_typed_elements<T> (scheme, t8_test_typed_level<T> ());
  std::vector<T> elements;
  elements.reserve (count);
  for (size_t ielement = 0; ielement < count; ++ielement) {
    elements.push_back (uniform[ielement % uniform.size ()]);
  }
  return elements;
}

/** Test that MPI_Pack_size gives the value of the type-erased function and that MPI_Pack writes the same bytes and
 * ends at the same position as the type-erased function, for 0, 1, 63, 64, 65 and 1000 elements (below, at and above
 * the chunk size, and several chunks). The bytes are compared with memcmp of the packed buffers.
 */
TYPED_TEST (gtest_typed_element_mpi, pack_gives_the_same_bytes_as_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  for (const size_t count : this->counts) {
    const std::vector<typed_element> elements = make_elements<typed_element> (this->scheme, count);

    int erased_size = -1;
    this->scheme->element_MPI_Pack_size (eclass, static_cast<unsigned int> (count), sc_MPI_COMM_SELF, &erased_size);
    const int typed_size = typed_element::MPI_Pack_size (count, sc_MPI_COMM_SELF);
    EXPECT_EQ (typed_size, erased_size) << "count " << count;

    /* Type-erased pack with an array of pointers. */
    std::vector<unsigned char> erased_buffer (erased_size, 0xAB);
    std::vector<t8_element_t *> pointers (count);
    for (size_t ielement = 0; ielement < count; ++ielement) {
      pointers[ielement] = const_cast<t8_element_t *> (elements[ielement].handle ());
    }
    int erased_position = 0;
    this->scheme->element_MPI_Pack (eclass, pointers.data (), static_cast<unsigned int> (count), erased_buffer.data (),
                                    erased_size, &erased_position, sc_MPI_COMM_SELF);

    /* Typed batch pack. */
    std::vector<unsigned char> typed_buffer (erased_size, 0xAB);
    int typed_position = 0;
    typed_element::MPI_Pack (elements, typed_buffer.data (), typed_size, &typed_position, sc_MPI_COMM_SELF);
    ASSERT_EQ (typed_position, erased_position) << "count " << count;
    EXPECT_EQ (std::memcmp (typed_buffer.data (), erased_buffer.data (), erased_position), 0) << "count " << count;
  }
}

/** Test the round trip of the batch functions for 0, 1, 63, 64, 65 and 1000 elements: A typed pack followed by a typed
 * unpack into a span that is pre-filled with 0xFF gives the same elements (equal as elements and in the semantic
 * fields) and the same final position, and a typed pack followed by the type-erased unpack gives them as well.
 */
TYPED_TEST (gtest_typed_element_mpi, pack_unpack_round_trip)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  for (const size_t count : this->counts) {
    const std::vector<typed_element> elements = make_elements<typed_element> (this->scheme, count);
    const int size = typed_element::MPI_Pack_size (count, sc_MPI_COMM_SELF);
    std::vector<unsigned char> buffer (size);
    int pack_position = 0;
    typed_element::MPI_Pack (elements, buffer.data (), size, &pack_position, sc_MPI_COMM_SELF);

    /* Typed unpack into an unprepared span. */
    std::vector<typed_element> typed_out (count);
    if (count > 0) {
      std::memset (static_cast<void *> (typed_out.data ()), 0xFF, count * sizeof (typed_element));
    }
    int typed_position = 0;
    typed_element::MPI_Unpack (buffer.data (), size, &typed_position, typed_out, sc_MPI_COMM_SELF);
    EXPECT_EQ (typed_position, pack_position) << "count " << count;

    /* Type-erased unpack into unprepared elements. */
    std::vector<typed_element> erased_out (count);
    if (count > 0) {
      std::memset (static_cast<void *> (erased_out.data ()), 0xFF, count * sizeof (typed_element));
    }
    std::vector<t8_element_t *> pointers (count);
    for (size_t ielement = 0; ielement < count; ++ielement) {
      pointers[ielement] = erased_out[ielement].handle ();
    }
    int erased_position = 0;
    this->scheme->element_MPI_Unpack (eclass, buffer.data (), size, &erased_position, pointers.data (),
                                      static_cast<unsigned int> (count), sc_MPI_COMM_SELF);
    EXPECT_EQ (erased_position, pack_position) << "count " << count;

    for (size_t ielement = 0; ielement < count; ++ielement) {
      const int level = elements[ielement].get_level ();
      t8_test_expect_same_element (this->scheme, eclass, typed_out[ielement], elements[ielement].handle (), level);
      t8_test_expect_same_element (this->scheme, eclass, erased_out[ielement], elements[ielement].handle (), level);
    }
  }
}

/** Test that the typed unpack writes every field of the elements: The span is not prepared, all its bytes are set to a
 * pattern (0xFF, then 0x5A) before the unpack. For 0, 1, 63, 64, 65 and 1000 elements, every unpacked element has to
 * be equal to the leaf that was packed (as element, in the level, the linear id and in all semantic fields: the
 * toplevel dimension of quads, the type and switch level of pyramids, the type and id of subelements), has to be a
 * valid element in a Debug build, and the position has to be the one of the pack.
 */
TYPED_TEST (gtest_typed_element_mpi, unpack_into_a_poisoned_span_sets_all_fields)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  for (const unsigned char pattern : { static_cast<unsigned char> (0xFF), static_cast<unsigned char> (0x5A) }) {
    for (const size_t count : this->counts) {
      const std::vector<typed_element> elements = make_elements<typed_element> (this->scheme, count);
      const int size = typed_element::MPI_Pack_size (count, sc_MPI_COMM_SELF);
      std::vector<unsigned char> buffer (size);
      int pack_position = 0;
      typed_element::MPI_Pack (elements, buffer.data (), size, &pack_position, sc_MPI_COMM_SELF);

      /* The span holds the pattern in every byte, also in the padding. */
      std::vector<typed_element> out (count);
      if (count > 0) {
        std::memset (static_cast<void *> (out.data ()), pattern, count * sizeof (typed_element));
      }
      int position = 0;
      typed_element::MPI_Unpack (buffer.data (), size, &position, out, sc_MPI_COMM_SELF);
      EXPECT_EQ (position, pack_position) << "count " << count << " pattern " << static_cast<int> (pattern);

      for (size_t ielement = 0; ielement < count; ++ielement) {
        /* Equal element, level, linear id and semantic fields (the helper compares them all). */
        t8_test_expect_same_element (this->scheme, eclass, out[ielement], elements[ielement].handle (),
                                     elements[ielement].get_level ());
#if T8_ENABLE_DEBUG
        /* The element is valid in a Debug build. */
        EXPECT_TRUE (out[ielement].is_valid ()) << "element " << ielement << " pattern " << static_cast<int> (pattern);
#endif
      }
    }
  }
}
