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

/** \file t8_gtest_element_buffer.cxx
 * Tests the element buffer t8_element_buffer and its helpers: The size and the alignment of the buffer against the
 * element types of all eclass schemes, the address helpers, and the load and store of typed elements.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_element/t8_element.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_element_semantic_fields.hxx>
#include <algorithm>
#include <array>
#include <cstring>
#include <variant>

/** The largest element size over all alternatives of a scheme variant.
 * \tparam TSchemes The eclass schemes.
 * \return The maximum of the sizes of the element types.
 */
template <typename... TSchemes>
static constexpr size_t
max_element_size (std::type_identity<std::variant<TSchemes...>>)
{
  return std::max ({ sizeof (typename TSchemes::element_type)... });
}

/** The largest element alignment over all alternatives of a scheme variant.
 * \tparam TSchemes The eclass schemes.
 * \return The maximum of the alignments of the element types.
 */
template <typename... TSchemes>
static constexpr size_t
max_element_alignment (std::type_identity<std::variant<TSchemes...>>)
{
  return std::max ({ alignof (typename TSchemes::element_type)... });
}

/** Test the size of the element buffer: It is T8_ELEMENT_BUFFER_SIZE = 24 bytes, the largest element over the 14
 * eclass schemes is exactly 24 bytes (so the buffer is not larger than necessary), and the alignment of every
 * element type is at most the alignment of the buffer.
 */
TEST (gtest_element_buffer, size_and_alignment)
{
  static_assert (T8_ELEMENT_BUFFER_SIZE == 24);
  static_assert (sizeof (t8_element_buffer) == 24);
  constexpr size_t max_size = max_element_size (std::type_identity<t8_scheme::scheme_var> {});
  constexpr size_t max_alignment = max_element_alignment (std::type_identity<t8_scheme::scheme_var> {});
  static_assert (max_size == sizeof (t8_element_buffer));
  static_assert (max_alignment <= alignof (t8_element_buffer));
  EXPECT_EQ (max_size, static_cast<size_t> (T8_ELEMENT_BUFFER_SIZE));
  EXPECT_LE (max_alignment, alignof (t8_element_buffer));
}

/** Test the address helpers: t8_element_buffer_get returns the address of the buffer for the const and the non-const
 * overload, and t8_element_buffer_pointers returns the address of every buffer of an array, which are one buffer size
 * apart.
 */
TEST (gtest_element_buffer, get_and_pointers_give_the_addresses)
{
  std::array<t8_element_buffer, 5> buffers;
  const std::array<t8_element_buffer, 5> &const_buffers = buffers;
  const std::array<t8_element_t *, 5> pointers = t8_element_buffer_pointers (buffers);
  for (size_t ibuffer = 0; ibuffer < buffers.size (); ++ibuffer) {
    EXPECT_EQ (static_cast<void *> (t8_element_buffer_get (buffers[ibuffer])), static_cast<void *> (&buffers[ibuffer]));
    EXPECT_EQ (static_cast<const void *> (t8_element_buffer_get (const_buffers[ibuffer])),
               static_cast<const void *> (&const_buffers[ibuffer]));
    EXPECT_EQ (pointers[ibuffer], t8_element_buffer_get (buffers[ibuffer]));
  }
  for (size_t ibuffer = 1; ibuffer < buffers.size (); ++ibuffer) {
    EXPECT_EQ (reinterpret_cast<const unsigned char *> (pointers[ibuffer])
                 - reinterpret_cast<const unsigned char *> (pointers[ibuffer - 1]),
               static_cast<std::ptrdiff_t> (sizeof (t8_element_buffer)));
  }
}

/** Test that for the 3 collections and all 8 eclasses, set_to_root on an unprepared buffer (filled with 0xFF) gives
 * the typed root () of the eclass scheme: equal as elements and with the same semantic fields. Then store the typed
 * root into a second unprepared buffer and load it again: the loaded element equals the root in the elements and the
 * semantic fields.
 */
TEST (gtest_element_buffer, root_in_unprepared_buffer_and_load_store)
{
  t8_test_for_each_collection ([] (auto collection) {
    using collection_type = typename decltype (collection)::type;
    const t8_scheme *scheme = t8_scheme_new<collection_type> ();
    t8_test_for_each_eclass ([scheme] (auto eclass) {
      constexpr t8_eclass_t eclass_value = decltype (eclass)::value;
      using eclass_scheme = t8_eclass_scheme_of<collection_type, eclass_value>;
      using element_type = typename eclass_scheme::element_type;
      const element_type root = eclass_scheme::root ();

      t8_element_buffer buffer;
      std::memset (&buffer, 0xFF, sizeof (buffer));
      scheme->set_to_root (eclass_value, t8_element_buffer_get (buffer));
      EXPECT_TRUE (scheme->element_is_equal (eclass_value, t8_element_handle (&root), t8_element_buffer_get (buffer)));
      EXPECT_EQ (t8_test_semantic_fields (t8_element_load<element_type> (t8_element_buffer_get (buffer))),
                 t8_test_semantic_fields (root));

      t8_element_buffer stored;
      std::memset (&stored, 0xFF, sizeof (stored));
      t8_element_store (t8_element_buffer_get (stored), root);
      const element_type loaded = t8_element_load<element_type> (t8_element_buffer_get (stored));
      EXPECT_TRUE (scheme->element_is_equal (eclass_value, t8_element_handle (&root), t8_element_handle (&loaded)));
      EXPECT_EQ (t8_test_semantic_fields (loaded), t8_test_semantic_fields (root));
    });
    scheme->unref ();
  });
}
