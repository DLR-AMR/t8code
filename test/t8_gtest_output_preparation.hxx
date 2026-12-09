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

/** \file t8_gtest_output_preparation.hxx
 * Helpers for tests that check that the producers of the eclass schemes need no prepared outputs: A producer writes
 * every semantic field of its output itself, thus an output buffer filled with arbitrary bytes gives the same result
 * as an output that was prepared with set_to_root.
 */

#ifndef T8_GTEST_OUTPUT_PREPARATION_HXX
#define T8_GTEST_OUTPUT_PREPARATION_HXX

#include <array>
#include <cstring>
#include <functional>
#include <vector>
#include <gtest/gtest.h>
#include <t8_gtest_element_semantic_fields.hxx>
#include <t8_schemes/t8_scheme.hxx>

/** Storage for one element of any eclass scheme: Large enough and aligned for every element type. */
struct t8_test_element_buffer
{
  alignas (16) unsigned char bytes[64]; /**< The bytes of the element. */

  /** Get the buffer as a type-erased element.
   * \return The address of the buffer.
   */
  t8_element_t *
  handle () noexcept
  {
    return reinterpret_cast<t8_element_t *> (bytes);
  }

  /** Get the buffer as a const type-erased element.
   * \return The address of the buffer.
   */
  const t8_element_t *
  handle () const noexcept
  {
    return reinterpret_cast<const t8_element_t *> (bytes);
  }

  /** Set every byte of the buffer to the same value.
   * \param [in] value The value of the bytes.
   */
  void
  fill (const unsigned char value) noexcept
  {
    std::memset (bytes, value, sizeof (bytes));
  }
};

/** The operations that the tests need on the elements of one eclass: For typed elements they call the eclass scheme,
 * for type-erased elements the \ref t8_scheme.
 */
struct t8_test_element_ops
{
  /** Set an element to the root of its eclass. */
  std::function<void (t8_element_t *)> set_to_root;
  /** Read the semantic fields of an element, see \ref t8_test_semantic_fields. */
  std::function<std::array<int, 2> (const t8_element_t *)> semantic_fields;
  /** Compare two elements. */
  std::function<bool (const t8_element_t *, const t8_element_t *)> is_equal;
  /** Check the validity of an element. Only called in debug mode. */
  std::function<bool (const t8_element_t *)> is_valid;
};

/** Create the element operations for the elements of a typed eclass scheme.
 * \tparam TScheme The eclass scheme.
 * \param [in] scheme The eclass scheme. It must live as long as the returned operations are used.
 * \return The operations on the elements of \a scheme.
 */
template <typename TScheme>
t8_test_element_ops
t8_test_make_typed_ops (const TScheme &scheme)
{
  using element_type = typename TScheme::element_type;
  static_assert (sizeof (element_type) <= sizeof (t8_test_element_buffer::bytes) && alignof (element_type) <= 16,
                 "t8_test_element_buffer is too small or not aligned enough for this element type.");
  t8_test_element_ops ops;
  ops.set_to_root = [&scheme] (t8_element_t *element) { scheme.set_to_root (element); };
  ops.semantic_fields = [] (const t8_element_t *element) {
    return t8_test_semantic_fields (*reinterpret_cast<const element_type *> (element));
  };
  ops.is_equal = [&scheme] (const t8_element_t *a, const t8_element_t *b) {
    return static_cast<bool> (scheme.element_is_equal (a, b));
  };
  ops.is_valid = [&scheme] ([[maybe_unused]] const t8_element_t *element) {
#if T8_ENABLE_DEBUG
    return static_cast<bool> (scheme.element_is_valid (element));
#else
    return true;
#endif
  };
  return ops;
}

/** Create the element operations for the type-erased elements of one eclass of a scheme collection.
 * \param [in] scheme The scheme collection. It must live as long as the returned operations are used.
 * \param [in] eclass The eclass of the elements.
 * \return The operations on the elements of class \a eclass.
 */
inline t8_test_element_ops
t8_test_make_erased_ops (const t8_scheme *scheme, const t8_eclass_t eclass)
{
  t8_test_element_ops ops;
  ops.set_to_root = [scheme, eclass] (t8_element_t *element) { scheme->set_to_root (eclass, element); };
  ops.semantic_fields
    = [scheme, eclass] (const t8_element_t *element) { return t8_test_semantic_fields (scheme, eclass, element); };
  ops.is_equal = [scheme, eclass] (const t8_element_t *a, const t8_element_t *b) {
    return static_cast<bool> (scheme->element_is_equal (eclass, a, b));
  };
  ops.is_valid = [scheme, eclass] ([[maybe_unused]] const t8_element_t *element) {
#if T8_ENABLE_DEBUG
    return static_cast<bool> (scheme->element_is_valid (eclass, element));
#else
    return true;
#endif
  };
  return ops;
}

/** Expect that two elements have the same semantic fields and are equal.
 * \param [in] ops The operations on the eclass of the elements.
 * \param [in] a   The first element.
 * \param [in] b   The second element.
 */
inline void
t8_test_expect_same_element (const t8_test_element_ops &ops, const t8_element_t *a, const t8_element_t *b)
{
  EXPECT_EQ (ops.semantic_fields (a), ops.semantic_fields (b));
  EXPECT_TRUE (ops.is_equal (a, b));
}

/** Run a producer three times: once into outputs that are prepared by set_to_root, once into outputs with all bytes
 * 0x00 and once into outputs with all bytes 0xFF. Expect that the three runs return the same value and that the
 * outputs of the unprepared runs have the same semantic fields as the prepared outputs, are equal to them and (in
 * debug mode) are valid.
 * \param [in] ops           The operations on the eclass of the outputs.
 * \param [in] num_outputs   The number of outputs of the producer.
 * \param [in] produce       The producer: It writes its \a num_outputs outputs to the array it gets and returns an
 *                           integer (the return value of the producer or 0).
 * \param [in] outputs_depend_on_result If true, the outputs are only compared if the return value is not 0
 *                           (for example for face neighbors, whose output is undefined if they are outside the root).
 */
inline void
t8_test_no_output_preparation (const t8_test_element_ops &ops, const int num_outputs,
                               const std::function<int (t8_element_t **)> &produce,
                               const bool outputs_depend_on_result = false)
{
  /* Mode 0: prepared by set_to_root, mode 1: all bytes 0x00, mode 2: all bytes 0xFF. */
  const int num_modes = 3;
  std::array<std::vector<t8_test_element_buffer>, 3> buffers;
  std::array<int, 3> results;
  for (int mode = 0; mode < num_modes; ++mode) {
    buffers[mode].resize (num_outputs);
    std::vector<t8_element_t *> outputs;
    for (t8_test_element_buffer &buffer : buffers[mode]) {
      if (mode == 0) {
        buffer.fill (0x5A);
        ops.set_to_root (buffer.handle ());
      }
      else {
        buffer.fill (mode == 1 ? 0x00 : 0xFF);
      }
      outputs.push_back (buffer.handle ());
    }
    results[mode] = produce (outputs.data ());
  }
  EXPECT_EQ (results[1], results[0]) << "Return value with outputs of 0x00 bytes differs from prepared outputs.";
  EXPECT_EQ (results[2], results[0]) << "Return value with outputs of 0xFF bytes differs from prepared outputs.";
  if (outputs_depend_on_result && results[0] == 0) {
    return;
  }
  for (int iout = 0; iout < num_outputs; ++iout) {
    for (int mode = 1; mode < num_modes; ++mode) {
      SCOPED_TRACE (std::string ("output ") + std::to_string (iout)
                    + (mode == 1 ? " with 0x00 bytes" : " with 0xFF bytes"));
      const t8_element_t *prepared = buffers[0][iout].handle ();
      const t8_element_t *unprepared = buffers[mode][iout].handle ();
      EXPECT_EQ (ops.semantic_fields (unprepared), ops.semantic_fields (prepared));
      bool valid = true;
#if T8_ENABLE_DEBUG
      valid = ops.is_valid (unprepared);
      EXPECT_TRUE (valid);
#endif
      if (valid) {
        EXPECT_TRUE (ops.is_equal (unprepared, prepared));
      }
    }
  }
}

#endif /* !T8_GTEST_OUTPUT_PREPARATION_HXX */
