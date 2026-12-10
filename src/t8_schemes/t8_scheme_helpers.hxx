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

/** \file t8_scheme_helpers.hxx
 * Provides helper functions for the easier implementation of schemes.
 */

#ifndef T8_SCHEME_HELPERS_HXX
#define T8_SCHEME_HELPERS_HXX

#include <t8_element/t8_element.h>
#include <t8_types/t8_crtp.hxx>
#include <t8_eclass/t8_eclass.h>
#include <array>
#include <cstddef>
#include <cstring>
#include <type_traits>

/** Requirements on the value type of an eclass scheme's elements: Elements are plain
 * data that can be copied bytewise, need no destruction and may be accessed through a
 * pointer to their first byte.
 * \tparam TElement The element type to check.
 */
template <typename TElement>
concept T8ElementValue = std::is_trivially_copyable_v<TElement> && std::is_trivially_destructible_v<TElement>
                         && std::is_standard_layout_v<TElement>;

/** Convert a pointer to a typed element to the type-erased element handle \ref t8_element_t.
 * \tparam TElement The element type, which must satisfy \ref T8ElementValue.
 * \param [in] element Pointer to an element.
 * \return The same address as a \ref t8_element_t pointer.
 */
template <T8ElementValue TElement>
  requires (!std::is_const_v<TElement>)
[[nodiscard]] inline t8_element_t *
t8_element_handle (TElement *element) noexcept
{
  return static_cast<t8_element_t *> (static_cast<void *> (element));
}

/** Convert a pointer to a const typed element to the type-erased const element handle.
 * \tparam TElement The element type, which must satisfy \ref T8ElementValue.
 * \param [in] element Pointer to a const element.
 * \return The same address as a const \ref t8_element_t pointer.
 */
template <T8ElementValue TElement>
[[nodiscard]] inline const t8_element_t *
t8_element_handle (const TElement *element) noexcept
{
  return static_cast<const t8_element_t *> (static_cast<const void *> (element));
}

/** Get the memory of an element buffer as a type-erased element. The element is not valid until a function of the
 * scheme has written one into it.
 * \param [in,out] buffer The buffer.
 * \return The address of \a buffer as a \ref t8_element_t pointer.
 */
[[nodiscard]] inline t8_element_t *
t8_element_buffer_get (t8_element_buffer &buffer) noexcept
{
  return static_cast<t8_element_t *> (static_cast<void *> (buffer.bytes));
}

/** Get the memory of a const element buffer as a const type-erased element.
 * \param [in] buffer The buffer.
 * \return The address of \a buffer as a const \ref t8_element_t pointer.
 */
[[nodiscard]] inline const t8_element_t *
t8_element_buffer_get (const t8_element_buffer &buffer) noexcept
{
  return static_cast<const t8_element_t *> (static_cast<const void *> (buffer.bytes));
}

/** Get the element pointers of an array of element buffers, for the type-erased functions that take an array of
 * element pointers, for example element_get_children. The array lives on the stack.
 * \tparam TNum The number of buffers.
 * \param [in,out] buffers The buffers.
 * \return An array with the address of every buffer as a \ref t8_element_t pointer.
 */
template <std::size_t TNum>
[[nodiscard]] inline std::array<t8_element_t *, TNum>
t8_element_buffer_pointers (std::array<t8_element_buffer, TNum> &buffers) noexcept
{
  std::array<t8_element_t *, TNum> pointers;
  for (std::size_t ibuffer = 0; ibuffer < TNum; ++ibuffer) {
    pointers[ibuffer] = t8_element_buffer_get (buffers[ibuffer]);
  }
  return pointers;
}

/** Read a typed element from the memory of a type-erased element. The memory must hold a valid element of the type
 * \a T, for example one that a function of the scheme has written.
 * \tparam T The element type, which must satisfy \ref T8ElementValue.
 * \param [in] element The type-erased element.
 * \return A copy of the element.
 */
template <T8ElementValue T>
[[nodiscard]] inline T
t8_element_load (const t8_element_t *element) noexcept
{
  T value;
  /* The cast to void * is for -Wclass-memaccess: T is trivially copyable, but may have default member initializers. */
  std::memcpy (static_cast<void *> (&value), element, sizeof (T));
  return value;
}

/** Write a typed element into the memory of a type-erased element, for example an element buffer. The memory must
 * have room for \a T.
 * \tparam T The element type, which must satisfy \ref T8ElementValue.
 * \param [in,out] element The type-erased element, which receives a copy of \a value.
 * \param [in] value The element to store.
 */
template <T8ElementValue T>
inline void
t8_element_store (t8_element_t *element, const T &value) noexcept
{
  std::memcpy (element, static_cast<const void *> (&value), sizeof (T));
}

/** Detect whether \a T can be constructed by value-initialization with braces, \a T {}.
 * This is the fallback, which is chosen if \a T {} is not a valid expression.
 * \tparam T The type to check.
 */
template <typename T>
constexpr std::false_type
t8_is_brace_constructible_impl (...)
{
  return {};
}

/** Detect whether \a T can be constructed by value-initialization with braces, \a T {}.
 * This overload is chosen if \a T {} is a valid expression.
 * \tparam T The type to check.
 */
template <typename T>
constexpr auto
t8_is_brace_constructible_impl (int) -> decltype (T {}, std::true_type {})
{
  return {};
}

/** True if \a T {} is a valid expression. Eclass schemes must satisfy this to be used as template parameters.
 * \note We do not use `requires { T {}; }` here, since GCC 13 evaluates it incorrectly in some cases.
 * \tparam T The type to check.
 */
template <typename T>
inline constexpr bool t8_is_brace_constructible_v = decltype (t8_is_brace_constructible_impl<T> (0))::value;

/** Check at compile time that \a T {} can be used in a constant expression.
 * The function is only valid to call (and compiles) if \a T has a constexpr default constructor.
 * \tparam T The type to check.
 * \return Always true.
 */
template <typename T>
consteval bool
t8_is_constexpr_brace_constructible ()
{
  [[maybe_unused]] constexpr T scheme {};
  return true;
}

/**
  * Class which provides helper functions and default implementations for different schemes.
  * Functions defined here are overridden by functions implemented in the schemes themselves.
  * \tparam TUnderlyingEclassScheme The scheme this helper class is adding functionality to.
  */
template <t8_eclass_t TEclass, class TUnderlyingEclassScheme>
struct t8_scheme_helpers: public t8_crtp_basic<TUnderlyingEclassScheme>
{
 protected:
  /**
   * Default constructor which is only accessible by derived classes.
   * This class cannot be constructed on its own. It holds no data.
   */
  constexpr t8_scheme_helpers () noexcept = default;

 public:
  /** Return the size of an element of this scheme in bytes.
   * \return The size of an element of the underlying eclass scheme's \a element_type.
   */
  static constexpr size_t
  get_element_size () noexcept
  {
    static_assert (T8ElementValue<typename TUnderlyingEclassScheme::element_type>,
                   "The element type of an eclass scheme must be trivially copyable, trivially destructible and "
                   "standard layout.");
    return sizeof (typename TUnderlyingEclassScheme::element_type);
  }

  /** Return the tree dimension of this scheme.
   * \return The tree dimension of this scheme.
   */
  static constexpr size_t
  get_dimension (void) noexcept
  {
    return t8_eclass_to_dimension[TEclass];
  }

  /** Return the tree class of this scheme.
   * \return The tree class of this scheme.
   */
  static constexpr t8_eclass_t
  get_eclass (void) noexcept
  {
    return TEclass;
  }

  /** Given a face of an element and a level coarser than (or equal to)
   * the element's level, return the face number
   * of the ancestor of the element that matches the element's face. Or return -1 if
   * no face of the ancestor matches the face.
   * \param [in]  element    The element.
   * \param [in]  ancestor_level A refinement level smaller than (or equal to) \a element's level.
   * \param [in]  face    Then number of a face of \a element.
   * \return              If \a face of \a element is a subface of a face of \a element's ancestor at level \a ancestor_level,
   *                      the face number of this face. Otherwise -1.
   * \note For the root element this function always returns \a face.
   */
  inline int
  element_face_get_ancestor_face (const t8_element_t *element, const int ancestor_level, const int face) const
  {
    const auto &underlying_impl = this->underlying ();  // Reference to the underlying scheme implementation

    const int element_level = underlying_impl.element_get_level (element);
    T8_ASSERT (element_level >= ancestor_level);
    if (element_level == ancestor_level) {
      // On the same level, the return value is the face itself
      return face;
    }
    // A temporary element on the stack, which stores the parents while moving up the refinement hierarchy.
    typename TUnderlyingEclassScheme::element_type parent_value;
    t8_element_t *const parent = t8_element_handle (&parent_value);
    underlying_impl.element_init (1, parent);
    // Pointer to a temporary element, that will move up the refinement hierarchy
    const t8_element_t *temp_element = element;
    int temp_face = face;
    for (int ilevel = element_level; ilevel > ancestor_level; --ilevel) {
      // Go one level up in the refinement hierarchy with the face
      temp_face = underlying_impl.element_face_get_parent_face (temp_element, temp_face);
      if (temp_face == -1) {
        // This face is not a subface of an ancestor face.
        break;
      }
      underlying_impl.element_get_parent (temp_element, parent);
      temp_element = parent;
    }
    underlying_impl.element_deinit (1, parent);
    return temp_face;
  }
};

#endif /* T8_SCHEME_HELPERS_HXX */
