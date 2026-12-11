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

/** \file t8_gtest_element_semantic_fields.hxx
 * Helpers for the tests of the eclass schemes that read the semantic fields of typed and type-erased elements.
 * A semantic field is a field of an element that is not padding but is not part of the (level, coordinates, type)
 * of the geometric element either: the toplevel dimension of a quadrant, the pyramid type and switch level, and the
 * type and id of a subelement.
 */

#ifndef T8_GTEST_ELEMENT_SEMANTIC_FIELDS_HXX
#define T8_GTEST_ELEMENT_SEMANTIC_FIELDS_HXX

#include <array>
#include <type_traits>
#include <variant>
#include <p4est.h>
#include <p8est.h>
#include <t8.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_schemes/t8_subelement/t8_subelement_type.hxx>

/** Trait that is true if \a T is a \ref t8_subelement_element.
 * \tparam T The type to check.
 */
template <typename T>
struct t8_test_is_subelement_element: std::false_type
{
};

/** Specialization of \ref t8_test_is_subelement_element for subelements.
 * \tparam TUnderlying The underlying element type of the subelement.
 */
template <typename TUnderlying>
struct t8_test_is_subelement_element<t8_subelement_element<TUnderlying>>: std::true_type
{
};

/** Read the semantic fields of a typed element.
 * - p4est quadrant: the toplevel dimension (pad8) and 0.
 * - p8est quadrant: the toplevel dimension (pad8), but only in debug mode since it is only read by the debug
 *   element_is_valid; in release mode 0, and 0.
 * - pyramid: the type of the underlying tet and the switch_shape_at_level.
 * - subelement: the subelement type and the subelement id.
 * - everything else: 0 and 0.
 * \tparam T The element type.
 * \param [in] element The element.
 * \return             The two semantic values.
 */
template <typename T>
std::array<int, 2>
t8_test_semantic_fields ([[maybe_unused]] const T &element)
{
  if constexpr (std::is_same_v<T, p4est_quadrant_t>) {
    return { element.pad8, 0 };
  }
  else if constexpr (std::is_same_v<T, p8est_quadrant_t>) {
#if T8_ENABLE_DEBUG
    return { element.pad8, 0 };
#else
    return { 0, 0 };
#endif
  }
  else if constexpr (std::is_same_v<T, t8_dpyramid_t>) {
    return { element.pyramid.type, element.switch_shape_at_level };
  }
  else if constexpr (t8_test_is_subelement_element<T>::value) {
    return { element.subelement_type, element.subelement_id };
  }
  else {
    return { 0, 0 };
  }
}

/** Read the semantic fields of a type-erased element by looking up the eclass scheme type that \a scheme holds for
 * \a eclass.
 * \param [in] scheme  The scheme collection.
 * \param [in] eclass  The eclass of the element.
 * \param [in] element The element.
 * \return             The two semantic values, see the typed overload.
 */
inline std::array<int, 2>
t8_test_semantic_fields (const t8_scheme *scheme, const t8_eclass_t eclass, const t8_element_t *element)
{
  std::array<int, 2> fields = { 0, 0 };
  auto visit = [&]<typename TScheme> () {
    if (scheme->check_eclass_scheme_type<TScheme> (eclass)) {
      fields = t8_test_semantic_fields (*reinterpret_cast<const typename TScheme::element_type *> (element));
    }
  };
  [&]<typename... Ts> (const std::variant<Ts...> *) {
    (visit.template operator()<Ts> (), ...);
  }(static_cast<const t8_scheme::scheme_var *> (nullptr));
  return fields;
}

#endif /* !T8_GTEST_ELEMENT_SEMANTIC_FIELDS_HXX */
