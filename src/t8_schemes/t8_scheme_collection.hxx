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

/** \file t8_scheme_collection.hxx
 * Compile-time scheme collections: Which eclass scheme a scheme uses for which eclass is a type, so that code can
 * select the eclass scheme of an element at compile time. The header defines the requirements on eclass schemes and
 * collections, the three collections of t8code and the list of the collections that t8code is compiled for.
 * \note This header must not include t8_scheme.hxx, t8_default.hxx, t8_standalone.hxx or t8_subelement.hxx, since
 * these include it.
 */

#ifndef T8_SCHEME_COLLECTION_HXX
#define T8_SCHEME_COLLECTION_HXX

#include <array>
#include <concepts>
#include <cstddef>
#include <tuple>
#include <type_traits>
#include <utility>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_schemes/t8_default/t8_default_vertex/t8_default_vertex.hxx>
#include <t8_schemes/t8_default/t8_default_line/t8_default_line.hxx>
#include <t8_schemes/t8_default/t8_default_quad/t8_default_quad.hxx>
#include <t8_schemes/t8_default/t8_default_hex/t8_default_hex.hxx>
#include <t8_schemes/t8_default/t8_default_tri/t8_default_tri.hxx>
#include <t8_schemes/t8_default/t8_default_tet/t8_default_tet.hxx>
#include <t8_schemes/t8_default/t8_default_prism/t8_default_prism.hxx>
#include <t8_schemes/t8_default/t8_default_pyramid/t8_default_pyramid.hxx>
#include <t8_schemes/t8_standalone/t8_standalone_implementation.hxx>
#include <t8_schemes/t8_subelement/specializations/t8_scheme_hanging_nodes_quads.hxx>
#include <t8_schemes/t8_subelement/specializations/t8_scheme_hanging_nodes_tri.hxx>
#include <t8_schemes/t8_subelement/t8_subelement_scheme.hxx>

struct t8_scheme;

/** Requirements on an eclass scheme that is used in a \ref t8_scheme_collection.
 * It has an \a element_type that satisfies \ref T8ElementValue, it can be created by `TEclassScheme {}`, and its
 * eclass, element size, maximum level and maximum number of children are constant expressions. It provides a static
 * constexpr function `root ()` that returns the root element, and its element size equals the size of the element type.
 * \tparam TEclassScheme The eclass scheme to check.
 */
template <typename TEclassScheme>
concept T8EclassScheme
  = T8ElementValue<typename TEclassScheme::element_type> && t8_is_brace_constructible_v<TEclassScheme> && requires {
      typename std::integral_constant<t8_eclass_t, TEclassScheme::get_eclass ()>;
      typename std::integral_constant<std::size_t, TEclassScheme::get_element_size ()>;
      typename std::integral_constant<int, TEclassScheme::get_maxlevel ()>;
      typename std::integral_constant<int, TEclassScheme::get_max_num_children ()>;
      {
        TEclassScheme::root ()
      } -> std::same_as<typename TEclassScheme::element_type>;
    } && (TEclassScheme::get_element_size () == sizeof (typename TEclassScheme::element_type));

/** Check whether the eclass schemes \a TEclassSchemes are given in the order of the eclasses: The i-th scheme is the
 * scheme of the i-th eclass. The builder of schemes could not check this.
 * \tparam TEclassSchemes The eclass schemes.
 * \return True if the eclass of the i-th scheme is the i-th eclass for every i.
 */
template <typename... TEclassSchemes>
consteval bool
t8_eclass_schemes_are_in_eclass_order ()
{
  constexpr std::array<t8_eclass_t, sizeof...(TEclassSchemes)> eclasses { TEclassSchemes::get_eclass ()... };
  for (std::size_t ieclass = 0; ieclass < eclasses.size (); ++ieclass) {
    if (eclasses[ieclass] != static_cast<t8_eclass_t> (ieclass)) {
      return false;
    }
  }
  return true;
}

/** A scheme collection known at compile time: the eclass scheme for each eclass, in the order of the eclasses.
 * The number and the order of the eclass schemes is checked at compile time.
 * \tparam TEclassSchemes The eclass schemes, one for each eclass, in eclass order.
 */
template <T8EclassScheme... TEclassSchemes>
  requires (sizeof...(TEclassSchemes) == static_cast<std::size_t> (T8_ECLASS_COUNT)
            && t8_eclass_schemes_are_in_eclass_order<TEclassSchemes...> ())
struct t8_scheme_collection
{
  using eclass_schemes = std::tuple<TEclassSchemes...>; /**< The eclass schemes, indexed by eclass. */
};

/** Detects whether a type is a specialization of \ref t8_scheme_collection.
 * \tparam T The type to check.
 */
template <typename T>
struct t8_is_scheme_collection: std::false_type
{
};

/** Detects whether a type is a specialization of \ref t8_scheme_collection. This is the true case.
 * \tparam TEclassSchemes The eclass schemes of the collection.
 */
template <typename... TEclassSchemes>
struct t8_is_scheme_collection<t8_scheme_collection<TEclassSchemes...>>: std::true_type
{
};

/** A specialization of \ref t8_scheme_collection.
 * \tparam TScheme The type to check.
 */
template <typename TScheme>
concept T8SchemeCollection = t8_is_scheme_collection<TScheme>::value;

/** The eclass scheme that the collection \a TScheme uses for \a TEclass.
 * \tparam TScheme The scheme collection.
 * \tparam TEclass The eclass.
 */
template <T8SchemeCollection TScheme, t8_eclass_t TEclass>
using t8_eclass_scheme_of = std::tuple_element_t<static_cast<std::size_t> (TEclass), typename TScheme::eclass_schemes>;

/** The default collection: the schemes with the p4est and t8code default elements. It is the collection of
 * `t8_scheme_new_default ()`. */
using t8_default_collection
  = t8_scheme_collection<t8_default_scheme_vertex, t8_default_scheme_line, t8_default_scheme_quad,
                         t8_default_scheme_tri, t8_default_scheme_hex, t8_default_scheme_tet, t8_default_scheme_prism,
                         t8_default_scheme_pyramid>;

/** The standalone collection: standalone schemes for vertices, lines, quads and hexes, default schemes for the other
 * eclasses. It is the collection of `t8_scheme_new_standalone ()`. */
using t8_standalone_collection
  = t8_scheme_collection<t8_standalone_scheme<T8_ECLASS_VERTEX>, t8_standalone_scheme<T8_ECLASS_LINE>,
                         t8_standalone_scheme<T8_ECLASS_QUAD>, t8_default_scheme_tri,
                         t8_standalone_scheme<T8_ECLASS_HEX>, t8_default_scheme_tet, t8_default_scheme_prism,
                         t8_default_scheme_pyramid>;

/** The subelement collection: subelement schemes for quads and triangles, standalone schemes for vertices, lines and
 * hexes, default schemes for the other eclasses. It is the collection of `t8_scheme_new_subelement ()`. */
using t8_subelement_collection
  = t8_scheme_collection<t8_standalone_scheme<T8_ECLASS_VERTEX>, t8_standalone_scheme<T8_ECLASS_LINE>,
                         t8_subelem_scheme_hanging_nodes_quad, t8_subelem_scheme_hanging_nodes_tri,
                         t8_standalone_scheme<T8_ECLASS_HEX>, t8_default_scheme_tet, t8_default_scheme_prism,
                         t8_default_scheme_pyramid>;

/** The collections that t8code is compiled for. The position of a collection in this list is its index at run time.
 * Adding a collection here instantiates every typed unit for it. */
using t8_scheme_collections = std::tuple<t8_default_collection, t8_standalone_collection, t8_subelement_collection>;

/** The number of collections that t8code is compiled for. */
inline constexpr std::size_t t8_scheme_num_collections = std::tuple_size_v<t8_scheme_collections>;

/** Find the position of the type \a TFind in a tuple of types.
 * \tparam TFind The type to search.
 * \tparam TTypes The types of the tuple.
 * \return The position of the first occurrence of \a TFind, or the number of types if it does not occur.
 */
template <typename TFind, typename... TTypes>
consteval std::size_t
t8_position_in_tuple (std::type_identity<std::tuple<TTypes...>>)
{
  constexpr std::array<bool, sizeof...(TTypes)> is_same { std::is_same_v<TFind, TTypes>... };
  for (std::size_t itype = 0; itype < is_same.size (); ++itype) {
    if (is_same[itype]) {
      return itype;
    }
  }
  return sizeof...(TTypes);
}

/** The index of the collection \a TScheme in \ref t8_scheme_collections, or \ref t8_scheme_num_collections if the
 * collection is not listed there.
 * \tparam TScheme The type to look up.
 */
template <typename TScheme>
inline constexpr std::size_t t8_scheme_collection_index_v
  = t8_position_in_tuple<TScheme> (std::type_identity<t8_scheme_collections> {});

/** Check that every type of a tuple occurs only once in it.
 * \tparam TTypes The types of the tuple.
 * \return True if no type occurs twice.
 */
template <typename... TTypes>
consteval bool
t8_tuple_types_are_unique (std::type_identity<std::tuple<TTypes...>>)
{
  constexpr std::array<std::size_t, sizeof...(TTypes)> positions { t8_position_in_tuple<TTypes> (
    std::type_identity<std::tuple<TTypes...>> {})... };
  for (std::size_t itype = 0; itype < positions.size (); ++itype) {
    if (positions[itype] != itype) {
      return false;
    }
  }
  return true;
}

static_assert (t8_tuple_types_are_unique (std::type_identity<t8_scheme_collections> {}),
               "Every scheme collection may be listed only once in t8_scheme_collections.");

#endif /* !T8_SCHEME_COLLECTION_HXX */
