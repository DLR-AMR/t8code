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

/** \file t8_scheme_collection.hxx
 * Compile-time scheme collections: Which eclass scheme a scheme uses for which eclass is a type, so that code can
 * select the eclass scheme of an element at compile time. The header defines the requirements on eclass schemes and
 * collections, the three collections of t8code and the list of the collections that t8code is compiled for.
 * \note This header must not include t8_scheme.hxx, t8_default.hxx, t8_standalone.hxx or t8_subelement.hxx, since
 * these include it.
 */

#ifndef T8_SCHEME_COLLECTION_HXX
#define T8_SCHEME_COLLECTION_HXX

#include <algorithm>
#include <array>
#include <concepts>
#include <limits>
#include <cstddef>
#include <span>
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

/** Check whether the faces of an eclass can be of a given eclass, for example the faces of a prism are quads and
 * triangles.
 * \param [in] eclass The eclass of the element.
 * \param [in] face_eclass The eclass of a face.
 * \return True if at least one face of \a eclass is of the eclass \a face_eclass.
 */
constexpr bool
t8_eclass_has_face_eclass (const t8_eclass_t eclass, const t8_eclass_t face_eclass)
{
  for (int iface = 0; iface < t8_eclass_num_faces[eclass]; ++iface) {
    if (t8_eclass_face_types[eclass][iface] == face_eclass) {
      return true;
    }
  }
  return false;
}

/** The eclass scheme that writes and reads the faces of the elements of an eclass scheme, the native face scheme. It
 * is not always the eclass scheme of the face eclass in the collection: the default eclass schemes of a prism write
 * p4est quads, even if the collection has standalone quads, and the eclass schemes of the standalone family write
 * standalone elements. A typed face element is converted from the native face element to the element of the
 * collection with \ref t8_convert_face_element.
 * The member `type` of a specialization is the native face scheme.
 * \tparam TEclassScheme The eclass scheme of the element.
 * \tparam TFaceEclass The eclass of the face.
 */
template <typename TEclassScheme, t8_eclass_t TFaceEclass>
struct t8_native_face_scheme;

/** The faces of the default eclass schemes are elements of the default eclass schemes. */
template <typename TEclassScheme, t8_eclass_t TFaceEclass>
  requires std::is_base_of_v<t8_default_scheme_common<TEclassScheme::get_eclass (), TEclassScheme>, TEclassScheme>
struct t8_native_face_scheme<TEclassScheme, TFaceEclass>
{
  using type = t8_eclass_scheme_of<t8_default_collection, TFaceEclass>; /**< The native face scheme. */
};

/** The faces of the standalone eclass schemes are elements of the standalone eclass schemes. */
template <t8_eclass_t TEclass, t8_eclass_t TFaceEclass>
struct t8_native_face_scheme<t8_standalone_scheme<TEclass>, TFaceEclass>
{
  using type = t8_standalone_scheme<TFaceEclass>; /**< The native face scheme. */
};

/** The faces of the quadrilateral subelement scheme are those of its underlying scheme. */
template <t8_eclass_t TFaceEclass>
struct t8_native_face_scheme<t8_subelem_scheme_hanging_nodes_quad, TFaceEclass>:
  t8_native_face_scheme<typename t8_subelement_traits<t8_subelem_scheme_hanging_nodes_quad>::UnderlyingScheme,
                        TFaceEclass>
{
};

/** The faces of the triangular subelement scheme are those of its underlying scheme. */
template <t8_eclass_t TFaceEclass>
struct t8_native_face_scheme<t8_subelem_scheme_hanging_nodes_tri, TFaceEclass>:
  t8_native_face_scheme<typename t8_subelement_traits<t8_subelem_scheme_hanging_nodes_tri>::UnderlyingScheme,
                        TFaceEclass>
{
};

/** The native face scheme of an eclass scheme.
 * \tparam TEclassScheme The eclass scheme of the element.
 * \tparam TFaceEclass The eclass of the face.
 */
template <typename TEclassScheme, t8_eclass_t TFaceEclass>
using t8_native_face_scheme_t = typename t8_native_face_scheme<TEclassScheme, TFaceEclass>::type;

/** Trait that is true for the elements of a subelement scheme. */
template <typename TElement>
struct t8_is_subelement_element: std::false_type
{
};

/** Trait that is true for the elements of a subelement scheme. */
template <typename TUnderlyingElement>
struct t8_is_subelement_element<t8_subelement_element<TUnderlyingElement>>: std::true_type
{
};

/** Always false, for static assertions that depend on a template parameter. */
template <typename...>
inline constexpr bool t8_face_conversion_is_supported = false;

/** Convert a face element to the element of another eclass scheme for the same face. The conversions are the identity,
 * the conversion between the p4est quad and the standalone quad and between the default line and the standalone line
 * (same coordinates and level), and the wrapping into and unwrapping from a subelement (the type and id of the
 * subelement are 0). The result starts from the root of \a TToScheme, so that every field is set.
 * Any other pair does not compile.
 * \tparam TToScheme The eclass scheme of the result.
 * \tparam TFrom The type of the element to convert.
 * \param [in] from The element.
 * \return The element of \a TToScheme.
 */
template <T8EclassScheme TToScheme, typename TFrom>
[[nodiscard]] constexpr typename TToScheme::element_type
t8_convert_face_element (const TFrom &from)
{
  using to_type = typename TToScheme::element_type;
  if constexpr (std::is_same_v<TFrom, to_type>) {
    return from;
  }
  else if constexpr (t8_is_subelement_element<to_type>::value) {
    to_type result = TToScheme::root ();
    result.element = t8_convert_face_element<typename t8_subelement_traits<TToScheme>::UnderlyingScheme> (from);
    return result;
  }
  else if constexpr (t8_is_subelement_element<TFrom>::value) {
    return t8_convert_face_element<TToScheme> (from.element);
  }
  else if constexpr (std::is_same_v<to_type, t8_standalone_element<T8_ECLASS_QUAD>>
                     && std::is_same_v<TFrom, t8_pquad_t>) {
    to_type result = TToScheme::root ();
    result.coords[0] = from.x;
    result.coords[1] = from.y;
    result.level = static_cast<t8_element_level> (from.level);
    return result;
  }
  else if constexpr (std::is_same_v<to_type, t8_pquad_t>
                     && std::is_same_v<TFrom, t8_standalone_element<T8_ECLASS_QUAD>>) {
    to_type result = TToScheme::root ();
    result.x = from.coords[0];
    result.y = from.coords[1];
    result.level = static_cast<int8_t> (from.level);
    return result;
  }
  else if constexpr (std::is_same_v<to_type, t8_standalone_element<T8_ECLASS_LINE>>
                     && std::is_same_v<TFrom, t8_dline_t>) {
    to_type result = TToScheme::root ();
    result.coords[0] = from.x;
    result.level = static_cast<t8_element_level> (from.level);
    return result;
  }
  else if constexpr (std::is_same_v<to_type, t8_dline_t>
                     && std::is_same_v<TFrom, t8_standalone_element<T8_ECLASS_LINE>>) {
    to_type result = TToScheme::root ();
    result.x = from.coords[0];
    result.level = static_cast<int8_t> (from.level);
    return result;
  }
  else {
    static_assert (t8_face_conversion_is_supported<TToScheme, TFrom>, "No conversion between these face elements.");
  }
}

/** The result of a face neighbor computation inside the root tree: the neighbor element, the face of the neighbor
 * and whether the neighbor lies inside the root tree.
 * \tparam TElement The type of the neighbor.
 */
template <typename TElement>
struct t8_face_neighbor_result
{
  TElement neighbor; /**< The face neighbor. Arbitrary if it is not inside the root tree. */
  int neighbor_face; /**< The number of the face as seen from the neighbor. Arbitrary if the neighbor is not inside. */
  bool is_inside;    /**< True if the neighbor lies inside the root tree. */
};

/** The result of the extrusion of a face: the element of the root tree that has the face as a face, and the number of
 * that face of the element.
 * \tparam TElement The type of the element.
 */
template <typename TElement>
struct t8_extrude_result
{
  TElement element; /**< The element that has the face as a face and lies in the root tree. */
  int face;         /**< The number of the face of \a element that coincides with the extruded face. */
};

/** One element of the eclass \a TEclass in the scheme collection \a TScheme, as a value. Its only data member is the
 * element of the eclass scheme t8_eclass_scheme_of<TScheme, TEclass>. Size, alignment and bytes are therefore those of
 * the element of the eclass scheme, and arrays of it have the stride of the elements of the eclass. It is an
 * aggregate and trivially copyable: a byte copy is an element. The member functions call the eclass scheme directly,
 * without dispatch.
 * A result that is an element starts from \ref root (), so that every semantic field of it is set, and the eclass scheme
 * overwrites the fields that it computes.
 * \tparam TScheme The scheme collection.
 * \tparam TEclass The eclass of the element.
 */
template <T8SchemeCollection TScheme, t8_eclass_t TEclass>
struct t8_typed_element
{
  using scheme_type = TScheme;                                      /**< The collection. */
  using eclass_scheme_type = t8_eclass_scheme_of<TScheme, TEclass>; /**< The eclass scheme. */
  using value_type = typename eclass_scheme_type::element_type;     /**< The stored element. */

  static constexpr t8_eclass_t eclass = TEclass;                        /**< The eclass of the element. */
  static constexpr int max_level = eclass_scheme_type::get_maxlevel (); /**< Maximum level. */
  static constexpr int max_num_children
    = eclass_scheme_type::get_max_num_children (); /**< Maximum number of children. */

  value_type value; /**< The element. It is public, so that the type stays an aggregate. */

  /** The root element, with every semantic field set.
   * \return The root element of the eclass scheme.
   */
  [[nodiscard]] static constexpr t8_typed_element
  root () noexcept
  {
    return t8_typed_element { eclass_scheme_type::root () };
  }

  /** Get the element as a type-erased element, for the type-erased functions of \ref t8_scheme and the C interface.
   * \return The address of the element.
   */
  [[nodiscard]] t8_element_t *
  handle () noexcept
  {
    return t8_element_handle (&value);
  }

  /** Get the element as a const type-erased element, for the type-erased functions of \ref t8_scheme and the C
   * interface.
   * \return The address of the element.
   */
  [[nodiscard]] const t8_element_t *
  handle () const noexcept
  {
    return t8_element_handle (&value);
  }

  /** Get the refinement level of the element.
   * \return The level, 0 for the root.
   */
  [[nodiscard]] int
  get_level () const
  {
    return eclass_scheme_type {}.element_get_level (handle ());
  }

  /** Get the child id of the element, that is its position among the children of its parent.
   * \return The child id.
   */
  [[nodiscard]] int
  get_child_id () const
  {
    return eclass_scheme_type {}.element_get_child_id (handle ());
  }

  /** Get the number of children of the element if it is refined. Extra arguments, such as the subelement type, exist
   * only for eclass schemes that accept them.
   * \tparam TArgs The types of the extra arguments.
   * \param [in] args The extra arguments.
   * \return The number of children.
   */
  template <typename... TArgs>
    requires requires (const eclass_scheme_type &scheme, const t8_element_t *element, TArgs... args) {
      scheme.element_get_num_children (element, args...);
    }
  [[nodiscard]] int
  get_num_children (TArgs... args) const
  {
    return eclass_scheme_type {}.element_get_num_children (handle (), args...);
  }

  /** Get the linear id of the element at a level.
   * \param [in] level A level, at most the level of the element.
   * \return The linear id of the ancestor of the element at \a level (the element itself if \a level is its level).
   */
  [[nodiscard]] t8_linearidx_t
  get_linear_id (const int level) const
  {
    return eclass_scheme_type {}.element_get_linear_id (handle (), level);
  }

  /** Construct the element with a given linear id at a given level.
   * \param [in] level The level of the element.
   * \param [in] id The linear id, 0 <= \a id < the number of elements of \a level.
   * \return The element.
   */
  [[nodiscard]] static t8_typed_element
  from_linear_id (const int level, const t8_linearidx_t id)
  {
    t8_typed_element element = root ();
    eclass_scheme_type {}.element_set_linear_id (element.handle (), level, id);
    return element;
  }

  /** Check whether two elements are equal.
   * \param [in] other The other element.
   * \return True if the elements are equal.
   */
  [[nodiscard]] bool
  is_equal (const t8_typed_element &other) const
  {
    return eclass_scheme_type {}.element_is_equal (handle (), other.handle ());
  }

  /** Get the parent of the element.
   * \return The parent. The element must not be the root.
   */
  [[nodiscard]] t8_typed_element
  get_parent () const
  {
    t8_typed_element parent = root ();
    eclass_scheme_type {}.element_get_parent (handle (), parent.handle ());
    return parent;
  }

  /** Get a child of the element.
   * \param [in] child_id The id of the child, 0 <= \a child_id < number of children.
   * \return The child.
   */
  [[nodiscard]] t8_typed_element
  get_child (const int child_id) const
  {
    t8_typed_element child = root ();
    eclass_scheme_type {}.element_get_child (handle (), child_id, child.handle ());
    return child;
  }

  /** Write all children of the element into a span. The span may contain this element: it is copied before the span is
   * written, as with the type-erased function. Extra arguments, such as the subelement type, exist only for eclass
   * schemes that accept them.
   * \tparam TArgs The types of the extra arguments.
   * \param [out] children A span with room for exactly the children. On output all children, in order.
   * \param [in] args The extra arguments.
   */
  template <typename... TArgs>
    requires requires (const eclass_scheme_type &scheme, const t8_element_t *element, t8_element_t **children,
                       TArgs... args) { scheme.element_get_children (element, 1, children, args...); }
  void
  get_children (const std::span<t8_typed_element> children, TArgs... args) const
  {
    T8_ASSERT (children.size () == static_cast<std::size_t> (get_num_children (args...)));
    T8_ASSERT (children.size () <= static_cast<std::size_t> (max_num_children));
    const t8_typed_element self = *this;
    std::array<t8_element_t *, max_num_children> pointers;
    for (std::size_t ichild = 0; ichild < children.size (); ++ichild) {
      children[ichild] = root ();
      pointers[ichild] = children[ichild].handle ();
    }
    eclass_scheme_type {}.element_get_children (self.handle (), static_cast<int> (children.size ()), pointers.data (),
                                                args...);
  }

  /** Check whether elements form a family: the children of one parent, in the order of the children.
   * \param [in] family The elements. Their number must be the number of children of the parent, and at most
   *                    \ref max_num_children.
   * \return True if the elements form a family.
   */
  [[nodiscard]] static bool
  are_family (const std::span<const t8_typed_element> family)
  {
    T8_ASSERT (family.size () <= static_cast<std::size_t> (max_num_children));
    std::array<const t8_element_t *, max_num_children> pointers {};
    for (std::size_t ielement = 0; ielement < family.size (); ++ielement) {
      pointers[ielement] = family[ielement].handle ();
    }
    return eclass_scheme_type {}.elements_are_family (pointers.data ());
  }

  /** Get the nearest common ancestor of this element and another element: the element of highest level that has both as
   * descendants.
   * \param [in] other The other element.
   * \return The nearest common ancestor.
   */
  [[nodiscard]] t8_typed_element
  get_nca (const t8_typed_element &other) const
  {
    t8_typed_element nca = root ();
    eclass_scheme_type {}.element_get_nca (handle (), other.handle (), nca.handle ());
    return nca;
  }

  /** Compare two elements in the order of the space-filling curve.
   * \param [in] other The other element.
   * \return Negative if this element is smaller than \a other, zero if they are equal, positive if it is larger.
   */
  [[nodiscard]] int
  compare (const t8_typed_element &other) const
  {
    return eclass_scheme_type {}.element_compare (handle (), other.handle ());
  }

  /** Check whether the element can be refined, that is whether its level is below the maximum level.
   * \return True if the element is refinable.
   */
  [[nodiscard]] bool
  is_refinable () const
  {
    return eclass_scheme_type {}.element_is_refinable (handle ());
  }

  /** Get the number of siblings of the element, including itself.
   * \return The number of siblings.
   */
  [[nodiscard]] int
  get_num_siblings () const
  {
    return eclass_scheme_type {}.element_get_num_siblings (handle ());
  }

  /** Get the number of corners of the element.
   * \return The number of corners.
   */
  [[nodiscard]] int
  get_num_corners () const
  {
    return eclass_scheme_type {}.element_get_num_corners (handle ());
  }

  /** Get the number of faces of the element.
   * \return The number of faces.
   */
  [[nodiscard]] int
  get_num_faces () const
  {
    return eclass_scheme_type {}.element_get_num_faces (handle ());
  }

  /** Get the maximum number of faces of an element of the eclass of this element.
   * \return The maximum number of faces.
   */
  [[nodiscard]] int
  get_max_num_faces () const
  {
    return eclass_scheme_type {}.element_get_max_num_faces (handle ());
  }

  /** Get the number of children of the element that touch a face.
   * \param [in] face A face of the element.
   * \return The number of children at \a face.
   */
  [[nodiscard]] int
  get_num_face_children (const int face) const
  {
    return eclass_scheme_type {}.element_get_num_face_children (handle (), face);
  }

  /** Get a corner of a face of the element.
   * \param [in] face   A face of the element.
   * \param [in] corner A corner of \a face.
   * \return The corner of the element that is the corner number \a corner of \a face.
   */
  [[nodiscard]] int
  get_face_corner (const int face, const int corner) const
  {
    return eclass_scheme_type {}.element_get_face_corner (handle (), face, corner);
  }

  /** Get a face at a corner of the element.
   * \param [in] corner A corner of the element.
   * \param [in] face   The number of a face at \a corner.
   * \return The face of the element that is the face number \a face at \a corner.
   */
  [[nodiscard]] int
  get_corner_face (const int corner, const int face) const
  {
    return eclass_scheme_type {}.element_get_corner_face (handle (), corner, face);
  }

  /** Get the id of the ancestor of the element at a level among the children of its parent.
   * \param [in] level A level, at most the level of the element.
   * \return The child id of the ancestor of the element at \a level.
   */
  [[nodiscard]] int
  get_ancestor_id (const int level) const
  {
    return eclass_scheme_type {}.element_get_ancestor_id (handle (), level);
  }

  /** Check whether this element is an ancestor of another element.
   * \param [in] descendant The other element.
   * \return True if this element is an ancestor of \a descendant.
   */
  [[nodiscard]] bool
  is_ancestor (const t8_typed_element &descendant) const
  {
    return eclass_scheme_type {}.element_is_ancestor (handle (), descendant.handle ());
  }

  /** Get the shape of a face of the element.
   * \param [in] face A face of the element.
   * \return The shape of \a face.
   */
  [[nodiscard]] t8_element_shape_t
  get_face_shape (const int face) const
  {
    return eclass_scheme_type {}.element_get_face_shape (handle (), face);
  }

  /** Get the face of a child of the element that lies in a face of the element.
   * \param [in] face       A face of the element.
   * \param [in] face_child The number of the child at \a face, 0 <= \a face_child < number of face children.
   * \return The face number of the child that lies in \a face of the element.
   */
  [[nodiscard]] int
  face_get_child_face (const int face, const int face_child) const
  {
    return eclass_scheme_type {}.element_face_get_child_face (handle (), face, face_child);
  }

  /** Get the face of the parent of the element that contains a face of the element.
   * \param [in] face A face of the element.
   * \return The face number of the parent that contains \a face, or -1 if no face of the parent contains it.
   */
  [[nodiscard]] int
  face_get_parent_face (const int face) const
  {
    return eclass_scheme_type {}.element_face_get_parent_face (handle (), face);
  }

  /** Get the face of an ancestor of the element that contains a face of the element.
   * \param [in] ancestor_level A level, at most the level of the element.
   * \param [in] face           A face of the element.
   * \return The face number of the ancestor at \a ancestor_level that contains \a face, or -1 if no face contains it.
   */
  [[nodiscard]] int
  face_get_ancestor_face (const int ancestor_level, const int face) const
  {
    return eclass_scheme_type {}.element_face_get_ancestor_face (handle (), ancestor_level, face);
  }

  /** Get the face of the root tree that contains a face of the element.
   * \param [in] face A face of the element that lies on the boundary of the root tree.
   * \return The face number of the root tree, or -1 if \a face does not lie on the boundary of the root tree.
   */
  [[nodiscard]] int
  get_tree_face (const int face) const
  {
    return eclass_scheme_type {}.element_get_tree_face (handle (), face);
  }

  /** Check whether a face of the element lies on the boundary of the root tree.
   * \param [in] face A face of the element.
   * \return True if \a face lies on the boundary of the root tree.
   */
  [[nodiscard]] bool
  is_root_boundary (const int face) const
  {
    return eclass_scheme_type {}.element_is_root_boundary (handle (), face);
  }

  /** Get the shape of the element. For most schemes it is the shape of the eclass, pyramids can be tetrahedra.
   * \return The shape of the element.
   */
  [[nodiscard]] t8_element_shape_t
  get_shape () const
  {
    return eclass_scheme_type {}.element_get_shape (handle ());
  }

  /** Get the coordinates of a vertex of the element in the reference space of the tree.
   * \param [in] vertex A vertex of the element.
   * \param [out] coords An array with room for the coordinates, one value for each dimension of the tree.
   */
  void
  get_vertex_reference_coords (const int vertex, double *coords) const
  {
    eclass_scheme_type {}.element_get_vertex_reference_coords (handle (), vertex, coords);
  }

  /** Convert points in the reference space of the element to the reference space of the tree.
   * \param [in] ref_coords The coordinates of the points in the reference space of the element, with one value for
   *                        each dimension of the tree and point.
   * \param [in] num_coords The number of points.
   * \param [out] out_coords The coordinates of the points in the reference space of the tree.
   */
  void
  get_reference_coords (const double *ref_coords, const std::size_t num_coords, double *out_coords) const
  {
    eclass_scheme_type {}.element_get_reference_coords (handle (), ref_coords, num_coords, out_coords);
  }

  /** Count the leaves of a level that the element has if it is refined uniformly.
   * \param [in] level A level.
   * \return The number of descendants of the element at \a level, 0 if \a level is below the level of the element.
   */
  [[nodiscard]] t8_gloidx_t
  count_leaves (const int level) const
  {
    return eclass_scheme_type {}.element_count_leaves (handle (), level);
  }

  /** Write a human-readable description of the element into a string.
   * \param [out] debug_string The string to fill.
   * \param [in] string_size   The size of \a debug_string in bytes.
   */
  void
  to_string (char *debug_string, const int string_size) const
  {
    eclass_scheme_type {}.element_to_string (handle (), debug_string, string_size);
  }

  /** Get a sibling of the element, that is a child of the parent of the element.
   * \note Not every eclass scheme implements this function.
   * \param [in] sibling_id The child id of the sibling, 0 <= \a sibling_id < number of siblings.
   * \return The sibling.
   */
  [[nodiscard]] t8_typed_element
  get_sibling (const int sibling_id) const
  {
    t8_typed_element sibling = root ();
    eclass_scheme_type {}.element_get_sibling (handle (), sibling_id, sibling.handle ());
    return sibling;
  }

  /** Get the first descendant of the element at a level.
   * \param [in] level The level of the descendant, at least the level of the element.
   * \return The first descendant of the element at \a level along the space-filling curve.
   */
  [[nodiscard]] t8_typed_element
  get_first_descendant (const int level) const
  {
    t8_typed_element descendant = root ();
    eclass_scheme_type {}.element_get_first_descendant (handle (), descendant.handle (), level);
    return descendant;
  }

  /** Get the last descendant of the element at a level.
   * \param [in] level The level of the descendant, at least the level of the element.
   * \return The last descendant of the element at \a level along the space-filling curve.
   */
  [[nodiscard]] t8_typed_element
  get_last_descendant (const int level) const
  {
    t8_typed_element descendant = root ();
    eclass_scheme_type {}.element_get_last_descendant (handle (), descendant.handle (), level);
    return descendant;
  }

  /** Get the successor of the element on the same level along the space-filling curve.
   * \return The successor. The element must not be the last element of its level.
   */
  [[nodiscard]] t8_typed_element
  construct_successor () const
  {
    t8_typed_element successor = root ();
    eclass_scheme_type {}.element_construct_successor (handle (), successor.handle ());
    return successor;
  }

  /** Write the children of the element that touch a face into a span. The span may contain this element: it is copied
   * before the span is written.
   * \param [in] face A face of the element.
   * \param [out] children A span with room for exactly the children at \a face. On output these children.
   * \param [out] child_indices Empty, or a span of the same size as \a children. On output the child ids of the
   *                            children at \a face.
   */
  void
  get_children_at_face (const int face, const std::span<t8_typed_element> children,
                        const std::span<int> child_indices = {}) const
  {
    T8_ASSERT (children.size () == static_cast<std::size_t> (get_num_face_children (face)));
    T8_ASSERT (children.size () <= static_cast<std::size_t> (max_num_children));
    T8_ASSERT (child_indices.empty () || child_indices.size () == children.size ());
    const t8_typed_element self = *this;
    std::array<t8_element_t *, max_num_children> pointers;
    for (std::size_t ichild = 0; ichild < children.size (); ++ichild) {
      children[ichild] = root ();
      pointers[ichild] = children[ichild].handle ();
    }
    eclass_scheme_type {}.element_get_children_at_face (self.handle (), face, pointers.data (),
                                                        static_cast<int> (children.size ()),
                                                        child_indices.empty () ? nullptr : child_indices.data ());
  }

  /** Get the first descendant of the element at a level that touches a face of the element.
   * \param [in] face  A face of the element.
   * \param [in] level The level of the descendant, at least the level of the element.
   * \return The first descendant of the element at \a level that touches \a face.
   */
  [[nodiscard]] t8_typed_element
  get_first_descendant_face (const int face, const int level) const
  {
    t8_typed_element descendant = root ();
    eclass_scheme_type {}.element_get_first_descendant_face (handle (), face, descendant.handle (), level);
    return descendant;
  }

  /** Get the last descendant of the element at a level that touches a face of the element.
   * \param [in] face  A face of the element.
   * \param [in] level The level of the descendant, at least the level of the element.
   * \return The last descendant of the element at \a level that touches \a face.
   */
  [[nodiscard]] t8_typed_element
  get_last_descendant_face (const int face, const int level) const
  {
    t8_typed_element descendant = root ();
    eclass_scheme_type {}.element_get_last_descendant_face (handle (), face, descendant.handle (), level);
    return descendant;
  }

  /** Get the face neighbor of the element along a face if it lies inside the root tree.
   * \param [in] face A face of the element.
   * \return The neighbor, the face as seen from the neighbor, and whether the neighbor lies inside the root tree.
   */
  [[nodiscard]] t8_face_neighbor_result<t8_typed_element>
  get_face_neighbor_inside (const int face) const
  {
    t8_face_neighbor_result<t8_typed_element> result { root (), -1, false };
    result.is_inside = eclass_scheme_type {}.element_get_face_neighbor_inside (handle (), result.neighbor.handle (),
                                                                               face, &result.neighbor_face);
    return result;
  }

  /** Construct the boundary face of the element at a face as a typed element of the face eclass. The eclass scheme
   * writes the face in its native face element, which is converted to the element of the collection, see
   * \ref t8_convert_face_element. The face eclass has to occur among the faces of the eclass of the element: a
   * prism has quad and triangle faces. Use \ref visit_boundary_face if the face eclass is only known at run time.
   * \note The eclass scheme of the default tetrahedron only computes the boundary faces on the boundary of the root tree.
   * \tparam TFaceEclass The eclass of the face, the eclass of face number \a face.
   * \param [in] face A face of the element.
   * \return The boundary face of the element at \a face.
   */
  template <t8_eclass_t TFaceEclass>
    requires (t8_eclass_has_face_eclass (TEclass, TFaceEclass))
  [[nodiscard]] t8_typed_element<TScheme, TFaceEclass>
  get_boundary_face (const int face) const
  {
    using native_scheme = t8_native_face_scheme_t<eclass_scheme_type, TFaceEclass>;
    T8_ASSERT (0 <= face && face < t8_eclass_num_faces[TEclass]);
    T8_ASSERT (t8_eclass_face_types[TEclass][face] == TFaceEclass);
    typename native_scheme::element_type native_face = native_scheme::root ();
    eclass_scheme_type {}.element_get_boundary_face (handle (), face, t8_element_handle (&native_face), nullptr);
    const t8_typed_element<TScheme, TFaceEclass> boundary {
      t8_convert_face_element<t8_eclass_scheme_of<TScheme, TFaceEclass>> (native_face)
    };
    T8_ASSERT (boundary.is_valid ());
    return boundary;
  }

  /** Construct the boundary face of the element at a face and pass it to a function. The function is called with a
   * typed element of the eclass of the face, which is known at run time only: a quad or a triangle for a prism and a
   * pyramid, the one face eclass for all other eclasses. It has to return the same type for all of them.
   * \tparam TFunc The type of the function.
   * \param [in] face A face of the element.
   * \param [in] func A function that takes the boundary face as typed element.
   * \return The result of \a func.
   */
  template <typename TFunc>
    requires (TEclass != T8_ECLASS_VERTEX)
  decltype (auto)
  visit_boundary_face (const int face, TFunc &&func) const
  {
    T8_ASSERT (0 <= face && face < t8_eclass_num_faces[TEclass]);
    if constexpr (TEclass == T8_ECLASS_PRISM || TEclass == T8_ECLASS_PYRAMID) {
      if (t8_eclass_face_types[TEclass][face] == T8_ECLASS_QUAD) {
        return func (get_boundary_face<T8_ECLASS_QUAD> (face));
      }
      return func (get_boundary_face<T8_ECLASS_TRIANGLE> (face));
    }
    else {
      return func (get_boundary_face<static_cast<t8_eclass_t> (t8_eclass_face_types[TEclass][0])> (face));
    }
  }

  /** Given a boundary face inside a face of the root tree, construct the element of the root tree that has the face as
   * a face. The face is converted to the native face element of the eclass scheme.
   * \tparam TFaceEclass The eclass of the face.
   * \param [in] face A face element.
   * \param [in] root_face The number of the face of the root tree in which \a face lies.
   * \return The element and its face that coincides with \a face.
   */
  template <t8_eclass_t TFaceEclass>
    requires (t8_eclass_has_face_eclass (TEclass, TFaceEclass))
  [[nodiscard]] static t8_extrude_result<t8_typed_element>
  extrude_face (const t8_typed_element<TScheme, TFaceEclass> &face, const int root_face)
  {
    using native_scheme = t8_native_face_scheme_t<eclass_scheme_type, TFaceEclass>;
    T8_ASSERT (0 <= root_face && root_face < t8_eclass_num_faces[TEclass]);
    const typename native_scheme::element_type native_face = t8_convert_face_element<native_scheme> (face.value);
    t8_extrude_result<t8_typed_element> result { root (), -1 };
    result.face = eclass_scheme_type {}.element_extrude_face (t8_element_handle (&native_face),
                                                              result.element.handle (), root_face, nullptr);
    T8_ASSERT (result.element.is_valid ());
    return result;
  }

  /** Transform a face element into the coordinate system of the neighbor tree. The element is a face element.
   * The result starts as a copy of the element.
   * \param [in] orientation The orientation of the tree-tree connection, see t8_cmesh_set_join.
   * \param [in] sign Either 0 (both faces have opposite orientation) or 1 (both faces have the same orientation).
   * \param [in] is_smaller_face True if the element belongs to the smaller face. A face of a tree is smaller than a
   *                           face of another tree if the eclass of its tree is smaller, or if the eclasses are equal
   *                           and its face number is smaller.
   * \return The face element with respect to the coordinate system of the other tree.
   * \note Only for face elements, that is for eclasses of dimension 2 or less. Not implemented for the subelement
   *       schemes, which abort.
   */
  [[nodiscard]] t8_typed_element
  transform_face (const int orientation, const int sign, const bool is_smaller_face) const
    requires (t8_eclass_to_dimension[TEclass] <= 2)
  {
    t8_typed_element transformed = *this;
    eclass_scheme_type {}.element_transform_face (handle (), transformed.handle (), orientation, sign, is_smaller_face);
    return transformed;
  }

  /** The number of elements that the batch MPI functions pass to the eclass scheme at once. */
  static constexpr std::size_t mpi_chunk_size = 64;

  /** Pack elements into a buffer for an MPI message. The bytes are those of the type-erased function
   * element_MPI_Pack of the eclass scheme, which this function calls directly, once for every chunk of
   * \ref mpi_chunk_size elements: ceil (n / 64) calls without dispatch and without heap allocation, with a pointer
   * array of 512 bytes on the stack. A single element is `std::span (&element, 1)`.
   * \note The eclass schemes only read the elements that they pack, so the handles of the const elements are cast
   *       to non-const pointers for the interface of the eclass schemes.
   * \param [in] elements    The elements to pack.
   * \param [in,out] send_buffer The buffer, with room for MPI_Pack_size bytes after \a position.
   * \param [in] buffer_size  The size of \a send_buffer in bytes.
   * \param [in,out] position On input the position of the first free byte of \a send_buffer, on output the position
   *                         behind the packed elements.
   * \param [in] comm         The MPI communicator.
   */
  static void
  MPI_Pack (const std::span<const t8_typed_element> elements, void *send_buffer, const int buffer_size, int *position,
            sc_MPI_Comm comm)
  {
    std::array<t8_element_t *, mpi_chunk_size> pointers;
    for (std::size_t offset = 0; offset < elements.size (); offset += mpi_chunk_size) {
      const std::size_t count = std::min (mpi_chunk_size, elements.size () - offset);
      for (std::size_t ielement = 0; ielement < count; ++ielement) {
        pointers[ielement] = const_cast<t8_element_t *> (elements[offset + ielement].handle ());
      }
      eclass_scheme_type {}.element_MPI_Pack (pointers.data (), static_cast<unsigned int> (count), send_buffer,
                                              buffer_size, position, comm);
    }
  }

  /** Unpack elements from a buffer that was received by MPI. The eclass scheme writes the elements, once for every
   * chunk of \ref mpi_chunk_size elements: ceil (n / 64) direct calls without heap allocation, with a pointer array
   * of 512 bytes on the stack. A single element is `std::span (&element, 1)`.
   * The elements of the span are not prepared: They may hold any bytes on input, since the eclass scheme writes
   * every field of them. On output every semantic field of every element is set (the toplevel dimension of the
   * default quads, the type and the switch level of the default pyramids, the type and the id of the subelements).
   * The only exception is the toplevel dimension of the default hexes, which the eclass scheme only writes in Debug
   * builds, because only these read it.
   * \param [in] recvbuf     The buffer that holds the packed elements, as written by MPI_Pack or the type-erased
   *                         pack function of the eclass.
   * \param [in] buffer_size The size of \a recvbuf in bytes.
   * \param [in,out] position On input the position of the first byte to unpack, on output the position behind the
   *                         unpacked elements.
   * \param [out] elements    A span with room for the elements to unpack. On output the elements.
   * \param [in] comm         The MPI communicator.
   */
#if defined(__GNUC__) && !defined(__clang__)
  /* GCC 13 cannot see that the eclass scheme only reads the first count entries of the pointer array, which are set. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
  static void
  MPI_Unpack (void *recvbuf, const int buffer_size, int *position, const std::span<t8_typed_element> elements,
              sc_MPI_Comm comm)
  {
    std::array<t8_element_t *, mpi_chunk_size> pointers;
    for (std::size_t offset = 0; offset < elements.size (); offset += mpi_chunk_size) {
      const std::size_t count = std::min (mpi_chunk_size, elements.size () - offset);
      for (std::size_t ielement = 0; ielement < count; ++ielement) {
        pointers[ielement] = elements[offset + ielement].handle ();
      }
      eclass_scheme_type {}.element_MPI_Unpack (recvbuf, buffer_size, position, pointers.data (),
                                                static_cast<unsigned int> (count), comm);
    }
  }
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

  /** Determine an upper bound for the size of the packed message of elements. It is the size that the type-erased
   * function element_MPI_Pack_size of the eclass scheme gives for \a count elements.
   * \param [in] count The number of elements, at most the maximum of an unsigned int.
   * \param [in] comm  The MPI communicator.
   * \return An upper bound for the packed size in bytes.
   */
  [[nodiscard]] static int
  MPI_Pack_size (const std::size_t count, sc_MPI_Comm comm)
  {
    T8_ASSERT (count <= std::numeric_limits<unsigned int>::max ());
    int pack_size = 0;
    eclass_scheme_type {}.element_MPI_Pack_size (static_cast<unsigned int> (count), comm, &pack_size);
    return pack_size;
  }

#if T8_ENABLE_DEBUG
  /** Check whether the element is valid. This function is only available in Debug builds.
   * \return True if the element is valid.
   */
  [[nodiscard]] bool
  is_valid () const
  {
    return eclass_scheme_type {}.element_is_valid (handle ());
  }

  /** Print the element to the log. This function is only available in Debug builds. */
  void
  debug_print () const
  {
    eclass_scheme_type {}.element_debug_print (handle ());
  }
#endif
};

/** The number of pairs (collection, eclass) that t8code is compiled for. */
inline constexpr std::size_t t8_scheme_num_pairs
  = t8_scheme_num_collections * static_cast<std::size_t> (T8_ECLASS_COUNT);

/** The typed element of the pair number \a TPair: pairs are ordered by collection index, then by eclass.
 * \tparam TPair The number of the pair, 0 <= \a TPair < \ref t8_scheme_num_pairs.
 */
template <std::size_t TPair>
using t8_scheme_pair_typed_element
  = t8_typed_element<std::tuple_element_t<TPair / static_cast<std::size_t> (T8_ECLASS_COUNT), t8_scheme_collections>,
                     static_cast<t8_eclass_t> (TPair % static_cast<std::size_t> (T8_ECLASS_COUNT))>;

/** Check that every typed element of the pairs is a value (\ref T8ElementValue), an aggregate, and has the size and the
 * alignment of its stored element.
 * \tparam TPairs The numbers of the pairs.
 * \return True if all pairs fulfill the requirements.
 */
template <std::size_t... TPairs>
consteval bool
t8_typed_elements_are_plain_values (std::index_sequence<TPairs...>)
{
  return ((T8ElementValue<t8_scheme_pair_typed_element<TPairs>>
           && std::is_aggregate_v<t8_scheme_pair_typed_element<TPairs>>
           && sizeof (t8_scheme_pair_typed_element<TPairs>)
                == sizeof (typename t8_scheme_pair_typed_element<TPairs>::value_type)
           && alignof (t8_scheme_pair_typed_element<TPairs>)
                == alignof (typename t8_scheme_pair_typed_element<TPairs>::value_type))
          && ...);
}

static_assert (t8_typed_elements_are_plain_values (std::make_index_sequence<t8_scheme_num_pairs> {}),
               "Every t8_typed_element must be a trivially copyable aggregate with the size of its element.");

/** Check whether a visitor can be called with every typed element of the pairs, and with the same result type.
 * \tparam TVisitor The visitor type.
 * \tparam TPairs The numbers of the pairs.
 * \return True if \a TVisitor is invocable with `std::type_identity<t8_scheme_pair_typed_element<TPair>>` for all pairs
 *         and the result types agree.
 */
template <typename TVisitor, std::size_t... TPairs>
consteval bool
t8_is_element_visitor (std::index_sequence<TPairs...>)
{
  if constexpr ((std::is_invocable_v<TVisitor &, std::type_identity<t8_scheme_pair_typed_element<TPairs>>> && ...)) {
    using first_result = std::invoke_result_t<TVisitor &, std::type_identity<t8_scheme_pair_typed_element<0>>>;
    return (std::is_same_v<first_result,
                           std::invoke_result_t<TVisitor &, std::type_identity<t8_scheme_pair_typed_element<TPairs>>>>
            && ...);
  }
  else {
    return false;
  }
}

/** A visitor for `t8_scheme::visit`. It is a callable that can be called with a `std::type_identity` of every typed
 * element of every pair of collection and eclass, and returns the same type for all of them.
 * \tparam TVisitor The type to check.
 */
template <typename TVisitor>
concept T8ElementVisitor = t8_is_element_visitor<TVisitor> (std::make_index_sequence<t8_scheme_num_pairs> {});

#endif /* !T8_SCHEME_COLLECTION_HXX */
