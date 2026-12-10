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

/** \file t8_gtest_typed_element_faces.cxx
 * Tests the face members of \ref t8_typed_element and the conversion of face elements: the native face schemes, the
 * conversions between the face elements of the eclass schemes, the boundary faces, the extrusion and the face
 * transformation, compared with the type-erased functions of the scheme.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_typed_elements.hxx>
#include <t8_gtest_element_semantic_fields.hxx>
#include <array>
#include <cstddef>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

/** Check whether the native face scheme of an eclass scheme is the eclass scheme of the face eclass in the collection.
 * It is true for eclasses without a face of the given eclass.
 * \tparam TScheme The collection.
 * \tparam TEclass The eclass of the element.
 * \tparam TFaceEclass The eclass of the face.
 * \return True if the native face scheme and the scheme of the collection are the same type.
 */
template <typename TScheme, t8_eclass_t TEclass, t8_eclass_t TFaceEclass>
constexpr bool
t8_test_native_face_is_collection_face ()
{
  if constexpr (t8_eclass_has_face_eclass (TEclass, TFaceEclass)) {
    return std::is_same_v<t8_native_face_scheme_t<t8_eclass_scheme_of<TScheme, TEclass>, TFaceEclass>,
                          t8_eclass_scheme_of<TScheme, TFaceEclass>>;
  }
  else {
    return true;
  }
}

/** Count the triples of an eclass and a face eclass of a collection, for which the native face scheme is (or is not)
 * the eclass scheme of the collection.
 * \tparam TScheme The collection.
 * \tparam TPairs The numbers eclass * T8_ECLASS_COUNT + face eclass.
 * \param [in] matching True to count the triples where the schemes are the same type.
 * \return The number of triples.
 */
template <typename TScheme, std::size_t... TPairs>
constexpr int
t8_test_count_face_triples (const bool matching, std::index_sequence<TPairs...>)
{
  return (0 + ...
          + (t8_eclass_has_face_eclass (static_cast<t8_eclass_t> (TPairs / T8_ECLASS_COUNT),
                                        static_cast<t8_eclass_t> (TPairs % T8_ECLASS_COUNT))
                 && t8_test_native_face_is_collection_face<TScheme, static_cast<t8_eclass_t> (TPairs / T8_ECLASS_COUNT),
                                                           static_cast<t8_eclass_t> (TPairs % T8_ECLASS_COUNT)> ()
                      == matching
               ? 1
               : 0));
}

/** Count the triples of all collections that t8code is compiled for.
 * \tparam TCollections The collections.
 * \param [in] matching True to count the triples where the schemes are the same type.
 * \return The number of triples.
 */
template <typename... TCollections>
constexpr int
t8_test_count_all_face_triples (const bool matching, std::type_identity<std::tuple<TCollections...>>)
{
  return (0 + ...
          + t8_test_count_face_triples<TCollections> (matching,
                                                      std::make_index_sequence<T8_ECLASS_COUNT * T8_ECLASS_COUNT> {}));
}

/** Test the number of triples of collection, eclass and face eclass: 27 in total, for 17 of them the native face scheme
 * is the eclass scheme of the collection, for 10 it is not and the face element is converted.
 */
TEST (gtest_typed_element_faces, native_face_schemes_of_the_collections)
{
  constexpr int num_matching = t8_test_count_all_face_triples (true, std::type_identity<t8_scheme_collections> {});
  constexpr int num_converted = t8_test_count_all_face_triples (false, std::type_identity<t8_scheme_collections> {});
  EXPECT_EQ (num_matching, 17);
  EXPECT_EQ (num_converted, 10);
  /* The native face of a standalone family scheme is a standalone element, of a default scheme a default element and of
   * a subelement scheme the one of its underlying scheme. */
  static_assert (
    std::is_same_v<t8_native_face_scheme_t<t8_default_scheme_prism, T8_ECLASS_QUAD>, t8_default_scheme_quad>);
  static_assert (std::is_same_v<t8_native_face_scheme_t<t8_standalone_scheme<T8_ECLASS_HEX>, T8_ECLASS_QUAD>,
                                t8_standalone_scheme<T8_ECLASS_QUAD>>);
  static_assert (std::is_same_v<t8_native_face_scheme_t<t8_subelem_scheme_hanging_nodes_quad, T8_ECLASS_LINE>,
                                t8_standalone_scheme<T8_ECLASS_LINE>>);
  static_assert (std::is_same_v<t8_native_face_scheme_t<t8_subelem_scheme_hanging_nodes_tri, T8_ECLASS_LINE>,
                                t8_default_scheme_line>);
  static_assert (t8_eclass_has_face_eclass (T8_ECLASS_PRISM, T8_ECLASS_QUAD));
  static_assert (t8_eclass_has_face_eclass (T8_ECLASS_PRISM, T8_ECLASS_TRIANGLE));
  static_assert (!t8_eclass_has_face_eclass (T8_ECLASS_HEX, T8_ECLASS_TRIANGLE));
  static_assert (!t8_eclass_has_face_eclass (T8_ECLASS_VERTEX, T8_ECLASS_VERTEX));
}

/** Test the conversion between the p4est quad and the standalone quad: The coordinates and the level are copied in both
 * directions, and the identity returns the element.
 */
TEST (gtest_typed_element_faces, convert_p4est_quad_and_standalone_quad)
{
  using standalone_quad = t8_standalone_scheme<T8_ECLASS_QUAD>;
  t8_pquad_t pquad = t8_default_scheme_quad::root ();
  pquad.x = 3 << 20;
  pquad.y = 5 << 20;
  pquad.level = 10;
  const t8_standalone_element<T8_ECLASS_QUAD> standalone = t8_convert_face_element<standalone_quad> (pquad);
  EXPECT_EQ (standalone.coords.size (), 2u);
  EXPECT_EQ (standalone.coords[0], pquad.x);
  EXPECT_EQ (standalone.coords[1], pquad.y);
  EXPECT_EQ (standalone.level, 10);
  const t8_pquad_t back = t8_convert_face_element<t8_default_scheme_quad> (standalone);
  EXPECT_EQ (back.x, pquad.x);
  EXPECT_EQ (back.y, pquad.y);
  EXPECT_EQ (back.level, pquad.level);
  const t8_pquad_t same = t8_convert_face_element<t8_default_scheme_quad> (pquad);
  EXPECT_EQ (same.x, pquad.x);
  EXPECT_EQ (same.y, pquad.y);
  EXPECT_EQ (same.level, pquad.level);
}

/** Test the conversion between the default line and the standalone line: The coordinate and the level are copied in
 * both directions.
 */
TEST (gtest_typed_element_faces, convert_default_line_and_standalone_line)
{
  using standalone_line = t8_standalone_scheme<T8_ECLASS_LINE>;
  t8_dline_t line = t8_default_scheme_line::root ();
  line.x = 7 << 22;
  line.level = 8;
  const t8_standalone_element<T8_ECLASS_LINE> standalone = t8_convert_face_element<standalone_line> (line);
  EXPECT_EQ (standalone.coords[0], line.x);
  EXPECT_EQ (standalone.level, 8);
  const t8_dline_t back = t8_convert_face_element<t8_default_scheme_line> (standalone);
  EXPECT_EQ (back.x, line.x);
  EXPECT_EQ (back.level, line.level);
}

/** Test the wrapping into and the unwrapping from a subelement: The wrapped element has the subelement type and id 0,
 * the quad is also converted from the p4est quad, and the unwrapping returns the underlying element.
 */
TEST (gtest_typed_element_faces, convert_wraps_and_unwraps_subelements)
{
  using subelement_quad = t8_subelem_scheme_hanging_nodes_quad;
  using subelement_tri = t8_subelem_scheme_hanging_nodes_tri;
  t8_pquad_t pquad = t8_default_scheme_quad::root ();
  pquad.x = 1 << 25;
  pquad.level = 5;
  const auto wrapped_quad = t8_convert_face_element<subelement_quad> (pquad);
  EXPECT_EQ (wrapped_quad.subelement_type, 0);
  EXPECT_EQ (wrapped_quad.subelement_id, 0);
  EXPECT_EQ (wrapped_quad.element.coords[0], pquad.x);
  EXPECT_EQ (wrapped_quad.element.level, 5);
  const t8_pquad_t unwrapped_quad = t8_convert_face_element<t8_default_scheme_quad> (wrapped_quad);
  EXPECT_EQ (unwrapped_quad.x, pquad.x);
  EXPECT_EQ (unwrapped_quad.level, pquad.level);

  t8_dtri_t tri = t8_default_scheme_tri::root ();
  tri.level = 2;
  tri.type = 1;
  const auto wrapped_tri = t8_convert_face_element<subelement_tri> (tri);
  EXPECT_EQ (wrapped_tri.subelement_type, 0);
  EXPECT_EQ (wrapped_tri.subelement_id, 0);
  EXPECT_EQ (wrapped_tri.element.level, 2);
  EXPECT_EQ (wrapped_tri.element.type, 1);
  const t8_dtri_t unwrapped_tri = t8_convert_face_element<t8_default_scheme_tri> (wrapped_tri);
  EXPECT_EQ (unwrapped_tri.level, 2);
  EXPECT_EQ (unwrapped_tri.type, 1);
}

/** Check whether the type-erased face functions of the scheme see a correct face element, if an eclass scheme writes its
 * native face element into the memory of the face element of the collection. This is the case if the two types are the
 * same, if the face element of the collection is a subelement whose underlying element is the native face element (the
 * underlying element is at offset 0), or if the face is a line (the default line and the standalone line have the same
 * layout, see the test layout_of_the_face_elements). It is not the case for the p4est quads of prisms and pyramids in
 * the standalone and the subelement collection: they write behind the end of the standalone quad.
 * \tparam TFaceElement The typed face element of the collection.
 * \tparam TNativeScheme The native face scheme.
 * \return True if the type-erased functions work for this face.
 */
template <typename TFaceElement, typename TNativeScheme>
constexpr bool
t8_test_erased_face_layout_is_compatible ()
{
  using native_type = typename TNativeScheme::element_type;
  using collection_type = typename TFaceElement::value_type;
  if constexpr (std::is_same_v<native_type, collection_type>) {
    return true;
  }
  else if constexpr (t8_is_subelement_element<collection_type>::value) {
    return std::is_same_v<decltype (std::declval<collection_type> ().element), native_type>;
  }
  else {
    return TFaceElement::eclass == T8_ECLASS_LINE;
  }
}

/** Test the layout of the face elements that the type-erased functions mix up: The default line and the standalone line
 * have the same layout. The p4est quad and the standalone quad have the same coordinates and level, but the p4est quad
 * has fields behind them (the data of a quad that is a face of a 3D element), which lie beyond the end of the
 * standalone quad. The writers of the faces of prisms and pyramids write these fields.
 */
TEST (gtest_typed_element_faces, layout_of_the_face_elements)
{
  using standalone_line = t8_standalone_element<T8_ECLASS_LINE>;
  using standalone_quad = t8_standalone_element<T8_ECLASS_QUAD>;
  EXPECT_EQ (offsetof (t8_dline_t, x), offsetof (standalone_line, coords));
  EXPECT_EQ (offsetof (t8_dline_t, level), offsetof (standalone_line, level));
  EXPECT_EQ (offsetof (t8_pquad_t, level), offsetof (standalone_quad, level));
  EXPECT_GE (offsetof (t8_pquad_t, p), sizeof (standalone_quad));
}

/** Typed test fixture over all 24 typed elements: It holds the scheme of the collection and the uniform elements of
 * the test level. */
template <typename T>
class gtest_typed_element_faces: public ::testing::Test {
 protected:
  /** Create the scheme and the elements. */
  void
  SetUp () override
  {
    scheme = t8_test_new_typed_scheme<T> ();
    level = t8_test_typed_level<T> ();
    elements = t8_test_uniform_typed_elements<T> (scheme, level);
  }

  /** Unref the scheme. */
  void
  TearDown () override
  {
    scheme->unref ();
  }

  const t8_scheme *scheme; /**< The scheme of the tests. */
  int level;               /**< The level of the uniform elements. */
  std::vector<T> elements; /**< The uniform elements. */
};

TYPED_TEST_SUITE (gtest_typed_element_faces, all_typed_elements, t8_test_typed_element_names);

/** Test visit_boundary_face for the faces at the boundary of the root tree, the only faces for which every eclass
 * scheme computes the boundary face: The boundary face has the eclass of the face, the level of the element and is
 * valid. If the native face scheme is the eclass scheme of the collection, the type-erased get_boundary_face writes the
 * same face. Then the face is extruded: the extrusion returns the element and its face, and equals the type-erased
 * extrusion if the type-erased functions see a correct layout of the face (the native face scheme is that of the
 * collection, or a subelement of it, or the face is a line). If the face is converted, it is also compared with the face
 * that the native scheme writes: level, linear id and vertices in the reference space of the face.
 */
TYPED_TEST (gtest_typed_element_faces, boundary_faces_and_extrusion)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  if constexpr (eclass == T8_ECLASS_VERTEX) {
    GTEST_SKIP () << "Vertices have no faces.";
  }
  else {
    for (const typed_element &element : this->elements) {
      for (int face = 0; face < element.get_num_faces (); ++face) {
        if (!element.is_root_boundary (face)) {
          continue; /* Some eclass schemes only compute the boundary faces of the root tree. */
        }
        element.visit_boundary_face (face, [&] (const auto &boundary) {
          using face_element = std::remove_cvref_t<decltype (boundary)>;
          constexpr t8_eclass_t face_eclass = face_element::eclass;
          EXPECT_EQ (static_cast<int> (face_eclass), t8_eclass_face_types[eclass][face]);
          EXPECT_EQ (boundary.get_level (), element.get_level ());
#if T8_ENABLE_DEBUG
          EXPECT_TRUE (boundary.is_valid ());
#endif
          constexpr bool native
            = t8_test_native_face_is_collection_face<typename typed_element::scheme_type, eclass, face_eclass> ();
          using native_scheme = t8_native_face_scheme_t<typename typed_element::eclass_scheme_type, face_eclass>;
          constexpr bool erased_works = t8_test_erased_face_layout_is_compatible<face_element, native_scheme> ();
          /* The type-erased function gives the same face if it sees a correct layout. */
          if constexpr (erased_works) {
            face_element erased_boundary = face_element::root ();
            this->scheme->element_get_boundary_face (eclass, element.handle (), face, erased_boundary.handle ());
            t8_test_expect_same_element (this->scheme, face_eclass, boundary, erased_boundary.handle (),
                                         element.get_level ());
          }
          /* If the face is converted, compare it with the face that the native scheme writes: the same level, the same
           * linear id as seen by the native scheme and the same vertices in the reference space of the face. */
          if constexpr (!native) {
            typename native_scheme::element_type native_face = native_scheme::root ();
            typename typed_element::eclass_scheme_type {}.element_get_boundary_face (
              element.handle (), face, t8_element_handle (&native_face), nullptr);
            const t8_element_t *native_handle = t8_element_handle (&native_face);
            EXPECT_EQ (boundary.get_level (), native_scheme {}.element_get_level (native_handle));
            EXPECT_EQ (boundary.get_linear_id (boundary.get_level ()),
                       native_scheme {}.element_get_linear_id (native_handle, boundary.get_level ()));
            ASSERT_EQ (boundary.get_num_corners (), native_scheme {}.element_get_num_corners (native_handle));
            for (int corner = 0; corner < boundary.get_num_corners (); ++corner) {
              std::array<double, 3> coords {};
              std::array<double, 3> native_coords {};
              boundary.get_vertex_reference_coords (corner, coords.data ());
              native_scheme {}.element_get_vertex_reference_coords (native_handle, corner, native_coords.data ());
              EXPECT_EQ (coords, native_coords);
            }
          }
          {
            const int root_face = element.get_tree_face (face);
            const auto extruded = typed_element::template extrude_face<face_eclass> (boundary, root_face);
            EXPECT_TRUE (extruded.element.is_equal (element));
            EXPECT_EQ (extruded.face, face);
            /* The type-erased extrusion gives the same element and face number if it sees a correct layout. */
            if constexpr (erased_works) {
              typed_element erased_element = typed_element::root ();
              const int erased_face
                = this->scheme->element_extrude_face (eclass, boundary.handle (), erased_element.handle (), root_face);
              EXPECT_EQ (extruded.face, erased_face);
              t8_test_expect_same_element (this->scheme, eclass, extruded.element, erased_element.handle (),
                                           element.get_level ());
            }
          }
        });
      }
    }
  }
}

/** True if the face transformation is implemented for the eclass scheme: not for the subelement schemes, which abort,
 * and not for 3D eclasses.
 * \tparam TEclassScheme The eclass scheme.
 * \return True if element_transform_face is implemented.
 */
template <typename TEclassScheme>
constexpr bool
t8_test_implements_transform_face ()
{
  return t8_eclass_to_dimension[TEclassScheme::get_eclass ()] <= 2
         && !std::is_same_v<TEclassScheme, t8_subelem_scheme_hanging_nodes_quad>
         && !std::is_same_v<TEclassScheme, t8_subelem_scheme_hanging_nodes_tri>;
}

/** Test transform_face against the type-erased function for all orientations, signs and smaller-face flags, on the
 * uniform elements as face elements.
 */
TYPED_TEST (gtest_typed_element_faces, transform_face_matches_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  if constexpr (!t8_test_implements_transform_face<typename typed_element::eclass_scheme_type> ()) {
    GTEST_SKIP () << "The face transformation is not implemented for this eclass scheme.";
  }
  else {
    const int num_orientations = typed_element::root ().get_num_corners ();
    for (const typed_element &element : this->elements) {
      for (int orientation = 0; orientation < num_orientations; ++orientation) {
        for (int sign = 0; sign < 2; ++sign) {
          for (int is_smaller_face = 0; is_smaller_face < 2; ++is_smaller_face) {
            const typed_element transformed = element.transform_face (orientation, sign, is_smaller_face);
            typed_element erased = element;
            this->scheme->element_transform_face (eclass, element.handle (), erased.handle (), orientation, sign,
                                                  is_smaller_face);
            t8_test_expect_same_element (this->scheme, eclass, transformed, erased.handle (), element.get_level ());
          }
        }
      }
    }
  }
}

/** Death test suite for the typed faces. Runs only in the serial test executable. */
class gtest_typed_element_faces_DeathTest: public t8_gtest_serial_death_test {};

#if T8_ENABLE_DEBUG
/** Ask a prism for the quad that is its face 3, which is a triangle. */
static void
get_boundary_face_of_the_wrong_eclass ()
{
  using prism = t8_typed_element<t8_default_collection, T8_ECLASS_PRISM>;
  (void) prism::root ().get_boundary_face<T8_ECLASS_QUAD> (3);
}

/** Test that get_boundary_face aborts in a Debug build if the face has another eclass than the template argument. */
TEST_F (gtest_typed_element_faces_DeathTest, wrong_face_eclass)
{
  EXPECT_DEATH (get_boundary_face_of_the_wrong_eclass (), "");
}
#endif
