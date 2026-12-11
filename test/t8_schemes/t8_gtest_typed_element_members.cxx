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

/** \file t8_gtest_typed_element_members.cxx
 * Tests the query and producer members of \ref t8_typed_element: Every member is compared with the type-erased function
 * of the scheme on the uniform elements of a level and on their children, for all 24 pairs of collection and eclass.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_typed_elements.hxx>
#include <t8_gtest_element_semantic_fields.hxx>
#include <algorithm>
#include <array>
#include <cstring>
#include <span>
#include <type_traits>
#include <vector>

/** Typed test fixture over all 24 typed elements: It holds the scheme of the collection and the uniform elements of
 * the test level with their children. */
template <typename T>
class gtest_typed_element_members: public ::testing::Test {
 protected:
  /** Create the scheme and the elements. */
  void
  SetUp () override
  {
    scheme = t8_test_new_typed_scheme<T> ();
    level = t8_test_typed_level<T> ();
    elements = t8_test_uniform_typed_elements_with_children<T> (scheme, level);
  }

  /** Unref the scheme. */
  void
  TearDown () override
  {
    scheme->unref ();
  }

  const t8_scheme *scheme; /**< The scheme of the tests. */
  int level;               /**< The level of the uniform elements. */
  std::vector<T> elements; /**< The uniform elements and their children. */
};

TYPED_TEST_SUITE (gtest_typed_element_members, all_typed_elements, t8_test_typed_element_names);

/** Test compare, is_refinable, the numbers of siblings, corners and faces, the shape, the ancestor id, is_ancestor,
 * count_leaves and to_string against the type-erased functions on the uniform elements and their children.
 */
TYPED_TEST (gtest_typed_element_members, element_queries_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  for (size_t ielement = 0; ielement < this->elements.size (); ++ielement) {
    const typed_element &element = this->elements[ielement];
    const t8_element_t *handle = element.handle ();
    const typed_element &other = this->elements[(ielement * 7 + 3) % this->elements.size ()];
    const int element_level = element.get_level ();

    EXPECT_EQ (element.compare (other), this->scheme->element_compare (eclass, handle, other.handle ()));
    EXPECT_EQ (element.compare (element), 0);
    EXPECT_EQ (element.is_refinable (), this->scheme->element_is_refinable (eclass, handle));
    EXPECT_EQ (element.get_num_siblings (), this->scheme->element_get_num_siblings (eclass, handle));
    EXPECT_EQ (element.get_num_corners (), this->scheme->element_get_num_corners (eclass, handle));
    EXPECT_EQ (element.get_num_faces (), this->scheme->element_get_num_faces (eclass, handle));
    EXPECT_EQ (element.get_max_num_faces (), this->scheme->element_get_max_num_faces (eclass, handle));
    EXPECT_EQ (element.get_shape (), this->scheme->element_get_shape (eclass, handle));
    for (int ancestor_level = 1; ancestor_level <= element_level; ++ancestor_level) {
      EXPECT_EQ (element.get_ancestor_id (ancestor_level),
                 this->scheme->element_get_ancestor_id (eclass, handle, ancestor_level));
    }
    EXPECT_EQ (element.is_ancestor (other), this->scheme->element_is_ancestor (eclass, handle, other.handle ()));
    EXPECT_EQ (other.is_ancestor (element), this->scheme->element_is_ancestor (eclass, other.handle (), handle));
    for (int count_level = 0; count_level <= element_level + 1; ++count_level) {
      EXPECT_EQ (element.count_leaves (count_level), this->scheme->element_count_leaves (eclass, handle, count_level));
    }

    /* The string equals the string of the type-erased function. The subelement schemes do not implement it. */
    if constexpr (!t8_test_is_subelement_element<typename typed_element::value_type>::value) {
      std::array<char, 256> typed_string;
      std::array<char, 256> erased_string;
      typed_string.fill ('x');
      erased_string.fill ('x');
      element.to_string (typed_string.data (), static_cast<int> (typed_string.size ()));
      this->scheme->element_to_string (eclass, handle, erased_string.data (), static_cast<int> (erased_string.size ()));
      EXPECT_STREQ (typed_string.data (), erased_string.data ());
    }
  }
}

/** Test the vertex coordinates against the type-erased functions: get_vertex_reference_coords for every corner and
 * get_reference_coords for the centroid of the element on the uniform elements and their children.
 */
TYPED_TEST (gtest_typed_element_members, reference_coordinates_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  constexpr size_t dimension = t8_eclass_to_dimension[eclass];
  for (const typed_element &element : this->elements) {
    for (int corner = 0; corner < element.get_num_corners (); ++corner) {
      std::array<double, 3> typed_coords { -1, -1, -1 };
      std::array<double, 3> erased_coords { -1, -1, -1 };
      element.get_vertex_reference_coords (corner, typed_coords.data ());
      this->scheme->element_get_vertex_reference_coords (eclass, element.handle (), corner, erased_coords.data ());
      EXPECT_EQ (typed_coords, erased_coords);
    }

    /* Two points of the reference space of the element: the first corner and the centroid. */
    std::array<double, 6> ref_coords { 0, 0, 0, 0, 0, 0 };
    for (size_t idim = 0; idim < dimension; ++idim) {
      ref_coords[dimension + idim] = 0.5;
    }
    std::array<double, 6> typed_out;
    std::array<double, 6> erased_out;
    typed_out.fill (-1);
    erased_out.fill (-1);
    element.get_reference_coords (ref_coords.data (), 2, typed_out.data ());
    this->scheme->element_get_reference_coords (eclass, element.handle (), ref_coords.data (), 2, erased_out.data ());
    EXPECT_EQ (typed_out, erased_out);
  }
}

/** True if the eclass scheme implements element_get_corner_face: all but the default schemes of tetrahedra, prisms and
 * pyramids and the subelement schemes, which abort ("not implemented").
 * \tparam TEclassScheme The eclass scheme.
 */
template <typename TEclassScheme>
constexpr bool implements_get_corner_face
  = !(std::is_same_v<TEclassScheme, t8_default_scheme_tet> || std::is_same_v<TEclassScheme, t8_default_scheme_prism>
      || std::is_same_v<TEclassScheme, t8_default_scheme_pyramid>
      || t8_test_is_subelement_element<typename TEclassScheme::element_type>::value);

/** True if the eclass scheme implements element_construct_successor: all but the default scheme of vertices, which
 * aborts ("not implemented").
 * \tparam TEclassScheme The eclass scheme.
 */
template <typename TEclassScheme>
constexpr bool implements_construct_successor = !std::is_same_v<TEclassScheme, t8_default_scheme_vertex>;

/** Test the face queries against the type-erased functions on the uniform elements and their children: the number of
 * face children, the face and corner numbers, the face shape, the child, parent and ancestor faces, the tree face
 * and is_root_boundary. Skipped for vertices, which have no faces.
 */
TYPED_TEST (gtest_typed_element_members, face_queries_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  constexpr int dimension = t8_eclass_to_dimension[eclass];
  if constexpr (dimension == 0) {
    GTEST_SKIP () << "Vertices have no faces.";
  }
  else {
    for (const typed_element &element : this->elements) {
      const t8_element_t *handle = element.handle ();
      const int element_level = element.get_level ();
      for (int face = 0; face < element.get_num_faces (); ++face) {
        const int num_face_children = element.get_num_face_children (face);
        EXPECT_EQ (num_face_children, this->scheme->element_get_num_face_children (eclass, handle, face));
        for (int face_child = 0; face_child < num_face_children; ++face_child) {
          EXPECT_EQ (element.face_get_child_face (face, face_child),
                     this->scheme->element_face_get_child_face (eclass, handle, face, face_child));
        }
        EXPECT_EQ (element.get_face_shape (face), this->scheme->element_get_face_shape (eclass, handle, face));
        const int num_face_corners = t8_eclass_num_vertices[element.get_face_shape (face)];
        for (int corner = 0; corner < num_face_corners; ++corner) {
          EXPECT_EQ (element.get_face_corner (face, corner),
                     this->scheme->element_get_face_corner (eclass, handle, face, corner));
        }
        EXPECT_EQ (element.face_get_parent_face (face),
                   this->scheme->element_face_get_parent_face (eclass, handle, face));
        for (int ancestor_level = 0; ancestor_level <= element_level; ++ancestor_level) {
          EXPECT_EQ (element.face_get_ancestor_face (ancestor_level, face),
                     this->scheme->element_face_get_ancestor_face (eclass, handle, ancestor_level, face));
        }
        EXPECT_EQ (element.is_root_boundary (face), this->scheme->element_is_root_boundary (eclass, handle, face));
        if (element.is_root_boundary (face)) {
          EXPECT_EQ (element.get_tree_face (face), this->scheme->element_get_tree_face (eclass, handle, face));
        }
      }
      if constexpr (implements_get_corner_face<typename typed_element::eclass_scheme_type>) {
        for (int corner = 0; corner < element.get_num_corners (); ++corner) {
          for (int face = 0; face < dimension; ++face) {
            EXPECT_EQ (element.get_corner_face (corner, face),
                       this->scheme->element_get_corner_face (eclass, handle, corner, face));
          }
        }
      }
    }
  }
}

/** True if the eclass scheme implements element_get_sibling: the default schemes of vertices, quads, triangles,
 * hexahedra and tetrahedra. The other schemes abort ("not implemented").
 * \tparam TEclassScheme The eclass scheme.
 */
template <typename TEclassScheme>
constexpr bool implements_get_sibling
  = std::is_same_v<TEclassScheme, t8_default_scheme_vertex> || std::is_same_v<TEclassScheme, t8_default_scheme_quad>
    || std::is_same_v<TEclassScheme, t8_default_scheme_tri> || std::is_same_v<TEclassScheme, t8_default_scheme_hex>
    || std::is_same_v<TEclassScheme, t8_default_scheme_tet>;

/** Test get_sibling against the type-erased function on the uniform elements and their children, for the eclass
 * schemes that implement it (an explicit list, since the others abort). Skipped for the others.
 */
TYPED_TEST (gtest_typed_element_members, sibling_matches_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  if constexpr (implements_get_sibling<typename typed_element::eclass_scheme_type>) {
    for (const typed_element &element : this->elements) {
      for (int sibling_id = 0; sibling_id < element.get_num_siblings (); ++sibling_id) {
        t8_element_buffer buffer;
        std::memset (&buffer, 0xFF, sizeof (buffer));
        this->scheme->element_get_sibling (eclass, element.handle (), sibling_id, t8_element_buffer_get (buffer));
        t8_test_expect_same_element (this->scheme, eclass, element.get_sibling (sibling_id),
                                     t8_element_buffer_get (buffer), element.get_level ());
      }
    }
  }
  else {
    GTEST_SKIP () << "This eclass scheme does not implement get_sibling.";
  }
}

/** Test the descendant producers against the type-erased functions on the uniform elements and their children: the
 * first and last descendant at several levels and construct_successor (for all but the last element of a level).
 */
TYPED_TEST (gtest_typed_element_members, descendants_and_successor_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  for (const typed_element &element : this->elements) {
    const int element_level = element.get_level ();
    for (int descendant_level = element_level; descendant_level <= element_level + 2; ++descendant_level) {
      t8_element_buffer first;
      t8_element_buffer last;
      std::memset (&first, 0xFF, sizeof (first));
      std::memset (&last, 0xFF, sizeof (last));
      this->scheme->element_get_first_descendant (eclass, element.handle (), t8_element_buffer_get (first),
                                                  descendant_level);
      this->scheme->element_get_last_descendant (eclass, element.handle (), t8_element_buffer_get (last),
                                                 descendant_level);
      t8_test_expect_same_element (this->scheme, eclass, element.get_first_descendant (descendant_level),
                                   t8_element_buffer_get (first), descendant_level);
      t8_test_expect_same_element (this->scheme, eclass, element.get_last_descendant (descendant_level),
                                   t8_element_buffer_get (last), descendant_level);
    }

    /* The successor exists for all elements that are not the last element of their level. */
    if constexpr (implements_construct_successor<typename typed_element::eclass_scheme_type>) {
      const t8_linearidx_t num_at_level
        = this->scheme->element_count_leaves (eclass, typed_element::root ().handle (), element_level);
      if (element.get_linear_id (element_level) + 1 < num_at_level) {
        t8_element_buffer successor;
        std::memset (&successor, 0xFF, sizeof (successor));
        this->scheme->element_construct_successor (eclass, element.handle (), t8_element_buffer_get (successor));
        t8_test_expect_same_element (this->scheme, eclass, element.construct_successor (),
                                     t8_element_buffer_get (successor), element_level);
      }
    }
  }
}

/** Test the face producers against the type-erased functions on the uniform elements and their children: the first
 * and last descendant at a face, the children at a face (into a separate span and in place, with and without the child
 * indices) and the face neighbor inside the root tree, including its face number and whether it lies inside. Skipped
 * for vertices, which have no faces.
 */
TYPED_TEST (gtest_typed_element_members, face_producers_match_the_scheme)
{
  using typed_element = TypeParam;
  constexpr t8_eclass_t eclass = typed_element::eclass;
  constexpr int dimension = t8_eclass_to_dimension[eclass];
  if constexpr (dimension == 0) {
    GTEST_SKIP () << "Vertices have no faces.";
  }
  else {
    for (const typed_element &element : this->elements) {
      const int element_level = element.get_level ();
      for (int face = 0; face < element.get_num_faces (); ++face) {
        /* The descendants at the face are compared at the level of the element and at the next level. */
        for (int descendant_level = element_level; descendant_level <= element_level + 1; ++descendant_level) {
          /* The outputs of the type-erased functions are prepared with the root: The default pyramid does not write
           * every field of its output in the descendant-face functions (the assertion on the output aborts in Debug
           * builds otherwise). The typed members start from the root as well. */
          t8_element_buffer first;
          t8_element_buffer last;
          t8_element_store (t8_element_buffer_get (first), typed_element::root ().value);
          t8_element_store (t8_element_buffer_get (last), typed_element::root ().value);
          this->scheme->element_get_first_descendant_face (eclass, element.handle (), face,
                                                           t8_element_buffer_get (first), descendant_level);
          this->scheme->element_get_last_descendant_face (eclass, element.handle (), face, t8_element_buffer_get (last),
                                                          descendant_level);
          t8_test_expect_same_element (this->scheme, eclass, element.get_first_descendant_face (face, descendant_level),
                                       t8_element_buffer_get (first), descendant_level);
          t8_test_expect_same_element (this->scheme, eclass, element.get_last_descendant_face (face, descendant_level),
                                       t8_element_buffer_get (last), descendant_level);
        }

        /* The children at the face with the child indices. The output spans have all bytes set, they need no
         * preparation. */
        const int num_face_children = element.get_num_face_children (face);
        std::array<t8_element_buffer, typed_element::max_num_children> buffers;
        std::array<t8_element_t *, typed_element::max_num_children> pointers = t8_element_buffer_pointers (buffers);
        for (t8_element_buffer &buffer : buffers) {
          std::memset (&buffer, 0xFF, sizeof (buffer));
        }
        std::vector<int> erased_indices (num_face_children, -1);
        this->scheme->element_get_children_at_face (eclass, element.handle (), face, pointers.data (),
                                                    num_face_children, erased_indices.data ());

        std::vector<typed_element> children = t8_test_poisoned_typed_elements<typed_element> (num_face_children, 0xFF);
        std::vector<int> typed_indices (num_face_children, -1);
        element.get_children_at_face (face, children, typed_indices);
        EXPECT_EQ (typed_indices, erased_indices);
        /* Without child indices. */
        std::vector<typed_element> children_without_indices
          = t8_test_poisoned_typed_elements<typed_element> (num_face_children, 0x5A);
        element.get_children_at_face (face, children_without_indices);
        /* In place: the element is the first entry of the span. */
        std::vector<typed_element> in_place = t8_test_poisoned_typed_elements<typed_element> (num_face_children, 0xFF);
        in_place[0] = element;
        in_place[0].get_children_at_face (face, in_place);
        for (int ichild = 0; ichild < num_face_children; ++ichild) {
          t8_test_expect_same_element (this->scheme, eclass, children[ichild], pointers[ichild], element_level + 1);
          t8_test_expect_same_element (this->scheme, eclass, children_without_indices[ichild], pointers[ichild],
                                       element_level + 1);
          t8_test_expect_same_element (this->scheme, eclass, in_place[ichild], pointers[ichild], element_level + 1);
        }

        /* The face neighbor inside the root tree. */
        t8_element_buffer neighbor_buffer;
        std::memset (&neighbor_buffer, 0xFF, sizeof (neighbor_buffer));
        int erased_neighbor_face = -1;
        const bool erased_inside = this->scheme->element_get_face_neighbor_inside (
          eclass, element.handle (), t8_element_buffer_get (neighbor_buffer), face, &erased_neighbor_face);
        const t8_face_neighbor_result<typed_element> neighbor = element.get_face_neighbor_inside (face);
        EXPECT_EQ (neighbor.is_inside, erased_inside);
        if (erased_inside) {
          EXPECT_EQ (neighbor.neighbor_face, erased_neighbor_face);
          t8_test_expect_same_element (this->scheme, eclass, neighbor.neighbor, t8_element_buffer_get (neighbor_buffer),
                                       element_level);
        }
      }
    }
  }
}

#if T8_ENABLE_DEBUG
/** Test is_valid on the uniform elements and their children (Debug builds only): they are valid, and debug_print runs
 * on the root element.
 */
TYPED_TEST (gtest_typed_element_members, is_valid_in_debug_builds)
{
  using typed_element = TypeParam;
  for (const typed_element &element : this->elements) {
    EXPECT_TRUE (element.is_valid ());
    EXPECT_EQ (element.is_valid (), this->scheme->element_is_valid (typed_element::eclass, element.handle ()));
  }
  typed_element::root ().debug_print ();
}
#endif
