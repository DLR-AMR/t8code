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

/** \file t8_gtest_eclass_scheme_properties.cxx
 * Tests the properties which every eclass scheme has to provide: The element type, the element size
 * and the typed access to elements. Also compares the subelement schemes on non-subelements with their
 * underlying schemes.
 */

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_element_semantic_fields.hxx>
#include <t8_gtest_schemes.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_schemes/t8_standalone/t8_standalone.hxx>
#include <t8_schemes/t8_subelement/t8_subelement.hxx>
#include <array>
#include <cstring>
#include <variant>
#include <vector>

/** Typed test fixture over all eclass schemes. */
template <typename TEclassScheme>
class gtest_eclass_scheme_properties: public ::testing::Test {};

TYPED_TEST_SUITE (gtest_eclass_scheme_properties, all_eclass_schemes);

/** Test that every eclass scheme satisfies \ref T8EclassScheme, that its element type satisfies \ref T8ElementValue and
 * that the static get_element_size equals sizeof (element_type). Catches schemes whose element type is not plain data
 * or whose size is computed from something else.
 */
TYPED_TEST (gtest_eclass_scheme_properties, element_type_is_value)
{
  using element_type = typename TypeParam::element_type;
  static_assert (T8EclassScheme<TypeParam>);
  static_assert (T8ElementValue<element_type>);
  static_assert (TypeParam::get_element_size () == sizeof (element_type));
  EXPECT_EQ (TypeParam::get_element_size (), sizeof (element_type));
}

/** Test that \ref t8_element_handle returns the address of the typed element for the const and the non-const overload.
 * Catches a handle that changes the address, which would break every cast between typed and type-erased elements.
 */
TYPED_TEST (gtest_eclass_scheme_properties, element_handle_keeps_address)
{
  using element_type = typename TypeParam::element_type;
  element_type element;
  const element_type &const_element = element;

  t8_element_t *handle = t8_element_handle (&element);
  const t8_element_t *const_handle = t8_element_handle (&const_element);
  EXPECT_EQ (static_cast<void *> (handle), static_cast<void *> (&element));
  EXPECT_EQ (static_cast<const void *> (const_handle), static_cast<const void *> (&const_element));
}

/** Test that every eclass scheme is trivially copyable, trivially destructible and brace constructible at compile
 * time, and that a constexpr default-constructed scheme can be copied. Catches schemes that own resources.
 */
TYPED_TEST (gtest_eclass_scheme_properties, is_stateless)
{
  static_assert (std::is_trivially_copyable_v<TypeParam>);
  static_assert (std::is_trivially_destructible_v<TypeParam>);
  static_assert (t8_is_brace_constructible_v<TypeParam>);
  static_assert (t8_is_constexpr_brace_constructible<TypeParam> ());

  constexpr TypeParam scheme {};
  TypeParam copy = scheme;
  EXPECT_EQ (copy.get_eclass (), TypeParam::get_eclass ());
}

/** Test that a default-constructed eclass scheme gives the same maxlevel and maximum number of children as the
 * t8_scheme collection that holds this scheme. Catches schemes that depend on state set by the collection.
 */
TYPED_TEST (gtest_eclass_scheme_properties, default_constructed_matches_scheme_collection)
{
  const TypeParam scheme {};
  int num_found = 0;
  for (int collection = 0; collection < 3; ++collection) {
    const t8_scheme *held = create_collection (collection);
    const t8_eclass_t eclass = TypeParam::get_eclass ();
    if (held->check_eclass_scheme_type<TypeParam> (eclass)) {
      ++num_found;
      EXPECT_EQ (scheme.get_maxlevel (), held->get_maxlevel (eclass));
      EXPECT_EQ (scheme.get_max_num_children (), held->get_max_num_children (eclass));
    }
    held->unref ();
  }
  EXPECT_GE (num_found, 1) << "The eclass scheme is not held by any of the scheme collections.";
}

/** A type without a default constructor. */
struct no_default_constructor
{
  /** Constructor with an argument. */
  explicit no_default_constructor (int) {};
};

/** A type with a default constructor that is not constexpr. */
struct runtime_default_constructor
{
  /** A default constructor that cannot be used at compile time. */
  runtime_default_constructor () {};
};

/** Test the detector t8_is_brace_constructible_v: true for a default scheme and a type with a (non-constexpr) default
 * constructor, false for a type without default constructor.
 */
TEST (gtest_scheme_detectors, brace_constructible)
{
  static_assert (t8_is_brace_constructible_v<t8_default_scheme_quad>);
  static_assert (!t8_is_brace_constructible_v<no_default_constructor>);
  static_assert (t8_is_brace_constructible_v<runtime_default_constructor>);
  SUCCEED ();
}

/** Return sizeof (element_type) of the eclass scheme that \a scheme holds for \a eclass.
 * Fails the test if not exactly one alternative of the scheme variant is held.
 */
template <typename... Ts>
static size_t
held_element_size (const t8_scheme *scheme, const t8_eclass_t eclass, const std::variant<Ts...> *)
{
  size_t size = 0;
  int num_found = 0;
  auto check = [&]<typename T> () {
    if (scheme->check_eclass_scheme_type<T> (eclass)) {
      size = sizeof (typename T::element_type);
      ++num_found;
    }
  };
  (check.template operator()<Ts> (), ...);
  EXPECT_EQ (num_found, 1);
  return size;
}

/** Fixture for tests over the scheme collections and eclasses (collection, eclass). */
class gtest_scheme_element_size: public ::testing::TestWithParam<std::tuple<int, t8_eclass_t>> {};

/** Test that t8_scheme::get_element_size equals sizeof (element_type) of the eclass scheme that the collection holds,
 * for the default, standalone and subelement collections and all eclasses. Catches a pool or a buffer that is created
 * with a size different from the element type of the scheme.
 */
TEST_P (gtest_scheme_element_size, matches_element_type)
{
  const t8_scheme *scheme = create_collection (std::get<0> (GetParam ()));
  const t8_eclass_t eclass = std::get<1> (GetParam ());
  const t8_scheme::scheme_var *tag = nullptr;
  EXPECT_EQ (scheme->get_element_size (eclass), held_element_size (scheme, eclass, tag));
  scheme->unref ();
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_eclass_scheme_properties, gtest_scheme_element_size,
                          ::testing::Combine (::testing::Range (0, 3),
                                              ::testing::Range (T8_ECLASS_ZERO, T8_ECLASS_COUNT)),
                          [] (const testing::TestParamInfo<std::tuple<int, t8_eclass_t>> &info) {
                            return std::string (collection_names[std::get<0> (info.param)]) + "_"
                                   + t8_eclass_to_string[std::get<1> (info.param)];
                          });

/** Compare the children functions of a subelement scheme on non-subelements with the underlying scheme.
 * \param [in] sub        The subelement collection.
 * \param [in] ref        The collection of the underlying schemes.
 * \param [in] eclass     The element class.
 * \param [in] elem_sub   A non-subelement of \a sub.
 * \param [in] elem_ref   The same element in \a ref.
 * \param [in] depth      Number of further refinement levels to descend.
 */
static void
compare_children (const t8_scheme *sub, const t8_scheme *ref, const t8_eclass_t eclass, const t8_element_t *elem_sub,
                  const t8_element_t *elem_ref, const int depth)
{
  const int num_children = ref->element_get_num_children (eclass, elem_ref);
  ASSERT_EQ (sub->element_get_num_children (eclass, elem_sub), num_children);
  std::vector<t8_element_t *> c_sub (num_children), c_ref (num_children);
  sub->element_new (eclass, num_children, c_sub.data ());
  ref->element_new (eclass, num_children, c_ref.data ());
  sub->element_get_children (eclass, elem_sub, num_children, c_sub.data ());
  ref->element_get_children (eclass, elem_ref, num_children, c_ref.data ());

  const int level = ref->element_get_level (eclass, elem_ref) + 1;
  for (int ichild = 0; ichild < num_children; ++ichild) {
    EXPECT_EQ (sub->element_get_level (eclass, c_sub[ichild]), level);
    EXPECT_EQ (sub->element_get_linear_id (eclass, c_sub[ichild], level),
               ref->element_get_linear_id (eclass, c_ref[ichild], level));
  }

  // The children are a family, but not after swapping two of them.
  EXPECT_TRUE (sub->elements_are_family (eclass, c_sub.data ()));
  EXPECT_TRUE (ref->elements_are_family (eclass, c_ref.data ()));
  std::swap (c_sub[0], c_sub[1]);
  std::swap (c_ref[0], c_ref[1]);
  EXPECT_FALSE (sub->elements_are_family (eclass, c_sub.data ()));
  EXPECT_FALSE (ref->elements_are_family (eclass, c_ref.data ()));
  std::swap (c_sub[0], c_sub[1]);
  std::swap (c_ref[0], c_ref[1]);

  // The children at each face
  const int num_faces = ref->element_get_num_faces (eclass, elem_ref);
  for (int iface = 0; iface < num_faces; ++iface) {
    const int num_face_children = ref->element_get_num_face_children (eclass, elem_ref, iface);
    ASSERT_EQ (sub->element_get_num_face_children (eclass, elem_sub, iface), num_face_children);
    std::vector<t8_element_t *> f_sub (num_face_children), f_ref (num_face_children);
    std::vector<int> id_sub (num_face_children), id_ref (num_face_children);
    sub->element_new (eclass, num_face_children, f_sub.data ());
    ref->element_new (eclass, num_face_children, f_ref.data ());
    sub->element_get_children_at_face (eclass, elem_sub, iface, f_sub.data (), num_face_children, id_sub.data ());
    ref->element_get_children_at_face (eclass, elem_ref, iface, f_ref.data (), num_face_children, id_ref.data ());
    EXPECT_EQ (id_sub, id_ref);
    for (int ifc = 0; ifc < num_face_children; ++ifc) {
      EXPECT_EQ (sub->element_get_level (eclass, f_sub[ifc]), level);
      EXPECT_EQ (sub->element_get_linear_id (eclass, f_sub[ifc], level),
                 ref->element_get_linear_id (eclass, f_ref[ifc], level));
    }
    sub->element_destroy (eclass, num_face_children, f_sub.data ());
    ref->element_destroy (eclass, num_face_children, f_ref.data ());
  }

  if (depth > 0) {
    for (int ichild = 0; ichild < num_children; ++ichild) {
      compare_children (sub, ref, eclass, c_sub[ichild], c_ref[ichild], depth - 1);
    }
  }
  sub->element_destroy (eclass, num_children, c_sub.data ());
  ref->element_destroy (eclass, num_children, c_ref.data ());
}

/** Test that the subelement quad scheme behaves like the standalone quad scheme on non-subelements: number of children,
 * levels, linear ids, elements_are_family (true, and false after swapping two children) and the children at each
 * face, for the root, its children and its grandchildren. Catches errors in the forwarding to the underlying scheme.
 */
TEST (gtest_subelement_scheme_non_subelements, children_match_underlying_quad)
{
  const t8_scheme *sub = t8_scheme_new_subelement ();
  const t8_scheme *ref = t8_scheme_new_standalone ();
  t8_element_t *root_sub, *root_ref;
  sub->element_new (T8_ECLASS_QUAD, 1, &root_sub);
  ref->element_new (T8_ECLASS_QUAD, 1, &root_ref);
  sub->set_to_root (T8_ECLASS_QUAD, root_sub);
  ref->set_to_root (T8_ECLASS_QUAD, root_ref);
  compare_children (sub, ref, T8_ECLASS_QUAD, root_sub, root_ref, 2);
  sub->element_destroy (T8_ECLASS_QUAD, 1, &root_sub);
  ref->element_destroy (T8_ECLASS_QUAD, 1, &root_ref);
  sub->unref ();
  ref->unref ();
}

/** Same as children_match_underlying_quad for the subelement triangle scheme, compared with the default triangle
 * scheme.
 */
TEST (gtest_subelement_scheme_non_subelements, children_match_underlying_triangle)
{
  const t8_scheme *sub = t8_scheme_new_subelement ();
  const t8_scheme *ref = t8_scheme_new_default ();
  t8_element_t *root_sub, *root_ref;
  sub->element_new (T8_ECLASS_TRIANGLE, 1, &root_sub);
  ref->element_new (T8_ECLASS_TRIANGLE, 1, &root_ref);
  sub->set_to_root (T8_ECLASS_TRIANGLE, root_sub);
  ref->set_to_root (T8_ECLASS_TRIANGLE, root_ref);
  compare_children (sub, ref, T8_ECLASS_TRIANGLE, root_sub, root_ref, 2);
  sub->element_destroy (T8_ECLASS_TRIANGLE, 1, &root_sub);
  ref->element_destroy (T8_ECLASS_TRIANGLE, 1, &root_ref);
  sub->unref ();
  ref->unref ();
}

/** Parameterized test over the scheme collections and eclasses for the element memory of t8_scheme. */
class gtest_scheme_element_memory: public ::testing::TestWithParam<std::tuple<int, t8_eclass_t>> {
 protected:
  void
  SetUp () override
  {
    scheme = create_collection (std::get<0> (GetParam ()));
    eclass = std::get<1> (GetParam ());
  }

  void
  TearDown () override
  {
    /* All elements were destroyed, so deleting the scheme must not abort. */
    scheme->unref ();
  }

  const t8_scheme *scheme; /**< The scheme collection. */
  t8_eclass_t eclass;      /**< The eclass to test. */
};

/** Test that destroying zero elements works for an eclass for which element_new was never called, so that no pool
 * exists yet. Catches an assertion on a missing pool or an access out of range.
 */
TEST_P (gtest_scheme_element_memory, destroy_zero_elements_without_new)
{
  /* No pool exists yet for this eclass, destroying zero elements must still work. */
  t8_element_t *none[1] = { nullptr };
  scheme->element_destroy (eclass, 0, none);
}

/** Test element_new and element_destroy for 1 and 10 elements, repeated three times so that the pool memory is reused.
 * In debug mode the new elements must be valid, and new quads and triangles must not be subelements. The fixture
 * deletes the scheme at the end, which aborts in debug mode if elements were leaked.
 */
TEST_P (gtest_scheme_element_memory, new_and_destroy_reuse_pool)
{
  for (int irepeat = 0; irepeat < 3; ++irepeat) {
    for (const int num_elements : { 1, 10 }) {
      std::vector<t8_element_t *> elements (num_elements);
      scheme->element_new (eclass, num_elements, elements.data ());
      for (t8_element_t *element : elements) {
        ASSERT_NE (element, nullptr);
#if T8_ENABLE_DEBUG
        EXPECT_TRUE (scheme->element_is_valid (eclass, element));
#endif
        if (eclass == T8_ECLASS_QUAD || eclass == T8_ECLASS_TRIANGLE) {
          EXPECT_FALSE (t8_element_is_subelement (scheme, eclass, element));
        }
      }
      scheme->element_destroy (eclass, num_elements, elements.data ());
    }
  }
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_eclass_scheme_properties, gtest_scheme_element_memory,
                          ::testing::Combine (::testing::Range (0, 3),
                                              ::testing::Range (T8_ECLASS_ZERO, T8_ECLASS_COUNT)),
                          [] (const testing::TestParamInfo<std::tuple<int, t8_eclass_t>> &info) {
                            return std::string (collection_names[std::get<0> (info.param)]) + "_"
                                   + t8_eclass_to_string[std::get<1> (info.param)];
                          });

/** Test that the default quad has toplevel dimension 2 after element_init on a raw buffer filled with garbage, after
 * element_new, and after element_new reuses pool memory that held a quad with toplevel dimension 3. Catches a missing
 * TDIM in release mode, where element_init used to do nothing.
 */
TEST (gtest_default_quad_element_init, sets_toplevel_dimension)
{
  const t8_scheme *scheme = t8_scheme_new_default ();

  /* Garbage in the memory of a raw buffer must not survive element_init. */
  alignas (8) unsigned char buffer[sizeof (t8_pquad_t)];
  std::memset (buffer, 0xAB, sizeof (buffer));
  scheme->element_init (T8_ECLASS_QUAD, 1, reinterpret_cast<t8_element_t *> (buffer));
  EXPECT_EQ (T8_QUAD_GET_TDIM (reinterpret_cast<const t8_pquad_t *> (buffer)), 2);
  scheme->element_deinit (T8_ECLASS_QUAD, 1, reinterpret_cast<t8_element_t *> (buffer));

  /* A quad from the pool, which gets reused, has toplevel dimension 2 as well. */
  t8_element_t *quad;
  scheme->element_new (T8_ECLASS_QUAD, 1, &quad);
  EXPECT_EQ (T8_QUAD_GET_TDIM (reinterpret_cast<const t8_pquad_t *> (quad)), 2);
  T8_QUAD_SET_TDIM (reinterpret_cast<t8_pquad_t *> (quad), 3);
  scheme->element_destroy (T8_ECLASS_QUAD, 1, &quad);
  scheme->element_new (T8_ECLASS_QUAD, 1, &quad);
  EXPECT_EQ (T8_QUAD_GET_TDIM (reinterpret_cast<const t8_pquad_t *> (quad)), 2);
  scheme->element_destroy (T8_ECLASS_QUAD, 1, &quad);

  scheme->unref ();
}

/** Test that root () and the bounds of every eclass scheme are compile time constants: root () is a constant of the
 * element type, get_maxlevel and get_max_num_children are usable in constant expressions and agree with the instance
 * call. Catches a scheme that falls back to a runtime root or runtime bounds.
 */
TYPED_TEST (gtest_eclass_scheme_properties, root_is_constexpr)
{
  using element_type = typename TypeParam::element_type;
  constexpr auto root = TypeParam::root ();
  static_assert (std::is_same_v<decltype (root), const element_type>);
  constexpr int maxlevel = TypeParam::get_maxlevel ();
  constexpr int max_num_children = TypeParam::get_max_num_children ();
  static_assert (maxlevel >= 0);
  static_assert (max_num_children >= 1);

  const TypeParam scheme {};
  EXPECT_EQ (scheme.get_maxlevel (), maxlevel);
  EXPECT_EQ (scheme.get_max_num_children (), max_num_children);
  EXPECT_EQ (scheme.element_get_level (t8_element_handle (&root)), 0);
}

/** Test that set_to_root writes the complete root: A buffer filled with 0xFF gets the same semantic fields as
 * root (), compares equal to root () and, in debug mode, is a valid element. Catches a set_to_root that leaves fields
 * such as the toplevel dimension of quads and hexes untouched.
 */
TYPED_TEST (gtest_eclass_scheme_properties, set_to_root_equals_root)
{
  using element_type = typename TypeParam::element_type;
  const TypeParam scheme {};
  const element_type root = TypeParam::root ();

  alignas (element_type) unsigned char buffer[sizeof (element_type)];
  std::memset (buffer, 0xFF, sizeof (buffer));
  t8_element_t *element = reinterpret_cast<t8_element_t *> (buffer);
  scheme.set_to_root (element);

  EXPECT_EQ (t8_test_semantic_fields (*reinterpret_cast<const element_type *> (buffer)),
             t8_test_semantic_fields (root));
  EXPECT_TRUE (scheme.element_is_equal (element, t8_element_handle (&root)));
#if T8_ENABLE_DEBUG
  EXPECT_TRUE (scheme.element_is_valid (element));
#endif
}

/** Test the semantic fields of root (): toplevel dimension 2 for default quads, 3 for default hexes, pyramid type
 * T8_DPYRAMID_ROOT_TYPE and switch level -1 for default pyramids, subelement type and id 0 for subelements, and
 * level 0 for all schemes.
 */
TYPED_TEST (gtest_eclass_scheme_properties, root_sets_semantic_fields)
{
  using element_type = typename TypeParam::element_type;
  const element_type root = TypeParam::root ();

  if constexpr (std::is_same_v<element_type, p4est_quadrant_t>) {
    EXPECT_EQ (T8_QUAD_GET_TDIM (&root), 2);
  }
  else if constexpr (std::is_same_v<element_type, p8est_quadrant_t>) {
    EXPECT_EQ (root.pad8, 3);
  }
  else if constexpr (std::is_same_v<element_type, t8_dpyramid_t>) {
    EXPECT_EQ (root.pyramid.type, T8_DPYRAMID_ROOT_TYPE);
    EXPECT_EQ (root.switch_shape_at_level, -1);
  }
  else if constexpr (t8_test_is_subelement_element<element_type>::value) {
    EXPECT_EQ (root.subelement_type, 0);
    EXPECT_EQ (root.subelement_id, 0);
  }
  else {
    EXPECT_EQ (t8_test_semantic_fields (root), (std::array<int, 2> { 0, 0 }));
  }
  EXPECT_EQ (TypeParam {}.element_get_level (t8_element_handle (&root)), 0);
}

#if defined(__GNUC__) && !defined(__clang__)
/* GCC 13 cannot bound the tree face that the standalone hex computes at run time and, once everything is inlined in a
 * release build, warns about a coordinate index 2 of the quad face. The index is 2 only for a tree face >= 6, which a
 * hexahedron does not have. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Warray-bounds"
#endif

/** Test that the face functions of every eclass scheme accept a null scheme: For the root and its children, every
 * boundary face of the root tree is computed with element_get_boundary_face and extruded again with
 * element_extrude_face, both with scheme == nullptr, and the result equals the original element. Before the face
 * asserts accepted a null scheme, a debug build dereferenced the null pointer. Skipped for dimension 0 (no faces).
 */
TYPED_TEST (gtest_eclass_scheme_properties, face_functions_accept_null_scheme)
{
  using element_type = typename TypeParam::element_type;
  constexpr t8_eclass_t eclass = TypeParam::get_eclass ();
  if constexpr (t8_eclass_to_dimension[eclass] == 0) {
    GTEST_SKIP () << "Vertices have no faces.";
  }
  else {
    /* The face element is stored in a raw buffer of 24 bytes, the size of the largest element type. The type of the
     * face element depends on the collection, so this test only checks that the element of this eclass scheme fits;
     * the face elements are written by schemes of the same families, whose element types are not larger. */
    constexpr size_t buffer_size = 24;
    static_assert (sizeof (element_type) <= buffer_size);
    const TypeParam scheme {};

    /* The root element and all of its children. */
    const element_type root = TypeParam::root ();
    std::array<element_type, TypeParam::get_max_num_children ()> children;
    std::array<t8_element_t *, TypeParam::get_max_num_children ()> child_handles;
    for (size_t ichild = 0; ichild < children.size (); ++ichild) {
      child_handles[ichild] = t8_element_handle (&children[ichild]);
    }
    const int num_children = scheme.element_get_num_children (t8_element_handle (&root));
    scheme.element_get_children (t8_element_handle (&root), num_children, child_handles.data ());

    std::vector<const element_type *> elements = { &root };
    for (int ichild = 0; ichild < num_children; ++ichild) {
      elements.push_back (&children[ichild]);
    }

    int num_boundary_faces = 0;
    for (const element_type *element : elements) {
      const t8_element_t *handle = t8_element_handle (element);
      for (int face = 0; face < t8_eclass_num_faces[eclass]; ++face) {
        if (!scheme.element_is_root_boundary (handle, face)) {
          continue;
        }
        ++num_boundary_faces;
        alignas (8) unsigned char face_buffer[buffer_size];
        t8_element_t *face_element = reinterpret_cast<t8_element_t *> (face_buffer);
        scheme.element_get_boundary_face (handle, face, face_element, nullptr);

        element_type extruded = TypeParam::root ();
        const int root_face = scheme.element_get_tree_face (handle, face);
        const int face_of_extruded
          = scheme.element_extrude_face (face_element, t8_element_handle (&extruded), root_face, nullptr);
        EXPECT_TRUE (scheme.element_is_equal (handle, t8_element_handle (&extruded)));
        EXPECT_EQ (face_of_extruded, face);
      }
    }
    EXPECT_GT (num_boundary_faces, 0);
  }
}

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif
