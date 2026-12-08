/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element classes in parallel.

  Copyright (C) 2023 the developers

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

#include <gtest/gtest.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <t8_gtest_custom_assertion.hxx>
#include "t8_gtest_dfs_base.hxx"
#include <t8_gtest_macros.hxx>

struct class_child_parent_face: public TestDFS
{
 private:
  /** Compare element_face_get_ancestor_face for every ancestor level with the face obtained by walking up the
   * refinement hierarchy with element_face_get_parent_face and element_get_parent.
   * \param [in] elem   An element.
   * \param [in] face   A face of \a elem.
   */
  void
  check_ancestor_faces (const t8_element_t *elem, const int face) const
  {
    t8_element_t *parent;
    scheme->element_new (eclass, 1, &parent);
    const t8_element_t *current = elem;
    int current_face = face;
    for (int ilevel = scheme->element_get_level (eclass, elem); ilevel >= 0; --ilevel) {
      /* current_face is the reference ancestor face for the ancestor at level ilevel (or -1). */
      EXPECT_EQ (scheme->element_face_get_ancestor_face (eclass, elem, ilevel, face), current_face);
      if (ilevel == 0) {
        break;
      }
      if (current_face != -1) {
        current_face = scheme->element_face_get_parent_face (eclass, current, current_face);
      }
      if (current_face != -1) {
        scheme->element_get_parent (eclass, current, parent);
        current = parent;
      }
    }
    scheme->element_destroy (eclass, 1, &parent);
  }

  void
  check_element () override
  {
    const int num_faces = scheme->element_get_num_faces (eclass, element);
    for (int iface = 0; iface < num_faces; iface++) {
      check_ancestor_faces (element, iface);
      /* Iterate over all faces and determine the facechildren*/
      const int num_face_children = scheme->element_get_num_face_children (eclass, element, iface);
      t8_element_t **children;
      children = T8_TESTSUITE_ALLOC (t8_element_t *, num_face_children);
      scheme->element_new (eclass, num_face_children, children);

      scheme->element_get_children_at_face (eclass, element, iface, children, num_face_children, NULL);

      for (int ifacechild = 0; ifacechild < num_face_children; ifacechild++) {
        /* Iterate over those children and determine the childface corresponding to the parentface */
        const int childface = scheme->element_face_get_child_face (eclass, element, iface, ifacechild);
        ASSERT_NE (childface, -1);
        /* Determine the parentface corresponding to the childface */
        const int parentface = scheme->element_face_get_parent_face (eclass, children[ifacechild], childface);
        /* Check, that this is equal to the face that we started with */
        EXPECT_EQ (iface, parentface);
        const int element_level = scheme->element_get_level (eclass, element);
        // Check the ancestor face function when input is the child and the level of the child.
        // We expect the output face to be the input face
        const int ancestor_face_same_level
          = scheme->element_face_get_ancestor_face (eclass, children[ifacechild], element_level + 1, childface);
        EXPECT_EQ (childface, ancestor_face_same_level);
        // Check the ancestor face function when input is the element level/
        // We expect the output face to be the original face
        const int ancestor_face_one_level_higher
          = scheme->element_face_get_ancestor_face (eclass, children[ifacechild], element_level, childface);
        EXPECT_EQ (iface, ancestor_face_one_level_higher);
      }
      scheme->element_destroy (eclass, num_face_children, children);
      T8_TESTSUITE_FREE (children);
    }
  }

 protected:
  void
  SetUp () override
  {
    /* Setup DFS test */
    dfs_test_setup ();
  }
  void
  TearDown () override
  {
    /* Destroy DFS test */
    dfs_test_teardown ();
  }
};

/** Test, in a DFS over all elements, that face children and parent faces are consistent, and that
 * element_face_get_ancestor_face agrees for every ancestor level with a reference walk up the hierarchy (including
 * the result -1 for faces that are no subface of an ancestor face).
 */
TEST_P (class_child_parent_face, t8_recursive_dfs_child_parent_face)
{
#if T8_TEST_LEVEL_INT >= 1
  const int maxlvl = 4;
#else
  const int maxlvl = 6;
#endif
  check_recursive_dfs_to_max_lvl (maxlvl);
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_child_parent_face, class_child_parent_face, AllSchemes, print_all_schemes);
