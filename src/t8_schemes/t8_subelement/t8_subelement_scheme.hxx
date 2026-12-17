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

/** \file t8_subelement_scheme.hxx
 * Common functionality for schemes that support subelements.
 * Subelements are temporary elements used after common recursive adaptation and are discarded before the next
 * adaptation cycle.
 * Scheme-specific subelement functionality is provided by the corresponding specialization in the specializations
 * folder and this file only implements functionality that is equal for all subelements.
 */
#pragma once

#include <t8.h>
#include <sc_functions.h>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <t8_eclass/t8_eclass.h>
#include "t8_subelement_traits.hxx"
#include <utility>
#include <algorithm>

/* Forward declaration, since only used as pointer here. Do not include t8_scheme.hxx, since it includes this file. */
struct t8_scheme;

/** Scheme for the common functionality of all subelements.
 * Subelements are discarded before the next adaptation cycle and do not have children.
 * \tparam TEclass The element class of the underlying elements which we want to define subelements for.
 *         The subelements themselves could have another eclass.
 * \tparam TSubelementSchemeSpecialization Specialization scheme for the subelements. Every time we need the subelement
 *         logic which is not equal for all subelements, the scheme calls the functionality of this subelement scheme.
 */
template <t8_eclass TEclass, typename TSubelementSchemeSpecialization>
struct t8_subelement_scheme_common: public t8_scheme_helpers<TEclass, TSubelementSchemeSpecialization>
{
 public:
  /** The subelement type used by this subelement scheme defined by a trait. */
  using TSubelementType = typename t8_subelement_traits<TSubelementSchemeSpecialization>::SubelementType;

 protected:
  size_t element_size;  /**< The size in bytes of an element. */
  void *scheme_context; /**< Anonymous implementation context. */

 public:
  // #################################____CONSTRUCTORS & DESTRUCTOR____#################################################

  /** Constructor. */
  t8_subelement_scheme_common () noexcept
    : element_size (sizeof (TSubelementType)), scheme_context (sc_mempool_new (element_size)) {};

  /** Destructor. */
  ~t8_subelement_scheme_common ()
  {
    if (scheme_context != nullptr) {
      SC_ASSERT (((sc_mempool_t *) scheme_context)->elem_count == 0);
      sc_mempool_destroy ((sc_mempool_t *) scheme_context);
    }
  }

  /** Move constructor
   * \param [in,out] other  The scheme to move from. Ownership of its memory pool is transferred
   *                        to the new scheme; \a other is left without a memory pool.
   */
  t8_subelement_scheme_common (t8_subelement_scheme_common &&other) noexcept
    : element_size (other.element_size), scheme_context (std::exchange (other.scheme_context, nullptr))
  {
  }

  /** Move assignment operator
   * \param [in,out] other  The scheme to move from. Ownership of its memory pool is transferred
   *                        to this scheme; \a other is left without a memory pool.
   * \return                A reference to this scheme.
   */
  t8_subelement_scheme_common &
  operator= (t8_subelement_scheme_common &&other) noexcept
  {
    if (this != &other) {
      // Free existing resources of moved-to object
      if (scheme_context) {
        sc_mempool_destroy ((sc_mempool_t *) scheme_context);
      }
      // Transfer ownership of resources
      element_size = other.element_size;
      scheme_context = other.scheme_context;
      // Leave the source object in a valid state
      other.scheme_context = nullptr;
    }
    return *this;
  }

  /** Copy constructor
   * \param [in] other  The scheme to copy.
   */
  t8_subelement_scheme_common (const t8_subelement_scheme_common &other)
    : element_size (other.element_size), scheme_context (sc_mempool_new (other.element_size)) {};

  /** Copy assignment operator
   * \param [in] other  The scheme to copy.
   * \return            A reference to this scheme.
   */
  t8_subelement_scheme_common &
  operator= (const t8_subelement_scheme_common &other)
  {
    if (this != &other) {
      // Free existing resources of assigned-to object
      if (scheme_context) {
        sc_mempool_destroy ((sc_mempool_t *) scheme_context);
      }
      // Copy the values from the source object
      element_size = other.element_size;
      scheme_context = sc_mempool_new (other.element_size);
    }
    return *this;
  }

  // ################################################____GENERAL INFO____###############################################

  /** Return the size of any element.
   * \return The size of an element.
   */
  static constexpr size_t
  get_element_size () noexcept
  {
    return sizeof (TSubelementType);
  }

  /** Returns true, if there is one element in the tree, that does not refine into 2^dim children, false otherwise.
   * \return Always true as subelements may occur.
   */
  static constexpr int
  refines_irregular () noexcept
  {
    return true;  // Potentially there are subelements.
  }

  /** Return the maximum allowed level for any element of a given class.
   * This maxlevel is for the underlying scheme level, the subelement level is independent of this.
   * \return                      The maximum allowed level for elements of class \b ts.
   */
  constexpr int
  get_maxlevel () const noexcept
  {
    return derived ().underlying_scheme.get_maxlevel ();
  }

  // ################################################____SHAPE INFORMATION____##########################################

  /** Compute the number of corners of an element.
   * \param [in] elem The element.
   * \return          The number of corners of \a elem.
   */
  int
  element_get_num_corners (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    if (!element_is_subelement (elem)) {
      return derived ().underlying_scheme.element_get_num_corners (element_to_standalone (elem));
    }
    return t8_eclass_num_vertices[element_get_shape (elem)];
  }

  /** Compute the number of faces of a given element.
   * \param [in] elem The element.
   * \return          The number of faces of \a elem.
   */
  int
  element_get_num_faces (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    if (!element_is_subelement (elem)) {
      return derived ().underlying_scheme.element_get_num_faces (element_to_standalone (elem));
    }
    return t8_eclass_num_faces[element_get_shape (elem)];
  }

  /** Compute the maximum number of faces of a given element and all of its descendants.
   * \param [in] elem The element.
   * \return          The maximum number of faces of \a elem and its descendants.
   */
  int
  element_get_max_num_faces (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    return std::max (derived ().underlying_scheme.element_get_max_num_faces (element_to_standalone (elem)),
                     TSubelementSchemeSpecialization::subelement_get_max_num_faces (as_subelement (elem)));
  }

  /** Return the shape of an allocated element.
   * \param [in] elem     The element to be considered
   * \return              The shape of the element as an eclass.
   */
  t8_element_shape_t
  element_get_shape (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    if (!element_is_subelement (elem)) {
      return derived ().underlying_scheme.element_get_shape (element_to_standalone (elem));
    }
    return TSubelementSchemeSpecialization::subelement_get_shape (as_subelement (elem));
  }

  /** Return the corner number of an element's face corner.
   * \param [in] element  The element.
   * \param [in] face     A face index for \a element.
   * \param [in] corner   A corner index for the face 0 <= \a corner < num_face_corners.
   * \return              The corner number of the \a corner-th vertex of \a face.
   */
  int
  element_get_face_corner (const t8_element_t *element, const int face, const int corner) const noexcept
  {
    T8_ASSERT (element_is_valid (element));
    if (!element_is_subelement (element)) {
      return derived ().underlying_scheme.element_get_face_corner (element_to_standalone (element), face, corner);
    }
    T8_ASSERT (0 <= face && face < element_get_num_faces (element));
    T8_ASSERT (0 <= corner && corner < T8_ELEMENT_NUM_CORNERS[element_get_face_shape (element, face)]);
    return t8_face_vertex_to_tree_vertex[element_get_shape (element)][face][corner];
  }

  /** Not implemented for this scheme.
   * \param [in] element  The element.
   * \param [in] corner   A corner index for the face.
   * \param [in] face     A face index for \a corner.
   * \return              The face number of the \a face-th face at \a corner.
   */
  static int
  element_get_corner_face ([[maybe_unused]] const t8_element_t *element, [[maybe_unused]] const int corner,
                           [[maybe_unused]] const int face) noexcept
  {
    SC_ABORT ("element_get_corner_face is not implemented for subelements yet.\n");
  }

  /** Compute the shape of the face of an element.
   * \param [in] elem     The element.
   * \param [in] face     A face of \a elem.
   * \return              The element shape of the face.
   */
  t8_element_shape_t
  element_get_face_shape (const t8_element_t *elem, const int face) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    T8_ASSERT (0 <= face && face < element_get_num_faces (elem));
    if (!element_is_subelement (elem)) {
      return derived ().underlying_scheme.element_get_face_shape (element_to_standalone (elem), face);
    }
    return (t8_element_shape_t) t8_eclass_face_types[element_get_shape (elem)][face];
  }

  /** Return the level of a particular element.
   * \note By convention, subelements have the same level as their parent.
   *       Subelements have their own "subelement level" in the refinement tree.
   *       This level is only for the underlying refinement scheme.
   * \param [in] elem    The element whose level should be returned.
   * \return             The level of \b elem.
   */
  int
  element_get_level (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    return derived ().underlying_scheme.element_get_level (element_to_standalone (elem));
  }

  // ################################################____GENERAL HELPERS____############################################

  /** Copy all entries of \b source to \b dest. \b dest must be an existing
   *  element. No memory is allocated by this function.
   * \param [in] source The element whose entries will be copied to \b dest.
   * \param [in,out] dest This element's entries will be overwritten by the entries of \b source.
   * \note \a source and \a dest may point to the same element.
   */
  void
  element_copy (const t8_element_t *source, t8_element_t *dest) const noexcept
  {
    T8_ASSERT (element_is_valid (source));
    if (source == dest)
      return;
    memcpy (as_subelement (dest), as_subelement (source), sizeof (TSubelementType));
    T8_ASSERT (element_is_valid (dest));
  }

  /** Check if two elements are equal.
  * \param [in] elem1  The first element.
  * \param [in] elem2  The second element.
  * \return            true if the elements are equal, false if they are not equal
  */
  int
  element_is_equal (const t8_element_t *elem1, const t8_element_t *elem2) const noexcept
  {
    T8_ASSERT (element_is_valid (elem1) && element_is_valid (elem2));
    const auto *el1 = as_subelement (elem1);
    const auto *el2 = as_subelement (elem2);
    if (el1->subelement_type != el2->subelement_type || el1->subelement_id != el2->subelement_id) {
      return 0;
    }
    return derived ().underlying_scheme.element_is_equal (subelement_to_standalone (el1),
                                                          subelement_to_standalone (el2));
  }

  // ################################################____REFINEMENT____################################################
  /** Create the root element.
   * \param [in,out] elem The element that is filled with the root.
   */
  void
  set_to_root (t8_element_t *elem) const noexcept
  {
    auto *subelement = as_subelement (elem);
    unset_subelement_values (subelement);
    derived ().underlying_scheme.set_to_root (subelement_to_standalone (subelement));
  }

  /** Compute the parent of a given element \b elem and store it in \b parent.
   *  \b parent needs to be an existing element. No memory is allocated by this function. \b elem and \b parent can
   *  point to the same element, then the entries of \b elem are overwritten by the ones of its parent.
   * \param [in] elem   The element whose parent will be computed.
   * \param [in,out] parent This element's entries will be overwritten by those of \b elem's parent.
   *                    The storage for this element must exist and match the element class of the parent.
   */
  void
  element_get_parent (const t8_element_t *elem, t8_element_t *parent) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    const auto *subelement = as_subelement (elem);
    auto *parent_subelement = as_subelement (parent);
    unset_subelement_values (parent_subelement);
    if (element_is_subelement (elem)) {
      // For subelements, the parent is the element from which they are refined.
      derived ().underlying_scheme.element_copy (subelement_to_standalone (subelement),
                                                 subelement_to_standalone (parent_subelement));
      return;
    }
    derived ().underlying_scheme.element_get_parent (subelement_to_standalone (subelement),
                                                     subelement_to_standalone (parent_subelement));
  }

  /** Compute the number of siblings of an element. That is the number of elements with the same parent (if available).
   * \param [in] elem The element.
   * \return          The number of siblings of \a element.
   * Note that this number is >= 1, since we count the element itself as a sibling..
   */
  int
  element_get_num_siblings (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    if (!element_is_subelement (elem)) {
      return derived ().underlying_scheme.element_get_num_siblings (element_to_standalone (elem));
    }
    return derived ().subelement_get_num_children (elem, as_subelement (elem)->subelement_type);
  }

  /** Not implemented for this scheme
   * \param [in] elem   The element whose sibling will be computed.
   * \param [in] sibid  The id of the sibling computed.
   * \param [in,out] sibling This element's entries will be overwritten by those of \b elem's sibid-th sibling.
   */
  static void
  element_get_sibling ([[maybe_unused]] const t8_element_t *elem, [[maybe_unused]] const int sibid,
                       [[maybe_unused]] t8_element_t *sibling) noexcept
  {
    SC_ABORT ("element_get_sibling not implemented yet.\n");
  }

  /** As subelements are discarded before the next adaptation cycle, they do not have children.
   * \param [in] elem     This must be a valid element, bigger than maxlevel.
   * \param [in] childid  The number of the child to construct.
   * \param [in,out] child        The storage for this element must exist and match the element class of the child.
   */
  void
  element_get_child (const t8_element_t *elem, const int childid, t8_element_t *child) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem), "element_get_child: Cannot construct child of a subelement.\n");
    derived ().underlying_scheme.element_get_child (element_to_standalone (elem), childid,
                                                    element_to_standalone (child));
  }

  /** Return the number of children of an element when it is refined. Non-subelement case,
   * where just the underlying scheme is used.
   * \param [in] elem   The element whose number of children is returned.
   * \return            The number of children of \a elem if it is to be refined.
   */
  int
  element_get_num_children (const t8_element_t *elem) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_num_children: Cannot construct child of a subelement.\n");
    return derived ().underlying_scheme.element_get_num_children (element_to_standalone (elem));
  }

  /** The number of subelements an element is refined into for a specific type.
   * \param [in] elem   The element whose number of children is returned.
   * \param [in] subelement_type The subelement type used for refinement.
   * \return                     The number of subelements of type \a subelement_type.
   */
  int
  element_get_num_children (const t8_element_t *elem, int subelement_type) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_num_children: Cannot refine a subelement into subelements.\n");
    if (subelement_type == 0) {
      return derived ().underlying_scheme.element_get_num_children (element_to_standalone (elem));
    }
    T8_ASSERT (1 <= subelement_type
               && subelement_type <= TSubelementSchemeSpecialization::subelement_get_number_of_valid_types ());
    return derived ().subelement_get_num_children (elem, subelement_type);
  }

  /** Return the max number of children of an eclass.
   * \return Maximum number of possible children (maximum of normal refinement and subelement refinement).
   */
  int
  get_max_num_children () const noexcept
  {
    return std::max (derived ().underlying_scheme.get_max_num_children (),
                     TSubelementSchemeSpecialization::subelement_get_max_num_children ());
  }

  /**
   * Indicates if an element is refinable. Possible reasons for being not refinable could be
   * that the element has reached its max level or is a subelement.
   * \param [in] elem   The element to check.
   * \return            True if the element is refinable.
   */
  bool
  element_is_refinable (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    if (element_is_subelement (elem)) {
      // Subelements are not refinable, as they are discarded for the next adaptation cycle.
      return false;
    }
    return derived ().underlying_scheme.element_get_level (element_to_standalone (elem)) < get_maxlevel ();
  }

  /** Construct all children of a given element. Not possible for subelements as they have no children.
   * \param [in] elem     This must be a valid element, bigger than maxlevel.
   * \param [in] length   The length of the output array \a c must match the number of children.
   *                      See \ref element_get_num_children.
   * \param [in,out] c    The storage for these \a length elements must exist and match the element class in
   *                      the children's ordering. On output, all children are valid.
   * It is valid to call this function with elem = c[0].
   */
  void
  element_get_children (const t8_element_t *elem, const int length, t8_element_t *c[]) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem), "element_get_children: Cannot construct child of a subelement.\n");
    T8_ASSERT (element_is_valid (elem));
    const auto *subelement = as_subelement (elem);

    t8_element_t **standalone_children_ptrs = T8_ALLOC (t8_element_t *, length);
    for (int ichild = 0; ichild < length; ++ichild) {
      auto *child = as_subelement (c[ichild]);
      standalone_children_ptrs[ichild] = subelement_to_standalone (child);
      unset_subelement_values (child);
    }
    derived ().underlying_scheme.element_get_children (subelement_to_standalone (subelement), length,
                                                       standalone_children_ptrs);
    T8_FREE (standalone_children_ptrs);
  }

  /** This defines how an element is refined in subelements using a specified subelement type.
   * \param [in] elem The element to be refined.
   * \param [in] length   The length of the output array \a c must match the number of subelements.
   *                      See \ref element_get_num_children.
   * \param [in, out] c An array of allocated elements that will be filled with the subelements of \a elem.
   * \param [in] subelem_type The subelement type to be used for refinement.
   */
  void
  element_get_children (const t8_element_t *elem, const int length, t8_element_t *c[], int subelem_type) const noexcept
  {
    if (subelem_type == 0) {
      element_get_children (elem, length, c);
      return;
    }
    SC_CHECK_ABORT (length == element_get_num_children (elem, subelem_type),
                    "element_get_children: given length is not fitting the number of children.");
    derived ().subelement_get_children (elem, length, c, subelem_type);
  }

  /** Compute the child id of an element.
   * \param [in] elem     This must be a valid element.
   * \return              The child id of elem.
   */
  int
  element_get_child_id (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    const auto *subelement = as_subelement (elem);
    if (element_is_subelement (elem)) {
      // For subelements, the child id is the subelement id.
      return subelement->subelement_id;
    }
    return derived ().underlying_scheme.element_get_child_id (subelement_to_standalone (subelement));
  }

  /** Compute the ancestor id of an element, that is the child id at a given level.
   * \param [in] elem     This must be a valid element.
   * \param [in] level    A refinement level. Must satisfy \a level < elem.level
   * \return              The child_id of \a elem in regard to its \a level ancestor.
   */
  int
  element_get_ancestor_id (const t8_element_t *elem, const t8_element_level level) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem), "element_get_ancestor_id is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_get_ancestor_id (element_to_standalone (elem), level);
  }

  /** Query whether a given set of elements is a family or not.
   * \param [in] fam      An array of as many elements as an element of class
   *                      \b ts has siblings.
   * \return              Zero if \b fam is not a family, nonzero if it is.
   * \note level 0 elements do not form a family.
   */
  int
  elements_are_family (const t8_element_t *const *fam) const noexcept
  {
    const int num_siblings = element_get_num_siblings (fam[0]);
#if T8_ENABLE_DEBUG
    for (int isib = 0; isib < num_siblings; isib++) {
      T8_ASSERT (element_is_valid (fam[isib]));
    }
#endif
    /* If the first element is a subelement, the remaining elements also have to be subelements and the standalone
     * elements must be equal. */
    if (element_is_subelement (fam[0])) {
      auto element_0 = element_to_standalone (fam[0]);
      for (int isib = 1; isib < num_siblings; ++isib) {
        if (!element_is_subelement (fam[isib])
            || !derived ().underlying_scheme.element_is_equal (element_0, element_to_standalone (fam[isib]))) {
          return 0;
        }
      }
      return 1;
    }
    /* If the first element is no subelement, the remaining elements should not be subelements and
     * they must form a family. */
    const t8_element_t **standalone_children_ptrs = T8_ALLOC (const t8_element_t *, num_siblings);
    for (int isib = 0; isib < num_siblings; ++isib) {
      if (element_is_subelement (fam[isib])) {
        T8_FREE (standalone_children_ptrs);
        return 0;
      }
      standalone_children_ptrs[isib] = element_to_standalone (fam[isib]);
    }

    bool are_family = derived ().underlying_scheme.elements_are_family (standalone_children_ptrs);
    T8_FREE (standalone_children_ptrs);
    return are_family;
  }

  /** Query whether element A is an ancestor of the element B.
   * An element A is ancestor of an element B if A == B or if B can
   * be obtained from A via successive refinement.
   * \param [in] element_A An element of class \a eclass in scheme \a scheme.
   * \param [in] element_B An element of class \a eclass in scheme \a scheme.
   * \return     True if and only if \a element_A is an ancestor of \a element_B.
  */
  bool
  element_is_ancestor (const t8_element_t *element_A, const t8_element_t *element_B) const noexcept
  {
    T8_ASSERT (element_is_valid (element_A));
    T8_ASSERT (element_is_valid (element_B));
    if (element_is_equal (element_A, element_B)) {
      return true;
    }
    if (element_is_subelement (element_A)) {
      // Subelements are not ancestors of any element, as they are discarded for the next adaptation cycle.
      // B could be a subelement if the underlying element is an ancestor of A.
      return false;
    }
    return derived ().underlying_scheme.element_is_ancestor (element_to_standalone (element_A),
                                                             element_to_standalone (element_B));
  }

  /** Compute the nearest common ancestor of two elements. Not implemented yet.
   * \param [in] elem1    The first of the two input elements.
   * \param [in] elem2    The second of the two input elements.
   * \param [in,out] nca  The storage for this element must exist and match the element class of the child.
   *                      On output the unique nearest common ancestor of \b elem1 and \b elem2.
   */
  void
  element_get_nca ([[maybe_unused]] const t8_element_t *elem1, [[maybe_unused]] const t8_element_t *elem2,
                   [[maybe_unused]] t8_element_t *nca) const noexcept
  {
    SC_CHECK_ABORT ((!element_is_subelement (elem1)) && (!element_is_subelement (elem2)),
                    "element_get_nca is not implemented for subelements yet.\n");
    derived ().underlying_scheme.element_get_nca (element_to_standalone (elem1), element_to_standalone (elem2),
                                                  element_to_standalone (nca));
  }

  /** Compute the first descendant of a given element.
   * The first descendant of a subelement is the descendant of the parent element,
   * as they are discarded for the next adaptation cycle.
   * \param [in] elem     The element whose descendant is computed.
   * \param [out] desc    The first element in a uniform refinement of \a elem of the given level.
   * \param [in] level    The level, at which the descendant is computed.
   */
  void
  element_get_first_descendant (const t8_element_t *elem, t8_element_t *desc,
                                const t8_element_level level) const noexcept
  {
    derived ().underlying_scheme.element_get_first_descendant (element_to_standalone (elem),
                                                               element_to_standalone (desc), level);
    unset_subelement_values (as_subelement (desc));
  }

  /** Compute the last descendant of a given element.
   * The last descendant of a subelement is the descendant of the parent element,
   * as they are discarded for the next adaptation cycle.
   * \param [in] elem     The element whose descendant is computed.
   * \param [out] desc    The last element in a uniform refinement of \a elem of the given level.
   * \param [in] level    The level, at which the descendant is computed.
   */
  void
  element_get_last_descendant (const t8_element_t *elem, t8_element_t *desc,
                               const t8_element_level level) const noexcept
  {
    derived ().underlying_scheme.element_get_last_descendant (element_to_standalone (elem),
                                                              element_to_standalone (desc), level);
    unset_subelement_values (as_subelement (desc));
  }

  // ################################################____FACE REFINEMENT____############################################

  /** Return the number of children of an element's face when the element is refined.
   * \note This is not implemented for subelements.
   * \param [in] elem   The element whose face is considered.
   * \param [in] face   A face of \a elem.
   * \return            The number of children of \a face if \a elem is to be refined.
   */
  int
  element_get_num_face_children ([[maybe_unused]] const t8_element_t *elem,
                                 [[maybe_unused]] const int face) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_num_face_children is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_get_num_face_children (element_to_standalone (elem), face);
  }

  /** Given an element and a face of the element, compute all children of the element that touch the face.
   * \note This is not implemented for subelements.
   * \param [in] elem     The element.
   * \param [in] face     A face of \a elem.
   * \param [in,out] children Allocated elements, in which the children of \a elem that share a face with
   *                          \a face are stored. They will be stored in order of their linear id.
   * \param [in] num_children The number of elements in \a children. Must match the number of children
   *                          that touch \a face. See \ref element_get_num_face_children.
   * \param [in,out] child_indices If not NULL, an array of num_children integers must be given,
   *                      on output its i-th entry is the child_id of the i-th face_child.
   * It is valid to call this function with elem = children[0].
   */
  void
  element_get_children_at_face ([[maybe_unused]] const t8_element_t *elem, const int face, t8_element_t *children[],
                                const int num_children, [[maybe_unused]] int *child_indices) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_children_at_face is not implemented for subelements yet.\n");
    t8_element_t **standalone_children_ptrs = T8_ALLOC (t8_element_t *, num_children);
    for (int ichild = 0; ichild < num_children; ++ichild) {
      auto *child = as_subelement (children[ichild]);
      standalone_children_ptrs[ichild] = subelement_to_standalone (child);
      unset_subelement_values (child);
    }
    derived ().underlying_scheme.element_get_children_at_face (element_to_standalone (elem), face,
                                                               standalone_children_ptrs, num_children, child_indices);
    T8_FREE (standalone_children_ptrs);
  }

  /** Given a face of an element and a child number of a child of that face, return the face number
    * of the child of the element that matches the child face.
    * \note This is not implemented for subelements.
    * \param [in]  elem    The element.
    * \param [in]  face    Then number of the face.
    * \param [in]  face_child A number 0 <= \a face_child < num_face_children, specifying a child of \a elem that
    *                         shares a face with \a face. These children are counted in linear order.
    *                        This coincides with the order of children from a call to \ref element_get_children_at_face.
    * \return              The face number of the face of a child of \a elem that coincides with \a face_child.
    */
  int
  element_face_get_child_face ([[maybe_unused]] const t8_element_t *elem, const int face,
                               [[maybe_unused]] const int face_child) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_face_get_child_face is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_face_get_child_face (element_to_standalone (elem), face, face_child);
  }

  /** Given a face of an element return the face number of the parent of the element that matches the element's face.
    * \note This is not implemented for subelements.
    * \param [in]  elem    The element.
    * \param [in]  face    Then number of the face.
    * \return              If \a face of \a elem is also a face of \a elem's parent, the face number of this face.
    *                      Otherwise -1.
    * \note For the root element this function always returns \a face.
    */
  int
  element_face_get_parent_face ([[maybe_unused]] const t8_element_t *elem, const int face) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_face_get_parent_face is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_face_get_parent_face (element_to_standalone (elem), face);
  }

  /** Construct the first descendant of an element at a given level that touches a given face.
   * \note This is not implemented for subelements.
   * \param [in] elem      The input element.
   * \param [in] face      A face of \a elem.
   * \param [in, out] first_desc An allocated element. This element's data will be filled with the data of the first
   *                       descendant of \a elem that shares a face with \a face.
   * \param [in] level     The level, at which the first descendant is constructed
   */
  void
  element_get_first_descendant_face (const t8_element_t *elem, const int face, t8_element_t *first_desc,
                                     const t8_element_level level) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_first_descendant_face is not implemented for subelements yet.\n");
    derived ().underlying_scheme.element_get_first_descendant_face (element_to_standalone (elem), face,
                                                                    element_to_standalone (first_desc), level);
  }

  /** Construct the last descendant of an element at a given level that touches a given face.
   * \note This is not implemented for subelements.
   * \param [in] elem      The input element.
   * \param [in] face      A face of \a elem.
   * \param [in, out] last_desc An allocated element. This element's data will be filled with the data of the last
   *                       descendant of \a elem that shares a face with \a face.
   * \param [in] level     The level, at which the last descendant is constructed
   */
  void
  element_get_last_descendant_face ([[maybe_unused]] const t8_element_t *elem, const int face, t8_element_t *last_desc,
                                    const t8_element_level level) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_last_descendant_face is not implemented for subelements yet.\n");
    derived ().underlying_scheme.element_get_last_descendant_face (element_to_standalone (elem), face,
                                                                   element_to_standalone (last_desc), level);
  }

  // ################################################____FACE NEIGHBOR____##############################################

  /** Compute whether a given element shares a given face with its root tree.
   * \note This is not implemented for subelements.
   * \param [in] elem     The input element.
   * \param [in] face     A face of \a elem.
   * \return              True if \a face is a subface of the element's root element.
   * \note You can compute the corresponding face number of the tree via \ref element_get_tree_face.
   */
  int
  element_is_root_boundary (const t8_element_t *elem, const int face) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_is_root_boundary is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_is_root_boundary (element_to_standalone (elem), face);
  }

  /** Given an element and a face of this element. If the face lies on the tree boundary, return the face number
   *  of the tree face. If not the return value is arbitrary.
   *  You can call \ref t8_element_is_root_boundary to query whether the face is at the tree boundary.
   * \note This is not implemented for subelements.
   * \param [in] elem     The element.
   * \param [in] face     The index of a face of \a elem.
   * \return The index of the tree face that \a face is a subface of, if \a face is on a tree boundary.
   *         Any arbitrary integer if \a is not at a tree boundary.
   * \warning The return value may look like a valid face of the tree even if the element does not lie on the root boundary.
   */
  int
  element_get_tree_face (const t8_element_t *elem, const int face) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem), "element_get_tree_face is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_get_tree_face (element_to_standalone (elem), face);
  }

  /** Construct the face neighbor of a given element if this face neighbor is inside the root tree. Return 0 otherwise.
   * \note This is not implemented for subelements.
   * \param [in] elem The element to be considered.
   * \param [in,out] neigh If the face neighbor of \a elem along \a face is inside the root tree, this element's data
   *                  is filled with the data of the face neighbor. Otherwise the data can be modified arbitrarily.
   * \param [in] face The number of the face along which the neighbor should be constructed.
   * \param [out] neigh_face The number of \a face as viewed from \a neigh.
   *                  An arbitrary value, if the neighbor is not inside the root tree.
   * \return          True if \a neigh is inside the root tree.
   *                  False if not. In this case \a neigh's data can be arbitrary on output.
   */
  int
  element_get_face_neighbor_inside (const t8_element_t *elem, t8_element_t *neigh, const int face,
                                    int *neigh_face) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_face_neighbor_inside is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_get_face_neighbor_inside (
      element_to_standalone (elem), element_to_standalone (neigh), face, neigh_face);
  }

  // ######################################____TREE FACE TRANSFORMATION____#############################################

  /** \note This is not implemented for this scheme.
   *  \param [in] elem1
   *  \param [in,out] elem2
   *  \param [in] orientation
   *  \param [in] sign
   *  \param [in] is_smaller_face
   */
  static void
  element_transform_face ([[maybe_unused]] const t8_element_t *elem1, [[maybe_unused]] t8_element_t *elem2,
                          [[maybe_unused]] const int orientation, [[maybe_unused]] const int sign,
                          [[maybe_unused]] const int is_smaller_face) noexcept
  {
    SC_ABORT ("Not implemented.\n");
  }

  /** Given a boundary face inside a root tree's face construct
   *  the element inside the root tree that has the given face as a face.
   * \note This is not implemented for subelements.
   * \param [in] face       A face element.
   * \param [in,out] elem   An allocated element. The entries will be filled with
   *                       the data of the element that has \a face as a face and
   *                       lies within the root tree.
   * \param [in] root_face  The index of the face of the root tree in which \a face lies.
   * \param [in] scheme     The scheme collection with a scheme for the eclass of the face.
   * \return                The face number of the face of \a elem that coincides with \a face.
   */
  int
  element_extrude_face ([[maybe_unused]] const t8_element_t *face, [[maybe_unused]] t8_element_t *elem,
                        [[maybe_unused]] const int root_face, [[maybe_unused]] const t8_scheme *scheme) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem), "element_extrude_face is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_extrude_face (element_to_standalone (face),
                                                              element_to_standalone (elem), root_face, scheme);
  }

  /** \note This is not implemented for this scheme.
   * \param [in] elem
   * \param [in] face
   * \param [in,out] boundary
   * \param [in] scheme
   */
  void
  element_get_boundary_face ([[maybe_unused]] const t8_element_t *elem, [[maybe_unused]] const int face,
                             [[maybe_unused]] t8_element_t *boundary,
                             [[maybe_unused]] const t8_scheme *scheme) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem),
                    "element_get_boundary_face is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_get_boundary_face (element_to_standalone (elem), face,
                                                                   element_to_standalone (boundary), scheme);
  }

  // ################################################____LINEAR ID____################################################

  /** Initialize the entries of an allocated element according to a given linear id in a uniform refinement.
   * \note A uniform refinement contains no subelements. The result is always a regular element (subelement_type 0).
   * \param [in,out] elem The element whose entries will be set.
   * \param [in] level    The level of the uniform refinement to consider.
   * \param [in] id       The linear id. id must fulfil 0 <= id < 'number of leaves in the uniform refinement'
   */
  void
  element_set_linear_id (t8_element_t *elem, const t8_element_level level, t8_linearidx_t id) const noexcept
  {
    unset_subelement_values (as_subelement (elem));
    derived ().underlying_scheme.element_set_linear_id (element_to_standalone (elem), level, id);
    T8_ASSERT (element_is_valid (elem));
  }

  /** Compute the linear id of a given element in a hypothetical uniform refinement of a given level.
   * \note The linear id of a subelement equals the linear id of its parent!
   *       Therefore, all subelements of the same parent have the same linear id.
   * \param [in] elem     The element whose id we compute.
   * \param [in] level    The level of the uniform refinement to consider.
   * \return              The linear id of the element.
   */
  t8_linearidx_t
  element_get_linear_id (const t8_element_t *elem, const t8_element_level level) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    T8_ASSERT (0 <= level && level <= get_maxlevel ());
    return derived ().underlying_scheme.element_get_linear_id (element_to_standalone (elem), level);
  }

  /** Construct the successor in a uniform refinement of a given element.
   * \note This is not implemented for subelements.
   * \param [in] elem1    The element whose successor should be constructed.
   * \param [in,out] elem2  The element whose entries will be set.
   */
  void
  element_construct_successor (const t8_element_t *elem1, t8_element_t *elem2) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem1),
                    "element_construct_successor is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_construct_successor (element_to_standalone (elem1),
                                                                     element_to_standalone (elem2));
  }

  /** Count how many leaf descendants of a given uniform level an element would produce.
   * \note This is not implemented for subelements.
   * \param [in] elem  The element to be checked.
   * \param [in] level A refinement level.
   * \return Suppose \a elem is uniformly refined up to level \a level. The return value
   * is the resulting number of elements (of the given level).
   * If \a level < element_get_level(elem), the return value should be 0.
   */
  t8_gloidx_t
  element_count_leaves (const t8_element_t *elem, const t8_element_level level) const noexcept
  {
    SC_CHECK_ABORT (!element_is_subelement (elem), "element_count_leaves is not implemented for subelements yet.\n");
    return derived ().underlying_scheme.element_count_leaves (element_to_standalone (elem), level);
  }

  /** Count how many leaf descendants of a given uniform level the root element will produce.
   * \param [in] level A refinement level.
   * \return The value of \ref t8_element_count_leaves if the input element
   *      is the root (level 0) element.
   */
  t8_gloidx_t
  count_leaves_from_root (const t8_element_level level) const noexcept
  {
    return derived ().underlying_scheme.count_leaves_from_root (level);
  }

  /** Compare two elements by their position on the space-filling curve.
   * Subelements of the underlying element are ordered by their subelement_id.
   * \param [in] elem1  The first element.
   * \param [in] elem2  The second element.
   * \return <0 if elem1 < elem2, 0 if equal, >0 if elem1 > elem2.
   */
  int
  element_compare (const t8_element_t *elem1, const t8_element_t *elem2) const noexcept
  {
    T8_ASSERT (element_is_valid (elem1) && element_is_valid (elem2));
    const int compare_standalone
      = derived ().underlying_scheme.element_compare (element_to_standalone (elem1), element_to_standalone (elem2));
    if (compare_standalone != 0) {
      return compare_standalone;
    }
    SC_CHECK_ABORT (
      as_subelement (elem1)->subelement_type == as_subelement (elem2)->subelement_type,
      "ERROR: Cannot compare two subelements with the same parent element but different subelement types.");
    // Same underlying element: subelements are ordered by id.
    return as_subelement (elem1)->subelement_id - as_subelement (elem2)->subelement_id;
  }
  // ################################################____VISUALIZATION____##############################################

  /** Compute the coordinates of a given element vertex inside a reference tree
   *  that is embedded into [0,1]^d (d = dimension).
   *   \param [in] elem      The element to be considered.
   *   \param [in] vertex    The id of the vertex whose coordinates shall be computed.
   *   \param [out] coords   An array of at least as many doubles as the element's dimension
   *                         whose entries will be filled with the coordinates of \a vertex.
   */
  void
  element_get_vertex_reference_coords (const t8_element_t *elem, const int vertex, double coords[]) const noexcept
  {
    T8_ASSERT (element_is_valid (elem));
    if (element_is_subelement (elem)) {
      T8_ASSERT (0 <= vertex && vertex < element_get_num_corners (elem));
      /* The vertices are the images of the corners of the reference element of the subelement shape. */
      const t8_element_shape_t shape = element_get_shape (elem);
      derived ().subelement_get_reference_coords (elem, t8_element_corner_ref_coords[shape][vertex], 1, coords);
      return;
    }
    derived ().underlying_scheme.element_get_vertex_reference_coords (element_to_standalone (elem), vertex, coords);
  }

  /** Convert a point in the reference space of an element to a point in the reference space of the tree.
   * \param [in] elem         The element.
   * \param [in] ref_coords   The coordinates \f$ [0,1]^\mathrm{dim} \f$ of the point in the reference space
   *                          of the element.
   * \param [in] num_coords   The number of coordinates to evaluate.
   * \param [out] out_coords  The coordinates of the point in the reference space of the tree.
   */
  void
  element_get_reference_coords (const t8_element_t *elem, const double *ref_coords, const size_t num_coords,
                                double *out_coords) const noexcept
  {
    if (element_is_subelement (elem)) {
      derived ().subelement_get_reference_coords (elem, ref_coords, num_coords, out_coords);
    }
    else {
      derived ().underlying_scheme.element_get_reference_coords (element_to_standalone (elem), ref_coords, num_coords,
                                                                 out_coords);
    }
  }

  // ################################################____MEMORY____################################################

  /** Allocate memory for an array of elements of a given class and initialize them.
   * \param [in] length   The number of elements to be allocated.
   * \param [in,out] elems On input an array of \b length many unallocated element pointers.
   *                      On output all these pointers will point to an allocated and initialized element.
   * \note Not every element that is created in t8code will be created by a call to this function. However, if an
   *  element is not created using \ref element_new, then it is guaranteed that \ref element_init is called on it.
   * \note In debugging mode, an element that was created with \ref element_new must pass \ref element_is_valid.
   * \note If an element was created by \ref element_new then \ref element_init may not be called for it.
   *   Thus, \ref element_new should initialize an element in the same way as a call to \ref element_init would.
   * \see element_init
   * \see element_is_valid
   */
  void
  element_new (const int length, t8_element_t **elems) const noexcept
  {
    T8_ASSERT (this->scheme_context != NULL);
    T8_ASSERT (0 <= length);
    T8_ASSERT (elems != NULL);
    for (int i = 0; i < length; ++i) {
      elems[i] = (t8_element_t *) sc_mempool_alloc ((sc_mempool_t *) this->scheme_context);
    }
    /* For other schemes, we only set sensible data in debug mode. For subelements, it is important that we always set
     * the subelement id and type to zero for new elements. */
    for (int i = 0; i < length; i++) {
      element_init (1, elems[i]);
    }
  }

  /** Initialize an array of allocated elements.
   * \param [in] length   The number of elements to be initialized.
   * \param [in,out] elems On input an array of \b length many allocated elements.
   * \note In debugging mode, an element that was passed to \ref element_init must pass \ref element_is_valid.
   * \note If an element was created by \ref element_new then \ref element_init may not be called for it.
   *  Thus, \ref element_new should initialize an element in the same way as a call to \ref element_init would.
   * \see element_new
   * \see element_is_valid
   */
  void
  element_init ([[maybe_unused]] const int length, [[maybe_unused]] t8_element_t *elems) const noexcept
  {
    TSubelementType *subelement = (TSubelementType *) elems;
    for (int ielem = 0; ielem < length; ielem++) {
      unset_subelement_values (subelement + ielem);
      derived ().underlying_scheme.element_init (1, subelement_to_standalone (subelement + ielem));
      T8_ASSERT (element_is_valid ((t8_element_t *) (subelement + ielem)));
    }
  }

  /** Deinitialize an array of allocated elements.
   * \param [in] length   The number of elements to be deinitialized.
   * \param [in,out] elems On input an array of \a length many allocated and initialized elements, on output an array of
   *                       \a length many allocated, but not initialized elements.
   * \note Call this function if you called element_init on the element pointers.
   * \see element_init
   */
  void
  element_deinit ([[maybe_unused]] const int length, [[maybe_unused]] t8_element_t *elems) const noexcept
  {
    TSubelementType *subelement = (TSubelementType *) elems;
    for (int ielem = 0; ielem < length; ielem++) {
      T8_ASSERT (element_is_valid ((t8_element_t *) (subelement + ielem)));
      derived ().underlying_scheme.element_deinit (1, subelement_to_standalone (subelement + ielem));
    }
  }

  /** Deallocate an array of elements.
   * \param [in] length   The number of elements in the array.
   * \param [in,out] elems On input an array of \b length many allocated element pointers.
   *                     On output all these pointers will be freed. \b elems itself will not be freed by this function.
   */
  void
  element_destroy (const int length, t8_element_t **elems) const noexcept
  {
    T8_ASSERT (this->scheme_context != NULL);
    T8_ASSERT (0 <= length);
    T8_ASSERT (elems != NULL);
    for (int i = 0; i < length; ++i) {
      sc_mempool_free ((sc_mempool_t *) scheme_context, elems[i]);
    }
  }

  // ############################################____DEBUG____##########################################################

#if T8_ENABLE_DEBUG
  /** Query whether a given element can be considered as 'valid' and it is safe to perform any of the above
   *  algorithms on it. For example this could mean that all coordinates are in valid ranges and other member variables
   *  do have meaningful values.
   * \param [in]      elem  The element to be checked.
   * \return          True if \a elem is safe to use. False otherwise.
   * \note            This function is used for debugging to catch certain errors. These can for example occur when
   *                  an element points to a region of memory which should not be interpreted as an element.
   * \note            We recommend to use the assertion T8_ASSERT (element_is_valid (elem))
   *                  in the implementation of each of the functions in this file.
   */
  int
  element_is_valid (const t8_element_t *elem) const noexcept
  {
    T8_ASSERT (elem != NULL);
    const auto *subelement = as_subelement (elem);
    int element_valid = derived ().underlying_scheme.element_is_valid (subelement_to_standalone (subelement));
    if (!element_is_subelement (elem)) {
      return element_valid;
    }
    // Subelement type 0 always means no subelement.
    bool subelement_valid
      = (subelement->subelement_type >= 1
         && subelement->subelement_type <= TSubelementSchemeSpecialization::subelement_get_number_of_valid_types ())
        && (subelement->subelement_id >= 0
            && subelement->subelement_id < derived ().subelement_get_num_children (elem, subelement->subelement_type));

    return subelement_valid && element_valid;
  }

  /** Print a given element. This prints the subelement information and the standalone debug print.
   * This function is only available in the debugging configuration.
   * \param [in]        elem  The element to print
   */
  void
  element_debug_print (const t8_element_t *elem) const noexcept
  {
    const auto *subelement = as_subelement (elem);
    t8_debugf ("Subelement type: %i\n", subelement->subelement_type);
    t8_debugf ("Subelement id: %i\n", subelement->subelement_id);
    derived ().underlying_scheme.element_debug_print (subelement_to_standalone (subelement));
  }

#endif
  /** Fill a string with readable information about the element
   * \param[in] elem The element to translate into human-readable information
   * \param[in, out] debug_string The string to fill.
   * \param[in] string_size Buffer size of c-string
   */
  static void
  element_to_string ([[maybe_unused]] const t8_element_t *elem, [[maybe_unused]] char *debug_string,
                     [[maybe_unused]] const int string_size) noexcept
  {
    SC_ABORT ("Not implemented.");
  }

  // ################################################____MPI____########################################################
  /** Pack multiple elements into contiguous memory, so they can be sent via MPI.
   * \param [in] elements Array of elements that are to be packed
   * \param [in] count Number of elements to pack
   * \param [in,out] send_buffer Buffer in which to pack the elements
   * \param [in] buffer_size size of the buffer (in order to check that we don't access out of range)
   * \param [in, out] position the position of the first byte that is not already packed
   * \param [in] comm MPI Communicator
   */
  void
  element_MPI_Pack (t8_element_t **const elements, const unsigned int count, void *send_buffer, const int buffer_size,
                    int *position, sc_MPI_Comm comm) const noexcept

  {
    TSubelementType **els = (TSubelementType **) elements;
    for (unsigned int ielem = 0; ielem < count; ielem++) {
      t8_element_t *element = subelement_to_standalone (els[ielem]);
      derived ().underlying_scheme.element_MPI_Pack (&element, 1, send_buffer, buffer_size, position, comm);
      int mpiret = sc_MPI_Pack (&els[ielem]->subelement_type, 1, sc_MPI_INT, send_buffer, buffer_size, position, comm);
      SC_CHECK_MPI (mpiret);
      mpiret = sc_MPI_Pack (&els[ielem]->subelement_id, 1, sc_MPI_INT, send_buffer, buffer_size, position, comm);
      SC_CHECK_MPI (mpiret);
    }
  }

  /** Determine an upper bound for the size of the packed message of \a count elements.
   * \param [in] count Number of elements to pack
   * \param [in] comm MPI Communicator
   * \param [out] pack_size upper bound on the message size
   */
  void
  element_MPI_Pack_size (const unsigned int count, sc_MPI_Comm comm, int *pack_size) const noexcept
  {
    // Get single size from standalone scheme.
    derived ().underlying_scheme.element_MPI_Pack_size (1, comm, pack_size);
    int singlesize = *pack_size;

    /* Type and id are both of type int. */
    int datasize = 0;
    int mpiret = sc_MPI_Pack_size (1, sc_MPI_INT, comm, &datasize);
    SC_CHECK_MPI (mpiret);
    singlesize += 2 * datasize;

    *pack_size = count * singlesize;
  }

  /** Unpack multiple elements from contiguous memory that was received via MPI.
   * \param [in] recvbuf Buffer from which to unpack the elements
   * \param [in] buffer_size size of the buffer (in order to check that we don't access out of range)
   * \param [in, out] position the position of the first byte that is not already packed
   * \param [in] elements Array of initialised elements that is to be filled from the message
   * \param [in] count Number of elements to unpack
   * \param [in] comm MPI Communicator
   */
  void
  element_MPI_Unpack (void *recvbuf, const int buffer_size, int *position, t8_element_t **elements,
                      const unsigned int count, sc_MPI_Comm comm) const noexcept
  {
    TSubelementType **els = (TSubelementType **) elements;
    for (unsigned int ielem = 0; ielem < count; ielem++) {
      t8_element_t *single = subelement_to_standalone (els[ielem]);
      derived ().underlying_scheme.element_MPI_Unpack (recvbuf, buffer_size, position, &single, 1, comm);
      int mpiret = sc_MPI_Unpack (recvbuf, buffer_size, position, &els[ielem]->subelement_type, 1, sc_MPI_INT, comm);
      SC_CHECK_MPI (mpiret);
      mpiret = sc_MPI_Unpack (recvbuf, buffer_size, position, &els[ielem]->subelement_id, 1, sc_MPI_INT, comm);
      SC_CHECK_MPI (mpiret);
    }
  }

  // ############################################____SUBELEMENT____#####################################################
  /** Check if \a elem is a subelement.
   * \param [in] elem The elem to be checked.
   * \return True if \a elem is a subelement, false otherwise.
   */
  static bool
  element_is_subelement (const t8_element_t *elem)
  {
    return as_subelement (elem)->is_subelement ();
  }

 protected:
  // PRIVATE HELPER
  /** Return the standalone element stored inside a subelement.
   * Const version.
   * \param[in] subelement The subelement for which the standalone element should be extracted.
   * \return A pointer to the standalone element stored inside \a subelement.
   */
  static const t8_element_t *
  subelement_to_standalone (const TSubelementType *subelement) noexcept
  {
    return (const t8_element_t *) &subelement->element;
  }

  /** Return the standalone element stored inside a subelement.
   * Non-const version.
   * \param[in] subelement The subelement for which the standalone element should be extracted.
   * \return A pointer to the standalone element stored inside \a subelement.
   */
  static t8_element_t *
  subelement_to_standalone (TSubelementType *subelement) noexcept
  {
    return (t8_element_t *) &subelement->element;
  }

  /** Same as \ref subelement_to_standalone but takes a general element type.
   * Const version.
   * \param[in] element Element of class t8_element_t that can be interpreted as subelement.
   * \return A pointer to the standalone element stored inside \a element.
   */
  static const t8_element_t *
  element_to_standalone (const t8_element_t *element) noexcept
  {
    return subelement_to_standalone (as_subelement (element));
  }

  /** Same as \ref subelement_to_standalone but takes a general element type.
   * Non-const version.
   * \param[in] element Element of class t8_element_t that can be interpreted as subelement.
   * \return A pointer to the standalone element stored inside \a element.
   */
  static t8_element_t *
  element_to_standalone (t8_element_t *element) noexcept
  {
    return subelement_to_standalone (as_subelement (element));
  }

  /** Interpret an element as a subelement.
  * Const version.
  * \param[in] element Element of class t8_element_t that can be interpreted as subelement.
  * \return \a element reinterpreted as a pointer to a subelement.
  */
  static const TSubelementType *
  as_subelement (const t8_element_t *element) noexcept
  {
    return reinterpret_cast<const TSubelementType *> (element);
  }
  /** Interpret an element as a subelement.
   * Non-const version.
   * \param[in] element Element of class t8_element_t that can be interpreted as subelement.
   * \return \a element reinterpreted as a pointer to a subelement.
   */
  static TSubelementType *
  as_subelement (t8_element_t *element) noexcept
  {
    return reinterpret_cast<TSubelementType *> (element);
  }

  /** Reset the subelement-specific data to zero.
   * \param [in,out] subelement The element that is filled with the root of the subelement.
   */
  static void
  unset_subelement_values (TSubelementType *subelement) noexcept
  {
    subelement->subelement_type = 0;
    subelement->subelement_id = 0;
  }

  /** Return the edge length of the parent standalone element.
   * \param [in] subelement A subelement of the parent element.
   * \return The length of the parent element in integer coordinates.
   */
  t8_element_coord
  parent_element_get_len (const TSubelementType *subelement) const noexcept
  {
    return 1 << (T8_ELEMENT_MAXLEVEL[TEclass]
                 - (derived ().underlying_scheme.element_get_level (subelement_to_standalone (subelement))));
  }

  /** Return the derived subelement scheme.
   * Const Version.
   * \return A const reference to this scheme, cast to the derived scheme specialization.
   */
  const TSubelementSchemeSpecialization &
  derived () const noexcept
  {
    return static_cast<const TSubelementSchemeSpecialization &> (*this);
  }

  /** Return the derived subelement scheme.
   * Non-const Version.
   * \return A reference to this scheme, cast to the derived scheme specialization.
   */
  TSubelementSchemeSpecialization &
  derived () noexcept
  {
    return static_cast<TSubelementSchemeSpecialization &> (*this);
  }
};
