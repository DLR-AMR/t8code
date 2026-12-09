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

/** \file t8_forest_incomplete_adapt.hxx
 * The adaptor for forests with holes (incomplete trees) and without subelements.
 */

#ifndef T8_FOREST_INCOMPLETE_ADAPT_HXX
#define T8_FOREST_INCOMPLETE_ADAPT_HXX

#include <t8_forest/t8_forest_adapt/t8_forest_adapt.hxx>
#include <t8_forest/t8_forest_private.h>

/** Adaptor for a source forest with holes (incomplete trees) and without subelements.
 * Families may be incomplete, so they are detected with \ref t8_forest_is_incomplete_family and the callback
 * receives incomplete families as well.
 * \tparam TRecursive If true, adapt recursively, see \ref t8_adaptor.
 */
template <bool TRecursive>
struct t8_incomplete_adaptor: t8_adaptor<t8_incomplete_adaptor<TRecursive>, TRecursive>
{
  using t8_adaptor<t8_incomplete_adaptor, TRecursive>::t8_adaptor;

  /** Collect the (possibly incomplete) family starting at \a context.el_considered.
   * \see t8_adaptor::get_elements
   * \param [in, out] context The current tree. The family that is found is remembered in it, such that the
   *                          following members of the family do not have to be examined again.
   * \param [out]     family  The family starting at \a context.el_considered, or this element alone. It has to be
   *                          default constructed.
   */
  void
  get_elements (t8_adapt_tree_context &context, t8_adapt_elements &family)
  {
    /* If the element is a member of the last family that was found, it does not start a family itself.
     * A member s + k of a family that starts at s with k > 0 has a child id > 0, and the element s + k - 1 before
     * it is a sibling of the same level. Their nearest common ancestor is the parent of s + k, therefore
     * t8_forest_is_incomplete_family returns 0 for s + k before it looks at the level 0 or at other processes
     * (see t8_forest.cxx), and the level 0 check cannot apply since family members have a level > 0.
     * This relies on the siblings appearing in SFC order with increasing child id, which holds for the schemes
     * that are supported by this adaptor. It is checked in debug mode.
     * The number of siblings is the same for all members of a family since they have the same parent.
     * The element array elements_from is not modified by the adapt callback and context.el_considered only
     * grows, therefore the remembered family is still valid.
     * Families of the base adaptor (family_complete) are not found by this adaptor. */
    const t8_locidx_t offset = context.el_considered - context.family_from_first;
    if (!context.family_complete && 0 < offset && offset < context.family_size) {
      family.elements[0] = t8_element_array_index_locidx_mutable (context.elements_from, context.el_considered);
      family.num_elements = 1;
      family.is_family = false;
      family.first_num_siblings = context.family_num_siblings;
#if T8_ENABLE_DEBUG
      /* Check that we get the same result as the full search. */
      int check_num_siblings;
      t8_adapt_elements check;
      collect_family (context, check_num_siblings, check);
      T8_ASSERT (!check.is_family && check.num_elements == 1 && check.elements[0] == family.elements[0]);
      T8_ASSERT (check_num_siblings == context.family_num_siblings);
#endif
      return;
    }
    int num_siblings;
    collect_family (context, num_siblings, family);
    if (family.is_family) {
      context.family_from_first = context.el_considered;
      context.family_size = family.num_elements;
      context.family_num_siblings = num_siblings;
      context.family_complete = false;
    }
  }

  /** Collect the elements of the new tree from \a first to its end as an (possibly incomplete) family.
   * \see t8_adaptor::get_new_elements
   * \param [in] context The current tree.
   * \param [in] first   The index of the first family member in \a context.elements, as found by
   *                     \ref t8_adaptor::find_family_start.
   * \param [out] family The family from \a first to the end of \a context.elements. It has to be default
   *                    constructed.
   */
  void
  get_new_elements (const t8_adapt_tree_context &context, const t8_locidx_t first, t8_adapt_elements &family)
  {
    family.num_elements = (int) t8_element_array_get_count (context.elements) - first;
    T8_ASSERT (0 < family.num_elements && family.num_elements <= T8_ECLASS_MAX_CHILDREN);
    for (int ielement = 0; ielement < family.num_elements; ielement++) {
      family.elements[ielement] = t8_element_array_index_locidx_mutable (context.elements, first + ielement);
    }
    family.is_family = true;
  }

 private:
  /** Search for a (possibly incomplete) family starting at \a context.el_considered.
   * \param [in]  context      The current tree.
   * \param [out] num_siblings The number of siblings of the element at \a context.el_considered.
   * \param [out] family       The family starting at \a context.el_considered, or this element alone. It has to be
   *                           default constructed.
   */
  void
  collect_family (const t8_adapt_tree_context &context, int &num_siblings, t8_adapt_elements &family)
  {
    num_siblings = context.scheme->element_get_num_siblings (
      context.tree_class, t8_element_array_index_locidx (context.elements_from, context.el_considered));
    T8_ASSERT (num_siblings <= T8_ECLASS_MAX_CHILDREN);
    family.first_num_siblings = num_siblings;
    int num_collected = 0;
    for (; num_collected < num_siblings && context.el_considered + num_collected < context.num_elements_from;
         num_collected++) {
      family.elements[num_collected]
        = t8_element_array_index_locidx_mutable (context.elements_from, context.el_considered + num_collected);
    }
    const int family_size = t8_forest_is_incomplete_family (this->forest_from, context.ltree_id, context.el_considered,
                                                            family.elements.data (), num_collected);
    family.is_family = family_size > 0;
    family.num_elements = family.is_family ? family_size : 1;
  }
};

#endif /* T8_FOREST_INCOMPLETE_ADAPT_HXX */
