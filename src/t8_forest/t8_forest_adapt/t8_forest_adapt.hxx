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

/** \file t8_forest_adapt.hxx
 * CRTP base of the adaptation routine. The base drives the loop over all trees and elements of the source forest
 * and delegates every decision that differs between forest variants (complete forests, forests with holes,
 * subelements) to hooks, which a derived adaptor can hide to change the behavior.
 */

#ifndef T8_FOREST_ADAPT_HXX
#define T8_FOREST_ADAPT_HXX

#include <t8.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_types.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_data/t8_containers.h>

#include <array>
#include <vector>

/** The actions an adapt callback \ref t8_forest_adapt_t can request for an element.
 * Return values greater than \ref t8_adapt_action::refine request a special refinement
 * (e.g. a subelement type) and are handled by \ref t8_adaptor::refine_special. */
enum struct t8_adapt_action : int {
  remove = -2,  /**< Remove the element. */
  coarsen = -1, /**< Coarsen the family into its parent. */
  keep = 0,     /**< Keep the element unchanged. */
  refine = 1    /**< Refine the element into its children. */
};

/** The state of the tree that is currently adapted. */
struct t8_adapt_tree_context
{
  const t8_locidx_t ltree_id;    /**< The local id of the tree. */
  const t8_eclass_t tree_class;  /**< The eclass of the tree. */
  const t8_scheme *const scheme; /**< The scheme of the forest. */
  /** The leaf elements of the tree in the source forest. They are not modified, the pointer is only mutable
   * since the adapt callback \ref t8_forest_adapt_t takes mutable elements. */
  t8_element_array_t *const elements_from;
  t8_element_array_t *const elements;  /**< The leaf elements of the tree in the new forest. */
  const t8_locidx_t num_elements_from; /**< The number of elements in \a elements_from. */
  t8_locidx_t el_considered;           /**< The index of the current element in \a elements_from. */
  /** The index of the first element in \a elements that may be coarsened recursively.
   * Elements before it stem from a recursive refinement and must not be coarsened again. */
  t8_locidx_t el_coarsen;
  /** The index in \a elements_from of the first member of the last family that was found by get_elements.
   * Only valid if \a family_size is greater than 0. */
  t8_locidx_t family_from_first = 0;
  int family_size = 0;         /**< The number of members of that family, 0 if none was found yet. */
  int family_num_siblings = 0; /**< The number of siblings of the members of that family. */
  /** True if that family was found by \ref t8_adaptor::get_elements of the base adaptor, in which case
   * the members of the family have been verified with the scheme. */
  bool family_complete = false;
  /** Only used by recursive adaptors. The index in \a elements of the copy of the element
   * \a elements_from[family_from_first], as long as that element and all members of its family up to
   * \a el_considered were kept, in order, and nothing else was added to or removed from \a elements in between.
   * -1 otherwise. */
  t8_locidx_t family_new_first = -1;
};

/** The elements passed to the adapt callback: either a family or a single element. */
struct t8_adapt_elements
{
  /** The elements of the family. Only the first \a num_elements entries are defined. */
  std::array<t8_element_t *, T8_ECLASS_MAX_CHILDREN> elements;
  int num_elements; /**< The number of defined entries in \a elements. */
  bool is_family;   /**< True if \a elements form a family, false if \a elements is a single element. */
  /** The child id of \a elements[0] or -1 if it was not computed. */
  int first_child_id = -1;
  /** The number of siblings of \a elements[0] or -1 if it was not computed. */
  int first_num_siblings = -1;
};

/** CRTP base of all adaptors. \ref adapt runs the fixed control flow and calls the hooks of \a TDerived.
 * The base implements every hook for complete forests. A derived adaptor hides a hook by declaring a member
 * function with the same name and signature, the base then calls the derived version without virtual dispatch.
 * \note Recursive coarsening does not call the hook get_new_elements for families that were recorded by the base
 *       get_elements and whose copies were kept in a row, see \ref coarsen_recursive. A derived adaptor that keeps
 *       the base get_elements but overrides get_new_elements is bypassed for these families.
 * \tparam TDerived   The derived adaptor.
 * \tparam TRecursive If true, newly created elements are passed to the callback again and refined or coarsened
 *                    recursively, see \ref t8_forest_set_adapt.
 */
template <typename TDerived, bool TRecursive>
struct t8_adaptor
{
  /** Constructor.
   * \param [in] forest_in The forest to be built by adapting its \a set_from forest. Its trees have to be
   *                       initialized without elements, see \ref t8_forest_copy_trees.
   */
  explicit t8_adaptor (t8_forest_t forest_in): forest (forest_in), forest_from (forest_in->set_from)
  {
    T8_ASSERT (forest != nullptr);
    T8_ASSERT (forest_from != nullptr);
    T8_ASSERT (forest->set_adapt_fn != nullptr);
  }

  /** Build the elements of the new forest by adapting the elements of the source forest. */
  void
  adapt ()
  {
    /* if profiling is enabled, measure runtime */
    if (forest->profile != nullptr) {
      forest->profile->adapt_runtime = -sc_MPI_Wtime ();
      t8_global_productionf ("Start adapt %f %f\n", sc_MPI_Wtime (), forest->profile->adapt_runtime);
    }
    t8_global_productionf ("Into t8_forest_adapt from %lld total elements\n",
                           (long long) forest_from->global_num_leaf_elements);

    T8_ASSERT (forest_from->incomplete_trees != -1);
    T8_ASSERT (forest->incomplete_trees == -1);
    T8_ASSERT (forest->trees->elem_count == forest_from->trees->elem_count);

    const t8_scheme *scheme = t8_forest_get_scheme (forest_from);
    const t8_locidx_t num_trees = t8_forest_get_num_local_trees (forest);
    /* Running count of the leaf elements of the new forest in all local trees before the current one.
     * This is the index of the first element of the current tree in the process-local element numbering. */
    t8_locidx_t el_offset = 0;
    forest->local_num_leaf_elements = 0;
    for (t8_locidx_t ltree_id = 0; ltree_id < num_trees; ltree_id++) {
      const t8_tree_t tree = t8_forest_get_tree (forest, ltree_id);
      const t8_tree_t tree_from = t8_forest_get_tree (forest_from, ltree_id);
      const t8_locidx_t num_el_from = (t8_locidx_t) t8_element_array_get_count (&tree_from->leaf_elements);
      T8_ASSERT (num_el_from == t8_forest_get_tree_num_leaf_elements (forest_from, ltree_id));
      /* Elements cannot be inserted into an empty tree, so there is nothing to adapt. */
      if (num_el_from == 0) {
        continue;
      }
      T8_ASSERT (t8_element_array_get_count (&tree->leaf_elements) == 0);
      t8_adapt_tree_context context {
        ltree_id, tree->eclass, scheme, &tree_from->leaf_elements, &tree->leaf_elements, num_el_from, 0, 0
      };
      while (context.el_considered < num_el_from) {
        adapt_elements (context);
      }
      if constexpr (TRecursive) {
        destroy_refine_buffer (context);
      }

      const t8_locidx_t el_inserted = (t8_locidx_t) t8_element_array_get_count (&tree->leaf_elements);
      /* It is not supported to delete all elements from a tree. In this case, we abort. */
      SC_CHECK_ABORTF (el_inserted != 0,
                       "ERROR: All elements of tree %i were removed. Removing all elements of a tree "
                       "is currently not supported. See also https://github.com/DLR-AMR/t8code/issues/1137.",
                       ltree_id);
      tree->elements_offset = el_offset;
      el_offset += el_inserted;
      forest->local_num_leaf_elements += el_inserted;
      /* Release the memory that is not needed anymore. */
      t8_element_array_resize (&tree->leaf_elements, el_inserted);
    }

    t8_forest_comm_global_num_leaf_elements (forest);
    derived ().finalize ();

    t8_global_productionf ("Done t8_forest_adapt with %lld total elements\n",
                           (long long) forest->global_num_leaf_elements);
    /* if profiling is enabled, measure runtime */
    if (forest->profile != nullptr) {
      forest->profile->adapt_runtime += sc_MPI_Wtime ();
      t8_global_productionf ("End adapt %f %f\n", sc_MPI_Wtime (), forest->profile->adapt_runtime);
    }
  }

  /** Collect the element at \a context.el_considered and, if they form a family, its siblings.
   * The collect hooks fill a family that the caller owns instead of returning one, so that the family is not
   * copied once per element.
   * \param [in, out] context The current tree. The family that is found is remembered in it, such that the
   *                          following members of the family do not have to be examined again.
   * \param [out]     family  The family starting at \a context.el_considered, or this element alone. It has to be
   *                          default constructed.
   */
  void
  get_elements (t8_adapt_tree_context &context, t8_adapt_elements &family)
  {
    /* If the element is a member of the last family that was found, we know its child id and number of siblings:
     * All members of a family have the same parent and therefore the same number of siblings, and the child id of
     * the member at position offset is offset, because collect_elements verified the child ids of the family
     * members. A member with child id > 0 does not start a family. This does not call the scheme.
     * The element array elements_from is not modified by the adapt callback and context.el_considered only
     * grows, therefore the remembered family is still valid. */
    const t8_locidx_t offset = context.el_considered - context.family_from_first;
    if (context.family_complete && 0 < offset && offset < context.family_size) {
      family.elements[0] = t8_element_array_index_locidx_mutable (context.elements_from, context.el_considered);
      family.num_elements = 1;
      family.is_family = false;
      family.first_child_id = offset;
      family.first_num_siblings = context.family_num_siblings;
#if T8_ENABLE_DEBUG
      /* Check that we get the same result as the full search. */
      t8_adapt_elements check;
      collect_elements (context, context.elements_from, context.el_considered, context.num_elements_from, true, check);
      T8_ASSERT (!check.is_family && check.num_elements == 1 && check.elements[0] == family.elements[0]);
      T8_ASSERT (check.first_child_id == offset);
      T8_ASSERT (context.scheme->element_get_num_siblings (context.tree_class, family.elements[0])
                 == context.family_num_siblings);
#endif
      return;
    }
    collect_elements (context, context.elements_from, context.el_considered, context.num_elements_from, true, family);
    if (family.is_family) {
      context.family_from_first = context.el_considered;
      context.family_size = context.family_num_siblings = family.num_elements;
      context.family_complete = true;
    }
  }

  /** Collect the elements of the new tree from \a first to its end for recursive coarsening.
   * \param [in] context The current tree.
   * \param [in] first   The index of the first possible family member in \a context.elements.
   * \param [out] family The family starting at \a first, or this element alone. It has to be default constructed.
   */
  void
  get_new_elements (const t8_adapt_tree_context &context, const t8_locidx_t first, t8_adapt_elements &family)
  {
    /* find_family_start has already checked that all elements from first to the end of the array have the same level
     * and the same parent as the last one. Together with the SFC order of distinct leaves, this means that they
     * have the child ids 0, 1, ..., if there are as many as the first element has siblings. Therefore the quick
     * check of the child ids is not necessary. */
    collect_elements (context, context.elements, first, (t8_locidx_t) t8_element_array_get_count (context.elements),
                      false, family);
  }

  /** Ask the adapt callback of the forest what to do with \a family.
   * \param [in] context The current tree.
   * \param [in] family  The elements to pass to the callback.
   * \return The return value of the callback, see \ref t8_forest_adapt_t.
   */
  int
  query (const t8_adapt_tree_context &context, t8_adapt_elements &family)
  {
    return forest->set_adapt_fn (forest, forest_from, context.ltree_id, context.tree_class, context.el_considered,
                                 context.scheme, family.is_family, family.num_elements, family.elements.data ());
  }

  /** Insert the children of the first element of \a family into the new tree.
   * \param [in, out] context The current tree.
   * \param [in]      family  The elements passed to the callback.
   * \return The number of consumed source elements.
   */
  t8_locidx_t
  refine (t8_adapt_tree_context &context, const t8_adapt_elements &family)
  {
    if constexpr (TRecursive) {
      refine_recursive (context, family.elements[0]);
      context.el_coarsen = (t8_locidx_t) t8_element_array_get_count (context.elements);
      return 1;
    }
    const int num_children = context.scheme->element_get_num_children (context.tree_class, family.elements[0]);
    (void) t8_element_array_push_count (context.elements, num_children);
    context.scheme->element_get_children (context.tree_class, family.elements[0], num_children,
                                          last_elements (context, num_children).data ());
    return 1;
  }

  /** Replace \a family by its parent in the new tree.
   * \param [in, out] context The current tree.
   * \param [in]      family  The family to coarsen.
   * \return The number of consumed source elements.
   */
  t8_locidx_t
  coarsen (t8_adapt_tree_context &context, const t8_adapt_elements &family)
  {
    T8_ASSERT (family.is_family);
    T8_ASSERT (context.scheme->element_get_level (context.tree_class, family.elements[0]) > 0);
    t8_element_t *parent = t8_element_array_push (context.elements);
    context.scheme->element_get_parent (context.tree_class, family.elements[0], parent);
    if constexpr (TRecursive) {
      coarsen_recursive (context);
    }
    return family.num_elements;
  }

  /** Copy the first element of \a family into the new tree.
   * \param [in, out] context The current tree.
   * \param [in]      family  The elements passed to the callback.
   * \return The number of consumed source elements.
   */
  t8_locidx_t
  keep (t8_adapt_tree_context &context, const t8_adapt_elements &family)
  {
    t8_element_t *element = t8_element_array_push (context.elements);
    context.scheme->element_copy (context.tree_class, family.elements[0], element);
    if constexpr (TRecursive) {
      track_kept_member (context);
      /* The kept element is a copy of family.elements[0], so the values that were computed for it are valid.
       * This requires that the adapt callback does not modify the elements. */
      coarsen_recursive (context, family.first_child_id, family.first_num_siblings);
    }
    return 1;
  }

  /** Drop the first element of \a family from the new tree.
   * \param [in, out] context The current tree.
   * \param [in]      family  The elements passed to the callback.
   * \return The number of consumed source elements.
   */
  t8_locidx_t
  remove ([[maybe_unused]] t8_adapt_tree_context &context, [[maybe_unused]] const t8_adapt_elements &family)
  {
    element_removed = true;
    return 1;
  }

  /** Handle a callback return value greater than \ref t8_adapt_action::refine.
   * The base does not support any special refinement.
   * \param [in, out] context The current tree.
   * \param [in]      family  The elements passed to the callback.
   * \param [in]      type    The return value of the callback minus one.
   * \return The number of consumed source elements.
   */
  t8_locidx_t
  refine_special ([[maybe_unused]] t8_adapt_tree_context &context, [[maybe_unused]] const t8_adapt_elements &family,
                  const int type)
  {
    SC_ABORTF ("The adapt callback returned %i, which is not supported by this forest.", type + 1);
    return 0;
  }

  /** Called after all trees are adapted and the global number of elements is known.
   * Determines whether the new forest has incomplete trees.
   */
  void
  finalize ()
  {
    /* If the old forest already contained incomplete trees, the new one does too. */
    if (forest_from->incomplete_trees) {
      T8_ASSERT (forest_from->incomplete_trees == 1);
      forest->incomplete_trees = 1;
      return;
    }
    /* Inform the other processes whether elements were removed locally. Not const, because sc_MPI_Allreduce takes a
     * non-const send buffer if t8code is built without MPI. */
    int local_removed = element_removed;
    int incomplete_trees;
    const int mpiret = sc_MPI_Allreduce (&local_removed, &incomplete_trees, 1, sc_MPI_INT, sc_MPI_MAX, forest->mpicomm);
    SC_CHECK_MPI (mpiret);
    T8_ASSERT (incomplete_trees == 1 || incomplete_trees == 0);
    forest->incomplete_trees = incomplete_trees;
  }

 protected:
  /** Get pointers to the last \a count elements of the new tree.
   * \param [in] context The current tree.
   * \param [in] count   The number of elements.
   * \return The pointers to the last \a count elements, the other entries are undefined.
   */
  static std::array<t8_element_t *, T8_ECLASS_MAX_CHILDREN>
  last_elements (const t8_adapt_tree_context &context, const int count)
  {
    T8_ASSERT (count <= T8_ECLASS_MAX_CHILDREN);
    std::array<t8_element_t *, T8_ECLASS_MAX_CHILDREN> last;
    const t8_locidx_t first = (t8_locidx_t) t8_element_array_get_count (context.elements) - count;
    for (int ielement = 0; ielement < count; ielement++) {
      last[ielement] = t8_element_array_index_locidx_mutable (context.elements, first + ielement);
    }
    return last;
  }

  /** Collect the element at \a first in \a array and, if they form a family, its siblings.
   * \param [in] context The current tree.
   * \param [in] array   Either \a context.elements_from or \a context.elements.
   * \param [in] first   The index of the first possible family member in \a array.
   * \param [in] end     The number of elements in \a array that may be part of the family.
   * \param [in] check_child_ids If true, stop collecting at the first element whose child id does not match its
   *                            position. Otherwise, the caller guarantees that the child ids match.
   * \param [out] family The family starting at \a first, or this element alone. It has to be default constructed.
   */
  static void
  collect_elements (const t8_adapt_tree_context &context, t8_element_array_t *array, const t8_locidx_t first,
                    const t8_locidx_t end, const bool check_child_ids, t8_adapt_elements &family)
  {
    /* The number of consecutive elements whose child ids are 0, 1, ..., num_collected - 1. */
    int num_collected = 0;
    if (check_child_ids) {
      family.elements[0] = t8_element_array_index_locidx_mutable (array, first);
      family.first_child_id = context.scheme->element_get_child_id (context.tree_class, family.elements[0]);
      if (family.first_child_id != 0) {
        /* A family starts with child id 0, so this element is alone. We do not need its number of siblings.
         * It stays -1 (not computed). */
        family.num_elements = 1;
        family.is_family = false;
        return;
      }
      num_collected = 1;
    }
    const int num_siblings
      = context.scheme->element_get_num_siblings (context.tree_class, t8_element_array_index_locidx (array, first));
    T8_ASSERT (num_siblings <= T8_ECLASS_MAX_CHILDREN);
    family.first_num_siblings = num_siblings;
    for (; num_collected < num_siblings && first + num_collected < end; num_collected++) {
      family.elements[num_collected] = t8_element_array_index_locidx_mutable (array, first + num_collected);
      /* Quick check: a family has the child ids 0, 1, ..., num_siblings - 1. This is not sufficient, therefore
       * we check with elements_are_family below. The child id of the first element is already known. */
      if (check_child_ids) {
        const int child_id = context.scheme->element_get_child_id (context.tree_class, family.elements[num_collected]);
        if (child_id != num_collected) {
          break;
        }
      }
    }
    family.is_family = num_collected == num_siblings
                       && context.scheme->elements_are_family (context.tree_class, family.elements.data ());
#if T8_ENABLE_DEBUG
    if (family.is_family) {
      for (int ielement = 0; ielement < num_siblings; ielement++) {
        T8_ASSERT (context.scheme->element_get_child_id (context.tree_class, family.elements[ielement]) == ielement);
      }
    }
#endif
    family.num_elements = family.is_family ? num_siblings : 1;
  }

  /** Refine \a parent and pass each child to the callback, which may refine it further.
   * The resulting leaves are appended to the new tree in SFC order.
   * \param [in, out] context The current tree.
   * \param [in]      parent  The element to refine. Its level is smaller than the maximum level of the forest.
   */
  void
  refine_recursive (t8_adapt_tree_context &context, const t8_element_t *parent)
    requires (TRecursive)
  {
    const int child_level = context.scheme->element_get_level (context.tree_class, parent) + 1;
    T8_ASSERT (child_level <= forest->maxlevel);
    const int max_children = context.scheme->get_max_num_children (context.tree_class);
    if (refine_buffer.empty ()) {
      refine_buffer.resize ((size_t) (forest->maxlevel + 1) * max_children);
      context.scheme->element_new (context.tree_class, (int) refine_buffer.size (), refine_buffer.data ());
    }
    /* The children of all elements of one level share a block of the buffer, since we refine depth first. */
    t8_element_t **children = refine_buffer.data () + (size_t) child_level * max_children;
    const int num_children = context.scheme->element_get_num_children (context.tree_class, parent);
    context.scheme->element_get_children (context.tree_class, parent, num_children, children);

    /* The children are passed to the callback one at a time. Build the struct once: initializing it per child
     * would zero all of its entries for every child. */
    t8_adapt_elements child;
    child.num_elements = 1;
    child.is_family = false;
    for (int ichild = 0; ichild < num_children; ichild++) {
      child.elements[0] = children[ichild];
      const int refine_value = derived ().query (context, child);
      T8_ASSERT (refine_value != static_cast<int> (t8_adapt_action::coarsen));
      if (refine_value == static_cast<int> (t8_adapt_action::refine) && child_level < forest->maxlevel
          && context.scheme->element_is_refinable (context.tree_class, children[ichild])) {
        refine_recursive (context, children[ichild]);
      }
      else if (refine_value == static_cast<int> (t8_adapt_action::remove)) {
        element_removed = true;
      }
      else {
        t8_element_t *element = t8_element_array_push (context.elements);
        context.scheme->element_copy (context.tree_class, children[ichild], element);
      }
    }
  }

  /** Free the buffer used by \ref refine_recursive and the scratch elements used by \ref find_family_start, since
   * the next tree may have a different eclass.
   * \param [in] context The tree that was adapted.
   */
  void
  destroy_refine_buffer (const t8_adapt_tree_context &context)
    requires (TRecursive)
  {
    if (!refine_buffer.empty ()) {
      context.scheme->element_destroy (context.tree_class, (int) refine_buffer.size (), refine_buffer.data ());
      refine_buffer.clear ();
    }
    if (family_scratch[0] != nullptr) {
      context.scheme->element_destroy (context.tree_class, 2, family_scratch.data ());
      family_scratch = { nullptr, nullptr };
    }
  }

  /** Update \a context.family_new_first after the element at \a context.el_considered was kept and copied to the
   * end of the new tree.
   * \param [in, out] context The current tree.
   */
  void
  track_kept_member (t8_adapt_tree_context &context)
    requires (TRecursive)
  {
    const t8_locidx_t new_index = (t8_locidx_t) t8_element_array_get_count (context.elements) - 1;
    const t8_locidx_t offset = context.el_considered - context.family_from_first;
    if (context.family_complete && context.family_size > 1 && offset == 0) {
      /* The first member of a family was kept. */
      context.family_new_first = new_index;
    }
    else if (!(context.family_complete && context.family_new_first >= 0 && 0 < offset && offset < context.family_size
               && context.family_new_first + offset == new_index)) {
      /* This element is not the next member of the family whose previous members were kept in a row. */
      context.family_new_first = -1;
    }
  }

  /** Create the family consisting of the copies of the members of the family at \a context.family_from_first.
   * \param [in] context The current tree.
   * \param [in] first   The index of the first copy in \a context.elements, see \a context.family_new_first.
   * \param [out] family The family, it contains the elements of the new tree.
   */
  void
  verified_new_family (const t8_adapt_tree_context &context, const t8_locidx_t first, t8_adapt_elements &family)
    requires (TRecursive)
  {
    for (int ielement = 0; ielement < context.family_size; ielement++) {
      family.elements[ielement] = t8_element_array_index_locidx_mutable (context.elements, first + ielement);
    }
    family.is_family = true;
    family.num_elements = context.family_size;
    family.first_child_id = 0;
    family.first_num_siblings = context.family_size;
    T8_ASSERT (context.scheme->elements_are_family (context.tree_class, family.elements.data ()));
  }

  /** If the last element of the new tree is the last member of a family, pass the family to the callback and
   * coarsen it if requested. Repeat with the resulting parent.
   * \param [in, out] context The current tree.
   * \param [in] known_child_id     The child id of the last element of the new tree, or -1 if it is not known.
   * \param [in] known_num_siblings The number of siblings of the last element of the new tree, or -1 if it is not
   *                               known. Both are only used for the first search for a family start.
   */
  void
  coarsen_recursive (t8_adapt_tree_context &context, const int known_child_id = -1, const int known_num_siblings = -1)
    requires (TRecursive)
  {
    const t8_locidx_t last = (t8_locidx_t) t8_element_array_get_count (context.elements) - 1;
    /* If the last element is a copy of the last member of a family that was found in the source forest by the base
     * adaptor, and the copies of all its members were kept in a row, then the copies form a family, and
     * find_family_start would find its first member. Indeed, the copies have the same levels and parents as the
     * members of the family. Their number is the number of siblings, so find_family_start does not look at the
     * element before them (it cannot be a sibling since the first member has child id 0), and the first member
     * has child id 0 and level > 0 (the copies are distinct elements of the same tree, so they are not the root).
     * Then we do not need to search for the family and to verify it again with the scheme.
     * This skips the hook get_new_elements of the derived adaptor, which only the base adaptor does. */
    const bool verified = context.family_complete && context.family_new_first >= 0 && context.family_size > 1
                          && context.el_considered == context.family_from_first + context.family_size - 1
                          && known_child_id == context.family_size - 1
                          && last - context.family_new_first == context.family_size - 1;
    t8_locidx_t first;
    if (verified) {
      first = context.family_new_first;
      context.family_new_first = -1;
      T8_ASSERT (first == find_family_start (context, last, known_child_id, known_num_siblings));
    }
    else {
      first = find_family_start (context, last, known_child_id, known_num_siblings);
    }
    bool use_verified = verified;
    while (first >= context.el_coarsen) {
      t8_adapt_elements family;
      if (use_verified) {
        verified_new_family (context, first, family);
      }
      else {
        derived ().get_new_elements (context, first, family);
      }
      use_verified = false;
      if (!family.is_family || derived ().query (context, family) != static_cast<int> (t8_adapt_action::coarsen)) {
        return;
      }
      T8_ASSERT (context.scheme->element_get_level (context.tree_class, family.elements[0]) > 0);
      context.scheme->element_get_parent (context.tree_class, family.elements[0], family.elements[0]);
      /* The parent replaces the family. */
      t8_element_array_resize (context.elements, first + 1);
      first = find_family_start (context, first);
    }
  }

  /** Find the first member of the family whose last member is at \a last_member in the new tree.
   * \param [in] context The current tree.
   * \param [in] last_member The index of an element in \a context.elements.
   * \param [in] known_child_id     The child id of the element at \a last_member, or -1 if it has to be computed.
   * \param [in] known_num_siblings The number of siblings of the element at \a last_member, or -1 if it has to be
   *                                computed.
   * \return The index of the first family member, or a negative value if the element at \a last_member is not the
   *         last member of a family that can be coarsened.
   */
  t8_locidx_t
  find_family_start (const t8_adapt_tree_context &context, const t8_locidx_t last_member, const int known_child_id = -1,
                     const int known_num_siblings = -1)
    requires (TRecursive)
  {
    const t8_scheme *scheme = context.scheme;
    const t8_eclass_t tree_class = context.tree_class;
    const t8_locidx_t num_elements = (t8_locidx_t) t8_element_array_get_count (context.elements);
    T8_ASSERT (0 <= last_member && last_member < num_elements);
    const t8_element_t *element = t8_element_array_index_locidx (context.elements, last_member);
    /* Elements whose family consists of only one element (vertices) and elements of level 0 cannot be coarsened.
     * Otherwise, the element has to be the last member of its family. The three queries have no side effects, so
     * we ask the most selective one first and return as early as possible. */
#if T8_ENABLE_DEBUG
    /* Check the passed-in values, also if they lead to an early return below. */
    T8_ASSERT (known_child_id < 0 || known_child_id == scheme->element_get_child_id (tree_class, element));
    T8_ASSERT (known_num_siblings < 0 || known_num_siblings == scheme->element_get_num_siblings (tree_class, element));
#endif
    const int child_id = known_child_id >= 0 ? known_child_id : scheme->element_get_child_id (tree_class, element);
    if (child_id <= 0) {
      return -1;
    }
    const int num_siblings
      = known_num_siblings >= 0 ? known_num_siblings : scheme->element_get_num_siblings (tree_class, element);
    if (child_id != num_siblings - 1) {
      return -1;
    }
    const int level = scheme->element_get_level (tree_class, element);
    if (level == 0) {
      return -1;
    }

    /* The two scratch elements are allocated once per tree, see \ref destroy_refine_buffer. They are fully
     * overwritten by element_get_parent and element_get_nca before they are read. */
    if (family_scratch[0] == nullptr) {
      scheme->element_new (tree_class, 2, family_scratch.data ());
    }
    t8_element_t *parent = family_scratch[0];
    t8_element_t *parent_compare = family_scratch[1];
    scheme->element_get_parent (tree_class, element, parent);

    /* Loop backward over all possible family members until we hit an element that is not part of the family
     * or we have reached the maximum number of members. */
    t8_locidx_t iback = 1;
    t8_locidx_t first_member = last_member;
    const t8_element_t *element_compare = nullptr;
    for (; iback < num_siblings && iback < num_elements; iback++) {
      element_compare = t8_element_array_index_locidx (context.elements, last_member - iback);
      /* Comparing the levels first may avoid the more expensive comparison of the parents. */
      if (scheme->element_get_level (tree_class, element_compare) != level) {
        break;
      }
      scheme->element_get_parent (tree_class, element_compare, parent_compare);
      if (!scheme->element_is_equal (tree_class, parent, parent_compare)) {
        break;
      }
      first_member = last_member - iback;
    }

    /* If we found fewer elements than a family has, the element before them may be a descendant of the parent.
     * Then coarsening would overlap it. */
    if (iback < num_siblings && iback < num_elements
        && scheme->element_get_level (tree_class, element_compare) > level) {
      scheme->element_get_nca (tree_class, element, element_compare, parent_compare);
      T8_ASSERT (scheme->element_get_level (tree_class, parent_compare) <= level - 1);
      if (scheme->element_get_level (tree_class, parent_compare) == level - 1) {
        first_member = -1;
      }
    }

#if T8_ENABLE_MPI
    /* The first element on process rank must have child_id 0, otherwise other family members could be on
     * process rank - 1. */
    if (first_member == 0 && forest->mpirank > 0
        && scheme->element_get_child_id (tree_class, t8_element_array_index_locidx (context.elements, 0)) > 0) {
      return -1;
    }
#endif
    return first_member;
  }

  t8_forest_t forest;           /**< The forest under construction. */
  t8_forest_t forest_from;      /**< The forest that is adapted. */
  bool element_removed = false; /**< True if an element was removed on this process, false otherwise. */
  /** The elements used by \ref refine_recursive, one block of the maximum number of children per level.
   * Empty if no element of the current tree was refined recursively. */
  std::vector<t8_element_t *> refine_buffer;
  /** Two scratch elements of \ref find_family_start. Both are null if they are not allocated. */
  std::array<t8_element_t *, 2> family_scratch { nullptr, nullptr };

 private:
  /** Query the callback for the element at \a context.el_considered and apply the requested action.
   * It runs once per element. It is forced inline into the element loop of \ref adapt, since a call per element
   * costs a measurable share of the runtime of adapting with a cheap callback.
   * \param [in, out] context The current tree, \a context.el_considered is advanced past the consumed elements.
   */
  [[gnu::always_inline]] inline void
  adapt_elements (t8_adapt_tree_context &context)
  {
    /* Collect the element at context.el_considered and, if possible its siblings.*/
    t8_adapt_elements family;
    derived ().get_elements (context, family);
    T8_ASSERT (family.num_elements > 0);
    int refine_value = derived ().query (context, family);
    T8_ASSERT (family.is_family || refine_value != static_cast<int> (t8_adapt_action::coarsen));
    /* Override refine action if refinement would be illegal. */
    if (refine_value > 0
        && (context.scheme->element_get_level (context.tree_class, family.elements[0]) >= forest->maxlevel
            || !context.scheme->element_is_refinable (context.tree_class, family.elements[0]))) {
      /* Only refine an element if it does not exceed the maximum level and if it is refinable */
      refine_value = static_cast<int> (t8_adapt_action::keep);
    }

    /* Only kept elements extend the sequence of kept family members, see t8_adapt_tree_context::family_new_first. */
    if constexpr (TRecursive) {
      if (refine_value != static_cast<int> (t8_adapt_action::keep)) {
        context.family_new_first = -1;
      }
    }

    /* Dispatch for special refinement requests, for example subelements */
    if (refine_value > static_cast<int> (t8_adapt_action::refine)) {
      context.el_considered += derived ().refine_special (context, family, refine_value - 1);
      return;
    }
    /* Execute the adapt action. An if-chain with the most frequent action first measured slightly faster than a
     * switch. */
    if (refine_value == static_cast<int> (t8_adapt_action::keep)) {
      context.el_considered += derived ().keep (context, family);
    }
    else if (refine_value == static_cast<int> (t8_adapt_action::refine)) {
      context.el_considered += derived ().refine (context, family);
    }
    else if (refine_value == static_cast<int> (t8_adapt_action::coarsen)) {
      context.el_considered += derived ().coarsen (context, family);
    }
    else if (refine_value == static_cast<int> (t8_adapt_action::remove)) {
      context.el_considered += derived ().remove (context, family);
    }
    else {
      SC_ABORTF ("The adapt callback returned the invalid value %i.", refine_value);
    }
  }

  /** \return This object as the derived adaptor. */
  TDerived &
  derived ()
  {
    return static_cast<TDerived &> (*this);
  }
};

#endif /* T8_FOREST_ADAPT_HXX */
