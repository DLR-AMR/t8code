/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element classes in parallel.

  Copyright (C) 2024 the developers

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

/** \file t8_forest_ghost.h
 * Routines to manage and access the ghost layer structure of a forest.
 */

#ifndef T8_FOREST_GHOST_H
#define T8_FOREST_GHOST_H

#include <t8.h>
#include <t8_forest/t8_forest_general.h>

/** Opaque pointer to the ghost elements of a forest. */
typedef struct t8_forest_ghost *t8_forest_ghost_t;

T8_EXTERN_C_BEGIN ();

/**
 * A local tree of this process, restricted to those leaf elements that are ghosts on the remote process
 * \a mpirank. There is one such struct per (local tree, remote process) pair. They are stored, sorted by
 * local tree id, in the \a remote_trees array of the corresponding \ref t8_ghost_remote_t. Will be sent to
 * the remote process during \ref t8_forest_ghost_definition::communicate_ghost_elements.
 */
typedef struct
{
  t8_gloidx_t global_id;       /**< The global id of the (local) tree. */
  t8_procidx_t mpirank;        /**< The rank of the remote process that has these elements as ghosts. */
  t8_element_array_t elements; /**< Copies of the leaf elements that are ghosts on \a mpirank, in SFC order. */
  sc_array_t element_indices;  /**< The tree-local index (\ref t8_locidx_t) of each entry in \a elements. */
  t8_eclass_t eclass;          /**< The element class of the tree. */
} t8_ghost_remote_tree_t;

/**
 * All local leaf elements of this process that are ghosts on the remote process \a remote_rank.
 * There is one such struct per remote process. They are stored in the \a remote_ghosts hash array of the
 * ghost structure, hashed by \a remote_rank; the ranks themselves are listed in \a remote_processes.
 * Will be sent to the remote process during \ref t8_forest_ghost_definition::communicate_ghost_elements.
 */
typedef struct
{
  t8_procidx_t remote_rank; /**< The rank of the remote process that has these elements as ghosts. */
  t8_locidx_t num_elements; /**< The total number of elements over all entries in \a remote_trees. */
  sc_array_t remote_trees;  /**< The \ref t8_ghost_remote_tree_t of each local tree that has ghosts on
                                 \a remote_rank, sorted by local tree id. */
} t8_ghost_remote_t;

/* We enumerate the ghost trees by 0, 1, ..., num_ghost_trees - 1
 * In the context of a forest we add the number of local trees as offset,
 * so that we have a range of trees:
 *
 * | 0, 1, ..., num_trees - 1 | num_trees, ..., num_trees + num_ghosts - 1 |
 *
 *      local trees                           ghost trees
 *
 * For the functions in this header an argument lghost_tree always
 * means a number 0 <= lghost_tree < num_ghost_trees - 1
 */

/**
 * Return the number of trees in a ghost.
 *
 * \param[in] forest  The forest.
 *
 * \return The number of trees in the forest's ghost (or 0 if ghost structure does not exist).
 */
t8_locidx_t
t8_forest_ghost_num_trees (const t8_forest_t forest);

/** Return the element offset of a ghost tree.
 * \param [in]      forest      The forest with constructed ghost layer.
 * \param [in]      lghost_tree A local ghost id of a ghost tree.
 * \return                      The element offset of this ghost tree within the set of local ghost elements.
 * \note forest must be committed before calling this function.
 */
t8_locidx_t
t8_forest_ghost_get_tree_element_offset (t8_forest_t forest, t8_locidx_t lghost_tree);

/** Given an index in the ghost_tree array, return this tree's number of leaf elements
 * \param [in]  forest      The \a forest. Ghost layer must exist.
 * \param [in]  lghost_tree The ghost tree id of a ghost tree.
 * \return                  The number of ghost leaf elements of the tree.
 * \a forest must be committed before calling this function.
 */
t8_locidx_t
t8_forest_ghost_tree_num_leaf_elements (t8_forest_t forest, t8_locidx_t lghost_tree);

/** Get a pointer to the ghost leaf element array of a ghost tree.
 * \param [in]  forest    The forest. Ghost layer must exist.
 * \param [in]  lghost_tree The ghost tree id of a ghost tree. 0 <= \a lghost_tree < num_ghost_trees
 * \return                A pointer to the array of ghost leaf elements of the tree.
 * \a forest must be committed before calling this function.
 */
t8_element_array_t *
t8_forest_ghost_get_tree_leaf_elements (const t8_forest_t forest, const t8_locidx_t lghost_tree);

/** Given a global tree compute the ghost local tree id of it.
 * \param [in]  forest    The forest. Ghost layer must exist.
 * \param [in]  gtreeid   A global tree in \a forest.
 * \return                If \a gtreeid is also a ghost tree, the index in
 *                        the ghost->ghost_trees array of the tree.
 *                        Otherwise a negative number.
 * \a forest must be committed before calling this function.
 * \see https://github.com/DLR-AMR/t8code/wiki/Tree-indexing for more details about tree indexing.
 */
t8_locidx_t
t8_forest_ghost_get_ghost_treeid (t8_forest_t forest, t8_gloidx_t gtreeid);

/**
  * Given an index in the ghost_tree array, return this tree's element class.
  *
  * \param[in] forest       A committed forest.
  * \param[in] lghost_tree  The tree's local index in the ghost_tree array.
  *
  * \return The element class of the given tree.
 */
t8_eclass_t
t8_forest_ghost_get_tree_class (const t8_forest_t forest, const t8_locidx_t lghost_tree);

/** Given a local ghost tree compute the global tree id of it.
 * \param [in]  forest    The forest. Ghost layer must exist.
 * \param [in]  lghost_tree The ghost tree id of a ghost tree. (0 <= \a lghost_tree < num_ghost_trees)
 * \return                The global id of the local ghost tree \a lghost_tree.
 * \a forest must be committed before calling this function.
 * \see https://github.com/DLR-AMR/t8code/wiki/Tree-indexing for more details about tree indexing.
 */
t8_gloidx_t
t8_forest_ghost_get_global_treeid (const t8_forest_t forest, const t8_locidx_t lghost_tree);

/** Given an index into the ghost_trees array and for that tree an element index,
 *  return the corresponding element.
 * \param [in]  forest      The \a forest. Ghost layer must exist.
 * \param [in]  lghost_tree The ghost tree id of a ghost tree.
 * \param [in]  lelement    The local id of the ghost leaf element considered.
 * \return                  A pointer to the ghost leaf element.
 * \a forest must be committed before calling this function.
 */
t8_element_t *
t8_forest_ghost_get_leaf_element (t8_forest_t forest, t8_locidx_t lghost_tree, t8_locidx_t lelement);

/**
 * Query whether a given element is a ghost of a certain tree in a forest.
 *
 * \param [in]  forest    The forest.
 * \param [in]  element   An element of a ghost tree in \a forest.
 * \param [in]  lghost_tree A local ghost tree id of \a forest. (0 <= \a lghost_tree < num_ghost_trees)
 * \return True (non-zero) if and only if \a element is a ghost in \a lghost_tree of \a forest.
 * \note \a forest must be committed before calling this function.
 */
int
t8_forest_element_is_ghost (const t8_forest_t forest, const t8_element_t *element, const t8_locidx_t lghost_tree);

/** Return the first local ghost tree of a remote rank.
 * \param [in] forest   A forest with constructed ghost layer.
 * \param [in] remote   A remote rank of the ghost layer in \a forest.
 * \return              The ghost tree id of the first ghost tree that stores ghost
 *                      elements of \a remote.
 */
t8_locidx_t
t8_forest_ghost_remote_first_tree (t8_forest_t forest, int remote);

/** Return the local index of the first ghost element that belongs to a given remote rank.
 * \param [in] forest   A forest with constructed ghost layer.
 * \param [in] remote   A remote rank of the ghost layer in \a forest.
 * \return              The index i in the ghost elements of the first element of rank \a remote
 */
t8_locidx_t
t8_forest_ghost_remote_first_elem (t8_forest_t forest, int remote);

/** Increase the reference count of a ghost structure.
 * \param [in,out]  ghost     On input, this ghost structure must exist with
 *                            positive reference count.
 */
void
t8_forest_ghost_ref (t8_forest_ghost_t ghost);

/** Decrease the reference count of a ghost structure.
 * If the counter reaches zero, the ghost structure is destroyed.
 * See also \ref t8_forest_ghost_destroy, which is to be preferred when it is
 * known that the last reference to a cmesh is deleted.
 * \param [in,out]  pghost      On input, the ghost structure pointed to must
 *                              exist with positive reference count.
 *                              If the reference count reaches zero, the ghost
 *                              structure is destroyed and this pointer is set to NULL.
 *                              Otherwise, the pointer is not changed.
 */
void
t8_forest_ghost_unref (t8_forest_ghost_t *pghost);

/** Verify that a ghost structure has only one reference left and destroy it.
 * This function is preferred over \ref t8_forest_ghost_unref when it is known that the last reference is to be deleted.
 * \param [in,out]  pghost     This ghost structure must have a reference count of one.
 *                             It can be in any state (committed or not).
 *                             Then it effectively calls \ref t8_forest_ghost_unref.
 */
void
t8_forest_ghost_destroy (t8_forest_ghost_t *pghost);

/** Create one layer of ghost elements for a forest.
 * This function is collective. Every process gets a ghost structure,
 * which is empty on processes without local elements.
 * \see t8_forest_set_ghost
 * \param [in,out]    forest     The forest.
 * \a forest must be committed before calling this function.
 */
void
t8_forest_ghost_create (t8_forest_t forest);

/** Return the remote struct of a given remote rank.
 * \param [in] forest   A forest with constructed ghost layer.
 * \param [in] remote   A remote rank of the ghost layer in \a forest.
 * \return              The \ref t8_ghost_remote_t of \a remote.
 */
t8_ghost_remote_t *
t8_forest_ghost_get_remote (t8_forest_t forest, int remote);

/** Return the array of remote ranks.
 * \param [in] forest   A forest with constructed ghost layer.
 * \param [in,out] num_remotes On output the number of remote ranks is stored here.
 * \return              The array of remote ranks in ascending order.
 */
t8_procidx_t *
t8_forest_ghost_get_remotes (t8_forest_t forest, int *num_remotes);

T8_EXTERN_C_END ();

#endif /* !T8_FOREST_GHOST_H */
