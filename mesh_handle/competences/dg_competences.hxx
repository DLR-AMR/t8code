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

/** \file dg_competences.hxx
 * Mesh competences that are useful for discontinuous Galerkin methods. This includes the storage of the remote
 * ranks of the ghost elements and the face connectivity.
 */

#pragma once

#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_ghost/t8_forest_ghost.h>
#include <t8.h>
#include <t8_types/t8_operators.hxx>
#include <t8_vector/t8_vec.hxx>
#include <vector>
#include <algorithm>

namespace t8_mesh_handle
{
/// Dummy value for the local rank.
inline constexpr t8_procidx_t LOCAL_RANK = -1;

/**
 * This mesh competence provides the competence to store a vector with the ranks of the according elements.
 * This is always \a LOCAL_RANK for the local elements. The interesting parts are the ghost elements.
 * The order of the vector is the same as in the mesh handle.
 * \tparam TUnderlying Use the \ref element with specified competences as template parameter.
 */
template <typename TUnderlying>
struct remote_ranks_mesh_competence: public t8_crtp_operator<TUnderlying, remote_ranks_mesh_competence>
{
 public:
  /**
   * Fill \a m_ranks with LOCAL_RANK for each local element and with the
   * corresponding remote MPI rank for each ghost element, i.e.:
   *   m_ranks[0 .. num_local_elements - 1]  = LOCAL_RANK
   *   m_ranks[num_local_elements .. num_local_elements + num_ghosts - 1]
   *                                         = remote rank of that ghost
   */
  void
  fill_rank_vector () const
  {
    const TUnderlying& mesh = this->underlying ();
    const t8_locidx_t num_local = mesh.get_num_local_elements ();
    const t8_locidx_t num_ghosts = mesh.get_num_ghosts ();
    // Nothing to do if all elements are local.
    if (num_ghosts == 0) {
      m_ranks.assign (num_local, LOCAL_RANK);
      return;
    }

    /* --- Local elements: rank = LOCAL_RANK --- */
    m_ranks.resize (num_local + num_ghosts);
    std::fill_n (m_ranks.begin (), num_local, LOCAL_RANK);

    /* --- Ghost elements: determine rank per ghost element. --- */
    /* Get array with remote ranks in ascending order. */
    const t8_forest_t forest = mesh.get_forest ();
    int num_remotes = 0;
    t8_procidx_t* remotes = t8_forest_ghost_get_remotes (forest, &num_remotes);

    for (int iremote = 0; iremote < num_remotes; ++iremote) {
      const t8_procidx_t remote = remotes[iremote];
      /* First ghost-element index that belongs to this remote rank. */
      const t8_locidx_t first_elem = t8_forest_ghost_remote_first_elem (forest, remote);
      /* The number of ghost elements of this remote is the difference between first_elem and the next remote's first
       * element index. */
      t8_locidx_t num_elems_of_remote;
      if (iremote + 1 < num_remotes) {
        const t8_procidx_t next_remote = remotes[iremote + 1];
        const t8_locidx_t next_first = t8_forest_ghost_remote_first_elem (forest, next_remote);
        num_elems_of_remote = next_first - first_elem;
      }
      else {
        num_elems_of_remote = num_ghosts - first_elem;
      }

      /* Write remote rank for every ghost element of this remote. */
      for (t8_locidx_t ielem = 0; ielem < num_elems_of_remote; ++ielem) {
        m_ranks[num_local + first_elem + ielem] = remote;
      }
    }
  }

  /**
   * Get the rank associated with a given element handle.
   * \param[in] element_handle_id The ID of the element handle.
   * \return The rank of the specified element if \ref fill_rank_vector was called beforehand.
   */
  t8_procidx_t
  get_rank (t8_locidx_t element_handle_id) const
  {
    T8_ASSERT (static_cast<size_t> (element_handle_id) < m_ranks.size ());
    return m_ranks[element_handle_id];
  }

  /**
   * Get the local rank.
   * \return The local rank.
   */
  int
  get_local_rank () const
  {
    return t8_forest_get_mpirank (this->underlying ().get_forest ());
  }

 protected:
  mutable std::vector<t8_procidx_t> m_ranks;  ///< The rank of the owner for each element.
};

/** Type of the face. */
enum class face_type {
  BOUNDARY,       ///< Exactly 1 side, domain boundary.
  CONFORMAL,      ///< Exactly 2 sides, same level, all local.
  MORTAR,         ///< 1 large side + N small sides, all local.
  MPI_CONFORMAL,  ///< Exactly 2 sides, same level, exactly one remote.
  /** Mortar where at least one side (large or small) is remote.
   * If the large side is remote, the face may be \c incomplete: it lists only the small sides that are owned by this
   * rank. Small sides owned by a third rank are not reachable. Do not assume sides.size() equals the number of
   * children of the large element. Use \ref face_side::subface_index to identify which children are present.
   */
  MPI_MORTAR,
};

/** Class for the face side of an element. One \ref face can have multiple face sides of different elements. */
struct face_side
{
  int element_id;                  ///< Mesh element handle id of the side's element.
  int local_face_id;               ///< The face of that element pointing to this interface.
  t8_procidx_t rank = LOCAL_RANK;  ///< LOCAL_RANK if owned locally, else MPI rank of owner.
  /** Only for the small sides of a MORTAR or MPI_MORTAR face: The index of the subface of the large side's face that
   * is covered by this side. The order is the one of \ref t8_scheme::element_get_children_at_face of the large element
   * at its face and is thus independent of the face orientation and of the element's owner rank.
   * -1 for all other sides (boundary, conformal and the large side of a mortar). */
  int subface_index = -1;
};

/** Class for a face. A face can have multiple \ref face_side s if different elements share the same face.
 */
struct face
{
  face_type type;  ///< The face type of the face, see \ref face_type for the possible types and their meaning.
  /** The face sides of different elements adjacent to this face.
   * Order conventions for the sides in the vector depend on the face type:
   * - BOUNDARY: sides[0]     = the single local side
   * - CONFORMAL / MPI_CONFORMAL: sides[0] = primary (smaller handle id); sides[1] = secondary.
   *                              For MPI_CONFORMAL the local side is always the primary side with the smaller handle id (local ids < ghost ids).
   * - MORTAR / MPI_MORTAR: sides[0] = large side;
   *                        sides[1..N] = small sides. Their order in the vector is unspecified (e.g., local before
   *                        ghost elements). Use \ref face_side::subface_index to determine which subface of the large
   *                        side's face a small side covers.
   *                        For MPI_MORTAR with a remote large side, sides[1..N] are exactly the locally owned
   *                        small sides and N may be smaller than the number of face children of the large element.
   */
  std::vector<face_side> sides;
  int orientation = 0;  ///< Face orientation code for coordinate permutation.
};

/**
 * Mesh competence to build a unique vector of faces, where each face appears exactly once.
 * This is useful for DG methods, where we need to loop over faces and access the neighboring elements across the face.
 * This mesh competence should be combined with the competence \ref remote_ranks_mesh_competence.
 * Each vector entry is of type \ref face and we have the following uniqueness rules for the face types specified in
 * \ref face_type :
 * - BOUNDARY: only one local side exists, always added.
 * - CONFORMAL / MPI_CONFORMAL: added by the side whose element has the smaller handle_id.
 *      For a local–ghost pair the local element always has the smaller id (local ids < ghost ids),
 *      so the local side is always the one that inserts the face.
 * - MORTAR / MPI_MORTAR: the large (coarser) side owns the face and inserts it (also for ghosts).
 *      The small sides are specified in sides.
 * A face is built from the sides that are visible on this rank. For a mortar whose large side is
 * a ghost, only the locally owned small sides are recorded and the same face is recorded on the other
 * ranks holding the remaining small sides, each with its own subset. Codes that need the complete
 * mortar on one rank must exchange the small-side lists separately.
 * Additionally, a vector is built that holds the face indices for each element.
 *
 * \tparam TUnderlying Use the \ref mesh with specified competences as template parameter.
 */
template <typename TUnderlying>
struct face_vector_mesh_competence: public t8_crtp_operator<TUnderlying, face_vector_mesh_competence>
{
 public:
  /**
   * Build \a m_faces so that every face touching at least one local element appears exactly once.
   * Simultaneously populate \a m_element_face_vector so that m_element_face_vector[element_handle_id][face_id] gives the
   * index of the corresponding face in m_faces.
   */
  void
  fill_unique_face_vector () const
  {
    if (!m_faces.empty () || !m_element_face_vector.empty ()) {
      m_faces.clear ();
      m_element_face_vector.clear ();
    }
    const TUnderlying& mesh = this->underlying ();
    T8_ASSERT (mesh.is_balanced ());
    // Ensure that rank vector is set.
    if constexpr (TUnderlying::has_remote_ranks_mesh_competence ()) {
      mesh.fill_rank_vector ();
    }
    else {
      SC_ABORT ("Use remote_ranks_mesh_competence together with face_vector_mesh_competence.\n");
    }

    const t8_forest_t forest = mesh.get_forest ();
    SC_CHECK_ABORT (!t8_forest_has_incomplete_trees (forest),
                    "This functionality is not specified for incomplete trees.\n");
    SC_CHECK_ABORT ((t8_forest_get_mpisize (forest) == 1) || t8_forest_has_ghosts (forest),
                    "Filling the unique face vector only makes sense with ghosts to find all neighbors!\n");

    // Vector should store one entry per face of each element, so reserve space accordingly.
    m_element_face_vector.assign (mesh.get_num_local_elements () + mesh.get_num_ghosts (), {});

    // Check each face of each element and insert into vectors.
    for (const auto& elem : mesh) {
      const int handle_id = elem.get_element_handle_id ();
      const int num_faces = elem.get_num_faces ();
      if (m_element_face_vector[handle_id].empty ()) {
        m_element_face_vector[handle_id].assign (num_faces, -1);
      }
      for (int iface = 0; iface < num_faces; ++iface) {
        // Continue if the face entry is already filled.
        if (m_element_face_vector[handle_id][iface] != -1) {
          continue;
        }
        // Get neighbors and their dual face numbers to check the face_type.
        std::vector<int> dual_faces;
        auto neighs = elem.get_face_neighbors (iface, dual_faces);
        const int num_neighs = static_cast<int> (neighs.size ());

        if (num_neighs == 0) {
          /* --- BOUNDARY --- */
          face f { face_type::BOUNDARY, { { handle_id, iface, LOCAL_RANK } }, /* orientation= */ 0 };
          const int face_idx = static_cast<int> (m_faces.size ());
          m_faces.push_back (std::move (f));
          m_element_face_vector[handle_id][iface] = face_idx;
        }
        else if (num_neighs == 1) {
          const int neigh_id = neighs[0]->get_element_handle_id ();
          const t8_procidx_t neigh_rank = mesh.get_rank (neigh_id);

          if (elem.get_level () == neighs[0]->get_level ()) {
            /* --- CONFORMAL or MPI_CONFORMAL --- */
            // Insert only from the side with the smaller handle_id so that each conformal face appears exactly once.
            if (handle_id < neigh_id) {
              face f;
              f.type = (neigh_rank != LOCAL_RANK) ? face_type::MPI_CONFORMAL : face_type::CONFORMAL;
              f.sides.push_back ({ handle_id, iface, LOCAL_RANK });
              f.sides.push_back ({ neigh_id, dual_faces[0], neigh_rank });
              f.orientation = elem.get_face_orientation (iface);

              const int face_idx = static_cast<int> (m_faces.size ());
              m_faces.push_back (std::move (f));
              m_element_face_vector[handle_id][iface] = face_idx;
              // Write neighbor information into m_element_face_vector.
              if (m_element_face_vector[neigh_id].empty ()) {
                m_element_face_vector[neigh_id].assign (neighs[0]->get_num_faces (), -1);
              }
              m_element_face_vector[neigh_id][dual_faces[0]] = face_idx;
            }
          }
          else if (elem.get_level () > neighs[0]->get_level ()) {
            /* --- Small side of a MORTAR or MPI_MORTAR --- */
            /* The large (coarser) neighbour owns and inserts this face.
             * We only need to do something here if the neighbor is remote.
             */
            if (neigh_rank == LOCAL_RANK) {
              continue;  // local large side will insert the face, so we can skip this.
            }

            // Check if the ghost is already inserted by another small mortar. If yes, only add the face to the neighbor's \a sides array.
            const int subface_index = compute_subface_index (elem, iface, *neighs[0], dual_faces[0]);
            if (!m_element_face_vector[neigh_id].empty () && m_element_face_vector[neigh_id][dual_faces[0]] != -1) {
              m_faces[m_element_face_vector[neigh_id][dual_faces[0]]].sides.push_back (
                { handle_id, iface, LOCAL_RANK, subface_index });
              m_element_face_vector[handle_id][iface] = m_element_face_vector[neigh_id][dual_faces[0]];
              continue;
            }

            // Add large mortar face (ghost) to \a m_faces and update \a m_element_face_vector.
            const int orientation = elem.get_face_orientation (iface);
            face f { face_type::MPI_MORTAR,
                     { { neigh_id, dual_faces[0], neigh_rank },  // Large mortar first.
                       { handle_id, iface, LOCAL_RANK, subface_index } },
                     orientation };

            const int face_idx = static_cast<int> (m_faces.size ());
            m_faces.push_back (std::move (f));
            m_element_face_vector[handle_id][iface] = face_idx;
            if (m_element_face_vector[neigh_id].empty ()) {
              m_element_face_vector[neigh_id].assign (neighs[0]->get_num_faces (), -1);
            }
            m_element_face_vector[neigh_id][dual_faces[0]] = face_idx;
          }
          // No other case possible without incomplete trees.
        }
        else {
          /* --- Large side of a MORTAR or MPI_MORTAR (num_neighs > 1) ---  */
          // We are the coarse element; neighs are all small mortars.
          bool any_remote = std::any_of (neighs.begin (), neighs.end (), [&] (const auto* neigh) {
            return mesh.get_rank (neigh->get_element_handle_id ()) != LOCAL_RANK;
          });
          // Face index for the face we are about to insert.
          const int face_idx = static_cast<int> (m_faces.size ());
          m_element_face_vector[handle_id][iface] = face_idx;

          face f;
          f.type = any_remote ? face_type::MPI_MORTAR : face_type::MORTAR;
          f.orientation = elem.get_face_orientation (iface);
          f.sides.push_back ({ handle_id, iface, LOCAL_RANK });
          // Add small mortars to the sides vector and record face index for the small mortars in m_element_face_vector.
          for (int ineigh = 0; ineigh < num_neighs; ++ineigh) {
            const int neigh_id = neighs[ineigh]->get_element_handle_id ();
            const t8_procidx_t neigh_rank = mesh.get_rank (neigh_id);
            const int subface_index = compute_subface_index (*neighs[ineigh], dual_faces[ineigh], elem, iface);
            f.sides.push_back ({ neigh_id, dual_faces[ineigh], neigh_rank, subface_index });

            if (m_element_face_vector[neigh_id].empty ()) {
              m_element_face_vector[neigh_id].assign (neighs[ineigh]->get_num_faces (), -1);
            }
            m_element_face_vector[neigh_id][dual_faces[ineigh]] = face_idx;
          }
          // Insert face f.
          m_faces.push_back (std::move (f));
        }
      }
    }
  }

  /** Get the vector of unique faces. \ref fill_unique_face_vector must be called beforehand to populate the vector.
   * \return Const reference to the vector of faces.
   */
  const std::vector<face>&
  get_unique_face_vector () const
  {
    T8_ASSERTF (!m_faces.empty (), "m_faces has not been set. Call fill_unique_face_vector() first.");
    return m_faces;
  }

  /** Get the vector with indices of faces for each mesh handle element.
   * \ref fill_unique_face_vector must be called beforehand to populate the vector.
   * \return Const reference to the element-face vector.
   */
  const std::vector<std::vector<int>>&
  get_element_face_vector () const
  {
    T8_ASSERTF (!m_element_face_vector.empty (),
                " m_element_face_vector has not been set. Call fill_unique_face_vector() first.");
    return m_element_face_vector;
  }

 protected:
  /**
   * Compute the index of the subface of the large element's face that is covered by the small element.
   * \param [in] small_elem  The finer element (one level finer than \a large_elem).
   * \param [in] small_face  The face of \a small_elem that touches \a large_elem.
   * \param [in] large_elem  The coarser element.
   * \param [in] large_face  The face of \a large_elem that touches \a small_elem (dual face of \a small_face).
   * \return The subface index in the order of \ref t8_scheme::element_get_children_at_face of \a large_elem.
   */
  template <typename TElement>
  int
  compute_subface_index (const TElement& small_elem, const int small_face, const TElement& large_elem,
                         const int large_face) const
  {
    const t8_forest_t forest = this->underlying ().get_forest ();
    const t8_eclass_t large_tree_class = t8_forest_get_tree_class (forest, large_elem.get_local_tree_id ());
    return t8_forest_leaf_neighbor_subface (forest, small_elem.get_local_tree_id (), small_elem.get_forest_element (),
                                            small_face, large_tree_class, large_elem.get_forest_element (), large_face);
  }

  /** Vector with one entry per unique face. */
  mutable std::vector<face> m_faces;
  /** For each element (local + ghost), the list of indices into m_faces
   * that this element participates in. One entry per face of the element. */
  mutable std::vector<std::vector<int>> m_element_face_vector;
};
}  // namespace t8_mesh_handle
