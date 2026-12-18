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

/** \file mesh.hxx
 * Definition of the mesh class of the handle.
 */

#pragma once

#include <t8.h>
#include "element.hxx"
#include "competence_pack.hxx"
#include "internal/adapt.hxx"
#include "internal/interpolate.hxx"
#include "competences/element_data_competences.hxx"
#include "concepts.hxx"
#include <t8_forest/t8_forest_balance.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_ghost/t8_forest_ghost.h>
#include <t8_forest/t8_forest_ghost/t8_forest_ghost_definition_base.hxx>
#include <t8_forest/t8_forest_boundary_conditions/t8_forest_boundary_conditions.hxx>
#include <t8_forest/t8_forest_iterate.h>
#include <t8_forest/t8_forest_subelement.hxx>
#include <vector>
#include <functional>
#include <memory>
#include <span>
#include <type_traits>
#include <algorithm>

namespace t8_mesh_handle
{

/** Concept to ensure that a type is an element competence pack.
 */
template <typename TType>
concept ElementCompetencePack = requires { typename TType::is_element_competence_pack; };
/** Concept to ensure that a type is a mesh competence pack.
 */
template <typename TType>
concept MeshCompetencePack = requires { typename TType::is_mesh_competence_pack; };

/**
 * Wrapper for a forest that enables it to be handled as a simple mesh object.
 * \tparam TElementCompetencePack The competences you want to add to the default functionality of the elements.
 *         \see element for more details on the choice of the template parameter.
 *         \note Please pack your competences using the \ref element_competence_pack class.
 * \tparam TMeshCompetencePack The competences you want to add to the default functionality of the mesh.
 *         \note Please pack your competences using the \ref t8_mesh_handle::mesh_competence_pack class.
 *         One of the most important competences to add is \ref element_data_mesh_competence.
 */
template <ElementCompetencePack TElementCompetencePack = element_competence_pack<>,
          MeshCompetencePack TMeshCompetencePack = mesh_competence_pack<>>
class mesh: public TMeshCompetencePack::template apply<mesh<TElementCompetencePack, TMeshCompetencePack>> {
 public:
  using SelfType = mesh<TElementCompetencePack, TMeshCompetencePack>; /**< Type of the current class. */
  using element_class = typename TElementCompetencePack::template apply<
    SelfType, element>;  /**< The element class of the mesh with given competences. */
  friend element_class;  /**< Element class as friend such that private members (e.g. the forest) can be accessed. */
  using mesh_tag = void; /**< Mesh tag for identification in concept. */
  using mesh_const_iterator =
    typename std::vector<element_class>::const_iterator; /**< Constant iterator type for the mesh elements. */
  using mesh_iterator =
    typename std::vector<element_class>::iterator;              /**< Non-const iterator type for the mesh elements. */
  friend struct element_data_element_competence<element_class>; /**< Friend struct to access its element data vector. */

  // --- Definition of callback types. ---
  /** Callback function prototype to decide for refining and coarsening of a family of elements
   * or one element in a mesh handle.
   * If \a elements contains more than one element, they must form a family and we decide whether this family should be
   * coarsened or only the first element should be refined.
   * Family means multiple elements that can be coarsened into one parent element.
   * \see set_adapt for the usage of this callback.
   * \param [in] mesh     The mesh that should be adapted.
   * \param [in] elements One element or a family of elements (if more than one element) to consider for adaptation.
   * \return 1 if the first entry in \a elements should be refined,
   *        -1 if the family \a elements shall be coarsened,
   *         0 else.
   * \note We currently do not provide functionality to delete elements.
   */
  using adapt_callback_type = std::function<int (const SelfType& mesh, std::span<const element_class> elements)>;

  /** Templated callback function prototype to decide for refining and coarsening of a family of elements
   * or one element in a mesh handle including user data.
   * See the version without user_data \ref adapt_callback_type for more details.
   * Use \ref mesh_adapt_callback_wrapper to convert this type into \ref adapt_callback_type
   * to be able to pass the callback to \ref set_adapt.
   * \tparam TUserDataType The type of the user data to be passed to the callback.
   * \param [in] mesh       The mesh that should be adapted.
   * \param [in] elements One element or a family of elements (if more than one element) to consider for adaptation.
   * \param [in] user_data The user data to be used during the adaptation process.
   * \return 1 if the first entry in \a elements should be refined,
   *        -1 if the family \a elements shall be coarsened,
   *         0 else.
   * \note We currently do not provide functionality to delete elements.
   */
  template <typename TUserDataType>
  using adapt_callback_type_with_userdata
    = std::function<int (const SelfType& mesh, std::span<const element_class> elements, TUserDataType user_data)>;

  /** Callback function prototype to interpolate the element data after refining or coarsening.
   * The callback is applied in each \ref commit that adapts or balances the mesh, if element data is set.
   * \note You need to include \ref interpolate_element_data_mesh_competence to your competences to be able to
   * interpolate. The best way to do this is via the predefined pack \ref interpolate_data_mesh_competence_pack
   * defined in \ref competence_pack.hxx.
   *
   * For each group of elements that changed during adaption or balancing, the outgoing elements of the old mesh are
   * passed in \a old_elements and the incoming elements of the new mesh in \a new_elements; the callback reads the old
   * data and writes the interpolated data onto the new elements. \a refine is the value \ref adapt_callback_type
   * returned for this group.
   * \see interpolate_element_data_mesh_competence::set_interpolate_callback for the usage of this callback.
   * \param [in]     mesh_old     The old mesh that is adapted from.
   * \param [in,out] mesh_new     The new mesh constructed from \a mesh_old.
   * \param [in]     refine       -1 if the family \a old_elements got coarsened, 0 if the element was not touched,
   *                            1 if the element got refined. Same convention as the return of \ref adapt_callback_type.
   * \param [in]     old_elements Span over the outgoing elements: the whole family on coarsening,
   *                              a single element if refined or untouched.
   * \param [in,out] new_elements Span over the incoming elements to write the interpolated data to: the children on
   *                              refinement, a single element if coarsened or untouched.
   */
  using interpolate_callback_type
    = std::function<void (const SelfType& mesh_old, SelfType& mesh_new, const int refine,
                          std::span<const element_class> old_elements, std::span<element_class> new_elements)>;

  /** Templated callback function prototype to interpolate the element data after refining or coarsening,
   * including user data.
   * See the version without user_data \ref interpolate_callback_type for more details.
   * Use \ref mesh_interpolate_callback_wrapper to convert this type into \ref interpolate_callback_type
   * to be able to pass the callback to \ref interpolate_element_data_mesh_competence::set_interpolate_callback
   * (see \ref element_data_competences.hxx).
   * \tparam TUserDataType The type of the user data to be passed to the callback.
   * \param [in]     mesh_old     The old mesh that is adapted from.
   * \param [in,out] mesh_new     The new mesh constructed from \a mesh_old.
   * \param [in]     refine       -1 if the family got coarsened, 0 if the element was not touched, 1 if it got refined.
   * \param [in]     old_elements Span over the outgoing elements from \a mesh_old.
   * \param [in,out] new_elements Span over the incoming elements to write the interpolated data to from \a mesh_new.
   * \param [in]     user_data    The user data to be used during the interpolation.
   */
  template <typename TUserDataType>
  using interpolate_callback_type_with_userdata = std::function<void (
    const SelfType& mesh_old, SelfType& mesh_new, const int refine, std::span<const element_class> old_elements,
    std::span<element_class> new_elements, TUserDataType user_data)>;

  // --- Constructor and destructor. ---
  /**
   * Constructor for a mesh of the handle.
   * \param [in] forest The forest from which the mesh should be created.
   */
  mesh (t8_forest_t forest): m_forest (forest)
  {
    T8_ASSERT (t8_forest_is_committed (m_forest));
    update_elements ();
  }

  /**
   * Destructor for a mesh of the handle.
   * The forest in use will be unreferenced.
   * Call \ref t8_forest_ref before if you want to keep it alive.
   * If the mesh has settings that were not committed (e.g. \ref set_adapt was called without \ref commit),
   * these are discarded: The adapt context is unregistered and the uncommitted forest is destroyed.
   */
  ~mesh ()
  {
    if (m_uncommitted_forest != nullptr) {
      // Remove the adapt context of this mesh from the registry, since it references this mesh.
      if (detail::adapt_registry::get (m_forest) != nullptr) {
        detail::adapt_registry::unregister_context (m_forest);
      }
      /* The uncommitted forest uses m_forest as set_from without referencing it (see e.g. set_adapt).
       * Destroying the uncommitted forest unreferences set_from, so we reference m_forest beforehand to keep
       * the reference count consistent with the unref of m_forest below. */
      if (t8_forest_get_set_from (m_uncommitted_forest) != nullptr) {
        t8_forest_ref (m_forest);
      }
      t8_forest_unref (&m_uncommitted_forest);
    }
    t8_forest_unref (&m_forest);
  }

  /** Deleted copy constructor. Needed because of the user-defined destructor (rule of five).
   * We delete the copy constructor because the mesh needs a fixed address:
   * Every element in \a m_elements stores a pointer to its underlying mesh.
   * A copy would keep pointing to the original mesh and updating all elements is expensive.
   * Additionally, \a m_forest would be shared without being referenced, which leads to a double unref.
   * Use a smart pointer (e.g. std::unique_ptr) if the mesh needs to be passed around.
   */
  mesh (const mesh&) = delete;

  /** Deleted copy assignment operator. See deleted copy constructor for reasons.
   */
  mesh&
  operator= (const mesh&)
    = delete;

  /** Deleted move constructor.
   * Moving changes the address of the mesh, such that the pointers to the mesh in \a m_elements are invalid.
   * See copy constructor for details.
   */
  mesh (mesh&&) = delete;

  /** Deleted move assignment operator. See move constructor for details.
    */
  mesh&
  operator= (mesh&&)
    = delete;

  // --- Getter for mesh related information. ---
  /**
   * Getter for the number of local elements in the mesh.
   * \return Number of local elements in the mesh.
   */
  t8_locidx_t
  get_num_local_elements () const
  {
    return t8_forest_get_local_num_leaf_elements (m_forest);
  }

  /**
   * Getter for the number of global elements in the mesh.
   * \return Number of global elements in the mesh.
   */
  t8_gloidx_t
  get_num_global_elements () const
  {
    return t8_forest_get_global_num_leaf_elements (m_forest);
  }

  /**
   * Getter for the number of ghost elements.
   * \return Number of ghost elements in the mesh.
   */
  t8_locidx_t
  get_num_ghosts () const
  {
    return t8_forest_get_num_ghosts (m_forest);
  }

  /**
   * Getter for the dimension of the mesh.
   * \return The dimension.
   */
  int
  get_dimension () const
  {
    return t8_forest_get_dimension (m_forest);
  }

  /** Check whether the mesh has boundary conditions assigned.
   *  \return True if the underlying forest has boundary conditions, false otherwise.
   */
  bool
  has_boundary_conditions () const
  {
    return t8_forest_has_boundary_conditions (m_forest);
  }

  /**
   * Getter for the forest the mesh is defined for.
   * \return The forest the mesh is defined for.
   */
  t8_forest_t
  get_forest () const
  {
    return m_forest;
  }

  /** Check if the local elements of the mesh are balanced.
   * The mesh is said to be balanced if the level difference between face neighbors is at most 1.
   * \return true if the local elements are balanced, false otherwise.
   */
  bool
  is_balanced () const
  {
    return t8_forest_is_balanced (m_forest);
  }

  /** Check if the mesh is conformal, i.e. no element has hanging nodes on any of its faces.
   *  The check uses \ref element::has_hanging_node and thus uses cached neighbors.
   *  This function is collective and has to be called on all processes.
   *  \return True if the mesh is conformal on all processes, false otherwise.
   */
  bool
  is_conformal () const
  {
    if (this->get_dimension () <= 1) {
      return true;  // 1D or lower-dimensional meshes are always conformal.
    }
    SC_CHECK_ABORT (!t8_forest_has_subelements (m_forest),
                    "The conformity check is not possible for meshes with subelements.");
    const bool locally_conformal
      = std::all_of (cbegin (), cend (), [] (const element_class& element) { return !element.has_hanging_node (); });
    int local = locally_conformal ? 1 : 0;
    int global = 0;
    const int mpiret = sc_MPI_Allreduce (&local, &global, 1, sc_MPI_INT, sc_MPI_LAND, t8_forest_get_mpicomm (m_forest));
    SC_CHECK_MPI (mpiret);
    return global != 0;
  }

  /** Check if the mesh is curved/the elements of the mesh can be curved.
   *  The mesh is considered curved if it can produce at least one non-linear element.
   *  See \ref t8_cmesh_is_curved.
   *  \return True if the mesh is curved, false otherwise.
   */
  inline bool
  is_curved () const
  {
    return t8_cmesh_is_curved (t8_forest_get_cmesh (m_forest));
  }

  // --- Methods to access elements. ---
  /**
   * Returns a constant iterator to the first (local) mesh element.
   * \return Constant iterator to the first (local) mesh element.
   */
  mesh_const_iterator
  cbegin () const
  {
    return m_elements.cbegin ();
  }

  /**
   * Returns a constant iterator to a mesh element following the last (local) element of the mesh.
   * \return Constant iterator to the mesh element following the last (local) element of the mesh.
   */
  mesh_const_iterator
  cend () const
  {
    return m_elements.cend ();
  }

  /**
   * Returns an iterator to the first (local) mesh element.
   * \return Iterator to the first (local) mesh element.
   */
  mesh_iterator
  begin ()
  {
    return m_elements.begin ();
  }

  /**
   * Returns an iterator to a mesh element following the last (local) element of the mesh.
   * \return Iterator to the mesh element following the last (local) element of the mesh.
   */
  mesh_iterator
  end ()
  {
    return m_elements.end ();
  }

  /**
   * Returns a constant iterator to the first (local) mesh element.
   * \return Constant iterator to the first (local) mesh element.
   */
  mesh_const_iterator
  begin () const
  {
    return this->cbegin ();
  }

  /**
   * Returns a constant iterator to a mesh element following the last (local) element of the mesh.
   * \return Constant iterator to the mesh element following the last (local) element of the mesh.
   */
  mesh_const_iterator
  end () const
  {
    return this->cend ();
  }

  /**
   * Getter for an element given its local index. This could be a (local) mesh element or
   *  a ghost element.
   * The indices 0, 1, ... num_local_el - 1 refer to local mesh elements and
   *    num_local_el , ... , num_local_el + num_ghosts - 1 refer to ghost elements.
   * \param [in] local_index The local index of the element to access.
   * \return Constant reference to the element.
   */
  const element_class&
  operator[] (t8_locidx_t local_index) const
  {
    T8_ASSERT (0 <= local_index && local_index < get_num_local_elements () + get_num_ghosts ());
    if (local_index < get_num_local_elements ()) {
      return m_elements[local_index];
    }
    else {
      return m_ghosts[local_index - get_num_local_elements ()];
    }
  }

  /**
   * Non const version of operator above.
   * \param [in] local_index The local index of the element to access.
   * \return Reference to the element.
   */
  element_class&
  operator[] (t8_locidx_t local_index)
  {
    return const_cast<element_class&> (static_cast<const mesh*> (this)->operator[] (local_index));
  }

  // --- Methods to change the mesh, e.g. adapt, partition, balance, ... ---
  /** Wrapper to convert an interpolate callback with user data of type \ref interpolate_callback_type_with_userdata
   * into a callback without user data of type \ref interpolate_callback_type using the defined user data \a user_data.
   * The returned callback can be passed to \ref interpolate_element_data_mesh_competence::set_interpolate_callback.
   * See also \ref element_data_competences.hxx for the interpolation competence.
   * \tparam TUserDataType The type of the user data to be passed to the callback.
   * \param [in] interpolate_callback_with_userdata The interpolate callback including user data.
   * \param [in] user_data The user data to be used during the interpolation process.
   * \return An interpolate callback without user data parameter that can be passed to
   *          \ref interpolate_element_data_mesh_competence::set_interpolate_callback.
   */
  template <typename TUserDataType>
  static interpolate_callback_type
  mesh_interpolate_callback_wrapper (
    interpolate_callback_type_with_userdata<TUserDataType> interpolate_callback_with_userdata,
    const TUserDataType& user_data)
  {
    return [=] (const SelfType& mesh_old, SelfType& mesh_new, const int refine,
                std::span<const element_class> old_elements, std::span<element_class> new_elements) {
      return interpolate_callback_with_userdata (mesh_old, mesh_new, refine, old_elements, new_elements, user_data);
    };
  }

  /** Wrapper to convert an adapt callback with user data of type \ref adapt_callback_type_with_userdata
   * into a callback without user data of type \ref adapt_callback_type using the defined user data \a user_data.
   * This is required to pass an adapt callback with user data to \ref set_adapt.
   * \tparam TUserDataType The type of the user data to be passed to the callback.
   * \param [in] adapt_callback_with_userdata The adapt callback including user data.
   * \param [in] user_data The user data to be used during the adaptation process.
   * \return An adapt callback without user data parameter that can be passed to \ref set_adapt.
   */
  template <typename TUserDataType>
  static adapt_callback_type
  mesh_adapt_callback_wrapper (adapt_callback_type_with_userdata<TUserDataType> adapt_callback_with_userdata,
                               const TUserDataType& user_data)
  {
    return [=] (const SelfType& mesh, std::span<const element_class> elements) {
      return adapt_callback_with_userdata (mesh, elements, user_data);
    };
  }

  /** Set an adapt function to be used to adapt the mesh on committing.
   * \param [in] adapt_callback The adapt callback used on committing.
   * \note The adaptation is carried out only when \ref commit is called.
   * \note We currently do not provide the functionality to delete elements.
   * \note This function can be called only once before each \ref commit.
   * \note This setting can be combined with \ref set_balance, \ref set_partition and \ref set_ghost.
   */
  void
  set_adapt (adapt_callback_type adapt_callback)
  {
    SC_CHECK_ABORT (!t8_forest_has_incomplete_trees (m_forest),
                    "The mesh handle can't adapt forests with incomplete trees.\n");
    if (m_uncommitted_forest == nullptr) {
      t8_forest_init (&m_uncommitted_forest);
    }
    SC_CHECK_ABORT (detail::adapt_registry::get (m_forest) == nullptr,
                    "ERROR: set_adapt was already called for this mesh. Call commit before setting a new adapt "
                    "callback.\n");
    // Create and register adaptation context holding the mesh handle and the user-defined callback.
    detail::adapt_registry::register_context (
      m_forest, std::make_unique<detail::mesh_adapt_context<SelfType>> (*this, std::move (adapt_callback)));

    // Set up the forest for adaptation using the wrapper callback.
    // Recursive adaptation is currently not supported.
    t8_forest_set_adapt (m_uncommitted_forest, m_forest, detail::forest_adapt_callback_bridge, false);
  }

  /** If this function is called, the mesh will be partitioned on committing.
   * The partitioning is done according to the SFC and each rank is assigned
   * the same (+-1) number of elements (+- one family in case of \a set_for_coarsening being true).
   * If element data is set, it is repartitioned accordingly.
   * \note The partition is carried out only when \ref commit is called.
   * \note This setting can be combined with \ref set_adapt, \ref set_balance and \ref set_ghost.
   * \param [in] set_for_coarsening If true, the partitions are chosen such that coarsening
   *        an element once is a process local operation. Default is false.
   */
  void
  set_partition (bool set_for_coarsening = false)
  {
    if (m_uncommitted_forest == nullptr) {
      t8_forest_init (&m_uncommitted_forest);
    }
    t8_forest_set_partition (m_uncommitted_forest, m_forest, set_for_coarsening);
  }

  /** If this function is called, the mesh will be balanced when calling \ref commit.
   * The mesh is said to be balanced if the element level between face neighbors differs by at most 1.
   * If element data is set, it is interpolated if the mesh has the \ref interpolate_element_data_mesh_competence
   * and discarded otherwise (see \ref commit).
   * \note This setting can be combined with \ref set_adapt, \ref set_partition and \ref set_ghost.
   */
  void
  set_balance ()
  {
    if (m_uncommitted_forest == nullptr) {
      t8_forest_init (&m_uncommitted_forest);
    }
    // We repartition while balancing only if \ref set_partition is called as well and no element data is
    // interpolated (that needs to remain on one process). In most cases, we work with data, such that we set
    // no_repartition = true as default. We may change the flag in the commit routine.
    const bool no_repartition = true;
    t8_forest_set_balance (m_uncommitted_forest, m_forest, no_repartition);
  }

  /** Enable or disable the creation of a layer of ghost elements.
   * If element data is set, the data of the ghost elements is exchanged on \ref commit.
   * \param [in]      do_ghost  If true a ghost layer will be created.
   * \param [in]      ghost_type Controls which neighbors count as ghost elements,
   *                             currently only T8_GHOST_FACES is supported. This value
   *                             is ignored if \a do_ghost = false.
   */
  void
  set_ghost (bool do_ghost = true, t8_ghost_type_t ghost_type = T8_GHOST_FACES)
  {
    if (m_uncommitted_forest == nullptr) {
      t8_forest_init (&m_uncommitted_forest);
    }
    t8_forest_set_ghost (m_uncommitted_forest, do_ghost, ghost_type);
  }

  /** After allocating and adding properties to the mesh, commit the changes.
   * This call updates the internal state of the mesh.
   * The forest used to define the mesh handle is replaced in this function.
   * The previous forest is unreferenced. Call \ref t8_forest_ref before if you want to keep it alive.
   *
   * Specialize the update with calls like \ref set_adapt, \ref set_balance, \ref set_partition and \ref set_ghost
   * first. The order of these calls does not matter.
   *
   * If element data is set (see \ref element_data_mesh_competence), it is updated as follows:
   * - If the mesh is adapted or balanced and has the \ref interpolate_element_data_mesh_competence, the data is
   *   interpolated with the callback set by \ref interpolate_element_data_mesh_competence::set_interpolate_callback.
   * - If the mesh is adapted or balanced without this competence, the data does not match the elements anymore and is
   *   discarded. Use \ref element_data_mesh_competence_impl::set_element_data to provide new data.
   * - If the mesh is partitioned, the data is repartitioned accordingly.
   * - If a ghost layer exists, the data of the ghost elements is exchanged. This is also done if only
   *   \ref set_ghost was called.
   */
  void
  commit ()
  {
    /* The operations are always executed in the following order, where operations not requested are skipped.
   * If element data is interpolated, i.e. element data is set, the mesh has the
   * interpolate_element_data_mesh_competence and set_adapt or set_balance was called:
   *  1. Adapt
   *  2. Balance (without repartitioning)
   *  3. Interpolation of the element data
   *  4. Partition
   *  5. Repartitioning of the element data
   *  6. Ghost
   *  7. Exchange of the ghost data
   *
   * Otherwise if no data is interpolated:
   *  1. Adapt
   *  2. Partition
   *  3. Balance (repartitioning in each balance step if \ref set_partition was called)
   *  4. Repartitioning of the element data
   *  5. Ghost
   *  6. Exchange of the ghost data
   */
    if (m_uncommitted_forest == nullptr) {
      t8_forest_init (&m_uncommitted_forest);
    }
    // It can happen that the user only calls set_ghost before commit.
    // This does not set the set_from member of the forest and we copy the current forest in this case.
    if (t8_forest_get_set_from (m_uncommitted_forest) == nullptr) {
      t8_forest_set_copy (m_uncommitted_forest, m_forest);
    }

    // Query which operations are requested for this commit.
    // True if the mesh is set to be adapted.
    const bool adapt_set = (detail::adapt_registry::get (m_forest) != nullptr);
    // True if the mesh is set to be balanced.
    const bool balance_set = t8_forest_balance_is_set (m_uncommitted_forest, nullptr);
    // True if the elements change during this commit, such that element data does not match them anymore.
    const bool elements_change = adapt_set || balance_set;
    // True if the mesh is set to be partitioned (without the partitioning inside balance).
    const bool partition_set = t8_forest_partition_is_set (m_uncommitted_forest, nullptr);
    // True if element data is set that has to be interpolated, repartitioned or exchanged with the ghosts.
    // If no data is set (e.g. if we partition the mesh before setting data), nothing has to be done for the data.
    bool data_set = false;
    if constexpr (has_element_data_handler_competence ()) {
      // We need to make sure that the variable is the same on all processes.
      int local_data_set = !this->get_element_data ().empty ();
      int global_data_set;
      sc_MPI_Allreduce (&local_data_set, &global_data_set, 1, sc_MPI_INT, sc_MPI_LOR, t8_forest_get_mpicomm (m_forest));
      data_set = global_data_set;
    }
    // True if the data is interpolated in this commit: Only if data is set and the elements change.
    bool interpolate = false;
    if constexpr (has_interpolate_data_competence ()) {
      interpolate = data_set && elements_change;
    }

    /* If we interpolate the data, the partition has to be carried out after the interpolation so that the same regions
     * remain process local. Since the interpolation is not part of the forest commit routine, we have to take the
     * partition and ghost flags out of the current forest, commit (adapt, balance), then interpolate, then reapply the
     * flags and commit again (partition, ghost).
     * If we do not interpolate, everything is done in one forest commit (adapt, partition, balance, ghost). */

    /* True if the partitioning has to be carried out after the interpolation, since set_partition was called for this
     * commit and the data is interpolated. False otherwise, in which case a requested partitioning is part of
     * the forest commit. */
    bool partition_postponed = false;
    // The set_for_coarsening argument of set_partition. Only meaningful if partition_postponed is true.
    int partition_for_coarsening = false;
    // True if the ghost layer has to be created for the forest of the postponed partitioning, false otherwise.
    bool ghost_postponed = false;
    if (interpolate) {
      /* Balance was set without repartitioning in set_balance, so the elements stay on their process while
       * balancing. A requested partitioning is carried out after the interpolation instead. */
      if (t8_forest_partition_is_set (m_uncommitted_forest, &partition_for_coarsening)) {
        t8_forest_unset_partition (m_uncommitted_forest);
        partition_postponed = true;
        // The ghost layer has to be created for the partitioned forest, so ghost is postponed as well.
        if (t8_forest_ghost_is_set (m_uncommitted_forest)) {
          t8_forest_set_ghost_ext (m_uncommitted_forest, 0, nullptr);
          ghost_postponed = true;
        }
      }
    }
    else if (balance_set && partition_set) {
      // No data has to be interpolated. The forest commit carries out adapt, partition and balance in this order.
      // To keep the load balanced, the balancing repartitions the mesh in each balance step.
      t8_forest_set_balance (m_uncommitted_forest, nullptr, false);
    }

    // Keep the current forest alive during the commit, since the element data still belongs to it.
    t8_forest_ref (m_forest);
    t8_forest_commit (m_uncommitted_forest);
    // Check if we adapted and unregister the adapt context if so.
    if (adapt_set) {
      detail::adapt_registry::unregister_context (m_forest);
    }

    if constexpr (has_element_data_handler_competence ()) {
      if (interpolate) {
        if constexpr (has_interpolate_data_competence ()) {
          SC_CHECK_ABORT (this->m_interpolate_callback,
                          "ERROR: No interpolation callback set. Please provide a callback or do not use the "
                          "competence interpolate_element_data_mesh_competence.\n");
          // Create new intermediate mesh to interpolate the data from the current mesh to the new mesh.
          SelfType new_mesh (m_uncommitted_forest);
          t8_forest_ref (m_uncommitted_forest);
          // Register the interpolate context with the callback for the new mesh. With this, the standard
          // iterate replace can be called, passing the mesh's callback.
          // Pass a copy of the callback instead of moving it out of the mesh to be reusable.
          using callback_type = typename detail::mesh_interpolate_context<SelfType>::callback_type;
          detail::interpolate_registry::register_context (
            m_forest, std::make_unique<detail::mesh_interpolate_context<SelfType>> (
                        *this, new_mesh, callback_type (this->m_interpolate_callback)));
          t8_global_productionf ("MESH HANDLE start data interpolation.\n");
          t8_forest_iterate_replace (m_uncommitted_forest, m_forest, detail::forest_replace_callback_bridge);
          t8_global_productionf ("MESH HANDLE finished data interpolation.\n");
          detail::interpolate_registry::unregister_context (m_forest);
          // Override the element data of the current mesh with the interpolated data from the "new mesh".
          this->m_element_data = new_mesh.take_element_data ();
        }
      }
      else if (data_set && elements_change) {
        // The data does not match the new elements anymore and cannot be interpolated without the competence.
        t8_global_infof ("The element data was not interpolated during adaptation or balancing and is discarded. Use "
                         "set_element_data() to provide new data or use the mesh competence "
                         "interpolate_element_data_mesh_competence.\n");
        this->m_element_data.clear ();
        // There is no data left to repartition or to exchange with the ghosts.
        data_set = false;
      }
      else if (data_set && partition_set) {
        // If the elements did not change, partition is done on commit. In this case, repartition also the element data.
        this->repartition_element_data (m_forest, m_uncommitted_forest);
      }
    }
    t8_forest_unref (&m_forest);
    // Update underlying forest of the mesh.
    m_forest = m_uncommitted_forest;
    m_uncommitted_forest = nullptr;

    // Lastly, we perform the postponed partition and ghost steps (only if the data was interpolated).
    if (partition_postponed) {
      // The forest before partitioning. We keep it alive, since the element data still follows it and is
      // repartitioned below.
      t8_forest_t unpartitioned_forest = m_forest;
      t8_forest_ref (unpartitioned_forest);
      t8_forest_init (&m_forest);
      t8_forest_set_partition (m_forest, unpartitioned_forest, partition_for_coarsening);
      if (ghost_postponed) {
        // The requested ghost definition, which is still owned by the unpartitioned forest.
        t8_forest_ghost_definition* const ghost_definition = t8_forest_get_ghost_definition (unpartitioned_forest);
        // The forest takes ownership of the ghost definition, hence the additional reference.
        ghost_definition->ref ();
        t8_forest_set_ghost_ext (m_forest, 1, ghost_definition);
      }
      t8_forest_commit (m_forest);
      if constexpr (has_element_data_handler_competence ()) {
        if (data_set) {
          this->repartition_element_data (unpartitioned_forest, m_forest);
        }
      }
      t8_forest_unref (&unpartitioned_forest);
    }
    update_elements ();

    // Exchange the data of the ghost elements, now that the ghost layer of the final forest exists.
    if constexpr (has_element_data_handler_competence ()) {
      if (data_set) {
        this->exchange_ghost_data ();
      }
    }
    T8_ASSERT (m_uncommitted_forest == nullptr);
  }

  // --- Methods to check for mesh competences. ---
  /** Function that checks if a competence for element-data handling is given.
   * \return true if mesh has a data handler, false otherwise.
   */
  static constexpr bool
  has_element_data_handler_competence ()
  {
    // Check via has_competence is not possible here because the class is templated.
    return requires (SelfType& mesh) { mesh.get_element_data (); };
  }

  /** Function that checks if a competence for the interpolation of element data is given.
   * \return true if mesh has the competence, false otherwise.
   */
  static constexpr bool
  has_interpolate_data_competence ()
  {
    return has_competence<interpolate_element_data_mesh_competence> ();
  }

  /** Function that checks if a competence to determine the ranks of the elements is given.
   * \return true if mesh has the competence, false otherwise.
   */
  static constexpr bool
  has_remote_ranks_mesh_competence ()
  {
    return has_competence<remote_ranks_mesh_competence> ();
  }

  /** Function that checks if a competence to determine a unique vector of the faces is given.
   * \return true if mesh has the competence, false otherwise.
   */
  static constexpr bool
  has_face_vector_mesh_competence ()
  {
    return has_competence<face_vector_mesh_competence> ();
  }

 private:
  /**
   * Update the storage of the mesh elements according to the current forest.
   */
  void
  update_elements ()
  {
    m_elements.clear ();
    m_elements.reserve (get_num_local_elements ());
    // Iterate through forest elements and fill the element vector with newly created mesh elements.
    for (t8_locidx_t itree = 0; itree < t8_forest_get_num_local_trees (m_forest); ++itree) {
      const t8_locidx_t num_elems = t8_forest_get_tree_num_leaf_elements (m_forest, itree);
      for (t8_locidx_t ielem = 0; ielem < num_elems; ++ielem) {
        m_elements.push_back (element_class (this, itree, ielem));
      }
    }
    update_ghost_elements ();
  }

  /**
   * Update the storage of the ghost elements according to the current forest.
   */
  void
  update_ghost_elements ()
  {
    if (get_num_ghosts () == 0) {
      m_ghosts.clear ();
      return;
    }
    m_ghosts.clear ();
    m_ghosts.reserve (get_num_ghosts ());
    t8_locidx_t num_loc_trees = t8_forest_get_num_local_trees (m_forest);

    for (t8_locidx_t itree = 0; itree < t8_forest_get_num_ghost_trees (m_forest); ++itree) {
      const t8_locidx_t num_elems = t8_forest_ghost_tree_num_leaf_elements (m_forest, itree);
      for (t8_locidx_t ielem = 0; ielem < num_elems; ++ielem) {
        m_ghosts.push_back (element_class (this, num_loc_trees + itree, ielem, true));
      }
    }
  }

  /** Check whether the mesh was instantiated with a given competence.
   * \tparam TCompetence The competence template, e.g. \ref interpolate_element_data_mesh_competence.
   * \return true if TCompetence<SelfType> is a base class of the mesh, false otherwise.
   */
  template <template <typename> class TCompetence>
  static constexpr bool
  has_competence ()
  {
    return std::is_base_of_v<TCompetence<SelfType>, SelfType>;
  }

  t8_forest_t m_forest;                  /**< The forest the mesh should be defined for. */
  std::vector<element_class> m_elements; /**< Vector storing the (local) mesh elements. */
  std::vector<element_class> m_ghosts;   /**< Vector storing the (local) ghost elements. */
  t8_forest_t m_uncommitted_forest
    = nullptr; /**< Forest in which the set flags are set for a new forest before committing. nullptr if nothing was
                    set since the last \ref commit. */
};

}  // namespace t8_mesh_handle
