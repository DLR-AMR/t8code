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

/** \file element.hxx
 * Definition of an element of the \ref t8_mesh_handle::mesh handle (can be ghost or mesh elements).
 */

#pragma once

#include <t8.h>
#include "competences/element_data_competences.hxx"
#include "competences/cache_element_competences.hxx"
#include <t8_eclass/t8_eclass.h>
#include <t8_element/t8_element.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_geometrical.h>
#include <t8_forest/t8_forest_boundary_conditions/t8_forest_boundary_conditions.hxx>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_vector/t8_vec.hxx>
#include <vector>
#include <span>
#include <optional>
#include <type_traits>
#include <algorithm>
#include <string_view>

namespace t8_mesh_handle
{
/**
 * Definition of the mesh element class of the \ref mesh handle.
 * An element without specified template parameters provides default implementations for basic functionality
 * as accessing the refinement level or the centroid. With this implementation, the functionality is calculated each time
 * the function is called.
 * Use the competences defined in \ref cache_element_competences.hxx as template parameter to cache the functionality instead of
 * recalculation in every function call.
 * To add functionality to the element, you can also simply write your own competence and give it as a template parameter.
 * You can access the functions implemented in your competence via the element.
 * Please note that the competence should be valid for both, mesh elements and ghost elements.
 *
 * The inheritance pattern is inspired by \ref T8Type (which also uses the CRTP).
 * We decided to use this structure 1.) to be able to add new functionality easily and
 *    2.) for the cached options to keep the number of member variables of the default element to a minimum to save memory.
 * The choice between calculate and cache is a tradeoff between runtime and memory usage.
 *
 * \tparam TMeshClass The class of the mesh the element belongs to.
 * \tparam TCompetences The competences you want to add to the default functionality of the element.
 */

template <typename TMeshClass, template <typename> class... TCompetences>
class element: public TCompetences<element<TMeshClass, TCompetences...>>... {
 private:
  using SelfType = element<TMeshClass, TCompetences...>; /**< Type of the current class with all template
                                   parameters specified. */
  friend TMeshClass; /**< Define TMeshClass as friend to be able to access e.g. the constructor. */
  friend struct element_data_element_competence<
    SelfType>; /**< Define the competence as friend to be able to access e.g. the mesh from competence. */

  /** Private constructor for an element of a mesh. This could be a simple mesh element or a ghost element.
   *  This constructor should only be called by the TMeshClass (and invisible for the user).
   * \param [in] mesh             Pointer to the mesh the element should belong to.
   * \param [in] tree_id          The tree id of the element in the forest defining the mesh.
   * \param [in] element_id       The element id of the element in the forest defining the mesh.
   * \param [in] is_ghost_element Flag to indicate that this element is a ghost element. Default is false.
   */
  element (TMeshClass* const mesh, const t8_locidx_t tree_id, const t8_locidx_t element_id,
           const bool is_ghost_element = false)
    : m_mesh (mesh), m_tree_id (tree_id), m_element_id (element_id), m_is_ghost_element (is_ghost_element)
  {
    // Cache the t8_element_t from the forest as it is often used.
    if (m_is_ghost_element) {
      // The local ghost tree id is per definition the local tree id - number of local (non-ghost) trees.
      m_element = t8_forest_ghost_get_leaf_element (
        m_mesh->m_forest, m_tree_id - t8_forest_get_num_local_trees (m_mesh->m_forest), m_element_id);
    }
    else {
      m_element = t8_forest_get_leaf_element_in_tree (m_mesh->m_forest, m_tree_id, m_element_id);
    }

    // Resize cache vectors for face properties to ensure clean access in case they may be only partially filled later.
    if constexpr (has_face_neighbor_cache ()) {
      const int num_faces = get_num_faces ();
      this->m_num_neighbors.resize (num_faces);
      this->m_dual_faces.resize (num_faces);
      this->m_neighbors.resize (num_faces);
    }
    if constexpr (has_face_areas_cache ()) {
      const int num_faces = get_num_faces ();
      this->m_face_areas.resize (num_faces);
    }
    if constexpr (has_face_centroids_cache ()) {
      const int num_faces = get_num_faces ();
      this->m_face_centroids.resize (num_faces);
    }
    if constexpr (has_face_normals_cache ()) {
      const int num_faces = get_num_faces ();
      this->m_face_normals.resize (num_faces);
    }
  }

 public:
  // --- Public functions to check if caches exist. ---
  /** Function that checks if a cache for the element's volume exists.
   * \return true if a cache exists, false otherwise.
   */
  static constexpr bool
  has_volume_cache ()
  {
    return has_competence<cache_volume> ();
  }

  /** Function that checks if a cache for the element's diameter exists.
   * \return true if a cache exists, false otherwise.
   */
  static constexpr bool
  has_diameter_cache ()
  {
    return has_competence<cache_diameter> ();
  }

  /** Function that checks if a cache for the vertex coordinates exists.
   * \return true if a cache for the vertex coordinates exists, false otherwise.
   */
  static constexpr bool
  has_vertex_cache ()
  {
    return has_competence<cache_vertex_coordinates> ();
  }

  /** Function that checks if a cache for the centroid exists.
   * \return true if a cache for the centroid exists, false otherwise.
   */
  static constexpr bool
  has_centroid_cache ()
  {
    return has_competence<cache_centroid> ();
  }

  /** Function that checks if a cache for the face neighbors exists.
   * \return true if a cache exists, false otherwise.
   */
  static constexpr bool
  has_face_neighbor_cache ()
  {
    return has_competence<cache_neighbors> ();
  }
  /** Function that checks if a cache for the element's face areas exists.
   * \return true if a cache exists, false otherwise.
   */
  static constexpr bool
  has_face_areas_cache ()
  {
    return has_competence<cache_face_areas> ();
  }

  /** Function that checks if a cache for the element's face centroids exists.
   * \return true if a cache exists, false otherwise.
   */
  static constexpr bool
  has_face_centroids_cache ()
  {
    return has_competence<cache_face_centroids> ();
  }

  /** Function that checks if a cache for the element's face normals exists.
   * \return true if a cache exists, false otherwise.
   */
  static constexpr bool
  has_face_normals_cache ()
  {
    return has_competence<cache_face_normals> ();
  }

  /** Function that checks if a competence for element-data handling is given to the element.
   * \return true if element has a data handler, false otherwise.
   */
  static constexpr bool
  has_element_data_handler_competence ()
  {
    return has_competence<element_data_element_competence> ();
  }

  // --- Functionality of the element. In each function, it is checked if a cached version exists (and is used then). ---
  /** Getter for the refinement level of the element.
   *  For this easily accessible variable, it makes no sense to provide a cached version.
   * \return Refinement level of the element.
   */
  t8_element_level
  get_level () const
  {
    return t8_forest_get_scheme (m_mesh->m_forest)->element_get_level (get_tree_class (), m_element);
  }

  /** Getter for the number of faces of the element.
   *  For this easily accessible variable, it makes no sense to provide a cached version.
   * \return Number of faces of the element.
   */
  int
  get_num_faces () const
  {
    return t8_forest_get_scheme (m_mesh->m_forest)->element_get_num_faces (get_tree_class (), m_element);
  }

  /** Getter for the number of vertices of the element.
   *  For this easily accessible variable, it makes no sense to provide a cached version.
   * \return Number of vertices of the element.
   */
  int
  get_num_vertices () const
  {
    return t8_forest_get_scheme (m_mesh->m_forest)->element_get_num_corners (get_tree_class (), m_element);
  }

  /** Getter for the element's shape.
   *  For this easily accessible variable, it makes no sense to provide a cached version.
   * \return The shape of the element.
   */
  t8_element_shape_t
  get_shape () const
  {
    return t8_forest_get_scheme (m_mesh->m_forest)->element_get_shape (get_tree_class (), m_element);
  }

  /** The number of children of the element when it is refined during adaption.
   */
  int
  get_num_children_per_refinement () const
  {
    return t8_forest_get_scheme (m_mesh->m_forest)->element_get_num_children (get_tree_class (), m_element);
  }

  /** Getter for the element's volume.
   *  This is only an approximation.
   *  This function uses or sets the cached version defined in TCompetence if available and calculates if not.
   * \return The volume of the element.
   */
  double
  get_volume () const
  {
    if constexpr (has_volume_cache ()) {
      if (!this->volume_cache_filled ()) {
        // Fill cache.
        this->m_volume = t8_forest_element_volume (m_mesh->m_forest, m_tree_id, m_element);
      }
      return this->m_volume.value ();
    }
    return t8_forest_element_volume (m_mesh->m_forest, m_tree_id, m_element);
  }

  /** Getter for the element's diameter.
   *  This is only an approximation.
   *  This function uses or sets the cached version defined in TCompetence if available and calculates if not.
   * \return The diameter of the element.
   */
  double
  get_diameter () const
  {
    if constexpr (has_diameter_cache ()) {
      if (!this->diameter_cache_filled ()) {
        // Fill cache.
        this->m_diameter = t8_forest_element_diam (m_mesh->m_forest, m_tree_id, m_element);
      }
      return this->m_diameter.value ();
    }
    return t8_forest_element_diam (m_mesh->m_forest, m_tree_id, m_element);
  }

  /** Getter for the vertex coordinates of the element.
   *  This function uses or sets the cached version defined in TCompetence if available and calculates if not.
   * \return Vector with one coordinate array for each vertex of the element.
   */
  std::vector<t8_3D_vec>
  get_vertex_coordinates () const
  {
    if constexpr (has_vertex_cache ()) {
      if (this->vertex_cache_filled ()) {
        return this->m_vertex_coordinates;
      }
    }
    // Calculate the vertex coordinates.
    const int num_corners = get_num_vertices ();
    std::vector<t8_3D_vec> vertex_coordinates (num_corners);
    for (int icorner = 0; icorner < num_corners; ++icorner) {
      t8_forest_element_coordinate (m_mesh->m_forest, m_tree_id, m_element, icorner,
                                    vertex_coordinates[icorner].data ());
    }
    // Fill the cache in the cached version.
    if constexpr (has_vertex_cache ()) {
      this->m_vertex_coordinates = std::move (vertex_coordinates);
      return this->m_vertex_coordinates;
    }
    else {
      return vertex_coordinates;
    }
  }

  /** Getter for the coordinates of one specific vertex of the element.
   *  This function uses or sets the cached version defined in TCompetence if available and calculates if not.
   *  The cache is filled for all vertices simultaneously.
   * \param [in] vertex Index of the vertex.
   * \return Coordinates of the vertex.
   */
  t8_3D_vec
  get_vertex_coordinates (const int vertex) const
  {
    T8_ASSERT (vertex < get_num_vertices ());
    // Check if we have a cached version and if the cache has already been filled.
    if constexpr (has_vertex_cache ()) {
      if (!this->vertex_cache_filled ()) {
        get_vertex_coordinates ();
      }
      return this->m_vertex_coordinates[vertex];
    }
    else {
      t8_3D_vec coordinates;
      t8_forest_element_coordinate (m_mesh->m_forest, m_tree_id, m_element, vertex, coordinates.data ());
      return coordinates;
    }
  }

  /** Getter for the center of mass of the element.
   * This function uses the cached version defined in TCompetence if available and calculates if not.
   * \return Coordinates of the center.
   */
  t8_3D_vec
  get_centroid () const
  {
    t8_3D_vec coordinates;
    if constexpr (has_centroid_cache ()) {
      if (this->centroid_cache_filled ()) {
        coordinates = this->m_centroid.value ();
        return coordinates;
      }
    }
    t8_forest_element_centroid (m_mesh->m_forest, m_tree_id, m_element, coordinates.data ());
    // Fill the cache in the cached version.
    if constexpr (has_centroid_cache ()) {
      this->m_centroid = coordinates;
    }
    return coordinates;
  }

  /** Getter for the face neighbors of the mesh element at a given face.
   * This function uses the cached version defined in TCompetences if available and calculates if not.
   * \param [in]  face          The index of the face across which the face neighbors are searched.
   * \param [out] dual_faces    On output the face id's of the neighboring elements' faces.
   * \return Vector of length num_neighbors with pointers to the elements neighboring at the given face.
   */
  std::vector<const SelfType*>
  get_face_neighbors (const int face,
                      const std::optional<std::reference_wrapper<std::vector<int>>> dual_faces = std::nullopt) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    if constexpr (has_face_neighbor_cache ()) {
      if (this->neighbor_cache_filled (face)) {
        if (dual_faces) {
          dual_faces->get () = this->m_dual_faces[face];
        }
        return this->m_neighbors[face];
      }
    }
    const t8_element_t** neighbors; /**< Neighboring elements. */
    int* dual_faces_internal;       /**< Face indices of the neighbor elements. */
    int num_neighbors;              /**< Number of neighboring elements. */
    t8_locidx_t* neighids;          /**< Neighboring elements ids. */
    t8_eclass_t neigh_class;        /**< Neighboring elements tree class. */

    t8_forest_leaf_face_neighbors (m_mesh->m_forest, m_tree_id, m_element, &neighbors, face, &dual_faces_internal,
                                   &num_neighbors, &neighids, &neigh_class);
    if (dual_faces) {
      dual_faces->get ().assign (dual_faces_internal, dual_faces_internal + num_neighbors);
    }
    std::vector<const SelfType*> neighbors_handle;
    for (int ineighs = 0; ineighs < num_neighbors; ineighs++) {
      neighbors_handle.push_back (&((*m_mesh)[neighids[ineighs]]));
    }
    if constexpr (has_face_neighbor_cache ()) {
      // Also store num_neighbors in cache to indicate that the cache is filled if a face does not have any neighbor.
      this->m_num_neighbors[face] = num_neighbors;
      this->m_dual_faces[face].assign (dual_faces_internal, dual_faces_internal + num_neighbors);
      this->m_neighbors[face] = std::move (neighbors_handle);
    }
    if (num_neighbors > 0) {
      // Free allocated memory.
      T8_FREE (neighbors);
      T8_FREE (dual_faces_internal);
      T8_FREE (neighids);
    }
    if constexpr (has_face_neighbor_cache ()) {
      return this->m_neighbors[face];
    }
    else {
      return neighbors_handle;
    }
  }

  /** Function to fill the face neighbor cache for all faces of the mesh element.
   */
  void
  fill_face_neighbor_cache () const
    requires (has_face_neighbor_cache ())
  {
    for (int iface = 0; iface < get_num_faces (); iface++) {
      get_face_neighbors (iface);
    }
  }

  /** Check if the element has a hanging node i.e. if any of its faces has more than one neighbor.
   *  This is the case if the element has more than one face neighbor at any face.
   *  This function uses the cached face neighbor defined in TCompetences if available.
   *  \return True if the element has a hanging node, false otherwise.
   */
  bool
  has_hanging_node () const
  {
    for (int iface = 0; iface < get_num_faces (); ++iface) {
      if (get_face_neighbors (iface).size () > 1) {
        return true;
      }
    }
    return false;
  }

  /** Convert points from the reference space of this element to the reference space of
   * its tree / its initial coarse mesh element.
   * \param [in] ref_coords Points in the element's reference space [0,1]^dim.
   *             Only the first dim entries of each point are used.
   * \return The corresponding points in the tree's / the initial coarse mesh element's reference space.
   *         Entries beyond the element's dimension are set to 0.
   */
  std::vector<t8_3D_vec>
  get_reference_coordinates (std::span<const t8_3D_vec> ref_coords) const
  {
    const t8_scheme* const scheme = t8_forest_get_scheme (m_mesh->m_forest);
    const std::size_t dim = std::max<std::size_t> (m_mesh->get_dimension (), 1);
    const std::size_t num_coords = ref_coords.size ();

    std::vector<t8_3D_vec> coordinates (num_coords, t8_3D_vec { 0.0, 0.0, 0.0 });
    if (num_coords == 0) {
      return coordinates;
    }
    // Limit the entries to dim and pack them for the scheme.
    std::vector<double> packed_in (num_coords * dim);
    // The out coordinates of the forest function is always 3d.
    std::vector<double> packed_out (num_coords * 3);
    for (std::size_t icoord = 0; icoord < num_coords; ++icoord) {
      for (std::size_t idim = 0; idim < dim; ++idim) {
        packed_in[icoord * dim + idim] = ref_coords[icoord][idim];
      }
    }

    t8_element_get_reference_coords (scheme, get_tree_class (), m_element, packed_in.data (), num_coords,
                                     packed_out.data ());

    // Fill result vector.
    for (std::size_t icoord = 0; icoord < num_coords; ++icoord) {
      for (std::size_t idim = 0; idim < dim; ++idim) {
        coordinates[icoord][idim] = packed_out[icoord * 3 + idim];
      }
    }
    return coordinates;
  }

  /** Overload of the function above for only one reference coordinate.
   * \param [in] ref_coord The single point in the element's reference space [0,1]^dim.
   *             Only the first dim entries are used.
   * \return The corresponding point in the tree's / the initial coarse mesh element's reference space.
   *         Entries beyond the element's dimension are set to 0.
   */
  t8_3D_vec
  get_reference_coordinates (const t8_3D_vec& ref_coord) const
  {
    return get_reference_coordinates (std::span (&ref_coord, 1)).front ();
  }

  /** Compute the orientation of a face of an element with respect to its neighbor.
   *  \param [in] face The index of the face for which the orientation should be computed.
   *  \return The orientation of the face with respect to its neighbor. Returns 0 if the face has no neighbor.
   */
  int
  get_face_orientation (const int face) const
  {
    return t8_forest_leaf_face_orientation (m_mesh->m_forest, m_tree_id, t8_forest_get_scheme (m_mesh->m_forest),
                                            m_element, face);
  }

  // --- Getter for face properties. ---
  /** The area of a face of the element.
   *  This is only an approximation.
   *  This function uses the cached version defined in TCompetence if available and calculates if not.
   * \param [in] face Index of a face of the element.
   * \return The area of the face with id \a face.
   */
  double
  get_face_area (const int face) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    if constexpr (has_face_areas_cache ()) {
      if (!this->face_area_cache_filled (face)) {
        this->m_face_areas[face] = t8_forest_element_face_area (m_mesh->m_forest, m_tree_id, m_element, face);
      }
      return this->m_face_areas[face].value ();
    }
    return t8_forest_element_face_area (m_mesh->m_forest, m_tree_id, m_element, face);
  }

  /** The centroid of a face of the element.
   *  This function uses the cached version defined in TCompetence if available and calculates if not.
   * \param [in] face Index of a face of the element.
   * \return The centroid of the face with id \a face.
   */
  t8_3D_vec
  get_face_centroid (const int face) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    t8_3D_vec coordinates;
    if constexpr (has_face_centroids_cache ()) {
      if (this->face_centroid_cache_filled (face)) {
        coordinates = this->m_face_centroids[face].value ();
        return coordinates;
      }
    }
    t8_forest_element_face_centroid (m_mesh->m_forest, m_tree_id, m_element, face, coordinates.data ());
    if constexpr (has_face_centroids_cache ()) {
      this->m_face_centroids[face] = coordinates;
    }
    return coordinates;
  }

  /** The normal vector of a face of the element.
   *  This function uses the cached version defined in TCompetence if available and calculates if not.
   * \param [in] face Index of a face of the element.
   * \return The normal vector of the face with id \a face, always pointing outwards.
   */
  t8_3D_vec
  get_face_normal (const int face) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    t8_3D_vec normal;
    if constexpr (has_face_normals_cache ()) {
      if (this->face_normal_cache_filled (face)) {
        normal = this->m_face_normals[face].value ();
        return normal;
      }
    }
    t8_forest_element_face_normal (m_mesh->m_forest, m_tree_id, m_element, face, normal.data ());
    if constexpr (has_face_normals_cache ()) {
      this->m_face_normals[face] = normal;
    }
    return normal;
  }

  /** Getter for the element's face shape.
   *  For this easily accessible variable, it makes no sense to provide a cached version.
   * \param [in] face Index of a face of the element.
   * \return The shape of the face with id \a face.
   */
  t8_element_shape_t
  get_face_shape (const int face) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    return t8_forest_get_scheme (m_mesh->m_forest)->element_get_face_shape (get_tree_class (), m_element, face);
  }

  /** The number of vertices adjacent to \a face.
   * \param [in] face Index of a face of the element.
   * \return Number of vertices.
   */
  int
  get_num_vertices_of_face (const int face) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    return t8_eclass_num_vertices[get_face_shape (face)];
  }

  /** Maps vertex index of \a face to the vertex index of the element.
   * \param [in] face Index of a face of the element.
   * \param [in] vertex Vertex index of the face (should lie in [0, \ref get_num_vertices_of_face).
   * \return Vertex index of the element (lies in [0, \ref get_num_vertices).
   */
  int
  face_vertex_to_element_vertex (const int face, const int vertex) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));
    T8_ASSERT (get_num_vertices_of_face (face) > vertex);
    return t8_forest_get_scheme (m_mesh->m_forest)
      ->element_get_face_corner (get_tree_class (), m_element, face, vertex);
  }

  /** Getter for the boundary conditions of all faces of the element.
   *  Boundary conditions are stored per face of the coarse mesh trees. Thus, only element faces that lie on
   *  a tree face with an assigned boundary condition have one. All other faces, in particular all faces in
   *  the interior of a tree have none.
   *  If the mesh has no boundary conditions, std::nullopt is always returned.
   * \return The boundary conditions of the element's faces. Faces without boundary condition have std::nullopt.
   */
  t8_boundary_conditions<std::optional<std::string_view>>
  get_boundary_conditions () const
  {
    // No boundary condition handler: no face has a boundary condition.
    if (!m_mesh->has_boundary_conditions ()) {
      const int num_faces = get_num_faces ();
      T8_ASSERT (num_faces >= 0 && num_faces <= T8_ECLASS_MAX_FACES);
      // This silences a GCC -Wstringop-overflow false positive in Release (-DNDEBUG) builds where T8_ASSERT is stripped.
      const auto count = std::min<std::size_t> (static_cast<std::size_t> (num_faces), T8_ECLASS_MAX_FACES);
      return t8_boundary_conditions<std::optional<std::string_view>> (count, std::nullopt);
    }
    // The forest returns std::nullopt itself for faces without a boundary condition (e.g. internal faces).
    return t8_forest_get_boundary_conditions (m_mesh->m_forest, m_tree_id, m_element);
  }

  /** Getter for the boundary condition of one face of the element.
   *  See \ref get_boundary_conditions for which faces can have a boundary condition.
   *  If the mesh has no boundary conditions, std::nullopt is always returned.
   * \param [in] face Index of a face of the element.
   * \return The boundary condition of the face with id \a face, or std::nullopt if the face has none.
   */
  std::optional<std::string_view>
  get_boundary_condition (const int face) const
  {
    T8_ASSERT ((face >= 0) && (face < get_num_faces ()));

    // No boundary condition handler: no face has a boundary condition.
    if (!m_mesh->has_boundary_conditions ()) {
      return std::nullopt;
    }
    // The forest returns std::nullopt itself for faces without a boundary condition (e.g. internal faces).
    return t8_forest_get_boundary_condition (m_mesh->m_forest, m_tree_id, m_element, face);
  }

  // --- Print for the element for debugging purpose. ---
#if T8_ENABLE_DEBUG
  /** Print the element.
   *  For example, print the coordinates and level of a triangle.
   *  This function is only available in the debugging configuration.
   */
  void
  print_element_debug () const
  {
    t8_forest_get_scheme (m_mesh->m_forest)->element_debug_print (get_tree_class (), m_element);
  }
#endif

  // --- Function to access mesh specific id. ---
  /** Getter for the local index of the element in the mesh to which the element belongs.
   * \return The local element id of the element in the mesh.
   */
  t8_locidx_t
  get_element_handle_id () const
  {
    if (m_is_ghost_element) {
      return m_mesh->get_num_local_elements ()
             + t8_forest_ghost_get_tree_element_offset (m_mesh->m_forest,
                                                        m_tree_id - t8_forest_get_num_local_trees (m_mesh->m_forest))
             + m_element_id;
    }
    return t8_forest_get_tree_element_offset (m_mesh->m_forest, m_tree_id) + m_element_id;
  }

  /** Getter for the global index of the element in the mesh to which the element belongs.
   * \return The global element id of the element in the mesh.
   */
  t8_locidx_t
  get_global_element_handle_id () const
  {
    SC_CHECK_ABORT (!m_is_ghost_element, "ERROR: Ghost elements do not have a global handle id.\n");
    return t8_forest_get_first_local_leaf_element_id (m_mesh->m_forest)
           + t8_forest_get_tree_element_offset (m_mesh->m_forest, m_tree_id) + m_element_id;
  }

  //--- Getter for the member variables. ---
  /** Getter for the tree id of the element in the forest related to the mesh.
   *  \warning This is related to t8code's tree structure and should not be confused with \ref mesh specific ids.
   *  This function is mainly relevant for writing custom competences that need to access t8code functionality.
   * \return The element's local tree id in the forest.
   */
  t8_locidx_t
  get_local_tree_id () const
  {
    return m_tree_id;
  }

  /** Getter for the underlying forest element pointer.
   *  This function is mainly relevant for writing custom competences that need to access t8code functionality.
   * \return Pointer to the underlying forest element.
   */
  const t8_element_t*
  get_forest_element () const
  {
    return m_element;
  }

  /** Getter for the local element id in the tree of the element in the forest related to the mesh.
   *  \warning This is related to t8code's tree structure and should not be confused with \ref mesh specific ids.
   *  For mesh specific id use \ref get_element_handle_id.
   *  This function is mainly relevant for writing custom competences that need to access t8code functionality.
   * \return The local element id in the tree of the element in the forest.
   */
  t8_locidx_t
  get_local_element_id () const
  {
    return m_element_id;
  }

  /** Getter for the mesh to which the element belongs.
   * \return Reference to the mesh.
   */
  const TMeshClass*
  get_mesh () const
  {
    return m_mesh;
  }

  /** Function to check if the element is a ghost element.
   * \return true if the element is a ghost element, false otherwise.
   */
  bool
  is_ghost_element () const
  {
    return m_is_ghost_element;
  }

  /** Check if this element is equal to another element.
   * \param [in] other The other element, this element is compared with.
   * \return           True if the elements are equal, false if they are not equal.
  */
  bool
  is_equal (const SelfType& other) const
  {
    return t8_forest_get_scheme (m_mesh->m_forest)
      ->element_is_equal (get_tree_class (), get_forest_element (), other.get_forest_element ());
  }

 private:
  // --- Private member variables. ---
  TMeshClass* m_mesh;             /**< Pointer to the mesh the element is defined for. */
  const t8_locidx_t m_tree_id;    /**< The tree id of the element in the forest defined in the mesh. */
  const t8_locidx_t m_element_id; /**< The element id of the element in the forest defined in the mesh. */
  const bool m_is_ghost_element;  /**< Flag to indicate if the element is a ghost element. */
  const t8_element_t* m_element;  /**< Cache the pointer to element in the forest as this is often needed. */

  // --- Private helper function. ---
  /** Getter for the eclass of the tree of the element.
   * \return The eclass of the element's tree.
   */
  t8_eclass_t
  get_tree_class () const
  {
    return t8_forest_get_tree_class (m_mesh->m_forest, m_tree_id);
  }

  /** Check whether the element was instantiated with a given competence.
   * \tparam TCompetence The competence template.
   * \return true if TCompetence<SelfType> is a base class of the element, false otherwise.
   */
  template <template <typename> class TCompetence>
  static constexpr bool
  has_competence ()
  {
    return std::is_base_of_v<TCompetence<SelfType>, SelfType>;
  }
};

}  // namespace t8_mesh_handle
