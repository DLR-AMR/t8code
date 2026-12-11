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

/** \file t8_gtest_cmesh_mesh_deformation.cxx
 * Tests the CAD-based mesh deformation for every available deformation method and several meshes.
 * The meshes are the curved cad component test meshes, which were generated from their brep files.
 * Since every deformation method interpolates the inner nodes differently, we only test properties
 * that every method has to fulfill:
 * 1. Deforming the mesh with its original geometry must not change the mesh.
 * 2. Deforming the mesh with a slightly translated copy of its geometry (created in this test) must move every boundary node exactly by the translation,
 *    keep all copies of a vertex in different trees consistent and must not invert any tree.
 */

#include <gtest/gtest.h>
#include <t8_gtest_macros.hxx>
#include <t8_gtest_custom_assertion.hxx>

#include <t8_cmesh/t8_cmesh.hxx>
#include <t8_cmesh/t8_cmesh_io/t8_cmesh_readmshfile.h>
#include <t8_cmesh/t8_cmesh_vertex_connectivity/t8_cmesh_vertex_connectivity.hxx>
#include <t8_cmesh/t8_cmesh_mesh_deformation/t8_cmesh_mesh_deformation.hxx>
#include <t8_cmesh/t8_cmesh_mesh_deformation/t8_rbf.hxx>
#include <t8_cad/t8_cad_handle.hxx>
#include <t8_vector/t8_vec.hxx>
#include <t8_test_data_dir.h>

#include <BRep_Builder.hxx>
#include <BRepTools.hxx>
#include <TopoDS_Shape.hxx>
#include <TopLoc_Location.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

inline constexpr int num_testfiles = 5;
inline constexpr std::array<std::string_view, num_testfiles> test_files
  = { "cad_component_quad", "cad_component_tri", "cad_component_hybrid2d", "cad_component_hex", "cad_component_tet" };
inline constexpr std::array<int, num_testfiles> test_file_dimension = { 2, 2, 2, 3, 3 };

/** A deformation method under test: a name and a function setting it in the deformation object. */
struct deformation_method_entry
{
  std::string name;
  std::function<void (t8_cmesh_mesh_deformation &)> set_method;
};

/** All deformation methods that are tested.
 * Add new deformation methods here. */
static const std::vector<deformation_method_entry> deformation_methods = {
  { "rbf_cpc2",
    [] (t8_cmesh_mesh_deformation &deformation) { deformation.set_deformation_method<t8_rbf> (T8_RBF_CPC2); } },
  { "rbf_tps",
    [] (t8_cmesh_mesh_deformation &deformation) { deformation.set_deformation_method<t8_rbf> (T8_RBF_TPS); } },
};

inline constexpr double test_tolerance = 1e-8;

/** The translation of the geometry relative to the smallest mean neighbor distance of the boundary nodes. */
inline constexpr double relative_translation = 0.1;

/** Read a brep file and translate it.
 * \param [in] fileprefix   The brep file without file ending.
 * \param [in] translation  The translation vector.
 * \return The translated cad geometry.
 */
static std::shared_ptr<t8_cad_handle>
t8_test_translated_cad (const std::string &fileprefix, const t8_3D_vec &translation)
{
  TopoDS_Shape shape;
  BRep_Builder builder;
  const std::string filename = fileprefix + ".brep";
  const bool read_success = BRepTools::Read (shape, filename.c_str (), builder);
  SC_CHECK_ABORTF (read_success, "Could not read brep file %s.\n", filename.c_str ());

  gp_Trsf transformation;
  transformation.SetTranslation (gp_Vec (translation[0], translation[1], translation[2]));
  return std::make_shared<t8_cad_handle> (shape.Moved (TopLoc_Location (transformation)));
}

/** Compute a measure for the orientation of a tree, whose sign changes if the tree is inverted.
 * For 2D trees we use the normal of the first corner, for 3D trees the triple product used
 * in \ref t8_geometry_tree_negative_volume.
 * \param [in] cmesh    The cmesh.
 * \param [in] tree_id  The local id of the tree.
 * \return The orientation measure of the tree.
 */
static double
t8_test_tree_orientation (const t8_cmesh_t cmesh, const t8_locidx_t tree_id)
{
  const t8_eclass_t eclass = t8_cmesh_get_tree_class (cmesh, tree_id);
  const double *coords = t8_cmesh_get_tree_vertices (cmesh, tree_id);
  const auto edge_vector = [coords] (const int ivertex) -> t8_3D_vec {
    return { coords[3 * ivertex] - coords[0], coords[3 * ivertex + 1] - coords[1],
             coords[3 * ivertex + 2] - coords[2] };
  };

  t8_3D_vec normal;
  t8_cross_3D (edge_vector (1), edge_vector (2), normal);
  switch (t8_eclass_to_dimension[eclass]) {
  case 2:
    /* The test meshes in 2D lie in the xy-plane. */
    return normal[2];
  case 3:
    return t8_dot (normal, edge_vector (eclass == T8_ECLASS_TET || eclass == T8_ECLASS_PRISM ? 3 : 4));
  default:
    SC_ABORT_NOT_REACHED ();
  }
}

class cmesh_mesh_deformation: public testing::TestWithParam<std::tuple<int, int>> {
 protected:
  void
  SetUp () override
  {
    const int ifile = std::get<0> (GetParam ());
    fileprefix = (t8_test_data_dir / test_files[ifile]).string ();

    t8_cmesh_init (&cmesh);
    t8_cmesh_from_msh_file (&cmesh, fileprefix.c_str (), 0, sc_MPI_COMM_WORLD, test_file_dimension[ifile], 0, 1);

    deformation = std::make_unique<t8_cmesh_mesh_deformation> (cmesh);
    deformation_methods[std::get<1> (GetParam ())].set_method (*deformation);

    old_vertex_coords = get_all_vertex_coords ();
    for (t8_locidx_t itree = 0; itree < t8_cmesh_get_num_local_trees (cmesh); ++itree) {
      old_tree_orientation.push_back (t8_test_tree_orientation (cmesh, itree));
    }
  }

  void
  TearDown () override
  {
    deformation.reset ();
    t8_cmesh_unref (&cmesh);
  }

  /** Get the coordinates of a vertex in a tree.
   * \param [in] tree_id      The local id of the tree.
   * \param [in] local_index  The local index of the vertex in the tree.
   * \return The coordinates of the vertex.
   */
  t8_3D_vec
  get_vertex_coords (const t8_locidx_t tree_id, const int local_index) const
  {
    const double *coords = t8_cmesh_get_tree_vertices (cmesh, tree_id);
    return { coords[3 * local_index], coords[3 * local_index + 1], coords[3 * local_index + 2] };
  }

  /** Collect the coordinates of every global vertex, taken from the first tree it belongs to. */
  std::unordered_map<t8_gloidx_t, t8_3D_vec>
  get_all_vertex_coords () const
  {
    std::unordered_map<t8_gloidx_t, t8_3D_vec> vertex_coords;
    for (const auto &[global_vertex_id, tree_list] : *(cmesh->vertex_connectivity)) {
      const auto &[tree_id, local_index] = tree_list.front ();
      vertex_coords[global_vertex_id] = get_vertex_coords (tree_id, local_index);
    }
    return vertex_coords;
  }

  /** Check that all copies of a vertex in different trees have the same coordinates and
   * that no tree was inverted by the deformation. */
  void
  check_mesh_validity () const
  {
    for (const auto &[global_vertex_id, tree_list] : *(cmesh->vertex_connectivity)) {
      const t8_3D_vec reference_coords = get_vertex_coords (tree_list.front ().first, tree_list.front ().second);
      for (const auto &[tree_id, local_index] : tree_list) {
        const t8_3D_vec coords = get_vertex_coords (tree_id, local_index);
        EXPECT_VEC_EQ (coords, reference_coords, test_tolerance)
          << "Global vertex " << global_vertex_id << " differs in tree " << tree_id << ".";
        for (const double coord : coords) {
          EXPECT_TRUE (std::isfinite (coord)) << "Global vertex " << global_vertex_id << " is not finite.";
        }
      }
    }
    for (t8_locidx_t itree = 0; itree < t8_cmesh_get_num_local_trees (cmesh); ++itree) {
      EXPECT_GT (t8_test_tree_orientation (cmesh, itree) * old_tree_orientation[itree], 0.0)
        << "Tree " << itree << " was inverted by the deformation.";
    }
  }

  std::string fileprefix;
  t8_cmesh_t cmesh;
  std::unique_ptr<t8_cmesh_mesh_deformation> deformation;
  std::unordered_map<t8_gloidx_t, t8_3D_vec> old_vertex_coords;
  std::vector<double> old_tree_orientation;
};

/** The mesh was generated from its geometry, so deforming it with the original geometry must not change it. */
TEST_P (cmesh_mesh_deformation, original_geometry_is_identity)
{
  const auto cad = std::make_shared<t8_cad_handle> (fileprefix);
  const auto boundary_nodes = deformation->calculate_displacement_surface_vertices (cad.get ());
  ASSERT_FALSE (boundary_nodes.empty ());

  std::unordered_set<t8_gloidx_t> boundary_ids;
  for (const auto &node : boundary_nodes) {
    EXPECT_TRUE (boundary_ids.insert (node.global_id).second)
      << "Boundary node " << node.global_id << " is duplicated.";
    ASSERT_EQ (old_vertex_coords.count (node.global_id), 1u);
    EXPECT_VEC_EQ (node.position, old_vertex_coords.at (node.global_id), test_tolerance);
    EXPECT_VEC_EQ (node.displacement, t8_3D_vec ({ 0.0, 0.0, 0.0 }), test_tolerance)
      << "Boundary node " << node.global_id << " does not lie on the geometry.";
    EXPECT_GT (node.mean_neighbor_distance, 0.0);
  }

  deformation->apply_vertex_displacements (boundary_nodes, cad);

  for (const auto &[global_vertex_id, old_coords] : old_vertex_coords) {
    const auto &[tree_id, local_index]
      = cmesh->vertex_connectivity->get_tree_list_of_vertex (global_vertex_id).front ();
    EXPECT_VEC_EQ (get_vertex_coords (tree_id, local_index), old_coords, test_tolerance)
      << "Global vertex " << global_vertex_id << " was moved.";
  }
  check_mesh_validity ();
}

/** Deform the mesh with a translated geometry. The boundary nodes have to follow the translation exactly,
 * the inner nodes are interpolated by the method and the mesh has to stay valid. */
TEST_P (cmesh_mesh_deformation, translated_geometry)
{
  /* Choose the translation small compared to the mesh size, so that no method should invert a tree. */
  const auto original_cad = std::make_shared<t8_cad_handle> (fileprefix);
  double min_neighbor_distance = std::numeric_limits<double>::max ();
  for (const auto &node : deformation->calculate_displacement_surface_vertices (original_cad.get ())) {
    min_neighbor_distance = std::min (min_neighbor_distance, node.mean_neighbor_distance);
  }
  const double translation_length = relative_translation * min_neighbor_distance;
  t8_3D_vec translation = { 1.0, 2.0, test_file_dimension[std::get<0> (GetParam ())] == 3 ? 3.0 : 0.0 };
  t8_normalize (translation);
  t8_ax (translation, translation_length);

  const auto cad = t8_test_translated_cad (fileprefix, translation);
  const auto boundary_nodes = deformation->calculate_displacement_surface_vertices (cad.get ());
  ASSERT_FALSE (boundary_nodes.empty ());

  std::unordered_set<t8_gloidx_t> boundary_ids;
  for (const auto &node : boundary_nodes) {
    boundary_ids.insert (node.global_id);
    EXPECT_VEC_EQ (node.displacement, translation, test_tolerance)
      << "Wrong displacement of boundary node " << node.global_id << ".";
  }

  deformation->apply_vertex_displacements (boundary_nodes, cad);

  for (const auto &[global_vertex_id, old_coords] : old_vertex_coords) {
    if (boundary_ids.count (global_vertex_id)) {
      const auto &[tree_id, local_index]
        = cmesh->vertex_connectivity->get_tree_list_of_vertex (global_vertex_id).front ();
      t8_3D_vec expected_coords = old_coords;
      t8_axpy (translation, expected_coords, 1.0);
      EXPECT_VEC_EQ (get_vertex_coords (tree_id, local_index), expected_coords, test_tolerance)
        << "Boundary vertex " << global_vertex_id << " was not moved onto the new geometry.";
    }
  }
  check_mesh_validity ();

  /* Deforming the mesh with the same geometry again must not change it anymore,
   * since all boundary nodes already lie on the geometry. */
  const auto deformed_vertex_coords = get_all_vertex_coords ();
  const auto second_boundary_nodes = deformation->calculate_displacement_surface_vertices (cad.get ());
  deformation->apply_vertex_displacements (second_boundary_nodes, cad);
  for (const auto &[global_vertex_id, deformed_coords] : deformed_vertex_coords) {
    const auto &[tree_id, local_index]
      = cmesh->vertex_connectivity->get_tree_list_of_vertex (global_vertex_id).front ();
    EXPECT_VEC_EQ (get_vertex_coords (tree_id, local_index), deformed_coords, test_tolerance)
      << "Global vertex " << global_vertex_id << " was moved by the repeated deformation.";
  }
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_cmesh_mesh_deformation, cmesh_mesh_deformation,
                          testing::Combine (testing::Range (0, num_testfiles),
                                            testing::Range (0, (int) deformation_methods.size ())),
                          [] (const testing::TestParamInfo<std::tuple<int, int>> &info) {
                            return std::string (test_files[std::get<0> (info.param)]) + "_"
                                   + deformation_methods[std::get<1> (info.param)].name;
                          });
