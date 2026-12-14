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

#include <gtest/gtest.h>
#include <t8_gtest_macros.hxx>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_cmesh/t8_cmesh_boundary_conditions/t8_cmesh_boundary_conditions.hxx>
#include <t8_cmesh/t8_cmesh_boundary_conditions/t8_cmesh_boundary_conditions_c_interface.h>
#include <t8_forest/t8_forest_boundary_conditions/t8_forest_boundary_conditions.hxx>
#include <t8_forest/t8_forest_boundary_conditions/t8_forest_boundary_conditions_c_interface.h>

/** \file t8_gtest_cmesh_boundary_conditions.cxx
 * In this file we test the cmesh boundary condition module.
 *
 * We perform the following tests:
 *
 * 1) t8_cmesh_single_tree_bc / test_single_tree_boundary_conditions
 * For each element class, we build a single-tree cmesh, attach one boundary
 * condition label per face, commit it, and verify that retrieving the boundary
 * conditions returns exactly the labels that were set.
 *
 * 2) t8_cmesh_single_tree_bc / test_single_tree_forest_element_boundary_conditions
 * Using the same single-tree cmeshes (uniformly refined to level 2), we verify
 * that interior element faces carry no boundary condition while exterior element
 * faces do carry one.
 *
 * 3) test_hybrid_hypercube_boundary_conditions
 * We build a hybrid hypercube cmesh (both non-periodic and periodic) whose
 * boundary conditions are set automatically. Exterior faces receive "boundary",
 * interior faces receive "internal". We verify these labels at both the cmesh
 * level and through the forest interface at refinement level 0.
 *
 * 4) test_boundary_condition_c_interface
 * We verify that the C interface wrappers (t8_cmesh_set_boundary_conditions,
 * t8_cmesh_get_boundary_conditions, t8_cmesh_get_boundary_condition,
 * t8_forest_get_boundary_conditions, t8_forest_get_boundary_condition) correctly
 * set and retrieve boundary conditions, returning nullptr for interior faces and
 * the correct label for exterior faces.
 */

/**
 * Test fixture for the cmesh boundary condition module. It applies boundary conditions
 * to single tree cmeshes in accordance to their face number.
 */

/** Variable for setting hex boundary conditions. */
constexpr std::array<std::string_view, 6> single_hex_bcs = { "bc_0", "bc_1", "bc_2", "bc_3", "bc_4", "bc_5" };

/** C Version of \ref single_hex_bcs. */
const char *single_hex_bcs_c[6] = { "bc_0", "bc_1", "bc_2", "bc_3", "bc_4", "bc_5" };

struct t8_cmesh_single_tree_bc: public testing::TestWithParam<t8_eclass>
{
 protected:
  void
  SetUp () override
  {
    eclass = GetParam ();
    boundary_conditions = single_hex_bcs;
    boundary_conditions.resize (static_cast<size_t> (t8_eclass_num_faces[eclass]));
    t8_cmesh_init (&cmesh);
    t8_cmesh_set_tree_class (cmesh, 0, eclass);
    t8_cmesh_set_boundary_conditions (cmesh, 0, boundary_conditions);
    t8_cmesh_commit (cmesh, sc_MPI_COMM_WORLD);
  }

  void
  TearDown () override
  {
    t8_cmesh_unref (&cmesh);
  }

  t8_boundary_conditions<std::string_view> boundary_conditions;
  t8_cmesh_t cmesh;
  t8_eclass eclass;
};

/**
 * Tests for each tree class if the boundary conditions input and output remain constant.
 */
TEST_P (t8_cmesh_single_tree_bc, test_single_tree_boundary_conditions)
{
  ASSERT_TRUE (t8_cmesh_has_boundary_conditions (cmesh));
  /* Only check if the tree is local to our process. */
  if (t8_cmesh_get_num_local_trees (cmesh)) {
    /* Retrieve bcs and check that input == output. */
    const auto retrieved_boundary_conditions = t8_cmesh_get_boundary_conditions (cmesh, 0);
    const size_t num_faces = t8_eclass_num_faces[eclass];
    EXPECT_EQ (num_faces, boundary_conditions.size ());
    for (size_t i_boundary_condition = 0; i_boundary_condition < boundary_conditions.size (); ++i_boundary_condition) {
      EXPECT_EQ (boundary_conditions[i_boundary_condition], retrieved_boundary_conditions[i_boundary_condition]);
    }
  }
}

/**
 * Tests if internal element faces inside a forest tree return empty boundary conditions and if exterior element faces return a filled bc.
 */
TEST_P (t8_cmesh_single_tree_bc, test_single_tree_forest_element_boundary_conditions)
{
  ASSERT_TRUE (t8_cmesh_has_boundary_conditions (cmesh));
  t8_cmesh_ref (cmesh);
  t8_forest_t forest = t8_forest_new_uniform (cmesh, t8_scheme_new_default (), 2, 1, sc_MPI_COMM_WORLD);
  ASSERT_TRUE (t8_forest_has_boundary_conditions (forest));

  /* Only check if the tree is local to our process. */
  if (t8_forest_get_num_local_trees (forest)) {
    t8_locidx_t num_local_elements = t8_forest_get_tree_num_leaf_elements (forest, 0);
    const t8_scheme *scheme = t8_forest_get_scheme (forest);
    const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, 0);

    /* Some variables for t8_forest_leaf_face_neighbors */
    int *dual_faces;
    int num_neighbors = 0;
    t8_locidx_t *element_indices;
    t8_eclass_t neigh_class;

    for (t8_locidx_t ielem = 0; ielem < num_local_elements; ++ielem) {
      const t8_element_t *elem = t8_forest_get_leaf_element_in_tree (forest, 0, ielem);
      const size_t num_faces = scheme->element_get_num_faces (tree_class, elem);
      for (size_t iface = 0; iface < num_faces; ++iface) {
        t8_forest_leaf_face_neighbors (forest, 0, elem, NULL, iface, &dual_faces, &num_neighbors, &element_indices,
                                       &neigh_class);
        T8_FREE (element_indices);
        T8_FREE (dual_faces);
        const auto boundary_condition = t8_forest_get_boundary_condition (forest, 0, elem, iface);
        if (num_neighbors > 0) {
          EXPECT_FALSE (boundary_condition.has_value ());
        }
        else {
          EXPECT_TRUE (boundary_condition.has_value ());
        }
      }
    }
  }
  t8_forest_unref (&forest);
}

INSTANTIATE_TEST_SUITE_P (t8_gtest_cmesh_boundary_conditions, t8_cmesh_single_tree_bc, AllEclasses);

/**
 * Tests of a hybrid cmesh with multiple trees if the correct boundary conditions are returned.
 * For the cmesh all faces without a neighbor get the bc "boundary". All faces with a registered neighbor get the bc "internal".
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_hybrid_hypercube_boundary_conditions)
{
  /* We test this with a non periodic, as well as a periodic hypercube. The periodic one should have only "internal" bcs. */
  for (int periodic = 0; periodic < 2; ++periodic) {
    t8_cmesh_t cmesh;
    t8_cmesh_init (&cmesh);
    t8_cmesh_new_hypercube_hybrid_ext (cmesh, sc_MPI_COMM_WORLD, periodic, true);
    ASSERT_TRUE (t8_cmesh_has_boundary_conditions (cmesh));

    /* Test the boundary conditions of the trees. All faces with neighbors should have the bc "internal". All other faces are "boundary". */
    const t8_locidx_t num_local_cmesh_trees = t8_cmesh_get_num_local_trees (cmesh);

    /* Iterate over all cmesh trees. */
    for (t8_locidx_t itree = 0; itree < num_local_cmesh_trees; ++itree) {
      const t8_eclass_t tree_class = t8_cmesh_get_tree_class (cmesh, itree);
      const int num_faces = t8_eclass_num_faces[tree_class];

      /* Iterate over all faces of the tree. */
      for (int iface = 0; iface < num_faces; ++iface) {
        /* Grab the neighbor eclass and the boundary condition. */
        const t8_eclass neigh_class = t8_cmesh_get_tree_face_neighbor_eclass (cmesh, itree, iface);
        const auto boundary_condition = t8_cmesh_get_boundary_condition (cmesh, itree, iface);
        /* If a face is internal, the boundary condition should be "internal". */
        if (neigh_class == T8_ECLASS_INVALID) {
          EXPECT_EQ (boundary_condition, "boundary");
        }
        else {
          EXPECT_EQ (boundary_condition, "internal");
        }
      }
    }

    /* Do the same test with the forest interface. We set the refinement level to 0 so that there are no internal faces inside trees.
     This way every element face will carry a boundary condition. Internal element faces are checked in another test (test_single_tree_forest_element_boundary_conditions). */
    t8_forest_t forest = t8_forest_new_uniform (cmesh, t8_scheme_new_default (), 0, 1, sc_MPI_COMM_WORLD);
    const t8_scheme *scheme = t8_forest_get_scheme (forest);
    ASSERT_TRUE (t8_forest_has_boundary_conditions (forest));

    /* Some variables for t8_forest_leaf_face_neighbors */
    int *dual_faces;
    int num_neighbors = 0;
    t8_locidx_t *element_indices;
    t8_eclass_t neigh_class;

    /* Iterate over all trees. */
    const t8_locidx_t num_local_forest_trees = t8_forest_get_num_local_trees (forest);
    for (t8_locidx_t itree = 0; itree < num_local_forest_trees; ++itree) {
      const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, itree);

      const t8_locidx_t num_local_elements = t8_forest_get_tree_num_leaf_elements (forest, itree);
      /* The forest is level 0, there should only be one element. */
      T8_ASSERT (num_local_elements < 2);

      /* Iterate over our one element. */
      for (t8_locidx_t ielem = 0; ielem < num_local_elements; ++ielem) {
        const t8_element_t *elem = t8_forest_get_leaf_element_in_tree (forest, itree, ielem);
        const size_t num_faces = scheme->element_get_num_faces (tree_class, elem);

        /* Retrieve the boundary conditions. */
        const auto boundary_conditions = t8_forest_get_boundary_conditions (forest, itree, elem);

        for (size_t iface = 0; iface < num_faces; ++iface) {
          /* Since we have a level 0 forest every face should have a boundary condition. */
          ASSERT_TRUE (boundary_conditions[iface].has_value ());

          /* Find out if we have neighbors. */
          t8_forest_leaf_face_neighbors (forest, itree, elem, NULL, iface, &dual_faces, &num_neighbors,
                                         &element_indices, &neigh_class);
          T8_FREE (element_indices);
          T8_FREE (dual_faces);

          /* If we have neighbors, the bc should be "internal". It should be "boundary" otherwise. */
          if (num_neighbors > 0) {
            EXPECT_EQ (boundary_conditions[iface].value (), "internal");
          }
          else {
            EXPECT_EQ (boundary_conditions[iface].value (), "boundary");
          }
        }
      }
    }

    t8_forest_unref (&forest);
  }
}

/**
 * Tests the c interface of the boundary condition module by setting and retrieving the boundary condition of a hex tree.
 * More complex tests are performed for the cpp interface. This test is just to test if the conversion routines are working.
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_boundary_condition_c_interface)
{
  /* Create a cmesh with one hex and apply boundary conditions */
  t8_cmesh_t cmesh;
  t8_cmesh_init (&cmesh);
  t8_cmesh_set_tree_class (cmesh, 0, T8_ECLASS_HEX);
  t8_cmesh_set_boundary_conditions (cmesh, 0, single_hex_bcs_c, 6);
  t8_cmesh_commit (cmesh, sc_MPI_COMM_WORLD);
  ASSERT_TRUE (t8_cmesh_has_boundary_conditions (cmesh));

  /* The cmesh is replicated, so the tree is local to every process. */
  ASSERT_EQ (t8_cmesh_get_num_local_trees (cmesh), 1);
  /* Some variables for retrieving and checking the boundary conditions. */
  const char *retrieved_boundary_conditions[6];
  const char *retrieved_single_boundary_condition;
  size_t length = 0;

  /* Retrieve boundary conditions via t8_cmesh_get_boundary_conditions and t8_cmesh_get_boundary_condition() and check them. */
  t8_cmesh_get_boundary_conditions (cmesh, 0, retrieved_boundary_conditions, &length);
  for (size_t i_boundary_condition = 0; i_boundary_condition < length; ++i_boundary_condition) {
    /* Check t8_cmesh_get_boundary_conditions */
    EXPECT_STREQ (single_hex_bcs_c[i_boundary_condition], retrieved_boundary_conditions[i_boundary_condition]);

    /* Check t8_cmesh_get_boundary_condition */
    t8_cmesh_get_boundary_condition (cmesh, 0, i_boundary_condition, &retrieved_single_boundary_condition);
    EXPECT_STREQ (single_hex_bcs_c[i_boundary_condition], retrieved_single_boundary_condition);
  }

  /* We now test the interface for a level 1 forest. This way we should get internal and external faces.
     We assume, that all hex elements inside the tree have the same orientation and face numeration. */
  t8_forest_t forest = t8_forest_new_uniform (cmesh, t8_scheme_new_default (), 1, 1, sc_MPI_COMM_WORLD);
  ASSERT_TRUE (t8_forest_has_boundary_conditions (forest));

  /* Only check if the forest tree is local to our process. */
  if (t8_forest_get_num_local_trees (forest)) {
    const t8_scheme *scheme = t8_forest_get_scheme (forest);
    t8_locidx_t num_local_elements = t8_forest_get_tree_num_leaf_elements (forest, 0);

    /* Some variables for t8_forest_leaf_face_neighbors */
    int *dual_faces;
    int num_neighbors = 0;
    t8_locidx_t *element_indices;
    t8_eclass_t neigh_class;

    /* Some variables for retrieving and checking the boundary conditions. */
    const char *retrieved_boundary_conditions[6];
    const char *retrieved_single_boundary_condition;
    size_t length = 0;

    /* Iterate over all elements. */
    for (t8_locidx_t ielem = 0; ielem < num_local_elements; ++ielem) {
      const t8_element_t *elem = t8_forest_get_leaf_element_in_tree (forest, 0, ielem);
      const size_t num_faces = scheme->element_get_num_faces (T8_ECLASS_HEX, elem);
      /* Fetch boundary conditions via t8_forest_get_boundary_conditions */
      t8_forest_get_boundary_conditions (forest, 0, elem, retrieved_boundary_conditions, &length);

      for (size_t iface = 0; iface < num_faces; ++iface) {
        t8_forest_leaf_face_neighbors (forest, 0, elem, NULL, iface, &dual_faces, &num_neighbors, &element_indices,
                                       &neigh_class);
        T8_FREE (element_indices);
        T8_FREE (dual_faces);

        /* Fetch boundary conditions via t8_forest_get_boundary_condition */
        t8_forest_get_boundary_condition (forest, 0, elem, iface, &retrieved_single_boundary_condition);

        /* The boundary conditions should be nullptr for internal faces */
        if (num_neighbors > 0) {
          EXPECT_EQ (retrieved_boundary_conditions[iface], nullptr);
          EXPECT_EQ (retrieved_single_boundary_condition, nullptr);
        }
        /* For boundary faces, they should match the bcs of the cmesh cell. */
        else {
          ASSERT_TRUE (retrieved_boundary_conditions[iface] != nullptr);
          ASSERT_TRUE (retrieved_single_boundary_condition != nullptr);

          EXPECT_STREQ (retrieved_boundary_conditions[iface], single_hex_bcs_c[iface]);
          EXPECT_STREQ (retrieved_single_boundary_condition, single_hex_bcs_c[iface]);
        }
      }
    }
  }

  t8_forest_unref (&forest);
}

/**
 * Checks if the registered boundary conditions of the \a handler match with some \a testing_conditions.
 * \param [in]  handler             The handler to check.
 * \param [in]  testing_conditions  The conditions which should be registered in \a handler.
 */
static void
check_boundary_conditions (detail::t8_cmesh_boundary_condition_handler &handler,
                           std::vector<std::string> testing_conditions)
{
  auto retrieved_conditions = handler.get_registered_boundary_conditions ();
  ASSERT_EQ (retrieved_conditions.size (), testing_conditions.size ());

  std::ranges::sort (retrieved_conditions);
  std::ranges::sort (testing_conditions);
  for (size_t i_bc = 0; i_bc < retrieved_conditions.size (); ++i_bc) {
    EXPECT_EQ (retrieved_conditions[i_bc], testing_conditions[i_bc]);
  }
}

/**
 * This test registers boundary conditions on rank 0 and broadcasts them to the other ranks.
 * In the end we check, if every rank hast the boundary conditions.
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_boundary_condition_broadcast)
{
  /* Get MPI info. */
  sc_MPI_Comm comm = sc_MPI_COMM_WORLD;
  t8_procidx_t rank;
  sc_MPI_Comm_rank (comm, &rank);

  /* We create the same vector with 20 boundary conditions on each rank. */
  std::vector<std::string> testing_boundary_conditions;
  size_t num_boundary_conditions = 20;
  testing_boundary_conditions.reserve (num_boundary_conditions);
  for (size_t i_bc = 0; i_bc < num_boundary_conditions; ++i_bc) {
    testing_boundary_conditions.emplace_back ("testing_boundary_condition_" + std::to_string (i_bc));
  }

  /* We create a handler and register the boundary conditions only on rank 0. */
  detail::t8_cmesh_boundary_condition_handler handler (nullptr);
  if (rank == 0) {
    for (const auto &boundary_condition : testing_boundary_conditions) {
      handler.register_boundary_condition (boundary_condition);
    }
  }

  /* Broadcast the conditions. */
  handler.bcast (0, comm);

  /* Check if every rank has all conditions. */
  check_boundary_conditions (handler, testing_boundary_conditions);
}

/**
 * This test creates boundary conditions for each rank.
 * Then we synchronize all bcs and check that all boundary conditions are available
 * on all ranks.
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_boundary_condition_synchronize)
{
  /* Get MPI info */
  sc_MPI_Comm comm = sc_MPI_COMM_WORLD;
  t8_procidx_t rank, mpisize;
  sc_MPI_Comm_rank (comm, &rank);
  sc_MPI_Comm_size (comm, &mpisize);

  /* Create the boundary conditions.
   * For each rank, we create 6 bcs.
   * The last rank gets no boundary conditions as a special testing case.
   * Each rank gets his own 6 boundary conditions as well as 2 boundary conditions
   * of the next rank. This way each rank (except the first, last and second to last)
   * has 2 shared bcs with rank - 1, 2 unique bcs and 2 shared bcs with rank + 1.
   * Rank 0 and mpisize - 2 have 4 unique bcs and 2 shared ones (if there are more than 2 ranks).
   * Rank mpisize - 1 has no boundary conditions. */
  std::vector<std::string> testing_boundary_conditions;
  const size_t num_boundary_conditions_per_rank = 6;
  /* Since the last rank gets no bcs we use mpisize - 1 and since every rank gets 2 additional bcs we also add 2. */
  size_t num_boundary_conditions = (mpisize - 1) * num_boundary_conditions_per_rank + 2;
  /* If we are serial we just apply 6 boundary conditions. */
  if (mpisize == 1) {
    num_boundary_conditions = num_boundary_conditions_per_rank;
  }
  testing_boundary_conditions.reserve (num_boundary_conditions);
  for (size_t i_bc = 0; i_bc < num_boundary_conditions; ++i_bc) {
    testing_boundary_conditions.emplace_back ("testing_boundary_condition_" + std::to_string (i_bc));
  }

  /* Assign all bcs. */
  detail::t8_cmesh_boundary_condition_handler handler (nullptr);
  size_t bc_min = rank * num_boundary_conditions_per_rank;
  size_t bc_max = (rank + 1) * num_boundary_conditions_per_rank + 2;
  if (mpisize == 1)
    bc_max = num_boundary_conditions_per_rank;
  /* All ranks except the last one assign bcs. */
  if (rank != mpisize - 1 || mpisize == 1) {
    for (size_t i_bc = bc_min; i_bc < bc_max; ++i_bc) {
      handler.register_boundary_condition (testing_boundary_conditions[i_bc]);
    }
  }

  /* Synchronize the conditions. */
  handler.synchronize (comm);

  /* Check if every rank has all conditions. */
  check_boundary_conditions (handler, testing_boundary_conditions);
}

/**
 * We create a cmesh on one rank and broadcast it. The bcs should be available on all ranks.
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_boundary_condition_broadcasted_cmesh)
{
  /* Get MPI info */
  sc_MPI_Comm comm = sc_MPI_COMM_WORLD;
  t8_procidx_t rank, mpisize;
  sc_MPI_Comm_rank (comm, &rank);
  sc_MPI_Comm_size (comm, &mpisize);

  /* Create cmesh and apply boundary conditions just on rank 0. */
  const t8_boundary_conditions<std::string> boundary_conditions = { "bc_0", "bc_1", "bc_2", "bc_3", "bc_4", "bc_5" };
  t8_cmesh_t cmesh = NULL;
  if (rank == 0) {
    t8_cmesh_init (&cmesh);
    t8_cmesh_set_tree_class (cmesh, 0, T8_ECLASS_HEX);
    t8_cmesh_set_boundary_conditions (cmesh, 0, boundary_conditions);
  }
  cmesh = t8_cmesh_bcast (cmesh, 0, comm);
  t8_cmesh_commit (cmesh, comm);
  ASSERT_TRUE (t8_cmesh_has_boundary_conditions (cmesh));

  ASSERT_EQ (t8_cmesh_get_num_local_trees (cmesh), 1);
  /* Retrieve and test boundary conditions on all ranks. */
  const auto retrieved_boundary_conditions = t8_cmesh_get_boundary_conditions (cmesh, 0);
  ASSERT_EQ (retrieved_boundary_conditions.size (), single_hex_bcs.size ());
  for (size_t i_boundary_condition = 0; i_boundary_condition < single_hex_bcs.size (); ++i_boundary_condition) {
    /* Check t8_cmesh_get_boundary_conditions */
    EXPECT_EQ (single_hex_bcs[i_boundary_condition], retrieved_boundary_conditions[i_boundary_condition]);
  }
  t8_cmesh_destroy (&cmesh);
}

/**
 * We create a distributed cmesh on multiple ranks. The bcs are distributed as well.
 * After committing, the boundary conditions should be available on every rank.
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_boundary_condition_distributed_cmesh)
{
  /* Get MPI info */
  sc_MPI_Comm comm = sc_MPI_COMM_WORLD;
  t8_procidx_t rank, mpisize;
  sc_MPI_Comm_rank (comm, &rank);
  sc_MPI_Comm_size (comm, &mpisize);

  /* The three boundary conditions test three things:
   * 1. test_boundary_condition is equal on every rank and should not be duplicated.
   * 2. tree_id: gtreeid is unique to each process and tree and should be available everywhere afterwards.
   * 3. rank: rank is unique to each rank an tests, that every rank contributed his part. */
  const t8_boundary_conditions<std::string> boundary_conditions
    = { "test_boundary_condition", "tree_id: ", "rank: " + std::to_string (rank) };

  /* Every rank gets 5 trees except the last one, which gets 0.
   * If there is only one rank, it still gets 5 trees. */
  constexpr size_t num_trees_per_rank = 5;
  t8_gloidx_t min_tree_id;
  t8_gloidx_t max_tree_id;
  if (mpisize == 1 || rank != mpisize - 1) {
    min_tree_id = rank * num_trees_per_rank;
    max_tree_id = (rank + 1) * num_trees_per_rank - 1;
  }
  else {
    min_tree_id = 1; /* min tree id has to be bigger than max tree id for t8_cmesh_set_partition_range */
    max_tree_id = 0;
  }

  /* Create the distributed cmesh. */
  t8_cmesh_t cmesh;
  t8_cmesh_init (&cmesh);
  t8_cmesh_set_dimension (cmesh, 2);
  for (t8_gloidx_t itree = min_tree_id; itree <= max_tree_id; ++itree) {
    t8_cmesh_set_tree_class (cmesh, itree, T8_ECLASS_TRIANGLE);
    auto current_bcs = boundary_conditions;
    current_bcs[1] += std::to_string (itree);
    t8_cmesh_set_boundary_conditions (cmesh, itree, current_bcs);
  }
  t8_cmesh_set_partition_range (cmesh, 3, min_tree_id, max_tree_id);
  t8_cmesh_commit (cmesh, comm);
  ASSERT_TRUE (t8_cmesh_has_boundary_conditions (cmesh));

  /* Retrieve boundary conditions and compute how many there should be. */
  auto registered_boundary_conditions
    = detail::t8_cmesh_get_boundary_condition_handler (cmesh)->get_registered_boundary_conditions ();
  std::ranges::sort (registered_boundary_conditions);
  const t8_gloidx_t num_trees_in_boundary_conditions
    = mpisize == 1 ? num_trees_per_rank : (mpisize - 1) * num_trees_per_rank;
  const t8_gloidx_t num_ranks_in_boundary_conditions = mpisize == 1 ? 1 : mpisize - 1;

  /* Check the common boundary condition. */
  ASSERT_FALSE (std::find (registered_boundary_conditions.begin (), registered_boundary_conditions.end (),
                           "test_boundary_condition")
                == registered_boundary_conditions.end ());

  /* Check that all bcs from all ranks (except the last one) are there. */
  for (t8_procidx_t irank = 0; irank < num_ranks_in_boundary_conditions; ++irank) {
    ASSERT_FALSE (std::find (registered_boundary_conditions.begin (), registered_boundary_conditions.end (),
                             "rank: " + std::to_string (irank))
                  == registered_boundary_conditions.end ());
  }

  /* Check that all tree id bcs are there. */
  for (int itree = 0; itree < num_trees_in_boundary_conditions; ++itree) {
    ASSERT_FALSE (std::find (registered_boundary_conditions.begin (), registered_boundary_conditions.end (),
                             "tree_id: " + std::to_string (itree))
                  == registered_boundary_conditions.end ());
  }
  t8_cmesh_destroy (&cmesh);
}

/**
 * We create a simple cmesh and forest and expect that no boundary conditions are set.
 */
TEST (t8_gtest_cmesh_boundary_conditions, test_no_boundary_conditions)
{
  t8_cmesh_t cmesh = NULL;
  t8_cmesh_init (&cmesh);
  t8_cmesh_new_from_class (cmesh, T8_ECLASS_VERTEX, sc_MPI_COMM_WORLD);
  EXPECT_FALSE (t8_cmesh_has_boundary_conditions (cmesh));

  t8_forest_t forest = t8_forest_new_uniform (cmesh, t8_scheme_new_default (), 0, 0, sc_MPI_COMM_WORLD);
  EXPECT_FALSE (t8_forest_has_boundary_conditions (forest));

  t8_forest_unref (&forest);
}
