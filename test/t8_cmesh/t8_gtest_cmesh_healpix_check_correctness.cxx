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
#include <t8_cmesh/t8_cmesh.h>
#include <t8_vector/t8_vec.hxx>
#include <t8_cmesh/t8_cmesh_healpix/t8_geometry_healpix.hxx>
#include <t8_cmesh/t8_cmesh_healpix/t8_cmesh_healpix.h>
#include <test/t8_gtest_macros.hxx>
#include <numbers>

/** \file We cross reference our implementation with this of
- xyf2loc from the HEALPix Julia source code. See here:
  (https://github.com/JuliaAstro/Healpix.jl/blob/master/src/xyf.jl).
-  We evaluate both implementation and compare them to eachother.
- if the evaluation is close enough then the test passes.
 */

struct t8_location_result
{
  double z;
  double phi;
  double sintheta;
  bool have_sintheta;
};

constexpr t8_location_result
xyf2loc (const double x, const double y, const int face, const int JRLL[], const int JPLL[], const double radius = 1.0)
{
  /*
   A helper function translated from the HEALPix julia code base.
   */
  double z = 0.0;
  double nr = 0.0;
  double sintheta = 0.0;
  bool have_sintheta = false;

  const double jr = static_cast<double> (JRLL[face]) - x - y;

  if (jr < 1.0) {
    nr = jr;
    const double tmp = (nr * nr) / 3.0;
    z = 1.0 - tmp;
    if (z > 0.99) {
      sintheta = std::sqrt (tmp * (2.0 - tmp));
      have_sintheta = true;
    }
  }
  else if (jr > 3.0) {
    nr = 4.0 - jr;
    const double tmp = (nr * nr) / 3.0;
    z = tmp - 1.0;
    if (z < -0.99) {
      sintheta = std::sqrt (tmp * (2.0 - tmp));
      have_sintheta = true;
    }
  }
  else {
    nr = 1.0;
    z = (2.0 - jr) * 2.0 / 3.0;
  }

  double tmp = static_cast<double> (JPLL[face]) * nr + x - y;
  if (tmp < 0.0)
    tmp += 8.0;
  if (tmp >= 8.0)
    tmp -= 8.0;

  const double phi = (std::abs (nr) < 1e-15) ? 0.0 : ((std::numbers::pi / 4.0 * tmp) / nr);

  return { z * radius, phi, sintheta * radius, have_sintheta };
}

TEST (t8_healpix_geometry_test, test_batch_against_xyf2loc_reference)
{
  const int JRLL[12] = { 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4 };
  const int JPLL[12] = { 1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7 };

#if T8_TEST_LEVEL_INT >= 2
  const double outer_radius = 0.5;
  const double inner_radius = 0.25;
#else
  const double outer_radius = 10.0;
  const double inner_radius = 4.0;
#endif
  constexpr std::array<double, 7> test_samples = { 0.0, 0.001, 0.25, 0.5, 0.75, 0.999, 1.0 };

  // Construct t8_geometry_healpix with (outer_radius, inner_radius)
  t8_geometry_healpix geom (outer_radius, inner_radius);

  // Build 3D reference coordinates (xi, eta, zeta) with zeta = 1.0 (outer boundary)
  constexpr size_t num_samples = test_samples.size ();
  constexpr int num_coords = num_samples * num_samples;
  std::array<double, num_coords * 3> ref_coords;
  size_t coord_idx = 0;
  for (double xi : test_samples) {
    for (double eta : test_samples) {
      ref_coords[coord_idx++] = xi;
      ref_coords[coord_idx++] = eta;
      ref_coords[coord_idx++] = 1.0;  // Outer surface of the shell matches xyf2loc at outer_radius
    }
  }

  // Loop through all t8code layers and faces
  for (int layer = 0; layer < 3; ++layer) {
    for (int face = 0; face < 4; ++face) {
      // t8code Tree ID (0..11)
      const t8_gloidx_t gtreeid = layer * 4 + face;

      // HEALPix base face index corresponding to t8code's layer
      // layer 0 (South) -> HEALPix faces 8..11
      // layer 1 (Equator) -> HEALPix faces 4..7
      // layer 2 (North) -> HEALPix faces 0..3
      const int healpix_face = layer * 4 + face;

      // Output buffers
      std::array<double, num_coords * 3> t8_out;

      // Call the batch evaluation method provided
      geom.t8_geom_evaluate (nullptr, gtreeid, ref_coords.data (), num_coords, t8_out.data ());

      // Validate each point in the batch against xyf2loc reference
      for (int coord_index = 0; coord_index < num_coords; coord_index++) {
        const double xi = ref_coords[coord_index * 3 + 0];
        const double eta = ref_coords[coord_index * 3 + 1];

        // Clamped values used inside t8_geom_evaluate
        const double xi_clamped = std::clamp (xi, 1e-10, 1.0 - 1e-10);
        const double eta_clamped = std::clamp (eta, 1e-10, 1.0 - 1e-10);

        const t8_location_result ref_loc = xyf2loc (xi_clamped, eta_clamped, healpix_face, JRLL, JPLL, outer_radius);

        const double ref_sin_theta
          = ref_loc.have_sintheta ? ref_loc.sintheta
                                  : std::sqrt (std::max (0.0, (outer_radius * outer_radius) - ref_loc.z * ref_loc.z));
        const double ref_x = ref_sin_theta * std::cos (ref_loc.phi);
        const double ref_y = ref_sin_theta * std::sin (ref_loc.phi);
        const double ref_z = ref_loc.z;

        const size_t idx3d = coord_index * 3;

        // Allow a slightly relaxed tolerance near the poles where sin(theta) ~ 0
        // Scale the polar check and tolerance by the active radius
        const double base_tol
          = (std::abs (ref_z) > 0.99 * outer_radius) ? (16.0 * T8_PRECISION_SQRT_EPS) : (128.0 * T8_PRECISION_EPS);
        const double adaptive_tol = std::max (base_tol * outer_radius, 1e-8);

        // Add a minimum absolute floor (e.g., 1e-8) to gracefully handle near-zero values
        // where microscopic rounding noise in reference data shouldn't trigger a failure.
        EXPECT_NEAR (t8_out[idx3d + 0], ref_x, adaptive_tol)
          << "Mismatch in X | Tree ID: " << gtreeid << " (Layer: " << layer << ", Face: " << face << ")"
          << ", (xi, eta): (" << xi << ", " << eta << ")";
        EXPECT_NEAR (t8_out[idx3d + 1], ref_y, adaptive_tol)
          << "Mismatch in Y | Tree ID: " << gtreeid << " (Layer: " << layer << ", Face: " << face << ")"
          << ", (xi, eta): (" << xi << ", " << eta << ")";
        EXPECT_NEAR (t8_out[idx3d + 2], ref_z, adaptive_tol)
          << "Mismatch in Z | Tree ID: " << gtreeid << " (Layer: " << layer << ", Face: " << face << ")"
          << ", (xi, eta): (" << xi << ", " << eta << ")";
      }
    }
  }
}
