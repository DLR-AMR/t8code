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

/** \file interpolate.cxx
 * Implementation of the non-templated interpolation helpers of the mesh handle declared in \ref interpolate.hxx.
 * These are compiled into the mesh handle library such that the registry
 * \ref t8_mesh_handle::detail::interpolate_registry exists exactly once and the forest callback bridge
 * \ref t8_mesh_handle::detail::forest_replace_callback_bridge is not defined in every translation unit
 * including the header.
 */

#include <mesh_handle/internal/interpolate.hxx>
#include <unordered_map>

namespace t8_mesh_handle
{

namespace detail
{

/** Get the static map associating t8_forest_t with mesh_interpolate_context_base references.
 * We use a getter instead of a global variable to ensure single initialization.
 * The function is static such that it is only visible in this file.
 * \return Reference to the static unordered map of t8_forest_t to mesh_interpolate_context_base references.
 */
static std::unordered_map<t8_forest_t, std::unique_ptr<mesh_interpolate_context_base>>&
get_interpolate_map ()
{
  static std::unordered_map<t8_forest_t, std::unique_ptr<mesh_interpolate_context_base>> map;
  return map;
}

void
interpolate_registry::register_context (t8_forest_t forest, std::unique_ptr<mesh_interpolate_context_base> context)
{
  auto& map = get_interpolate_map ();
  auto [it, inserted] = map.emplace (forest, std::move (context));
  SC_CHECK_ABORT (inserted, "ERROR: Context already registered!");
}

void
interpolate_registry::unregister_context (t8_forest_t forest)
{
  auto& map = get_interpolate_map ();
  [[maybe_unused]] const auto erased = map.erase (forest);
  T8_ASSERT (erased == 1);
}

mesh_interpolate_context_base*
interpolate_registry::get (t8_forest_t forest)
{
  const auto& map = get_interpolate_map ();
  const auto it = map.find (forest);
  return it != map.end () ? it->second.get () : nullptr;
}

void
forest_replace_callback_bridge (t8_forest_t forest_old, t8_forest_t forest_new, t8_locidx_t which_tree,
                                [[maybe_unused]] const t8_eclass_t tree_class, [[maybe_unused]] const t8_scheme* scheme,
                                const int refine, const int num_outgoing, const t8_locidx_t first_outgoing,
                                const int num_incoming, const t8_locidx_t first_incoming)
{
  // Get the static interpolate context from the registry.
  // Via this, we can access the old and new mesh handle and the user-defined interpolate callback.
  auto* context = interpolate_registry::get (forest_old);
  SC_CHECK_ABORT (context, "ERROR: Interpolate context not found. Did you forget to register it?");

  // Convert the tree local indices reported by the forest to the flat, process local indices used in the mesh handle
  // (the mesh handle id).
  const t8_locidx_t first_old_global = t8_forest_get_tree_element_offset (forest_old, which_tree) + first_outgoing;
  const t8_locidx_t first_new_global = t8_forest_get_tree_element_offset (forest_new, which_tree) + first_incoming;
  // Call the actual interpolate callback stored in the context.
  context->interpolate (refine, num_outgoing, first_old_global, num_incoming, first_new_global);
}

}  // namespace detail
}  // namespace t8_mesh_handle
