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

/** \file adapt.cxx
 * Implementation of the non-templated adapt helpers of the mesh handle declared in \ref adapt.hxx.
 * These are compiled into the mesh handle library such that the registry
 * \ref t8_mesh_handle::detail::adapt_registry exists exactly once and the forest callback bridge
 * \ref t8_mesh_handle::detail::forest_adapt_callback_bridge is not defined in every translation unit
 * including the header.
 */

#include <mesh_handle/internal/adapt.hxx>
#include <t8_schemes/t8_scheme.hxx>
#include <unordered_map>

namespace t8_mesh_handle
{
namespace detail
{

/** Get the static map associating t8_forest_t with mesh_adapt_context_base references.
 * We use a getter instead of a global variable to ensure single initialization.
 * The function is static such that it is only visible in this file.
 * \return Reference to the static unordered map of t8_forest_t to mesh_adapt_context_base references.
 */
static std::unordered_map<t8_forest_t, std::unique_ptr<mesh_adapt_context_base>>&
get_adapt_map ()
{
  static std::unordered_map<t8_forest_t, std::unique_ptr<mesh_adapt_context_base>> map;
  return map;
}

void
adapt_registry::register_context (t8_forest_t forest, std::unique_ptr<mesh_adapt_context_base> context)
{
  auto& map = get_adapt_map ();
  auto [it, inserted] = map.emplace (forest, std::move (context));
  SC_CHECK_ABORT (inserted, "ERROR: Context already registered!");
}

void
adapt_registry::unregister_context (t8_forest_t forest)
{
  auto& map = get_adapt_map ();
  [[maybe_unused]] const auto erased = map.erase (forest);
  T8_ASSERT (erased == 1);
}

mesh_adapt_context_base*
adapt_registry::get (t8_forest_t forest)
{
  const auto& map = get_adapt_map ();
  const auto it = map.find (forest);
  return it != map.end () ? it->second.get () : nullptr;
}

int
forest_adapt_callback_bridge ([[maybe_unused]] t8_forest_t forest, t8_forest_t forest_from, t8_locidx_t which_tree,
                              t8_eclass_t tree_class, t8_locidx_t lelement_id, const t8_scheme* scheme,
                              const int is_family, const int num_elements, t8_element_t* elements[])
{
  SC_CHECK_ABORT ((!is_family || scheme->elements_are_family (tree_class, elements)),
                  "ERROR: The mesh handle does not support deleted elements.");
  // Get static adapt context from the registry.
  // Via this, we can access the mesh handle and the user-defined adapt callback that uses mesh handle functionality.
  auto* context = adapt_registry::get (forest_from);
  SC_CHECK_ABORT (
    context,
    "ERROR: Something went wrong while registering the adaptation callbacks. Please check your implementation.");
  // Convert to index used in the mesh handle.
  const t8_locidx_t mesh_index = t8_forest_get_tree_element_offset (forest_from, which_tree) + lelement_id;
  // Call the actual adapt callback stored in the context.
  return context->adapt_mesh (mesh_index, num_elements);
}

}  // namespace detail
}  // namespace t8_mesh_handle
