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

/** \file t8_containers_inline.c
 *
 * The accessor functions of \ref t8_element_array_t that are defined inline in t8_containers.h.
 * Redeclaring them here without the inline specifier makes this translation unit provide their external
 * definitions (C99/C11 6.7.4: an inline definition in the header plus exactly one external definition in one
 * translation unit).
 * Thus the symbols stay exported from libt8 and keep their ABI, while calls that see the inline definition
 * can be inlined by the compiler.
 */

#include <t8_data/t8_containers.h>

T8_EXTERN_C_BEGIN ();

const t8_element_t *
t8_element_array_index_locidx (const t8_element_array_t *element_array, const t8_locidx_t index);

const t8_element_t *
t8_element_array_index_int (const t8_element_array_t *element_array, const int index);

t8_element_t *
t8_element_array_index_locidx_mutable (t8_element_array_t *element_array, const t8_locidx_t index);

t8_element_t *
t8_element_array_index_int_mutable (t8_element_array_t *element_array, const int index);

const t8_scheme_c *
t8_element_array_get_scheme (const t8_element_array_t *element_array);

t8_eclass_t
t8_element_array_get_tree_class (const t8_element_array_t *element_array);

size_t
t8_element_array_get_count (const t8_element_array_t *element_array);

const t8_element_t *
t8_element_array_get_data (const t8_element_array_t *element_array);

t8_element_t *
t8_element_array_get_data_mutable (t8_element_array_t *element_array);

T8_EXTERN_C_END ();
