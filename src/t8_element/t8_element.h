/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element classes in parallel.

  Copyright (C) 2015 the developers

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

/** \file t8_element.h
 * This file defines the opaque element structure and provides some
 * constants for element classes.
 */

#ifndef T8_ELEMENT_H
#define T8_ELEMENT_H

#include <t8.h>
#include <t8_eclass/t8_eclass.h>
#include <t8_element/t8_element_shape.h>

/** We want to export the whole implementation to be callable from "C". */
T8_EXTERN_C_BEGIN ();

/** Opaque structure for a generic element, only used as pointer.
 * Implementations are free to cast it to their internal data structure.
 */
typedef struct t8_element t8_element_t;

/** Constants for the element buffer. */
enum {
  T8_ELEMENT_BUFFER_SIZE = 24 /**< Size in bytes of a \ref t8_element_buffer. It is at least the size of the largest
   element of any eclass scheme of t8code (24 bytes today). This is an ABI constant, it is checked at compile time
   against the element types. */
};

/** Raw, suitably aligned memory for one element of any eclass scheme. It can live on the stack and in arrays and
 * is a temporary for the type-erased functions of \ref t8_scheme. Pass a pointer to it as a \ref t8_element_t.
 * The buffer needs no initialization and no destruction. It holds no valid element until a function of the scheme
 * has written one into it, for example set_to_root.
 */
typedef union t8_element_buffer {
  unsigned char bytes[T8_ELEMENT_BUFFER_SIZE]; /**< The memory of the element. */
  void *align_pointer;                         /**< Forces the alignment of a pointer. */
  double align_double;                         /**< Forces the alignment of a double. */
  long long align_long_long;                   /**< Forces the alignment of a long long. */
} t8_element_buffer;

/** This array holds the reference coordinates of each vertex of each element.
 *  It can e.g. be used with the \ref t8_scheme::element_get_reference_coords function.
 *  Usage: t8_element_corner_ref_coords[eclass][vertex][dimension]
 */
extern const double t8_element_corner_ref_coords[T8_ECLASS_COUNT][T8_ECLASS_MAX_CORNERS][3];

/** This array holds the reference coordinates of the centroid of each element.
 *  It can e.g. be used with the \ref t8_scheme::element_get_reference_coords function.
 *  Usage: t8_element_centroid_ref_coords[eclass][dimension]
 */
extern const double t8_element_centroid_ref_coords[T8_ECLASS_COUNT][3];

/** End of code that is callable from "C".*/
T8_EXTERN_C_END ();

#endif /* !T8_ELEMENT_H */
