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

/** \file t8_time_element_calls.cxx
 * Benchmark of the calls on elements: the type-erased functions of \ref t8_scheme against the members of
 * \ref t8_typed_element.
 *
 * For each of six cases (a collection, an eclass and a uniform level, with 16k to 32k leaves) the benchmark sweeps
 * over the leaves of a tree and makes eight calls per leaf: the level and the child id of the leaf, its parent, a
 * sibling (the child of the parent with the next child id), the equality of the leaf and the sibling, the linear id
 * of the sibling, the nearest common ancestor of the leaf and the next leaf, and its level. Every variant does the
 * same work and computes a checksum of the results, which has to be equal for all variants.
 *
 * The cases and the idea of the comparison follow the prototype benchmark of ELEMENT_UPDATE_TEMPLATED.md, which was
 * written by the developers of t8code; this file is a new implementation.
 *
 * After the sweeps, the benchmark compares the batch MPI functions on sc_MPI_COMM_SELF, for all leaves at once, per
 * element: the type-erased pack and unpack of the scheme (with the pointer array built once) against the typed batch
 * members. The unpack is timed in three ways, because the typed member fills its outputs with the root and the erased
 * function writes into outputs that exist already:
 * - unpack: erased unpack into outputs that were created once, against the typed member MPI_Unpack, which fills the
 *   whole span with the root on every call (its contract);
 * - unpack without fill (variant A): the same erased unpack against the unpack of the eclass scheme in chunks of 64
 *   elements without the fill, into outputs that were filled once before the timing loop. It is what the member does
 *   after its fill. The typed member itself is not changed;
 * - cycle (variant B): the cost of a complete cycle with the creation of the outputs. Erased: a pointer array,
 *   t8_scheme::element_new of n elements (a pool allocation and element_init per element, as a caller of today does),
 *   element_MPI_Unpack and element_destroy. Typed: construction of a std::vector of n roots and MPI_Unpack. The creation
 *   alone (the same without the unpack) is reported as well.
 * The packed bytes and the unpacked elements of all variants must be equal.
 *
 * Run it pinned to a core on a machine that is not busy, with a release build, for example
 * `taskset -c 3 ./t8_time_element_calls`.
 */

#include <t8.h>
#include <sc_options.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_scheme_helpers.hxx>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <span>
#include <vector>

/** The number of scheme calls per leaf in every sweep. */
static constexpr int num_calls_per_leaf = 8;

/** A sink for results that the compiler must not remove. */
static volatile std::uint64_t benchmark_sink;

/** Hide a value from the optimizer: It is stored into a volatile variable and read from it again, so that the compiler
 * cannot propagate the value into the sweeps.
 * \tparam T The type of the value.
 * \param [in] value The value.
 * \return The same value.
 */
template <typename T>
static inline T
opaque (const T &value)
{
  volatile T hidden = value;
  return hidden;
}

/** Combine the checksum so far with the results of one leaf.
 * \param [in] checksum The checksum so far.
 * \param [in] level    The level of the leaf.
 * \param [in] child_id The child id of the leaf.
 * \param [in] equal    The result of the equality of the leaf and its sibling.
 * \param [in] id       The linear id of the sibling.
 * \param [in] nca_level The level of the nearest common ancestor of the leaf and the next leaf.
 * \return The new checksum.
 */
static inline std::uint64_t
combine_checksum (const std::uint64_t checksum, const int level, const int child_id, const bool equal,
                  const t8_linearidx_t id, const int nca_level)
{
  const std::uint64_t contribution = static_cast<std::uint64_t> (level) + 7 * static_cast<std::uint64_t> (child_id)
                                     + 13 * (equal ? 1 : 0) + 17 * static_cast<std::uint64_t> (id)
                                     + 19 * static_cast<std::uint64_t> (nca_level);
  return checksum * 1000003 + contribution;
}

/** One benchmark case: the elements of one eclass of one collection at a uniform level. */
struct benchmark_case
{
  const char *name;       /**< The name of the case. */
  std::size_t collection; /**< The index of the collection in \ref t8_scheme_collections. */
  t8_eclass_t eclass;     /**< The eclass. */
  int level;              /**< The uniform level before the level delta is added. */
};

/** The variants of the sweeps. */
enum variant {
  V0_ERASED,  /**< The type-erased functions of the scheme: one dispatch on the variant per call. */
  V1_CALL,    /**< One visit per call, which forwards the handles to the eclass scheme. */
  V2_TREE,    /**< One visit for the whole tree, typed members inside. */
  V3_ELEMENT, /**< One visit per leaf, typed members inside. */
  V4_ADAPTER, /**< One visit per call, which loads the inputs into typed elements and stores the outputs. */
  NUM_VARIANTS
};

/** The names of the variants, for the table. */
static const char *const variant_names[NUM_VARIANTS]
  = { "V0 erased", "V1 visit/call", "V2 visit/tree", "V3 visit/leaf", "V4 load+store" };

/** Create the scheme of a collection by t8_scheme_new.
 * \param [in] collection The index of the collection.
 * \return The new scheme.
 */
static const t8_scheme *
new_scheme (const std::size_t collection)
{
  switch (collection) {
  case 0:
    return t8_scheme_new<t8_default_collection> ();
  case 1:
    return t8_scheme_new<t8_standalone_collection> ();
  default:
    return t8_scheme_new<t8_subelement_collection> ();
  }
}

/** The calls of the sweep through the type-erased functions of a scheme (V0). */
struct erased_calls
{
  const t8_scheme *scheme; /**< The scheme. */
  t8_eclass_t eclass;      /**< The eclass of the elements. */

  /** \return The level of \a element. \param [in] element The element. */
  int
  get_level (const t8_element_t *element) const
  {
    return scheme->element_get_level (eclass, element);
  }

  /** \return The child id of \a element. \param [in] element The element. */
  int
  get_child_id (const t8_element_t *element) const
  {
    return scheme->element_get_child_id (eclass, element);
  }

  /** Write the parent of \a element into \a parent.
   * \param [in] element The element.
   * \param [out] parent The parent.
   */
  void
  get_parent (const t8_element_t *element, t8_element_t *parent) const
  {
    scheme->element_get_parent (eclass, element, parent);
  }

  /** Write a child of \a element into \a child.
   * \param [in] element The element.
   * \param [in] child_id The child id.
   * \param [out] child The child.
   */
  void
  get_child (const t8_element_t *element, const int child_id, t8_element_t *child) const
  {
    scheme->element_get_child (eclass, element, child_id, child);
  }

  /** \return True if the elements are equal. \param [in] a The first element. \param [in] b The second element. */
  bool
  is_equal (const t8_element_t *a, const t8_element_t *b) const
  {
    return scheme->element_is_equal (eclass, a, b);
  }

  /** \return The linear id of \a element at \a level. \param [in] element The element. \param [in] level The level. */
  t8_linearidx_t
  get_linear_id (const t8_element_t *element, const int level) const
  {
    return scheme->element_get_linear_id (eclass, element, level);
  }

  /** Write the nearest common ancestor of two elements into \a nca.
   * \param [in] a The first element.
   * \param [in] b The second element.
   * \param [out] nca The nearest common ancestor.
   */
  void
  get_nca (const t8_element_t *a, const t8_element_t *b, t8_element_t *nca) const
  {
    scheme->element_get_nca (eclass, a, b, nca);
  }
};

/** The calls of the sweep through one visit per call, which forwards the type-erased elements to the eclass scheme of
 * the visited typed element without copies (V1). The results are converted to one type, since a visitor has to return
 * the same type for all pairs. */
struct visit_forward_calls
{
  const t8_scheme *scheme; /**< The scheme, created by t8_scheme_new. */
  t8_eclass_t eclass;      /**< The eclass of the elements. */

  /** \return The level of \a element. \param [in] element The element. */
  int
  get_level (const t8_element_t *element) const
  {
    return scheme->visit (eclass, [element] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      return static_cast<int> (eclass_scheme {}.element_get_level (element));
    });
  }

  /** \return The child id of \a element. \param [in] element The element. */
  int
  get_child_id (const t8_element_t *element) const
  {
    return scheme->visit (eclass, [element] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      return static_cast<int> (eclass_scheme {}.element_get_child_id (element));
    });
  }

  /** Write the parent of \a element into \a parent.
   * \param [in] element The element.
   * \param [out] parent The parent.
   */
  void
  get_parent (const t8_element_t *element, t8_element_t *parent) const
  {
    scheme->visit (eclass, [element, parent] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      eclass_scheme {}.element_get_parent (element, parent);
    });
  }

  /** Write a child of \a element into \a child.
   * \param [in] element The element.
   * \param [in] child_id The child id.
   * \param [out] child The child.
   */
  void
  get_child (const t8_element_t *element, const int child_id, t8_element_t *child) const
  {
    scheme->visit (eclass, [element, child_id, child] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      eclass_scheme {}.element_get_child (element, child_id, child);
    });
  }

  /** \return True if the elements are equal. \param [in] a The first element. \param [in] b The second element. */
  bool
  is_equal (const t8_element_t *a, const t8_element_t *b) const
  {
    return scheme->visit (eclass, [a, b] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      return static_cast<bool> (eclass_scheme {}.element_is_equal (a, b));
    });
  }

  /** \return The linear id of \a element at \a level. \param [in] element The element. \param [in] level The level. */
  t8_linearidx_t
  get_linear_id (const t8_element_t *element, const int level) const
  {
    return scheme->visit (eclass, [element, level] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      return static_cast<t8_linearidx_t> (eclass_scheme {}.element_get_linear_id (element, level));
    });
  }

  /** Write the nearest common ancestor of two elements into \a nca.
   * \param [in] a The first element.
   * \param [in] b The second element.
   * \param [out] nca The nearest common ancestor.
   */
  void
  get_nca (const t8_element_t *a, const t8_element_t *b, t8_element_t *nca) const
  {
    scheme->visit (eclass, [a, b, nca] (auto type) {
      using eclass_scheme = typename decltype (type)::type::eclass_scheme_type;
      eclass_scheme {}.element_get_nca (a, b, nca);
    });
  }
};

/** The calls of the sweep through one visit per call, which loads the inputs into typed elements, calls the typed member
 * and stores the output back into the type-erased element (V4). This is an adapter between the type-erased and the
 * typed interface. */
struct visit_adapter_calls
{
  const t8_scheme *scheme; /**< The scheme, created by t8_scheme_new. */
  t8_eclass_t eclass;      /**< The eclass of the elements. */

  /** \return The level of \a element. \param [in] element The element. */
  int
  get_level (const t8_element_t *element) const
  {
    return scheme->visit (eclass, [element] (auto type) {
      using typed_element = typename decltype (type)::type;
      return static_cast<int> (t8_element_load<typed_element> (element).get_level ());
    });
  }

  /** \return The child id of \a element. \param [in] element The element. */
  int
  get_child_id (const t8_element_t *element) const
  {
    return scheme->visit (eclass, [element] (auto type) {
      using typed_element = typename decltype (type)::type;
      return static_cast<int> (t8_element_load<typed_element> (element).get_child_id ());
    });
  }

  /** Write the parent of \a element into \a parent.
   * \param [in] element The element.
   * \param [out] parent The parent.
   */
  void
  get_parent (const t8_element_t *element, t8_element_t *parent) const
  {
    scheme->visit (eclass, [element, parent] (auto type) {
      using typed_element = typename decltype (type)::type;
      t8_element_store (parent, t8_element_load<typed_element> (element).get_parent ());
    });
  }

  /** Write a child of \a element into \a child.
   * \param [in] element The element.
   * \param [in] child_id The child id.
   * \param [out] child The child.
   */
  void
  get_child (const t8_element_t *element, const int child_id, t8_element_t *child) const
  {
    scheme->visit (eclass, [element, child_id, child] (auto type) {
      using typed_element = typename decltype (type)::type;
      t8_element_store (child, t8_element_load<typed_element> (element).get_child (child_id));
    });
  }

  /** \return True if the elements are equal. \param [in] a The first element. \param [in] b The second element. */
  bool
  is_equal (const t8_element_t *a, const t8_element_t *b) const
  {
    return scheme->visit (eclass, [a, b] (auto type) {
      using typed_element = typename decltype (type)::type;
      return static_cast<bool> (t8_element_load<typed_element> (a).is_equal (t8_element_load<typed_element> (b)));
    });
  }

  /** \return The linear id of \a element at \a level. \param [in] element The element. \param [in] level The level. */
  t8_linearidx_t
  get_linear_id (const t8_element_t *element, const int level) const
  {
    return scheme->visit (eclass, [element, level] (auto type) {
      using typed_element = typename decltype (type)::type;
      return static_cast<t8_linearidx_t> (t8_element_load<typed_element> (element).get_linear_id (level));
    });
  }

  /** Write the nearest common ancestor of two elements into \a nca.
   * \param [in] a The first element.
   * \param [in] b The second element.
   * \param [out] nca The nearest common ancestor.
   */
  void
  get_nca (const t8_element_t *a, const t8_element_t *b, t8_element_t *nca) const
  {
    scheme->visit (eclass, [a, b, nca] (auto type) {
      using typed_element = typename decltype (type)::type;
      t8_element_store (nca, t8_element_load<typed_element> (a).get_nca (t8_element_load<typed_element> (b)));
    });
  }
};

/** Sweep over the leaves with the eight calls per leaf through a set of calls on type-erased elements. The temporaries
 * are element buffers.
 * \tparam TElement The typed element, which holds the leaves.
 * \tparam TCalls   The calls, such as \ref erased_calls.
 * \param [in] calls  The calls.
 * \param [in] leaves The leaves.
 * \param [in] num_leaves The number of leaves.
 * \param [in] mask   The number of children of the parent minus one, to compute the id of the sibling.
 * \return The checksum of the results.
 */
template <typename TElement, typename TCalls>
static std::uint64_t
sweep_calls (const TCalls &calls, const TElement *leaves, const std::size_t num_leaves, const int mask)
{
  std::array<t8_element_buffer, 3> buffers;
  t8_element_t *parent = t8_element_buffer_get (buffers[0]);
  t8_element_t *sibling = t8_element_buffer_get (buffers[1]);
  t8_element_t *nca = t8_element_buffer_get (buffers[2]);
  std::uint64_t checksum = 0;
  for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
    const t8_element_t *leaf = leaves[ileaf].handle ();
    const t8_element_t *next = leaves[ileaf + 1 == num_leaves ? 0 : ileaf + 1].handle ();
    const int level = calls.get_level (leaf);
    const int child_id = calls.get_child_id (leaf);
    calls.get_parent (leaf, parent);
    calls.get_child (parent, (child_id + 1) & mask, sibling);
    const bool equal = calls.is_equal (leaf, sibling);
    const t8_linearidx_t id = calls.get_linear_id (sibling, level);
    calls.get_nca (leaf, next, nca);
    const int nca_level = calls.get_level (nca);
    checksum = combine_checksum (checksum, level, child_id, equal, id, nca_level);
  }
  return checksum;
}

/** The contribution of one leaf to the checksum, computed with the typed members.
 * \tparam TElement The typed element.
 * \param [in] leaf The leaf.
 * \param [in] next The next leaf.
 * \param [in] mask The number of children of the parent minus one.
 * \param [in] checksum The checksum so far.
 * \return The new checksum.
 */
template <typename TElement>
static inline std::uint64_t
typed_leaf_checksum (const TElement &leaf, const TElement &next, const int mask, const std::uint64_t checksum)
{
  const int level = leaf.get_level ();
  const int child_id = leaf.get_child_id ();
  const TElement parent = leaf.get_parent ();
  const TElement sibling = parent.get_child ((child_id + 1) & mask);
  const bool equal = leaf.is_equal (sibling);
  const t8_linearidx_t id = sibling.get_linear_id (level);
  const TElement nca = leaf.get_nca (next);
  return combine_checksum (checksum, level, child_id, equal, id, nca.get_level ());
}

/** Sweep over the leaves with the typed members (V2).
 * \tparam TElement The typed element.
 * \param [in] leaves The leaves.
 * \param [in] num_leaves The number of leaves.
 * \param [in] mask The number of children of the parent minus one.
 * \return The checksum of the results.
 */
template <typename TElement>
static std::uint64_t
sweep_typed (const TElement *leaves, const std::size_t num_leaves, const int mask)
{
  std::uint64_t checksum = 0;
  for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
    checksum = typed_leaf_checksum (leaves[ileaf], leaves[ileaf + 1 == num_leaves ? 0 : ileaf + 1], mask, checksum);
  }
  return checksum;
}

/** Sweep over the leaves with one visit of the scheme for the whole tree and the typed members inside (V2). The
 * leaves are passed as a void pointer, since the typed element is only known inside the visit.
 * \param [in] scheme The scheme.
 * \param [in] eclass The eclass of the leaves.
 * \param [in] leaves The leaves, an array of the typed element of the eclass of the scheme.
 * \param [in] num_leaves The number of leaves.
 * \param [in] mask The number of children of the parent minus one.
 * \return The checksum of the results.
 */
static std::uint64_t
sweep_visit_per_tree (const t8_scheme *scheme, const t8_eclass_t eclass, const void *leaves,
                      const std::size_t num_leaves, const int mask)
{
  return scheme->visit (eclass, [&] (auto type) -> std::uint64_t {
    using typed_element = typename decltype (type)::type;
    return sweep_typed<typed_element> (static_cast<const typed_element *> (leaves), num_leaves, mask);
  });
}

/** Sweep over the leaves with one visit of the scheme for every leaf and the typed members inside (V3).
 * \param [in] scheme The scheme.
 * \param [in] eclass The eclass of the leaves.
 * \param [in] leaves The leaves, an array of the typed element of the eclass of the scheme.
 * \param [in] num_leaves The number of leaves.
 * \param [in] mask The number of children of the parent minus one.
 * \return The checksum of the results.
 */
static std::uint64_t
sweep_visit_per_leaf (const t8_scheme *scheme, const t8_eclass_t eclass, const void *leaves,
                      const std::size_t num_leaves, const int mask)
{
  std::uint64_t checksum = 0;
  for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
    const std::size_t inext = ileaf + 1 == num_leaves ? 0 : ileaf + 1;
    checksum = scheme->visit (eclass, [&] (auto type) -> std::uint64_t {
      using typed_element = typename decltype (type)::type;
      const typed_element *typed_leaves = static_cast<const typed_element *> (leaves);
      return typed_leaf_checksum (typed_leaves[ileaf], typed_leaves[inext], mask, checksum);
    });
  }
  return checksum;
}

/** The results of the batch MPI case: the best time per element and whether the results agree. */
struct mpi_result
{
  double erased_pack_ns = 0;         /**< The minimal time per element of the type-erased pack in ns. */
  double typed_pack_ns = 0;          /**< The minimal time per element of the typed batch pack in ns. */
  double erased_unpack_ns = 0;       /**< The type-erased unpack into existing outputs in ns. */
  double typed_unpack_ns = 0;        /**< The typed member MPI_Unpack, which fills with the root in ns. */
  double typed_unpack_nofill_ns = 0; /**< Variant A: the unpack of the eclass scheme without the fill in ns. */
  double erased_cycle_ns = 0;        /**< Variant B: element_new, unpack and element_destroy in ns. */
  double typed_cycle_ns = 0;         /**< Variant B: vector of roots and MPI_Unpack in ns. */
  double erased_create_ns = 0;       /**< The creation alone: element_new and element_destroy in ns. */
  double typed_create_ns = 0;        /**< The creation alone: the vector of roots in ns. */
  bool equal = false;                /**< True if the packed bytes and the unpacked elements agree. */
};

/** The results of a case: the best time per leaf and the checksum of every variant. */
struct case_result
{
  std::size_t num_leaves = 0;                           /**< The number of leaves of the case. */
  std::array<double, NUM_VARIANTS> best_ns_per_leaf {}; /**< The minimal time per leaf in ns. */
  std::array<std::uint64_t, NUM_VARIANTS> checksum {};  /**< The checksum of the variant. */
  mpi_result mpi;                                       /**< The results of the batch MPI case. */
};

/** Measure the time per leaf of a sweep. A first call gives the checksum and an estimate of the time, then the sweep
 * is repeated for about 10 ms.
 * \tparam TSweep The type of the sweep, a callable that returns the checksum.
 * \param [in] sweep The sweep.
 * \param [in] num_leaves The number of leaves of a sweep.
 * \param [out] checksum The checksum of the sweep.
 * \return The time per leaf in ns.
 */
template <typename TSweep>
static double
time_ns_per_leaf (TSweep &&sweep, const std::size_t num_leaves, std::uint64_t &checksum)
{
  using clock = std::chrono::steady_clock;
  const auto start_single = clock::now ();
  checksum = sweep ();
  const double single = std::chrono::duration<double> (clock::now () - start_single).count ();
  const int num_sweeps = std::max (1, static_cast<int> (0.010 / std::max (single, 1e-6)));
  const auto start = clock::now ();
  for (int isweep = 0; isweep < num_sweeps; ++isweep) {
    benchmark_sink = sweep ();
  }
  const double duration = std::chrono::duration<double> (clock::now () - start).count ();
  return duration / (static_cast<double> (num_sweeps) * static_cast<double> (num_leaves)) * 1e9;
}

/** The unpack of the typed member without its fill: the same chunks of 64 elements and the same pointer array on the
 * stack, but the elements are not set to the root first. The outputs have to be elements already (variant A of the
 * batch MPI case).
 * \tparam TElement The typed element.
 * \param [in] recvbuf The buffer that holds the packed elements.
 * \param [in] buffer_size The size of the buffer in bytes.
 * \param [in,out] position The position in the buffer.
 * \param [in,out] elements The elements to unpack into.
 * \param [in] comm The communicator.
 */
template <typename TElement>
static void
unpack_without_fill (void *recvbuf, const int buffer_size, int *position, const std::span<TElement> elements,
                     sc_MPI_Comm comm)
{
  std::array<t8_element_t *, TElement::mpi_chunk_size> pointers;
  for (std::size_t offset = 0; offset < elements.size (); offset += TElement::mpi_chunk_size) {
    const std::size_t count = std::min (TElement::mpi_chunk_size, elements.size () - offset);
    for (std::size_t ielement = 0; ielement < count; ++ielement) {
      pointers[ielement] = elements[offset + ielement].handle ();
    }
    typename TElement::eclass_scheme_type {}.element_MPI_Unpack (recvbuf, buffer_size, position, pointers.data (),
                                                                 static_cast<unsigned int> (count), comm);
  }
}

/** Run the batch MPI case for a typed element: Pack and unpack all leaves with the type-erased functions of the scheme,
 * with a pointer array that is built once outside the timed loop (the best case of today), and with the typed batch
 * functions, on the communicator sc_MPI_COMM_SELF. The unpack is timed as described in the file documentation (with the
 * fill of the member, without it, and as a cycle with the creation of the outputs). The packed bytes and the unpacked
 * elements must agree.
 * \tparam TElement The typed element.
 * \param [in] scheme The scheme.
 * \param [in] leaves The leaves.
 * \param [in] repetitions The number of repetitions.
 * \param [out] result The results.
 */
template <typename TElement>
static void
run_mpi_case (const t8_scheme *scheme, const std::vector<TElement> &leaves, const int repetitions, mpi_result &result)
{
  const t8_eclass_t eclass = TElement::eclass;
  const std::size_t num_leaves = leaves.size ();
  const sc_MPI_Comm comm = sc_MPI_COMM_SELF;
  const int size = TElement::MPI_Pack_size (num_leaves, comm);
  std::vector<unsigned char> erased_buffer (size);
  std::vector<unsigned char> typed_buffer (size);

  /* The pointer arrays of the type-erased functions are built once. */
  std::vector<t8_element_t *> leaf_pointers (num_leaves);
  std::vector<TElement> erased_out (num_leaves, TElement::root ());
  std::vector<TElement> typed_out (num_leaves, TElement::root ());
  std::vector<TElement> nofill_out (num_leaves, TElement::root ()); /* Filled once, before the timing loop. */
  std::vector<t8_element_t *> out_pointers (num_leaves);
  for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
    leaf_pointers[ileaf] = const_cast<t8_element_t *> (leaves[ileaf].handle ());
    out_pointers[ileaf] = erased_out[ileaf].handle ();
  }

  /* One cycle of variant B, erased: the pointer array, the creation by element_new, the unpack and element_destroy.
   * The pointer array is part of the cycle, since element_new needs one. */
  const unsigned int count = static_cast<unsigned int> (num_leaves);
  auto erased_cycle = [&] (std::vector<t8_element_t *> *keep) {
    std::vector<t8_element_t *> created (num_leaves);
    scheme->element_new (eclass, static_cast<int> (num_leaves), created.data ());
    int position = 0;
    scheme->element_MPI_Unpack (eclass, erased_buffer.data (), size, &position, created.data (), count, comm);
    if (keep != nullptr) {
      /* The check run: Compare with the leaves before the elements are destroyed. */
      for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
        keep->push_back (created[ileaf]);
      }
      return static_cast<std::uint64_t> (position);
    }
    scheme->element_destroy (eclass, static_cast<int> (num_leaves), created.data ());
    return static_cast<std::uint64_t> (position);
  };

  result.erased_pack_ns = result.typed_pack_ns = result.erased_unpack_ns = result.typed_unpack_ns = 1e300;
  result.typed_unpack_nofill_ns = result.erased_cycle_ns = result.typed_cycle_ns = 1e300;
  result.erased_create_ns = result.typed_create_ns = 1e300;
  int erased_position = 0;
  int typed_position = 0;
  std::uint64_t unused = 0;
  for (int irepetition = 0; irepetition < repetitions; ++irepetition) {
    result.erased_pack_ns
      = std::min (result.erased_pack_ns, time_ns_per_leaf (
                                           [&] {
                                             erased_position = 0;
                                             scheme->element_MPI_Pack (
                                               eclass, leaf_pointers.data (), static_cast<unsigned int> (num_leaves),
                                               erased_buffer.data (), size, &erased_position, comm);
                                             return static_cast<std::uint64_t> (erased_position);
                                           },
                                           num_leaves, unused));
    result.typed_pack_ns = std::min (result.typed_pack_ns, time_ns_per_leaf (
                                                             [&] {
                                                               typed_position = 0;
                                                               TElement::MPI_Pack (leaves, typed_buffer.data (), size,
                                                                                   &typed_position, comm);
                                                               return static_cast<std::uint64_t> (typed_position);
                                                             },
                                                             num_leaves, unused));
    result.erased_unpack_ns
      = std::min (result.erased_unpack_ns, time_ns_per_leaf (
                                             [&] {
                                               int position = 0;
                                               scheme->element_MPI_Unpack (
                                                 eclass, erased_buffer.data (), size, &position, out_pointers.data (),
                                                 static_cast<unsigned int> (num_leaves), comm);
                                               return static_cast<std::uint64_t> (position);
                                             },
                                             num_leaves, unused));
    result.typed_unpack_ns = std::min (result.typed_unpack_ns, time_ns_per_leaf (
                                                                 [&] {
                                                                   int position = 0;
                                                                   TElement::MPI_Unpack (typed_buffer.data (), size,
                                                                                         &position, typed_out, comm);
                                                                   return static_cast<std::uint64_t> (position);
                                                                 },
                                                                 num_leaves, unused));
    /* Variant A: the unpack of the eclass scheme without the fill, into the outputs that were filled once. */
    result.typed_unpack_nofill_ns
      = std::min (result.typed_unpack_nofill_ns, time_ns_per_leaf (
                                                   [&] {
                                                     int position = 0;
                                                     unpack_without_fill<TElement> (typed_buffer.data (), size,
                                                                                    &position, nofill_out, comm);
                                                     return static_cast<std::uint64_t> (position);
                                                   },
                                                   num_leaves, unused));
    /* Variant B: the complete cycles. */
    result.erased_cycle_ns = std::min (result.erased_cycle_ns,
                                       time_ns_per_leaf ([&] { return erased_cycle (nullptr); }, num_leaves, unused));
    result.typed_cycle_ns = std::min (result.typed_cycle_ns,
                                      time_ns_per_leaf (
                                        [&] {
                                          std::vector<TElement> created (num_leaves, TElement::root ());
                                          int position = 0;
                                          TElement::MPI_Unpack (typed_buffer.data (), size, &position, created, comm);
                                          return static_cast<std::uint64_t> (position);
                                        },
                                        num_leaves, unused));
    /* The creation alone. The address of the created elements escapes into the sink, so that it is not removed. */
    result.erased_create_ns = std::min (
      result.erased_create_ns, time_ns_per_leaf (
                                 [&] {
                                   std::vector<t8_element_t *> created (num_leaves);
                                   scheme->element_new (eclass, static_cast<int> (num_leaves), created.data ());
                                   const std::uint64_t address = reinterpret_cast<std::uintptr_t> (created[0]);
                                   scheme->element_destroy (eclass, static_cast<int> (num_leaves), created.data ());
                                   return address;
                                 },
                                 num_leaves, unused));
    result.typed_create_ns
      = std::min (result.typed_create_ns,
                  time_ns_per_leaf (
                    [&] {
                      std::vector<TElement> created (num_leaves, TElement::root ());
                      return static_cast<std::uint64_t> (reinterpret_cast<std::uintptr_t> (created.data ()));
                    },
                    num_leaves, unused));
  }

  /* The checks: The packed bytes and all unpacked elements are equal to the leaves, also those of variant A and of
   * a cycle of variant B (the erased cycle once more, with the elements kept for the comparison). */
  result.equal = erased_position == typed_position
                 && std::memcmp (erased_buffer.data (), typed_buffer.data (), erased_position) == 0;
  int position = 0;
  unpack_without_fill<TElement> (typed_buffer.data (), size, &position, std::span<TElement> (nofill_out), comm);
  std::vector<TElement> cycle_out (num_leaves, TElement::root ());
  position = 0;
  TElement::MPI_Unpack (typed_buffer.data (), size, &position, cycle_out, comm);
  std::vector<t8_element_t *> kept;
  erased_cycle (&kept);
  for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
    result.equal = result.equal && erased_out[ileaf].is_equal (leaves[ileaf])
                   && typed_out[ileaf].is_equal (leaves[ileaf]) && nofill_out[ileaf].is_equal (leaves[ileaf])
                   && cycle_out[ileaf].is_equal (leaves[ileaf])
                   && scheme->element_is_equal (eclass, kept[ileaf], leaves[ileaf].handle ());
  }
  scheme->element_destroy (eclass, static_cast<int> (num_leaves), kept.data ());
}

/** Run one case for a typed element: Build the leaves, run all variants interleaved for the repetitions and keep the
 * minimal time of each.
 * \tparam TElement The typed element of the case.
 * \param [in] scheme The scheme of the collection, created by t8_scheme_new.
 * \param [in] level  The uniform level of the leaves.
 * \param [in] repetitions The number of repetitions.
 * \param [out] result The results.
 */
template <typename TElement>
static void
run_case (const t8_scheme *scheme, const int level, const int repetitions, case_result &result)
{
  const t8_eclass_t eclass = TElement::eclass;
  const std::size_t num_leaves = scheme->element_count_leaves (eclass, TElement::root ().handle (), level);
  std::vector<TElement> leaves;
  leaves.reserve (num_leaves);
  for (std::size_t ileaf = 0; ileaf < num_leaves; ++ileaf) {
    leaves.push_back (TElement::from_linear_id (level, static_cast<t8_linearidx_t> (ileaf)));
  }
  const int mask = leaves[0].get_parent ().get_num_children () - 1;
  const erased_calls erased { scheme, eclass };
  const visit_forward_calls forwarded { scheme, eclass };
  const visit_adapter_calls adapted { scheme, eclass };
  const TElement *volatile leaves_pointer = leaves.data ();

  result.num_leaves = num_leaves;
  result.best_ns_per_leaf.fill (1e300);
  auto measure = [&] (const variant ivariant, auto &&sweep) {
    std::uint64_t checksum = 0;
    const double ns = time_ns_per_leaf (sweep, num_leaves, checksum);
    result.best_ns_per_leaf[ivariant] = std::min (result.best_ns_per_leaf[ivariant], ns);
    result.checksum[ivariant] = checksum;
  };
  for (int irepetition = 0; irepetition < repetitions; ++irepetition) {
    /* The variants are interleaved, so that a drift of the machine hits all of them. */
    measure (V0_ERASED, [&] { return sweep_calls<TElement> (erased, leaves_pointer, num_leaves, opaque (mask)); });
    measure (V1_CALL, [&] { return sweep_calls<TElement> (forwarded, leaves_pointer, num_leaves, opaque (mask)); });
    measure (V2_TREE,
             [&] { return sweep_visit_per_tree (scheme, opaque (eclass), leaves_pointer, num_leaves, opaque (mask)); });
    measure (V3_ELEMENT,
             [&] { return sweep_visit_per_leaf (scheme, opaque (eclass), leaves_pointer, num_leaves, opaque (mask)); });
    measure (V4_ADAPTER, [&] { return sweep_calls<TElement> (adapted, leaves_pointer, num_leaves, opaque (mask)); });
  }
  run_mpi_case<TElement> (scheme, leaves, repetitions, result.mpi);
}

/** Run one case: The sweeps run inside a visit of the scheme, which provides the typed element.
 * \param [in] scheme The scheme of the collection.
 * \param [in] bc The case.
 * \param [in] level The uniform level of the leaves.
 * \param [in] repetitions The number of repetitions.
 * \param [out] result The results.
 */
static void
run_case_in_visit (const t8_scheme *scheme, const benchmark_case &bc, const int level, const int repetitions,
                   case_result &result)
{
  scheme->visit (bc.eclass, [&] (auto type) {
    using typed_element = typename decltype (type)::type;
    run_case<typed_element> (scheme, level, repetitions, result);
    return 0;
  });
}

/** Run all cases and print the table.
 * \param [in] level_delta The level that is added to the level of every case.
 * \param [in] repetitions The number of repetitions.
 * \return 0 if the checksums of all variants agree in all cases, 1 otherwise.
 */
static int
run_benchmark (const int level_delta, const int repetitions)
{
  const std::array<benchmark_case, 6> cases = { { { "default quad", 0, T8_ECLASS_QUAD, 7 },
                                                  { "default tri", 0, T8_ECLASS_TRIANGLE, 7 },
                                                  { "default hex", 0, T8_ECLASS_HEX, 5 },
                                                  { "standalone quad", 1, T8_ECLASS_QUAD, 7 },
                                                  { "standalone hex", 1, T8_ECLASS_HEX, 5 },
                                                  { "subelement quad", 2, T8_ECLASS_QUAD, 7 } } };
  std::printf ("t8_time_element_calls: level delta %d, %d repetitions (minimum), %d scheme calls per leaf\n",
               level_delta, repetitions, num_calls_per_leaf);
  std::printf ("%-16s %8s |", "case", "leaves");
  for (int ivariant = 0; ivariant < NUM_VARIANTS; ++ivariant) {
    std::printf (" %-18s", variant_names[ivariant]);
  }
  std::printf ("| check\n");

  struct mpi_line
  {
    const char *name;
    mpi_result mpi;
  };
  std::vector<mpi_line> mpi_lines;
  bool all_equal = true;
  for (const benchmark_case &bc : cases) {
    const t8_scheme *scheme = new_scheme (bc.collection);
    case_result result;
    run_case_in_visit (scheme, bc, bc.level + level_delta, repetitions, result);
    scheme->unref ();
    mpi_lines.push_back ({ bc.name, result.mpi });

    bool equal = true;
    for (int ivariant = 1; ivariant < NUM_VARIANTS; ++ivariant) {
      equal = equal && result.checksum[ivariant] == result.checksum[V0_ERASED];
    }
    all_equal = all_equal && equal && result.mpi.equal;
    std::printf ("%-16s %8zu |", bc.name, result.num_leaves);
    for (int ivariant = 0; ivariant < NUM_VARIANTS; ++ivariant) {
      std::printf (" %7.1f (%5.2f)   ", result.best_ns_per_leaf[ivariant],
                   result.best_ns_per_leaf[ivariant] / result.best_ns_per_leaf[V0_ERASED]);
    }
    std::printf ("| %s\n", equal ? "equal" : "CHECKSUMS DIFFER");
  }
  std::printf ("(columns: ns per leaf and the ratio to V0 in brackets, lower is faster)\n");
  std::printf ("batch MPI on sc_MPI_COMM_SELF, ns per element: ratio typed / erased (erased ns / typed ns)\n");
  std::printf ("%-16s | %-24s | %-24s | %-24s | check\n", "case", "pack", "unpack (member, fill)",
               "unpack A (no fill)");
  for (const mpi_line &line : mpi_lines) {
    const mpi_result &m = line.mpi;
    std::printf ("%-16s | %5.2f (%6.1f / %6.1f)  | %5.2f (%6.1f / %6.1f)  | %5.2f (%6.1f / %6.1f)  | %s\n", line.name,
                 m.typed_pack_ns / m.erased_pack_ns, m.erased_pack_ns, m.typed_pack_ns,
                 m.typed_unpack_ns / m.erased_unpack_ns, m.erased_unpack_ns, m.typed_unpack_ns,
                 m.typed_unpack_nofill_ns / m.erased_unpack_ns, m.erased_unpack_ns, m.typed_unpack_nofill_ns,
                 m.equal ? "equal" : "BYTES DIFFER");
  }
  std::printf ("unpack with creation of the outputs: ratio typed / erased (erased ns / typed ns)\n");
  std::printf ("%-16s | %-24s | %-24s\n", "case", "B: cycle (new+unpack+destroy)", "creation alone");
  for (const mpi_line &line : mpi_lines) {
    const mpi_result &m = line.mpi;
    std::printf ("%-16s | %5.2f (%6.1f / %6.1f)  | %5.2f (%6.1f / %6.1f)\n", line.name,
                 m.typed_cycle_ns / m.erased_cycle_ns, m.erased_cycle_ns, m.typed_cycle_ns,
                 m.typed_create_ns / m.erased_create_ns, m.erased_create_ns, m.typed_create_ns);
  }
  return all_equal ? 0 : 1;
}

/** The main function of the benchmark.
 * \param [in] argc The number of arguments.
 * \param [in] argv The arguments.
 * \return 0 on success, 1 if the checksums of the variants differ, 2 on wrong usage.
 */
int
main (int argc, char **argv)
{
  int mpiret = sc_MPI_Init (&argc, &argv);
  SC_CHECK_MPI (mpiret);
  sc_init (sc_MPI_COMM_WORLD, 1, 1, NULL, SC_LP_ESSENTIAL);
  t8_init (SC_LP_ESSENTIAL);

  const int lowest_case_level = 5; /* The lowest level of a case without a level delta: the hexes. */
  int level_delta = 0;
  int repetitions = 11;
  int help = 0;
  sc_options_t *options = sc_options_new (argv[0]);
  sc_options_add_switch (options, 'h', "help", &help, "Display a short help message.");
  sc_options_add_int (options, 'l', "level-delta", &level_delta, 0,
                      "Added to the uniform level of every case (negative: fewer leaves).");
  sc_options_add_int (options, 'r', "repetitions", &repetitions, 11,
                      "Number of repetitions; the minimal time of them is reported.");
  const int parsed = sc_options_parse (t8_get_package_id (), SC_LP_ERROR, options, argc, argv);

  int return_value = 0;
  if (help) {
    sc_options_print_usage (t8_get_package_id (), SC_LP_ERROR, options, NULL);
  }
  else if (parsed < 0 || repetitions < 1 || level_delta + lowest_case_level < 1) {
    /* A level below 1 has no parent of its elements, which the benchmark needs. */
    sc_options_print_usage (t8_get_package_id (), SC_LP_ERROR, options, NULL);
    return_value = 2;
  }
  else {
    return_value = run_benchmark (level_delta, repetitions);
  }
  sc_options_destroy (options);
  sc_finalize ();
  mpiret = sc_MPI_Finalize ();
  SC_CHECK_MPI (mpiret);
  return return_value;
}
