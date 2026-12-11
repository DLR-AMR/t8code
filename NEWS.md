# Compile-time scheme collections and typed elements
The eclass schemes of a scheme are now known at compile time. This is a preparation for typed elements, which carry the scheme collection and the eclass in their type.

## What has changed?
- The new header `t8_schemes/t8_scheme_collection.hxx` defines the concept `T8EclassScheme` (what a scheme needs to be part of a collection), the class template `t8_scheme_collection<TEclassSchemes...>`, which checks at compile time that it holds one eclass scheme per eclass in the order of the eclasses, and the concept `T8SchemeCollection`. `t8_eclass_scheme_of<TCollection, TEclass>` gives the eclass scheme of a collection for an eclass.
- The three collections of `t8_scheme_new_default ()`, `t8_scheme_new_standalone ()` and `t8_scheme_new_subelement ()` exist as the types `t8_default_collection`, `t8_standalone_collection` and `t8_subelement_collection`. The tuple `t8_scheme_collections` lists the collections that t8code is compiled for. The position of a collection in this list is its collection index.
- `t8_scheme_new<TCollection> ()` creates a scheme from a collection of `t8_scheme_collections`. Such a scheme stores its collection index (`t8_scheme::has_collection_index ()`, `t8_scheme::get_collection_index ()`). It works with the forest and all type-erased `t8_scheme` functions like any other scheme.
- The C header `t8_element.h` has the union `t8_element_buffer` with the constant `T8_ELEMENT_BUFFER_SIZE` (24 bytes): suitably aligned memory for one element of any eclass scheme, that needs no initialization and no destruction. It can be used instead of `t8_scheme::element_new` for temporary elements. `t8_scheme` checks at compile time that every element type fits into it. The C++ helpers `t8_element_buffer_get`, `t8_element_buffer_pointers`, `t8_element_load` and `t8_element_store` in `t8_scheme_helpers.hxx` convert between buffers, element pointers and typed elements. A buffer holds no valid element until a function such as `set_to_root` has written one into it.

- `t8_typed_element<TCollection, TEclass>` (in `t8_scheme_collection.hxx`) is an element of an eclass of a collection as a value: its only data member is the element of the eclass scheme, so it has the same size, alignment and bytes. It is an aggregate and trivially copyable. Its members call the eclass scheme directly, without dispatch: `root ()`, `get_level`, `get_child_id`, `get_num_children`, `get_linear_id`, `from_linear_id`, `is_equal`, `get_parent`, `get_child`, `get_children`, `are_family`, `get_nca` and `handle ()`, which gives the type-erased element for the functions of `t8_scheme` and the C interface.
- `t8_scheme::visit (tree_class, visitor)` calls a visitor with a `std::type_identity<t8_typed_element<TCollection, TEclass>>` for the collection of the scheme and the eclass `tree_class`. The visitor may capture and has to return the same type for all 24 pairs of collection and eclass (`T8ElementVisitor`). `visit` needs the collection index and aborts for schemes without one.

- `t8_typed_element` has one member for every same-eclass function of `t8_scheme`, with the name of the eclass-scheme function without the prefix `element_`: `element_get_parent` is `get_parent`, `element_is_ancestor` is `is_ancestor`, `element_get_face_neighbor_inside` is `get_face_neighbor_inside`. The exceptions are `set_to_root` (the constant `root ()`), `set_linear_id` (`static from_linear_id (level, id)`) and `elements_are_family` (`static are_family (span)`). There is no `copy` member, a typed element is copied by assignment. Functions with several results return an aggregate: `get_face_neighbor_inside` returns a `t8_face_neighbor_result` with the neighbor, its face number and whether it is inside the root tree. Members that write several elements (`get_children`, `get_children_at_face`) take a `std::span` and may be called with this element inside the span. The functions `element_is_valid` and `element_debug_print` are members only in Debug builds. Members forward to the eclass scheme, so a member that the eclass scheme does not implement (for example `get_sibling` of the standalone schemes) aborts as before.

- `t8_typed_element` has the static batch functions `MPI_Pack (span, ...)`, `MPI_Unpack (..., span, ...)` and `MPI_Pack_size (count, comm)`. They write and read the same bytes as the type-erased `element_MPI_Pack`, `element_MPI_Unpack` and `element_MPI_Pack_size` of the eclass scheme, which they call directly once for every chunk of 64 elements, with a pointer array of 512 bytes on the stack and without heap allocation. A single element is `std::span (&element, 1)`. `MPI_Unpack` does not prepare the elements of the span: they may hold any bytes on input, because the eclass scheme writes every field, and on output every semantic field is set (except the toplevel dimension of default hexes in Release builds, where nobody reads it). The partition and the ghost exchange of the forest do not use these functions, they send the bytes of the elements, so they are not affected.

- Faces of `t8_typed_element` are typed elements of the face eclass: `get_boundary_face<TFaceEclass> (face)`, `visit_boundary_face (face, visitor)` (for a prism or a pyramid the face eclass is only known at run time), `static extrude_face<TFaceEclass> (face, root_face)`, which returns a `t8_extrude_result` with the element and its face number, and `transform_face (orientation, sign, is_smaller_face)`. An eclass scheme writes the faces in its own face elements: the default schemes write default quads and lines, the standalone schemes standalone elements. If the collection uses other eclass schemes for the faces (a prism in the standalone collection, a hex in the subelement collection), the face is converted with `t8_convert_face_element<TToScheme> (element)`: between the p4est quad and the standalone quad, the default line and the standalone line, and into and out of a subelement (with type and id 0). The trait `t8_native_face_scheme<TEclassScheme, TFaceEclass>` gives the eclass scheme that writes the faces. The type-erased `t8_scheme::element_get_boundary_face` and `element_extrude_face` do not convert. The type-erased `element_get_boundary_face` writes the native face element into the face element of the collection, and `element_extrude_face` reads the face element of the collection as the native one. For all predefined collections this gives the same face as the conversion, because the native and the collection face element have the same offsets and scales of the coordinates and the level. For a face that is a subelement, the subelement type and id stay as the caller prepared them.

## What do I have to change?
Nothing. Everything is additive. The schemes of `t8_scheme_new_default ()`, `t8_scheme_new_standalone ()`, `t8_scheme_new_subelement ()` and `t8_scheme_builder` have no collection index until the builder is removed, and `get_collection_index ()` aborts for them. The typed layer needs a scheme from `t8_scheme_new<TCollection> ()`.

# Stateless eclass schemes
The eclass schemes (for example `t8_default_scheme_quad`, `t8_standalone_scheme<TEclass>` and the subelement schemes) no longer hold any data. This is a preparation for using them as template parameters of the scheme, where they have to be constructible by `TEclassScheme {}`.

## What has changed?
- The memory pools for the elements moved from the eclass schemes into `t8_scheme`, which now holds one pool per eclass. The pools are created on the first call of `t8_scheme::element_new` for the eclass. `t8_scheme::element_new` calls `element_init` on the new elements, and `t8_scheme::element_destroy` calls `element_deinit` before it returns the memory to the pool. Therefore, `t8_scheme` can neither be copied nor moved anymore.
- The eclass schemes do not provide `element_new` and `element_destroy` anymore. Elements are created and destroyed through `t8_scheme::element_new`, `t8_scheme::element_destroy` or the C interface (`t8_element_new`, `t8_element_destroy`).
- Every eclass scheme has an `element_type`, the type of its elements. `get_element_size` is a static `constexpr` function, which returns `sizeof (element_type)` and is provided by `t8_scheme_helpers`.
- Every eclass scheme has a public `constexpr` default constructor and follows the Rule of 0: no destructor, copy or move members.
- The `element_init` of the default quad scheme sets the toplevel dimension to 2 in all build types. Before, only `element_new` did this.
- `t8_scheme::element_new` (and `t8_element_new`) only allocates the memory and calls `element_init`. In Release builds, `element_init` of most schemes does nothing, so `element_new` does not guarantee a root element anymore. This includes the quad, for which `element_new` used to set the root; now only the toplevel dimension is set. If you need a root element, call `set_to_root`.
- `t8_scheme::element_destroy` (and `t8_element_destroy`) calls `element_deinit` on the elements. In Debug builds, the subelement `element_deinit` asserts `element_is_valid`.
- `t8_scheme` asserts at compile time that every eclass scheme is trivially copyable, trivially destructible and default-constructible at compile time.
- `get_maxlevel` and `get_max_num_children` are static `constexpr` functions of every eclass scheme (also of the subelement schemes), so you can use them in constant expressions.
- Every eclass scheme has a static `constexpr` function `root ()` that returns the root element with every semantic field set: the toplevel dimension of default quads and hexes, the type and the switch level of default pyramids, and subelement type and id 0 for the subelement schemes.
- `set_to_root` stores `root ()`. It now also sets the toplevel dimension of default quads and hexes, which it did not set before.
- The producers of the eclass schemes (for example `element_get_child`, `element_get_nca`, `element_extrude_face` and `element_MPI_Unpack`) write every semantic field of their output and check its validity at their end. Their outputs need no preparation by `element_new`, `element_init` or `set_to_root`. The only exception is the toplevel dimension of default hexes, which is only read in Debug builds, therefore the hex producers only write it in Debug builds. The face writers of hexes, prisms and pyramids set the toplevel dimension of the default quads they write.
- The subelement scheme sets the subelement type and id of the output of all producers, so `element_extrude_face` does not abort anymore if the subelement type of its unprepared output is not 0, and `element_get_parent` works in place for subelements. `t8_scheme::element_get_boundary_face` sets type and id 0 for a quad or triangle face of a 3D element that is a subelement of the scheme collection.
- The debug assertions in `element_get_boundary_face` and `element_extrude_face` of the default eclass schemes accept a null `scheme` argument. The face element is then not checked against the scheme collection, the caller has to check it. The standalone schemes never use this argument, the subelement schemes only forward it.

## What do I have to change?
If you only use `t8_scheme` or the C interface and create elements with `element_new`, you now have to call `set_to_root` (or set the element in another way) if you relied on `element_new` returning the root element in Release builds. Otherwise, you do not have to change anything.
If you implemented an own eclass scheme in C++, you have to
- add `using element_type = <your element type>;` and remove your `get_element_size` if you derive from `t8_scheme_helpers`,
- remove `element_new` and `element_destroy` and make sure that `element_init` and `element_deinit` work for the memory of `t8_scheme::element_new`,
- remove all data members, the destructor, and the copy and move members, and provide `constexpr MyScheme () noexcept = default;`.
- provide `static constexpr` functions `get_maxlevel`, `get_max_num_children` and `root ()`, let `set_to_root` store `root ()`, and write every field of the output in every function that has an output element (do not rely on the output being prepared).

# Ghost interface restructuring
The ghost interface is one of the oldest parts of t8code and needed a restructuring to be fit for future changes. Until now, only face-neighbor ghosts communication was allowed. The new modular interface allows for arbitrary ghost definitions and is designed similar to the already known geometry and scheme interfaces.

## What has changed?
The ghost module consisted basically of two very large files, a source and a header file. This is now broken down into multiple files inside a ghost folder. There are now two relevant parts which are separated.

### Ghost definitions
Ghost definitions define, as the name suggests, what exactly a ghost is. This means that there now is the already known definition of a face-neighbor ghost. It is encapsulated in its own class, which derives from a common ghost definition base class `t8_forest_ghost_definition`.
Every newly defined ghost definition has to either derive from this base class or from its derived class `t8_forest_ghost_definition_w_search`, which implements a tree-search based ghost definition. This means, that only the search data and search query have to be defined to have a valid ghost definition. In contrast, the base class requires the implementation of all functions, but there are still helper functions defined in `t8_forest_ghost_definition_helpers.hxx`.
To use these ghost definitions, they can be added to the forest via `t8_forest_set_ghost_ext`.

### Single face-neighbor ghost algorithm
The face ghost versions 1 and 2 were dropped due to being outdated and not tested. Only the top-down search algorithm (formerly version 3), which was already the default, remains. Therefore, `t8_forest_ghost_definition_face` does not take a ghost version.

### Ghost element access
The second part of the ghost module is the ghost element access. This part is encapsulated in `t8_ghost.h` and `t8_ghost.cxx`.
The ghost element access happens during the traversal of the elements of a process. Mostly, this is not needed by the user and automatically called when users want to access neighbors of elements. But in more complex neighborship relations, it can be necessary to access the ghost elements directly via the functions defined here.

## What do I have to change?
If you only used face-neighbor ghosts via `t8_forest_set_ghost`, you do not have to change anything. If you selected a face ghost version via `t8_forest_set_ghost_ext`, use `t8_forest_set_ghost` instead, since there is only one face ghost algorithm left:
```diff
- t8_forest_set_ghost_ext (forest_ghost, 1, T8_GHOST_FACES, <ghost_version>);
+ t8_forest_set_ghost (forest_ghost, 1, T8_GHOST_FACES);
```
If you used a custom ghost definition, you now have to derive from the base class or the search-based derived class and pass an object of it to `t8_forest_set_ghost_ext`. You can look at the already implemented face-neighbor ghost definition for an example.

# cmesh generators

In this update we pulled the cmesh initialization out of every cmesh generator function like t8_cmesh_from_msh_file or t8_cmesh_new_hypercube. This is a future proofing step for coming cmesh features like mesh deformation or curved cmeshes from every mesh reader. This also allows you to deactivate the negative volume check of the cmesh (t8_cmesh_disable_negative_volume_check, if you know what you are doing) or to activate profiling via t8_cmesh_set_profiling.
Note, that the cmesh you pass to a generator needs to be empty. There should not be any trees in the cmesh, this is also asserted in debug mode. Furthermore, t8_cmesh_new_hypercube and t8_cmesh_from_msh_file take a reference to the cmesh, because they either destroy it if something goes wrong or need to reassign the pointer during broadcasting.
In most of your cases you just need to change lines as following:
```diff
+ t8_cmesh cmesh;
+ t8_cmesh_init (cmesh);

+ t8_cmesh_set_profiling (cmesh, 1); //<optional>

- t8_cmesh cmesh = t8_cmesh_new_hypercube (eclass, sc_MPI_COMM_WORLD, 0, 0, 0);
+ t8_cmesh_new_hypercube (&cmesh, eclass, sc_MPI_COMM_WORLD, 0, 0, 0);
```

# Updated dependencies

We have switched from a submodules approach to a FetchContent approach for our dependencies p4est and sc. If you use p4est and sc shipped with t8code, calling cmake will pull and add the right commit from github. You can also still link against your local installations. Either way you do not need to update your workflow. The submodules of p4est and sc should be removed with this update. Instead they will be downloaded and installed in the _deps folder in your build folder.
If you use a separate installation of p4est and sc it is important to set the boolean CMake Options "T8CODE_USE_SYSTEM_P4EST" and "T8CODE_USE_SYSTEM_SC" as before. It prevents the triggering of the automatic installation of the libraries.
For further information have a look at our [Installation Guide](https://github.com/DLR-AMR/t8code/wiki/Installation).
For devs: Further dependencies can be managed in our dependencies.json.


# Updated contribution workflow.

The team of main-developers of t8code and contributors to t8code is getting bigger and we needed an improved workflow to manage all of our contributions.
With the latest version of t8code, we decided to use github project boards to have a good track of our development. Having a look at [t8code's Issue Landing page](https://github.com/orgs/DLR-AMR/projects/13), you will find the state of all issues concerning t8code. If you have a good solution for an issue that has the state "ToDo" / is in the "ToDo"-column, feel free to assign yourself and work on it. It is highly appreciated. In the future we will have specialized Project-boards, where issues to a certain topic are summarized. But at first, all issues will occur on t8code's Issue Landing page.

## What does change for me as a developer/contributor?
We tried to minimize the additional overhead for you as much as possible. Nearly all of the steps that an issue will do on the project board are automated. An issue should have the following life-cycle:

1. Opening an issue: It will automatically added to the project and have the status "In-Box".
2. Labeling an issue: If you already know the priority and the workload of the issue, you can give it a label according to its weight. Otherwise we will do it. The issue will be moved to the "ToDo"-column by the t8ddy-bot. Soon we will provide labels to sort issues into different topics. The issue will then also occur on the specialized issue boards.
3. Assigning: You want to work on an issue? You can assign yourself on it, the issue will get the status "In Progress". That way we want to prevent that multiple people are simultaneously working on a solution.
4. Opening a PR: You implemented a solution for the issue on a branch and now you want to merge it into main. Reference the issue by "Closes #ISSUE_NUMBER". The issue gets the status "Needs Review" and we will request a review from somebody of the main-developer Team.
5. Review is requested: You are almost done. Somebody is doing the review for your pull request. The linked issue will get the status "In Review".
6. Merged into main: You are done, and the issue will be moved into "Done". We will talk about the solution shortly in our developer-meeting. Then the issue will be moved into "Can be archived". After two weeks the issue is archived automatically.

Please execute the steps in this order to ensure that your issue has the correct status.

## Do I have to do this for my typo/quick-fix/tiny-PR?
No! If your code is only a couple of lines long AND has very little impact on the algorithms of t8code (a single line of changed code can have a big impact) we encourage you to directly open a PR. If no issues are referenced using the Closes-keyword, an issue is automatically created and moved into "Needs Review". That way we shouldn't miss the opening of your PR.


# User Updates for the upcoming t8code release (February 2026 - v4.0.0-26.02)

## Updates to t8_forest_leaf_face_neighbors

The t8_forest_leaf_face_neighbors and t8_forest_leaf_face_neighbors_ext functions (see t8_forest_general.h) have undergone a major update.

- The forest does not need to be balanced anymore to compute the leaf face neighbors. Thus, there can be any arbitrary number of leaf face neighbors for a given element.
The last argument (forest_is_balanced) was removed.

- The allocation behaviour changed. element_destroy should not be called anymore.
The function now returns pointers to t8code internal elements in the neighbor_leaves array.
To free the memory use
```C++
if (num_neighbors > 0) {
   T8_FREE (pneighbor_leaves);
   T8_FREE (pelement_indices);
   T8_FREE (dual_faces);
}
```

## Using structs instead of classes

We decided to use `struct` instead of `class` throughout the entire codebase.
We have some `C` code that is referring to our `C++` classes via pointers. This is only possible when these classes are declared as `struct`, since `C` does not know about `class`.
In order to prevent mixing styles, we decided to use `struct` everywhere.
Please keep in mind to use the `private` `protected` `public` keywords within your struct appropriately.


# User Updates for the upcoming t8code v4.0.0

Among many minor changes, we have several major updates in t8code v4.0.0.
Please see the subsections to understand the changes in the code and what you need to adapt when linking against t8code.

- [Changes in the element schemes](#changes-in-the-element-schemes)
- [Renaming of forest functions and variables](#renaming-of-forest-functions-and-variables-to-explicitly-say-leaf-elements)
- [Renaming of macros T8_WITH_* to T8_ENABLE_*](#renaming-of-macros-t8_with_-to-t8_enable_)
- [MPI minimum required version 3.0](#update-to-mpi-30)
- [Changed cmesh folder structure](#changes-in-cmesh-folder-structure)
- [Documentation on readthedocs](#documentation-on-readthedocs)

# Changes in the element schemes

We have just merged another branch into our main branch that introduces a lot of changes. Here, we want to explain what is new, why we decided on this feature, what we intend with the feature in the (near) future and most importantly what do you as a user have to [change](#what-do-you-have-to-change) to be on par with the upcoming t8code v4.0.0

## What is new?
Long story short: We completely changed the element-schemes, the part of t8code that decides how any element in a forest behaves. Before this update was introduced we used a virtual base class defining all functions. For each type of tree shape there was a class inheriting from the base class and implementing all these functions for a specific type of tree shape (vertex, line, triangle, tetrahedra, ...).
We provided you with a default implementation for all standard shapes supported by t8code by bundling them all together in the default scheme.
If you wanted to use an element function you needed the scheme and the eclass of the tree the element belongs to to call the proper function.

### CRTP instead of a virtual base class
We left this approach and now use a [CRTP](https://www.fluentcpp.com/2017/05/16/what-the-crtp-brings-to-code/) approach instead. That way we can get rid of the virtual base class and hopefully by avoiding virtual function calls and now with the opportunity to inline functions we can optimize the code further.

### The scheme builder
Furthermore, we now provide a scheme builder instead of only the default scheme with our default implementation (don't worry, the default implementation is still there and untouched, t8code will still behave in the way that you know it).
Using the scheme builder you can now compose your schemes as you want, containing only the element-schemes that you need for your application. That way a scheme does not need to carry or provide access for the implementation of a line if your computation uses three dimensional elements only.

## But why?
### New is better
Why all these big changes? We are on our mission to modernize t8code and this is one of the changes that comes along with it. We believe that with modern C++ we can provide you with a much better user experience and a much more comfortable way to implement your application with t8code. We also aim to further increase (or at least not decrease) the performance of t8code, such that your application can handle its mesh as fast as possible.

### More flexibility
We also aim to let you be more creative with the scheme builder. We see applications where trees of the same shape (for example a prism) in the same forest should have different refinement behavior. With the new scheme-builder both implementations could be in the same scheme. In the current version this would not be easily possible (maybe a forest would need to carry two schemes, but how do we then know when to use which scheme? ). We are currently not fully supporting such feature but we are aiming for it.

## What do you have to change?
A typical situation where you need the element schemes is when you loop over all trees and all elements in each tree to call a function on each element:
```diff
/* Loop over each tree in the forest */
for (t8_locidx_t itree = 0; itree < num_local_trees; ++itree){
  /* Get the eclass of the tree. */
  const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, itree);
  /* Get the scheme of of this eclass. */
- const t8_eclass_scheme_c *tscheme = t8_forest_get_eclass_scheme (forest_from, tree_class);
  /* Get the number of elements in the tree itree. */
  const t8_locidx_t num_elems = t8_forest_get_tree_num_elements (forest, itree);
  /* Loop over all elements */
  for (t8_locidx_t ielem = 0; ielem < num_elems; ++ielem){
    /* Get the element with tree-local-id ielem */
    const t8_element_t *elem = t8_forest_get_element_in_tree (forest, itree, ielem);
    /* Call a function on that element */
!   const int elem_level = scheme->t8_element_level (elem);
  }
}
```

Instead of getting the tree specific scheme we only need to get the schemes used by this forest in total. Additionally (such that the scheme knows which implementation to use) we add the class of the tree to the call of the element function:
```diff
/* Get the scheme used by this forest. */
+ const t8_scheme *scheme = t8_forest_get_scheme(forest);
/* Loop over each tree in the forest */
for (t8_locidx_t itree = 0; itree < num_local_trees; ++itree){
  /* Get the number of elements in the tree itree */
  const t8_locidx_t num_elems = t8_forest_get_tree_num_elements (forest, itree);
  /* Get the class of the tree. */
  const t8_eclass_t tree_class = t8_forest_get_tree_class (forest, itree);
  /* Loop over all elements */
  for (t8_locidx_t ielem = 0; ielem < num_elems; ++ielem){
    /* Get the element with tree-local-id ielem */
    const t8_element_t *elem = t8_forest_get_element_in_tree (forest, itree, ielem);
    /* Call a function on that element */
!    const int elem_level = scheme->element_get_level (tree_class, elem);
  }
}
```

In summary there are two major changes:
 1. Get the scheme outside of loop over the trees
 2. Access element functions via the scheme, the class of the tree and the element.

### Call to an element function
All element-specific function got an additional argument, the class of the tree. In your application we recommend to get the scheme of a forest only once. It is very likely, that you already got the information about the tree-class using the element function in its old way. All other function arguments have stayed the same.

### Renaming of some element functions
As you might have recognized already, some of the element functions have been renamed. We try to get closer to the getter/setter style there and to make more clear what the function does.

Furthermore we applied our naming-guidelines to the scheme functions and got rid of all `t8_`-prefixes for functions that are now a member of t8code class.

A list of all renamings (without considering the deletion of the prefix) is here:

- `t8_element_level` -> `element_get_level`
- `t8_element_maxlevel` -> `get_maxlevel`
- `t8_element_equal` -> `element_is_equal`
- `t8_element_parent` -> `element_get_parent`
- `t8_element_sibling` -> `element_get_sibling`
- `t8_element_num_faces` -> `element_get_num_faces`
- `t8_element_max_num_faces` -> `element_get_max_num_faces`
- `t8_element_num_children` -> `element_get_num_children`
- `t8_element_num_face_children` -> `element_get_num_face_children`
- `t8_element_child` -> `element_get_child`
- `t8_element_children` -> `element_get_children`
- `t8_element_child_id` -> `element_get_child_id`
- `t8_element_ancestor_id` -> `element_get_ancestor_id`
- `t8_element_is_family` -> `elements_are_family`
- `t8_element_nca` -> `element_get_nca`
- `t8_element_face_shape` -> `element_get_face_shape`
- `t8_element_children_at_face` -> `element_get_children_at_face`
- `t8_element_face_child_face` -> `element_face_get_child_face`
- `t8_element_face_parent_face` -> `element_face_get_parent_face`
- `t8_element_tree_face` -> `element_get_tree_face`
- `t8_element_first_descendant_face` -> `element_get_first_descendant_face`
- `t8_element_last_descendant_face` -> `element_get_last_descendant_face`
- `t8_element_boundary_face` -> `element_get_boundary_face`
- `t8_element_face_neighbor_inside` -> `element_get_face_neighbor_inside`
- `t8_element_linear_id` -> `element_set_linear_id`
- `t8_element_first_descendant` -> `element_get_first_descendant`
- `t8_element_last_descendant` -> `element_get_last_descendant`
- `t8_element_successor` -> `element_construct_successor`
- `t8_element_anchor` -> `element_get_anchor`
- `t8_element_vertex_integer_coords` -> `element_get_vertex_integer_coords`
- `t8_element_vertex_reference_coords` -> `element_get_vertex_reference_coords`
- `t8_element_refines_irregular` -> `refines_irregular`
- `t8_element_root` -> `t8_element_set_to_root`


### Usage of the default scheme
If you just want to use the default scheme you now use
```cpp
t8_scheme *scheme = t8_scheme_new_default ();
```

instead of
```cpp
t8_scheme_cxx_t *ts = t8_scheme_new_default_cxx ();
```
We only got rid of the cxx postfix. It creates the default scheme as you know it and the element specific implementations are still the same.


## What does the default scheme actually look like?
Ok, we admit it, the default scheme has some small tiny changes (but don't worry, the element specific implementation is still the same, we promise).
"Under the hood" the `t8_scheme_new_default` function now uses the builder to create the eclass schemes. But it uses the same order of element-schemes as before, therefore it behaves as the default scheme as you know it:
```cpp
t8_scheme *
t8_scheme_new_default (void){
  t8_scheme_builder builder;
  builder.add_eclass_scheme<t8_default_scheme_vertex> ();
  builder.add_eclass_scheme<t8_default_scheme_line> ();
  builder.add_eclass_scheme<t8_default_scheme_quad> ();
  builder.add_eclass_scheme<t8_default_scheme_tri> ();
  builder.add_eclass_scheme<t8_default_scheme_hex> ();
  builder.add_eclass_scheme<t8_default_scheme_tet> ();
  builder.add_eclass_scheme<t8_default_scheme_prism> ();
  builder.add_eclass_scheme<t8_default_scheme_pyramid> ();
  return builder.build_scheme ();
}
```

# Renaming of forest functions and variables to explicitly say leaf elements

To ease code readability and to avoid misunderstandings, the names of all forest functions referring exclusively to the leaf elements now explicitly say so.
Specifically, the following functions were renamed:

- `t8_forest_comm_global_num_elements` -> `t8_forest_comm_global_num_leaf_elements`
- `t8_forest_get_global_num_elements` -> `t8_forest_get_global_num_leaf_elements`
- `t8_forest_tree_get_leaves` -> `t8_forest_tree_get_leaf_elements`
- `t8_forest_get_element` -> `t8_forest_get_leaf_element`
- `t8_forest_get_element_in_tree` -> `t8_forest_get_leaf_element_in_tree`
- `t8_forest_get_tree_num_elements` -> `t8_forest_get_tree_num_leaf_elements`
- `t8_forest_get_tree_element_count` -> `t8_forest_get_tree_leaf_element_count`
- `t8_forest_get_first_local_element_id` -> `t8_forest_get_first_local_leaf_element_id`
- `t8_forest_ghost_tree_num_elements` -> `t8_forest_ghost_tree_num_leaf_elements`
- `t8_forest_ghost_get_tree_elements` -> `t8_forest_ghost_get_tree_leaf_elements`
- `t8_forest_ghost_get_element` -> `t8_forest_ghost_get_leaf_element`
- `t8_forest_get_tree_element` -> `t8_forest_get_tree_leaf_element`
- `t8_forest_get_tree_element_mutable` -> `t8_forest_get_tree_leaf_element_mutable`
- `t8_forest_get_tree_element_array` -> `t8_forest_get_tree_leaf_element_array`
- `t8_forest_get_tree_element_array_mutable` -> `t8_forest_get_tree_leaf_element_array_mutable`

Similarly, the following member variables have been renamed:

- In `t8_forest:`
  - `local_num_elements` -> `local_num_leaf_elements`
  - `global_num_elements` -> `global_num_leaf_elements`

- In `t8_tree:`
  - `elements` -> `leaf_elements`


# Renaming of macros T8_WITH_ to T8_ENABLE_
We renamed the macros T8_WITH_... to T8_ENABLE_... for consistency reasons with the related cmake options (T8CODE_ENABLE...) and other macros. We are currently working on an automatized way to check for wrong usages.
Moreover, we decided to always use #if instead of #ifdef with macros. The #if option allows for more complex conditions and explicitly setting a macro to 0, which is why we chose this option. An incorrect usage of #if and #ifdef is checked in the check_macros.sh script.


# Update to MPI 3.0

We now require MPI minimum version 3.0 if you use t8code with MPI.
From version 3.0 MPI implements MPI_COMM_TYPE_SHARED, which is necessary for using shared memory.

Ensure that you are linking against MPI version 3.0 or later.
You can call `mpirun --version` to check your current MPI version.

# Changes in cmesh folder structure

To organize our files better, we restructured the cmesh folder.
This change affects all include paths of cmesh files.

- Moved all cmesh related headers into `src/t8_cmesh`. This requires you to change for example
```diff
! #include <t8_cmesh.h>
+ #include <t8_cmesh/t8_cmesh.h>
```
- Introduced new subfolders:
  - `src/t8_cmesh_internal` for t8code internal files.
  - `src/t8_cmesh_io` for io related cmesh files (like reading from Gmsh or writing VTK files).
This requires you to update all include paths of I/O related files. For example
```diff
! #include <t8_cmesh_readmshfile.h>
+ #include <t8_cmesh_io/t8_cmesh_readmshfile.h>
```

For more details, see the pull request https://github.com/DLR-AMR/t8code/pull/1986

# Documentation on readthedocs

To improve our documentation, to make it more searchable and to simplify the updating process of our documentation, we now host our documentation on readthedocs, see https://t8code.readthedocs.io/en/latest/ . You can also build it locally, if you have sphinx, breathe and exhale installed on your system. To do so, you have to set the dependent option `T8CODE_BUILD_DOCUMENTATION_SPHINX`. We hope to give you an improved way of searching through t8code and find the functions that you need even faster.
