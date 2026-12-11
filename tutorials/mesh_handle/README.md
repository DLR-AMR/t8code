# Mesh handle tutorials

This is the tutorial collection for the [mesh_handle](../../mesh_handle/README.md) interface of `t8code`. 

The `mesh handle` interface acts as a bridge between the user and the tree-based t8code library. When using the mesh handle, t8code acts as if it is working with usual unstructured meshes. 
Have a look at the [mesh handle README](../../mesh_handle/README.md) or the [mesh handle overview](https://github.com/DLR-AMR/t8code/wiki/Mesh-Handle-Tutorial-Overview) for more information.   

There are corresponding articles for every tutorial in this folder in the [Wiki](https://github.com/DLR-AMR/t8code/wiki/Tutorial---Overview). The article can be used as a step-by-step guide for each tutorial. 

Please note, that the mesh handle tutorials start at step 2. This is because [step0](https://github.com/DLR-AMR/t8code/wiki/Step-0---Hello-World) and [step1](https://github.com/DLR-AMR/t8code/wiki/Step-1---Creating-a-coarse-mesh) are identical to the [general t8code tutorials](../general). Complete these steps before switching to the mesh handle tutorials.  

## Steps

[step0](https://github.com/DLR-AMR/t8code/wiki/Step-0---Hello-World) - 
Initialize t8code and print a welcome message.

[step1](https://github.com/DLR-AMR/t8code/wiki/Step-1---Creating-a-coarse-mesh) - 
Create a coarse mesh, output it to vtu and destroy it. We need a coarse mesh to initialize our mesh handle mesh. 

[step2](https://github.com/DLR-AMR/t8code/wiki/Step-2---Creating-a-uniform-mesh) -
Create a uniform mesh, get its number of local and global elements and output it to vtu.

[step3](https://github.com/DLR-AMR/t8code/wiki/Step-3-Adapting-a-Mesh) - 
Adapt a mesh according to a user-defined criterion. 

[step4](https://github.com/DLR-AMR/t8code/wiki/Step-4-Partition,-Balance,-Ghost) - 
Partitioning, balancing and creating a ghost layer for a mesh.

[step5](https://github.com/DLR-AMR/t8code/wiki/Step-5-Store-Element-Data-with-Mesh-Handle) - 
Associating user data with the elements of a mesh. Exchanging ghost values for element user data. Writing element user data to vtu.

[step7](https://github.com/DLR-AMR/t8code/wiki/Step-7-Interpolating-with-the-Mesh-Handle) -
Interpolating user defined element data when adapting a mesh. Explaining interpolation callbacks. (We matched the step numbers of the general folder here but step6 is not sensible for the mesh handle which is why we skip step6 here.)

[stepA](https://github.com/DLR-AMR/t8code/wiki/Step-A-Mesh-Competences) - 
Going into more detail about mesh handle competence packs to use additional features accessible through the mesh handle competence architecture. Explaining element data competences and caching. Creating a custom competence. 