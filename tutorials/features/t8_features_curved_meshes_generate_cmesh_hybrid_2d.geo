/*
  This file is part of t8code.
  t8code is a C library to manage a collection (a forest) of multiple
  connected adaptive space-trees of general element types in parallel.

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

/* This file will create a brep and msh file of a NACA 6412 airfoil.
 * We can then use these files to generate a curved adaptive mesh in
 * t8code.
*/

/* We select the OpenCASCADE geometry kernel because we use the same kernel
 * in t8code. Furthermore, it has a bigger functionality than the inbuilt
 * GEO kernel. */
SetFactory("OpenCASCADE");

/* Now, we can define the points of our airfoil. The coordinates
 * were taken from https://m-selig.ae.illinois.edu/ads/coord/naca6412.dat */
lc = 1;

/* Trailing edge */
Point(1000) = {1.00000,  0.00000, 0, lc};

/* Dorsal side */
Point(1001) = {0.99758,  0.00216, 0, lc};
Point(1002) = {0.98961,  0.00490, 0, lc};
Point(1003) = {0.97640,  0.00935, 0, lc};
Point(1004) = {0.95808,  0.01538, 0, lc};
Point(1005) = {0.93481,  0.02278, 0, lc};
Point(1006) = {0.90682,  0.03130, 0, lc};
Point(1007) = {0.87436,  0.04068, 0, lc};
Point(1008) = {0.83777,  0.05062, 0, lc};
Point(1009) = {0.79740,  0.06082, 0, lc};
Point(1010) = {0.75366,  0.07097, 0, lc};
Point(1011) = {0.70702,  0.08079, 0, lc};

/* To have a hard kink at the trailing edge we need to constriuct
 * the airfoil using two splines. This point is aligned-ish with the
 * points surrounding it so this will be our second splitting point. */
Point(1012) = {0.65703,  0.08953, 0, lc};

Point(1013) = {0.60703,  0.09827, 0, lc};
Point(1014) = {0.55477,  0.10543, 0, lc};
Point(1015) = {0.50176,  0.11124, 0, lc};
Point(1016) = {0.44863,  0.11554, 0, lc};
Point(1017) = {0.39587,  0.11817, 0, lc};
Point(1018) = {0.34306,  0.11841, 0, lc};
Point(1019) = {0.29199,  0.11583, 0, lc};
Point(1020) = {0.24336,  0.11060, 0, lc};
Point(1021) = {0.19780,  0.10302, 0, lc};
Point(1022) = {0.15592,  0.09344, 0, lc};
Point(1023) = {0.11825,  0.08231, 0, lc};
Point(1024) = {0.08524,  0.07012, 0, lc};
Point(1025) = {0.05726,  0.05736, 0, lc};
Point(1026) = {0.03460,  0.04452, 0, lc};
Point(1027) = {0.01745,  0.03204, 0, lc};
Point(1028) = {0.00595,  0.02029, 0, lc};
Point(1029) = {0.00014,  0.00955, 0, lc};

/* Leading edge */
Point(2000) = {0.00000,  0.00000, 0, lc};

/* Ventral side */
Point(2001) = {0.00534, -0.00792, 0, lc};
Point(2002) = {0.01590, -0.01383, 0, lc};
Point(2003) = {0.03149, -0.01781, 0, lc};
Point(2004) = {0.05186, -0.01999, 0, lc};
Point(2005) = {0.07672, -0.02054, 0, lc};
Point(2006) = {0.10574, -0.01967, 0, lc};
Point(2007) = {0.13861, -0.01763, 0, lc};
Point(2008) = {0.17495, -0.01470, 0, lc};
Point(2009) = {0.21441, -0.01121, 0, lc};
Point(2010) = {0.25664, -0.00748, 0, lc};
Point(2011) = {0.30127, -0.00384, 0, lc};
Point(2012) = {0.34792, -0.00064, 0, lc};
Point(2013) = {0.39622,  0.00182, 0, lc};
Point(2014) = {0.44685,  0.00370, 0, lc};
Point(2015) = {0.49824,  0.00542, 0, lc};
Point(2016) = {0.54976,  0.00684, 0, lc};
Point(2017) = {0.60088,  0.00786, 0, lc};
Point(2018) = {0.65105,  0.00843, 0, lc};
Point(2019) = {0.69972,  0.00853, 0, lc};
Point(2020) = {0.74634,  0.00819, 0, lc};
Point(2021) = {0.79039,  0.00747, 0, lc};
Point(2022) = {0.83137,  0.00643, 0, lc};
Point(2023) = {0.86878,  0.00520, 0, lc};
Point(2024) = {0.90220,  0.00386, 0, lc};
Point(2025) = {0.93121,  0.00252, 0, lc};
Point(2026) = {0.95546,  0.00129, 0, lc};
Point(2027) = {0.97465,  0.00024, 0, lc};

/* Build a splines with the points. Starting and ending with the
 * trailing edge and the other splitting point. */
Spline(100) = {1000, 1002:1012};
Spline(101) = {1012:1029, 2000:2027, 1000};


/* Definition of the corner points of the flow domain. */
Point(2030) = {-0.2, -0.5, 0, 1.0};
Point(2031) = {-0.2, 0.5, 0, 1.0};
Point(2032) = {1.5, 0.5, 0, 1.0};
Point(2033) = {1.5, -0.5, 0, 1.0};

/* Build lines through the points. */
Line(200) = {2030, 2031};
Line(201) = {2031, 2032};
Line(202) = {2032, 2033};
Line(203) = {2033, 2030};

/* Close lines to loop */
Curve Loop(1) = {200, 201, 202, 203};
Curve Loop(2) = {100, 101};

/* Make surface with profile cutout */
Plane Surface(1) = {1, 2};
/* Due to the indexing behavior if Gmsh, we have to save the .brep file
 * and reopen it again. */
Save "airfoil_windtunnel_hybrid_2d.brep";

/* After creating the geometry we delete and start by loading
 * in the brep file. This is necessary because Gmsh gives the geometries its
 * own indices and after reloading the brep file it uses the brep
 * numeration. */
Delete All;
/* We re-open our brep file. */
Merge "airfoil_windtunnel_hybrid_2d.brep";

/* The tags of the geometries in the brep file can be visualized by opening
 * the brep file in the Gmsh GUI and turning on the visibility of curve tags
 * (Tools->Options->Geometry->Curve labels). The airfoil consists of the
 * curves 5 and 6 and the trailing edge is the point 5. The tags can be
 * different across different Gmsh versions. Just change them, if your Gmsh
 * version provides different tags. */
airfoil_curves[] = {5, 6};
trailing_edge[] = {5};

Mesh.MeshSizeMax = 0.2;

/* The quadrilateral boundary layer around the airfoil. It consists of one
 * single layer of quadrilaterals with the height Size. */
Field[1] = BoundaryLayer;
Field[1].CurvesList = {airfoil_curves[]};
Field[1].FanPointsList = {trailing_edge[]};
Field[1].Size = 0.05;
Field[1].Ratio = 1;
Field[1].Thickness = 0.07;
Field[1].Quads = 1;
BoundaryLayer Field = 1;
Mesh.BoundaryLayerFanElements = 1;

/* We want triangles in the flow domain and quadrilaterals in the boundary layer.
 * Therefore, we use the Frontal-Delaunay 2D meshing algorithm and do not
 * recombine the triangles. The boundary layer is recombined to quadrilaterals by
 * the Quads option of the boundary layer field.
 * The following algorithms are available with Gmsh 4.11.0:
 *
 * 2D mesh algorithms:             1: MeshAdapt, 2: Automatic, 3: Initial mesh only,
 *                                 5: Delaunay, 6: Frontal-Delaunay, 7: BAMG,
 *                                 8: Frontal-Delaunay for Quads, 9: Packing of Parallelograms,
 *                                11: Quasi-structured Quad
 *
 * For other Gmsh versions check the Gmsh website:
 * https://gmsh.info/doc/texinfo/gmsh.html#Mesh-options */
/* Along the airfoil the element size is mainly determined by the curvature:
 * Gmsh uses at least MeshSizeFromCurvature elements per 2*Pi radians. With
 * fewer elements, the curving in t8code inverts the elements at the leading
 * edge. */
Mesh.MeshSizeFromCurvature = 4;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.Algorithm = 6;
Mesh.RecombineAll = 0;

/* Now we can create the two-dimensional mesh. */
Mesh 2;

/* Lastly, we can save the mesh. Note, that we are using msh version 4.X
 * and the parametric option. */
Mesh.MshFileVersion = 4.1;
Mesh.SaveParametric = 1;
Save "airfoil_windtunnel_hybrid_2d.msh";
