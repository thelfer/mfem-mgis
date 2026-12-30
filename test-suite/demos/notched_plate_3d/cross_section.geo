// Cross section of the notched plate of the `notched_plate_3d` demo: a
// rectangle [0, W] x [0, L] with a quarter circular notch of radius R centred
// at the corner (W, 0). The section is extruded through the thickness by
// extrude_mesh3D.py.
//
// The geometric parameters are those of the manta example
// `non_linear_behaviour/plasticity/rate_dependent_plasticity`:
// width w = 5 mm, length L = 15 mm, notch radius R = 2.5 mm, thickness
// e = 0.4 mm.
//
// The curve and surface names are the names of the materials and of the
// boundaries of the 3D mesh: the curves become the lateral faces of the plate
// and the surface becomes the volume `vtot`.
//
// Generate the mesh with:
//     gmsh cross_section.geo -2 -order 1 -format msh2 -o cross_section.msh
// (or with the gmsh python module, see extrude_mesh3D.py).

// geometric parameters (metres)
W = 5.0e-3;
L = 15.0e-3;
R = 2.5e-3;

// characteristic mesh size (metres)
Mesh.MeshSizeMax = 0.25e-3;
Mesh.MeshSizeMin = 0.1e-3;

// points of the boundary of the cross section, from the bottom left corner
// (0, 0) counterclockwise
Point(1) = {0, 0, 0, Mesh.MeshSizeMax};        // bottom left corner
Point(2) = {W - R, 0, 0, Mesh.MeshSizeMax};    // start of the notch
Point(3) = {W, 0, 0, Mesh.MeshSizeMax};        // centre of the notch
Point(4) = {W, R, 0, Mesh.MeshSizeMax};        // end of the notch
Point(5) = {W, L, 0, Mesh.MeshSizeMax};        // top right corner
Point(6) = {0, L, 0, Mesh.MeshSizeMax};        // top left corner

// boundary curves
Line(1) = {1, 2};       // bottom edge (y = 0)
Circle(2) = {2, 3, 4};  // notch arc: from (W - R, 0) to (W, R), centre (W, 0)
Line(3) = {4, 5};       // right edge (x = W)
Line(4) = {5, 6};       // top edge (y = L)
Line(5) = {6, 1};       // left edge (x = 0)

Curve Loop(1) = {1, 2, 3, 4, 5};
Plane Surface(1) = {1};

// physical groups: the names are the names of the boundaries of the 3D mesh
// and of the material of the volume
Physical Curve("rear") = {1};
Physical Curve("notch") = {2};
Physical Curve("right") = {3};
Physical Curve("front") = {4};
Physical Curve("left") = {5};
Physical Surface("vtot") = {1};