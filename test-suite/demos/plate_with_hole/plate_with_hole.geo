// Mesh of a 2D quarter plate with a hole in tension.
//
// This is the Gmsh port of the Cast3M script shipped with the manta example
// (mesh.dgibi): the plate is [0, L] x [0, H] and a quarter circle of radius R
// is removed at the origin. Due to symmetry, only a quarter is meshed.
//
// The domain is split into four sub domains in order to allow a structured
// meshing:
//   A': [R, L] x [0, R]
//   B': [R, L] x [R, H]
//   C:  [0, R] x [0, R] minus the quarter disk (the region around the hole)
//   D:  [0, R] x [R, H]
//
// Generate with:
//   gmsh plate_with_hole.geo -2 -order 1 -format msh2 -o plate_with_hole.msh

// dimensions
L = 0.11;
H = 0.10;
R = 0.01;

// mesh densities, following the Cast3M script (n1 = 50)
n1 = 50;
n_arc = 2 * n1; // number of elements along the arc

// points
Point(1) = {R, 0, 0}; // start of the arc
Point(2) = {0, R, 0}; // end of the arc
Point(3) = {L, 0, 0};
Point(4) = {L, H, 0};
Point(5) = {0, H, 0};
Point(6) = {R, R, 0};
Point(7) = {R, H, 0};
Point(8) = {L, R, 0};

// lines
Line(1) = {1, 3}; // y = 0, x in [R, L]
Line(2) = {3, 8}; // x = L, y in [0, R]
Line(3) = {8, 4}; // x = L, y in [R, H]
Line(4) = {4, 7}; // y = H, x in [L, R]
Line(5) = {7, 6}; // x = R, y in [H, R]
Line(6) = {2, 6}; // y = R, x in [0, R]
Line(7) = {5, 2}; // x = 0, y in [H, R]
Line(8) = {7, 5}; // y = H, x in [R, 0]
Line(9) = {6, 1}; // x = R, y in [R, 0]
Line(10) = {8, 6}; // y = R, x in [L, R]
Circle(11) = {1, 0, 2}; // arc of the hole, center = origin

// surfaces
Curve Loop(1) = {1, 2, 10, 9}; // A'
Curve Loop(2) = {-10, 3, 4, 5}; // B'
Curve Loop(3) = {11, 6, 9}; // C
Curve Loop(4) = {6, -5, 8, 7}; // D

Plane Surface(1) = {1};
Plane Surface(2) = {2};
Plane Surface(3) = {3};
Plane Surface(4) = {4};

// transfinite meshing
Transfinite Line{1, 10, 4} = 25;
Transfinite Line{2, 9} = 3;
Transfinite Line{3, 5, 7} = 22;
Transfinite Line{6, 8} = 2;
Transfinite Line{11} = n_arc;

Transfinite Surface{1};
Transfinite Surface{2};
Transfinite Surface{3};
Transfinite Surface{4};

Recombine Surface{1, 2, 3, 4};

// physical groups
Physical Curve("bottom") = {1};
Physical Curve("left") = {7};
Physical Curve("right") = {2, 3};
Physical Surface("plate") = {1, 2, 3, 4};