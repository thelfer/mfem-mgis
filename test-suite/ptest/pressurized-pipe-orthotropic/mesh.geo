// Meridian section of the pressurized pipe: the rectangle
// [Ri, Re] x [0, L] of the (r, z) plane, meshed with a structured
// quadrangular grid of NR x NZ cells.
//
// The axisymmetrical model is posed in the meridian plane: the first
// coordinate is the radius and the second one is the height. The number of
// elements along the radius is the number of elements of the ptest cases
// (NumberOfElements 5): the Gauss points of the finite element orders 1 and
// 2 then match the Gauss points of the mtest 1D pipe model, whose reference
// profiles are compared by the analysis script. The mesh is first order:
// the edges of the rectangle are straight lines, so it is exact, and it
// provides the two-point and three-point integration rules of the linear
// and quadratic runs (see make_mesh.py).
//
// The physical groups are named so that the analysis can refer to them by
// name: inner (r = Ri), outer (r = Re), bottom (z = 0), top (z = L), and
// the domain is named pipe.
//
// Generate with make_mesh.py (the gmsh python module):
//   python3 make_mesh.py

Ri = 4.2e-3;
Re = 4.7e-3;
L = 10e-3;

NR = 5;
NZ = 5;

// points
Point(1) = {Ri, 0, 0};
Point(2) = {Re, 0, 0};
Point(3) = {Re, L, 0};
Point(4) = {Ri, L, 0};

// lines
Line(1) = {1, 2}; // bottom: z = 0
Line(2) = {2, 3}; // outer: r = Re
Line(3) = {3, 4}; // top: z = L
Line(4) = {4, 1}; // inner: r = Ri

// surface
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// transfinite meshing
Transfinite Line{1, 3} = NR + 1;
Transfinite Line{2, 4} = NZ + 1;
Transfinite Surface{1};
Recombine Surface{1};

// physical groups
Physical Curve("inner") = {4};
Physical Curve("outer") = {2};
Physical Curve("bottom") = {1};
Physical Curve("top") = {3};
Physical Surface("pipe") = {1};