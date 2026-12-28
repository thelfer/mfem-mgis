// Mesh of the `engelen` demo: a 10 mm x 10 mm square plate with a central
// circular hole of radius r = 1.6164467204334325 mm (the radius of the arcs
// of the manta plate). The material (`plate`) and the boundaries (`bottom`,
// `right`, `top`, `left`) are tagged.
//
// Regenerating the mesh requires the gmsh Python module:
//
//     gmsh mesh.geo -2 -order 1 -format msh2 -o mesh.msh
//
// 10 mm square plate with a central circular hole: engelen demo geometry
lc = 1.5e-4;
l = 10e-3;
r = 1.6164467204334325e-3;
Point(1) = {0, 0, 0, lc};
Point(2) = {l, 0, 0, lc};
Point(3) = {l, l, 0, lc};
Point(4) = {0, l, 0, lc};
Point(5) = {l/2, 0, 0, lc};
Point(6) = {l, l/2, 0, lc};
Point(7) = {l/2, l, 0, lc};
Point(8) = {0, l/2, 0, lc};
Point(9) = {l/2 - r, l/2, 0, lc};
Point(10) = {l/2, l/2 - r, 0, lc};
Point(11) = {l/2 + r, l/2, 0, lc};
Point(12) = {l/2, l/2 + r, 0, lc};
Point(13) = {l/2, l/2, 0, lc}; // center of the hole
Line(1) = {1, 5};
Line(2) = {5, 2};
Line(3) = {2, 6};
Line(4) = {6, 3};
Line(5) = {3, 7};
Line(6) = {7, 4};
Line(7) = {4, 8};
Line(8) = {8, 1};
Circle(9) = {9, 13, 10};
Circle(10) = {10, 13, 11};
Circle(11) = {11, 13, 12};
Circle(12) = {12, 13, 9};
Curve Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8};
Curve Loop(2) = {9, 10, 11, 12};
Plane Surface(1) = {1, 2};
Physical Surface("plate") = {1};
Physical Curve("bottom") = {1, 2};
Physical Curve("right") = {3, 4};
Physical Curve("top") = {5, 6};
Physical Curve("left") = {7, 8};
