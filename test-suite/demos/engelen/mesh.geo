// Mesh of the `engelen` demo: a 10 mm x 10 mm square plate minus two disks of
// radius r centred at (1.25, 1) mm and (8.75, 9) mm. The geometry is the one of
// the Cast3M script `mesh.dgibi` of the original test case. The material
// (`plate`) and the boundaries (`bottom`, `right`, `top`, `left`) are tagged.
//
//     gmsh mesh.geo -2 -order 1 -format msh2 -o mesh.msh
//
// The mesh is refined around the segment joining the two arcs along which the
// plastic strain localizes. The element sizes in this band and far from it can
// be changed on the command line, e.g. `-setnumber h 5e-5 -setnumber H 3e-4`.
DefineConstant[ h = {3.5e-5, Name "element size in the band"} ];
DefineConstant[ H = {2e-4, Name "element size far from the band"} ];
l = 10e-3;
r = 1.6164467204334325e-3;
// centres of the disks
x1 = 1.25e-3;
y1 = 1e-3;
x2 = l - x1;
y2 = l - y1;
Point(1) = {x1 + Sqrt(r * r - y1 * y1), 0, 0, H};
Point(2) = {l, 0, 0, H};
Point(3) = {l, y2 - Sqrt(r * r - (l - x2) * (l - x2)), 0, H};
Point(4) = {x2 - Sqrt(r * r - (l - y2) * (l - y2)), l, 0, H};
Point(5) = {0, l, 0, H};
Point(6) = {0, y1 + Sqrt(r * r - x1 * x1), 0, H};
Point(7) = {x1, y1, 0, H};
Point(8) = {x2, y2, 0, H};
// middles of the arcs
Point(9) = {x1 + r * Cos(Pi / 4), y1 + r * Sin(Pi / 4), 0, H};
Point(10) = {x2 - r * Cos(Pi / 4), y2 - r * Sin(Pi / 4), 0, H};
Line(1) = {1, 2};
Line(2) = {2, 3};
Circle(3) = {3, 8, 10};
Circle(4) = {10, 8, 4};
Line(5) = {4, 5};
Line(6) = {5, 6};
Circle(7) = {6, 7, 9};
Circle(8) = {9, 7, 1};
Curve Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8};
Plane Surface(1) = {1};
// size of the elements: h up to 0.7 mm from the segment, H beyond 2.5 mm
Point(11) = {2.84e-3, 1.2e-3, 0, h};
Point(12) = {l - 2.84e-3, l - 1.2e-3, 0, h};
Line(9) = {11, 12};
Field[1] = Distance;
Field[1].CurvesList = {9};
Field[1].Sampling = 200;
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = h;
Field[2].SizeMax = H;
Field[2].DistMin = 0.7e-3;
Field[2].DistMax = 2.5e-3;
Background Field = 2;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Physical Surface("plate") = {1};
Physical Curve("bottom") = {1};
Physical Curve("right") = {2};
Physical Curve("top") = {5};
Physical Curve("left") = {6};
