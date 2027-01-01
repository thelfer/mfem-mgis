# finite element order, radial displacement at the inner boundary and at
# the outer boundary (m): Lamé solution of the pressurized pipe under the
# generalized plane strain hypothesis with a vanishing resultant axial
# force, at the end of the loading (Pi = 1.5 MPa, Pe = 10 MPa):
#
#   u_r(Ri) = Ri / E ((Pi (Ri^2 + Re^2) - 2 Pe Re^2) / (Re^2 - Ri^2)
#                     + nu Pi)
#   u_r(Re) = Re / E ((2 Pi Ri^2 - Pe (Ri^2 + Re^2)) / (Re^2 - Ri^2)
#                     + nu Pe)
#
# with Ri = 4.2e-3 m, Re = 4.7e-3 m, E = 150e9 Pa and nu = 0.3. The values
# are the same for all the finite element orders: they do not depend on the
# discretization.
1 -2.3922853932584253e-06 -2.3308479400749049e-06
2 -2.3922853932584253e-06 -2.3308479400749049e-06
3 -2.3922853932584253e-06 -2.3308479400749049e-06