# finite element order, radial displacement at the inner boundary and at
# the outer boundary (m): Lame solution of the pressurized pipe under the end
# cap effect, at the end of the loading (Pi = 1.5 MPa, Pe = 10 MPa):
#
#   u_r(Ri) = Ri / E ((Pi (Ri^2 + Re^2) - 2 Pe Re^2) / (Re^2 - Ri^2)
#                     + nu Pi - nu (Pi Ri^2 - Pe Re^2) / (Re^2 - Ri^2))
#   u_r(Re) = Re / E ((2 Pi Ri^2 - Pe (Ri^2 + Re^2)) / (Re^2 - Ri^2)
#                     + nu Pe - nu (Pi Ri^2 - Pe Re^2) / (Re^2 - Ri^2))
#
# with Ri = 4.2e-3 m, Re = 4.7e-3 m, E = 150e9 Pa and nu = 0.3. The values
# are the same for all the finite element orders: they do not depend on the
# discretization.
1 -2.025252584269662e-06 -1.920120749063669e-06
2 -2.025252584269662e-06 -1.920120749063669e-06
3 -2.025252584269662e-06 -1.920120749063669e-06
