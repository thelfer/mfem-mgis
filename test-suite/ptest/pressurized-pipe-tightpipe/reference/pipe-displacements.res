# finite strain flag, finite element order, radial displacement at the
# inner boundary and at the outer boundary (m): Lamé solution of the
# pressurized pipe under the end cap effect, at the end of the heating
# (Pi = 1e5 * 693.15 / 293.15 Pa, Pe = 0):
#
#   u_r(Ri) = Ri / E ((Pi (Ri^2 + Re^2) - 2 Pe Re^2) / (Re^2 - Ri^2)
#                     + nu Pi - nu (Pi Ri^2 - Pe Re^2) / (Re^2 - Ri^2))
#   u_r(Re) = Re / E ((2 Pi Ri^2 - Pe (Ri^2 + Re^2)) / (Re^2 - Ri^2)
#                     + nu Pe - nu (Pi Ri^2 - Pe Re^2) / (Re^2 - Ri^2))
#
# with Ri = 4.2e-3 m, Re = 4.7e-3 m, E = 150e9 Pa and nu = 0.3. These are
# the reference formulas of the castemtightpipe ptest cases: the finite
# strain corrections are of the order of the strains (1e-5) and are
# absorbed by the 5e-10 m tolerance. The first column is zero for the small
# strain runs (Elasticity) and one for the finite strain runs
# (LogarithmicStrainElasticity). The values are the same for all the runs:
# they do not depend on the discretization.
0 1 5.3221941338464178e-08 4.9926534186011272e-08
0 2 5.3221941338464178e-08 4.9926534186011272e-08
1 1 5.3221941338464178e-08 4.9926534186011272e-08
1 2 5.3221941338464178e-08 4.9926534186011272e-08