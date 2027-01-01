# finite element order, radial displacement at the inner boundary and at
# the outer boundary (m): analytical solution of the orthotropic pressurized
# pipe under the generalized plane strain hypothesis with a vanishing
# resultant axial force, at the end of the loading (Pi = 30 MPa, Pe = 15
# MPa). The material axes are aligned with the cylindrical directions (r, z,
# theta): u_r = A r^p + B r^-p + c r with p^2 = C22/C00 and c = (C01 - C12)
# eps / (C00 (p^2 - 1)), the constants A, B and eps being fixed by
# sigma_rr(Ri) = -Pi, sigma_rr(Re) = -Pe and int sigma_zz r dr = 0, with C
# the 3x3 normal block of the stiffness tensor (indices 0, 1, 2 = r, z,
# theta) built with the TFEL convention. With Ri = 4.2e-3 m, Re = 4.7e-3 m,
# E1 = 170e9 Pa, E2 = 100e9 Pa, E3 = 130e9 Pa, nu12 = 0.3, nu13 = 0.2 and
# nu23 = 0.4. The values are the same for all the finite element orders:
# they do not depend on the discretization.
1 3.979008895194697e-06 3.848785250793557e-06
2 3.979008895194697e-06 3.848785250793557e-06
