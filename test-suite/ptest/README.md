# MFEM/MGIS ptest test-suite

This directory contains the reproduction in python of the test cases of the
mtest ptest suite (``mtest/tests/ptest``), run through the python bindings
of MFEM/MGIS. Each sub-directory reproduces a family of ptest cases and
follows the convention used by TFEL: it contains the source files and a
`.check` file that is run by [tfel-check](https://tfel.readthedocs.io).

The audit commented on issue #622 lists the ptest cases that can be
reproduced and the prerequisites that block the others. The tridimensional
reproduction is documented in the same issue: the pressurized pipe is
modelled as a sector of hollow cylinder. Most cases are reproduced under
the axisymmetrical hypothesis: the pipe is modelled as its meridian
section, which removes the rigid body modes of the full cylinder. The
tridimensional cases (`pressurized-pipe-3d`, `pressurized-pipe-end-cap-3d`,
`pressurized-pipe-tightpipe-3d` and `pressurized-pipe-orthotropic-3d`)
reproduce the elasticity, end cap, tight pipe and orthotropic families
under the `Tridimensional` hypothesis, on the 22.5 degree sector wedge of
the tridimensional prototype.

## Running the test-suite

The test-suite is run with tfel-check, as the demo test-suite:

```bash
cd <prefix>/share/mfem-mgis/test-suite/ptest
tfel-check
```

See the README at the root of the test-suite for the substitutions and the
python path.

## Cases

- `pressurized-pipe`: the castem elasticity test cases of the ptest suite
  (`castemelasticity-linear`, `castemelasticity-quadratic`,
  `castemelasticity-cubic`, `castemisotropic-elastic-linear` and
  `castemisotropic-elastic-quadratic`): a pressurized pipe made of a linear
  elastic material, with a vanishing resultant axial force. The pipe is
  modelled under the `Axisymmetrical` hypothesis at the finite element
  orders 1, 2 and 3, following the `Linear`, `Quadratic` and `Cubic`
  element types of the ptest cases. The radial displacements at the inner
  and outer boundaries are compared to the Lamé solution, with the
  tolerances of the ptest function tests, and the stress profiles computed
  at the Gauss points, whose coordinates are returned by the
  `getCoordinates` function, are compared to the reference profiles shipped
  with mtest, with the tolerances of the ptest profile tests (1e-4 Pa for
  the linear order, 1e-3 Pa for the quadratic order). The cubic order has
  no reference profile and the ptest cases do not check strain profiles.
- `pressurized-pipe-end-cap`: the end cap effect test cases of the ptest
  suite (`castemisotropic-elastic2-linear` and
  `castemisotropic-elastic2-quadratic`): the same pipe and the same
  pressures, but the pipe is closed by the end caps, so that the resultant
  axial force is `Pi pi Ri^2 - Pe pi Re^2`. For an isotropic material the
  axial stress is uniform, which is exact: the end cap effect is
  reproduced by a uniform pressure `Q = -sigma_zz` over the top boundary.
  The radial displacements are compared to the Lamé solution under the end
  cap effect, with the tolerance of the ptest function tests (1e-10 m),
  and the stress profile of the quadratic run is compared to the reference
  profile shipped with mtest, with the tolerance of the ptest profile test
  (1e-3 Pa). The linear and cubic orders have no reference profile.
- `pressurized-pipe-tightpipe`: the tight pipe test cases of the ptest
  suite (`castemtightpipe-linear`, `castemtightpipe-quadratic`,
  `castemtightpipe-gd-linear` and `castemtightpipe-gd-quadratic`): the pipe
  is closed and filled with an ideal gas which is heated up: at constant
  volume the ideal gas law reduces the inner pressure to
  `Pi(t) = P0 T(t) / T0`, a plain loading evolution. The small strain runs
  use the castem `Elasticity` behaviour and the finite strain runs (`gd`)
  the castem `LogarithmicStrainElasticity` behaviour, the multidimensional
  counterpart of the `LogarithmicStrain1D` wrapper of the ptest cases: the
  same Hencky strain measure. The finite strain corrections are of the
  order of the strains and are absorbed by the tolerance of the ptest
  function tests (5e-10 m). The ptest tight pipe cases check displacements
  only: there is no profile check to reproduce.
- `pressurized-pipe-orthotropic`: the orthotropic elastic test cases of the
  ptest suite (`castemorthotropic-elastic-linear` and
  `castemorthotropic-elastic-quadratic`): the same pipe made of an
  orthotropic material, loaded by inner and outer pressures with a
  vanishing resultant axial force. The stress and strain profiles are
  computed at the Gauss points, whose coordinates are returned by the
  `getCoordinates` function applied to the quadrature space of the
  material, and compared row by row with the reference profiles shipped
  with mtest, with the tolerances of the ptest profile tests (1e-3 Pa for
  the stresses and 1e-14 for the strains). The material axes are aligned
  with the cylindrical directions: the rotation matrix is the uniform
  identity matrix (the field mechanism, which supports position-dependent
  material axes, is not required by the axisymmetrical cases: see the note
  commented on issue #622). The `ShearModulus12` property, which the ptest
  cases do not declare, has no influence on the solution by symmetry of
  the axisymmetrical solution: a fake value is computed with the isotropic
  formula. The original ptest cases are shipped alongside the script for
  reference.
- `pressurized-pipe-3d`: the castem elasticity test cases reproduced in
  three dimensions under the `Tridimensional` hypothesis: the pipe is
  modelled as a 22.5 degree sector wedge, which removes the rigid body
  modes of the full cylinder through the symmetry boundary conditions
  (`ImposedNormalDisplacement` on the two flat faces, which are not
  aligned with the cartesian axes). The radial displacements at the inner
  and outer boundaries are compared to the Lamé solution, with the mean
  values over the nodes away from the constrained bottom face: the
  tridimensional discretization of the wedge is much less accurate than
  the axisymmetrical one, since the curved boundaries are approximated by
  straight faces on the first-order mesh (geometric error: 1.1e-8 m at the
  linear order, 1.6e-9 m at the quadratic and cubic orders), so the
  tolerances are larger than those of the ptest function tests. The stress
  profile checks are not reproduced: the Gauss points of the unstructured
  wedge mesh do not align with any reference profile.
- `pressurized-pipe-end-cap-3d`: the end cap effect test cases reproduced in
  three dimensions under the `Tridimensional` hypothesis: the same sector
  wedge as `pressurized-pipe-3d`, with a uniform pressure `Q = -sigma_zz`
  over the top boundary to reproduce the end cap effect. The radial
  displacements are compared to the Lamé solution under the end cap effect,
  with the mean values over the nodes away from the constrained bottom face:
  the tolerances are dominated by the geometric error of the wedge mesh (5e-8
  m at the linear order, 1e-8 m at the quadratic and cubic orders), larger
  than those of the ptest function tests. The stress profile checks are not
  reproduced: the Gauss points of the unstructured wedge mesh do not align
  with any reference profile.
- `pressurized-pipe-tightpipe-3d`: the tight pipe test cases reproduced in
  three dimensions under the `Tridimensional` hypothesis: the pipe is closed
  and filled with an ideal gas which is heated up (`Pi(t) = P0 T(t) / T0`),
  with the end cap pressure over the top boundary. The small strain runs use
  the castem `Elasticity` behaviour and the finite strain runs use the
  castem `LogarithmicStrainElasticity` behaviour (the same Hencky strain
  measure). The radial displacements are compared to the Lamé solution under
  the end cap effect at the end of the heating: the displacements being
  small (about 5e-8 m, the heating pressure being low), the geometric error
  of the wedge mesh is small too (3.1e-10 m at the linear order, 3.7e-11 m
  at the quadratic order), so the tolerances are 2e-9 m and 5e-10 m. The
  finite strain corrections are of the order of the strains and are absorbed.
- `pressurized-pipe-orthotropic-3d`: the orthotropic elastic test cases
  reproduced in three dimensions under the `Tridimensional` hypothesis. The
  material axes are aligned with the cylindrical directions through the
  field-based rotation matrix: the first material axis is the radial
  direction `e_r(theta)`, given as a field over the quadrature space of the
  material, the second is the fixed axial direction `e_z` and the third is
  their vector cross product. This is the tridimensional use of the field
  mechanism mentioned in the note commented on issue #622. The radial
  displacements are compared to the analytical solution of the orthotropic
  thick-walled cylinder under the generalized plane strain hypothesis with a
  vanishing resultant axial force: the tolerances are dominated by the
  geometric error of the wedge mesh (1.8e-8 m at the linear order, 2.8e-9 m
  at the quadratic order). The stress and strain profile checks are not
  reproduced: the Gauss points of the unstructured wedge mesh do not align
  with any reference profile. The shear moduli, which the ptest cases do not
  declare, have no influence on the solution: fake values are computed with
  the isotropic formula. The original ptest cases are shipped alongside the
  script for reference.

## Remaining cases

The audit commented on issue #622 lists the remaining ptest cases and the
prerequisites that block them:

- the orthotropic cases with an imposed axial force
  (`castemorthotropic-elastic2-*`) are exact only under the
  `AxisymmetricalGeneralisedPlaneStrain` hypothesis, whose behaviour
  integrator factory is still commented out;
- the thermoelastic cases (`castemisotropic-thermoelastic-*` and
  `castemorthotropic-thermoelastic-*`) require small thermoelastic
  behaviours and a way to refresh an external state variable field between
  time steps;
- the cases with an imposed inner radius
  (`castemelasticity-imposedinnerradius-linear`) require an evolving normal
  displacement, which cannot cross the python boundary yet;
- the cases with a mandrel (`castemelasticity-imposedmandrelradius-*`)
  require an evolving rigid mandrel, which is not available;
- the `norton*` cases are broken upstream (see the audit).