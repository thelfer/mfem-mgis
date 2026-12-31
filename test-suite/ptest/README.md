# MFEM/MGIS ptest test-suite

This directory contains the reproduction in python of the test cases of the
mtest ptest suite (``mtest/tests/ptest``), run through the python bindings
of MFEM/MGIS. Each sub-directory reproduces a family of ptest cases and
follows the convention used by TFEL: it contains the source files and a
`.check` file that is run by [tfel-check](https://tfel.readthedocs.io).

The audit commented on issue #622 lists the ptest cases that can be
reproduced and the prerequisites that block the others. The tridimensional
reproduction is documented in the same issue: the pressurized pipe is
modelled as a sector of hollow cylinder. Here the cases are reproduced
under the axisymmetrical hypothesis: the pipe is modelled as its meridian
section, which removes the rigid body modes of the full cylinder.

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
  tolerances of the ptest function tests. The stress profile checks of the
  ptest cases are not reproduced yet: the coordinates of the integration
  points are not exposed to python.