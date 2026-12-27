# notched_plate_3d

Finite strain simulation of a strain rate sensitive plastic notched bar in
tension. This demo is the python port of the manta example
`non_linear_behaviour/plasticity/rate_dependent_plasticity` (`test3D.py`): a
quarter of an AE10-6 notched specimen is pulled in tension at a constant
displacement rate and the reaction on the loaded boundary is recorded. The
material is described by the Swift/Voce/Cowper-Symonds viscoplastic behaviour
implemented in `SwiftVoce-CowperSymonds.mfront`.

## Status: blocked by a stack-level issue

The porting infrastructure is complete (mesh, behaviour, script), but the demo
does not run yet: it is blocked by an issue in the interaction between the
finite strain state management of MFEM/MGIS and the Hencky strain generic
interface path (`LogarithmicStrainIntegrate`), which is not covered by any
test of the MFEM/MGIS test suite. The full investigation is documented in
section 6.1 of the `manta-backport.md` audit at the root of the repository. In
short:

- the first time step "converges" to a nearly stress-free state instead of the
  loaded equilibrium state (the reaction is about 1.5 N instead of about kN);
- the second time step then always fails (the local Newton integrations reach
  the maximum number of iterations and the residual becomes NaN), whatever the
  time step size.

The behaviour's `@Epsilon 1.e-16` also lies below the floor of the residual
norm reachable in double precision: `SwiftVoceCowperSymonds-parameters.txt`
raises it to `1e-9` so that the internal Newton algorithm can declare
convergence. This file must be kept in the directory where the demo is run.

## Assets

- `SwiftVoce-CowperSymonds.mfront`: the viscoplastic behaviour (compiles with
  mfront).
- `SwiftVoceCowperSymonds-parameters.txt`: MFront parameters raising the
  convergence threshold of the internal Newton algorithm (see above).
- `cross_section.geo` + `extrude_mesh3D.py`: the mesh of the plate. The
  cross section is generated with Gmsh and extruded through the thickness of
  the plate (see the `test-suite/README.md` at the root of the test-suite).
- `mesh3D.msh`: the generated mesh (first-order elements; the second-order
  serendipity elements of the manta Cast3M script are not supported by MFEM's
  Gmsh reader). The material (`vtot`) and the boundaries (`bottom`, `left`,
  `rear`, `front`) are read from the `$PhysicalNames` section.
- `notched_plate_3d.py`: the ported script. It is written against the current
  python bindings and does not require the bindings lost by the merge.

Once the stack-level issue is fixed, generating the reference file and writing
the `.check` file are all that remain.