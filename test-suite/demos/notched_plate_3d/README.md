# notched_plate_3d

Finite strain simulation of a strain rate sensitive plastic notched bar in
tension: a quarter of an AE10-6 notched specimen is pulled in tension at a
constant displacement rate and the reaction on the loaded boundary is
recorded. The material is described by the Swift/Voce/Cowper-Symonds
viscoplastic behaviour implemented in `SwiftVoce-CowperSymonds.mfront`.

## Status: no reference file yet

The displacement increment is imposed at the first iteration of the Newton
algorithm: without prediction, it is concentrated in the elements close to the
loaded boundary, which become plastic, and the algorithm diverges. The script
therefore uses the elastic prediction operator (`setPredictionPolicy`).

Generating the reference file and writing the `.check` file are all that
remain.

The behaviour's `@Epsilon 1.e-16` lies below the floor of the residual norm
reachable in double precision: `SwiftVoceCowperSymonds-parameters.txt` raises
it to `1e-9` so that the internal Newton algorithm can declare convergence.
This file must be kept in the directory where the demo is run.

## Assets

- `SwiftVoce-CowperSymonds.mfront`: the viscoplastic behaviour (compiles with
  mfront).
- `SwiftVoceCowperSymonds-parameters.txt`: MFront parameters raising the
  convergence threshold of the internal Newton algorithm (see above).
- `cross_section.geo` + `extrude_mesh3D.py`: the mesh of the plate. The
  cross section is generated with Gmsh and extruded through the thickness of
  the plate (see the `test-suite/README.md` at the root of the test-suite).
- `mesh3D.msh`: the generated mesh (first-order elements; the second-order
  serendipity elements of the original Cast3M script are not supported by
  MFEM's Gmsh reader). The material (`vtot`) and the boundaries (`bottom`,
  `left`, `rear`, `front`) are read from the `$PhysicalNames` section.
- `notched_plate_3d.py`: the script. It is written against the current python
  bindings.
