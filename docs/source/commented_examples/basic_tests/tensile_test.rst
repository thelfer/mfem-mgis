TensileTest
===========

website : https://github.com/latug0/mfem-mgis-examples/tree/master/ex1

The sources of this example live in mfem-mgis, in
``tests/mechanics/UniaxialTensileTest.cxx``. They are installed in
``share/mfem-mgis/examples/ex1``.

Description:

This example is a cyclic tension-compression test on a unit cube. The
imposed axial strain goes up to 0.9 %, down to -2.1 % and back up to
1.9 %, in 100 time steps. Its test compares the results to the reference
file ``IsotropicLinearHardeningPlasticity.ref``.

.. figure:: ../img/ex1Start.png
    :align: center
    :alt: Illustration of the start of the TensileTest simulation.

.. figure:: ../img/ex1End.png
    :align: center
    :alt: Illustration of the end of the TensileTest simulation.

Problem Solved
~~~~~~~~~~~~~~

.. code:: text

   Plastic behaviour with linear isotropic hardening,
   IsotropicLinearHardeningPlasticity.mfront :
   [ parameters      , material ]
   [ Young Modulus   , 70e9     ];
   [ Poisson Ratio   , 0.34     ];
   [ Yield Stress    , 300e6    ];
   [ Hardening Slope , 10e9     ];

   Boundary conditions:
   - symmetry on the faces x = 0, y = 0 and z = 0
   - imposed displacement along x on the face x = 1

   Solver : CGSolver

   Element:
   - Family H1
   - Order 1

Run This Simulation
~~~~~~~~~~~~~~~~~~~

Without any option, the example runs as described above. The
``--reference-file`` option compares the results to the reference file:

.. code-block:: bash

   ./uniaxial_tensile_test
   mpirun -n 2 ./uniaxial_tensile_test
   ./uniaxial_tensile_test --reference-file IsotropicLinearHardeningPlasticity.ref

Available options
~~~~~~~~~~~~~~~~~

+----------------------------------------+------------------------------------+--------------------------------------+
| Command line                           | Description                        | Default                              |
+========================================+====================================+======================================+
| ``--mesh`` or ``-m``                   | Mesh file                          | cube.mesh                            |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--library`` or ``-l``                | Material library                   | src/libBehaviour.so                  |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--behaviour`` or ``-b``              | Name of the behaviour              | IsotropicLinearHardeningPlasticity   |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--internal-state-variable`` or       | Internal state variable saved and  | EquivalentPlasticStrain              |
| ``-isv``                               | compared to the reference file,    |                                      |
|                                        | none if empty                      |                                      |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--reference-file`` or ``-rf``        | Reference file                     | no comparison                        |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--order`` or ``-o``                  | Finite element order               | 1                                    |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--refinement`` or ``-r``             | Number of uniform refinements of   | 0                                    |
|                                        | the mesh                           |                                      |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--nbsteps`` or ``-ns``               | Number of time steps. The          | 100                                  |
|                                        | reference file must have been      |                                      |
|                                        | computed with the same number of   |                                      |
|                                        | time steps.                        |                                      |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--linearsolver`` or ``-ls``          | Linear solver: GMRESSolver,        | CGSolver                             |
|                                        | CGSolver, UMFPackSolver,           |                                      |
|                                        | MUMPSSolver, HypreFGMRES, HyprePCG |                                      |
|                                        | or HypreGMRES. UMFPackSolver is    |                                      |
|                                        | sequential only. MUMPSSolver and   |                                      |
|                                        | the hypre solvers are parallel     |                                      |
|                                        | only. HypreFGMRES uses the         |                                      |
|                                        | HypreILU preconditioner. HyprePCG  |                                      |
|                                        | uses the HypreDiagScale            |                                      |
|                                        | preconditioner.                    |                                      |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--parallel`` or ``-p``,              | Run in parallel or not             | parallel if MFEM is built            |
| ``--no-parallel`` or ``-no-p``         |                                    | with MPI                             |
+----------------------------------------+------------------------------------+--------------------------------------+
| ``--post-processing`` or ``-pp``,      | Export or not the results to       | export                               |
| ``--no-post-processing`` or ``-no-pp`` | Paraview                           |                                      |
+----------------------------------------+------------------------------------+--------------------------------------+
