.. _mfem_mgis_basic_tests:

Basic Tests
===========

.. contents::

TensileTest
-----------

website : https://github.com/latug0/mfem-mgis-examples/tree/master/ex1

The sources of this example live in mfem-mgis, in
``tests/UniaxialTensileTest.cxx``. They are installed in
``share/mfem-mgis/examples/ex1``.

Description:

This example is a cyclic tension-compression test on a unit cube. The
imposed axial strain goes up to 0.9 %, down to -2.1 % and back up to
1.9 %, in 100 time steps. Its test compares the results to the reference
file ``IsotropicLinearHardeningPlasticity.ref``.

.. figure:: img/ex1Start.png
    :alt: Illustration of the start of the TensileTest simulation.

.. figure:: img/ex1End.png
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

TwoLayerCube
------------

website: https://github.com/latug0/mfem-mgis-examples/tree/master/ex3

The sources of this example live in mfem-mgis, in ``tests/TwoLayerCube.cxx``.
They are installed in ``share/mfem-mgis/examples/ex3``.

Description:

Periodic unit cube made of two elastic layers. A macroscopic strain is
imposed. The solution is compared to the analytical one.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   The layers are split at x = 0.5. Material 1 fills x < 0.5. Material 2
   fills x > 0.5.

   One component of the macroscopic strain is imposed:
   Exx -> 0, Eyy -> 1, Ezz -> 2, Exy -> 3, Exz -> 4, Eyz -> 5.
   Its value is 1 for a normal component. It is √2/2 for a shear
   component, in Mandel notation.

   Solver : CGSolver

   Elastic behaviour parameters, IsotropicLinearElasticity.mfront :
   [ parameters             , material 1 , material 2 ]
   [ First Lame Coefficient , 100        , 200        ];
   [ Shear Modulus          , 75         , 150        ];

   Element:
   - Family H1
   - Order 1

Run the simulation
~~~~~~~~~~~~~~~~~~

The first command runs the default case Eyy. The second one runs the case
Exy on 4 processes:

.. code-block:: bash

   ./two_layer_cube
   mpirun -n 4 ./two_layer_cube --test-case 3

The mesh ``cube_2mat_per.mesh`` has 4x4x4 hexahedra. The mesh ``Box.med``
has 8x8x8 hexahedra. Its periodicity is described by ``Box.per``. Reading it
requires MFEM built with MED support:

.. code-block:: bash

   ./two_layer_cube --mesh Box.med

Available options
~~~~~~~~~~~~~~~~~

+----------------------------------+----------------------------------+----------------------+
| Command line                     | Description                      | Default              |
+==================================+==================================+======================+
| ``--mesh`` or ``-m``             | Mesh file                        | cube_2mat_per.mesh   |
+----------------------------------+----------------------------------+----------------------+
| ``--library`` or ``-l``          | Material library                 | src/libBehaviour.so  |
+----------------------------------+----------------------------------+----------------------+
| ``--order`` or ``-o``            | Finite element order             | 1                    |
+----------------------------------+----------------------------------+----------------------+
| ``--refinement`` or ``-r``       | Number of uniform refinements of | 0                    |
|                                  | the mesh                         |                      |
+----------------------------------+----------------------------------+----------------------+
| ``--xmax`` or ``-xm``,           | Coordinates of the upper corner  | 1                    |
| ``--ymax`` or ``-ym``,           | of the cube. They must match the |                      |
| ``--zmax`` or ``-zm``            | mesh.                            |                      |
+----------------------------------+----------------------------------+----------------------+
| ``--test-case`` or ``-t``        | Imposed component of the strain, | 1                    |
|                                  | from 0 to 5                      |                      |
+----------------------------------+----------------------------------+----------------------+
| ``--linearsolver`` or ``-ls``    | Linear solver: GMRESSolver,      | CGSolver             |
|                                  | CGSolver, UMFPackSolver,         |                      |
|                                  | MUMPSSolver, HypreFGMRES,        |                      |
|                                  | HyprePCG or HypreGMRES.          |                      |
|                                  | UMFPackSolver is sequential      |                      |
|                                  | only. MUMPSSolver and the hypre  |                      |
|                                  | solvers are parallel only.       |                      |
|                                  | HypreFGMRES uses the HypreILU    |                      |
|                                  | preconditioner. HyprePCG uses    |                      |
|                                  | the HypreDiagScale               |                      |
|                                  | preconditioner.                  |                      |
+----------------------------------+----------------------------------+----------------------+
| ``--parallel`` or ``-p``,        | Run in parallel or not           | parallel             |
| ``--no-parallel`` or ``-no-p``   |                                  |                      |
+----------------------------------+----------------------------------+----------------------+
| ``--check`` or ``-c``,           | Compare or not the solution to   | compare              |
| ``--no-check`` or ``-no-c``      | the analytical one. It is only   |                      |
|                                  | valid for the provided meshes.   |                      |
+----------------------------------+----------------------------------+----------------------+

Satoh
-----

website: https://github.com/latug0/mfem-mgis-examples/tree/master/ex5

Description:

Plate of length 1 in plane strain, clamped on its left and right boundaries.
A parabolic temperature profile is imposed along the x-axis.

.. figure:: img/SatohTest.png
    :alt: Illustration of the displacement of the plate.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   This test models a 2D plate of length 1 in plane strain clamped on the left
   and right boundaries and subjected to a parabolic temperature profile along
   the x-axis:

   - the temperature is 293.15 K on the left and right boundaries
   - the temperature is 2000 K for x = 0.5

   This example shows how to define an external state variable using an
   analytical profile.

   Solver : UMFPackSolver
   Preconditioner : None

   Thermoelastic behavior law parameters :
   [ parameters            , material ]
   [ Young Modulus         , 150e9    ];
   [ Poisson Ratio         , 0.3      ];
   [ Thermal Expansion     , 1e-5     ];
   [ Reference Temperature , 293.15   ];

   Element: 
   - Family H1
   - Order 2

Run the simulation
~~~~~~~~~~~~~~~~~~

Parameters are hardcoded in this example.

.. code-block:: bash

   ./satoh

.. note::

   The example runs sequentially. A parallel run needs ``parallel`` set to
   ``true`` in the source code and a parallel linear solver.

Ssna303 Example (2D and 3D)
---------------------------

- website 2D example: https://github.com/latug0/mfem-mgis-examples/tree/master/ex2
- website 3D example: https://github.com/latug0/mfem-mgis-examples/tree/master/ex4

Description:

Tensile test on a notched beam with a finite-strain plastic behaviour. The 2D
example ex2 is in plane strain. The :ref:`tutorial <mfem_mgis_tutorial>`
describes it. The 3D example ex4 is described below.

.. figure:: img/ssna303Start.png
    :alt: Illustration of the start of the 3D ssna303 simulation.

.. figure:: img/ssna303End.png
    :alt: Illustration of the end of the 3D ssna303 simulation.

Problem solved in 3D
~~~~~~~~~~~~~~~~~~~~

.. code:: text

   The mesh ssna303_3d.msh is made of hexahedra. Lengths are in meters.
   The mesh is 1.5e-3 thick.

   Plastic behaviour with linear isotropic hardening,
   IsotropicLinearHardeningPlasticity.mfront :
   [ parameters      , material ]
   [ Young Modulus   , 70e9     ];
   [ Poisson Ratio   , 0.34     ];
   [ Yield Stress    , 300e6    ];
   [ Hardening Slope , 10e9     ];

   Boundary conditions:
   - uy = 0 on the lower boundary y = 0
   - ux = 0 on the symmetry plane x = 0
   - uz = 0 on the symmetry plane z = 0
   - uy = 6e-3 * t on the upper boundary y = 0.03

   Time: 50 steps from t = 0 to t = 1

   Element:
   - Family H1
   - Order 1

Run the 3D simulation
~~~~~~~~~~~~~~~~~~~~~

Three executables solve this problem with different linear solvers:

- ``ssna303_3d_mumps`` uses MUMPS in parallel and UMFPack sequentially. It
  requires MFEM built with MUMPS. It also offers the FBar formulation.
- ``ssna303_3d_hypre`` uses the FGMRES solver of hypre with the BoomerAMG
  preconditioner.
- ``ssna303_3d_petsc`` uses PETSc with the configuration file ``rc_ex10p``.
  It requires MFEM built with PETSc.

.. code-block:: bash

   mpirun -n 4 ./ssna303_3d_mumps
   mpirun -n 4 ./ssna303_3d_hypre
   mpirun -n 4 ./ssna303_3d_petsc

Available options
~~~~~~~~~~~~~~~~~

+--------------------------------------+-----------------------------------+------------------------+
| Command line                         | Description                       | Default                |
+======================================+===================================+========================+
| ``--order`` or ``-o``                | Finite element order              | 1                      |
+--------------------------------------+-----------------------------------+------------------------+
| ``--nbsteps`` or ``-ns``             | Number of time steps              | 50                     |
+--------------------------------------+-----------------------------------+------------------------+
| ``--end-time`` or ``-et``            | End time. The displacement of the | 1                      |
|                                      | upper boundary is 6e-3 * t.       |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--reference-file`` or ``-rf``      | Reference values of the resultant | no comparison          |
|                                      | force on the upper boundary       |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--use-fbar`` or ``-fb``,           | Use or not the FBar formulation.  | no FBar                |
| ``--no-use-fbar`` or ``-no-fb``      | It requires MGIS built with TFEL. |                        |
|                                      | Only for ``ssna303_3d_mumps``.    |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--standard-reference-file`` or     | Reference values computed without | no comparison          |
| ``-srf``                             | FBar, compared with a larger      |                        |
|                                      | tolerance. Only for               |                        |
|                                      | ``ssna303_3d_mumps``.             |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--parallel`` or ``-p``,            | Run in parallel with MUMPS or     | parallel               |
| ``--no-parallel`` or ``-no-p``       | sequentially with UMFPack. Only   |                        |
|                                      | for ``ssna303_3d_mumps``.         |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--linearsolver`` or ``-ls``        | Linear solver. Only for           | HypreFGMRES            |
|                                      | ``ssna303_3d_hypre``.             |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--preconditioner`` or ``-pc``      | Preconditioner of the linear      | HypreBoomerAMG         |
|                                      | solver. Only for                  |                        |
|                                      | ``ssna303_3d_hypre``.             |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--refinement`` or ``-r``           | Number of uniform refinements of  | 0                      |
|                                      | the mesh. Not for                 |                        |
|                                      | ``ssna303_3d_mumps``.             |                        |
+--------------------------------------+-----------------------------------+------------------------+
| ``--use-petsc`` and                  | Use PETSc with the given          | ``rc_ex10p`` for       |
| ``--petsc-configuration-file``       | configuration file. It requires   | ``ssna303_3d_petsc``,  |
|                                      | MFEM built with PETSc. Not for    | no PETSc otherwise     |
|                                      | ``ssna303_3d_hypre``.             |                        |
+--------------------------------------+-----------------------------------+------------------------+

Tests
~~~~~

In the full test mode, ``ssna303_3d_mumps`` and ``ssna303_3d_hypre`` compute
the whole loading in 10 time steps. In the restricted test mode, they only
compute the first time step, up to 0.1. The resultant force is compared to
``ssna303_3d-force-10steps.ref``.

The test ``ssna303_3d_mumps-fbar`` does the same with FBar. It compares the
resultant force to ``ssna303_3d-force-10steps-fbar.ref``, and to the reference
values without FBar with a larger tolerance.

The test ``ssna303_3d_petsc`` always computes one time step up to 0.02. It
compares the resultant force to ``ssna303_3d-force-1step.ref``.

ConstrainedSlidingTest
----------------------

The sources of this example live in mfem-mgis, in
``tests/ConstrainedSlidingTest.cxx``.

Description:

This test reproduces the linear elasticity problem solved by MFEM Example
28 with multi-point constraints: a trapezoid is pushed into a rigid notch,
the normal displacement being constrained on the bottom and on the slanted
left boundaries, while the tangential displacement is free. A uniform
pressure is imposed on the right boundary. The solution is compared with
the reference solution obtained by solving the associated constrained
linear system with a dense LU factorization of the full KKT system, and
the Lagrange multipliers associated with the constraints are compared with
the reference values.

.. figure:: img/ConstrainedSlidingScheme.png
    :alt: Scheme of the trapezoid pushed into the rigid notch.

.. figure:: img/ConstrainedSlidingResult.png
    :alt: Deformed mesh of the trapezoid.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure 5e-2 on the right boundary (attribute 2), directed
     towards the notch
   - normal displacement constrained on the bottom (attribute 1) and on
     the slanted left boundary (attribute 4), tangential displacement
     free, through the ImposedNormalDisplacement multi-point constraint

   The mesh trapezoid.msh is a graded 16x16 grid of quadrilaterals on the
   trapezoid whose vertices are (0, 0), (1, 0), (1, 1) and (0.3, 1).

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ConstrainedSlidingTest \
       --mesh trapezoid.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --reference-file references/ConstrainedSlidingTest.ref \
       --reference-lambda-file references/ConstrainedSlidingTest-lambda.ref \
       --parallel 0 --linearsolver 2

The multi-point constraints are enforced by the
``ConstrainedNewtonSolver`` nonlinear solver, selected through the
``NonLinearSolver`` parameter of the problem. The unilateral constraints
are handled by an active-set method; the maximum number of active-set
iterations is set with the optional ``MaximumActiveSetIterations``
parameter of the solver, which defaults to 100 and must be a strictly
positive integer. The common unit-test options are accepted: ``--mesh``
(mesh file), ``--library`` (material library), ``--behaviour`` (name of
the behaviour), ``--order`` (finite element order), ``--parallel``
(sequential or parallel run) and ``--linearsolver`` (linear solver: in
sequential computations 2 selects UMFPackSolver; in parallel computations
2 selects HypreFGMRES and 3 selects MUMPSSolver, or HyprePCG when MFEM is
built without MUMPS). In sequential computations, the
``--constraint-strategy`` option selects the strategy used to enforce the
constraints: ``Elimination`` (default) or ``LagrangeMultipliers``. The other
multi-point constraint tests described below accept the same options.

ImposedNormalDisplacementTest
-----------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementTest.cxx``.

Description:

This test reproduces the problem solved by MFEM Example 28 with a non
linear resolution: a finite strain Saint Venant Kirchhoff material and an
incremental loading are used. The material parameters are such that the
small strain limit coincides with the linear problem solved by MFEM
Example 28, which allows to check the consistency between the non linear
solution and the linear reference solution. The results of the full load
resolution are exported to Paraview.

.. figure:: img/ConstrainedSlidingScheme.png
    :alt: Scheme of the trapezoid pushed into the rigid notch.

.. figure:: img/ConstrainedSlidingResult.png
    :alt: Deformed mesh of the trapezoid.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Finite strain Saint Venant Kirchhoff behaviour,
   SaintVenantKirchhoffElasticityV2.mfront :
   [ parameters       , material ]
   [ YoungModulus     , 2.5      ];
   [ PoissonRatio     , 0.25     ];

   These parameters are such that the first and the second lame
   coefficients are equal to 1, as in the linear problem.

   Boundary conditions and multi-point constraints: as in
   ConstrainedSlidingTest, with an incremental loading.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementTest \
       --mesh trapezoid.msh --library libBehaviourTest.so \
       --behaviour SaintVenantKirchhoffElasticityV2 \
       --reference-file references/ConstrainedSlidingTest.ref \
       --parallel 0 --linearsolver 2

ImposedNormalDisplacementEvolutionTest
--------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementEvolutionTest.cxx``.

Description:

This test checks that an evolving normal displacement imposed through a
multi-point constraint is correctly enforced. An evolving normal
displacement is imposed on the top boundary of a unit square, while the
normal displacement is constrained on the bottom and left boundaries. The
solution is compared with the analytical solution of the associated linear
elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y) = \left( -\frac{1}{3}\, g(t)\, x, \; g(t)\, y \right)

where :math:`g(t) = 10^{-2}\, t` is the imposed normal displacement at the
end of the time step.

.. figure:: img/ImposedNormalDisplacementEvolutionScheme.png
    :alt: Scheme of the unit square with the evolving normal displacement.

.. figure:: img/ImposedNormalDisplacementEvolutionResult.png
    :alt: Deformed mesh of the unit square.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - evolving normal displacement g(t) = 1e-2 t imposed on the top
     boundary (attribute 3)
   - normal displacement constrained on the bottom (attribute 1) and on
     the left boundary (attribute 4), tangential displacement free

   The mesh rectangle.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementEvolutionTest \
       --mesh rectangle.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ImposedNormalDisplacement3DTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacement3DTest.cxx``.

Description:

This test checks the multi-point constraints in three dimensions. An
evolving normal displacement is imposed on the top face of a unit cube,
while the normal displacement is constrained on the bottom face and on the
interiors of the left and front faces. The solution is compared with the
analytical solution of the associated linear elasticity problem, obtained
for lambda = mu = 1:

.. math::

   u(x, y, z) = \left( -\frac{1}{4}\, g(t)\, x, \;
   -\frac{1}{4}\, g(t)\, y, \; g(t)\, z \right)

where :math:`g(t) = 10^{-2}\, t` is the imposed normal displacement at the
end of the time step. The constraints on the left and front faces are
restricted to the interiors of the faces, so that the sets of nodes
associated with the constrained attributes are pairwise disjoint, as
required by the elimination strategy.

.. figure:: img/ImposedNormalDisplacement3DScheme.png
    :alt: Scheme of the unit cube with the imposed normal displacement.

.. figure:: img/ImposedNormalDisplacement3DResult.png
    :alt: Deformed mesh of the unit cube.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - evolving normal displacement g(t) = 1e-2 t imposed on the top face
     (attribute 2)
   - normal displacement constrained on the bottom face (attribute 1) and
     on the interiors of the left (attribute 3) and front (attribute 4)
     faces, tangential displacement free

   The mesh cube3d.msh is a 4x4x4 grid of hexahedra on the unit cube.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacement3DTest \
       --mesh cube3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ImposedNormalDisplacementUniaxialTensile2DTest
----------------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementUniaxialTensile2DTest.cxx``.

Description:

This test reproduces a cyclic uniaxial tensile test on a unit square in
the hypothesis of plane strain, with all the boundary conditions imposed
through multi-point constraints: the axial displacement is imposed on the
right boundary, while the normal displacement is constrained on the left
and bottom boundaries. The solution is compared with the analytical
solution of the associated linear elasticity problem, obtained for
lambda = mu = 1:

.. math::

   u(x, y) = \left( g(t)\, x, \; -\frac{1}{3}\, g(t)\, y \right)

where :math:`g(t)` is the imposed axial displacement at the end of the
time step; it goes up to 0.9 %, down to -2.1 % and back up to 1.9 %, like
in UniaxialTensileTest.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile2DScheme.png
    :alt: Scheme of the cyclic uniaxial tensile test.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile2DResult.png
    :alt: Deformed mesh at the end of the cycle.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - cyclic axial displacement imposed on the right boundary (attribute 3)
   - normal displacement constrained on the left boundary (attribute 1)
     and on the bottom boundary (attribute 2), tangential displacement
     free

   The mesh uniaxial2d.msh is a 16x16 grid on the unit square; it excludes
   the last segment of the bottom boundary, so that the blocks of
   constraints belonging to different constraints do not share degrees of
   freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 100 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementUniaxialTensile2DTest \
       --mesh uniaxial2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ImposedNormalDisplacementUniaxialTensile3DTest
----------------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedNormalDisplacementUniaxialTensile3DTest.cxx``.

Description:

This test reproduces a cyclic uniaxial tensile test on a unit cube, with
all the boundary conditions imposed through multi-point constraints: the
axial displacement is imposed on the right face, while the normal
displacement is constrained on the left, front and bottom faces. The
solution is compared with the analytical solution of the associated linear
elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y, z) = \left( g(t)\, x, \; -\frac{1}{4}\, g(t)\, y, \;
   -\frac{1}{4}\, g(t)\, z \right)

where :math:`g(t)` is the imposed axial displacement at the end of the
time step.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile3DScheme.png
    :alt: Scheme of the cyclic uniaxial tensile test on the unit cube.

.. figure:: img/ImposedNormalDisplacementUniaxialTensile3DResult.png
    :alt: Deformed mesh at the end of the cycle.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - cyclic axial displacement imposed on the right face (attribute 4)
   - normal displacement constrained on the left face (attribute 1) and
     on the partial bottom (attribute 2) and front (attribute 3) faces,
     tangential displacement free

   The mesh uniaxial3d.msh is a 4x4x4 grid of hexahedra on the unit cube;
   the bottom and front attributes are partial, so that the blocks of
   constraints belonging to different constraints do not share degrees of
   freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 100 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedNormalDisplacementUniaxialTensile3DTest \
       --mesh uniaxial3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

UniformNormalDisplacementTest
-----------------------------

The sources of this example live in mfem-mgis, in
``tests/UniformNormalDisplacementTest.cxx``.

Description:

This test checks the uniform normal displacement constraint, which states
that all the normal displacements on the constrained boundaries are equal,
the common value being unknown and resulting from the solution of the
problem. The normal displacement is uniform on the top boundary of a unit
square submitted to a uniform pressure, while the normal displacement is
constrained on the bottom and left boundaries and the right boundary is
free. The solution is compared with the analytical solution of the
associated linear elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y) = \left( \frac{p(t)\, x}{8}, \; -\frac{3\, p(t)\, y}{8} \right)

where :math:`p(t) = 0.1\, t` is the imposed pressure at the end of the
time step. The pressure is compressive, hence the top boundary moves
downward and the common normal displacement is
:math:`c(t) = -3\, p(t) / 8`, which is also recovered with the
``getUniformNormalDisplacement`` method of the constraint.

.. figure:: img/UniformNormalDisplacementScheme.png
    :alt: Scheme of the pressurised unit square with the uniform normal
      displacement.

.. figure:: img/UniformNormalDisplacementResult.png
    :alt: Deformed mesh of the unit square.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top boundary (attribute 4)
   - uniform normal displacement on the top boundary (attribute 4), through
     the UniformNormalDisplacement multi-point constraint
   - normal displacement constrained on the bottom (attribute 1) and on
     the left boundary (attribute 2), tangential displacement free

   The mesh uniform2d.msh is a 16x16 grid on the unit square; the left
   attribute is partial, so that the blocks of constraints belonging to
   different constraints do not share degrees of freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UniformNormalDisplacementTest \
       --mesh uniform2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

UniformNormalDisplacement3DTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/UniformNormalDisplacement3DTest.cxx``.

Description:

This test checks the uniform normal displacement constraint in three
dimensions. The normal displacement is uniform on the top face of a unit
cube submitted to a uniform pressure, the common value being unknown and
resulting from the solution of the problem: the normal displacement is
constrained on the bottom, front and left faces and the right and back
faces are free. The solution is compared with the analytical solution of
the associated linear elasticity problem, obtained for lambda = mu = 1:

.. math::

   u(x, y, z) = \left( \frac{p(t)\, x}{10}, \; \frac{p(t)\, y}{10}, \;
   -\frac{2\, p(t)\, z}{5} \right)

where :math:`p(t) = 0.1\, t` is the imposed pressure at the end of the
time step. The pressure is compressive, hence the top face moves downward
and the common normal displacement is
:math:`c(t) = -2\, p(t) / 5`, which is also recovered with the
``getUniformNormalDisplacement`` method of the constraint.

.. figure:: img/UniformNormalDisplacement3DScheme.png
    :alt: Scheme of the pressurised unit cube with the uniform normal
      displacement.

.. figure:: img/UniformNormalDisplacement3DResult.png
    :alt: Deformed mesh of the unit cube.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top face (attribute 4)
   - uniform normal displacement on the top face (attribute 4), through
     the UniformNormalDisplacement multi-point constraint
   - normal displacement constrained on the bottom (attribute 1), on the
     partial front (attribute 2) and on the partial left (attribute 3)
     faces, tangential displacement free; the right and back faces are
     free

   The mesh uniform3d.msh is a 4x4x4 grid of hexahedra on the unit cube;
   the front and left attributes are partial, so that the blocks of
   constraints belonging to different constraints do not share degrees of
   freedom.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UniformNormalDisplacement3DTest \
       --mesh uniform3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

FractureSurfaceTest
-------------------

The sources of this example live in mfem-mgis, in
``tests/FractureSurfaceTest.cxx``.

Description:

This test checks the fracture surface constraint, i.e. the unilateral
constraint which prescribes that the normal displacement on the right
boundary of a unit square in the hypothesis of plane strain must not
exceed an admissible maximal normal displacement. The constraint is
handled by an active-set method implemented in the
``ConstrainedNewtonSolver`` nonlinear solver: the rows of the active set
are exposed to the solver as equalities and the Lagrange multipliers
associated with the active rows are the contact pressures. Four load cases
are checked, with lambda = mu = 1:

- a compressive pressure is imposed on the right boundary, which is pushed
  inward: the gap is negative everywhere, hence the constraint is
  inactive and the solution is
  :math:`u(x, y) = (-3\, p\, x / 8, \; p\, y / 8)`;
- a compressive pressure is imposed on the top boundary: the Poisson
  effect pushes the right boundary outward, hence the constraint becomes
  active and the solution is
  :math:`u(x, y) = (0, \; -p\, y / 3)`;
- a constant admissible gap: the constraint is inactive as long as the
  Poisson effect remains below the gap and active otherwise;
- a gap growing linearly with time: the right-hand side of the active rows
  is refreshed at the beginning of each time step.

In all cases the solution is compared with the analytical solutions of the
associated linear elasticity problems to machine precision, and the
contact pressures are positive.

.. figure:: img/FractureSurfaceScheme.png
    :alt: Scheme of the fracture surface on the right boundary.

.. figure:: img/FractureSurfaceResult.png
    :alt: Deformed mesh and contact pressures of the active case.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - uniform pressure p(t) = 0.1 t on the top (attribute 4) or on the
     right (attribute 3) boundary, depending on the load case
   - fracture surface on the right boundary (attribute 3), through the
     FractureSurface multi-point constraint: n . u <= gap, the admissible
     maximal normal displacement being zero or set with the addGap method
   - normal displacement constrained on the left (attribute 1) and on the
     bottom (attribute 2) boundaries, tangential displacement free

   The mesh fracture2d.msh is a 16x16 grid on the unit square, derived
   from uniaxial2d.msh with a complete bottom boundary attribute.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./FractureSurfaceTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

RigidBodyUnilateralContactTest
------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactTest.cxx``.

Description:

This test checks the unilateral contact of the top boundary of a unit
square in the hypothesis of plane strain on a flat rigid punch described
by the implicit surface :math:`f(x, y, t) = 1 + g_0 - v\, t - y`,
descending with the constant speed :math:`v`. The normal displacement is
constrained on the left and bottom boundaries. Before the contact the
constraint is inactive and the solution vanishes; once the punch has
reached the top boundary the contact is active, the normal displacement on
the top boundary is equal to the gap and the solution is

.. math::

   u(x, y) = \left( -\frac{(h(t) - 1)\, x}{3}, \; (h(t) - 1)\, y \right)

where :math:`h(t) = 1 + g_0 - v\, t` is the height of the punch. The
recovered Lagrange multipliers are the positive contact pressures
:math:`p_c = 8\, (v\, t - g_0) / 3`. The contact normal is evaluated at the
beginning of each resolution at the reference position of the nodes and at
the time at the end of the time step, which corresponds to a small sliding
linearization; for this rigid body translating without rotating the normal
does not change.

.. figure:: img/RigidBodyUnilateralContactScheme.png
    :alt: Scheme of the descending rigid punch.

.. figure:: img/RigidBodyUnilateralContactResult.png
    :alt: Compressed block in contact with the punch.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - unilateral contact on the top boundary (attribute 4), through the
     RigidBodyUnilateralContact multi-point constraint: the rigid body
     outer surface reads f(x, y, t) = 1 + g0 - v t - y = 0, with
     g0 = 0.01 and v = 0.03; the surface and its derivatives are defined
     with the defineRigidBodyOuterSurface method
   - normal displacement constrained on the left (attribute 1) and on the
     bottom (attribute 2) boundaries, tangential displacement free

   The mesh fracture2d.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

HybridConstraintStrategyTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/HybridConstraintStrategyTest.cxx``.

Description:

This test checks the mixed enforcement strategies of the multi-point
constraints in the ``ConstrainedNewtonSolver`` nonlinear solver: the
constraints whose strategy is ``Elimination`` are enforced by elimination
and the constraints whose strategy is ``LagrangeMultipliers`` are
enforced by Lagrange multipliers, in a single Newton solve. Two load
cases are checked, with lambda = mu = 1:

- an evolving normal displacement g(t) = 1e-2 t is imposed on the top
  boundary (attribute 4) through a constraint enforced by Lagrange
  multipliers, while the normal displacement is constrained on the left
  (attribute 1) and on the bottom (attribute 2) boundaries through
  constraints enforced by elimination. The solution is compared with the
  analytical solution of the associated linear elasticity problem;
- a compressive pressure p(t) = 0.1 t is imposed on the top boundary,
  the fracture surface constraint is imposed on the right boundary
  (attribute 3) through a constraint enforced by Lagrange multipliers
  and the normal displacement is constrained on the left and bottom
  boundaries through constraints enforced by elimination. The Poisson
  effect pushes the right boundary outward, hence the fracture surface
  constraint becomes active: the solution is compared with the
  analytical solution of the associated equality constrained problem and
  the recovered Lagrange multipliers are positive.

The figures show the first load case: the scheme of the mixed strategies
and the deformed mesh at the end of the ramp.

.. figure:: img/HybridConstraintStrategyScheme.png
    :alt: Scheme of the mixed enforcement strategies.

.. figure:: img/HybridConstraintStrategyResult.png
    :alt: Deformed mesh of the unit square.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront:
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - first load case: evolving normal displacement g(t) = 1e-2 t imposed
     on the top boundary (attribute 4), through the
     ImposedNormalDisplacement multi-point constraint whose strategy is
     LagrangeMultipliers; normal displacement constrained on the left
     (attribute 1) and on the bottom (attribute 2) boundaries, tangential
     displacement free, through ImposedNormalDisplacement constraints
     whose strategy is Elimination
   - second load case: uniform pressure p(t) = 0.1 t on the top boundary
     (attribute 4); fracture surface on the right boundary (attribute 3),
     through the FractureSurface multi-point constraint whose strategy is
     LagrangeMultipliers; normal displacement constrained on the left
     (attribute 1) and on the bottom (attribute 2) boundaries, tangential
     displacement free, through ImposedNormalDisplacement constraints
     whose strategy is Elimination

   The mesh fracture2d.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./HybridConstraintStrategyTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``. A parallel
variant of the test is registered: in parallel computations, the per-node
comparison is skipped, as the dof numbering differs from the sequential
one.

ImposedPressureTest
-------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedPressureTest.cxx``.

Description:

This test checks that the uniform pressure boundary condition works as
expected: a uniform pressure is imposed on one face of a unit cube and
the results are compared to the reference file
``IsotropicLinearElasticity.ref``. The registered test case is named
``ImposedPressureTest-IsotropicLinearElasticity``.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront

   The mesh cube.mesh is a unit cube.

   Solver : UMFPackSolver

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureTest \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --reference-file references/IsotropicLinearElasticity.ref

The options are the same as for ``ConstrainedSlidingTest``.

ImposedPressureTest2
--------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedPressureTest2.cxx``.

Description:

This test checks that the prediction of the solution gives the exact
solution for a linear elastic material submitted to an external
pressure: the predicted state solves the constrained linear problem,
hence the Newton iterations converge at the first iteration.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureTest2 \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity

ImposedPressureFiniteStrainTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/ImposedPressureFiniteStrainTest.cxx``.

Description:

This test checks the finite strain formulation of the
``UniformImposedPressureBoundaryCondition`` class, which is used by default
when the boundary condition is built from parameters (see Issue 606). A unit
cube made of a Saint-Venant Kirchhoff elastic material is clamped on the
face :math:`x = 0`, the lateral displacements are imposed on the lateral
faces and a follower pressure is applied on the face :math:`x = 1`. The
exact solution is the homogeneous deformation :math:`u_x = -\alpha x`, where
:math:`\alpha` solves
:math:`(\lambda + 2\mu) (1 - \alpha) (\alpha - \alpha^2/2) = p`, and it is
compared to the computed solution. The test also checks that the nodal
forces generated by the finite strain formulation are those generated by
the small strain formulation scaled by the ratio between the deformed and
the reference areas of the loaded face, that the load stiffness matrix is
the finite difference derivative of the residual and that the finite strain
formulation is rejected under the plane stress hypothesis.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ImposedPressureFiniteStrainTest \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour SaintVenantKirchhoffElasticityV2

AxisymmetricalCalculationsTest
------------------------------

The sources of this example live in mfem-mgis, in
:code:`tests/AxisymmetricalCalculationsTest.cxx`.

Description:

This test checks the integrals performed under the axisymmetrical modelling
hypotheses (see Issue 220):

- the measure of an annulus and the resultants of a pressure and of a heat
  source, which are known exactly;
- the nodal forces of a uniform pressure applied on the whole boundary of a
  deformed solid of revolution: they are the product of the pressure and of the
  derivative of the volume of this solid. The load stiffness matrix is compared
  to finite differences, and the forms used by the prediction to the ones used
  by the resolution. Quadrangles and triangles of order 1 to 3 are used;
- the small strain formulation of the pressure, and one dimensional problems;
- the :math:`L^{2}` projection of :math:`r^{3}`, whose residual is orthogonal
  to the finite element space, and the one of a uniform function on elements
  next to the axis, which must be uniform;
- the implicit gradient regularisation of :math:`r^{2}`, compared to the exact
  solution, given by modified Bessel functions;
- the meshes and the combinations of hypotheses which must be refused.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./AxisymmetricalCalculationsTest \
       --mesh annulus2d.msh --library libBehaviourTest.so --parallel 0

NormalConstraintsTest
---------------------

The sources of this example live in mfem-mgis, in
``tests/NormalConstraintsTest.cxx``.

Description:

This test checks the constraints built from the normals of the
boundaries of a rotated cube: boundaries sharing edges, boundaries
given in any order and a flat face split into two boundaries.
Hexahedra and tetrahedra, small and large meshes are used. The results
must not depend on the partition of the mesh. It also checks that a
constraint can be added after the first time step.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./NormalConstraintsTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.

FractureSurfaceActiveSetTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/FractureSurfaceActiveSetTest.cxx``.

Description:

This test closes and opens a fracture surface several times, with a
total or a partial contact: the fracture surface, which is the right
boundary of a unit square, is alternatively closed by a pressure on the
top boundary and opened by a pressure on the fracture surface itself.
It checks that the nodes in traction are released and that the results
do not depend on the previous time steps.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./FractureSurfaceActiveSetTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the mesh is built by the test.

LagrangeMultipliersStrategyTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/LagrangeMultipliersStrategyTest.cxx``.

Description:

This test checks the constraints enforced by Lagrange multipliers with
an iterative linear solver and a loose tolerance, for a disc which
slides slightly on a unit square at each time step, for a disc on a
square whose lower part is much stiffer, for a disc on a square whose
stiffness decreases between two time steps and for a disc in contact
with a node of a symmetry plane enforced by elimination. It also checks
that redundant constraints are rejected and that very small elements
are accepted.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./LagrangeMultipliersStrategyTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.

SmallMeshConstraintTest
-----------------------

The sources of this example live in mfem-mgis, in
``tests/SmallMeshConstraintTest.cxx``.

Description:

This test is the regression test of the degeneracy check of the
constraint rows, see the review of PR 546: the entries of the rows of
the constraints enforced by Lagrange multipliers are proportional to
the area of the faces, hence they are compared to the norm of the row
and not to an absolute threshold nor to the largest entry of the
constraint matrix. A cube whose side is one micrometre, discretized
with four elements per side, is compressed with the normal displacement
being imposed on the top boundary, with both strategies, and a unit
cube whose corner elements are a million times smaller than the others
is compressed with the Lagrange multipliers strategy: the areas of the
faces of the constrained boundary span more than twelve orders of
magnitude.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront:
   [ parameters             , material ]
   [ First Lame Coefficient , 1e11     ];
   [ Shear Modulus          , 1e11     ];

   Boundary conditions:
   - the bottom boundary is clamped
   - the normal displacement is imposed on the top boundary through the
     ImposedNormalDisplacement multi-point constraint, whose strategy is
     Elimination or LagrangeMultipliers

   The meshes are built by the test: a cube of side 1e-6 m with 4x4x4
   elements and a unit cube with 3x3x3 elements whose corner elements
   are 1e-7 m wide.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 1 step from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./SmallMeshConstraintTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0

RigidBodyUnilateralContactActiveSetTest
---------------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactActiveSetTest.cxx``.

Description:

This test moves a rigid body closer to a unit square, and then away
from it. It checks that the nodes in traction are released and that the
results do not depend on the previous time steps, for a flat punch, a
cylinder and a plane in contact with a corner of the square. It also
checks a side which does not face the rigid body and a surface which is
not defined everywhere.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactActiveSetTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.

RigidBodyUnilateralContactMotionTest
------------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactMotionTest.cxx``.

Description:

This test checks the unilateral contact with a rigid body carrying a
prescribed motion. The kinematics of the moving bodies is first checked
against hand-made values: a rotating and translating line and a
translating circle. The constraint is then checked on the unit square
in the hypothesis of plane strain: a flat rigid punch, modelled by a
line translating downward, descends on the top boundary and the
solution is compared with the analytical solution; a circle translating
downward indents the top boundary: the nodal contact forces are
positive and the nodes do not penetrate the body at their deformed
position, which is guaranteed by default, where the gap is measured at
the deformed position, and the small strain solution differs from the
default one. The motion can also be added after the constraint has been
added to the problem: the contact normal is refreshed and the solution
still matches the analytical solution.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactMotionTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodyFactoryTest
--------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyFactoryTest.cxx``.

Description:

This test checks the rigid body infrastructure: the ``RigidBodyFactory``
builds the six registered bodies from parameters and refuses the
unknown names and the invalid parameters; a rigid body built by a
time-independent implicit surface accepts a rigid-body motion, while a
time-dependent one refuses it; the type-erased handle shares the body;
a rigid body can be registered at the mesh discretization level with
``addRigidBody`` and retrieved with ``getRigidBody``; finally the
unilateral contact constraint is built by the ``ConstraintFactory``
from a ``Body`` parameter, which is either a factory argument or the
name of a rigid body registered in the mesh discretization.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyFactoryTest --mesh fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodyUnilateralContactHertzTest
-----------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactHertzTest.cxx``.

Description:

This test checks the unilateral contact of a rigid circular indenter
descending with a constant speed, on the top boundary of an elastic
block in the hypothesis of plane strain, against the analytical Hertz
solutions. The indenter is defined in two ways and the checks are run
for every variant: a ``CircleRigidBody2D`` built by the
``RigidBodyFactory``, the descent being provided by the ``Motion``
parameter of the body, and a ``GeneralRigidBody2D`` built by the
implicit surface of the indenter, the descent being encoded in the time
dependence of the surface. Exploiting the mirror symmetry about the
indenter axis, only the half-domain is modelled. The contact half-width
is fitted from the squared nodal contact forces and the total contact
force, recovered from the Lagrange multipliers of the active rows and
doubled to account for the symmetry, and the vertical displacement of
the contacted nodes are compared with the analytical relations, with a
5% relative tolerance. In parallel computations, the displacement check
is skipped and the force-based checks are run on the sums reduced over
the processes.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest \
       --mesh hertz2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``RigidBodyUnilateralContactTest``.

RigidBodyUnilateralContactHertzTest3D
-------------------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyUnilateralContactHertzTest3D.cxx``.

Description:

This test is the three dimensional counterpart of the previous test: a
spherical indenter presses on the top face of an elastic block, against
the analytical Hertz relations. The indenter is defined in the same two
ways, a ``SphereRigidBody3D`` built by the ``RigidBodyFactory`` or a
``GeneralRigidBody3D`` built by the implicit surface of the indenter,
and the checks are run for every variant. Exploiting the mirror
symmetries about the indenter axis, only the quarter-domain is
modelled. The total contact force, obtained by multiplying the force
summed over the modelled quarter-domain by four, and the vertical
displacement of the contacted nodes are checked against the analytical
Hertz relations of the prescribed indentation depth, with a 5% relative
tolerance. The main linear solver is iterative, because the direct
solvers need too much memory for this mesh; the elimination linear
solver is therefore set and the nonlinear tolerance is relaxed.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyUnilateralContactHertzTest3D \
       --mesh hertz3d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 1

The options are the same as for ``RigidBodyUnilateralContactTest``.

UniformNormalDisplacementConstraintTest
---------------------------------------

The sources of this example live in mfem-mgis, in
``tests/UniformNormalDisplacementConstraintTest.cxx``.

Description:

This test checks the uniform normal displacement constraint when it
carries non uniform forces: two constrained faces of a cube, where some
processes have no node on these faces, and a spherical cavity. The
results must not depend on the partition of the mesh.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UniformNormalDisplacementConstraintTest \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the meshes are built by the test.

BoundaryConditionDisjointnessTest
---------------------------------

The sources of this example live in mfem-mgis, in
``tests/BoundaryConditionDisjointnessTest.cxx``.

Description:

This test checks that a degree of freedom involved in a multi-point
constraint cannot be handled by another multi-point constraint or by an
essential boundary condition. It also checks the accepted cases, e.g.
a contact boundary adjacent to a clamped boundary: two multi-point
constraints on adjacent boundaries sharing a corner node are accepted,
these constraints handling different degrees of freedom at this node,
and a unilateral constraint may share nodes with an essential boundary
condition.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./BoundaryConditionDisjointnessTest \
       --mesh rectangle.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

NonZeroDirichletWithConstraintTest
----------------------------------

The sources of this example live in mfem-mgis, in
``tests/NonZeroDirichletWithConstraintTest.cxx``.

Description:

This test checks that the constrained Newton solver preserves the
values of non zero Dirichlet boundary conditions in presence of
multi-point constraints. The projection of the unknowns onto the
feasible set of the constraints rebuilds the unknowns from the
particular solution of the constraints and the lifting map, which
carries no essential value: the values imposed by the Dirichlet
boundary conditions must be preserved by the projection, else they are
erased and the homogeneous problem is solved. The plate of
``dirichlet-plate.msh`` is submitted to the uniform vertical displacement
``delta`` on its top edge, imposed by a Dirichlet boundary condition,
while the normal displacement is prescribed to zero on its bottom edge
by the ``ImposedNormalDisplacement`` multi-point constraint, enforced
by Lagrange multipliers or by elimination. The solution is the uniaxial
stress state and is checked at every node, with and without prediction.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./NonZeroDirichletWithConstraintTest \
       --mesh dirichlet-plate.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

PredictionWithConstraintsTest
-----------------------------

The sources of this example live in mfem-mgis, in
``tests/PredictionWithConstraintsTest.cxx``.

Description:

This test checks the prediction in the presence of multi-point
constraints. The prediction takes the constraints into account, with
the strategies of the constraints: the constraints enforced by
elimination are eliminated in the prediction linear system and the
constraints enforced by Lagrange multipliers enter the coupled KKT
system of the prediction, whose solution yields the predicted Lagrange
multipliers, which warm start the next resolution. The test reproduces
the setup of ``ImposedNormalDisplacementEvolutionTest``: an evolving
normal displacement is imposed on the top boundary of a unit square,
while the normal displacement is constrained on the bottom and on the
left boundaries. Three cases are run: all the constraints are enforced
by elimination, the constraint imposing the evolving normal displacement
is enforced by Lagrange multipliers while the other constraints are
enforced by elimination, and all the constraints are enforced by Lagrange
multipliers. The solution is compared with the analytical solution of
the associated linear elasticity problem at every step, and the test
checks that the Newton iterations converge at the first iteration. The
test also checks that the reduced system arising from the elimination of
the constraints is solved with the elimination linear solver of the
problem, and it runs the cases with elastic moduli given in Pa, so that
the weights of the multiplier rows are checked.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PredictionWithConstraintsTest \
       --mesh rectangle.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

GlobalRowsTest
--------------

The sources of this example live in mfem-mgis, in
``tests/GlobalRowsTest.cxx``.

Description:

This test checks the global rows of the constraints enforced by Lagrange
multipliers, see issue #572. A global row is a constraint row whose
columns are numbered in the global true degrees of freedom and whose
columns span several processes: the enforcement splits it into its local
part, appended to the multiplier matrix, and its remote part, carried by
the parallel multiplier matrix as an off-diagonal entry of the coupled
KKT system. The test constraint ties the horizontal displacement of two
nodes of the mesh through a single global row emitted on the process
owning the first node. Two load cases are considered, on a unit square
in the hypothesis of plane strain: a passive case, where the tied
quantity takes the value given by the analytical solution, and an active
case, where the tied displacement is imposed through a right-hand side
different from the value taken by the unconstrained solution. Three
further cases check the generalisation of the global rows: a constraint
exposing several global rows, a constraint exposing a single global row
whose columns span three processes and a problem mixing the tie rows
synthesised from the coarse couplings and a global row.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./GlobalRowsTest --mesh uniform2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --nonlinear-solver ConstrainedNewton

The options are the same as for ``ConstrainedSlidingTest``.

GlobalRowsGuardsTest
--------------------

The sources of this example live in mfem-mgis, in
``tests/GlobalRowsGuardsTest.cxx``.

Description:

This test checks the guards checking the global rows of the constraints
enforced by Lagrange multipliers, see issue #572: a column outside the
global true dof range, a degenerate (zero) row, a right-hand side whose
size does not match the number of global rows and a local column acting
on a Dirichlet degree of freedom are rejected. These guards fire in
sequential and parallel computations alike, hence the test runs
sequentially. A positive control checks that a well-formed global row is
accepted and enforced.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./GlobalRowsGuardsTest --mesh uniform2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2 --nonlinear-solver ConstrainedNewton

The options are the same as for ``GlobalRowsTest``.

ConstraintLocalityTest
----------------------

The sources of this example live in mfem-mgis, in
``tests/ConstraintLocalityTest.cxx``.

Description:

This test checks the guard ensuring that the rows of the constraints
enforced by Lagrange multipliers are processor-local in parallel
computations, see issue #572: the multiplier rows are interleaved with
the degrees of freedom of the process owning them, hence the columns of
a multiplier row must lie in the local true dof range. A constraint
whose constraint matrix carries a column outside this range is rejected,
which reports the offending constraint, row and column. The guard fires
in parallel computations only: in sequential computations the global and
the local numberings are merged. A positive control checks that a
constraint whose rows are processor-local is accepted and that the
problem is solved.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ConstraintLocalityTest --mesh uniform2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``. A parallel
variant of the test is registered: the negative cases run under
``mpirun -n 2``, as the guard fires in parallel computations only.

StrategyParameterTest
---------------------

The sources of this example live in mfem-mgis, in
``tests/StrategyParameterTest.cxx``.

Description:

This test checks the ``Strategy`` parameter of the multi-point
constraints: the parameter reads either the name of the strategy or a
dictionary whose single key is the name of the strategy and whose value
is a dictionary of the method parameters of the strategy, for instance
``{"Strategy", {"Elimination": {"Method": "SchurComplement"}}}``. The
test checks the parsing of the accepted forms, the rejection of the
invalid forms and the fact that the methods which are not implemented
yet are rejected by the enforcement machinery with a meaningful error
message. It also checks the ``Tolerance`` method parameter of the
elimination strategy and the ``MultiplierResidualTolerance`` method
parameter of the Lagrange multipliers strategy.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./StrategyParameterTest --mesh rectangle.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

ConstraintNonRegressionTest
---------------------------

The sources of this example live in mfem-mgis, in
``tests/ConstraintNonRegressionTest.cxx``.

Description:

This file gathers the non-regression tests of the enforcement of the
multi-point constraints, of the prediction and of the convergence
criteria: each check describes the defect it covers. The checks run in
sequential and in parallel computations, on any number of processes,
unless they are restricted to one of them.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ConstraintNonRegressionTest --library libBehaviourTest.so \
       --parallel 0

Parallel variants of the test are registered, on two, three and four
processes.

NewtonSolverFacadeTest
----------------------

The sources of this example live in mfem-mgis, in
``tests/NewtonSolverFacadeTest.cxx``.

Description:

This test checks the ``NewtonSolver`` facade, which dispatches to the
unconstrained or the constrained Newton solver depending on the problem.
The facade is selected by the ``Newton`` name of the nonlinear solver
factory and is the default solver of the problems: an unconstrained
problem is solved by the unconstrained Newton solver and a problem with
multi-point constraints is solved by the constrained Newton solver,
whose Lagrange multipliers are recovered through the facade. The
explicit names ``UnconstrainedNewton`` and ``ConstrainedNewton`` select
the inner solvers directly: an unconstrained solver cannot enforce the
constraints, and a constrained solver requires at least one constraint.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./NewtonSolverFacadeTest --mesh rectangle.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

RepeatedResolutionTest
----------------------

The sources of this example live in mfem-mgis, in
``tests/RepeatedResolutionTest.cxx``.

Description:

This test checks that a non linear evolution problem can be solved
several times within the same time step and that update and revert are
correctly taken into account. The problem is solved twice per time
step, with a shared effective convergence criterion, and both
resolutions must converge to the same solution. The update and revert
operations are then checked: revert discards the state at the end of
the time step while update commits it, so that the next time step
starts from the committed state.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RepeatedResolutionTest --mesh beam-tet.mesh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

ParallelReferenceNormTest
-------------------------

The sources of this example live in mfem-mgis, in
``tests/ParallelReferenceNormTest.cxx``.

Description:

This test guards the invariant that the residual norm feeding the
reference norm of the resolution is the same on all the processes in
parallel computations. The reference norm drives the convergence
criteria, the active-set release tolerance and the multiplier residual
gate: if it were process-local, the convergence verdicts could diverge
across processes. The test loads a mesh partitioned so that one process
owns most of the elements, applies a pressure load concentrated on the
boundary owned by that process and solves one time step: the reported
reference norm must be the same on all the processes.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./ParallelReferenceNormTest --mesh fracture2d.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

UnilateralRevertSubSteppingTest
-------------------------------

The sources of this example live in mfem-mgis, in
``tests/UnilateralRevertSubSteppingTest.cxx``.

Description:

This test checks that the state of a unilateral constraint is discarded
by ``revert``, so that dividing a time step and resolving it in two
sub-steps gives the same result as resolving it directly in two time
steps from the beginning: two identical problems with a unilateral
contact on a cylinder whose centre moves linearly with time are
compared, and the intermediate and final solutions, the active-set
iteration counts and the active set after the revert must match.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./UnilateralRevertSubSteppingTest --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, except that
no mesh is given: the mesh is built by the test.

InitialPostProcessingFailureTest
--------------------------------

The sources of this example live in mfem-mgis, in
``tests/InitialPostProcessingFailureTest.cxx``.

Description:

This test checks that a failure of the initial post-processings makes
every process return from ``Simulation::run`` together: the failure of
a post-processing may be detected by one process only, and the branch
taken on the returned status must therefore be synchronised, else the
failing process and the other ones enter different collective sequences.
The test registers a post-processing whose initial post-processing
fails on the process 1 only and checks that the run returns the
unrecoverable error status on every process.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./InitialPostProcessingFailureTest --parallel 0

A parallel variant of the test is registered.

StationaryNonLinearHeatTransferTest
-----------------------------------

The sources of this example live in mfem-mgis, in
``tests/StationaryNonLinearHeatTransferTest.cxx``.

Description:

This test checks the tridimensional stationary non linear heat transfer
behaviour integrator on a unit cube. The registered test cases are named
``StationaryNonLinearHeatTransferTest-1`` and
``StationaryNonLinearHeatTransferTest-2``, with the CG and the GMRES
linear solvers.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./StationaryNonLinearHeatTransferTest \
       --mesh cube.mesh --library libBehaviourTest.so \
       --behaviour StationaryNonLinearHeatTransfer --linearsolver 1

The options are the same as for ``ConstrainedSlidingTest``.

MicromorphicDamage2DTest
------------------------

The sources of this example live in mfem-mgis, in
``tests/MicromorphicDamage2DTest.cxx``.

Description:

This test checks the bidimensional micromorphic damage behaviour
integrator on a bar, with the Miehe phase field damage behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage2DTest --mesh bar.msh \
       --library libBehaviourTest.so \
       --behaviour MiehePhaseFieldDamage --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

MicromorphicDamage2DTest2
-------------------------

The sources of this example live in mfem-mgis, in
``tests/MicromorphicDamage2DTest2.cxx``.

Description:

This test describes the failure of a bar using an alternate minimization
algorithm between a mechanical model and a model describing damage
evolution, in two dimensions, with the MicromorphicDamageII behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage2DTest2 --mesh bar.msh \
       --library libBehaviourTest.so \
       --behaviour MicromorphicDamageII --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

MicromorphicDamage3DTest
------------------------

The sources of this example live in mfem-mgis, in
``tests/MicromorphicDamage3DTest.cxx``.

Description:

This test describes the failure of a bar with a defect, using an
alternate minimization algorithm between a mechanical model and a model
describing damage evolution, in three dimensions, with the
MicromorphicDamageII behaviour.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./MicromorphicDamage3DTest --mesh bar-with-defect-3D.msh \
       --library libBehaviourTest.so \
       --behaviour MicromorphicDamageII --linearsolver 0 \
       --parallel 0

The options are the same as for ``ConstrainedSlidingTest``.

PointWiseModelTest
------------------

The sources of this example live in mfem-mgis, in
``tests/PointWiseModelTest.cxx`` and ``tests/PointWiseModelTest-2.cxx``.

Description:

These tests show how to evaluate point-wise models: the first test
evaluates a simple model of shrinkage of Uranium dioxide under
irradiation on a partial quadrature space, and the second test checks
the ``PointWiseModel`` class itself.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PointWiseModelTest --mesh bar.msh --parallel 0
   ./PointWiseModelTest-2 --mesh bar.msh --parallel 0

A parallel variant of each test is registered.

PredictionTest and PredictionTest2
----------------------------------

The sources of these examples live in mfem-mgis, in
``tests/PredictionTest.cxx`` and ``tests/PredictionTest2.cxx``.

Description:

These tests check the prediction of the unknowns at the beginning of a
time step. The second test checks that the prediction gives the exact
solution of a linear elastic problem.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./PredictionTest --mesh cube.mesh --library libBehaviourTest.so \
       --parallel 0
   ./PredictionTest2 --mesh cube.mesh --library libBehaviourTest.so \
       --parallel 0

A parallel variant of each test is registered.

LoadingEvolutionTest and LoadingEvolutionBoundaryConditionsTest
---------------------------------------------------------------

The sources of these examples live in mfem-mgis, in
``tests/LoadingEvolutionTest.cxx`` and
``tests/LoadingEvolutionBoundaryConditionsTest.cxx``.

Description:

The first test checks the loading evolution classes, the
``LoadingEvolutionFactory`` class and the ``LoadingEvolutionManager``
class. The second test checks the boundary conditions making use of
loading evolutions, the ``UniformDirichletBoundaryCondition`` and the
``UniformImposedPressureBoundaryCondition``.

BoundaryConditionFactoryTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/BoundaryConditionFactoryTest.cxx``.

Description:

This test checks the ``BoundaryConditionFactory`` class and the
``addBoundaryCondition`` method taking the name and the parameters of a
boundary condition.

ConvergenceCriteriaTest and AdditionalConvergenceCriterionTest
---------------------------------------------------------------

The sources of these examples live in mfem-mgis, in
``tests/ConvergenceCriteriaTest.cxx`` and
``tests/AdditionalConvergenceCriterionTest.cxx``.

Description:

The first test checks the ``ConvergenceCriteria`` parameter of the
non linear solvers. The second test checks the additional convergence
criteria mechanisms, on a bar meshed with tetrahedra and described by
the Saint Venant Kirchhoff behaviour.

ElementaryResidualConvergenceCriterionTest
------------------------------------------

The sources of this example live in mfem-mgis, in
``tests/ElementaryResidualConvergenceCriterionTest.cxx``.

Description:

This test checks the ``ElementaryResidualConvergenceCriterion`` class,
on a bar meshed with tetrahedra and described by the Saint Venant
Kirchhoff behaviour.

MaximumNumberOfTimeStepsTest
----------------------------

The sources of this example live in mfem-mgis, in
``tests/MaximumNumberOfTimeStepsTest.cxx``.

Description:

This test checks the maximum number of time steps performed by a call
to the ``run`` method of the ``Simulation`` class.

SubSteppingMessageTest and UnreliableResultsTest
------------------------------------------------

The sources of these examples live in mfem-mgis, in
``tests/SubSteppingMessageTest.cxx`` and
``tests/UnreliableResultsTest.cxx``.

Description:

The first test checks that, when a time step fails and is cut, the
message of the simulation describes the failed time step, not the
sub-step which replaces it. The second test checks that a simulation
whose time steps return unreliable results returns the
``unreliableResults`` status.

TimeStepValidatorSubSteppingTest
--------------------------------

The sources of this example live in mfem-mgis, in
``tests/TimeStepValidatorSubSteppingTest.cxx``.

Description:

This test checks that a time step rejected by an external validator
without a recommended increment is halved instead of aborting the
simulation: the test registers a validator which rejects the first
validation without a recommendation and accepts the following ones, and
the simulation must complete.

PerTimeStepPostProcessingTest and NonLinearEvolutionProblemPostProcessingsTest
------------------------------------------------------------------------------

The sources of these examples live in mfem-mgis, in
``tests/PerTimeStepPostProcessingTest.cxx`` and
``tests/NonLinearEvolutionProblemPostProcessingsTest.cxx``.

Description:

The first test checks that the per-time-step tasks of a
``PhysicalSystem`` post-processing are executed at every time step: the
guard used to be inverted, which silently disabled these tasks after
the initial call. The second test checks that the post-processings of a
non linear evolution problem are executed at the initial time and at
the end of the time steps.

HypreBoomerAMGTest
------------------

The sources of this example live in mfem-mgis, in
``tests/HypreBoomerAMGTest.cxx``.

Description:

This test checks the system and elasticity BoomerAMG preconditioners
built by the linear solver factory. It runs in parallel computations
only.

FiniteElementSpaceOrderingTest
------------------------------

The sources of this example live in mfem-mgis, in
``tests/FiniteElementSpaceOrderingTest.cxx``.

Description:

This test checks that the results do not depend on the ordering of the
degrees of freedom (``FiniteElementSpaceOrdering`` parameter). A cube,
clamped on the face x = 0, is loaded by a pressure on the face x = 1;
the problem is solved with the degrees of freedom ordered by nodes and
by vector dimension, and the thermodynamic forces at the integration
points and the resultant force on the clamped face must be the same.

Unit tests
----------

The following tests check the infrastructure of the library. They are
described in more details in ``tests/README.md``.

PostProSubMesh
~~~~~~~~~~~~~~

This test checks the post-processings defined on submeshes. It runs in
parallel computations only.

ParallelReadMode
~~~~~~~~~~~~~~~~

This test solves a periodic linear elasticity problem on a cube made of
two materials and compares the solution to the analytical one. The mesh
is read in the mode selected by the ``--read-mesh-mode`` option. It runs
in parallel computations only.

PartialQuadratureSpaceTest and PartialQuadratureSpaceTest2
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These tests check the ``PartialQuadratureSpace`` class, the equivalence
of partial quadrature spaces and the
``PartialQuadratureSpaceIdentifiersManager`` class.

PartialQuadratureFunctionTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``PartialQuadratureFunction`` class.

AssignValuesTest
~~~~~~~~~~~~~~~~

This test checks the ``assign_values`` function: the errors it reports,
the copies between views defined on the same mesh and the copies
between views defined on the same location of two different meshes. All
data layouts are tested: contiguous views and views with a stride.

GridFunctionTest and GridFunctionInterpolatorTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first test checks the transfer of values between grid functions and
partial quadrature functions. The second test checks the
``GridFunctionInterpolator`` class.

GridFunctionOnSubMeshTest
~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks that a grid function can only be built from partial
quadrature functions defined on all the materials or on all the
boundaries of its mesh, and that partial quadrature functions are
correctly updated from a linear field defined on another mesh.

L2ProjectionTest
~~~~~~~~~~~~~~~~

This test checks the ``computeL2Projection`` function, which projects a
partial quadrature function on a grid function.

ImplicitGradientRegularizationTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``computeImplicitGradientRegularization`` function,
which computes the implicit gradient regularization of a partial
quadrature function.

MeshDiscretizationTest and FiniteElementDiscretizationTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These tests check the ``MeshDiscretization``,
``FiniteElementDiscretization`` and ``FiniteElementSpacesManager``
classes.

AddBehaviourIntegratorTest and BehaviourIntegratorBaseTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first test checks that the non throwing version of the
``addBehaviourIntegrator`` method reports errors in the execution
context. The second test checks that the behaviour integrators reject
behaviours whose type, stress measure, symmetry or hypothesis are not
the expected ones.

BehaviourIntegratorsSelectionTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the selection of the behaviour integrators used by the
post-processings.

UseMultiMaterialNonLinearIntegratorTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks that the ``UseMultiMaterialNonLinearIntegrator``
parameter of a non linear evolution problem is taken into account.

ReferenceThermodynamicForceAmplitudeTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``ReferenceThermodynamicForceAmplitude`` parameter
for behaviours declaring several thermodynamic forces.

MaterialQuantityProviderSearchTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This test checks the search of the behaviour integrator providing a
gradient, a thermodynamic force or an internal state variable when
several behaviour integrators are defined on the same material, and the
export of the integration points results at nodes in this case.

StateManagerTest
~~~~~~~~~~~~~~~~

This test checks the ``StateManager`` class.

GeometryTest and PointsSetCurveTest
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The first test checks the ``makePointsOnCurve`` function. The second
test checks the ``PointsSetCurvesWriter`` class.

UnitTestParameters
~~~~~~~~~~~~~~~~~~

This test checks the ``Parameters`` class.

ParametersValidatorTest
~~~~~~~~~~~~~~~~~~~~~~~

This test checks the ``ParametersValidator`` class.

TimeDiscretizationTest
~~~~~~~~~~~~~~~~~~~~~~

This test checks the construction of the times of a simulation.

QPEvaluatorTest
~~~~~~~~~~~~~~~

This test checks the ``algorithm::copy`` function.
