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
``NonLinearSolver`` parameter of the problem. The common unit-test
options are accepted: ``--mesh`` (mesh file), ``--library`` (material
library), ``--behaviour`` (name of the behaviour), ``--order`` (finite
element order), ``--parallel`` (sequential or parallel run) and
``--linearsolver`` (linear solver: in sequential computations 2 selects
UMFPackSolver; in parallel computations 2 selects HypreFGMRES and 3
selects MUMPSSolver, or HyprePCG when MFEM is built without MUMPS). The
other multi-point constraint tests described below accept the same
options.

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
    :alt: Undeformed and deformed meshes of the unit cube side by side.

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
    :alt: Undeformed and deformed meshes at the end of the cycle side by side.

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
    :alt: Undeformed and deformed meshes of the pressurised unit cube side by side.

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
:math:`p_c = 8\, (v\, t - g_0) / 3`. The contact normal is frozen at its
initial evaluation, which corresponds to a small sliding linearization;
for this rigid body translating without rotating the frozen normal is
exact.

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

RigidBodyFrictionTest
---------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyFrictionTest.cxx``.

Description:

This test checks the Coulomb friction of the unilateral contact of the
bottom boundary of a unit square in the hypothesis of plane strain on a
flat rigid foundation rising with a constant speed. The block is
compressed by the normal displacement imposed on the top boundary and
sheared by the normal displacement imposed on the right boundary, which
squeezes it against the foundation. The friction is selected by the
``FrictionModel`` parameter of the ``RigidBodyUnilateralContact``
constraint: Coulomb model, resolution method and friction coefficient.
The Coulomb friction model exposes six resolution methods, selected by the
``Method`` key of the model dictionary: ``FrictionForce``,
``FixedMultiplier``, ``Regularized``, ``SemiSmoothNewton``,
``PrimalDualActiveSet`` and ``AugmentedLagrangian``. This test checks the
five lagged rigid-body methods; ``AugmentedLagrangian`` is checked by the
three dimensional benchmark ``Cast3MCoulomb3DTest`` below, and the grammar of
the whole set is checked by ``RigidBodyFrictionModelTest``. With the
``Regularized``
method, in the stick regime, i.e. when the shear stress at the interface
remains below the Coulomb bound, the regularized law behaves as a stiff
tangential spring, hence the interface slip is proportional to the
regularization parameter and inversely proportional to the friction
coefficient; in the slip regime the friction force saturates at the
Coulomb bound and any increment of the drive is converted into slip.
With the ``FrictionForce`` method, the stick is enforced by tangential
rows locking the tangential displacement of the contacted nodes and the
slip is released with the saturated friction traction applied as a lagged
nodal force: the interface slip in the stick regime is the tangential
displacement of the contacted nodes when they enter the active set,
identical for both friction coefficients, and the slip increment to
drive increment ratio is one in the slip regime. With the
``FixedMultiplier`` method, restricted to the Lagrange-multipliers
strategy, the saturated traction is prescribed through the multiplier of
the tangential rows: the interface slip in the stick regime is identical
to the ``FrictionForce`` one. The ``SemiSmoothNewton`` method writes the
Coulomb law as a semismooth complementarity equation and resolves it by a
semismooth Newton iteration on the coupled system, the contact forces being
first-class unknowns; the tangential multipliers are either eliminated, the
saturated friction force being coupled to the normal multiplier, or
prescribed, the tangential rows being replaced by Dirichlet rows on the
multiplier increments. The ``PrimalDualActiveSet`` method resolves the
friction active set by an active-set iteration: an elastic-plastic predictor,
the radial return of the tangential interface the plastic slip being the
permanent part of the slip, followed by a refinement phase exposing the
tangential rows of the sticking nodes, iterated until the friction state
stabilizes. The ``AugmentedLagrangian`` method is the nested Uzawa augmented
Lagrangian method: the contact reaction is the elastic predictor of the
lagged reaction projected onto the Coulomb cone, resolved by an outer Uzawa
iteration, and it exposes no constraint row. An analytical displacement field
is not
available: the uniform shear stress which would transmit the tangential
drive to the foundation entails a shear traction on the free lateral
boundaries, hence the checks are relational. The contact is checked when
it is enforced by Lagrange multipliers and when it is enforced by
elimination, for which the two estimates of the normal contact
multipliers selected by the ``MultiplierEstimate`` method parameter of
the ``Elimination`` strategy converge to the same interface slip.

.. figure:: img/RigidBodyFrictionScheme.png
    :alt: Scheme of the block sheared on a rising rigid foundation with friction.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, IsotropicLinearElasticity.mfront :
   [ parameters             , material ]
   [ First Lame Coefficient , 1.0      ];
   [ Shear Modulus          , 1.0      ];

   Boundary conditions:
   - unilateral contact with friction on the bottom boundary (attribute 2),
     through the RigidBodyUnilateralContact multi-point constraint: the
     rigid foundation outer surface reads f(x, y, t) = v_f t - y = 0, with
     v_f = 0.03, over-closed from the start; the friction is the Coulomb
     model with the Regularized resolution method, the friction
     coefficient and the regularization parameter eps = 1e-3
   - normal compression -g0 t imposed on the top boundary (attribute 4),
     with g0 = 0.01
   - tangential drive delta t imposed on the right boundary (attribute 3),
     delta = 0.002 in the stick regime and 0.05, 0.1 in the slip regime

   The mesh fracture2d.msh is a 16x16 grid on the unit square.

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 5 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyFrictionTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``. The cases
where the contact is enforced by Lagrange multipliers are sequential-only,
as constraints enforced by Lagrange multipliers are sequential-only; the
parallel variant of the test runs the cases where the contact is enforced
by elimination, where the per-node comparison is skipped, as in
``FractureSurfaceTest``:

.. code-block:: bash

   mpirun -n 2 ./RigidBodyFrictionTest \
       --mesh fracture2d.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 1 --linearsolver 3

Cast3MContact3DjeuTest
----------------------

The sources of this example live in mfem-mgis, in
``tests/Cast3MContact3DjeuTest.cxx``.

Description:

This test reproduces the Cast3M test case Contact3Djeu: a three dimensional
cube in frictionless unilateral contact with a rigid floor, with an initial
gap. The cube is pressed onto the floor by an imposed vertical displacement
on the top face. The solution is compared with the analytical uniform
uniaxial compression state of the Cast3M test case, which is exact for the
discrete problem, with the tolerance of the Cast3M test case on the maximum
relative error (1e-4).

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, the Lamé coefficients being set from the test
   case values (E = 1.0e3, nu = 0.3).

   The cube spans [-5, 5] along x, [0, 10] along y and [0.101, 10.101] along
   z, discretized with the uniform 7x7x7 grid of trilinear hexahedra of
   contact3djeu-cube.msh (343 CUB8 elements), as in the Cast3M test case.

   Boundary conditions:
   - frictionless unilateral contact on the bottom face (attribute 1),
     through the RigidBodyUnilateralContact constraint: the rigid floor outer
     surface reads f(x, y, z, t) = 1e-3 - z, the JEU 1e-3 parameter of the
     Cast3M contact model; the initial gap of the bottom face nodes is 0.1
   - vertical displacement -0.101 ramped over [0, 1] on the top face
     (attribute 2)
   - horizontal displacement zero on the face x = -5 (attribute 3, component
     x) and on the face y = 0 (attribute 4, component y)

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./Cast3MContact3DjeuTest \
       --mesh contact3djeu-cube.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.

Cast3MCoulomb3DTest
-------------------

The sources of this example live in mfem-mgis, in
``tests/Cast3MCoulomb3DTest.cxx``.

Description:

This test reproduces the Cast3M test case Coulomb3D: a three dimensional
block in unilateral contact with Coulomb friction on a rigid floor, pressed
onto the floor and then sheared into partial sliding. The contact is checked
to be not transverse, the Coulomb bound to be satisfied, the deformed bottom
face not to transverse the floor and sliding to actually occur, as in the
Cast3M test case. The friction resolution method and its parameters are
selected through the command line; the default is the ``Regularized`` method.
The ``AugmentedLagrangian`` method, which exposes no constraint row, is
checked here: the nodal normal reactions match the Cast3M reference, the
Coulomb bound excess is at machine precision and there is no penetration.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour, the Lamé coefficients being set from the test
   case values (E = 1.0e1, nu = 0.32).

   The block occupies [-5, 5] x [0, 10] x [0.1, 8.1], discretized with the
   uniform 17x17x17 grid of trilinear hexahedra of coulomb3d-block.msh
   (4913 CUB8 elements), as in the Cast3M test case.

   Boundary conditions:
   - unilateral contact with Coulomb friction (mu = 0.2) on the bottom face
     (attribute 1), through the RigidBodyUnilateralContact constraint: the
     rigid floor outer surface is the plane z = 0, the initial gap is 0.1
   - the three components of the displacement are prescribed on the top face
     (attribute 2): the vertical displacement is ramped to -0.5 over [0, 1]
     and held (press phase), then the horizontal displacement is ramped to
     +0.6 over [1, 2] (shear phase)

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 32 steps over [0, 2]

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./Cast3MCoulomb3DTest \
       --mesh coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

   # any friction resolution method, e.g. the augmented Lagrangian:
   ./Cast3MCoulomb3DTest --friction-method AugmentedLagrangian \
       --mesh coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 --linearsolver 2

   # the augmented Lagrangian outer iteration is accelerated by default
   # with UAnderson (see issue #558), converging to the same solution
   # roughly twice as fast; --friction-acceleration None disables it:
   ./Cast3MCoulomb3DTest --friction-method AugmentedLagrangian \
       --friction-acceleration None \
       --mesh coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 --linearsolver 2

   # the default UAnderson acceleration is tuned by the Anderson method
   # order (the number of stored iterates combined, 4 by default) and the
   # Anderson alternance order (the mixing period, 2 by default):
   ./Cast3MCoulomb3DTest --friction-method AugmentedLagrangian \
       --friction-anderson-method-order 4 --friction-anderson-alternance 2 \
       --mesh coulomb3d-block.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 --linearsolver 2

    # --friction-acceleration selects any of the acceleration algorithms of
    # the theory manual (CrossSecant, UAnderson, Steffensen, Secant,
    # AlternateSecant, Alternate2Delta, AlternateDelta2, CrossedDelta2,
    # Crossed2Delta, IronsTuck, Castem); their tuning parameters (trigger,
    # period, degeneracy scale) are set through the corresponding options:
    ./Cast3MCoulomb3DTest --friction-method AugmentedLagrangian \
        --friction-acceleration Steffensen --friction-acceleration-trigger 3 \
        --mesh coulomb3d-block.msh --library libBehaviourTest.so \
        --behaviour IsotropicLinearElasticity --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, plus
``--friction-method``, ``--friction-regularization``,
``--friction-tangential-stiffness``, ``--friction-acceleration``,
``--friction-anderson-method-order``, ``--friction-anderson-alternance``,
``--friction-uzawa-tolerance``, ``--friction-acceleration-trigger``,
``--friction-acceleration-period`` and
``--friction-acceleration-epsilon``.

CodeAsterSSNV128Test
--------------------

The sources of this example live in mfem-mgis, in
``tests/CodeAsterSSNV128Test.cxx``.

Description:

This test reproduces the code_aster test SSNV128A: a square plate in
unilateral contact with friction on a rigid foundation, subjected to a
pressure on the top edge and on the left edge. The reference values are the
external reference displacements of the five bottom edge nodes checked by the
code_aster test, with its 5% tolerance. The friction resolution method is
selected through the command line; the default is the ``PrimalDualActiveSet``
method.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Linear elastic behaviour of steel under plane strain (E = 1.3e11, nu = 0.2).

   The plate occupies [0, 0.04]^2, discretized with the uniform 32x10 grid of
   bilinear quadrangles of ssnv128-plate.msh, as in the code_aster test.

   Boundary conditions:
   - unilateral contact with Coulomb friction (mu = 1) on the bottom edge
     (attribute 1), through the RigidBodyUnilateralContact constraint: the
     rigid foundation outer surface is f(x, y, t) = -y; the last bottom
     segment carries the attribute 5 so that the corner node (0.04, 0) is
     excluded from the contact rows
   - pressure 5.0e7 on the top edge (attribute 3) and 1.5e8 on the left edge
     (attribute 2), ramped over [0, 1]
   - normal displacement zero on the right edge (attribute 4)
   - the corner node is blocked vertically by an
     ImposedDirichletBoundaryConditionAtClosestNode

   Solver : ConstrainedNewton, UMFPackSolver

   Element:
   - Family H1
   - Order 1

   Time: 10 steps from t = 0 to t = 1

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./CodeAsterSSNV128Test \
       --mesh ssnv128-plate.msh --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity \
       --parallel 0 --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``, plus
``--friction-method``, ``--friction-regularization`` and
``--friction-tangential-stiffness``. The Lagrange-multiplier enforcement of
the contact makes the test sequential-only.

RigidBodyFrictionModelTest
--------------------------

The sources of this example live in mfem-mgis, in
``tests/RigidBodyFrictionModelTest.cxx``.

Description:

This test checks the grammar of the ``FrictionModel`` parameter of the
``RigidBodyUnilateralContact`` constraint: the value is a dictionary with a
single key, the name of the friction model (``Coulomb``), associated with a
dictionary of the parameters of the model. It checks the acceptance and the
rejection of the ``Method`` key (selecting the friction resolution method
among ``FrictionForce``, ``FixedMultiplier``, ``Regularized``,
``SemiSmoothNewton``, ``PrimalDualActiveSet`` and ``AugmentedLagrangian``),
of the ``FrictionCoefficient``, ``Regularization``, ``TangentialStiffness``,
``TangentialMultiplier``, ``PenaltyStrategy``, ``PenaltyFactor``,
``Acceleration``, ``AndersonMethodOrder``, ``AndersonAlternance``,
``AccelerationTrigger``, ``AccelerationPeriod``, ``AccelerationEpsilon`` and
``UzawaTolerance`` keys and of their mutual constraints (for example
``FixedFactor`` requires ``PenaltyFactor``, and ``PenaltyFactor``,
``Acceleration``, ``UzawaTolerance`` and the Anderson parameters are rejected
for the other methods; the Anderson parameters are accepted only with the
``UAnderson`` acceleration and the trigger, period and degeneracy scale
parameters only with a selected acceleration algorithm). The resolution tests
are in ``RigidBodyFrictionTest`` and in the benchmark tests above.

Problem solved
~~~~~~~~~~~~~~

.. code:: text

   Parameter grammar: no physical problem is solved except for the behavioral
   checks of the selected resolution method, which reuse the
   RigidBodyFrictionTest setup.

Run the simulation
~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./RigidBodyFrictionModelTest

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
  the recovered Lagrange multipliers are the positive contact pressures.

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

The options are the same as for ``ConstrainedSlidingTest``. Only
sequential computations are supported, as constraints enforced by
Lagrange multipliers are sequential-only.
