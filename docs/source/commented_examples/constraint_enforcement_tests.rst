.. _mfem_mgis_constraint_enforcement_tests:

Constraint enforcement tests
============================

The tests of the enforcement strategies of the multi-point constraints (elimination, Lagrange multipliers, hybrid), of their rows and of the machinery which handles them: see the theory manual, :ref:`Constraint enforcement <mfem_mgis_theory_constraint_enforcement>`.

.. contents::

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
    :align: center
    :alt: Scheme of the mixed enforcement strategies.

.. figure:: img/HybridConstraintStrategyResult.png
    :align: center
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
multipliers, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__. A global row is a constraint row whose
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
enforced by Lagrange multipliers, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__: a column outside the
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
computations, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__: the multiplier rows are interleaved with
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
