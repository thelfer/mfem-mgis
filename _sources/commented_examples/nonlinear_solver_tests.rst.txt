.. _mfem_mgis_nonlinear_solver_tests:

Nonlinear solver tests
======================

The tests of the non linear solvers and of their convergence criteria, of the repeated resolutions and of the prediction and sub-stepping machinery.

.. contents::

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
