NewtonSolverFacadeTest
======================

The sources of this example live in mfem-mgis, in
``tests/unit_tests/NewtonSolverFacadeTest.cxx``.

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

   ./NewtonSolverFacadeTest --mesh mesh/rectangle.msh \
       --library libBehaviourTest.so \
       --behaviour IsotropicLinearElasticity --parallel 0 \
       --linearsolver 2

The options are the same as for ``ConstrainedSlidingTest``.
