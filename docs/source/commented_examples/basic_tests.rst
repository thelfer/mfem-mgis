.. _mfem_mgis_basic_tests:

Basic Tests
===========

The tests of the library are described on the following pages, by
category.

The common unit-test options are accepted by the test executables. The
mesh, the material library and the behaviour are required: the test
aborts if one of them is missing.

- ``--mesh`` or ``-m``: mesh file to use;
- ``--library`` or ``-l``: material library, i.e. the shared library built
  from the MFront behaviours;
- ``--behaviour`` or ``-b``: name of the behaviour;
- ``--order`` or ``-o``: finite element order, i.e. the polynomial degree;
- ``--parallel`` or ``-p``: sequential (``0``) or parallel (``1``) run;
- ``--linearsolver`` or ``-ls``: identifier of the linear solver. In
  sequential computations ``0`` selects CGSolver, ``1`` GMRESSolver and
  ``2`` UMFPackSolver; in parallel computations ``0`` selects CGSolver,
  ``1`` GMRESSolver, ``2`` HypreFGMRES, ``3`` MUMPSSolver, or HyprePCG
  when MFEM is built without MUMPS, ``4`` HypreGMRES, ``6`` MUMPSSolver
  unsymmetric and ``7`` HyprePCG preconditioned by BoomerAMG;
- ``--nonlinear-solver`` or ``-nls``: name of the non linear solver;
- ``--constraint-strategy`` or ``-cs``: enforcement strategy of the
  multi-point constraints, ``Elimination`` or ``LagrangeMultipliers``;
- ``--relative-tolerance``: relative tolerance on the L2 norm of the
  residual, i.e. the convergence criterion of the non linear solver. A
  non positive value, which is the default, lets the test use its own
  default tolerance;
- ``--reference-file`` or ``-r``: reference file. No comparison is run if
  the option is empty;
- ``--reference-lambda-file`` or ``-rl``: reference file for the Lagrange
  multipliers of the multi-point constraints. It is only meaningful for
  the multi-point constraint tests;
- ``--internal-state-variable`` or ``-v``: name of the internal state
  variable to be post-processed.

.. toctree::
   :maxdepth: 1

   example_simulations
   contact_and_friction_tests
   constraint_enforcement_tests
   nonlinear_solver_tests
   material_and_loading_tests
   postprocessing_and_infrastructure_tests
