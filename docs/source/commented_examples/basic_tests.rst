.. _mfem_mgis_basic_tests:

Basic Tests
===========

The tests of the library are described on the following pages, by
category. The common unit-test options are accepted: ``--mesh`` (mesh
file), ``--library`` (material library), ``--behaviour`` (name of the
behaviour), ``--order`` (finite element order), ``--parallel``
(sequential or parallel run), ``--linearsolver`` (linear solver: in
sequential computations 0 selects CGSolver, 1 GMRESSolver, 2
UMFPackSolver; in parallel computations 0 selects CGSolver, 1
GMRESSolver, 2 HypreFGMRES, 3 MUMPSSolver, or HyprePCG when MFEM is
built without MUMPS, 4 HypreGMRES, 6 MUMPSSolver unsymmetric, 7 HyprePCG
preconditioned by BoomerAMG), ``--nonlinear-solver`` (name of the non
linear solver), ``--constraint-strategy`` (enforcement strategy of the
multi-point constraints: Elimination or LagrangeMultipliers),
``--relative-tolerance`` (relative tolerance on the L2 norm of the
residual, i.e. the convergence criterion of the non linear solver; a non
positive value lets the test use its own default) and ``--reference-file``
(reference file, no comparison if empty). The multi-point constraint
tests also accept ``--reference-lambda-file``.

.. toctree::
   :maxdepth: 1

   example_simulations
   contact_and_friction_tests
   constraint_enforcement_tests
   nonlinear_solver_tests
   material_and_loading_tests
   postprocessing_and_infrastructure_tests
