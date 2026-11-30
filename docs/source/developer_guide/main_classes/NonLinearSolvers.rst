.. _mfem_mgis_developer_guide_nonlinear_solvers:

================
NonLinearSolvers
================

The ``MFEMMGIS/NonLinearSolvers`` layer decouples nonlinear problem
orchestration from concrete solver implementations and hosts the extension
mechanism for :cxx:`AbstractAdditionalConvergenceCriterion`.

Class structure
---------------

- :cxx:`AbstractAdditionalConvergenceCriterion`: defines :cxx:`CheckArguments`
  and the virtual ``helper()``, ``reset()``, and ``check()`` hooks.
- :cxx:`AbstractNonLinearSolver`: inherits from ``mfem::IterativeSolver`` and
  defines the solver interface returned by
  :cxx:`AbstractNonLinearEvolutionProblem::getSolver`, including
  :cxx:`addAdditionalConvergenceCriterion` and the criterion dispatch methods.
- :cxx:`NonLinearSolverBase`: owns ``acc_actions`` (registered criteria),
  wires the default behaviour integration action for unknowns updates, and
  provides the ``final`` dispatch implementations.
- :cxx:`NewtonSolver`: derives from :cxx:`NonLinearSolverBase` and executes
  :cxx:`processAdditionalConvergenceCriterionCheck` at every iteration of
  :cxx:`NewtonSolver::Mult`.
- :cxx:`NonLinearSolverFactory`: instantiates solvers by name (defaulting to
  ``"Newton"`` for :cxx:`NewtonSolver`).

.. note::

   When ``usePETSc()`` is enabled,
   :cxx:`NonLinearEvolutionProblemImplementation` creates ``this->petsc_solver``
   instead of ``this->solver``. Calls to additional convergence criterion
   hooks in :cxx:`NonLinearEvolutionProblemImplementationBase` are guarded by
   ``if (this->solver != nullptr)``.

Execution flow
--------------

For each step solved through :cxx:`NonLinearEvolutionProblem::solve(ctx, t, dt)`:

.. code-block:: text

   NonLinearEvolutionProblem::setup(ctx, t, dt)
     |-> integrators & boundary conditions setup
     `-> solver->processAdditionalConvergenceCriterionHelper()  // a->helper()

   NonLinearEvolutionProblemImplementationBase::solve(ctx, t, dt)
     |-> computePrediction(ctx, t, dt)                         // if enabled
     |-> solver->processAdditionalConvergenceCriterionReset()  // a->reset()
     `-> solver->Mult(u0, u1)
           |-> processNewUnknownsEstimate(x) & updateResidual()
           `-> while (true):
                 |-> Monitor(it, norm, r, x)
                 |-> processAdditionalConvergenceCriterionCheck(...) // a->check()
                 |-> abort if InvalidResult; exit if converged or it >= max_iter
                 |-> computeNewtonCorrection(c, r, x)
                 `-> x -= c; processNewUnknownsEstimate(x); updateResidual(); ++it

Key design invariants
---------------------

- **Combined criterion evaluation**:
  :cxx:`NonLinearSolverBase::processAdditionalConvergenceCriterionCheck` starts
  from ``cv = s.converged`` and invokes ``a->check(ctx, s)`` on every element
  in ``acc_actions`` without short-circuiting on ``false``. Any
  ``std::nullopt`` return immediately returns an invalid optional to abort
  the loop.
- **Timing relative to behaviour integration**:
  ``processNewUnknownsEstimate`` and ``updateResidual`` run before ``it == 0``
  and at the end of each iteration after updating ``x``. Thus, ``helper()``
  governs prediction, ``reset()`` governs iteration ``0``, linear solver
  updates in ``check()`` affect the current ``computeNewtonCorrection``, and
  constitutive or field updates in ``check()`` affect iteration ``it + 1``.
- **Sub-stepping**:
  an aborted ``check()`` leaves ``NonLinearResolutionOutput::status == false``,
  which :cxx:`Simulation::simulateOverATimeStep` treats as
  ``ExitStatus::recoverableError``, reverting the problem and re-entering
  ``setup`` (``helper()``) and ``solve`` (``reset()``) on substeps.
