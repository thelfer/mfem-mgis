.. _mfem_mgis_developer_interior_point_contact:

Interior point resolution of contact and friction
=================================================

This page documents the implementation of the interior point resolution
of the contact-friction problem (issue #599), the alternative to the
augmented Lagrangian law. The algorithm is described in the theory manual,
:ref:`mfem_mgis_theory_contact_friction`; the formulation and the
implementation invariants are fixed in ``ipm-soccp-spec.md`` at the root
of the repository.

Two resolutions share the same machinery:

- *scope 1* (``Method: InteriorPoint``): the friction forces are the
  unknowns of the extended coupled system, resolved by the log-barrier
  homotopy of the ball section of the cone; the normal contact keeps its
  Lagrange multipliers;
- *scope 2* (``Method: InteriorPointContact``): the full contact-friction
  problem is resolved by the reduced SOCCP path following, the contact
  membership emerging from the path; no row of the constraint is exposed
  to the enforcement.

Files and classes
-----------------

.. list-table::
   :header-rows: 1
   :widths: 38 62

   * - File
     - Content
   * - ``src/InteriorPointContact.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointContact.hxx``
     - the Mehrotra predictor-corrector driver
       (:cxx:`InteriorPointContact::solve`: one factorization of the
       coupled system per iteration, shared by the affine and the
       corrector steps -- the shared-Jacobian invariant, specification
       section 9.6), the cone helpers (:cxx:`jprod`,
       :cxx:`tangentialNorm`, the :cxx:`fillArw` worker) and the two model
       implementations (see below).
   * - ``include/MFEMMGIS/Constraints/InteriorPointContactModel.hxx``
     - the linear-model seam (:cxx:`InteriorPointContactModel`): the pure
       virtual interface the driver talks to (state size, starting state,
       residual, corrector term, linear step, iteration reset, barrier,
       stopping blocks, cone determinants, cone blocks, extraction). The
       driver, the continuation and the polish know the problem only
       through this seam and through the bilinear seam below: this is
       what makes the algorithmic core reusable (e.g. for a frictionless
       formulation).
   * - ``src/InteriorPointContact.cxx`` (models)
     - :cxx:`InteriorPointContactReducedModel` (the condensed SOCCP: the
       dense Schur complement of the contact rows, the validation route,
       sequential computations only) and
       :cxx:`InteriorPointContactExtendedModel` (the sparse coupled system
       of the paper, equation (34): the structural tangent and the contact
       rows keep their sparsity; the scalable route, the solver default).
       The extended model carries the sequential and the parallel
       assemblies (:cxx:`assembleCoupledSystem`,
       :cxx:`assembleExtendedBlocksParallel`).
   * - ``src/InteriorPointContactANM.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointContactANM.hxx``
     - the continuation by the asymptotic numerical method and its endgame:
       the bilinear system of the series recurrence
       (:cxx:`InteriorPointContactANMSystem`: residual, bilinear part --
       the polarization of the cone product, the shifted-system Newton
       solve, feasibility), the step
       (:cxx:`InteriorPointContactANMStep`: the Taylor coefficients of the
       central path, the radius of convergence, the consistent
       rescaling), the Pade step extension
       (:cxx:`InteriorPointContactANMPade`: the :math:`[N-1/N-1]`
       approximant), the continuation
       (:cxx:`InteriorPointContactANMContinuation`: the step loop over the
       private :cxx:`PathState` -- expansion point, history ring, path
       direction, counters, best point -- and the phase helpers
       :cxx:`padeExtend`, :cxx:`tryRootFind`, :cxx:`manageStep`,
       :cxx:`rollBackOrAccept`, :cxx:`updateMonotony`, :cxx:`noteBest`,
       :cxx:`noteTauStart`), and the Levenberg-Marquardt polish
       (:cxx:`InteriorPointContactPolish`: damped Newton with the
       backtracking line search at the exact complementarity).
   * - ``src/InteriorPointContactResolution.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointContactResolution.hxx``
     - the resolution driver (:cxx:`InteriorPointContactResolution::solve`:
       the row assembly, the dimensionless form of the problem
       (:cxx:`InteriorPointContactScaling`), the starting points
       (:cxx:`solveFromSeveralStartingPoints`), the route dispatch --
       ``Route::reduced`` (the condensation, the validation route) or
       ``Route::extended`` (the default), the mapping back of the SOCCP
       forces to the contact loads) and the fallback used when the driver
       fails from all its starting points (:cxx:`runANMFallback`: the
       three restarts of the paper's remedy, the continuation + polish per
       attempt, the best-point acceptance).
   * - ``src/InteriorPointContactParallelModel.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx``
     - the parallel extended model (scope 2): the state and the contact
       rows processor-local, the coupled system assembled in the
       interleaved ordering (the degrees of freedom, the multiplier rows
       and the friction unknowns contiguous per process, no tie matrix),
       the friction blocks processor-local (the barrier Hessian block
       diagonal per row), the barrier schedule and the stopping test
       driven in lockstep, the coupled system factorized by MUMPS.
   * - ``src/InteriorPointFriction.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointFriction.hxx``
     - the scope-1 friction barrier law: the log-barrier homotopy of the
       ball section of the cone, the schedule parameters
       (``InteriorPointTolerance`` and companions), the fraction-to-the-
       boundary corrections.
   * - ``src/ContactSchurReduction.cxx``
     - the condensation of the reduced route: the structural tangent
       factorized once, reused for the :math:`nd` right-hand sides.
   * - ``src/RigidBodyUnilateralContact.cxx``
     - the constraint side: the candidate collection and the resolution
       dispatch (:cxx:`resolveInteriorPointContact`: the imposed
       displacements, the clearance cutoff, the sequential/parallel
       dispatch), the check of the laws of contact at the end of the Newton
       iterations (:cxx:`areInteriorPointContactLawsSatisfied`), the
       interior point rows
       (:cxx:`buildInteriorPointContactRows`: the normal rows carry the
       unit contact normal reversed, the tangent rows scaled by
       :math:`mu`, the gap-driven kinematic term of RR-7727), the scope-2
       reaction recovery (:cxx:`computeContactReaction`: no row is
       exposed, the reaction is assembled from the resolved forces), the
       schedule parameter parsing.
   * - ``src/ConstrainedNewtonSolver.cxx``
     - the Newton dispatch: :cxx:`computeNewtonCorrection` detects the
       interior point constraint and delegates to
       :cxx:`computeInteriorPointCorrection` (the inner tolerance, the
       resolution, the correction and the lift);
       the strategy check (``LagrangeMultipliers`` required) lives in
       :cxx:`buildConstraintData`.
   * - ``src/ConstraintEnforcement.cxx``
     - the coupled assemblies: :cxx:`assembleCoupledSystemParallel`
       (``with_friction``: the friction unknowns follow the multiplier
       rows of each process) and :cxx:`assembleCoupledSystemWithFriction`
       (the sequential scope-1 system).

The Newton flow
---------------

Scope 1: the friction law enters the coupled KKT system as unknowns
following the multiplier rows; the barrier schedule drives the active-set
iterations (the first internal solve frictionless, then the path descends
to the limit). The resolution is a driver sequence inside the Newton
iteration, the friction corrections applied with the fraction-to-the-
boundary rule of the balls.

Scope 2: at each Newton iterate, the linearized contact-friction problem
is the reduced SOCCP; the Mehrotra driver runs to the inner tolerance,
the Newton correction being the displacement correction of the SOCCP and
the contact action entering the residual as the resolved loads; the outer
Newton loop re-linearizes the materials and the geometry and re-runs the
resolution. The Newton iterations are resumed until the laws of contact
are satisfied, as the convergence criteria only check the balance of the
forces. When the driver fails, the fallback runs the continuation
from the three restart starts, then the polish; the best state reached is
retained and reported when no attempt converges (the Siconos
``info = 1`` semantics).

Parallel computations
---------------------

Both scopes run on several processes. The coupling points are: the
interleaved ordering of the coupled system (the column map of the remote
structural columns, remapped through the friction-less offsets so that
the mapping is bit-identical when no process carries a friction
unknown); the reductions of the barrier and of the stopping test; the
lockstep friction schedule (the pending flag synchronized). The parallel
scope-2 path calls the driver directly on the parallel model: there is no
parallel continuation and no parallel polish -- the failure of the driver
from all its starting points is a plain failure. The parallel coupled system
requires a direct solver (MUMPS): the iterative solver stagnates on the
indefinite system (`issue #610
<https://github.com/thelfer/mfem-mgis/issues/610>`__).

Restrictions and known limitations
----------------------------------

- the ``LagrangeMultipliers`` strategy is required (the elimination
  strategy is rejected with an explicit message);
- the reduced route is sequential-only by design (the explicit condensed
  system needs solution values at degrees of freedom owned by other
  processes);
- the continuation, the restarts and the polish are sequential-only (the
  parallel model of the continuation does not exist yet);
- the scope-2 resolution withholds the nodes whose normal displacement is
  imposed (their contact force is the boundary reaction);
- the scope-2 resolution requires the contact constraint to be the only one
  enforced by Lagrange multipliers, and rejects the elimination of a degree
  of freedom of a node which may come into contact;
- the sequential scope-2 resolution requires ``MFEM`` to be built with
  ``SuiteSparse``.

Tests
-----

The unit tests (:ref:`mfem_mgis_contact_and_friction_tests`):
``InteriorPointFrictionTest`` (the scope-1 law),
``InteriorPointContactTest`` and ``InteriorPointContactRowsTest`` (the
cone helpers and the rows), ``InteriorPointContactExtendedTest`` (the
extended system), ``InteriorPointContactResolutionTest`` (the driver, the
mapping back, the restarts), ``InteriorPointContactANMTest`` (the series,
the Pade extension, the root finding, the roll-back, the polish),
``InteriorPointContactParallelTestP`` (the two-process agreement),
``RigidBodyUnilateralContactInteriorPointContactTest`` (the constraint
dispatch), ``InteriorPointContactComparisonTest`` (the comparison to the
augmented Lagrangian law), ``ContactFrictionExtraRowsTest`` (the
remote-column numbering regression). The benchmark variants, which are in the
``stress`` tier: ``Cast3MCoulomb3DTestIPM``,
``Cast3MCoulomb3DTestIPMP``, ``Cast3MCoulomb3DTestIPMContact``,
``Cast3MCoulomb3DTestIPMContactP`` and the SSNP157 interior point
variants (selected by the ``MFEM_MGIS_IPM_FRICTION`` /
``MFEM_MGIS_IPM_CONTACT`` environment variables in the test registration).
