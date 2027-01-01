.. _mfem_mgis_developer_interior_point_contact:

Interior point resolution of contact and friction
=================================================

This page documents the implementation of the interior point resolution
of the contact-friction problem (issue #599), the alternative to the
augmented Lagrangian law. The algorithm is described in the theory manual,
:ref:`mfem_mgis_theory_contact_friction`.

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
       corrector steps -- the shared-Jacobian invariant), the cone helpers
       (:cxx:`jprod`,
       :cxx:`tangentialNorm`, the :cxx:`fillArw` worker) and the two model
       implementations (see below).
   * - ``include/MFEMMGIS/Constraints/InteriorPointContactModel.hxx``
     - the linear-model seam (:cxx:`InteriorPointContactModel`): the pure
       virtual interface the driver talks to (state size, starting state,
       residual, corrector term, linear step, iteration reset, barrier,
       stopping blocks, cone determinants, cone blocks, extraction). The
       driver knows the problem only through this seam: this is what makes
       the algorithmic core reusable (e.g. for a frictionless formulation).
   * - ``src/InteriorPointContact.cxx`` (models)
     - :cxx:`InteriorPointContactReducedModel` (the condensed SOCCP: the
       dense Schur complement of the contact rows, used to validate the
       driver on small problems) and
       :cxx:`InteriorPointContactExtendedModel` (the sparse coupled system
       of the paper, equation (34): the structural tangent and the contact
       rows keep their sparsity), used by the contact constraints.
       The extended model carries the sequential and the parallel
       assemblies (:cxx:`assembleCoupledSystem`,
       :cxx:`assembleExtendedBlocksParallel`).
   * - ``src/InteriorPointContactResolution.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointContactResolution.hxx``
     - the resolution driver (:cxx:`InteriorPointContactResolution::solve`:
       the row assembly, the dimensionless form of the problem
       (:cxx:`InteriorPointContactScaling`), the starting points
       (:cxx:`solveFromSeveralStartingPoints`), the mapping back of the
       SOCCP forces to the contact loads). The merged resolution of several
       contact constraints (:cxx:`InteriorPointContactCandidates`, issue
       #627) dispatches between the sparse matrix (sequential computations)
       and the hypre parallel matrix (parallel computations), where the
       condensation and the coupled system are used.
   * - ``src/InteriorPointContactCondensedModel.cxx``,
       ``include/MFEMMGIS/Constraints/InteriorPointContactCondensedModel.hxx``
     - the condensation of the structure on the contact nodes by MUMPS
       (:cxx:`InteriorPointContactCondensation`), performed once per Newton
       iteration, and the model of the condensed problem
       (:cxx:`InteriorPointContactCondensedModel`), whose linear step is a dense
       factorization. Both are used by
       :cxx:`InteriorPointContactResolution::solveCondensedProblem`, in
       sequential and in parallel computations: the condensed problem is
       gathered and solved on the first process.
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
     - the scope-1 friction barrier law: the primal-dual linearization, the
       error on the friction equations, the log-barrier homotopy of the
       ball section of the cone, the schedule parameters
       (``InteriorPointTheta`` and companions), the fraction-to-the-
       boundary corrections.
   * - ``src/RigidBodyUnilateralContact.cxx``
     - the constraint side: the candidate collection of the merged SOCCP
       (:cxx:`collectInteriorPointContactCandidates`: the imposed
       displacements, the clearance cutoff) and the scattering of the merged
       resolved forces back to the candidate layout
       (:cxx:`applyInteriorPointContactResult`); the sequential/parallel
       dispatch lives in :cxx:`InteriorPointContactResolution::solve`, the
       check of the laws of contact at the end of the Newton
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
       interior point contact constraints and delegates to
       :cxx:`computeInteriorPointCorrection` (the inner tolerance, the
       merged resolution of the candidate nodes of all the constraints, the
       scattering of the resolved forces and the lift of the correction);
       the strategy check (``LagrangeMultipliers`` required) and the common
       cone dimension check live in :cxx:`buildConstraintData`.
   * - ``src/ConstraintEnforcement.cxx``
     - the coupled assemblies: :cxx:`assembleCoupledSystemParallel`
       (``with_friction``: the friction unknowns follow the multiplier
       rows of each process) and :cxx:`assembleCoupledSystemWithFriction`
       (the sequential scope-1 system).

The Newton flow
---------------

Scope 1: the friction law enters the coupled KKT system as unknowns
following the multiplier rows; the barrier schedule drives the active-set
iterations (the nodes stick during the first internal solve, then the path
descends to the limit). The resolution is a driver sequence inside the Newton
iteration, the friction corrections applied in full and brought back into
the balls. The barrier parameter is only reduced once the friction equations
are satisfied.

Scope 2: at each Newton iterate, the linearized contact-friction problem
is the reduced SOCCP; the Mehrotra driver runs to the inner tolerance,
the Newton correction being the displacement correction of the SOCCP and
the contact action entering the residual as the resolved loads; the outer
Newton loop re-linearizes the materials and the geometry and re-runs the
resolution. The Newton iterations are resumed until the laws of contact
are satisfied, as the convergence criteria only check the balance of the
forces.

The frictionless limit of scope 2 is the cone of dimension one: a zero
friction coefficient degenerates the cone of each candidate node to its
normal component, the tangential rows and the friction forces vanish, and
the resolution reduces to the path following of the normal
complementarity, against which it is compared in
``InteriorPointContactComparisonTest``. The friction-only scope-1
resolution rejects a zero coefficient: the ball section of the cone
degenerates at zero radius, and the friction blocks of the coupled system
vanish.

Parallel computations
---------------------

Both scopes run on several processes. The coupling points are: the
interleaved ordering of the coupled system (the column map of the remote
structural columns, remapped through the friction-less offsets so that
the mapping is bit-identical when no process carries a friction
unknown); the reductions of the barrier and of the stopping test; the
lockstep friction schedule (the pending flag synchronized). The parallel
coupled system requires a direct solver (MUMPS): the iterative solver stagnates on the
indefinite system (`issue #610
<https://github.com/thelfer/mfem-mgis/issues/610>`__).

Restrictions and known limitations
----------------------------------

- the ``LagrangeMultipliers`` strategy is required (the elimination
  strategy is rejected with an explicit message);
- the dense part of the condensation runs on one process and grows with the
  cube of the contact zone: it was not measured beyond about 3000 contact
  degrees of freedom, or on more than 3 processes;
- the scope-2 resolution withholds the nodes whose normal displacement is
  imposed (their contact force is the boundary reaction);
- the scope-2 resolution requires the contact constraint to be the only one
  enforced by Lagrange multipliers, and rejects the elimination of a degree
  of freedom of a node which may come into contact;
- the contact constraints resolved by the interior point methods may share
  their candidate degrees of freedom (issue #627): the scope-2 candidate
  nodes are merged into one product of Lorentz cones and the scope-1
  friction unknowns are carried per constraint record, the exposed normal
  rows being decided by each constraint's own active set. The merged
  scope-2 problem requires a common cone dimension: a frictionless contact
  cannot be merged with a contact with friction;
- the sequential scope-2 resolution requires ``MFEM`` to be built with
  ``SuiteSparse``.

These limitations are collected, with the ways to overcome them, in
`issue #627 <https://github.com/thelfer/mfem-mgis/issues/627>`__.

Tests
-----

The unit tests (:ref:`mfem_mgis_basic_tests`):
``InteriorPointFrictionTest`` (the scope-1 law),
``InteriorPointContactTest`` and ``InteriorPointContactRowsTest`` (the
cone helpers and the rows), ``InteriorPointContactExtendedTest`` (the
extended system), ``InteriorPointContactResolutionTest`` (the driver, the
mapping back, the starting points),
``InteriorPointContactParallelTestP`` (the two-process agreement, the condensed
problem against the coupled system),
``RigidBodyUnilateralContactInteriorPointContactTest`` (the constraint
dispatch), ``InteriorPointContactComparisonTest`` (the comparison to the
augmented Lagrangian law, including the frictionless limit),
``InteriorPointContactMultipleContactsTest`` (the merged resolution of
several contact constraints, issue #627), ``ContactFrictionExtraRowsTest`` (the
remote-column numbering regression). The benchmark variants, whose categories
are given in :doc:`continuous_integration`: ``Cast3MCoulomb3DTestIPM``,
``Cast3MCoulomb3DTestIPMP``, ``Cast3MCoulomb3DTestIPMContact``,
``Cast3MCoulomb3DTestIPMContactP`` and the SSNP157 interior point
variants (selected by the ``MFEM_MGIS_IPM_FRICTION`` /
``MFEM_MGIS_IPM_CONTACT`` environment variables in the test registration).
