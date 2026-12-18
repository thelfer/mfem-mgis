.. _mfem_mgis_release_notes_1_2:

==============================
Release notes of Version 1.2.0
==============================

Version 1.2.0 has not been released yet.

This version inherits from all the features introduced in:

- Version 1.0.1
- Version 1.0.2
- Version 1.0.3
- :ref:`mfem_mgis_release_notes_1_0_4`
- :ref:`mfem_mgis_release_notes_1_1`

.. contents:: Table of Contents
   :depth: 3
   :local:
   :backlinks: none

Highlights
==========

- Support for multi-point constraints has been introduced (see Issue
  518). The first supported constraint, ``ImposedNormalDisplacementConstraint``,
  constrains the normal component of the displacement on a set of
  boundaries, while leaving the tangential component free, which
  reproduces the sliding boundary conditions demonstrated by MFEM
  Example 28. The constraints are enforced by the new
  ``ConstrainedNewtonSolver`` nonlinear solver, which relies on an
  elimination strategy and works in sequential and parallel computations.
  From the user point of view, multi-point constraints are boundary
  conditions, although their internal treatment is totally different: they
  are added with the ``addBoundaryCondition`` method, like the boundary
  conditions. They
  can also be created from a dictionary of parameters with the
  ``addBoundaryCondition`` overload taking the name of the constraint and
  its parameters, which checks whether the name refers to a multi-point
  constraint or to a boundary condition, and builds the constraint with the
  new ``ConstraintFactory`` class.
- The first unilateral constraints have been introduced:
  ``FractureSurfaceConstraint``, the counterpart of
  ``ImposedNormalDisplacementConstraint``, which prescribes that the
  normal displacement on the selected boundaries must not exceed an
  admissible maximal normal displacement (see Issue 522), and
  ``RigidBodyUnilateralContact``, which describes the unilateral contact
  of a boundary on a rigid body whose outer surface is defined by an
  implicit surface (see Issue 524). They are handled by an active-set
  method implemented in the ``ConstrainedNewtonSolver`` nonlinear solver
  and the Lagrange multipliers associated with the active rows are the
  contact pressures.
- The prediction takes the multi-point constraints into account (see Issue
  539): the linearized prediction system is solved on the states satisfying
  the constraints at the end of the time step. For a linear problem the
  constrained prediction is the exact solution of the constrained linear
  problem.
- The nonlinear solver hierarchy has been restructured (see Issues 534
  and 535): ``NewtonSolver`` is a facade inheriting directly from
  ``AbstractNonLinearSolver`` which dispatches, depending on the problem,
  to ``UnconstrainedNewtonSolver`` (the current Newton solver) or to
  ``ConstrainedNewtonSolver``; the ``Newton`` name of the nonlinear
  solver factory and the default solver of the problems select the
  facade, hence multi-point constraints can be added after the solver is
  selected; the inner solvers are available through the
  ``UnconstrainedNewton`` and ``ConstrainedNewton`` names; both inherit
  from the new ``NewtonSolverBase``, which holds the Newton iteration
  loop, itself inheriting from the algorithm-neutral
  ``NonLinearSolverBase``. ``ConstrainedNewtonSolver`` inherits directly
  from ``NewtonSolverBase`` and not from ``UnconstrainedNewtonSolver``.
  Direct calls to the nonlinear solver returned by ``getSolver``, e.g.
  ``SetMaxIter``, modify the facade only: the parameters of the active
  inner solver are set through ``setSolverParameters``.
- The degrees of freedom involved in a multi-point constraint must not be
  handled by another multi-point constraint or by an essential boundary
  condition (see Issue 532). This is checked when a boundary condition or a
  constraint is added to the problem. The check being done degree of
  freedom by degree of freedom, two multi-point constraints on adjacent
  boundaries sharing a corner node are accepted.
- The multi-point constraints can now also be enforced by Lagrange
  multipliers (see Issues 528 and 530). The unique
  ``ConstrainedNewtonSolver`` nonlinear solver enforces the constraints
  whose strategy is ``Elimination`` by elimination and the constraints
  whose strategy is ``LagrangeMultipliers`` by Lagrange multipliers,
  through the coupled KKT system, in a single Newton solve. Each
  constraint accepts a ``Strategy`` parameter, whose value is
  ``Elimination`` (the default) or ``LagrangeMultipliers``. The Lagrange
  multipliers are first-class unknowns of the coupled KKT system, which
  is solved with a linear solver able to handle indefinite systems, and
  the constrained degrees of freedom of the multiplier constraints remain
  unknowns. Constraints enforced by Lagrange multipliers are sequential
  only.

- The multi-point constraint enforcement mechanism is exposed through the
  new ``ConstraintEnforcement`` class (see Issue 541): it encapsulates
  the split of the constraints by strategy, the blocks and eliminators,
  the lifting map, the particular solution, the projections, the reduced
  Jacobians and the assembly of the coupled KKT system. It is owned by
  the problem and shared by the ``ConstrainedNewtonSolver`` nonlinear
  solver, which has been refactored onto it, and by the prediction. The
  prediction now enforces each constraint with its own strategy: the
  constraints enforced by elimination are eliminated in the prediction
  linear system and the constraints enforced by Lagrange multipliers
  enter the coupled KKT system of the prediction, whose solution yields
  the predicted Lagrange multipliers, which warm start the next
  resolution.

- The ``Strategy`` parameter of the multi-point constraints also accepts
  a dictionary whose single key is the name of the strategy and whose
  value is a dictionary of the method parameters of the strategy, for
  instance ``{"Strategy", {"Elimination", {"Method", "SchurComplement"}}}``
  (see Issue 543). The plain string form is kept and selects the default
  method of the strategy. Each method exposes the parameters which
  parametrize its resolution: the elimination strategies expose
  ``Tolerance``, ``CoarseCoupling`` and ``MultiplierEstimate`` (``Lagged``
  by default, or ``NewtonStep``; estimate of the normal contact multipliers
  which set the Coulomb bound of the friction law of the contact
  constraints enforced by elimination, see Issue 547), the
  KarushKuhnTucker method of the Lagrange multipliers strategy exposes
  ``MultiplierResidualTolerance``, and all the methods expose
  ``MaximumActiveSetIterations`` and ``LinearSolver``. The methods which are
  not implemented yet are accepted by the parameter parsing but rejected
  by the enforcement machinery with a meaningful error message.

- The rows of the multiplier matrix of the coupled KKT system are
  equilibrated internally (each row divided by its norm, the multipliers
  divided by the stored norms when they are returned), so that the
  coupled system is better conditioned when the row norms vary over the
  mesh; no scaling parameter is exposed (see Issue 545).

- The unilateral contact constraints accept a ``FrictionModel`` parameter
  selecting the friction model (Coulomb, with its friction coefficient, an
  optional resolution method and a regularization parameter). The
  ``Regularized`` resolution method is implemented for the contact
  constraints enforced by Lagrange multipliers and by elimination: the
  friction force opposes the slip of the contacted nodes and saturates at
  the Coulomb bound, the Newton iteration differentiating the friction law
  directly. The contact constraints enforced by Lagrange multipliers being
  sequential-only, their friction is sequential-only as well; the friction
  of the contact constraints enforced by elimination is supported in
  sequential and in parallel computations. For the constraints enforced by
  elimination, the normal contact force setting the Coulomb bound is
  estimated from the multipliers recovered from the residual, see the
  ``MultiplierEstimate`` method parameter of the ``Elimination`` strategy
  (see Issue 547). The ``FrictionForce`` resolution method is implemented
  as well: the stick is enforced by tangential rows locking the tangential
  displacement of the contacted nodes and the slip is released with the
  saturated friction force applied as a lagged nodal force (see Issue
  547). The ``FixedMultiplier`` resolution method is implemented for the
  constraints enforced by Lagrange multipliers: in the slip regime the
  saturated friction traction is prescribed through the multiplier of the
  tangential rows, which enters the equilibrium through the term
  :math:`M^T \lambda` (see Issue 547). It is rejected for the constraints
  enforced by elimination.

New features
============

Multi-point constraints
-----------------------

Support for multi-point constraints has been introduced (see Issue 518).
A multi-point constraint reads :math:`\mathbb{C}\,\mathbb{u} =
\mathbb{d}`, where :math:`\mathbb{C}` is a sparse matrix whose columns
are numbered in the true degrees of freedom of the finite element space
of the problem. From the user point of view, multi-point constraints are
boundary conditions, although their internal treatment is totally
different: they are added to a nonlinear evolution problem with the
:cxx:`addBoundaryCondition` method, like the boundary conditions.

The first supported constraint is :cxx:`ImposedNormalDisplacementConstraint`, which
constrains the normal component of the displacement on a set of
boundaries, while leaving the tangential component free. It reproduces
the sliding boundary conditions demonstrated by MFEM Example 28:

.. code:: c++

   problem.addBoundaryCondition(
       ctx, std::make_unique<mfem_mgis::ImposedNormalDisplacementConstraint>(
                problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{1, 4})) |
       or_die;

The constraints are enforced by the :cxx:`ConstrainedNewtonSolver`
nonlinear solver, selected through the ``NonLinearSolver`` parameter of
the problem:

.. code:: c++

   auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
       ctx,
       mfem_mgis::Parameters{
           ...,
           {"NonLinearSolver",
            mfem_mgis::Parameters{{"ConstrainedNewton",
                                   mfem_mgis::Parameters{}}}},
           ...}) |
       or_die;

The constraints are enforced by elimination, so that they are satisfied
exactly at each Newton iteration. The solver works in sequential and
parallel computations. The value of the constraints may depend
on the time, through the :cxx:`updateConstraintValue` method of
:cxx:`AbstractConstraint`, and the Lagrange multipliers associated with
the constraints, which represent the forces required to enforce them, can
be recovered with the :cxx:`getConstraintMultipliers` method of the
problem. Constraints can also be created from a dictionary of parameters
with the :cxx:`addBoundaryCondition` overload taking the name of the
constraint and its parameters, the method checking whether the name refers
to a multi-point constraint or to a boundary condition; the constraint is
then built with the :cxx:`ConstraintFactory` class:

.. code:: c++

   problem.addBoundaryCondition(
       ctx, "ImposedNormalDisplacement",
       mfem_mgis::Parameters{
           {"Boundaries", mfem_mgis::list{1, 4}}}) |
       or_die;

The constrained degrees of freedom must not be handled by
Dirichlet boundary conditions. See
:ref:`mfem_mgis_multi_point_constraints` for details.

A second constraint, :cxx:`UniformNormalDisplacementConstraint`, states
that all the normal displacements on the constrained boundaries are equal,
the common value being unknown and resulting from the solution of the
problem. It is represented by the differences with respect to a reference
node. In parallel computations, the constrained nodes belong to several
processes, so the constraint provides a coarse row through which the
:cxx:`ConstrainedNewtonSolver` nonlinear solver ties together the normal
displacements at the reference nodes of the different processes.

The first unilateral constraint is :cxx:`FractureSurfaceConstraint`, the
counterpart of :cxx:`ImposedNormalDisplacementConstraint`: the normal
displacement on the selected boundaries must not exceed an admissible
maximal normal displacement (see Issue 522):

.. math::

   h_i\,\vec{n}_i\,\cdot\,\mathbb{u}_i \leq h_i\,g_i(\vec{x}_i, t)

where :math:`\vec{n}_i` is the outward unit normal at the boundary node
:math:`i`, :math:`h_i` a local scale factor, :math:`\vec{x}_i` the
reference position of the node and :math:`g_i` the admissible maximal
normal displacement, a function of the coordinates of the boundary node
and of the time whose default value is zero, set with the :cxx:`addGap`
method. This constraint models a fracture surface that cannot
interpenetrate: a face moving along its normal would interpenetrate the
opposite face and is forbidden, while motion against the normal opens the
crack and is free. It is handled by an active-set method implemented in
the :cxx:`ConstrainedNewtonSolver` nonlinear solver: the rows of the
active set are exposed to the solver as equalities and the Lagrange
multipliers associated with the active rows are the contact pressures.
The contacted boundary shall be a true boundary whose normals point
outward.

The :cxx:`RigidBodyUnilateralContact` constraint describes the unilateral
contact of a boundary on a rigid body whose outer surface is defined by
the implicit surface :math:`f(\vec{x}, t) = 0` (see Issue 524). The
constraint is instantiated by hand and the rigid body outer surface is
defined with the :cxx:`defineRigidBodyOuterSurface` method, which accepts
the surface function together with its derivatives with respect to the
spatial coordinates, used to define the normal of the rigid body outer
surface. This normal is oriented using the normal of the elastic boundary
so that the initial gap is positive, and the contact condition reads
:math:`\vec{n}_{r,i}\,\cdot\,\mathbb{u}_i \leq g_i(t)`, where
:math:`g_i(t)` is the distance between the boundary node and the rigid
body outer surface. The constraint is handled by the same active-set
method as :cxx:`FractureSurfaceConstraint`, the contact normal being
frozen at its initial evaluation (small sliding linearization) and the
gap being refreshed at the beginning of each time step, so that the rigid
body may move.

Issues fixed
============

- Issue 524: Add the RigidBodyUnilateralContact constraint
- Issue 522: Add the FractureSurface constraint

- Issue 518: Add support for multi-point constraints
