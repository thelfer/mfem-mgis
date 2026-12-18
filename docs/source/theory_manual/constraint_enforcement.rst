.. _mfem_mgis_theory_constraint_enforcement:

======================
Constraint enforcement
======================

.. contents::
    :depth: 3
    :local:
    :backlinks: none

This page describes in depth how the multi-point constraints are
enforced by the library: the enforcement strategies, the linear algebra
behind them, the active-set method which handles the unilateral
constraints and the place of the prediction in the resolution. The
user-facing documentation of the constraints is found in
:ref:`mfem_mgis_multi_point_constraints`, and the nonlinear solvers in
:ref:`mfem_mgis_nonlinear_algorithms`; this page explains the machinery
they rely on.

Notation
========

Let :math:`\mathbb{u}` denote the true degrees of freedom of the finite
element space of the problem, of size :math:`N`. A multi-point constraint
reads

.. math::

   \mathbb{C}\,\mathbb{u} = \mathbb{d}

where :math:`\mathbb{C}` is a sparse matrix whose columns are numbered in
the true degrees of freedom and :math:`\mathbb{d}` is a known
right-hand side. The rows of :math:`\mathbb{C}` are grouped into
independent blocks by the row starts of the constraint
(:cxx:`AbstractConstraint::getRowStarts`); a block is a set of rows which
can be eliminated independently of the other blocks. Each constraint
accepts a ``Strategy`` parameter, either ``Elimination`` (the default) or
``LagrangeMultipliers``, see :cxx:`AbstractConstraint::getStrategy`.

The enforcement machinery is encapsulated in the
:cxx:`ConstraintEnforcement` class, which is owned by the nonlinear
evolution problem (:cxx:`NonLinearEvolutionProblemImplementationBase`),
shared by the :cxx:`ConstrainedNewtonSolver` nonlinear solver and by the
prediction, so that the Lagrange multipliers predicted at the beginning
of the time step warm start the resolution. The class is built by the
:cxx:`ConstraintEnforcement::build` method, which splits the constraints
by strategy, builds the elimination data of the constraints enforced by
elimination and the multiplier rows of the constraints enforced by
Lagrange multipliers, and preserves the Lagrange multipliers across
rebuilds, so that they can be warm started.

The unilateral constraints, which read :math:`\mathbb{C}\,\mathbb{u}
\leq \mathbb{d}`, are handled by an active-set method which exposes a
subset of the rows of the constraint — the active set — as equalities,
and iterates the nonlinear solves until the active set stabilizes; the
last section of this page is devoted to them.

Strategies and methods
======================

The ``Strategy`` parameter of a constraint reads either the name of the
strategy (``Elimination`` or ``LagrangeMultipliers``) or a dictionary
whose single key is the name of the strategy and whose value is a
dictionary of the method parameters of the strategy, for instance

.. code-block:: c++

   {"Strategy", mfem_mgis::Parameters{
                    {"Elimination",
                     mfem_mgis::Parameters{{"Method", "SchurComplement"}}}}}

The strategy is the algebra used to enforce the constraint; the method is
the linear algebra route used within the strategy. The method of the
elimination strategy is selected by the ``Method`` parameter of the
method dictionary and defaults to ``LiftingMap`` when the ``Strategy``
parameter is a plain string or when the method dictionary does not
contain ``Method``.

The methods of the elimination strategy are:

- ``LiftingMap`` (the default): the rows of the constraint are eliminated
  with the lifting map / the projection operator and the reduced system
  is solved, as described below;
- ``SchurComplement`` (not implemented yet, see issue #543): the
  constraint block is eliminated at the linear-solve level with the Schur
  complement formulation of MFEM.

The Lagrange multipliers strategy has a single method,
``KarushKuhnTucker``, which assembles the coupled KKT system described
below; it has no ``Method`` parameter. It exposes the
``MultiplierResidualTolerance`` parameter (real greater than or equal to
zero, the tolerances of the non linear solver by default, absolute
tolerance of the convergence check of the constraints enforced by
Lagrange multipliers) and the common parameters.

The common parameters, which must be given by the first constraint of the
problem, are: ``MaximumActiveSetIterations`` (integer greater than or
equal to one, 100 by default, maximum number of active-set iterations of
the unilateral constraints) and ``LinearSolver`` (non-empty string, the
linear solver of the problem by default, name of the linear solver
registered in the :cxx:`LinearSolverFactory` factory, which overrides the
linear solver of the problem for the constrained resolution, i.e. for
the reduced system of the elimination strategy and for the coupled KKT
system of the Lagrange multipliers strategy).

The methods which are not implemented yet are accepted by the parameter
parsing — so that the parameter form can be used before the methods are
available — but they are rejected by :cxx:`ConstraintEnforcement::build`
with a meaningful error message. Unknown strategy names, unknown methods
and unknown method parameters are rejected when the constraint is
created.

The elimination strategy reuses the constraint operators of MFEM —
:cxx:`mfem::Eliminator` for the elimination map of each block and
:cxx:`mfem::EliminationProjection` for the parallel projection — but it
does not wrap the constraint solvers of MFEM: the
:cxx:`ConstrainedNewtonSolver` nonlinear solver owns the Newton iteration
and injects the linear solver of the problem into the system assembled by
the enforcement, whereas the constraint solvers of MFEM own the Krylov
iteration and assemble their operator at construction — the elimination
solvers forbid resetting it. The parallel elimination scheme is therefore
the one of MFEM's :cxx:`mfem::EliminationSolver`, assembled by the
library: :math:`\mathbb{P}^{T}\,\mathbb{J}\,\mathbb{P}` with identity
rows in place of the slaved rows.

The remaining constraint mechanisms of MFEM are not interfaced yet, see
issue #543: the Schur complement formulation
(:cxx:`mfem::SchurConstrainedSolver` and
:cxx:`mfem::SchurConstrainedHypreSolver`), which the ``SchurComplement``
method of the elimination strategy will implement by handling the
constraint block at the linear-solve level; the penalty formulation
(:cxx:`mfem::PenaltyConstrainedSolver` and its solvers); and the choice
of the Krylov solver of the elimination formulation
(:cxx:`mfem::EliminationCGSolver` and :cxx:`mfem::EliminationGMRESSolver`).
The coupled KKT system of the ``LagrangeMultipliers`` strategy is the
mixed system these Schur solvers target: the library assembles it itself
and solves it with the linear solver of the problem, whereas the Schur
solvers of MFEM solve it by a preconditioned Krylov method with a
block-diagonal preconditioner approximating
:math:`\mathrm{diag}(\mathbb{A}^{-1},\, (\mathbb{B}\,\mathbb{A}^{-1}\,
\mathbb{B}^{T})^{-1})`. ``SchurComplement`` therefore targets the same
mixed system as the ``LagrangeMultipliers`` strategy rather than the
parameterization of the ``LiftingMap`` method: the strategy names the
treatment of the constraint with respect to the nonlinear unknowns, and
the method names the linear algebra route used within the strategy.

The constraints enforced by elimination
=======================================

Blocks, slaved and primary degrees of freedom
---------------------------------------------

Each block of the constraint matrix is handled by
:cxx:`mfem::Eliminator`. For a block, the slaved (secondary) degrees of
freedom are the first nonzero of each row which has not been slaved by a
previous row of the same block: one slaved degree of freedom per row.
The other degrees of freedom involved in the block are the primary
degrees of freedom of the block. The elimination map
:math:`-\mathbb{B}_s^{-1}\,\mathbb{B}_p` expresses the slaved degrees of
freedom through the primary ones: the rows of the block read

.. math::

   \mathbb{B}_s\,\mathbb{u}_s + \mathbb{B}_p\,\mathbb{u}_p = \mathbb{d}_b

and are solved for :math:`\mathbb{u}_s`.

The lifting map and the particular solution
-------------------------------------------

The degrees of freedom which are neither slaved by a constraint nor
handled by a Dirichlet boundary condition are the primary degrees of
freedom. In sequential computations the elimination is parameterized by
the lifting map :math:`\mathbb{T}` (of size :math:`N \times N_p`, where
:math:`N_p` is the number of primary degrees of freedom) such that the
identity column of the primary degrees of freedom and the elimination
map of the slaved ones give

.. math::

   \mathbb{C}\,\mathbb{T} = 0

and by the particular solution :math:`\mathbb{g}` of

.. math::

   \mathbb{C}\,\mathbb{g} = \mathbb{d}

computed block per block with
:cxx:`mfem::Eliminator::LagrangeSecondary`. Every vector of the form

.. math::

   \mathbb{u} = \mathbb{g} + \mathbb{T}\,\mathbb{u}_p

satisfies the constraints for any :math:`\mathbb{u}_p`, which is the
decomposition used by the projection of the unknowns onto the feasible
set (:cxx:`ConstraintEnforcement::project`) and by the prediction of the
state at the beginning of the time step.

The reduced system
------------------

The nonlinear system is solved in the primary degrees of freedom: the
residual :math:`\mathbb{r}` of the problem is projected onto the null
space of the constraints (:cxx:`ConstraintEnforcement::projectTranspose`,
:math:`\mathbb{T}^{T}\,\mathbb{r}` in sequential computations) and the
jacobian is reduced (:cxx:`ConstraintEnforcement::reducedJacobian`,
:math:`\mathbb{T}^{T}\,\mathbb{J}\,\mathbb{T}`); the correction is
lifted back to the full space
(:cxx:`ConstraintEnforcement::lift`). The reduced jacobian depends on
the current estimate of the unknowns and is computed again at each
Newton iteration.

Parallel computations
---------------------

In parallel computations the elimination is performed with the
projection operator :math:`\mathbb{P}`, built by
:cxx:`ConstraintEnforcement::buildProlongation` from the processor-local
projection operator :cxx:`mfem::EliminationProjection`, built by
:cxx:`ConstraintEnforcement::prepareProjector` from the eliminators of
the blocks; the reduced jacobian is
:math:`\mathbb{P}^{T}\,\mathbb{J}\,\mathbb{P}` with identity rows in
place of the zero rows associated with the slaved degrees of freedom, so
that the system remains square and nonsingular
(:cxx:`ConstraintEnforcement::reducedJacobianParallel`).

The slaved degrees of freedom are not removed from the linear system in
parallel computations: the solve runs over all the local degrees of
freedom and the elimination is carried by the projection operator, the
correction being lifted back to the full space; this is the scheme of
MFEM's :cxx:`mfem::EliminationSolver`. The strategy name ``Elimination``
denotes that the constraints are eliminated from the nonlinear unknowns:
in sequential computations the slaved degrees of freedom are literally
removed from the system, which is solved in the primary degrees of
freedom, and in parallel computations the same algebra is carried by the
projection. In both routes the constraints are satisfied exactly, for any
value of the remaining unknowns.

Some constraints tie degrees of freedom which span several MPI
processes, so that their block structure is not processor-local: the
local elimination leaves the values taken by these constraints on the
different processes free. The constraint then exposes a coarse row
(:cxx:`AbstractConstraint::getCoarseRow`) defining the scalar quantity
which must take the same value on all the processes. These ties are
part of the operator :math:`\mathbb{P}` built by
:cxx:`ConstraintEnforcement::buildProlongation`: on each process which
has constrained degrees of freedom, except on the reference one, a
degree of freedom is slaved to the expression of the tied quantity on
the reference process. The residual, the jacobian and the correction use
the same operator :math:`\mathbb{P}`.

The constraints enforced by Lagrange multipliers
================================================

The rows of the constraints whose strategy is ``LagrangeMultipliers``
form the multiplier matrix :math:`\mathbb{M}` and the coupled KKT system

.. math::

   \begin{bmatrix}
   \mathbb{T}^{T}\,\mathbb{J}\,\mathbb{T}
   + \mathbb{B}^{T}\,\mathbb{B} & \mathbb{B}^{T} \\
   \mathbb{B} & 0
   \end{bmatrix}
   \begin{bmatrix}
   \Delta\mathbb{u}_p \\
   \Delta\boldsymbol{\lambda}
   \end{bmatrix}
   =
   \begin{bmatrix}
   -\mathbb{T}^{T}\left(\mathbb{r} +
   \mathbb{M}^{T}\left(\boldsymbol{\lambda} +
   \mathbb{M}\,\mathbb{u} - \mathbb{d}_{M}\right)\right) \\
   \tilde{\mathbb{d}} - \mathbb{B}\,\mathbb{u}_p
   \end{bmatrix}

is assembled by :cxx:`ConstraintEnforcement::assembleCoupledSystem`,
where :math:`\mathbb{B} = \mathbb{M}\,\mathbb{T}` is the lifted
multiplier matrix, :math:`\tilde{\mathbb{d}}` the lifted right-hand side of
the multiplier constraints (see below) and
:math:`\boldsymbol{\lambda}` the Lagrange multipliers. The second block
row enforces the multiplier constraints at the new estimate, and the
first block row is the projected stationarity of the energy; the
:math:`\mathbb{B}^{T}\,\mathbb{B}` augmentation of the (1,1) block is
compensated by the constraint equation and improves the conditioning of
the system, which is otherwise symmetric indefinite: the linear solver
must be able to handle indefinite systems.

The rows of the multiplier matrix are equilibrated internally: each row
is divided by its norm and the norms are stored
(:cxx:`ConstraintEnforcement::multiplier_row_scales`), so that the
coupled system is better conditioned when the norms of the rows vary
over the mesh, which is the case for the weak-form row weightings of the
contact and normal-displacement constraints on refined or anisotropic
meshes. The multipliers of the coupled system are conjugate to the
equilibrated rows: they are stored and updated in the equilibrated
convention and divided by the stored norms when the multipliers are
returned by :cxx:`AbstractNonLinearEvolutionProblem::getConstraintMultipliers`,
so that they keep their physical units, the contact pressures. No
scaling parameter is exposed, the equilibration being an internal
numerical choice, see issue #545.

The Lagrange multipliers are first-class unknowns: they are stored in
the enforcement (:cxx:`ConstraintEnforcement::multipliers`), preserved
across rebuilds, and warm started by the prediction. The multipliers
associated with the constraints enforced by elimination are recovered
from the residual at the solution: at the solution the residual belongs
to the range of :math:`\mathbb{C}^{T}`, i.e.
:math:`\mathbb{r} = -\mathbb{C}^{T}\,\boldsymbol{\lambda}`, hence, block
per block, :math:`\boldsymbol{\lambda}_k =
-\mathbb{B}_{s,k}^{-T}\,\mathbb{r}_{s,k}`; both are returned by
:cxx:`ConstrainedNewtonSolver::getLagrangeMultipliers`, exposed by
:cxx:`AbstractNonLinearEvolutionProblem::getConstraintMultipliers`.

Constraints enforced by Lagrange multipliers are supported in parallel
computations, subject to the restrictions described in the parallel
computations subsection of this section.

The lifted right-hand side of the multiplier constraints
--------------------------------------------------------

The right-hand side of the multiplier constraints entering the coupled
system is the lifted right-hand side
:math:`\tilde{\mathbb{d}} = \mathbb{d}_M - \mathbb{M}\,\mathbb{g}`, set by
:cxx:`ConstraintEnforcement::particularSolution`, where
:math:`\mathbb{d}_M` is the right-hand side of the multiplier
constraints and :math:`\mathbb{g}` the particular solution of the
elimination constraints. It expresses the constraint on the primary
degrees of freedom: the multiplier constraints read
:math:`\mathbb{B}\,\mathbb{u}_p = \tilde{\mathbb{d}}`.

Parallel computations
---------------------

In parallel computations the coupled KKT system is assembled by
:cxx:`ConstraintEnforcement::assembleCoupledSystemParallel` as a
``mfem::HypreParMatrix`` in an interleaved ordering: the global row and
column space is ``[process 0 degrees of freedom][process 0 multiplier
rows][process 1 degrees of freedom][process 1 multiplier rows] ...``, so
that each process owns one contiguous range, as required by
``mfem::HypreParMatrix``. The system is the sequential one with the
lifting map replaced by the projection operator of the elimination
constraints, :math:`\mathbb{B} = \mathbb{M}\,\mathbb{P}`, the right-hand
side of the multiplier block being the violation
:math:`\mathbb{d}_M - \mathbb{M}\,\mathbb{u}` at the current estimate of
the unknowns, which reduces to the lifted right-hand side
:math:`\mathbb{d}\!\!~` when the particular solution is passed as current
estimate, as in the prediction:

.. math::

   \begin{bmatrix}
   \mathbb{P}^{T}\,\mathbb{J}\,\mathbb{P}
   + \mathbb{B}^{T}\,\mathbb{B} & \mathbb{B}^{T} \\
   \mathbb{B} & 0
   \end{bmatrix}
   \begin{bmatrix}
   \Delta\mathbb{u}_p \\
   \Delta\boldsymbol{\lambda}
   \end{bmatrix}
   =
   \begin{bmatrix}
   -\mathbb{P}^{T}\left(\mathbb{r} + \mathbb{M}^{T}\boldsymbol{\lambda}\right) \\
   \mathbb{d}_M - \mathbb{M}\,\mathbb{u}
   \end{bmatrix}

The multiplier rows of a constraint are distributed over the processes:
each process owns the rows associated with the constrained degrees of
freedom it owns, and the columns of a row are numbered in the local true
degrees of freedom of the process owning the row. The rows of the
constraints provided by the library fulfil this requirement by
construction, being built with ``mfem::ParBuildNormalConstraints``; a
custom constraint enforced by Lagrange multipliers in parallel
computations shall follow the same rule, see
:ref:`mfem_mgis_developer_guide_guidelines`.
:cxx:`ConstraintEnforcement::build` checks the requirement and rejects
the enforcement otherwise: the interleaved ordering makes the assembly
fully local, there being no gather/scatter of rows, right-hand sides or
solution, only because the multiplier rows of a process couple
exclusively to the degrees of freedom of that process.

This path has no coarse stage: a constraint tying degrees of freedom owned
by different processes, such as the uniform normal displacement, is rejected
by :cxx:`ConstraintEnforcement::build` as soon as one constraint of the
problem is enforced by Lagrange multipliers in a computation on several
processes. The branches of the solver which depend on the presence of
multiplier rows are decided by a global reduction, since a process may own
no multiplier row while another process does, e.g. when the rows of a
constraint are distributed over the processes and a process owns no
constrained degree of freedom.

The prediction
==============

The prediction of the state at the beginning of the time step solves a
linearized system which takes the constraints into account with their
own strategies: the constraints enforced by elimination are eliminated
in the prediction linear system, the reduced right-hand side being
:math:`-\mathbb{T}^{T}\left(\mathbb{B} + \mathbb{A}\,\mathbb{g}\right)`,
where :math:`\mathbb{B}` is the assembled linear form (the residual of
the problem at the beginning of the time step) and :math:`\mathbb{A}`
the tangent stiffness; the constraints enforced by Lagrange multipliers
enter the coupled KKT system of the prediction, whose solution yields
the predicted Lagrange multipliers, which warm start the resolution.
For a linear problem the constrained prediction is the exact solution
of the constrained linear problem, multipliers included: the Newton
iterations then converge at the first iteration, which is checked by
``PredictionWithConstraintsTest`` and by the first load case of
``FractureSurfaceTest``.

The active set of the unilateral constraints
============================================

Statement
---------

A unilateral constraint reads

.. math::

   \mathbb{C}\,\mathbb{u} \leq \mathbb{d}

: each row prescribes that the corresponding quantity must not exceed
the right-hand side. For the contact constraints of the library
(:cxx:`FractureSurfaceConstraint` and :cxx:`RigidBodyUnilateralContact`),
the rows prescribe that the normal displacement on the selected
boundaries must not exceed an admissible maximal normal displacement,
the gap, which may depend on the time through the gap function
(:cxx:`FractureSurfaceConstraint::addGap`). The rows of the constraint
matrix are then the candidate rows of the constraint
(:cxx:`AbstractConstraint::getCandidateConstraintMatrix`): the rows which
may become active.

The constraint matrix exposed by the constraint
(:cxx:`AbstractConstraint::getConstraintMatrix`) holds a subset of the
candidate rows — the active set — and is rebuilt by
:cxx:`FractureSurfaceConstraint::rebuildExposedData` (resp. the analogous
method of :cxx:`RigidBodyUnilateralContact`) whenever the active set
changes: the exposed matrix, the row starts and the right-hand side
contain only the active rows. The guard which checks that a degree of
freedom is handled by at most one constraint uses the candidate rows,
since the constraint may expose any of them.

.. figure:: img/ActiveSetScheme.png
   :width: 70%
   :align: center

   The active set of a unilateral constraint: the candidate rows of the
   contact boundary (the top boundary, badge 4), a subset of which is
   active (thick line) and is treated as an equality by the solver; the
   inactive rows (thin line) are not enforced. The rigid punch (badge 2)
   descends towards the contact boundary; the gap between the punch and
   the contact boundary is the admissible maximal normal displacement
   (badge 3). The normal displacement is constrained on the left and
   bottom boundaries (badge 1, sliding supports).

The active-set method
---------------------

The unilateral constraints are handled by an active-set method
implemented in :cxx:`ConstrainedNewtonSolver::Mult`: the nonlinear
problem is solved repeatedly with the current active set, the active set
being updated from the solution provided by the previous solve, until it
stabilizes:

.. figure:: img/ActiveSetLoop.png
   :width: 70%
   :align: center

   The active-set iteration of :cxx:`ConstrainedNewtonSolver::Mult`.

1. the nonlinear system is solved with the current active set: the
   active rows are treated as equalities by the enforcement strategies
   described above, and the inactive rows are not enforced;
2. the active set is updated from the solution estimate by
   :cxx:`AbstractConstraint::updateActiveSet`: the rows whose gap is
   violated are activated, and the rows already active are kept (the
   active set grows monotonically, which prevents chattering); the
   method returns whether the exposed constraint data changed;
3. in parallel computations the stability of the iteration is
   synchronized across the processes, else the nonlinear solves would
   not be synchronized;
4. if the active set changed, the enforcement data are rebuilt
   (:cxx:`ConstraintEnforcement::build`) and the iteration restarts at
   step 1, at most
   :cxx:`ConstrainedNewtonSolver::maximum_active_set_iterations` times;
   otherwise the iteration stops.

An empty active set is valid: it corresponds to a constraint which is
inactive everywhere, and in parallel computations a process may own no
constrained degree of freedom at all; :cxx:`ConstraintEnforcement::build`
skips the constraints whose exposed matrix is empty.

The KKT conditions and the contact pressures
--------------------------------------------

At the solution of the active-set iteration, the exposed rows satisfy
the equilibrium equations with the multipliers, the gap is non-negative
on the candidate rows and the product of the gap and of the multiplier
vanishes: a row which is active (zero gap) carries the pressure, a row
which is inactive (positive gap) carries no pressure. The last KKT
condition, i.e. a non-negative multiplier (the contact pressure cannot
pull), is not enforced: an active row is never released, hence the
contact becomes adhesive if the surfaces shall separate. The sign of the
multipliers must be checked in this case. The multipliers of the
active rows are the contact pressures; they are returned by
:cxx:`AbstractNonLinearEvolutionProblem::getConstraintMultipliers` and
checked against the analytical solutions by
``FractureSurfaceTest`` (the pressure is :math:`p/3` in the interior
of the contact boundary and :math:`p/6` at the corners for the pressure
:math:`p` of the active load case) and by
``RigidBodyUnilateralContactTest``.

Unilateral constraints and Lagrange multipliers
-----------------------------------------------

A unilateral constraint whose strategy is ``LagrangeMultipliers`` exposes
its active rows as the multiplier rows of the coupled KKT system: the
contact pressures are then first-class unknowns of the system, warm
started across the time steps and across the active-set updates (the
multipliers are preserved by :cxx:`ConstraintEnforcement::build`, which
resizes them while preserving the values of the first rows). The mixed
strategies — some constraints enforced by elimination, some by Lagrange
multipliers, unilateral or not — are checked by
``HybridConstraintStrategyTest`` and by
``FractureSurfaceTest`` with the ``LagrangeMultipliers`` strategy.

Friction
--------

The unilateral contact constraints are frictionless by default. Coulomb
friction is selected by the ``FrictionModel`` parameter, whose value is
a dictionary with a single key, the name of the friction model,
associated with a dictionary of the parameters of the model, as
extracted by :cxx:`extractFactoryArgument`; the only valid key is
currently ``Coulomb``, whose dictionary accepts the required
``FrictionCoefficient`` key, associated with a strictly positive value,
the optional ``Method`` key, selecting the friction resolution method
among ``FrictionForce`` (the default), ``FixedMultiplier`` and
``Regularized``, and the ``Regularization`` key, associated with a
strictly positive value, which is the regularization parameter of the
``Regularized`` method and is required for it.

The ``Regularized`` method is implemented for the contact constraints
enforced by Lagrange multipliers and by elimination. The contact
constraints enforced by Lagrange multipliers being sequential-only, their
friction is sequential-only as well; the friction of the contact
constraints enforced by elimination is supported in sequential and in
parallel computations. For each exposed contact row, the slip
:math:`\mathbf{s}` is the tangential component, with respect to the
contact normal :math:`\mathbf{n}_r`, of the displacement of the contacted
node since the beginning of the time step. The normal is evaluated at the
initial position of the node, hence corresponds to a small
sliding linearization. With :math:`\mu` the friction coefficient,
:math:`\lambda_N` the normal force supported by the node and
:math:`\varepsilon` the regularization parameter, the friction force
opposes the slip and saturates at the Coulomb bound :math:`\mu
\lambda_N`:

.. math::

   \mathbf{t} = -\mu\,\lambda_N\,\frac{\mathbf{s}}{\sqrt{|\mathbf{s}|^2 + \varepsilon^2}}

In the stick regime, i.e. when :math:`|\mathbf{s}| \ll \varepsilon`, the
law behaves as a stiff tangential spring of stiffness
:math:`\mu\,\lambda_N/\varepsilon`; in the slip regime, i.e. when
:math:`|\mathbf{s}| \gg \varepsilon`, the force saturates at
:math:`\mu\,\lambda_N` and opposes the slip direction. The law only
approximates the Coulomb law, the exact friction cone being recovered in
the limit :math:`\varepsilon \to 0`; the slip being smooth in the
displacement, the friction law is differentiated by the Newton iteration
directly: the friction force and its consistent tangent are added to the
residual and to the jacobian of the :cxx:`ConstrainedNewtonSolver` by
the :cxx:`ContactConstraintBase::addFrictionContribution` hook. The Newton
iteration may oscillate when :math:`\varepsilon` is small with respect to
the displacements. The
implementation is checked by ``RigidBodyFrictionTest``: in
the stick regime the interface slip is proportional to the regularization
parameter and inversely proportional to the friction coefficient, and in
the slip regime the friction force saturates at the Coulomb bound, any
increment of the drive being converted into slip.

The normal force :math:`\lambda_N` setting the Coulomb bound must be
known during the resolution. For the contact constraints enforced by
Lagrange multipliers, it is an unknown of the coupled KKT system and is
available at each Newton iteration. For the contact constraints enforced
by elimination, it is only recovered after the resolution, hence an
estimate must be used, selected by the ``MultiplierEstimate`` method
parameter of the elimination strategy:

- ``Lagged`` (the default): the multipliers recovered from the previous
  internal solve are used. The estimate is refreshed after each internal
  solve of the active-set loop and the loop iterates while the estimate
  moves, so that the friction bound converges to a fixed point;
- ``NewtonStep``: the multipliers are recovered from the residual at each
  Newton step, which makes the bound fresher at the price of an extra
  recovery per Newton iteration.

The recovery itself is the one used by
:cxx:`ConstrainedNewtonSolver::getLagrangeMultipliers`: at the solution
of the constrained problem the residual belongs to the range of
:math:`C^T`, hence, block per block,
:math:`\lambda_k = -B_s^{-T} r_s`; at any other estimate of the solution
this is an estimate of the multipliers. Both estimates converge to the
same fixed point, which is checked by ``RigidBodyFrictionTest``.

The ``FrictionForce`` method is implemented for the contact constraints
enforced by Lagrange multipliers and by elimination, in sequential and,
for the constraints enforced by elimination, in parallel computations.
In the stick regime, i.e. while the tangential reaction remains below the
Coulomb bound, the stick is enforced by tangential rows locking the
tangential displacement of the contacted nodes: the reaction of these
rows is the friction traction, and the Newton iteration differentiates
the lock directly. After each internal solve, the Coulomb bound is checked
against the normal force supported by the node: when the bound is
violated the node enters the slip regime, the tangential rows are removed
and the saturated traction :math:`\mu \lambda_N` is applied as a nodal
force, whose direction is first the one of the tangential reaction. With
:math:`\mathbf{f}` the opposite of this force, its direction is then
updated after each internal solve by a projection on the Coulomb cone:

.. math::

   \mathbf{f} \leftarrow \mu\,\lambda_N\,
   \frac{\mathbf{f} + \rho\,\mathbf{s}}{|\mathbf{f} + \rho\,\mathbf{s}|}

where :math:`\rho` is a secant stiffness estimated from the slips and the
forces given by the last two internal solves. At convergence,
:math:`\mathbf{f}` and :math:`\mathbf{s}` are parallel, whatever the value
of :math:`\rho`. If the friction force does not oppose the slip, the node
sticks again. The active-set loop iterates while the friction forces move,
so that the friction state converges to a fixed point.

At the beginning of each time step, all the nodes stick: they are locked at
their last tangential displacement. The degrees of freedom handled by a
Dirichlet boundary condition or by another constraint are not locked. A
node which leaves the contact and comes back during the same time step
slips. The implementation is checked by ``RigidBodyFrictionTest`` and by
``RigidBodyCoulombFrictionTest``, which checks the contact and friction
laws at each node and compares the forces to the ones given by an
independent solver.

The ``FixedMultiplier`` method is implemented for the contact constraints
enforced by Lagrange multipliers, which are the only ones supporting it:
the stick is enforced by the tangential rows, as for the FrictionForce
method, and in the slip regime the equality prescribed by the tangential
rows is replaced by a Dirichlet condition on their multiplier, fixed to
the saturated friction traction, lagged across the internal solves as
for the FrictionForce method. The saturated traction then enters the
equilibrium through the term :math:`M^T \lambda` of the coupled system,
instead of being applied as an external nodal force. The stick to slip
transition and the lagged multiplier are refreshed, and converged to a
fixed point, by the same mechanism as the FrictionForce method. The
implementation is checked by ``RigidBodyFrictionTest``: the interface
slip in the stick regime is identical to the FrictionForce one, and the
slip increment to drive increment ratio in the slip regime is one. The
enforcement machinery rejects the FixedMultiplier method for the contact
constraints enforced by elimination, with a meaningful error message,
see issue #547. The exact solution of the Coulomb friction
complementarity problem by a semismooth Newton method is tracked by
issue #549.

Unilateral constraints and the prediction
-----------------------------------------

The prediction uses the active set exposed by the previous resolution:
the predicted state satisfies the active rows as equalities. The active
set changes at the contact transitions, which the prediction cannot
foresee: the time steps in which the active set changes require at least
one Newton iteration, the others converge at the first iteration for a
linear problem, which is checked by the first load case of
``FractureSurfaceTest`` (the constraint is inactive and the active
set is stable).

Guards and limitations
======================

- a degree of freedom must be handled by at most one essential boundary
  condition or by one multi-point constraint; the check, done when a
  boundary condition or a constraint is added to the problem, uses the
  candidate rows of the unilateral constraints;
- the constrained degrees of freedom must not be handled by Dirichlet
  boundary conditions, as checked by the guards of
  :cxx:`AbstractNonLinearEvolutionProblem::addBoundaryCondition` and by
  :cxx:`ConstraintEnforcement::build`;
- the rows of the constraints enforced by Lagrange multipliers must be
  processor-local in parallel computations, and they cannot be used with a
  constraint tying degrees of freedom of several processes, see the parallel
  computations subsection of the section devoted to these constraints;
- the coarse couplings of the elimination strategy are part of the
  elimination operator built by
  :cxx:`ConstraintEnforcement::buildProlongation`, which is used by the
  solver and by the prediction;

Verification
============

The enforcement machinery is checked against the analytical solutions of
the associated linear elasticity problems by
``ConstrainedSlidingTest`` (MFEM Example 28),
``ImposedNormalDisplacementTest``,
``ImposedNormalDisplacementEvolutionTest``,
``ImposedNormalDisplacementUniaxialTensile2DTest``,
``ImposedNormalDisplacementUniaxialTensile3DTest``,
``UniformNormalDisplacementTest``,
``UniformNormalDisplacement3DTest``,
``ImposedNormalDisplacement3DTest``,
``FractureSurfaceTest``,
``RigidBodyUnilateralContactTest``,
``HybridConstraintStrategyTest`` and
``PredictionWithConstraintsTest``; the commented examples of
:ref:`mfem_mgis_basic_tests` document the same setups with their schemes
and results.