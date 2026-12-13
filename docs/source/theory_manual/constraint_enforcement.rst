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

The common parameters, read by the resolution from the first constraint
of the problem, are: ``MaximumActiveSetIterations`` (integer greater than or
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
processor-local projection operator :cxx:`mfem::EliminationProjection`,
which is built by :cxx:`ConstraintEnforcement::prepareProjector` from
the eliminators of the blocks; the reduced jacobian is
:math:`\mathbb{P}^{T}\,\mathbb{J}\,\mathbb{P}` with identity rows in
place of the zero rows associated with the slaved degrees of freedom, so
that the system remains square and nonsingular
(:cxx:`ConstraintEnforcement::reducedJacobianParallel`).

Some constraints tie degrees of freedom which span several MPI
processes, so that their block structure is not processor-local: the
local elimination leaves the values taken by these constraints on the
different processes free. The constraint then exposes a coarse row
(:cxx:`AbstractConstraint::getCoarseRow`) defining the scalar quantity
which must take the same value on all the processes, and
:cxx:`ConstrainedNewtonSolver::applyCoarseCorrection` ties these values
together by solving a bordered system with a star-topology Schur
complement, the reference process being rank 0.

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
   \mathbb{M}^{T}\boldsymbol{\lambda}\right) \\
   \mathbb{d}\!\!~ - \mathbb{B}\,\mathbb{u}_p
   \end{bmatrix}

is assembled by :cxx:`ConstraintEnforcement::assembleCoupledSystem`,
where :math:`\mathbb{B} = \mathbb{M}\,\mathbb{T}` is the lifted
multiplier matrix, :math:`\mathbb{d}\!\!~` the lifted right-hand side of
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

Constraints enforced by Lagrange multipliers are sequential only:
:cxx:`ConstraintEnforcement::build` rejects them in parallel computations.

The lifted right-hand side of the multiplier constraints
--------------------------------------------------------

The right-hand side of the multiplier constraints entering the coupled
system is the lifted right-hand side
:math:`\mathbb{d}\!\!~ = \mathbb{d}_M - \mathbb{M}\,\mathbb{g}`, set by
:cxx:`ConstraintEnforcement::particularSolution`, where
:math:`\mathbb{d}_M` is the right-hand side of the multiplier
constraints and :math:`\mathbb{g}` the particular solution of the
elimination constraints. It expresses the constraint on the primary
degrees of freedom: the multiplier constraints read
:math:`\mathbb{B}\,\mathbb{u}_p = \mathbb{d}\!\!~`.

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
   violated are activated and the satisfied ones are deactivated; the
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
the equilibrium equations with the multipliers, and the complementarity
conditions hold on the candidate rows: the gap is non-negative, the
multiplier associated with a row is non-negative (the contact pressure
cannot pull) and the product of the gap and of the multiplier vanishes:
a row which is active (zero gap) carries the pressure, a row which is
inactive (positive gap) carries no pressure. The multipliers of the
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
among ``FrictionForce`` (the default), ``FixedMultiplier``,
``Regularized``, ``SemiSmoothNewton`` and ``PrimalDualActiveSet``, the
``TangentialMultiplier`` key, selecting the treatment of the tangential
multipliers of the slipping nodes in the ``SemiSmoothNewton`` method, and
the ``Regularization`` key, associated with a strictly positive value,
which is the regularization parameter of the ``Regularized`` method and
of the ``PrimalDualActiveSet`` method, required for both; the
``PrimalDualActiveSet`` method also requires the ``TangentialStiffness``
key, associated with a strictly positive value, the tangential contact
stiffness of its elastic-plastic predictor.

The ``Regularized`` method is implemented for the contact constraints
enforced by Lagrange multipliers and by elimination. The contact
constraints enforced by Lagrange multipliers being sequential-only, their
friction is sequential-only as well; the friction of the contact
constraints enforced by elimination is supported in sequential and in
parallel computations. For each exposed contact row, the slip
:math:`\mathbf{s}` is the tangential component of the displacement of the
contacted node with respect to the contact normal :math:`\mathbf{n}_r`,
which is frozen at its initial evaluation, hence corresponds to a small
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
the :cxx:`ContactConstraintBase::addFrictionContribution` hook. The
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
and the saturated traction :math:`\mu \lambda_N` antiparallel to the
current relative motion of the node is applied as a nodal force. The
slip direction follows the slip increment over the time step, measured
with respect to the predictor state, rather than the accumulated slip:
under reversal or unloading the accumulated direction would make the
kinetic friction push the node along its motion instead of resisting it.
The direction is updated by an under-relaxed blend toward the slip
increment direction, because the raw increment mixes the physical slip
with the transient of the solver itself and would make the direction flip
from one active-set iteration to the next, which makes the friction force
oscillate. This force is lagged across the internal
solves and the active-set loop iterates while it moves, so that the
friction state converges to a fixed point. The contacted nodes shared
with a boundary element carrying another attribute are not locked
tangentially, as the tangential degree of freedom of such a node is
prescribed by another constraint; these nodes slip and carry the
saturated friction force. The stick to slip transition is irreversible
within a time step. The implementation is checked by
``RigidBodyFrictionTest``: in the stick regime the interface slip is the
tangential displacement of the contacted nodes when they enter the active
set, independently of the friction coefficient, and in the slip regime
the slip increment to drive increment ratio is one.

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

Semismooth Newton resolution of the friction complementarity problem
--------------------------------------------------------------------

The three resolution methods of the previous section avoid solving the
friction complementarity problem directly: ``FrictionForce`` and
``FixedMultiplier`` apply the saturated traction, which depends on the
normal multiplier, as a lagged quantity refreshed by the outer active-set
iteration, and ``Regularized`` smooths the friction cone. Issue #549
formulates the exact solution of the complementarity problem as a non
smooth equation system solved by a semismooth Newton method.

At each contacted node, with :math:`\lambda_N` the normal contact force,
:math:`\lambda_t` the tangential traction, :math:`g` the gap and
:math:`\mathbf{s}` the slip, the Coulomb law reads:

.. math::

   \lambda_N \ge 0, \quad g \ge 0, \quad \lambda_N g = 0, \quad
   |\lambda_t| \le \mu \lambda_N, \quad \lambda_t \cdot \mathbf{s} = 0,

the tangential complementarity being expressed by the projection of the
tangential traction onto the friction disk of radius :math:`\mu
\lambda_N`. The complementarity conditions are recast as a single non
smooth equation using the projection onto the friction cone, or a
complementarity function such as the Fischer-Burmeister function, so that
the frictional contact system reads :math:`F(z) = 0` with :math:`F`
semismooth, :math:`z` gathering the displacements and the contact
multipliers, which the multi-point constraint machinery already carries
as first-class unknowns in the coupled KKT system. The semismooth Newton
method linearizes :math:`F` with a generalized Jacobian and solves the
resulting linear system, updating the stick/slip state and the
multipliers simultaneously. It converges locally superlinearly without
lagging the friction force and without regularizing the friction cone,
and the Coulomb bound is satisfied exactly at the solution. This
resolution method is selected by the ``Method`` key of the ``Coulomb``
friction model, see issue #549.

A first implementation of this resolution method, evaluating the
saturated traction explicitly from the slip and from the normal force at
each Newton iteration, was investigated and found unsound: the friction
contributions are evaluated during the Newton iterations, where the
contact multipliers and the slip are not converged yet, so an explicit
evaluation creates a feedback loop between the friction force and the
current iterate, which destabilizes the Newton iterations as soon as the
slip is small. A stable semismooth Newton method therefore requires the
stick/slip state and the tangential traction to be part of the
linearized system itself, i.e. to be resolved together with the
displacements in the coupled system, as in a primal-dual active-set
method where the state transitions are resolved by the iterations
coupled with the linearized system rather than by an explicit
evaluation. The formulation itself was
validated on a one dimensional analytical benchmark (an elastic node on a
Coulomb foundation), where the semismooth Newton method converges to the
exact solution in both the stick and the slip regimes from arbitrary
initial guesses. A first integration of the normal map equation into the
coupled system, where the equation of the tangential rows is the
linearized friction law solved simultaneously with the displacements and
the multipliers, was investigated and exhibits a branch chatter: the
Newton iteration converges and then becomes unstable, the residual
growing geometrically, because the branch switches are not stabilized.
Three stabilization strategies were then investigated, and each of them
exposed a more precise obstruction:

- evaluating the branch of the generalized Jacobian at every Newton
  iteration produces a limit cycle of the residual: the branch switches
  are consistent with the iterate but not with the linearized system
  built at the previous iterate;
- freezing the branch and the sign of the normal map argument for the
  whole Newton solve makes each internal solve a linear problem solved
  at the first iteration, but the branch and the sign must then be
  refreshed by the active set loop, which iterates until they stabilize:
  the iteration becomes unstable when the normal multiplier crosses
  zero, because the friction disk then inverts and the friction law
  amplifies the perturbation instead of damping it;
- with the branch frozen, the linear solve of the internal iteration
  fails in the slip regime: the friction law equation of a slipping row
  is an equation of the tangential and normal multiplier increments
  only, with no displacement increment, and the coupled system becomes
  nearly singular along the tangential motion of the contacting body:
  the residual remains tiny while the correction grows geometrically,
  which no residual based line search can detect.

The exact resolution of the Coulomb law therefore requires a row
structure of the coupled system that is different from the replacement
of the tangential equality rows. Two routes are implemented, selected
by the ``TangentialMultiplier`` key of the ``Coulomb`` friction model:

- ``Eliminated``, the default: the tangential multipliers of the
  slipping nodes are eliminated from the equilibrium instead of being
  replaced. A slipping node exposes no tangential row, and the saturated
  friction load, the friction bound :math:`\mu \lambda_N` applied along
  the slip direction, is applied as an external load whose derivative
  with respect to the normal multiplier extends the transpose of the
  lifted multiplier matrix of the coupled system, so that the friction
  load and the normal force are resolved simultaneously. A sticking node
  keeps its tangential rows locking its tangential displacement, its
  tangential multiplier being the stick reaction;
- ``Prescribed``: the slipping nodes keep their tangential rows, whose
  multipliers are prescribed through Dirichlet rows on the multiplier
  increments, as in the ``FixedMultiplier`` method. The prescribed
  value, the saturated traction, is refreshed from the current normal
  multipliers at each Newton iteration instead of being lagged across
  the internal solves, hence the lag on the friction bound vanishes at
  convergence and the Coulomb law is satisfied exactly at the solution
  of each internal solve. This route keeps the multiplier matrix
  unchanged, whereas the ``Eliminated`` route removes the tangential
  rows of the slipping nodes.

In both routes the stick/slip state is resolved by the outer active-set
loop, which iterates the internal solves until the branches and the
friction state stabilize, as in a primal-dual active-set method where
the state transitions are resolved by the iterations rather than by the
linear algebra of a single solve. The ``Eliminated`` route is supported
by the ``LagrangeMultipliers`` and by the ``Elimination`` strategy on
two dimensional meshes: for the ``Elimination`` strategy, the normal
force supporting the friction bound is recovered from the multiplier
estimate, as for all the friction resolution methods enforced by
elimination, hence the Coulomb bound is estimated across the internal
solves. The ``Prescribed`` route prescribes the multipliers of the
coupled system and is therefore supported by the ``LagrangeMultipliers``
strategy only. The extension to three dimensional meshes, which requires a
three dimensional test scenario with boundary attributes, is the remaining
work of issue #549.

The re-stick of the slipping nodes is resolved by an elastic predictor
trial, run once per time step before the active-set loop: the tangential
rows of the slipping nodes which have come to rest are exposed, locking
their tangential displacement at the reference state, the increment is
solved once with this trial row structure, and a probed node whose tie
reaction, the friction required to hold it, remains within the Coulomb
bound sticks again. A slipping node is probed only when it has come to
rest, i.e. when its tangential slip increment over the last update
vanishes: a node that is still moving is fed the kinetic friction force
and is not a re-stick candidate. This gate is essential, since re-sticking
a moving node during the unload ramp freezes the interface before the
elastic recovery has taken place, and the answer of the unloading scenario
becomes strongly step-dependent. The trial is a dedicated solve: the stick
to slip bound test and the re-stick decision never see the same solve,
which prevents the period-2 oscillation of the re-evaluated rules, since
an over-bound node tied down is stationary yet demands to slide. The trial
solve is required because the tie reaction of a slipping node is not
recoverable from the solve of the mixed state: at the kinetic fixed point
the elastic force balances the saturated friction force exactly, hence the
tie reaction sits exactly at the friction bound and the stick/slip branch
cannot be decided from it. The hold phase of the staged scenario is a true
hold, with a constant normal force: the compression is held constant over
the hold third, since with a ramping compression the Poisson drift of the
contacting nodes keeps their tangential slip increment away from zero and
no node is ever detected at rest. A time step refinement study shows that
the trial makes the unloading scenario rate-independent, and reduces the
step dependence of the staged hold from about two percent with a
fluctuating character, pure ratcheting, to about one and a half percent,
concentrated in the re-stick of the nodes whose tie reaction sits at the
friction bound. An increment-based rest criterion is inherently
step-scale-dependent, since the slip increments scale with the inverse of
the number of time steps: resolving the marginal re-stick decisions
consistently requires a primal-dual active-set iteration on the friction
active set, which is the ``PrimalDualActiveSet`` method described below.
The friction direction following the slip increment, under-relaxed to
prevent the chatter of the active-set iteration, resolves the kinetic
push of the accumulated slip direction under reversal and unloading.

The ``PrimalDualActiveSet`` method builds on the ``Eliminated`` route of
the ``SemiSmoothNewton`` method and resolves the friction state in two
phases. The elastic-plastic predictor runs first: the tangential
interface is an elastic spring of the ``TangentialStiffness`` stiffness
yielding at the Coulomb bound, the friction force being the smooth cone
of the elastic slip -- the total slip minus the plastic slip accumulated
by the node -- regularized by the ``Regularization`` parameter so that
the law is differentiable at vanishing elastic slip, the sharp
saturation chattering under slip reversal. The plastic slip is frozen
during the internal solves of a time step and committed when the
active-set loop stabilizes, so that the next time step starts from a
plastic state consistent with the solution of this time step. The
predictor is the internal elastic-plastic machinery: it is not
user-selectable, selecting ``ElasticPlastic`` as the ``Method`` being
rejected as an invalid method. Once the predictor has reached a fixed
point and the unilateral active set has settled -- the multipliers of an
internal solve reflecting the row layout of the previous update only --
the primal-dual active-set refinement takes over: the sticking nodes
lock their tangential displacement through their tangential rows and the
slipping nodes carry the saturated friction load, the Coulomb bound
clamped at zero applied along the slip direction, eliminated from the
equilibrium and coupled with the normal multiplier, as in the
``Eliminated`` route. The resolution phase persists across the time
steps: the predictor runs at the first time step only, the refinement of
a step being warm started from the state of the previous step.

The re-stick of the refinement is resolved by the elastic predictor
trial run within the active-set loop: the slipping nodes which have come
to rest are tied at the current state of the iteration, the increment is
solved once with the trial row structure, and a tied node whose tie
reaction falls within the Coulomb bound sticks again, locked at its
settled position. A node is a re-stick candidate when its displacement
is stable across the updates, i.e. when it has reached the fixed point
of the active-set iteration: unlike the slip increment over the time
step, which does not vanish for a node which moved during the step and
settled since, the displacement increment across the updates measures
the residual motion of the iteration and is independent of the time step
count. Each node is probed at most once per time step: a ratchet
prevents the period-2 oscillation of a marginal node which the trial
sticks again and the bound test releases from the mixed-state reaction,
the active-set loop otherwise never stabilizing.

The staged hold scenario checks the method: the answer converges to the
rate-independent static limit, the interface slip being stable within a
fraction of a percent between 40 and 80 time steps, the slipping nodes
which have come to rest during the hold being repaired to the static
state their demand corresponds to. The residual coarse-step error, about
twelve percent at five time steps, lives in the creep and settle dynamics
of the contacting nodes and is invariant with respect to the re-stick
criterion: strict agreement across the time step counts would require
resolving the friction state by a full complementarity solver rather than
the lagged tied probe, see issue #551. The method is checked by
``RigidBodyFrictionTest`` in the stick regime, the slip regime and the
staged hold scenario; it is supported on two dimensional meshes for the
contact constraints enforced by Lagrange multipliers.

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
- the constraints enforced by Lagrange multipliers are sequential only;
- the coarse couplings of the elimination strategy are enforced by
  :cxx:`ConstrainedNewtonSolver::applyCoarseCorrection`; the prediction
  skips them, the prediction being an approximate initial guess.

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