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
Lagrange multipliers, and preserves the Lagrange multipliers of the rows
which are still active, so that they can be warm started. The multipliers
of a resolution which failed are discarded: the next resolution starts
from those of the last converged one.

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
                     mfem_mgis::Parameters{{"Tolerance", 1e-8}}}}}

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
- ``SchurComplement`` (not implemented yet, see `issue #543 <https://github.com/thelfer/mfem-mgis/issues/543>`__): the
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
the unilateral constraints) and ``LinearSolver`` (the linear solver of the
problem by default, name of a linear solver registered in the
:cxx:`LinearSolverFactory` factory or dictionary whose single key is this
name and whose value is a dictionary of options, which overrides the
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
`issue #543 <https://github.com/thelfer/mfem-mgis/issues/543>`__: the Schur complement formulation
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

Both strategies are the two routes of :cite:`ainsworth_essential_2001`:
the paper characterizes the solution of the constrained problem by the
Karush Kuhn Tucker conditions, which the ``LagrangeMultipliers``
strategy solves, and reduces them to the elimination of the constrained
degrees of freedom, which the ``LiftingMap`` method performs. The
decomposition :math:`\mathbb{u} = \mathbb{g} + \mathbb{T}\,\mathbb{u}_p`
is the lifting of the paper, the columns of the lifting map spanning the
null space of the constraint matrix onto which the projector of the
paper projects; the blocks of the constraint matrix reflect the
conditions under which the paper applies the constraints sequentially;
and the multipliers recovered from the residual for the eliminated
constraints play the role of the reactions of the paper. The paper
bounds the condition number of the reduced system by those of the
stiffness matrix and of the constraint matrix, which underlines the
sensitivity of the constrained system to the scaling of the rows of the
constraints.

Building the prolongation matrix of the constraints outside of the
enforcement — a rectangular map of the independent degrees of freedom to
the true ones, composed with the prolongation matrix of the finite
element space — and reducing the assembled system by a triple product
was considered as an alternative and was not followed. The prolongation
matrix of an MFEM finite element space carries the constraints which are
inherent to the space — the shared degrees of freedom, the hanging nodes
of the adaptive refinements and the periodicities — and the space has no
interface for user-defined constraints: the constraints of MFEM are
handled at the solver level, by the framework cited above. The algebra
of the triple product route is the one of the ``LiftingMap`` method,
which the library assembles at the enforcement level; composing the
operators there rather than at the space level keeps the Newton
iteration, the active set which changes during the resolution, the
time-dependent right-hand side of the constraints, the warm started
multipliers and the per-constraint strategies under the control of the
solver, none of which a one-shot reduction of an assembled system can
accommodate. For a linear problem with a fixed constraint set the
reduction is exact and both routes give the same solution; the cost of
the choice is a linear algebra which the library maintains itself,
checked against the analytical solutions of the associated linear
problems.

The constraints enforced by elimination
=======================================

Blocks, slaved and primary degrees of freedom
---------------------------------------------

Each block of the constraint matrix is handled by
:cxx:`mfem::Eliminator`. For a block, the slaved (secondary) degrees of
freedom are selected by a Gaussian elimination of the rows of the block:
the largest entry of each row, once the previous rows have been
eliminated, designates its slaved degree of freedom. This choice keeps
the elimination map well conditioned.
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
form the multiplier matrix :math:`\mathbb{M}`. The residual monitored by
the Newton iterations is augmented with the transposed multiplier
constraint residual :math:`\mathbb{M}^{T}\,\mathbb{W}\left(\mathbb{M}\,
\mathbb{u} - \mathbb{d}_M\right)`, so that it does not vanish at an
estimate of the solution which satisfies the equilibrium equations
without satisfying the multiplier constraints. :math:`\mathbb{W}` is a
diagonal matrix which converts the residual of each row into a force:
the weight of a row is the ratio of the largest diagonal term of the
jacobian among the degrees of freedom of the row and of the squared
norm of the row
(:cxx:`ConstraintEnforcement::getMultiplierRowWeight`). The coupled KKT
system solved at each Newton iteration is

.. math::

   \begin{bmatrix}
   \mathbb{T}^{T}\,\mathbb{J}\,\mathbb{T}
   + \mathbb{B}^{T}\,\mathbb{W}\,\mathbb{B} & \mathbb{B}^{T}\,\mathbb{S} \\
   \mathbb{S}\,\mathbb{B} & 0
   \end{bmatrix}
   \begin{bmatrix}
   \Delta\mathbb{u}_p \\
   \mathbb{S}^{-1}\,\Delta\boldsymbol{\lambda}
   \end{bmatrix}
   =
   \begin{bmatrix}
   -\mathbb{T}^{T}\left(\mathbb{r} +
   \mathbb{M}^{T}\left(\boldsymbol{\lambda} +
   \mathbb{W}\left(\mathbb{M}\,\mathbb{u} - \mathbb{d}_{M}\right)\right)\right) \\
   \mathbb{S}\left(\tilde{\mathbb{d}} - \mathbb{B}\,\mathbb{u}_p\right)
   \end{bmatrix}

It is assembled by :cxx:`ConstraintEnforcement::assembleCoupledSystem`,
where :math:`\mathbb{B} = \mathbb{M}\,\mathbb{T}` is the lifted
multiplier matrix, :math:`\mathbb{S}` the diagonal matrix of the row
scale factors, the ratio of the largest diagonal term of the jacobian
among the degrees of freedom of the row and of the norm of the row
(:cxx:`ConstraintEnforcement::getMultiplierRowScale`), which scale the
multiplier rows so that the system is well conditioned for the
iterative linear solvers whatever the units,
:math:`\tilde{\mathbb{d}}` the lifted right-hand side of the multiplier
constraints (see below) and :math:`\boldsymbol{\lambda}` the Lagrange
multipliers, which are updated by the scaled solution of the multiplier
block. The second block row enforces the multiplier constraints at the
new estimate, and the first block row is the projected stationarity of
the augmented energy; the
:math:`\mathbb{B}^{T}\,\mathbb{W}\,\mathbb{B}` augmentation of the (1,1)
block is compensated by the constraint equation and improves the
conditioning of the system, which is otherwise symmetric indefinite:
the linear solver must be able to handle indefinite systems. The
prediction solves the same system.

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
so that they are conjugate to the rows provided by the constraint: the
nodal forces divided by the scale factors of the rows. The
norms of the rows of :math:`\mathbb{M}` being equal to one, the weights
and the scale factors :math:`\mathbb{W}` and :math:`\mathbb{S}` reduce
to the diagonal matrix of the characteristic stiffnesses of the rows. No
scaling parameter is exposed, the equilibration being an internal
numerical choice, see `issue #545 <https://github.com/thelfer/mfem-mgis/issues/545>`__.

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
constraints, :math:`\mathbb{B} = \mathbb{M}\,\mathbb{P}`, and the same
weights and scale factors :math:`\mathbb{W}` and :math:`\mathbb{S}`: the
multiplier rows are scaled by the process owning them, so that the rows
with remote columns carry the scale of their owner, see `issue #577 <https://github.com/thelfer/mfem-mgis/issues/577>`__:

.. math::

   \begin{bmatrix}
   \mathbb{P}^{T}\,\mathbb{J}\,\mathbb{P}
   + \mathbb{B}^{T}\,\mathbb{W}\,\mathbb{B} & \mathbb{B}^{T}\,\mathbb{S} \\
   \mathbb{S}\,\mathbb{B} & 0
   \end{bmatrix}
   \begin{bmatrix}
   \Delta\mathbb{u}_p \\
   \mathbb{S}^{-1}\,\Delta\boldsymbol{\lambda}
   \end{bmatrix}
   =
   \begin{bmatrix}
   -\mathbb{P}^{T}\left(\mathbb{r} +
   \mathbb{M}^{T}\left(\boldsymbol{\lambda} +
   \mathbb{W}\left(\mathbb{M}\,\mathbb{u} - \mathbb{d}_{M}\right)\right)\right) \\
   \mathbb{S}\left(\mathbb{d}_M - \mathbb{M}\,\mathbb{u}\right)
   \end{bmatrix}

The right-hand side of the multiplier block is the violation
:math:`\mathbb{d}_M - \mathbb{M}\,\mathbb{u}` at the current estimate of
the unknowns, scaled by :math:`\mathbb{S}`. It reduces to the lifted
right-hand side :math:`\mathbb{d}\!\!~` when the particular solution is
passed as current estimate, as in the prediction. In the non linear
solver, the first block right-hand side is the projection of the augmented
residual, as in sequential computations. In the prediction, it is the raw
projected residual :math:`-\mathbb{P}^{T}\,\mathbb{r}`, without the
contribution of the multipliers, see the prediction section below: the
multipliers are then recovered from the solution of the
coupled system as :math:`\mathbb{W}\,\tilde{\mathbb{d}} +
\mathbb{S}\,\Delta\boldsymbol{\lambda}`, which makes the constrained
Newton residual vanish at the predicted unknowns; in the non linear
solver, the multipliers are updated by
:math:`\mathbb{S}\,\Delta\boldsymbol{\lambda}`.

The multiplier rows of a constraint are distributed over the processes:
each process owns the rows associated with the constrained degrees of
freedom it owns, and the columns of a row are numbered in the local true
degrees of freedom of the process owning the row. The rows of the
constraints provided by the library fulfil this requirement by
construction, being built with :cxx:`buildNormalConstraints`; a
custom constraint enforced by Lagrange multipliers in parallel
computations shall follow the same rule, see
:ref:`mfem_mgis_developer_guide_guidelines`.
:cxx:`ConstraintEnforcement::build` checks the requirement and rejects
the enforcement otherwise.

A constraint tying degrees of freedom owned by different processes, such
as the uniform normal displacement, is enforced by tie rows, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__: the enforcement synthesises, on each concerned non-reference
process, one multiplier row per coarse-row constraint, owned by that
process. The local part of the row is the coarse row of the process and
the remote part is the opposite of the coarse row of the reference
process, the first one with constrained degrees of freedom, broadcast
with global true dof numbers as the coarse couplings of the elimination
strategy. The tie rows are equilibrated with the norm of the whole row,
local and remote parts. The coupling rows and the square of the
coupled KKT system are built from the multiplier matrix scaled by the
row scale factors and by the square roots of the characteristic
stiffnesses divided by the row norms, with the global prolongation, the
same operator as the reduced Jacobian, with ``mfem::ParMult``; the
scaled matrices are rebuilt when the characteristic stiffnesses change,
since they do depend on them, see
:cxx:`ConstraintEnforcement::buildWeightedCoupledMatrices`, and the
off-diagonal entries feed the coupled system through the interleaved
column and row numberings.
The right-hand side :math:`\mathbb{d}_M - \mathbb{M}\,\mathbb{u}` of the
tie rows and the augmented residual of the non linear solver are computed
with the parallel multiplier matrix, which holds the remote columns. When
no multiplier row has a remote column — all the constraints of the library
except the uniform normal displacement — the assembly takes the local code path, there being no gather/scatter of
rows, right-hand sides or solution, only because the multiplier rows of a
process couple exclusively to the degrees of freedom of that process.

A custom constraint may go beyond the coarse-row mechanism, which is
restricted to a single scalar quantity tied across the processes, and
supply rows with global columns through
:cxx:`AbstractConstraint::getGlobalRows`, see `issue #572 <https://github.com/thelfer/mfem-mgis/issues/572>`__: a global row is
a constraint row whose columns are numbered in the global true degrees of
freedom, emitted on the process owning it, and whose right-hand side is
provided by :cxx:`AbstractConstraint::getGlobalRowsRHS`. The enforcement
splits each global row into its local part, whose columns belong to the
owning process and are appended to the multiplier matrix, and its remote
part, which feeds the off-diagonal block of the parallel multiplier
matrix, so that a global row may act on degrees of freedom owned by
several processes. The extra rows — the tie rows and the global rows —
are equilibrated with their two parts, their right-hand sides are carried
through the lifted right-hand side, and, in the prediction, through the
increment of the imposed values, and their multipliers are preserved and
warm started, but not exposed by
:cxx:`NonLinearEvolutionProblem::getConstraintMultipliers`, like the
multipliers of the tie rows. In sequential computations a global row has
no remote column: its columns are numbered in the true degrees of
freedom of the unique process. ``GlobalRowsTest`` checks the enforcement
of a global row whose columns span two processes, against the analytical
solution of the associated linear elasticity problem and, in the active
case, directly.

The branches of the solver which depend on the presence of multiplier
rows are decided by a global reduction, since a process may own no
multiplier row while another process does, e.g. when the rows of a
constraint are distributed over the processes and a process owns no
constrained degree of freedom.

The prediction
==============

The prediction of the state at the beginning of the time step solves a
linearized system which takes the constraints into account with their
own strategies: the constraints enforced by elimination are eliminated
in the prediction linear system, the reduced right-hand side being
:math:`-\mathbb{T}^{T}\left(\mathbb{r}_0 + \mathbb{A}\,\mathbb{g}\right)`,
where :math:`\mathbb{r}_0` is the assembled linear form (the residual of
the problem for the unknowns at the beginning of the time step and the
loads at its end), :math:`\mathbb{A}` the tangent stiffness and
:math:`\mathbb{g}` the particular solution associated with the increments
of the imposed values; the constraints enforced by Lagrange multipliers
enter the coupled KKT system of the prediction, whose solution yields
the predicted Lagrange multipliers, which warm start the resolution. In
parallel computations the first block right-hand side of the coupled
system is the raw projected residual and the predicted multipliers are
recovered as :math:`\mathbb{W}\,\tilde{\mathbb{d}} +
\mathbb{S}\,\Delta\boldsymbol{\lambda}`, so that all the processes solve
the same system, see the parallel computations section.
For a linear problem the constrained prediction is the exact solution
of the constrained linear problem, multipliers included: the Newton
iterations then converge at the first iteration, which is checked by
``PredictionWithConstraintsTest`` and by the first load case of
``FractureSurfaceTest``.

The prediction is friction-aware, see
`issue #593 <https://github.com/thelfer/mfem-mgis/issues/593>`__: the
saturated loads of the slipping nodes and the consistent friction tangent
are added to the prediction residual and to the prediction stiffness, by
the shared friction accumulation
(:cxx:`addFrictionContributions`,
:cxx:`backComputeMultipliers` and :cxx:`finalizeFrictionTangent`, in
:cxx:`MFEMMGIS/Constraints/FrictionAccumulation.hxx`) which the
constrained Newton solver and the prediction share. The friction state is
the one carried over from the previous resolution: the prediction does
not initialize it, so the slip is measured from the reference state of
the previous resolution and the stick/slip statuses are the converged
ones, whereas the resolution re-initializes the friction state from the
beginning-of-step state. The normal forces which set the friction bound
are the multipliers of the constraints enforced by Lagrange multipliers,
warm started by the previous resolution, and a back-computed estimate for
the constraints enforced by elimination, recovered from the raw residual
of the prediction. The final resolution is unaffected by the prediction,
which only provides the initial guess and the reference norm of the time
step error estimate: the two runs agree on the unknowns at every time
step, which is checked at each node of each time step of the Coulomb
friction cases by ``RigidBodyCoulombFrictionTest``.

The active set of the unilateral constraints
============================================

Statement
---------

A unilateral constraint reads

.. math::

   \mathbb{C}\,\mathbb{u} \leq \mathbb{d}

Each row prescribes that the corresponding quantity must not exceed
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
2. the active set is updated from the solution estimate:
   :cxx:`AbstractConstraint::releaseTensileRows` releases the active rows
   whose multiplier is a traction larger than the tolerance on the
   residual, and :cxx:`AbstractConstraint::updateActiveSet` activates the
   rows whose gap is violated; both methods return whether the exposed
   constraint data changed, or an empty optional on failure;
3. in parallel computations the stability of the iteration is
   synchronized across the processes, else the nonlinear solves would
   not be synchronized;
4. if the active set changed, the enforcement data are rebuilt
   (:cxx:`ConstraintEnforcement::build`) and the iteration restarts at
   step 1, at most
   ``MaximumActiveSetIterations`` times;
5. otherwise, if a unilateral constraint was active during the resolution,
   the balance of the forces is checked. The reference norm of the residual
   contains the displacement imposed by the active rows, multiplied by a
   stiffness. For a slender structure, this is larger than the forces of the
   solution by orders of magnitude. If the reference norm is more than twice
   the norm of the inner forces, the solution is corrected by Newton
   iterations until its residual is small with respect to these forces, which
   become the reference, and the active sets are checked again. The resolution
   fails if this is not possible. The iteration then stops.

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
pull), is satisfied up to the tolerance on the residual, as the tensile
rows are released. The multipliers of the
active rows are the nodal contact forces divided by the scale factors of
the rows; they are returned by
:cxx:`AbstractNonLinearEvolutionProblem::getConstraintMultipliers` and
checked against the analytical solutions by
``FractureSurfaceTest`` (the multiplier is :math:`p/3` in the interior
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
identifies a row by its constraint and by the degrees of freedom on which
it acts; the multipliers of the new rows are null). The mixed
strategies — some constraints enforced by elimination, some by Lagrange
multipliers, unilateral or not — are checked by
``HybridConstraintStrategyTest`` and by
``FractureSurfaceTest`` with the ``LagrangeMultipliers`` strategy.

Unilateral constraints and the prediction
-----------------------------------------

The prediction uses the active set exposed by the previous resolution:
the predicted state satisfies the active rows as equalities. The active
set changes at the contact transitions, which the prediction cannot
foresee: the time steps in which the active set changes require at least
one Newton iteration, the others converge at the first iteration for a
linear problem, which is checked by the first load case of
``FractureSurfaceTest`` (the constraint is inactive and the active
set is stable). The friction state is carried over in the same way: the
slip is measured from the reference state of the previous resolution and
the stick/slip statuses are the converged ones, whereas the resolution
re-initializes the friction state from the beginning-of-step state; the
saturated loads of the slipping nodes and the consistent friction tangent
enter the prediction system, see the friction paragraph of the prediction
section above.

Guards and limitations
======================

- a degree of freedom must be handled by at most one multi-point
  constraint; the check, done when a constraint is added to the problem,
  uses the candidate rows of the unilateral constraints;
- the constrained degrees of freedom must not be handled by Dirichlet
  boundary conditions, as checked by the guards of
  :cxx:`AbstractNonLinearEvolutionProblem::addBoundaryCondition` and by
  :cxx:`ConstraintEnforcement::build`. A candidate row of a unilateral
  constraint may act on such a degree of freedom: an error is only
  reported if this row becomes active;
- the rows of the constraints enforced by Lagrange multipliers must be
  processor-local in parallel computations: a constraint tying degrees of
  freedom of several processes is enforced by tie rows with global
  columns, assembled as the off-diagonal entries of the coupled system,
  and a custom constraint may supply rows with global columns through
  :cxx:`AbstractConstraint::getGlobalRows`, see the parallel computations
  subsection of the section devoted to these constraints;
- the coarse couplings of the elimination strategy are part of the
  elimination operator built by
  :cxx:`ConstraintEnforcement::buildProlongation`, which is used by the
  solver and by the prediction.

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
