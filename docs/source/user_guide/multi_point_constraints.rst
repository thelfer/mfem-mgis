.. _mfem_mgis_multi_point_constraints:

=======================
Multi-point constraints
=======================

.. contents::
    :depth: 3
    :local:
    :backlinks: none

General purpose
===============

A multi-point constraint reads

.. math::

   \mathbb{C}\,\mathbb{u} = \mathbb{d}

where :math:`\mathbb{C}` is a sparse matrix whose columns are numbered in
the true degrees of freedom of the finite element space of the problem
and :math:`\mathbb{d}` is a known right-hand side. Each row of
:math:`\mathbb{C}` may involve several degrees of freedom, which is why
such constraints are called *multi-point* constraints. The rows of
:math:`\mathbb{C}` can be grouped into independent blocks through row
starts, a block structure which is required by the elimination strategy
used to enforce the constraints, see
:ref:`mfem_mgis_nonlinear_algorithms`.

Some multi-point constraints are unilateral, i.e. they read
:math:`\mathbb{C}\,\mathbb{u} \leq \mathbb{d}`. They are handled by an
active-set method implemented in the constrained Newton solvers of the
library, see `Fracture surface` and
`Rigid body unilateral contact`.

From the user point of view, multi-point constraints are boundary
conditions, although their internal treatment is totally different: they
are added to a nonlinear evolution problem with the
:cxx:`addBoundaryCondition` method, like the boundary conditions:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, std::make_unique<mfem_mgis::ImposedNormalDisplacementConstraint>(
                ctx, problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{1, 4})) |
       or_die;

Each constraint accepts a ``Strategy`` parameter, whose value is
``Elimination`` (the default) or ``LagrangeMultipliers``, which
determines how the constraint is enforced by the
:cxx:`ConstrainedNewtonSolver` nonlinear solver, see
:ref:`mfem_mgis_nonlinear_algorithms`. It is accepted by the parameters
constructor of every constraint, hence by the
:cxx:`ConstraintFactory` and by the :cxx:`addBoundaryCondition` overload
taking the name of the constraint and its parameters:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, "ImposedNormalDisplacement",
       mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}},
                             {"Strategy", "LagrangeMultipliers"}}) |
       or_die;

The ``Strategy`` parameter also accepts a dictionary whose single key is
the name of the strategy and whose value is a dictionary of the method
parameters of the strategy, for instance to select the Schur complement
method of the elimination strategy:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, "ImposedNormalDisplacement",
       mfem_mgis::Parameters{
           {"Boundaries", mfem_mgis::list{1, 4}},
           {"Strategy", mfem_mgis::Parameters{
                            {"Elimination",
                             mfem_mgis::Parameters{
                                 {"Method", "SchurComplement"}}}}}) |
       or_die;

The method of the elimination strategy is selected by the ``Method``
parameter of the method dictionary; it defaults to ``LiftingMap`` when
the ``Strategy`` parameter is a plain string or when the method
dictionary does not contain ``Method``. The ``SchurComplement`` method
of the ``Elimination`` strategy is accepted by the parameter parsing but
is not implemented yet: the enforcement machinery rejects it with a
meaningful error message, see issue #543.

Each method exposes the parameters which parametrize its resolution:

- ``Elimination`` with ``LiftingMap`` or ``SchurComplement``: ``Method``,
  ``Tolerance`` (real greater than zero, 1e-12 by default, the threshold
  below which a component of the constraint matrix is considered to be
  zero when the slaved degrees of freedom are selected), ``CoarseCoupling``
  (boolean, true by default, enforcement of the coarse couplings in
  parallel computations), ``MultiplierEstimate`` (``Lagged`` by default,
  or ``NewtonStep``; estimate of the normal contact multipliers which set
  the Coulomb bound of the friction law of the contact constraints
  enforced by elimination: with ``Lagged`` the multipliers recovered from
  the previous resolution are used, with ``NewtonStep`` the multipliers
  are recovered from the residual at each Newton step) and the common
  parameters;
- ``LagrangeMultipliers`` with ``KarushKuhnTucker`` (the single method of
  this strategy, which has no ``Method`` parameter):
  ``MultiplierResidualTolerance`` (real greater than or equal to zero,
  the tolerances of the non linear solver by default, absolute tolerance
  of the convergence check of the constraints enforced by Lagrange
  multipliers) and the common parameters;
- common parameters: ``MaximumActiveSetIterations`` (integer greater than or
  equal to one, 100 by default, maximum number of active-set iterations
  of the unilateral constraints) and ``LinearSolver`` (non-empty string,
  the linear solver of the problem by default, name of the linear solver
  registered in the :cxx:`LinearSolverFactory` factory, which overrides
  the linear solver of the problem for the constrained resolution).

The common parameters are read from the first constraint of the problem.
Unknown strategy names, unknown methods and unknown method parameters are
rejected. The strategies and the methods are described in the theory
manual, see :ref:`mfem_mgis_theory_constraint_enforcement`.

Unlike Dirichlet boundary conditions, which prescribe the value of some
degrees of freedom, multi-point constraints relate several degrees of
freedom to each other. They are enforced by the
:cxx:`ConstrainedNewtonSolver` nonlinear solver, the unique constrained
solver of the library, see :ref:`mfem_mgis_nonlinear_algorithms`, and
are not supported by the other nonlinear solvers: the constraints whose
strategy is ``Elimination`` are enforced by elimination and the
constraints whose strategy is ``LagrangeMultipliers`` are enforced by
Lagrange multipliers, in a single Newton solve. The enforcement
machinery — elimination, Lagrange multipliers and the active-set method
which handles the unilateral constraints — is described in depth in the
theory manual, see :ref:`mfem_mgis_theory_constraint_enforcement`.

.. warning::

   The value of a constraint may depend on the time, but not on
   the solution. A degree of freedom must be handled by at most one
   essential boundary condition or by one multi-point constraint: the
   degrees of freedom involved in a constraint must not be handled by
   Dirichlet boundary conditions, two multi-point constraints must not share
   degrees of freedom and two essential boundary conditions must not share
   degrees of freedom. An error is reported when this is not the case.

The :cxx:`ImposedNormalDisplacementConstraint` class
----------------------------------------------------

The :cxx:`ImposedNormalDisplacementConstraint` class constrains the normal component
of the displacement on a set of boundaries, while leaving the tangential
component free. It is the multi-point counterpart of the sliding boundary
conditions demonstrated by MFEM Example 28: for each boundary node of the
selected boundary attributes, one row of the constraint matrix is added
for each selected attribute. The entries of the row are the components of
the normal to the boundary element associated with the node, scaled by a
local factor, so that the constrained quantity reads

.. math::

   h\,\vec{n}\,\cdot\,\mathbb{u} = 0

where :math:`\vec{n}` is the unit normal and :math:`h` a local scale
factor. The constraint matrices are built with |MFEM|'s
:cxx:`BuildNormalConstraints` function, which computes the normal from
the Jacobian of the boundary element with the :cxx:`CalcOrtho` function:

- in 2D, for a segment element whose vertices are :math:`v_0` and
  :math:`v_1`, the tangent is :math:`\vec{t} = d\vec{x}/d\xi` and the
  normal is :math:`(t_y, -t_x)`, i.e. the tangent rotated clockwise by
  90 degrees, scaled by the magnitude of the Jacobian;
- in 3D, for a surface element, the normal is the cross product of the
  two parametric tangent vectors, scaled by the parametric area.

.. warning::

   The direction of the normal depends on the ordering of the nodes of
   the boundary elements, i.e. on their orientation, and is not necessarily
   outward. It is computed in the reference configuration and is hence
   independent of the current estimate of the solution. When a node is
   shared by several boundary elements of the same attribute, the normals
   are averaged.

In parallel computations, the mesh is partitioned and a given process may
own no boundary element associated with a given attribute, or no
constrained degree of freedom at all. The check of the boundary attributes
is therefore performed globally and empty constraint matrices are allowed.
Each block of constraints is processor-local, since blocks are grouped per
boundary node, as required by the elimination strategy.

The following snippet constrains the normal displacement on the boundaries
whose attributes are ``1`` and ``4``:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, std::make_unique<mfem_mgis::ImposedNormalDisplacementConstraint>(
                ctx, problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{1, 4})) |
       or_die;

An evolving constraint value
----------------------------

The value of a multi-point constraint may depend on the time.
The :cxx:`updateConstraintValue` method of :cxx:`AbstractConstraint` is
called at the beginning of each time step, with the time at the end of the
time step, and shall update the constraint value accordingly.

The :cxx:`ImposedNormalDisplacementConstraint` class provides a constructor taking the
imposed normal displacement as a function of the time at the end of the
time step. The constrained quantity reads

.. math::

   h\,\vec{n}\,\cdot\,\mathbb{u} = h\,g(t)

so that the imposed normal displacement is :math:`g(t)`. The following
snippet imposes an evolving normal displacement on the boundary whose
attribute is ``3``:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, std::make_unique<mfem_mgis::ImposedNormalDisplacementConstraint>(
                ctx, problem.getFiniteElementDiscretization(),
                std::vector<mfem_mgis::size_type>{3},
                [](const mfem_mgis::real t) noexcept { return 1e-2 * t; })) |
       or_die;

.. warning::

   The sign of the imposed normal displacement depends on the orientation
   of the boundary elements, see the warning above. A non-zero imposed
   normal displacement requires the normal to be oriented outward, which
   presupposes that the constrained boundary is a true boundary, i.e. that
   each constrained boundary element belongs to a unique volume element.
   Both requirements are checked when the constraint is created and an
   error is reported if this is not the case.

Creation from parameters
------------------------

Multi-point constraints can also be created from a dictionary of parameters
with the :cxx:`addBoundaryCondition` overload taking the name of the
constraint and its parameters, the method checking whether the name refers
to a multi-point constraint or to a boundary condition. The following
snippet is equivalent to the snippet above:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, "ImposedNormalDisplacement",
       mfem_mgis::Parameters{
           {"Boundaries", mfem_mgis::list{1, 4}}}) |
       or_die;

The parameters accepted by the ``ImposedNormalDisplacement`` constraint are
the following:

- ``Boundary`` or ``Boundaries``: identifiers or names of the boundaries on
  which the normal displacement is constrained. Integers are interpreted as
  boundary identifiers and strings as regular expressions selecting
  boundaries by names, as for the other objects built from parameters; both
  parameters are mutually exclusive;
- ``NormalDisplacement``: function returning the imposed normal displacement
  at the end of the time step, see `An evolving constraint value`. The normal
  displacement is zero if this parameter is absent.

This overload builds the constraint with the :cxx:`ConstraintFactory` class,
which mirrors :cxx:`NonLinearSolverFactory` and can be used directly, e.g.
to build a constraint that is not attached to a problem. New constraints can
be registered in the factory with its ``add`` method, which takes the name
of the constraint and a generator.

Uniform normal displacement
---------------------------

The :cxx:`UniformNormalDisplacementConstraint` class states that all the
normal displacements on the constrained boundaries are equal, the common
value being unknown and resulting from the solution of the problem:

.. math::

   \vec{n}_i\,\cdot\,\mathbb{u}_i = c \quad \forall i \in \Gamma,

where :math:`\Gamma` is the set of the constrained nodes and :math:`c` an
unknown scalar. This constraint is the counterpart of
:cxx:`ImposedNormalDisplacementConstraint`, where the normal displacement
is imposed through a known right-hand side.

It is represented by the differences with respect to a reference node:

.. math::

   \vec{n}_i\,\cdot\,\mathbb{u}_i -
   \vec{n}_{\mathrm{ref}}\,\cdot\,\mathbb{u}_{\mathrm{ref}} = 0
   \quad \forall i \neq \mathrm{ref},

which fits the constraint representation :math:`\mathbb{C}\,\mathbb{u} =
\mathbb{d}` with :math:`\mathbb{d} = 0`. The common value is recovered a
posteriori as :math:`c = \vec{n}_{\mathrm{ref}}\,\cdot\,\mathbb{u}_{\mathrm{ref}}`,
with the :cxx:`getUniformNormalDisplacement` method of the constraint.
All the rows of the constraint matrix being tied to the same reference
node, they form a single block of constraints. Note that the common mode
remains in the trial space: the constraint removes the differences between
the normal displacements, but not their common value, which is determined
by the loads and by the remaining boundary conditions. If nothing determines
the common value, the reduced system is singular, like a Neumann problem
with a non-balanced load.

.. note::

   In parallel computations, the block of constraints is not processor-local,
   since it spans all the constrained nodes of the boundaries. The constraint
   therefore provides a coarse row through which the
   :cxx:`ConstrainedNewtonSolver` nonlinear solver ties together, with a
   coarse stage, the values taken by the normal displacement at the reference
   nodes of the different processes.

The following snippet imposes a uniform normal displacement on the boundary
whose attribute is ``4``:

.. code-block:: c++

   problem.addBoundaryCondition(ctx, "UniformNormalDisplacement",
                         mfem_mgis::Parameters{
                             {"Boundaries", mfem_mgis::list{4}}}) |
       or_die;

Fracture surface
----------------

The :cxx:`FractureSurfaceConstraint` class is the unilateral counterpart
of :cxx:`ImposedNormalDisplacementConstraint`: instead of prescribing the
normal displacement on the selected boundaries, it states that the normal
displacement must not exceed an admissible maximal normal displacement:

.. math::

   h_i\,\vec{n}_i\,\cdot\,\mathbb{u}_i \leq h_i\,g_i(\vec{x}_i, t)

where :math:`\vec{n}_i` is the outward unit normal at the boundary node
:math:`i`, :math:`h_i` a local scale factor,
:math:`\vec{x}_i` the reference position of the node and
:math:`g_i` the admissible maximal normal displacement, a function of the
coordinates of the boundary node and of the time whose default value is
zero. Physically, this constraint models a fracture surface that cannot
interpenetrate: with the normals oriented into the crack, a face moving
along its normal would interpenetrate the opposite face and is forbidden,
while motion against the normal opens the crack and is free.

The constraint is handled by an active-set method implemented in the
constrained Newton solvers of the library: the candidate rows (one
row per constrained node, built as in
:cxx:`ImposedNormalDisplacementConstraint`) are stored internally, and
the rows of the active set

.. math::

   A = \left\{i : \vec{n}_i\,\cdot\,\mathbb{u}_i - g_i \geq -\epsilon\right\}

are exposed to the solver as equalities, the active set being updated
from the current solution estimate after each non linear solve, until it
stabilises. Nodes already belonging to the active set are kept, so that
the active set grows monotonically, which prevents chattering. The
Lagrange multipliers associated with the active rows, recovered with the
:cxx:`getConstraintMultipliers` method, are the contact pressures.

.. warning::

   The direction of the inequality presumes that the normals are oriented
   outward, which presupposes that the contacted boundary is a true
   boundary, i.e. that each constrained boundary element belongs to a
   unique volume element. Both requirements are checked when the
   constraint is created and an error is reported if this is not the
   case.

In parallel computations, the candidate rows are node-local, hence no
coarse stage is required and the stability of the active-set iteration
is synchronized across the processes of the communicator.

The constraint can be created from parameters, like the other normal
displacement constraints, in which case the admissible maximal normal
displacement is zero:

.. code-block:: c++

   problem.addBoundaryCondition(ctx, "FractureSurface",
                         mfem_mgis::Parameters{
                             {"Boundaries", mfem_mgis::list{4}}}) |
       or_die;

A non zero admissible maximal normal displacement is set with the
:cxx:`addGap` method, which accepts the gap function
:math:`g(x, y, t)` in 2D and :math:`g(x, y, z, t)` in 3D; a gap which
does not depend on the time is obtained by ignoring the time argument.
The constraint must then be instantiated by hand, as shown in the
following snippet:

.. code-block:: c++

   auto fracture_surface =
       mfem_mgis::make_unique<mfem_mgis::FractureSurfaceConstraint>(
           ctx, problem.getFiniteElementDiscretization(),
           std::vector<mfem_mgis::size_type>{4}) |
       or_die;
   fracture_surface->addGap(
       [](const mfem_mgis::real x, const mfem_mgis::real y,
          const mfem_mgis::real t) noexcept {
         return 1e-2 - 1e-3 * t;
       });
   problem.addBoundaryCondition(ctx, std::move(fracture_surface)) | or_die;

The right-hand side of the active rows is refreshed at the beginning of
each time step with the time at the end of the time step, so that the gap
may depend on the time.

Rigid body unilateral contact
-----------------------------

The :cxx:`RigidBodyUnilateralContact` class describes the unilateral
contact of a boundary on a rigid body whose outer surface is defined by
the implicit surface

.. math::

   f(\vec{x}, t) = 0

The constraint is instantiated by hand and the rigid body outer surface
is defined with the :cxx:`defineRigidBodyOuterSurface` method, which
accepts the surface function together with the derivatives of this
function with respect to the spatial coordinates, used to define the
normal of the rigid body outer surface:
:cxx:`defineRigidBodyOuterSurface(f, df_dx, df_dy)` in 2D and
:cxx:`defineRigidBodyOuterSurface(f, df_dx, df_dy, df_dz)` in 3D. A
dimension mismatch, a vanishing gradient or a gradient orthogonal to the
boundary normal at one of the contacted nodes yields an error.

The contact is frictionless by default. Coulomb friction is selected by
the ``FrictionModel`` parameter, whose value is a dictionary with a
single key, the name of the friction model, associated with a dictionary
of the parameters of the model, as extracted by
:cxx:`extractFactoryArgument`, for instance

.. code-block:: c++

   {"FrictionModel", mfem_mgis::dict{
                        {"Coulomb",
                         mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}

The only valid key is currently ``Coulomb`` and its dictionary accepts
the keys below. ``FrictionCoefficient``, associated with a strictly
positive value, is required. The optional ``Method`` key selects the
friction resolution method among ``FrictionForce`` (the default),
``FixedMultiplier``, ``Regularized``, ``SemiSmoothNewton`` and
``PrimalDualActiveSet``. The optional ``TangentialMultiplier`` key
selects the treatment of the tangential multipliers of the slipping nodes
in the ``SemiSmoothNewton`` method, among ``Eliminated`` (the default)
and ``Prescribed``, see below. The ``Regularization`` key, associated
with a strictly positive value, is the regularization parameter of the
``Regularized`` method and of the ``PrimalDualActiveSet`` method, for
which it is required. The ``TangentialStiffness`` key, associated with a
strictly positive value, is the tangential contact stiffness of the
elastic-plastic predictor of the ``PrimalDualActiveSet`` method, for
which it is required. Any other form is rejected when the constraint is
created.

The ``Regularized`` method is implemented for the contact constraints
enforced by the ``LagrangeMultipliers`` strategy and by the
``Elimination`` strategy: the friction force opposes the slip of the
contacted nodes with respect to the contact normal and saturates at the
Coulomb bound given by the friction coefficient times the normal force
supported by the node, the smoothness of the regularized law allowing the
Newton iteration to differentiate the friction law directly. The contact
constraints enforced by the ``LagrangeMultipliers`` strategy being
sequential-only, their friction is sequential-only as well; the friction
of the contact constraints enforced by the ``Elimination`` strategy is
supported in sequential and in parallel computations. For the contact
constraints enforced by the ``Elimination`` strategy, the normal force is
estimated from the multipliers recovered from the residual, see the
``MultiplierEstimate`` method parameter of the ``Elimination`` strategy
and the theory manual.
The ``FrictionForce`` method is implemented as well: the stick is
enforced by tangential rows locking the tangential displacement of the
contacted nodes and the slip is released with the saturated friction
force applied as a lagged nodal force, see the theory manual. The
``FixedMultiplier`` method is implemented for the contact constraints
enforced by the ``LagrangeMultipliers`` strategy: in the slip regime the
saturated friction traction is prescribed through the multiplier of the
tangential rows, which enters the equilibrium through the term
:math:`M^T \lambda` of the coupled system, see the theory manual. A
contact involving this method and enforced by the ``Elimination``
strategy is rejected by the enforcement machinery with a meaningful
error message, so that it cannot be solved silently as a frictionless
one, see issue #547.
The ``SemiSmoothNewton`` method is implemented on two dimensional
meshes. The treatment of the tangential multipliers of the slipping
nodes is selected by the ``TangentialMultiplier`` key: with
``Eliminated``, the default, the tangential multipliers are eliminated
from the equilibrium and the saturated friction load, the friction bound
times the slip direction, is applied as an external load coupled with
the normal multiplier in the coupled system; with ``Prescribed``, the
slipping nodes keep their tangential rows, whose multipliers are
prescribed through Dirichlet rows on the multiplier increments, and the
prescribed values are refreshed from the normal multipliers at each
Newton iteration, so that the lag on the friction bound vanishes at
convergence. In both cases the sticking nodes keep their tangential rows
locking their tangential displacement and the stick/slip state is
resolved by the active-set loop, so that the Coulomb bound is satisfied
exactly at the solution, see the theory manual and issue #549. The
``Eliminated`` treatment is supported by the ``LagrangeMultipliers`` and
by the ``Elimination`` strategy: for the ``Elimination`` strategy the
normal force supporting the friction bound is recovered from the
multiplier estimate, as for all the friction resolution methods enforced
by elimination. The ``Prescribed`` treatment prescribes the multipliers
of the coupled system and is therefore supported by the
``LagrangeMultipliers`` strategy only: a contact involving it and
enforced by the ``Elimination`` strategy is rejected by the enforcement
machinery with a meaningful error message.
The ``PrimalDualActiveSet`` method is implemented on two dimensional
meshes for the contact constraints enforced by the
``LagrangeMultipliers`` strategy. It resolves the friction state in two
phases: an elastic-plastic predictor, the tangential interface being an
elastic spring of the ``TangentialStiffness`` stiffness yielding at the
Coulomb bound, runs first as an initializer of the friction state, then a
primal-dual active-set refinement takes over and resolves the friction
active set with the eliminated tangential rows of the sticking nodes and
the saturated friction load of the slipping nodes, as in the
``Eliminated`` treatment of the ``SemiSmoothNewton`` method. The re-stick
of the slipping nodes which have come to rest is resolved by an elastic
predictor trial run within the active-set loop, each node being probed at
most once per time step. The staged hold answer converges to the
rate-independent static limit, see the theory manual and issue #551.

For each node :math:`i` of the contacted boundary, with
:math:`\vec{n}_i` the outward unit normal of the elastic boundary and
:math:`\vec{x}_i` the reference position of the node, the normal of the
rigid body outer surface is oriented as

.. math::

   \sigma_i = \mathrm{sign}\left(\nabla f(\vec{x}_i, 0)
   \cdot \vec{n}_i\right), \quad
   \vec{n}_{r,i} = \sigma_i
   \frac{\nabla f(\vec{x}_i, 0)}{|\nabla f(\vec{x}_i, 0)|}

so that it is aligned with the boundary normal and the initial gap

.. math::

   g_i(t) = -\sigma_i
   \frac{f(\vec{x}_i, t)}{|\nabla f(\vec{x}_i, t)|}

is positive. The contact condition reads

.. math::

   \vec{n}_{r,i}\,\cdot\,\mathbb{u}_i \leq g_i(t)

: the node may move away from the rigid body freely, but it cannot
penetrate it. The constraint is handled by the same active-set method as
the :cxx:`FractureSurfaceConstraint`: the rows of the active set are
exposed to the solver as equalities
:math:`h_i\,\vec{n}_{r,i}\,\cdot\,\mathbb{u}_i = h_i\,g_i(t)`, where
:math:`h_i` is the boundary element scale of the node, and the Lagrange
multipliers associated with the active rows are the contact pressures.

.. warning::

   The contact normal is frozen at its initial evaluation, which
   corresponds to a small sliding linearization: the motion of the rigid
   body enters through the time dependent gap, which is refreshed at the
   beginning of each time step with the time at the end of the time
   step. For a rigid body translating without rotating, e.g. a flat
   punch, the frozen normal is exact.

The contacted boundary shall be a true boundary whose normals point
outward, as for the :cxx:`FractureSurfaceConstraint`.

The following snippet prescribes the contact of the boundary whose
attribute is ``4`` on a flat rigid punch located at
:math:`y = 1 + g_0 - v\, t`, descending with the speed ``v``:

.. code-block:: c++

   constexpr const auto g0 = 1e-2;  // initial gap
   constexpr const auto v = 3e-2;   // downward speed of the punch
   auto contact =
       mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
           ctx, problem.getFiniteElementDiscretization(),
           std::vector<mfem_mgis::size_type>{4}) |
       or_die;
   contact->defineRigidBodyOuterSurface(
       [g0, v](const mfem_mgis::real, const mfem_mgis::real y,
               const mfem_mgis::real t) noexcept {
         return 1.0 + g0 - v * t - y;
       },
       [](const mfem_mgis::real, const mfem_mgis::real,
          const mfem_mgis::real) noexcept {
         return 0.0;
       },
       [](const mfem_mgis::real, const mfem_mgis::real,
          const mfem_mgis::real) noexcept {
         return -1.0;
       });
   problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;

In parallel computations, the candidate rows are node-local, hence no
coarse stage is required and the stability of the active-set iteration
is synchronized across the processes of the communicator.

Comparison of the friction resolution methods
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ``Method`` key of the ``Coulomb`` friction model selects among five
resolution methods, the ``SemiSmoothNewton`` method having two treatments
selected by the ``TangentialMultiplier`` key. They differ by the way the
Coulomb law is resolved, by the re-stick mechanism of the slipping nodes,
by the supported enforcement strategies and by the cost of the resolution.
The table compares them at a glance and the notes below detail the
advantages and the drawbacks; the theory manual describes the resolution
of each method and the friction complementarity problem. In all the
methods the stick to slip transition is decided by the Coulomb bound
:math:`\mu \lambda_N`, the friction coefficient times the normal contact
force, and the contacted nodes shared with a boundary element carrying
another attribute slip, their tangential degree of freedom being
prescribed by another constraint.

.. list-table::
   :header-rows: 1
   :widths: 21 30 27 22

   * - Method
     - Friction law
     - Re-stick of the slipping nodes
     - Relative cost
   * - ``FrictionForce`` (default)
     - approximate: lagged saturated traction
     - none, ratcheting
     - moderate, active-set iterations without extra solve
   * - ``FixedMultiplier``
     - approximate: prescribed saturated traction
     - none, ratcheting
     - moderate, as ``FrictionForce``
   * - ``Regularized``
     - approximate: smooth cone differentiated by Newton
     - not applicable, no stick/slip state
     - high, but stiff for a small regularization
   * - ``SemiSmoothNewton`` ``Eliminated``
     - exact: eliminated tangential multipliers, coupled load
     - per-step trial, rest-gated
     - moderate, one trial solve per step
   * - ``SemiSmoothNewton`` ``Prescribed``
     - exact at each internal solve: refreshed prescribed multipliers
     - none, ratcheting
     - moderate, per-Newton-step refresh without trial
   * - ``PrimalDualActiveSet``
     - exact: elastic-plastic predictor, then active-set refinement
     - within the active-set loop, rest-gated, ratcheted per step
     - lowest, predictor plus within-step probes

- ``FrictionForce``, the default, enforces the stick by the tangential
  rows locking the tangential displacement and releases the slip with the
  saturated friction force applied as a lagged nodal force, the active-set
  loop iterating until the friction state stabilizes. Advantages: it is
  supported by the Lagrange multipliers and by the elimination strategies,
  in sequential and, for the elimination, in parallel computations; it is
  numerically stable, the lagged force and the under-relaxed slip direction
  preventing the chatter of the active-set iteration; it is robust, being
  the default. Drawbacks: the friction law is approximate, the saturated
  force being lagged across the internal solves; there is no re-stick, the
  stick to slip transition being irreversible within a time step, so a node
  which slipped during a transient keeps the kinetic state. The slip regime
  matches the exact saturated-Coulomb value.

- ``FixedMultiplier`` enforces the stick as for ``FrictionForce`` and, in
  the slip regime, replaces the tangential rows by Dirichlet conditions on
  their multipliers, fixed to the saturated traction and entered in the
  equilibrium through the term :math:`M^T \lambda`. Advantages: stable and
  exact at the bound, like ``FrictionForce``. Drawbacks: the Lagrange
  multipliers strategy only, hence sequential computations; no re-stick;
  the prescribed-multiplier row structure gives slip regime values about
  eight percent above the ``FrictionForce`` and ``Eliminated`` ones, a
  structural difference which is still under investigation.

- ``Regularized`` resolves the friction law directly: the smooth cone of
  the slip, regularized by the ``Regularization`` parameter, is
  differentiated by the Newton iteration, the friction force and its
  consistent tangent entering the residual and the jacobian. Advantages:
  it is the most stable method, the law being smooth everywhere, including
  at vanishing slip, so that there is no stick/slip toggle and no chatter;
  it is efficient, there is no friction active-set loop; it is supported by
  the Lagrange multipliers and by the elimination strategies, in sequential
  and parallel computations. Drawbacks: it only approximates the Coulomb
  law, the exact friction cone being recovered in the limit of a vanishing
  regularization parameter; a small parameter makes the stick behave as a
  stiff tangential spring, which harms the conditioning; there is no re-stick
  in the discrete sense, the regularized spring relaxing at vanishing drive
  instead of locking a permanent slip.

- ``SemiSmoothNewton`` with the ``Eliminated`` treatment resolves the
  friction complementarity problem: the tangential multipliers of the
  slipping nodes are eliminated from the equilibrium and the saturated
  friction load is applied as an external load coupled with the normal
  multiplier, the outer active-set loop resolving the stick/slip state.
  Advantages: the Coulomb law is resolved exactly, the bound being
  satisfied at the solution; the eliminated row structure avoids the
  near-singular tangential mode of the replaced rows; the re-stick is
  resolved by a per-step elastic predictor trial, rest-gated, which makes
  the unloading scenario rate-independent. Drawbacks: the trial is an extra
  solve per time step; the staged hold remains about one and a half percent
  step-dependent, the marginal re-stick decisions not being resolved
  consistently; two dimensional meshes, Lagrange multipliers and
  elimination.

- ``SemiSmoothNewton`` with the ``Prescribed`` treatment keeps the
  tangential rows of the slipping nodes and prescribes their multipliers
  through Dirichlet rows on the multiplier increments, the prescribed
  values being refreshed from the normal multipliers at each Newton
  iteration, so that the lag on the friction bound vanishes at convergence
  and the Coulomb law is satisfied exactly at the solution of each internal
  solve. Advantages: exact at each internal solve, no lagged bound.
  Drawbacks: the Lagrange multipliers strategy only, hence sequential
  computations; no re-stick, the trial being resolved for the ``Eliminated``
  treatment only; the slip regime values are those of the prescribed-
  multiplier row structure, about eight percent above the eliminated ones.

- ``PrimalDualActiveSet`` resolves the friction state in two phases: the
  elastic-plastic predictor, an elastic spring yielding at the Coulomb
  bound, runs first as an initializer, then the primal-dual active-set
  refinement takes over with the eliminated rows of the sticking nodes and
  the saturated load of the slipping nodes. Advantages: the re-stick is
  resolved within the active-set loop by an elastic predictor trial,
  rest-gated by the stability of the displacement and ratcheted once per
  time step, which makes the staged hold answer converge to the
  rate-independent static limit, the most rate-consistent re-stick of the
  methods; the slip regime is exact; the predictor globalizes the first
  time step and the ratchet prevents the oscillation of the marginal nodes.
  Drawbacks: the highest cost, the predictor and the within-step probes
  adding solves; the Lagrange multipliers strategy only, hence sequential
  computations; two dimensional meshes; the residual coarse-step error of
  the staged hold requires a full complementarity solver to be removed.

As a guideline: for friction enforced by elimination, or in parallel
computations, ``FrictionForce`` or ``Regularized``; for an exact
complementarity resolution with a rate-consistent re-stick,
``PrimalDualActiveSet``, at the price of the sequential Lagrange
multipliers strategy and of the highest cost.

Lagrange multipliers
--------------------

When the constraints are enforced by the constrained Newton solvers of
the library, the Lagrange multipliers associated with the
constraints can be recovered after a resolution with the
:cxx:`getConstraintMultipliers` method. They represent the forces required
to enforce the constraints, in the convention

.. math::

   \mathbb{A}\,\mathbb{u}+\mathbb{C}^{T}\,\boldsymbol{\lambda}=\mathbb{f}

where :math:`\mathbb{A}` and :math:`\mathbb{f}` are the stiffness matrix
and the right-hand side of the problem. The multipliers of the
constraints enforced by Lagrange multipliers are the unknowns of the
coupled system, they are returned as stored in the solver; the
multipliers of the constraints enforced by elimination are recovered
from the residual. In parallel computations, only the elimination
strategy is supported and the multipliers are stored on the processes
owning the associated constraint rows.

.. code-block:: c++

   mfem::Vector lambda;
   problem.getConstraintMultipliers(ctx, lambda) | or_die;

Writing a custom constraint
---------------------------

Custom multi-point constraints can be written by deriving from the
:cxx:`ConstraintBase` class, which implements the optional features of
the :cxx:`AbstractConstraint` interface: the constraint matrix
:math:`\mathbb{C}`, its row starts and its right-hand side
:math:`\mathbb{d}` remain to be provided. The columns of the constraint
matrix must be numbered in the true degrees of freedom of the finite
element space, as done by :cxx:`DirichletBoundaryConditionBase` for
Dirichlet boundary conditions. Unilateral constraints derive from the
same class and implement the :cxx:`isUnilateral`, :cxx:`updateActiveSet`
and :cxx:`getCandidateConstraintMatrix` methods, see `Fracture surface`.
Contact constraints involving friction derive from
:cxx:`ContactConstraintBase`, see `Rigid body unilateral contact`.

Limitations
===========

- Distinct constraints must not share degrees of freedom. This is checked
  when a constraint is added to a problem, and by the
  :cxx:`ConstrainedNewtonSolver` nonlinear solver, which also requires that
  the blocks of constraints do not share degrees of freedom.
- The constrained degrees of freedom must not be handled by Dirichlet
  boundary conditions.
- Multi-point constraints are enforced only by the
  :cxx:`ConstrainedNewtonSolver` nonlinear solver, which is selected through
  the ``NonLinearSolver`` parameter of the problem. An error is reported
  when constraints are registered while another nonlinear solver is used.
- Multi-point constraints are not supported when |MFEM|'s PETSc interface
  is used, since :cxx:`mfem::PetscNonlinearSolver` bypasses the nonlinear
  solvers of the library.
