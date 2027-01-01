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
                problem.getFiniteElementDiscretization(),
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

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}},
                                {"Strategy", "LagrangeMultipliers"}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition(
          "ImposedNormalDisplacement",
          Boundaries=[1, 4], Strategy="LagrangeMultipliers")

The ``Strategy`` parameter also accepts a dictionary whose single key is
the name of the strategy and whose value is a dictionary of the method
parameters of the strategy, for instance to select the linear solver used
for the constrained resolution:

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{
              {"Boundaries", mfem_mgis::list{1, 4}},
              {"Strategy", mfem_mgis::Parameters{
                               {"Elimination",
                                mfem_mgis::Parameters{
                                    {"LinearSolver", "UMFPackSolver"}}}}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition(
          "ImposedNormalDisplacement",
          Boundaries=[1, 4],
          Strategy={"Elimination": {"LinearSolver": "UMFPackSolver"}})

``UMFPackSolver`` is only available in sequential computations:
``MUMPSSolver`` can be used in parallel ones.

The method of the elimination strategy is selected by the ``Method``
parameter of the method dictionary; it defaults to ``LiftingMap`` when
the ``Strategy`` parameter is a plain string or when the method
dictionary does not contain ``Method``. The ``SchurComplement`` method
of the ``Elimination`` strategy is accepted by the parameter parsing but
is not implemented yet: the enforcement machinery rejects it with a
meaningful error message, see `issue #543 <https://github.com/thelfer/mfem-mgis/issues/543>`__.

Each method exposes the parameters which parametrize its resolution:

- ``Elimination`` with ``LiftingMap`` or ``SchurComplement``: ``Method``,
  ``Tolerance`` (real greater than zero, 1e-10 by default, the relative
  threshold below which a pivot is considered to vanish when the slaved
  degrees of freedom are selected, the rows of a block being then
  dependent) and the common parameters;
- ``LagrangeMultipliers`` with ``KarushKuhnTucker`` (the single method of
  this strategy, which has no ``Method`` parameter):
  ``MultiplierResidualTolerance`` (real greater than or equal to zero,
  the tolerances of the non linear solver by default, absolute tolerance
  of the convergence check of the constraints enforced by Lagrange
  multipliers) and the common parameters;
- common parameters: ``MaximumActiveSetIterations`` (integer greater than or
  equal to one, 100 by default, maximum number of active-set iterations
  of the unilateral constraints) and ``LinearSolver`` (the linear solver
  of the problem by default, name of the linear solver registered in the
  :cxx:`LinearSolverFactory` factory, or dictionary whose single key is
  this name and whose value is a dictionary of options, which overrides
  the linear solver of the problem for the constrained resolution and for
  the prediction).

The common parameters apply to the whole resolution: they must be given
by the first constraint of the problem, an error is reported otherwise.
``MultiplierResidualTolerance`` applies to all the constraints enforced by
Lagrange multipliers: it must be given by the first of them. The options
of an iterative linear solver (tolerance, maximum number of iterations)
should always be given.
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
   the solution, except for the gap of the rigid body unilateral contact,
   which is measured at the deformed position of the nodes, see
   `Rigid body unilateral contact`. The degrees of freedom involved in a
   constraint must not be handled by Dirichlet boundary conditions or by
   another multi-point constraint. An error is reported when this is not
   the case. A unilateral constraint may however share nodes with a Dirichlet
   boundary condition, as long as these nodes do not come into contact.

Available constraints
---------------------

The following constraints are registered in the :cxx:`ConstraintFactory`
and can be built from their name and their parameters, or instantiated by
hand:

.. list-table::
   :header-rows: 1
   :widths: 28 26 46

   * - Factory name
     - Class
     - Purpose
   * - ``ImposedNormalDisplacement``
     - :cxx:`ImposedNormalDisplacementConstraint`
     - Imposed normal displacement on a set of boundaries, the tangential
       displacement being free: the multi-point counterpart of the sliding
       boundary conditions
   * - ``UniformNormalDisplacement``
     - :cxx:`UniformNormalDisplacementConstraint`
     - Uniform normal displacement on a set of boundaries, the common value
       being unknown and resulting from the solution
   * - ``FractureSurface``
     - :cxx:`FractureSurfaceConstraint`
     - Unilateral constraint forbidding the interpenetration of a fracture
       surface
   * - ``RigidBodyUnilateralContact``
     - :cxx:`RigidBodyUnilateralContact`
     - Unilateral contact of a boundary on a rigid body, with optional
       Coulomb friction

The unilateral constraints (``FractureSurface`` and
``RigidBodyUnilateralContact``) are handled by an active-set method; the
other two are equalities. The rigid bodies accepted by the
``Body`` parameter of ``RigidBodyUnilateralContact`` are built by the
:cxx:`RigidBodyFactory`:

.. list-table::
   :header-rows: 1
   :widths: 16 30 54

   * - Name
     - Class
     - Parameters
   * - ``Line`` (2D)
     - :cxx:`LineRigidBody2D`
     - ``Origin`` and ``Normal`` (vectors), ``Motion`` (optional)
   * - ``Circle`` (2D)
     - :cxx:`CircleRigidBody2D`
     - ``Center`` (vector), ``Radius`` (positive real), ``Motion``
       (optional)
   * - ``Ellipse`` (2D)
     - :cxx:`EllipseRigidBody2D`
     - ``Center`` (vector), ``SemiAxes`` (two positive reals), ``Motion``
       (optional)
   * - ``Plane`` (3D)
     - :cxx:`PlaneRigidBody3D`
     - ``Origin`` and ``Normal`` (vectors), ``Motion`` (optional)
   * - ``Sphere`` (3D)
     - :cxx:`SphereRigidBody3D`
     - ``Center`` (vector), ``Radius`` (positive real), ``Motion``
       (optional)
   * - ``Ellipsoid`` (3D)
     - :cxx:`EllipsoidRigidBody3D`
     - ``Center`` (vector), ``SemiAxes`` (three positive reals), ``Motion``
       (optional)
   * - ``Mesh`` (2D or 3D)
     - :cxx:`MeshRigidBody2D` or :cxx:`MeshRigidBody3D`, depending on the
       spatial dimension of the mesh file
     - ``MeshFileName`` (mesh file whose boundary facets delimit the outer
       surface of the body), ``BoundaryAttributes`` (optional: identifiers
       of the boundary elements to extract, the whole boundary being
       extracted by default), ``ReverseNormals`` (optional, boolean),
       ``SmoothingAngle`` (optional, in degrees, see
       `Rigid body unilateral contact`_) and ``Motion`` (optional)

The ``Motion`` dictionary is optional and describes a prescribed rigid-body
motion: ``Origin``, ``Velocity``, ``Angle`` and ``AngularVelocity`` in 2D,
``Origin``, ``Velocity`` and ``AngularVelocity`` in 3D, all vanishing by
default. The general rigid bodies, whose outer surface is an implicit
surface provided by the user, cannot be built from parameters: they are
provided with the :cxx:`defineRigidBody` or
:cxx:`defineRigidBodyOuterSurface` method, see `Rigid body unilateral
contact`.

Choosing an enforcement strategy
--------------------------------

Each constraint accepts a ``Strategy`` parameter; the strategies can be
mixed freely in a single problem. Their respective merits are the following:

.. list-table::
   :header-rows: 1
   :widths: 18 41 41

   * - Aspect
     - ``Elimination`` (default)
     - ``LagrangeMultipliers``
   * - System
     - The rows are slaved: the reduced system has no multiplier unknown
       and stays symmetric; with a symmetric positive definite problem it
       can be solved by a preconditioned conjugate gradient, e.g. CG
       preconditioned by BoomerAMG, which scales to large problems
     - The rows are the rows of the coupled Karush-Kuhn-Tucker system and
       the multipliers are its unknowns: the system is larger and
       indefinite, and unsymmetric when the friction coupling is present,
       hence a direct solver is required (UMFPack in sequential, MUMPS in
       parallel)
   * - Multipliers
     - Not unknowns: the contact forces are recovered a posteriori from
       the residual, as estimates whose accuracy is proportional to the
       nonlinear tolerance
     - Exact: the multipliers of the coupled system are the contact forces
       in physical units, which set the Coulomb bound and the reactions
   * - Tolerances
     - The friction bound of the ``Elimination`` route reads these
       estimates: a tighter nonlinear tolerance is required (1e-8 by
       default for the friction tests, against 1e-5 for the
       ``LagrangeMultipliers`` route)
     - The monolithic fixed point is strongly attracting: 1e-5 is the
       practical floor of the physical checks
   * - Best for
     - Large frictionless contact and fracture problems, and the
       multiplier-free symmetric route of the friction when the iterative
       solvers are available
     - The acceptance route of the friction reproduction and every problem
       whose reactions or contact forces are the output of interest

The friction algorithms and their validation are described in the theory
manual, see :ref:`mfem_mgis_theory_contact_friction`.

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
factor. The constraint matrices are built by the
:cxx:`buildNormalConstraints` function, which computes the normal from
the Jacobian of the boundary element with |MFEM|'s :cxx:`CalcOrtho` function:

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

.. warning::

   A node shared by two boundaries with different normals is constrained in
   both directions. This is the expected behaviour on the edge between two
   faces. If a curved surface is split into several boundaries, the nodes
   between these boundaries can not slide: use a single boundary in this
   case. If the normals are parallel, as when a flat face is split into
   several boundaries, the node is only constrained once.

In parallel computations, the mesh is partitioned and a given process may
own no boundary element associated with a given attribute, or no
constrained degree of freedom at all. The check of the boundary attributes
is therefore performed globally and empty constraint matrices are allowed.
The normals are summed over the processes sharing a node, so that the
constraints do not depend on the partition of the mesh.
Each block of constraints is processor-local, since blocks are grouped per
boundary node, as required by the elimination strategy.

The following snippet constrains the normal displacement on the boundaries
whose attributes are ``1`` and ``4``:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, std::make_unique<mfem_mgis::ImposedNormalDisplacementConstraint>(
                problem.getFiniteElementDiscretization(),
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
                problem.getFiniteElementDiscretization(),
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

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{
              {"Boundaries", mfem_mgis::list{1, 4}}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition(
          "ImposedNormalDisplacement", Boundaries=[1, 4])

The parameters accepted by the ``ImposedNormalDisplacement`` constraint are
the following:

.. list-table::
   :header-rows: 1
   :widths: 26 16 58

   * - Parameter
     - Required
     - Meaning
   * - ``Boundary`` / ``Boundaries``
     - yes (exclusive)
     - Identifiers or names of the boundaries on which the normal
       displacement is constrained. Integers are interpreted as boundary
       identifiers and strings as regular expressions selecting boundaries
       by names, as for the other objects built from parameters; the two
       parameters are mutually exclusive
   * - ``NormalDisplacement``
     - no (zero)
     - Function returning the imposed normal displacement at the end of
       the time step, see `An evolving constraint value`. The normal
       displacement is zero if this parameter is absent
   * - ``Strategy``
     - no (``Elimination``)
     - Enforcement strategy, see `Choosing an enforcement strategy`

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
The rows of each constrained node form a block of constraints. All the
blocks share the degrees of freedom of the reference node. Note that the
common mode remains in the trial space: the constraint removes the
differences between the normal displacements, but not their common value,
which is determined by the loads and by the remaining boundary conditions. If nothing determines
the common value, the reduced system is singular, like a Neumann problem
with a non-balanced load.

.. note::

   In parallel computations, the constrained nodes belong to several
   processes, and each process has its own reference node. The constraint
   therefore provides a coarse row through which the
   :cxx:`ConstrainedNewtonSolver` nonlinear solver ties together the values
   taken by the normal displacement at the reference nodes of the different
   processes. With the ``LagrangeMultipliers`` strategy, the same coarse
   rows are turned into additional multiplier rows, the tie rows, whose
   multipliers are not returned by :cxx:`getConstraintMultipliers`.

The following snippet imposes a uniform normal displacement on the boundary
whose attribute is ``4``:

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(ctx, "UniformNormalDisplacement",
                            mfem_mgis::Parameters{
                                {"Boundaries", mfem_mgis::list{4}}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition(
          "UniformNormalDisplacement", Boundaries=[4])

The parameters accepted by the ``UniformNormalDisplacement`` constraint are
``Boundary`` / ``Boundaries`` (required, exclusive, as for
``ImposedNormalDisplacement``) and ``Strategy`` (optional, ``Elimination``
by default), see `Choosing an enforcement strategy`.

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
the rows of the active set are exposed to the solver as equalities. After
each non linear solve, the active set is updated from the current solution
estimate, until it stabilises:

- the nodes which interpenetrate, i.e. such that
  :math:`\vec{n}_i\,\cdot\,\mathbb{u}_i > g_i`, are added;
- the nodes in traction, i.e. whose Lagrange multiplier is negative, are
  released. Traction forces smaller than the tolerances on the residual are
  ignored.

The maximum number of active-set iterations is set with the
``MaximumActiveSetIterations`` parameter of :cxx:`ConstrainedNewtonSolver`.
This parameter is optional, defaults to 100 and must be a strictly positive
integer, see :ref:`mfem_mgis_nonlinear_algorithms`.

The Lagrange multipliers associated with the active rows, recovered with the
:cxx:`getConstraintMultipliers` method, are the nodal contact forces divided
by the scale factors: if :math:`\lambda_i` is the multiplier of the row of the
node :math:`i`, the contact force on this node is :math:`h_i\,\lambda_i`.

.. warning::

   The direction of the inequality presumes that the normals are oriented
   outward, which presupposes that the contacted boundary is a true
   boundary, i.e. that each constrained boundary element belongs to a
   unique volume element. Both requirements are checked when the
   constraint is created and an error is reported if this is not the
   case.

.. note::

   The contact does not remove the rigid body motions, as the nodes of the
   fracture surface can be released: the other boundary conditions must be
   sufficient to do so.

In parallel computations, the candidate rows are node-local, hence no
coarse stage is required and the stability of the active-set iteration
is synchronized across the processes of the communicator.

The constraint can be created from parameters, like the other normal
displacement constraints, in which case the admissible maximal normal
displacement is zero:

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(ctx, "FractureSurface",
                            mfem_mgis::Parameters{
                                {"Boundaries", mfem_mgis::list{4}}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition("FractureSurface", Boundaries=[4])

The parameters accepted by the ``FractureSurface`` constraint are
``Boundary`` / ``Boundaries`` (required, exclusive, as for
``ImposedNormalDisplacement``) and ``Strategy`` (optional, ``Elimination``
by default), see `Choosing an enforcement strategy`. The admissible maximal
normal displacement cannot be set from parameters: it requires the
:cxx:`addGap` method, hence a manual instantiation, see below.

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
       ctx, [](const mfem_mgis::real x, const mfem_mgis::real y,
               const mfem_mgis::real t) noexcept {
         return 1e-2 - 1e-3 * t;
       }) |
       or_die;
   problem.addBoundaryCondition(ctx, std::move(fracture_surface)) | or_die;

The right-hand side of the active rows is refreshed at the beginning of
each time step with the time at the end of the time step, so that the gap
may depend on the time.

Rigid body unilateral contact
-----------------------------

The :cxx:`RigidBodyUnilateralContact` class describes the unilateral
contact of a boundary on a rigid body. The rigid body is described by a
body deriving from :cxx:`AbstractRigidBody2D` or
:cxx:`AbstractRigidBody3D`, which provides, for a point :math:`\vec{x}` of
the global frame and a time :math:`t`, the signed distance
:math:`d(\vec{x}, t)` to its outer surface, positive as long as the point
does not penetrate the body, and the outward unit normal
:math:`\vec{n}(\vec{x}, t)` of the outer surface. The following bodies are
available:

- in 2D: :cxx:`LineRigidBody2D`, :cxx:`CircleRigidBody2D` and
  :cxx:`EllipseRigidBody2D`;
- in 3D: :cxx:`PlaneRigidBody3D`, :cxx:`SphereRigidBody3D` and
  :cxx:`EllipsoidRigidBody3D`;
- in both dimensions: :cxx:`GeneralRigidBody2D` and
  :cxx:`GeneralRigidBody3D`, whose outer surface is the zero level set of
  an implicit surface :math:`f(\vec{x}, t) = 0` provided by the user,
  together with its spatial gradient;
- in both dimensions: :cxx:`MeshRigidBody2D` and :cxx:`MeshRigidBody3D`,
  whose outer surface is the boundary of a mesh: the boundary elements selected
  with the ``BoundaryAttributes`` identifiers, or the whole boundary without the
  internal interfaces. A mesh of first order gives segments (2D) or triangles (3D,
  a quadrilateral face being split into two triangles), a mesh of second order
  gives curved facets, which follow its geometry: parabolas (2D), 6-node triangles
  or 9-node quadrilaterals (3D). The meshes of higher order and the NURBS meshes
  are refused.
  The normal is the one of the closest facet: it jumps at the edges and at the
  corners, and is constant within a facet of first order. If the closest point
  is an edge or a corner, the sign of the distance is given by the average of
  the normals of the facets sharing it. If only a part of the boundary is
  selected, the points beside this part are outside the body. If a plane of
  symmetry limits the deformable body, the mesh of the rigid body should
  describe the whole tool rather than its half, with a symmetric mesh and a
  facet centred on this plane: the normal at a node of the plane must belong to
  it, as a contact condition which acts on an imposed displacement is refused.
  In 3D, a doubly curved tool requires quadrilaterals of second order for this
  purpose. If the mesh describes a smooth surface, the ``SmoothingAngle``
  parameter, in degrees and null by default, makes the normal continuous: it is
  interpolated between the averaged normals at the nodes of the facets, except
  at the edges between two facets whose angle is greater than this parameter.
  This angle must thus be greater than the angle between two neighbouring facets
  of the curved parts and lower than the angle at the true edges of the body,
  for instance 30 degrees. The distance remains the distance to the facets. A
  mesh of second order is the best choice for a curved body: it is much more
  accurate, and the jumps of its normal are small. A concave body of first
  order, such as a die, must be smoothed: the resolution often fails otherwise,
  however fine the mesh is. The normals follow the
  orientation of the boundary elements of the mesh: for a consistently
  oriented mesh they point outward, else the ``ReverseNormals`` parameter of
  the body reverses them; two neighbouring facets with opposite orientations are
  refused. In parallel computations the body must be built
  from a sequential mesh, replicated on all the processes.

The analytic bodies, the mesh-based bodies and the rigid-body motions can
also be built from a dictionary of parameters, using the constructor of the
corresponding class; this is how the :cxx:`RigidBodyFactory` builds them.

All these bodies may carry a prescribed rigid-body motion, described by
:cxx:`RigidBodyMotion2D` or :cxx:`RigidBodyMotion3D`, which is a uniform
translation plus a rotation. The motion supplies the velocity of the material
point of the body at the contact: with Coulomb friction, the slip is relative to
the body, and a node which sticks follows it. The motion is
provided at construction time, or with the :cxx:`addMotion` method, which
makes it possible to define the motion after the construction of the
body. This is how the bodies built by the :cxx:`RigidBodyFactory` are
given their motion.

.. warning::

    :cxx:`addMotion` only works for :cxx:`GeneralRigidBody2D` and
    :cxx:`GeneralRigidBody3D` built by an implicit surface which does *not*
    depend on the time. For such a body, the surface is expressed in the
    body frame and the motion places the body frame in the global frame, as
    for the analytic bodies. If the implicit surface depends on the time,
    the evolution of the surface is already encoded in the time dependence
    of :math:`f`, hence a rigid-body motion cannot be added:
    :cxx:`addMotion` reports an error and returns :cxx:`false`,
    :cxx:`hasMotion` is :cxx:`false` and the velocity of the body vanishes.

A rigid body may also be registered at the mesh discretization level, like
points, with the :cxx:`MeshDiscretization::addRigidBody` method, which
takes the context and the name of the rigid body as its two first arguments
and accepts either a :cxx:`RigidBodyHandle` or the parameters used to build
the body with the :cxx:`RigidBodyFactory`. The name shall not conflict with
the name of an existing point, points set, material, boundary or rigid
body; the same check is performed when adding points or points sets. A
dimension mismatch between the rigid body and the mesh yields an error. The
registered body is retrieved with the
:cxx:`MeshDiscretization::getRigidBody` method, which returns a handle over
the body: the handle shares the registered body, so the motion can be
defined with :cxx:`addMotion`.

The constraint is instantiated by hand and the rigid body is provided with
the :cxx:`defineRigidBody` method, which accepts a
:cxx:`std::unique_ptr<AbstractRigidBody2D>`, a
:cxx:`std::unique_ptr<AbstractRigidBody3D>` or a :cxx:`RigidBodyHandle`.
The :cxx:`defineRigidBodyOuterSurface` method is a convenience wrapper
building a general rigid body from an implicit surface
:math:`f(\vec{x}, t) = 0`: it accepts the surface function together with
the derivatives of this function with respect to the spatial coordinates,
used to define the normal of the rigid body outer surface. A dimension
mismatch or a vanishing normal at one of the contacted nodes yields an error,
as does a surface whose normal is orthogonal to the boundary normal.

The constraint may also be built by the :cxx:`ConstraintFactory`, from the
parameters accepting a :cxx:`Body` parameter, a :cxx:`Boundary` or
:cxx:`Boundaries` parameter selecting the contacted boundaries and an
optional :cxx:`SmallStrainHypothesis` parameter. The :cxx:`Body` parameter
is either a dictionary with a unique entry, whose key is the name of a body
registered in the :cxx:`RigidBodyFactory` and whose value is the dictionary
of the parameters of this body, or the name of a rigid body registered in
the mesh discretization with :cxx:`MeshDiscretization::addRigidBody`. A
general rigid body built by an implicit surface cannot be described by the
parameters of the :cxx:`ConstraintFactory`; it shall be provided with the
:cxx:`defineRigidBody` or :cxx:`defineRigidBodyOuterSurface` method.

The parameters accepted by the ``RigidBodyUnilateralContact`` constraint
are the following:

.. list-table::
   :header-rows: 1
   :widths: 26 16 58

   * - Parameter
     - Required
     - Meaning
   * - ``Body``
     - yes
     - The rigid body on which the contact is prescribed: either a
       dictionary with a unique entry, whose key is the name of a body
       registered in the :cxx:`RigidBodyFactory` and whose value is the
       dictionary of the parameters of this body, or the name of a rigid
       body registered in the mesh discretization with
       :cxx:`MeshDiscretization::addRigidBody`
   * - ``Boundary`` / ``Boundaries``
     - yes (exclusive)
     - Identifiers or names of the contacted boundaries, as for
       ``ImposedNormalDisplacement``
   * - ``SmallStrainHypothesis``
     - no (``false``)
     - If true, the gap is measured at the reference position of the nodes
       and the contact normal is frozen, see the warning below; it can also
       be set with the :cxx:`setSmallStrainHypothesis` method
   * - ``FrictionModel``
     - no (frictionless)
     - Coulomb friction model, see `Coulomb friction` below; it can also be
       set with the :cxx:`setFrictionModel` method
   * - ``Strategy``
     - no (``Elimination``)
     - Enforcement strategy, see `Choosing an enforcement strategy`. The
       ``LagrangeMultipliers`` route is the acceptance route of the friction
       reproduction: the friction law is resolved monolithically and the
       Coulomb bound reads the exact multipliers

For each node :math:`i` of the contacted boundary, with :math:`\vec{x}_i`
the reference position of the node, the contact normal is

.. math::

   \vec{n}_{r,i} = \sigma_i \vec{n}(\vec{x}_i, t_n)

where :math:`\sigma_i = -1`, as the normal of a body points outward, and
:math:`t_n` is the initial time under the small strain hypothesis and the
time at the end of the time step under the finite strain hypothesis, which
is the default: the normal is then evaluated again at the beginning of each
resolution, as the gap, see the warning below. The sign of the function
given to :cxx:`defineRigidBodyOuterSurface` is free. In this case,
:math:`\sigma_i` is the sign of :math:`\vec{n}(\vec{x}_i, 0) \cdot
\vec{n}_{b,i}`, where :math:`\vec{n}_{b,i}` is the outward unit normal of the
elastic boundary: the contacted boundary must then face the rigid body. The
gap between the node and the rigid body outer surface at time :math:`t` reads

.. math::

   g_i(t) = -\sigma_i d(\vec{x}_i, t)

which is positive as long as the node does not penetrate the body. The
contact condition reads

.. math::

   \vec{n}_{r,i}\,\cdot\,\mathbb{u}_i \leq g_i(t, \mathbb{u}_i)

: the node may move away from the rigid body freely, but it cannot
penetrate it. If a node belongs to several of the selected boundaries,
:math:`\vec{n}_{b,i}` is the mean normal and the node has a single contact
condition. The constraint is handled by the same active-set method as
the :cxx:`FractureSurfaceConstraint`: the rows of the active set are
exposed to the solver as equalities
:math:`h_i\,\vec{n}_{r,i}\,\cdot\,\mathbb{u}_i = h_i\,g_i(t, \mathbb{u}_i)`,
where :math:`h_i` is the boundary element scale of the node. If
:math:`\lambda_i` is the Lagrange multiplier of an active row, the contact
force on the node is :math:`h_i\,\lambda_i`.

By default, the gap is measured at the deformed position of the node:

.. math::

   g_i(t, \mathbb{u}_i) =
   \vec{n}_{r,i}\,\cdot\,\mathbb{u}_i
   - \sigma_i d(\vec{x}_i + \mathbb{u}_i, t)

so that the right-hand side of the active rows is refreshed at each
active-set iteration, until the nodes of the active set lie on the rigid
body outer surface. This treatment is consistent with finite strains. The
small strain hypothesis, under which the gap is measured at the reference
position of the node, :math:`g_i(t, \mathbb{u}_i) = g_i(t)`, is an option
set with the :cxx:`setSmallStrainHypothesis` method.

.. warning::

   The direction of the contact normal depends on the strain hypothesis:
   under the small strain hypothesis, it is frozen: it is evaluated once,
   at the reference position of each node and at the initial time. Under
   the finite strain hypothesis, which is the default, it follows the
   deformed position of the nodes, as the gap. It is evaluated again at each
   active-set iteration and, with the ``LagrangeMultipliers`` strategy, at each
   Newton iteration. The tangent operator then contains the curvature of the
   outer surface, which is computed by finite differences for the bodies
   defined by an implicit surface: their gradient must be accurate and
   differentiable. Under the small strain
   hypothesis, if the rigid body starts
   far from its final position, e.g. if it translates or rotates toward
   the structure, the frozen normal can differ from the normal of the outer
   surface at the contact point and the result can be significantly wrong.

.. note::

   The motion of the rigid body can also be added after the rigid body
   has been given to the constraint, with the :cxx:`addMotion` method of
   any handle sharing the body, e.g. a handle retrieved with
   :cxx:`MeshDiscretization::getRigidBody`. As the motion changes the
   initial normal, the normal is then evaluated again, still at the
   reference position of the nodes and at the initial time, at the
   beginning of the next time step.

The contacted boundary shall be a true boundary whose normals point
outward, as for the :cxx:`FractureSurfaceConstraint`.

The following snippet prescribes the contact of the boundary whose
attribute is ``4`` on a flat rigid punch located at
:math:`y = 1 + g_0 - v\, t`, descending with the speed ``v``. The punch is
modelled by a line whose outward normal, pointing away from the body, is
:math:`(0, -1)`, carried by a downward translation:

.. code-block:: c++

   constexpr const auto g0 = 1e-2;  // initial gap
   constexpr const auto v = 3e-2;   // downward speed of the punch
   auto contact =
       mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
           ctx, problem.getFiniteElementDiscretization(),
           std::vector<mfem_mgis::size_type>{4}) |
       or_die;
   contact->defineRigidBody(
       ctx, std::make_unique<mfem_mgis::LineRigidBody2D>(
               mfem_mgis::makePoint<2>(0.0, 0.0),
               mfem_mgis::makeVector<2>(0.0, -1.0),
               mfem_mgis::RigidBodyMotion2D(
                   mfem_mgis::makePoint<2>(0.0, 1.0 + g0),
                   mfem_mgis::makeVector<2>(0.0, -v), 0.0, 0.0))) |
       or_die;
   problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;

The same punch is obtained with an implicit surface, with the
:cxx:`defineRigidBodyOuterSurface` method:

.. code-block:: c++

   contact->defineRigidBodyOuterSurface(
       ctx,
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
       }) |
       or_die;
   problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;

The same punch is obtained by letting the :cxx:`ConstraintFactory` build
the constraint, the rigid body being described by the :cxx:`Body` parameter
as a dictionary with a unique entry:

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(
          ctx, "RigidBodyUnilateralContact",
          mfem_mgis::Parameters{
              {"Body",
               mfem_mgis::Parameters{{"Line",
                                      mfem_mgis::Parameters{
                                          {"Origin",
                                           mfem_mgis::list{0.0, 0.0}},
                                          {"Normal",
                                           mfem_mgis::list{0.0, -1.0}},
                                          {"Motion",
                                           mfem_mgis::Parameters{
                                               {"Origin",
                                                mfem_mgis::list{0.0, 1.0 + g0}},
                                               {"Velocity",
                                                mfem_mgis::list{0.0, -v}}}}}}}},
              {"Boundaries", mfem_mgis::list{4}}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition(
          "RigidBodyUnilateralContact",
          Body={"Line": {"Origin": [0.0, 0.0], "Normal": [0.0, -1.0],
                         "Motion": {"Origin": [0.0, 1.0 + g0],
                                    "Velocity": [0.0, -v]}}},
          Boundaries=[4])

If the rigid body has been registered in the mesh discretization with
:cxx:`MeshDiscretization::addRigidBody` under the name ``punch``, the
:cxx:`Body` parameter is this name:

.. code-block:: c++

   problem.getFiniteElementDiscretization().addRigidBody(ctx, "punch", body);
   problem.addBoundaryCondition(
       ctx, "RigidBodyUnilateralContact",
       mfem_mgis::Parameters{{"Body", "punch"},
                             {"Boundaries", mfem_mgis::list{4}}}) |
       or_die;

In parallel computations, the candidate rows are node-local, hence no
coarse stage is required and the stability of the active-set iteration
is synchronized across the processes of the communicator.

Coulomb friction
~~~~~~~~~~~~~~~~

The contact can be provided with Coulomb friction through the
``FrictionModel`` parameter, or with the :cxx:`setFrictionModel` method
for a constraint instantiated by hand. The friction law is the augmented
Lagrangian Coulomb friction reproduced from the Code_Aster R5.03.52
algorithm: it is resolved by the monolithic Karush-Kuhn-Tucker system of
the ``LagrangeMultipliers`` route or by the symmetric elimination route,
and the algorithm is described in the theory manual, see
:ref:`mfem_mgis_theory_contact_friction`. The augmentation parameter of
the friction law is not a user parameter: it is deduced from the stiffness
of the contacted nodes and of their Coulomb bound. The contact is
frictionless when the parameter is absent. A zero coefficient is the
frictionless limit of the Coulomb model: the ``InteriorPointContact``
resolution resolves it as the one-dimensional cone of the normal
complementarity, and the ``InteriorPoint`` resolution requires a strictly
positive coefficient, the ball section of the cone degenerating at zero
radius.

The value of ``FrictionModel`` is a dictionary with a unique entry, whose
key is the name of the friction model and whose value is a dictionary of
the parameters of the model. The only valid model is ``Coulomb``:

.. list-table::
   :header-rows: 1
   :widths: 30 16 54

   * - Parameter
     - Required
     - Meaning
   * - ``FrictionCoefficient``
     - yes
     - Friction coefficient :math:`\mu`, a non-negative real, zero being the
       frictionless limit
   * - ``Method``
     - no (``AugmentedLagrangian``)
     - Friction resolution method: ``AugmentedLagrangian``,
       ``InteriorPoint`` (the friction forces are the unknowns of an
       interior point resolution of the Coulomb law) or
       ``InteriorPointContact`` (the full contact-friction problem is
       resolved by the same interior point machinery, the contact
       membership emerging from the path); see the theory manual and
       `Interior point resolution` below
   * - ``Acceleration``
     - no (``UAnderson``)
     - Fixed-point acceleration of the outer Uzawa iteration of the
       friction: ``None``, ``CrossSecant``, ``UAnderson``, ``Steffensen``,
       ``Secant``, ``AlternateSecant``, ``Alternate2Delta``,
       ``AlternateDelta2``, ``CrossedDelta2``, ``Crossed2Delta``,
       ``IronsTuck`` or ``Castem``. It extrapolates the directions of the
       friction forces of the slipping nodes. An extrapolation which is too far
       from the last computed direction is discarded, hence the solution does
       not depend on it
   * - ``AndersonMethodOrder`` / ``AndersonAlternance``
     - no
     - Positive integers (4 and 2 by default), meaningful only with the
       ``UAnderson`` acceleration: the order of the Anderson method, i.e. the number of
       stored iterates combined, and the alternance order, i.e. the mixing
       period
   * - ``AccelerationTrigger`` / ``AccelerationPeriod``
     - no
     - Positive integers, meaningful only when an acceleration is selected:
       iterate at which the first extrapolation is made (2 by default for
       ``CrossSecant``, ``AlternateSecant``, ``Alternate2Delta``,
       ``Crossed2Delta`` and ``IronsTuck``, 4 for ``Castem`` and 3 for the
       others), and number of iterates between two extrapolations (2 by
       default). ``UAnderson`` ignores both, and the period is only used by
       ``Castem``
   * - ``AccelerationEpsilon``
     - no
     - Strictly positive real, meaningful only when an acceleration is
       selected: the scale of the underlying iteration tolerance entering
       the degeneracy guards of the extrapolation formulas
   * - ``UzawaTolerance``
     - no (1e-9)
     - Change of the directions of the friction forces, which are unit
       vectors, under which they are no longer extrapolated. The convergence of
       the resolution is decided by the change of the friction forces, compared
       to the tolerance on the residual

The following snippet prescribes the contact of the boundary whose attribute
is ``1`` on the line :math:`y = 0`, in 2D, with a friction coefficient of
0.3:

.. tab-set-code::

   .. code-block:: c++

      problem.addBoundaryCondition(
          ctx, "RigidBodyUnilateralContact",
          mfem_mgis::Parameters{
              {"Body",
               mfem_mgis::Parameters{
                   {"Line",
                    mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0}},
                                          {"Normal",
                                           mfem_mgis::list{0.0, 1.0}}}}}},
              {"Boundaries", mfem_mgis::list{1}},
              {"FrictionModel",
               mfem_mgis::dict{
                   {"Coulomb",
                    mfem_mgis::dict{{"FrictionCoefficient", 0.3}}}}}}) |
          or_die;

   .. code-block:: python

      problem.addBoundaryCondition(
          "RigidBodyUnilateralContact",
          Body={"Line": {"Origin": [0.0, 0.0], "Normal": [0.0, 1.0]}},
          Boundaries=[1],
          FrictionModel={"Coulomb": {"FrictionCoefficient": 0.3}})

The same friction model is set on a constraint instantiated by hand with
the :cxx:`setFrictionModel` method:

.. code-block:: c++

   contact->setFrictionModel(
       ctx,
       mfem_mgis::dict{
           {"Coulomb",
            mfem_mgis::dict{{"FrictionCoefficient", 0.3}}}}) |
       or_die;

.. note::

   The Coulomb bound :math:`\mu P_i` is read from the normal contact force
   :math:`P_i` of the node: the exact multiplier of the normal row of the
   coupled system with the ``LagrangeMultipliers`` route, the back-computed
   estimate with the ``Elimination`` route. With the ``Elimination`` route,
   the estimate is refreshed at each Newton step from the residual of the
   current iterate, which makes the bound self-consistent with the load it
   generates: a lagged estimate, refreshed at the active-set iterations
   only, locked the marginal nodes of the shear front into a period-2
   release/reactivation orbit, hence the Newton-step refresh is the only
   behavior. The nonlinear tolerance
   shall be tighter with this route (1e-8 by default for the friction
   tests, against 1e-5 for the ``LagrangeMultipliers`` route), the accuracy
   of the estimate being proportional to it. See the theory manual.

The total contact reaction, i.e. the force exerted by the rigid body on
the structure through the contact, is recovered with the
:cxx:`computeContactReaction` method of the constraint, which sums the
normal row multipliers, the tangential row multipliers of the sticking
nodes and the saturated friction forces of the slipping nodes, at the
current estimate of the unknowns. In parallel computations, the reaction
is local to the process and shall be summed over the processes by the
caller. The sign convention: the terms accumulated from the rows and from
the friction forces are the forces conjugate to the residual of the
coupled system, and the physical reaction of the rigid body on the
structure is their opposite.

The constraint is validated against the analytical Hertz solutions in
``tests/mechanics/RigidBodyUnilateralContactHertzTest.cxx`` and
``tests/mechanics/RigidBodyUnilateralContactHertzTest3D.cxx``: a rigid
circular or spherical indenter descends onto the top boundary of an elastic
block whose bottom is clamped, the indentation being prescribed through the
motion of the indenter. Exploiting the symmetry of the problem, only a
half-domain (2D) or a quarter-domain (3D) is modelled. The total contact
force, recovered from the Lagrange multipliers of the active rows, and the
vertical displacement of the contacted nodes are compared with the analytical
relations of the Hertz theory, with a 5% relative tolerance. See the
:ref:`mfem_mgis_list_unit_tests` for the description of these tests.

Interior point resolution
~~~~~~~~~~~~~~~~~~~~~~~~~

The ``Method`` parameter of the ``Coulomb`` friction model selects an
alternative resolution of the contact-friction problem by an interior
point method (issue #599):
the contact states emerge continuously from the path, no stick/slip
status is decided combinatorially and no augmentation parameter appears.
The algorithm is described in the theory manual, see
:ref:`mfem_mgis_theory_contact_friction`.

Two resolutions are available:

- ``InteriorPoint``: the friction forces are the unknowns of the extended
  coupled system, resolved by a primal-dual barrier method; the normal
  contact keeps its Lagrange multipliers and the two parts of the law are
  resolved alternately, the normal forces being frozen during each friction
  resolution. It is the reference resolution of the friction alone: it needs
  three to five times more Newton iterations than the augmented Lagrangian
  law, and no problem being solved by it alone was found in the validation
  campaigns, which remains the advised route for the production runs;
- ``InteriorPointContact``: the full contact-friction problem is resolved
  by the primal-dual method of :cite:`acary_solving_contact_2026`, the
  contact membership itself emerging from the path: no row of the constraint
  is exposed to the enforcement and the Lagrange multipliers of the contact
  do not exist. The two parts of the law are resolved together as a single
  second-order cone problem: it needs two to five times fewer Newton
  iterations than the augmented Lagrangian law. No other constraint may be
  enforced by Lagrange multipliers, and a constraint enforced by elimination
  may not act on a node which may come into contact.

Both require the ``LagrangeMultipliers`` enforcement strategy (the
``Elimination`` strategy is rejected with an explicit message). The
augmented Lagrangian law remains the default: the interior point
resolutions are the alternative at the tight tolerances and at the
marginal stick/slip front states. In parallel computations the coupled
system is factorized by MUMPS (the iterative solver stagnates on the
indefinite system).

``InteriorPointContact`` is much faster if ``MFEM`` is built with ``MUMPS``, in
sequential computations as well: the structure is then condensed on the contact
nodes, and its tangent is only factorized once per Newton iteration. Without
``MUMPS``, it is factorized ten to twenty times per Newton iteration.

The augmented Lagrangian law is advised for the thin sheets, where the
condensation would cost more than the coupled factorizations, and for
the buildings of ``MFEM`` without ``MUMPS``; ``InteriorPointContact``
is advised for the solids with a small contact zone, above all in three
dimensions. Several contact constraints resolved by the same interior
point method are merged into a single problem (issue #627): the
candidate nodes of all the constraints form one product of Lorentz
cones, coupled only through the structural tangent. The merged
resolutions require a common cone dimension: a frictionless contact
(zero ``FrictionCoefficient``, resolved as the one-dimensional cone of
the normal complementarity) cannot be merged with a contact with
friction.

The same snippet as above, with the friction-only interior point
resolution:

.. code-block:: c++

   problem.addBoundaryCondition(
       ctx, "RigidBodyUnilateralContact",
       mfem_mgis::Parameters{
           {"Body",
            mfem_mgis::Parameters{
                {"Line",
                 mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0}},
                                       {"Normal",
                                        mfem_mgis::list{0.0, 1.0}}}}}},
           {"Boundaries", mfem_mgis::list{1}},
           {"Strategy", "LagrangeMultipliers"},
           {"FrictionModel",
            mfem_mgis::dict{
                {"Coulomb",
                 mfem_mgis::dict{{"Method", "InteriorPoint"},
                                 {"FrictionCoefficient", 0.3}}}}}}) |
       or_die;

and the full contact-friction resolution:

.. code-block:: c++

   contact->setFrictionModel(
       ctx,
       mfem_mgis::dict{
           {"Coulomb",
            mfem_mgis::dict{{"Method", "InteriorPointContact"},
                            {"FrictionCoefficient", 0.3}}}}) |
       or_die;

With the ``InteriorPoint`` method, the schedule of the barrier homotopy is
tuned by the optional ``InteriorPointTheta``,
``InteriorPointKappa``, ``InteriorPointFloor``, ``InteriorPointMargin``
and ``InteriorPointBarrierStiffness`` keys of the model dictionary (see
the theory manual). The interior point tests are described in the
tests documentation, :ref:`mfem_mgis_basic_tests`.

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
from the residual. In parallel computations, the multipliers are stored
on the processes owning the associated constraint rows.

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

Limitations
===========

- Distinct constraints must not share degrees of freedom. This is checked
  when a constraint is added to a problem, and by the
  :cxx:`ConstrainedNewtonSolver` nonlinear solver for the constraints enforced
  by elimination, which also requires that each block of constraints has enough
  degrees of freedom which are not shared with the other blocks, i.e. one per
  row.
- The constrained degrees of freedom must not be handled by Dirichlet
  boundary conditions.
- Multi-point constraints are enforced only by the
  :cxx:`ConstrainedNewtonSolver` nonlinear solver, which is used by the
  default solver (``Newton``) as soon as the problem has constraints, or
  selected explicitly by the ``ConstrainedNewton`` name. An error is reported
  when constraints are registered while another nonlinear solver is used.
- When the linear solver of the problem is iterative and at least one
  constraint is enforced by elimination, the linear solver used for the reduced
  system must be set with the :cxx:`setEliminationLinearSolver` method of the
  problem, which takes the same arguments as :cxx:`setLinearSolver`. An error
  is reported otherwise.
- Multi-point constraints are not supported when |MFEM|'s PETSc interface
  is used, since :cxx:`mfem::PetscNonlinearSolver` bypasses the nonlinear
  solvers of the library.
- The constraints are enforced by elimination or by Lagrange multipliers. The
  other constraint enforcement strategies provided
  by |MFEM|, in particular the Schur complement and the penalty methods, are
  not supported for the moment, see `Issue 543 <https://github.com/thelfer/mfem-mgis/issues/543>`__.
- The unilateral contact on a rigid body is validated for indentation depths
  small compared to the indenter radius (the Hertz regime) and for the
  moderate-indentation friction cases. For a deeper indentation, the
  ``LagrangeMultipliers`` strategy is advised: the ``Elimination`` strategy
  requires smaller time steps or a prediction of the unknowns, see
  :ref:`mfem_mgis_theory_contact_friction`. A Newton correction which increases
  the residual is accepted as computed: the line search which prevents this is
  tracked as `issue #596
  <https://github.com/thelfer/mfem-mgis/issues/596>`__.
- The motion of a rigid body described by an implicit surface which depends on
  the time is ignored by the friction: the motion must be given with the
  ``Motion`` parameter or the :cxx:`addMotion` method.
