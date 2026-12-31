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

- The library can now be used from ``python``, through the ``mfem_mgis``
  module (see `Issue 110 <https://github.com/thelfer/mfem-mgis/issues/110>`__): the
  problems, their boundary conditions, constraints and post-processings
  are described by dictionaries of parameters or by keyword arguments,
  the unknowns and the states of the materials are available as ``numpy``
  arrays without any copy, and the demos of the ``test-suite`` directory
  are written in ``python``.
- Support for multi-point constraints has been introduced (see `Issue 518 <https://github.com/thelfer/mfem-mgis/issues/518>`__). The first supported constraint, ``ImposedNormalDisplacementConstraint``,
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
  admissible maximal normal displacement (see `Issue 522 <https://github.com/thelfer/mfem-mgis/issues/522>`__), and
  ``RigidBodyUnilateralContact``, which describes the unilateral contact
  of a boundary on a rigid body whose shape and motion are prescribed:
  analytic bodies, bodies of arbitrary shape defined by an implicit
  surface and rigid-body motions (see `Issue 524 <https://github.com/thelfer/mfem-mgis/issues/524>`__). They are handled by an
  active-set method implemented in the ``ConstrainedNewtonSolver``
  nonlinear solver and the Lagrange multipliers associated with the
  active rows give the nodal contact forces.
- The mesh can now be built by a mesh generator rather than being read
  from a file (see `Issue 208 <https://github.com/thelfer/mfem-mgis/issues/208>`__). The generator is declared with the
  ``MeshGenerator`` parameter of ``MeshDiscretization``, a factory
  argument which is incompatible with the ``MeshFileName`` parameter. The
  first supported generator, ``CartesianMesh``, exposes the Cartesian mesh
  construction helpers of MFEM, such as ``mfem::MakeCartesian3D``, in one,
  two and three space dimensions.
- The prediction takes the multi-point constraints into account (see `Issue 539 <https://github.com/thelfer/mfem-mgis/issues/539>`__): the linearized prediction system is solved on the states satisfying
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
  inner solver are set through ``setSolverParameters``. The classes which
  derived from ``NewtonSolver`` to override ``computeNewtonCorrection`` must
  now derive from ``NewtonSolverBase``.
- The degrees of freedom involved in a multi-point constraint must not be
  handled by another multi-point constraint or by an essential boundary
  condition (see `Issue 532 <https://github.com/thelfer/mfem-mgis/issues/532>`__). This is checked when a boundary condition or a
  constraint is added to the problem. The check being done degree of
  freedom by degree of freedom, two multi-point constraints on adjacent
  boundaries sharing a corner node are accepted. A unilateral constraint may
  share nodes with an essential boundary condition, e.g. when a contact
  boundary is adjacent to a clamped boundary: an error is only reported if such
  a node comes into contact.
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
  unknowns. Constraints enforced by Lagrange multipliers are supported in
  sequential and parallel computations (see Issues 557 and 572).

- The multi-point constraint enforcement mechanism is exposed through the
  new ``ConstraintEnforcement`` class (see `Issue 541 <https://github.com/thelfer/mfem-mgis/issues/541>`__): it encapsulates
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
  instance ``{"Strategy", {{"Elimination", {{"Tolerance", 1e-8}}}}}``
  (see `Issue 543 <https://github.com/thelfer/mfem-mgis/issues/543>`__). The plain string form is kept and selects the default
  method of the strategy. Each method exposes the parameters which
  parametrize its resolution: the elimination strategies expose
  ``Tolerance``, the KarushKuhnTucker method of
  the Lagrange multipliers strategy exposes
  ``MultiplierResidualTolerance``, and all the methods expose
  ``MaximumActiveSetIterations`` and ``LinearSolver``. The methods which are
  not implemented yet are accepted by the parameter parsing but rejected
  by the enforcement machinery with a meaningful error message.

- The rows of the multiplier matrix of the coupled KKT system are
  equilibrated internally (each row divided by its norm, the multipliers
  divided by the stored norms when they are returned), so that the
  coupled system is better conditioned when the row norms vary over the
  mesh; no scaling parameter is exposed (see `Issue 545 <https://github.com/thelfer/mfem-mgis/issues/545>`__).

Known incompatibilities
=======================

- The names of the points, points sets, materials, boundaries and rigid
  bodies registered in a mesh discretization must not conflict: the
  :cxx:`MeshDiscretization::addPoint` and
  :cxx:`MeshDiscretization::addPointsSet` methods now reject a name which
  is already used by a point, a points set, a material, a boundary or a
  rigid body, the names of the materials and of the boundaries loaded
  from the mesh being taken into account. An input which was valid with
  Version 1.1.0 may thus be rejected, for instance if a point has the
  same name as a boundary.
- The :cxx:`addBehaviourIntegrator` method of a nonlinear evolution problem
  returns the identifiers of the added behaviour integrators as a vector of
  :cxx:`BehaviourIntegratorIdentifier`, instead of a map spanning from the
  material identifiers to the identifiers of the behaviour integrators. A
  behaviour integrator can be retrieved from its identifier with the new
  :cxx:`getBehaviourIntegrator` overload taking a
  :cxx:`BehaviourIntegratorIdentifier` (see `Issue 410 <https://github.com/thelfer/mfem-mgis/issues/410>`__).
- The constructors of the :cxx:`ModelBase`, :cxx:`CouplingSchemeBase`,
  :cxx:`LoopCouplingScheme` and :cxx:`IterativeCouplingScheme` classes take a
  :cxx:`FiniteElementSpacesManager` instead of a :cxx:`MeshDiscretization`.
  The manager of a physical system is returned by its
  :cxx:`getFiniteElementSpacesManager` method. The protected data member
  ``mesh`` of :cxx:`ModelBase` and :cxx:`CouplingSchemeBase` is removed.
- The :cxx:`AbstractCouplingItem` class has two new pure virtual methods,
  :cxx:`getFiniteElementSpacesManager` and :cxx:`checkCompatibility`.
- The direct constructors of :cxx:`UniformImposedPressureBoundaryCondition`
  now default to the finite strain formulation: the imposed pressure follows
  the deformation of the boundary. The previous behaviour, in which the
  pressure is applied along the normals of the boundary in the initial
  configuration and does not follow the deformation, is obtained by passing
  :cxx:`true` as the :cxx:`small_strain_hypothesis` argument (see `Issue 606
  <https://github.com/thelfer/mfem-mgis/issues/606>`__). Code building this
  boundary condition from a finite element discretization without choosing a
  formulation silently switches to the finite strain formulation.

New features
============

Python bindings
---------------

The library can be used from ``python``, through the ``mfem_mgis`` module
which is compiled if the ``enable-python-bindings`` option is set. The
problems, their boundary conditions, constraints and post-processings are
described by dictionaries of parameters or by keyword arguments, and the
unknowns and the states of the materials are available as ``numpy`` arrays
without any copy. The demos of the ``test-suite`` directory are written in
``python``. See :ref:`the page on the python bindings
<mfem_mgis_developer_guide_python_bindings>` of the developer guide.

Multi-point constraints
-----------------------

Support for multi-point constraints has been introduced (see `Issue 518 <https://github.com/thelfer/mfem-mgis/issues/518>`__).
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
nonlinear solver, which is used by the default solver as soon as the
problem has constraints. It can also be selected explicitly through the
``NonLinearSolver`` parameter of the problem:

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
maximal normal displacement (see `Issue 522 <https://github.com/thelfer/mfem-mgis/issues/522>`__):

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
multipliers associated with the active rows are the nodal contact forces
divided by the scale factors :math:`h_i`.
The contacted boundary shall be a true boundary whose normals point
outward.

The :cxx:`RigidBodyUnilateralContact` constraint describes the unilateral
contact of a boundary on a rigid body (see `Issue 524 <https://github.com/thelfer/mfem-mgis/issues/524>`__). The rigid body is
described by a body deriving from :cxx:`AbstractRigidBody2D` or
:cxx:`AbstractRigidBody3D`, which provides the signed distance to the outer
surface and the outward unit normal of the outer surface: analytic bodies
(line, circle and ellipse in 2D, plane, sphere and ellipsoid in 3D), which
may carry a prescribed rigid-body motion described by
:cxx:`RigidBodyMotion2D` or :cxx:`RigidBodyMotion3D`, a uniform translation
plus a rotation, and the general fallback defined by an implicit surface
:math:`f(\vec{x}, t) = 0`, :cxx:`GeneralRigidBody2D` and
:cxx:`GeneralRigidBody3D`. The constraint is instantiated by hand and the
rigid body is provided with the :cxx:`defineRigidBody` method; the
:cxx:`defineRigidBodyOuterSurface` method is a convenience wrapper building
a general rigid body from an implicit surface, whose sign is free. The
contact condition reads
:math:`\vec{n}_{r,i}\,\cdot\,\mathbb{u}_i \leq g_i(t, \mathbb{u}_i)`, where
:math:`g_i(t, \mathbb{u}_i)` is the distance between the boundary node, at
its deformed position, and the rigid body outer surface. The constraint is
handled by the same active-set method as :cxx:`FractureSurfaceConstraint`.
Under the finite strain hypothesis, which is the default, the contact
normal follows the motion of the rigid body and the deformation of the
boundary: it is evaluated, as the gap, at the deformed position of the nodes
and at the time at the end of the time step, and it is refreshed during the
resolution (see `Issue 582 <https://github.com/thelfer/mfem-mgis/issues/582>`__).
Under the small strain hypothesis, an option set with the
:cxx:`setSmallStrainHypothesis` method, the gap is measured at the reference
position of the nodes and the normal is frozen at its initial evaluation.

The contact may be completed by Coulomb friction, with the ``FrictionModel``
parameter or the :cxx:`setFrictionModel` method (see `Issue 547
<https://github.com/thelfer/mfem-mgis/issues/547>`__). The friction law is
described in the theory manual, see
:ref:`mfem_mgis_theory_contact_friction`. The rigid bodies can also be built
from the boundary of a mesh, see :cxx:`MeshRigidBody2D` and
:cxx:`MeshRigidBody3D` (see `Issue 587
<https://github.com/thelfer/mfem-mgis/issues/587>`__).

The rigid bodies can be built from parameters by the
:cxx:`RigidBodyFactory`, and a rigid-body motion can be provided at
construction time or with the :cxx:`addMotion` method. A general rigid body
built by an implicit surface which does not depend on the time can be given
a motion with :cxx:`addMotion`; if the implicit surface depends on the
time, the evolution of the surface being already encoded in this dependence,
:cxx:`addMotion` reports an error. A rigid body can also be registered at
the mesh discretization level, like points, with the
:cxx:`MeshDiscretization::addRigidBody` method, which accepts a
:cxx:`RigidBodyHandle` or parameters, and retrieved with the
:cxx:`MeshDiscretization::getRigidBody` method; the names shall not conflict
with the names of the existing points, points sets, materials, boundaries
and rigid bodies. Finally, the constraint can be built by the
:cxx:`ConstraintFactory`, from parameters accepting a :cxx:`Body` parameter,
which is either a factory argument or the name of a rigid body registered
in the mesh discretization. The constraint is validated against the
analytical Hertz solutions in two and three dimensions: a rigid circular or
spherical indenter descends onto an elastic block and the total contact force
and the vertical displacement of the contacted nodes are compared with the
analytical relations of the Hertz theory, with a 5% relative tolerance.

Mesh generation
---------------

The mesh can be built by a mesh generator rather than being read from a
file (see `Issue 208 <https://github.com/thelfer/mfem-mgis/issues/208>`__). The generator is declared with the
``MeshGenerator`` parameter of :cxx:`MeshDiscretization`, which is a
factory argument:

.. code-block:: c++

   auto omesh = construct<MeshDiscretization>(
       ctx,
       Parameters{{"MeshGenerator",
                   dict{{"CartesianMesh",
                        dict{{"SpaceDimension", 3},
                             {"Lengths", list{1.0, 2.0, 3.0}},
                             {"CenterPosition", list{0.0, 0.0, 0.0}},
                             {"NumberOfElements", list{4, 8, 12}}}}}}});

The ``MeshGenerator`` parameter is incompatible with the ``MeshFileName``
parameter: one of them must be defined. The only supported generator is
``CartesianMesh``, which exposes the Cartesian mesh construction helpers
of MFEM, such as ``mfem::MakeCartesian1D``, ``mfem::MakeCartesian2D`` and
``mfem::MakeCartesian3D``. It accepts the following parameters:

- ``SpaceDimension``: the space dimension of the mesh. The allowed values
  are 1, 2 and 3.
- ``Lengths``: the lengths of the mesh along each axis. This array shall
  have ``SpaceDimension`` values, each one being strictly positive.
- ``CenterPosition``: the position of the center of the mesh. This array
  shall have ``SpaceDimension`` values.
- ``NumberOfElements``: the number of elements along each axis. This array
  shall have ``SpaceDimension`` values, each one being a strictly positive
  integer.
- ``Material``: the name of the material filling the mesh. The default name
  is ``line`` in 1D, ``square`` in 2D and ``cube`` in 3D.
- ``Boundaries``: the mapping between the default names of the boundaries
  and their new names. The default names are ``left``, ``right``, ``bottom``,
  ``top``, ``front`` and ``rear`` (the latter two being only available in
  3D).

The material and the boundaries are named so that they can be referred to by
their name, for instance to impose a boundary condition. The default names
only depend on the space dimension: the material is named ``line`` in 1D,
``square`` in 2D and ``cube`` in 3D, and the boundaries are named ``left``,
``right``, ``bottom``, ``top`` and, in 3D, ``front`` and ``rear``. The
boundaries and their default names are sketched in the :ref:`MeshDiscretization
<mfem_mgis_mesh_discretization>` page of the user guide. These default names
can be modified with the ``Material`` and ``Boundaries`` parameters: the
``Material`` parameter sets the name of the material filling the mesh, whereas
the ``Boundaries`` parameter maps the default names of the boundaries to their
new names, for instance ``{"Boundaries", dict{{"left", "Oxz0"}}}`` renames the
``left`` boundary to ``Oxz0``. The names shall be valid and unique.

The generated mesh is then handled as any other mesh: it is refined with
the ``NumberOfUniformRefinements`` parameter and it is distributed over
the MPI processes when the ``Parallel`` parameter is set to true. The
``MeshReadMode`` parameter now requires the ``MeshFileName`` parameter to
be defined.

Post-processings taking a behaviour integrator
----------------------------------------------

The six functions computing stress based quantities declared in
:cxx:`MechanicalPostProcessings.hxx` and the :cxx:`getGradient`,
:cxx:`getThermodynamicForce` and :cxx:`getInternalStateVariable`
functions declared in :cxx:`Material.hxx` have an overload taking an
:cxx:`AbstractBehaviourIntegrator`: the material is resolved from the
behaviour integrator, which is typically retrieved from a
:cxx:`BehaviourIntegratorIdentifier` returned by
:cxx:`addBehaviourIntegrator`. An error is reported if the behaviour
integrator is not associated with a material.

Names for partial quadrature functions
--------------------------------------

A partial quadrature function can hold a name, set with
:cxx:`setName` and retrieved with :cxx:`getName`. The name shall be a
valid C++ identifier, optionally followed by an index between square
brackets, as checked by the constexpr function
:cxx:`isValidPartialQuadratureFunctionName`. A function which already has
a name can be renamed. The names of the functions returned by
:cxx:`getGradient`, :cxx:`getThermodynamicForce` and
:cxx:`getInternalStateVariable` are the names of the variables they hold;
the functions declared in :cxx:`MechanicalPostProcessings.hxx` are named
after the quantity they compute. See :ref:`Names <mfem_mgis_pqf_names>`
for details.

VTK export of partial quadrature functions
------------------------------------------

The :cxx:`exportToVTK` function declared in :cxx:`VTKExport.hxx` exports
a set of partial quadrature functions to VTK: each function is exported
as a field named after the name it holds, the export failing if a
function has no name. Two strategies are available through the
``Method`` parameter: ``AveragingAtNodes``, which interpolates the
functions at the nodes of each element, as
:cxx:`ParaviewExportIntegrationPointResultsAtNodes` does, and
``L2Projection``, which projects the functions on the nodes of the mesh
through a continuous :math:`L_{2}` projection solved with a linear
solver selected by the user. The functions sharing the same name define a
unique field, which allows exporting fields defined on several materials. A new
collection is written unless the ``Append`` parameter is set to true, in which
case the exported cycle is appended to the existing collection, :cxx:`MFEM`'s
condition on the cycles being verified beforehand so that a violation is
reported as a clean error. See :ref:`Exporting to VTK
<mfem_mgis_pqf_vtk_export>` for details.

Mapping the integration points results onto the nodes
-----------------------------------------------------

The :cxx:`ParaviewExportIntegrationPointResultsAtNodes` post-processing maps
the integration points results onto the nodes of the mesh through the strategy
given by the ``Method`` parameter: ``AveragingAtNodes`` (the default), which
interpolates the results at the nodes of each element, or ``L2Projection``,
which projects them on the nodes of the mesh through a continuous
:math:`L_{2}` projection solved with the linear solver given by the
``LinearSolver`` parameter (default: ``CGSolver``) and driven by the
``LinearSolverParameters`` parameter. The linear solver is generated once, at
the construction of the post-processing, and the projection is updated at each
time step.

This post-processing shares its machinery with the :cxx:`exportToVTK`
function: the functions sharing a name define a unique field and the fields
are defined on a submesh when the materials on which they are defined do not
cover the whole mesh. The failures of its write operations are reported
through the execution context. This post-processing is limited by design to
the quantities provided by the behaviour integrators: gradients,
thermodynamic forces and internal state variables. Arbitrary partial
quadrature functions are exported with the :cxx:`exportToVTK` function, see
:ref:`Exporting to VTK <mfem_mgis_pqf_vtk_export>`.

Missing linear solver
---------------------

The solve step of a non linear evolution problem requires a linear
solver: this is checked at the beginning of the solve step, before the
prediction step and the non linear resolution. The check is performed
through the MGIS error handling: the error is registered in the context
and the resolution is reported as a failure that does not stem from a
convergence issue, through the new :cxx:`convergenceFailure` field of
:cxx:`NonLinearResolutionOutput`. The simulation does not retry such a
time step with sub-stepping: it returns an unrecoverable error. The
:cxx:`NewtonSolver` nonlinear solver also checks that its linear solver
is set, as a defense in depth.

Issues fixed
============

- `Issue 587 <https://github.com/thelfer/mfem-mgis/issues/587>`__: Add rigid bodies built from the boundary of a mesh
- `Issue 582 <https://github.com/thelfer/mfem-mgis/issues/582>`__: Linearize the contact constraint consistently
- `Issue 547 <https://github.com/thelfer/mfem-mgis/issues/547>`__: Add Coulomb friction to the unilateral contact
- `Issue 524 <https://github.com/thelfer/mfem-mgis/issues/524>`__: Add the RigidBodyUnilateralContact constraint
- `Issue 522 <https://github.com/thelfer/mfem-mgis/issues/522>`__: Add the FractureSurface constraint

- `Issue 518 <https://github.com/thelfer/mfem-mgis/issues/518>`__: Add support for multi-point constraints
- `Issue 410 <https://github.com/thelfer/mfem-mgis/issues/410>`__: Add a BehaviourIntegratorIdentifier class for an expressive API
- `Issue 208 <https://github.com/thelfer/mfem-mgis/issues/208>`__: Expose mesh construction helpers, such as mfem::MakeCartesianMesh3D
- `Issue 110 <https://github.com/thelfer/mfem-mgis/issues/110>`__: Create a python interface
