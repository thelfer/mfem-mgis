.. _mfem_mgis_release_notes_1_1:

============================
Release notes of Version 1.1
============================

This version inherits from all the features introduced in:

- Version 1.0.1
- Version 1.0.2
- Version 1.0.3
- :ref:`mfem_mgis_release_notes_1_0_4`

.. contents:: Table of Contents
   :depth: 3
   :local:
   :backlinks: none

Highlights
==========

- `NonLinearEvolutionProblem` are now able to make a prediction of the
  solution, removing major convergence issues when imposed displacements
  are imposed.
- The :math:`\bar{F}` method, or FBar formulation, has been implemented
  for finite strain behaviours to handle nearly incompressible materials.
- The regularization proposed by Faltus et al. in the context of the
  third medium contact has been implemented for plane strain, plane
  stress and tridmensional hypotheses.
- `MGIS`'s contexts now handle gathering computation time information to
  create the performance table instead of the previously used
  `CatchTimeSection`.
- Many methods have been deprecated to have a consistent error handling
  scheme based on `MGIS`'s one. As such, many methods and functions now
  take a `MGIS`'s :cxx:`Context` as their first argument. The deprecated
  methods of :cxx:`AbstractNonLinearEvolutionProblem` have been removed,
  see the known incompatibilities below.
- The name of the materials and boundaries are automatically retrieved
  from |MFEM|'s mesh.
- The convergence criteria of the nonlinear solvers can now be chosen
  through the ``ConvergenceCriterion`` parameter of the solver. The
  element-wise convergence criterion, which relies on reference
  residuals computed from the behaviour integrators, has been
  implemented (see Issue 505). The reference residuals are computed
  from the ``ReferenceThermodynamicForceAmplitude`` parameter of the
  mechanical behaviour integrators, see
  :cxx:`AbstractBehaviourIntegrator::canComputeReferenceElementaryResidualNorm`.
- Support for multi-point constraints has been introduced (see Issue
  518). The first supported constraint, ``ImposedNormalDisplacementConstraint``,
  constrains the normal component of the displacement on a set of
  boundaries, while leaving the tangential component free, which
  reproduces the sliding boundary conditions demonstrated by MFEM
  Example 28. The constraints are enforced by the new
  ``ConstrainedNewtonSolver`` nonlinear solver, which relies on an
  elimination strategy and works in sequential and parallel computations.
  From the user point of view, multi-point constraints are boundary
  conditions, although their internal treatment is totally different: the
  ``addConstraint`` method has been removed and constraints are added with
  the ``addBoundaryCondition`` method, like the boundary conditions. They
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
  ``NonLinearSolverBase``.
- The guards ensuring that a degree of freedom is handled by at most one
  essential boundary condition or by one multi-point constraint have been
  strengthened (see Issue 532): the check, done when a boundary condition
  or a constraint is added to the problem, rejects an essential boundary
  condition sharing degrees of freedom with another essential boundary
  condition or with a multi-point constraint, as well as a multi-point
  constraint sharing degrees of freedom with an essential boundary
  condition. The check being done degree of freedom by degree of freedom,
  two essential boundary conditions prescribing different components of the
  same boundary, and two multi-point constraints on adjacent boundaries
  sharing a corner node, are accepted.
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
  enforced by elimination. The ``SemiSmoothNewton`` method, which solves
  the friction complementarity problem directly, is implemented on two
  dimensional meshes: the treatment of the tangential multipliers of the
  slipping nodes is selected by the ``TangentialMultiplier`` parameter,
  among ``Eliminated`` (the default), where they are eliminated from the
  equilibrium and the saturated friction load is applied as an external
  load coupled with the normal multiplier in the coupled system, and
  ``Prescribed``, where their rows are replaced by Dirichlet rows on the
  multiplier increments whose targets are refreshed from the normal
  multipliers at each Newton iteration; the stick/slip state is resolved
  by the active-set loop, so that the Coulomb bound is satisfied exactly
  at the solution (see Issue 549). The ``Eliminated`` treatment is
  supported by the constraints enforced by Lagrange multipliers and by
  the constraints enforced by elimination, where the normal force
  supporting the friction bound is recovered from the multiplier
  estimate; the ``Prescribed`` treatment requires the Lagrange multipliers
  strategy and is rejected for the constraints enforced by elimination.
  The ``PrimalDualActiveSet`` resolution method is implemented on two
  dimensional meshes for the constraints enforced by Lagrange
  multipliers: the friction state is resolved in two phases, an
  elastic-plastic predictor -- the tangential interface being an elastic
  spring of the ``TangentialStiffness`` stiffness yielding at the Coulomb
  bound, the friction force being the smooth cone of the elastic slip,
  regularized by the ``Regularization`` parameter -- running first as an
  initializer of the friction state, then a primal-dual active-set
  refinement resolving the friction active set with the eliminated
  tangential rows of the sticking nodes and the saturated friction load
  of the slipping nodes. The re-stick of the slipping nodes which have
  come to rest is resolved by an elastic predictor trial run within the
  active-set loop, each node being probed at most once per time step,
  and the staged hold answer converges to the rate-independent static
  limit (see Issues 549 and 551).

Known incompatibilites
======================

- The :cxx:`addConstraint` method of
  :cxx:`AbstractNonLinearEvolutionProblem` has been removed (see Issue
  526): from the user point of view, multi-point constraints are boundary
  conditions, although their internal treatment is totally different.
  Constraints are added with the :cxx:`addBoundaryCondition` method, which
  gains an overload taking a multi-point constraint and an overload taking
  the name and the parameters of the constraint or of the boundary
  condition, the method checking whether the name refers to a multi-point
  constraint or to a boundary condition.
- In previous versions, the failure of Hypre's linear iterative solvers
  were discarded by `MFEM/MGIS`'s Newton solver due to the lack of
  methods to test their convergence in |MFEM|'s version prior to 4.10.
  The parameter `DiscardLinearSolverFailure` can be passed to
  `MFEM/MGIS`'s Newton solver to recover the behavior of previous
  versions.
- The deprecated methods of :cxx:`AbstractNonLinearEvolutionProblem`
  and of its derived classes which did not take a :cxx:`Context` have
  been removed, as well as the deprecated functions :cxx:`getGradient`,
  :cxx:`getThermodynamicForce` and :cxx:`getInternalStateVariable`
  which did not take a :cxx:`Context`. The overloads taking a
  :cxx:`Context` as first argument shall be used instead.
- Partial quadrature spaces are now associated with a location, i.e. a
  material or a boundary (see Issue 466):

  - the :cxx:`getId` method of :cxx:`PartialQuadratureSpace` has been
    removed, the :cxx:`getLocation` method shall be used instead.
  - the constructors of :cxx:`PartialQuadratureSpace` taking a material
    identifier have been removed. A :cxx:`LocationIdentifier`, built
    from a :cxx:`MaterialIdentifier` or a :cxx:`BoundaryIdentifier`,
    shall be given instead, e.g. :cxx:`MaterialIdentifier{.id = m}`.
  - a partial quadrature space defined on a boundary using a finite
    element discretization is now built on the boundary elements of the
    mesh rather than on the submesh of the boundary.
  - :cxx:`LocationIdentifier` is no longer an aggregate and can not be
    assigned anymore.
  - :cxx:`QPDependency::getMaterialIdentifier`,
    :cxx:`PartialQuadratureFunctionsSet::getMaterialIdentifiers` and
    the overload of :cxx:`PartialQuadratureFunctionsSet::get` taking a
    material identifier have been replaced by :cxx:`getLocation`,
    :cxx:`getLocations` and an overload taking a
    :cxx:`LocationIdentifier`.
  - the constructor of :cxx:`QPDependency` taking a material identifier
    now takes a :cxx:`LocationIdentifier`.
  - the static :cxx:`buildQuadratureSpace` methods of the behaviour
    integrators now take :cxx:`attributes::Throwing` as first argument.
  - :cxx:`PartialQuadratureSpace::treatInvalidElementIndex` now takes a
    :cxx:`LocationIdentifier` instead of a material identifier.
  - :cxx:`PartialQuadratureSpace::getLocationName` now returns a
    description of the location, e.g. ``material 'BEAM' (12)``. It
    previously returned the name alone for named materials and
    boundaries. The output of :cxx:`getInformation` has changed
    accordingly.
  - the overloads of :cxx:`updateGridFunction` taking a mesh or a
    submesh have been removed. :cxx:`updateGridFunction` requires a grid
    function whose finite element space is managed by the finite element
    spaces manager of the partial quadrature functions, as the ones
    created by :cxx:`makeGridFunction`.
  - :cxx:`updateL2Projection` now reports an error if a function is
    defined on a material or a boundary which is not part of the mesh of
    the result. Such functions were previously ignored.
  - the :cxx:`setMaterialProperty` and :cxx:`setExternalStateVariable`
    methods of behaviour integrators, called with an evaluator, require
    an evaluator defined on an equivalent partial quadrature space, i.e.
    built on a finite element discretization sharing the same finite
    element spaces manager. Those calls are now collective.
- :cxx:`updateGridFunction` now takes a :cxx:`Context` as first
  argument and returns a boolean (see Issue 475).
- :cxx:`assign_values` now reports an error if both views are not
  defined on the same mesh discretization, even if both discretizations
  are built from the same mesh (see Issue 476). Two problems
  exchanging values must be built on the same mesh discretization, for
  instance by sharing a finite element spaces manager.
- the deprecated functions :cxx:`getMPIrank` and :cxx:`getMPIsize` have
  been removed. :cxx:`getMPIRankForDefaultCommunicator` and
  :cxx:`getMPISizeForDefaultCommunicator` shall be used instead (see
  Issue 474).

New features
============

Prediction of the solution
--------------------------

By default, a nonlinear evolution problem uses the solution at the
beginning of the time step, modified by applying Dirichlet boundary
conditions, as the initial guess of the solution at the end of the time
step, see below for details.

This can be changed by using the :cxx:`setPredictionPolicy`
method, as follows:

.. code-block:: c++

   // use the elastic operator by default
   mechanics.setPredictionPolicy(
      {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});

Available strategies
^^^^^^^^^^^^^^^^^^^^

Default prediction (:cxx:`PredictionStrategy::DEFAULT_PREDICTION`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

By default, a nonlinear evolution problem uses the solution at the
beginning of the time step, modified by applying Dirichlet boundary
conditions, as the initial guess of the solution at the end of the time
step.

.. warning::

   In mechanics, this may lead to very high increments of the deformation
   gradients or the strain in the neighboring elements of boundaries where
   evolving displacements are imposed.
   
Prediction for the state at the beginning of the time step (:cxx:`PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION`)
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

The prediction for the state at the beginning of the time step strategy
determines the increment of the displacement :math:`\Delta\,\mathbb{u}`
by solving the following linear system:

.. math::

   \mathbb{K}\,\cdot\,\Delta\,\mathbb{u} = \ets{\mathbb{F}_{e}}-\bts{\mathbb{F}_{i}}

where:

- :math:`\mathbb{K}_{e}` denotes one of the prediction operator (see below).
- :math:`\bts{\mathbb{F}_{e}}` denotes the external forces at the beginning
  of the time step.
- :math:`\bts{\mathbb{F}_{i}}` denotes the inner forces at the beginning
  of the time step.
- :math:`\Delta\,\mathbb{u}` is submitted to the increment of the
  imposed Dirichlet boundary conditions.

.. note::

   Although the wording explicitly refers to mechanics, this equation
   applies to all physics.

The following prediction operators can be chosen:

- :cxx:`PredictionOperator::ELASTIC`: the elastic operator
- :cxx:`PredictionOperator::SECANT`: the secant operator is typically
  defined by the elastic operator
- :cxx:`PredictionOperator::TANGENT_PREDICTION`: the tangent operator,
  defined by the time-continuous derivative of the thermodynamic force
  with respect to the gradients.
- :cxx:`PredictionOperator::LAST_ITERATE_OPERATOR`: this operator reuses
  the one computed at the last iteration of the previous time step. At
  the first time step, the elastic operator is used.

Prediction based on a behaviour integration with constant gradients (:cxx:`PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION`)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

The :cxx:`CONSTANT_GRADIENTS_INTEGRATION` strategy determines the
increment of the unknown :math:`\Delta\,{u}` by solving the following
linear system:
     
.. math::

   \tilde{\mathbb{K}}\,\cdot\,\Delta\,\mathbb{u} =
   \ets{\mathbb{F}_{e}}-\ets{\tilde{\mathbb{F}}_{i}}
     
where:
     
- :math:`\tilde{\mathbb{K}}` denotes the operator computed at the end of
  the behaviour integration.
- :math:`\bts{\mathbb{F}_{e}}` denotes the external forces at the
  beginning of the time step.
- :math:`\ets{\tilde{\mathbb{F}}_{i}}` denotes an approximation inner
  forces at the end of the time step computed by assuming that the
  gradients are constant over the time (and thus equal to their values at
  the beginning of the time step).
- :math:`\Delta\,\mathbb{u}` is submitted to the increment of the
  imposed Dirichlet boundary conditions.

The behaviour integration allows taking into account:

- the evolution of stress-free strain over the time step (thermal
  expansion, swelling, etc..),
- the viscoplastic relaxation of the stress. This relaxation can be
  discarded by integrating the behaviour with a null time step.

The following operators are available:

- :cxx:`IntegrationOperator::ELASTIC`: the elastic operator,
- :cxx:`IntegrationOperator::SECANT`: the secant operator is typically
  defined by the elastic operator affected by damage,
- :cxx:`IntegrationOperator::TANGENT`: the tangent operator, defined by
  the time-continuous derivative of the thermodynamic force with respect
  to the gradients,
- :cxx:`IntegrationOperator::CONSISTENT_TANGENT`: the consistent
  tangent operator, defined by the derivative of the thermodynamic force
  with respect to the gradients at the end of the time step. See
  :cite:`simo_consistent_1985` for details.

FBar formulation
----------------

 The :math:`\bar{F}` method, or FBar formulation, is implemented following
 :cite:`de_souza_neto_design_1996`. This formulation is designed to handle
 nearly incompressible materials in large strain analysis by using a modified
 deformation gradient :math:`\bar{\underline{F}}` that separates volumetric and
 deviatoric responses.

 The method replaces the standard deformation gradient :math:`\underline{F}`
 with an assumed modified counterpart :math:`\bar{\underline{F}}` in the
 computation of stresses. This modification is based on a multiplicative split
 into volumetric and deviatoric parts:

 .. math::

    \underline{F} = J^{1/3}\, \bar{\underline{F}}

 where :math:`J = \det{\underline{F}}` is the Jacobian of the deformation
 gradient. This formulation effectively avoids locking issues in nearly
 incompressible materials while maintaining accuracy.

 The :math:`\bar{F}` formulation is particularly suited for low-order finite
 elements and is applicable to arbitrary material models. It ensures quadratic
 rates of convergence in Newton-Raphson schemes.

 This formulation is enabled by passing an additional parameter to the
 :cxx:`Mechanics` behaviour integrator, as follows:

 .. code:: c++

   const auto fbar_parameters = mfem_mgis::dict{
       {"Regularization", mfem_mgis::dict{{{"FBar", mfem_mgis::list{}}}}};
   mechanics.addBehaviourIntegrator(ctx, "Mechanics", library,
                                    behaviour, fbar_parameters) | or_die;

Faltus 2026 regularization
---------------------------

 The regularization proposed by Faltus et al. in the context of contact
 mechanics using a third medium is implemented here :cite:`faltus_deformation_2026`. This
 regularization only applies to finite strain behaviours. Currently, this
 regularization is only available for isotropic behaviours.

 This regularization adds a contribution to the standard variational
 operator in finite strain and can be derived from an energy :math:`W`
 which penalizes the difference between the deformation gradient
 :math:`\underline{F}` at a given quadrature point and its value
 :math:`\bar{\underline{F}}` at the centroid of the element:

 .. math::

     W\left(\underline{F}, \bar{\underline{F}}\right) =
     \alpha\,\left(\underline{F}-\bar{\underline{F}}\right)\,\colon\,
     \left(\underline{F}-\bar{\underline{F}}\right)

 where :math:`\alpha` is a penalization coefficient.

 This regularization is enabled by passing an additional parameter to the
 :cxx:`Mechanics` behaviour integrator, as follows:

 .. code:: c++

   const auto faltus_parameters = mfem_mgis::Parameters{
       {"Regularization",
        mfem_mgis::Parameters{
            {"Faltus2026",
             mfem_mgis::Parameters{{{"PenalizationCoefficient", 1e11}}}}}};
   mechanics.addBehaviourIntegrator(ctx, "Mechanics", "ThirdMedium", library,
                                    behaviour2, faltus_parameters) | or_die;

The :cxx:`info` function
------------------------

The :cxx:`info` function allows displaying information about an object
in an output stream.


Retrieving information on a finite element discretization
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Example of usage
""""""""""""""""

.. code:: c++

   const auto& fed = problem.getFiniteElementDiscretization();
   const auto success = mfem_mgis::info(ctx, fed);

Retrieving information on a partial quadrature space
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`PartialQuadratureSpaceInformation` structure contains some
relevant information about a partial quadrature space:

- the identifier and a description of the underlying material or
  boundary, including its name, if defined,
- the total number of elements,
- the total number of integration points,
- the number of elements points per geometric type.
- the number of quadrature points per geometric type.

This structure is created by:

- :cxx:`getLocalInformation`, which returns the information relative to
  the current process.
- :cxx:`getInformation`, which returns the information gathered from all
  processes.

The :cxx:`PartialQuadratureSpaceInformation` structure can be printed to
an output stream using the :cxx:`info` function.

Example of usage
""""""""""""""""

.. code:: c++

   const auto& qspace =
      problem.getBehaviourIntegrator(1).getPartialQuadratureSpace();
   const auto success = mfem_mgis::info(ctx, std::cout, qspace);

Evaluators of quantities at integration points
----------------------------------------------

Overview
^^^^^^^^

The :cxx:`setMaterialProperty` and :cxx:`setExternalStateVariable` methods of behaviour integrators
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^


Resolution of dependencies of a nonlinear evolution problem using another
-------------------------------------------------------------------------

The :cxx:`resolveBehaviourIntegratorsDependencies` function resolves the
material properties and external state variables of the behaviour
integrators of a nonlinear evolution problem using the gradients,
thermodynamic forces and internal state variables of another one.

Both problems must exchange data defined on equivalent partial
quadrature spaces. Hence, the finite element discretizations of both
problems must share the same finite element spaces manager, i.e. the
finite element discretization of one problem must be built from the
finite element spaces manager of the other.

The :cxx:`Simulation` class
---------------------------

Physical system, coupling schemes and models
--------------------------------------------

Line-search-like handling of behaviour integration failures
-----------------------------------------------------------

Profiling Toolkit
-----------------

Timers are now accessible by MGIS contexts, offering greater flexibility:

- Eliminates the need for a single global object
- Allows multiple contexts and the ability to distinguish different parts of the code managed through separate objects
- Prevents potential negative interactions with other code using the same timer type.

Example of usage:

.. code:: c++

    CatchTimeSection(ctx, "Class::FunctionName");

Refactoring of submesh and finite element space creation
--------------------------------------------------------

The creation of submeshes and associated finite element spaces has been refactored to be handled through the :cxx:`MeshDiscretization` and :cxx:`FiniteElementSpacesManager` classes. This refactoring introduces the following new classes:

- :cxx:`MeshDiscretization`: A fundamental class that handles the lifetime of meshes and provides utilities for managing mesh-related operations, including submesh creation based on material or boundary identifiers.
- :cxx:`FiniteElementDiscretization`: Extends :cxx:`MeshDiscretization` to handle the lifetime of finite element collections and spaces, providing a high-level interface for creating and managing finite element spaces.
- :cxx:`FiniteElementSpacesManager`: Manages similar finite element spaces (siblings) that share the same mesh and finite element collection but may have different vectorial dimensions, with automatic reuse of existing spaces.

This refactoring improves code organization, reduces duplication, and provides a more consistent and flexible API for working with submeshes and finite element spaces.

Partial quadrature functions defined on another mesh
----------------------------------------------------

A partial quadrature function can be updated from a grid function
defined on another mesh of the same discretization, i.e. the whole
mesh, a submesh of materials or a submesh of boundaries (see Issue
466). The correspondence between the elements of both meshes is given
by :cxx:`MeshDiscretization::getElementsMapping`.

A partial quadrature space defined on a boundary can be built on the
boundary elements of the whole mesh or of a submesh of materials.
Boundary elements oriented differently in a submesh of materials and
in the whole mesh are refused.

The values of a partial quadrature function can be copied by
:cxx:`assign_values` into a function defined on the same location of
another mesh of the same discretization. The values are then copied
element by element, and the call is collective in parallel (see Issue
476).

Search of the behaviour integrator providing a quantity
-------------------------------------------------------

The functions :cxx:`hasGradientProvider`,
:cxx:`hasThermodynamicForceProvider` and
:cxx:`hasInternalStateVariableProvider` search, among the behaviour
integrators defined on a given location, the one providing a given
quantity. The ``ParaviewExportIntegrationPointResultsAtNodes``
post-processing relies on them, so that a result can be exported on a
material carrying several behaviour integrators.

MPI utilities
-------------

The :cxx:`isMPIMainProcess`, :cxx:`getMPIRank` and :cxx:`getMPISize`
functions return the information for a given communicator or for the
communicator of a mesh discretization. The
:cxx:`isMPIMainProcessForDefaultCommunicator`,
:cxx:`getMPIRankForDefaultCommunicator` and
:cxx:`getMPISizeForDefaultCommunicator` functions use the default
communicator.

The collective :cxx:`synchronize` function gathers the error messages of
an execution context on all the processes of a communicator or of a mesh
discretization. It does nothing for a sequential mesh discretization.
A message shared by all the processes having one is kept unchanged.
Otherwise, each message is preceded by the rank of its process:

.. code-block:: text

   - Error on rank 1: <error message>
   - Error on rank 3: <error message>

Messages with several lines are preceded by a ``# Error on rank r`` title.

Convergence criteria of the nonlinear solvers
---------------------------------------------

The convergence check of the nonlinear solvers has been refactored to
handle pluggable convergence criteria deriving from
:cxx:`AbstractNonLinearSolverConvergenceCriterion`. The criteria are
built by the :cxx:`NonLinearSolverConvergenceCriterionFactory` and are
selected through the ``ConvergenceCriterion`` parameter of
:cxx:`setSolverParameters`. When no criterion is configured through this
parameter or through the ``ConvergenceCriteria`` parameter, a default
:cxx:`L2ConvergenceCriterion` is built from the relative and absolute
tolerance parameters of the solver, which are forwarded to this
criterion by the subsequent calls, so that the behaviour of the previous
versions is kept: the iterations are pursued while the L2 norm of the
residual exceeds the greater between the product of the relative
tolerance by the norm of the reference residual and the absolute
tolerance. The relative and absolute tolerance parameters are mutually
exclusive with the ``ConvergenceCriterion`` and ``ConvergenceCriteria``
parameters, as criteria carry their own tolerances.

Several convergence criteria can be set at the same time through the
``ConvergenceCriteria`` parameter, which accepts a list of criteria.
The nonlinear solver converges when all of them are satisfied. This
parameter is mutually exclusive with ``ConvergenceCriterion`` (see
Issue 512):

.. code:: c++

   problem.setSolverParameters(
       ctx, {{"MaximumNumberOfIterations", 50},
             {"ConvergenceCriteria",
              mfem_mgis::list{
                  mfem_mgis::dict{{"L2",
                                   mfem_mgis::dict{{"RelativeTolerance",
                                                   1e-8}}}},
                  mfem_mgis::dict{{"ElementaryResidual",
                                   mfem_mgis::dict{{"RelativeTolerance",
                                                   1e-8}}}}}}}}) |
       or_die;

The following criteria are available:

- :cxx:`L2ConvergenceCriterion`, which is registered as ``L2``,
  implements the default check,
- :cxx:`ElementaryResidualConvergenceCriterion`, which is registered as
  ``ElementaryResidual``, implements the element-wise convergence criterion
  described below.

Element-wise convergence criterion
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

At each nonlinear iteration, the residual :math:`r` is restricted to
each element :math:`e` owned by the current process and the criterion
is satisfied when

.. math::

   \forall e,\quad
   \Vert r|_e \Vert_2 \le \max\left(\eta_{\mathrm{rel}}\,R_e,\,
   \eta_{\mathrm{abs}}\right)

where :math:`\Vert r|_e \Vert_2` is the Euclidean norm of the
restriction of the residual to the degrees of freedom of the element
:math:`e`, :math:`\eta_{\mathrm{rel}}` and :math:`\eta_{\mathrm{abs}}`
are respectively the relative and the absolute tolerances and
:math:`R_e` is the reference residual associated with the element
:math:`e`. Unlike the L2 norm of the residual, which can be satisfied
while the residual is large in a few elements, this criterion ensures
that the residual is small enough in every element of the mesh.

The reference residual :math:`R_e` is computed from the behaviour
integrators of the mesh: only the behaviour integrators that are able
to compute the reference elementary residual norm, which requires the
``ReferenceThermodynamicForceAmplitude`` parameter to be set, are
taken into account. This parameter must be a dictionary with a unique
entry, whose value holds either the ``Value`` key, associated with a
positive value that can only be used if the behaviour declares a unique
thermodynamic force, or the ``Values`` key, associated with a
dictionary mapping the name of some thermodynamic forces declared by
the behaviour to their reference amplitude. These two keys are mutually
exclusive, no unknown thermodynamic force is accepted and the
``Values`` dictionary must contain at least one entry. The
thermodynamic forces whose reference amplitude is not provided do not
contribute to the reference elementary residual norm, and the elements
whose material has no behaviour integrator able to compute the
reference elementary residual norm are not tested. An error is reported
if no element is tested, so that the criterion is never vacuously
satisfied. For each
thermodynamic force component, a reference load family is defined by
setting this component to the reference thermodynamic force amplitude
associated with the thermodynamic force it belongs to and the other
components to zero at the integration points of the element. The norms
of the inner forces generated by the members of the family are summed
over all the components and all the behaviour integrators able to
compute the reference elementary residual norm. This criterion ignores
the global reference residual norm set by the non linear evolution
problem, i.e. the norm of the residual evaluated at the predicted
state.

The criterion is enabled by passing the following parameters to
:cxx:`setSolverParameters`:

.. code:: c++

   problem.setSolverParameters(
       ctx, {{"MaximumNumberOfIterations", 50},
             {"ConvergenceCriterion",
              mfem_mgis::Parameters{{"ElementaryResidual",
                                     mfem_mgis::Parameters{{"RelativeTolerance",
                                                            1e-8}}}}}}) |
       or_die;

See :ref:`mfem_mgis_nonlinear_algorithms` for details.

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
                ctx, problem.getFiniteElementDiscretization(),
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
node, which form a single block of constraints. In parallel computations,
this block is not processor-local, so the constraint provides a coarse row
through which the :cxx:`ConstrainedNewtonSolver` nonlinear solver ties
together, with a coarse stage, the normal displacements at the reference
nodes of the different processes.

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
- Issue 512: Allow to set several convergence criteria to a non linear
  solver
- Issue 505: Element-wise convergence criteria
- Issue 491: Simulation: the message of a failed time step describes
  its first sub-step
- Issue 482: MPI functions on a MeshDiscretization and
  updateGridFunction with no function
- Issue 477: synchronize `Context` to merge error messages on MPI
  processes
- Issue 476: Fix :cxx:`assign_values`
- Issue 475: Error handling in :cxx:`updateGridFunction`
- Issue 474: Add function :cxx:`isMPIRootProcess` and remove tests
  :cxx:`getMPIrank() == 0`
- Issue 466: Refactor partial quadrature space to better support spaces
  on boundaries
- Issue 429: ex1 and ex3 sources shall only live in mm
- Issue 427: satoh, rve and mox examples are duplicates from mm-examples
- Issue 404: Remove deprecated methods of `AbstractNonLinearEvolutionProblem`
- Issue 292: Remove deprecated usage of `getMaterial` in
  `ParaviewExportIntegrationPointResultsAtNodesBase::getPartialQuadratureFunctionViews`
  and `ParaviewExportIntegrationPointResultsAtNodesBase::getResultDescription`
- Issue 290: Add support for partial quadratures spaces on boundaries
- Issue 288: ￼master doesnt build without MPI
- Issue 286: updateGridFunction dilutes interface values when the
  functions do not cover all the materials of the mesh
- Issue 284: NonLinearModel does not export the initial state
- Issue 281:￼ Nodal export of integration point results uses the node
  index as an integration point index
- Issue 279: ParaviewExportResults silently ignores unknown parameters
- Issue 277: NonLinearModel calls the deprecated solve and loses the
  caller's context
- Issue 275: UniformHeatSourceBoundaryCondition: only the last
  integration point contributes to the residual ￼
- Issue 273: Fix forgotten change while parallel execution bug in
  behaviour integration ￼
- Issue 270: FirstIterationConvergenceCriterion never triggers coupling
  iterations + wrong post-processing time
- Issue 268: Parallel execution bug in behaviour integration
- Issue 264: Installation from the doc fails on a fresh setup
- Issue 262: Refactor creation of submeshes and associated finite
  element spaces to handle it through MeshDiscretization and
  FiniteElementSpacesManager enhancement ￼
- Issue 260: Refactor commented examples documentation
- Issue 257: Allow NewtonSolver to discard linear solver failures
- Issue 254: Missing parameter option for GMRESSolver
- Issue 253: Incomplete linear solver convergence checks in
  NonLinearEvolutionProblemImplementation.cxx and NewtonSolver.cxx
- Issue 248: Improve `PartialQuadratureFunction` interface
- Issue 245: Check the size of the unknown when defining bricks
- Issue 240: Small bug in `LinearSolverFactory.cxx`
- Issue 237: [cmake] Add a build-tests target
- Issue 218: [performance] synchronize success of the setup methods at a
  higher level to minimize collective communications enhancement
- Issue 213: ￼ Add a simple way to resolve dependencies (material
  properties, external state variables) of a :cxx:`NonLinearEvolutionProblem`
  using the gradients, thermodynamic forces and internal state variables
  of another one.
- Issue 211: Add coupling schemes and models
- Issue 209: Introduce the :cxx:`Simulation` class￼
- Issue 206: Line-search-like handling of behaviour integration failures
- Issue 200: automatically assign materials and boundaries's names from
  |mfem|'s attributes ￼
- Issue 198: Add the ability to define multiple behaviour integrators on
  the same material
- Issue 193: Add support for other types of search operators for
  computing a prediction of the solution at the end of the time step
  enhancement
- Issue 192: Take external forces into account when computing the
  prediction of the solution
- Issue 188: retrieve information about a quadrature space
- Issue 149: work on the prediction of the solution
