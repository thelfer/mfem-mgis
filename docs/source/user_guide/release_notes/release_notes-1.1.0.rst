.. _mfem_mgis_release_notes_1_1:

==============================
Release notes of Version 1.1.0
==============================

Version 1.1.0 has been released on December 16, 2026.
It is meant to work with:

- Version 5.2 of the `TFEL`'s project,
- Version 3.2 of the `MGIS`'s project.

It has been tested with |MFEM| 4.10.

Documentation
=============

Doxygen documentation
---------------------

The `doxygen` documentation is available on `this page <https://thelfer.github.io/mfem-mgis-doxygen/index.html>`_.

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
  stress and tridimensional hypotheses.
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
- The :cxx:`Simulation` class handles the time stepping of a physical
  system made of several models (nonlinear evolution problems,
  point-wise models) coupled by a coupling scheme.
- Partial quadrature spaces can be defined on boundaries and partial
  quadrature functions can be exchanged between the whole mesh and the
  submeshes of materials or boundaries.
- The convergence criteria of the nonlinear solvers can now be chosen
  through the ``ConvergenceCriterion`` parameter of the solver. The
  element-wise convergence criterion, which relies on reference
  residuals computed from the behaviour integrators, has been
  implemented (see `Issue 505 <https://github.com/thelfer/mfem-mgis/issues/505>`__). The reference residuals are computed
  from the ``ReferenceThermodynamicForceAmplitude`` parameter of the
  mechanical behaviour integrators, see
  :cxx:`AbstractBehaviourIntegrator::canComputeReferenceElementaryResidualNorm`.

Known incompatibilities
=======================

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
  material or a boundary (see `Issue 466 <https://github.com/thelfer/mfem-mgis/issues/466>`__):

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
  argument and returns a boolean (see `Issue 475 <https://github.com/thelfer/mfem-mgis/issues/475>`__).
- :cxx:`assign_values` now reports an error if both views are not
  defined on the same mesh discretization, even if both discretizations
  are built from the same mesh (see `Issue 476 <https://github.com/thelfer/mfem-mgis/issues/476>`__). Two problems
  exchanging values must be built on the same mesh discretization, for
  instance by sharing a finite element spaces manager.
- the deprecated functions :cxx:`getMPIrank` and :cxx:`getMPIsize` have
  been removed. :cxx:`getMPIRankForDefaultCommunicator` and
  :cxx:`getMPISizeForDefaultCommunicator` shall be used instead (see
  `Issue 474 <https://github.com/thelfer/mfem-mgis/issues/474>`__).
- partial quadrature spaces are now handled by value: copies share the
  same data and compare equal (see `Issue 488 <https://github.com/thelfer/mfem-mgis/issues/488>`__). Constructors and
  functions taking a :cxx:`std::shared_ptr<const PartialQuadratureSpace>`
  now take a :cxx:`const PartialQuadratureSpace&`, the
  :cxx:`buildQuadratureSpace` methods of the behaviour integrators
  return a :cxx:`PartialQuadratureSpace` and
  :cxx:`getPartialQuadratureSpacePointer` has been replaced by
  :cxx:`getPartialQuadratureSpace`. Partial quadrature function views
  can no longer be default constructed nor assigned.
- :cxx:`AbstractNonLinearEvolutionProblem::getFiniteElementDiscretizationPointer`
  has been removed and
  :cxx:`AbstractNonLinearEvolutionProblem::getFiniteElementDiscretization`
  now returns the finite element discretization by value (see `Issue 490 <https://github.com/thelfer/mfem-mgis/issues/490>`__).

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

An evaluator, deriving from :cxx:`AbstractQPEvaluator`, computes the
values of a quantity at the integration points of a partial quadrature
space, at a given time step stage. The following evaluators are
available:

- :cxx:`UniformConstantScalarQPEvaluator`: a uniform and constant value,
- :cxx:`UniformScalarQPEvaluator`: a uniform value given by a function
  of time,
- :cxx:`StandardQPEvaluator`: values given by a function returning a
  partial quadrature function or a view to an existing one,
- the evaluators returned by :cxx:`makeGradientEvaluator`,
  :cxx:`makeThermodynamicForceEvaluator` and
  :cxx:`makeInternalStateVariableEvaluator`, which return the values of
  a gradient, a thermodynamic force or an internal state variable of a
  material.

The :cxx:`setMaterialProperty` and :cxx:`setExternalStateVariable` methods of behaviour integrators
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`setMaterialProperty` and :cxx:`setExternalStateVariable`
methods of behaviour integrators accept an evaluator. The evaluator is
called at each time step to update the material property or the
external state variable. The evaluator must be defined on a partial
quadrature space equivalent to the one of the behaviour integrator, i.e.
built on a finite element discretization sharing the same finite
element spaces manager. Those calls are collective.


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

The :cxx:`Simulation` class computes the evolution of a physical system
over several temporal sequences defined by the user. It manages the
time steps within each temporal sequence, using:

- a time increment computer, which computes the time increment of the
  next time step,
- a time step validator, which validates a time step after the
  convergence of the coupling scheme of the physical system,
- a convergence failure handler, which proposes a new time increment in
  case of divergence, allowing sub-stepping.

It also calls user-defined initialization tasks and the post-processings
of the physical system. The numbers of iterations of the linear solvers
are reported in the output of the simulation (see `Issue 335 <https://github.com/thelfer/mfem-mgis/issues/335>`__).

See :ref:`simulation_class_overview` for details.

Physical system, coupling schemes and models
--------------------------------------------

A :cxx:`PhysicalSystem` gathers the information required to describe
the evolution of a physical system over a time step: a set of models,
deriving from :cxx:`AbstractModel`, and a coupling scheme, deriving from
:cxx:`AbstractCouplingScheme`, which defines how the models are called.

The following models are available:

- :cxx:`NonLinearModel`, which wraps a nonlinear evolution problem,
- :cxx:`PointWiseModel`, which integrates a model, e.g. a model
  generated by |MFront|, at each integration point (see `Issue 155 <https://github.com/thelfer/mfem-mgis/issues/155>`__).

The following coupling schemes are available:

- :cxx:`LoopCouplingScheme`, which calls all the coupling items a fixed
  number of times,
- :cxx:`IterativeCouplingScheme`, which calls all the coupling items
  until all its convergence criteria are satisfied. The
  :cxx:`FirstIterationConvergenceCriterion` checks that every coupling
  item, including those of nested coupling schemes, converged at the
  first iteration.

When a unique model is given, a default coupling scheme which calls this
model once per time step is used.

Nonlinear solvers
-----------------

The nonlinear solvers now derive from :cxx:`AbstractNonLinearSolver`
and are built by the :cxx:`NonLinearSolverFactory`. The nonlinear solver
used by a nonlinear evolution problem can be selected through the
``NonLinearSolver`` parameter (see `Issue 294 <https://github.com/thelfer/mfem-mgis/issues/294>`__). The ``Newton`` solver is
used by default.

Line-search-like handling of behaviour integration failures
-----------------------------------------------------------

A behaviour integration may fail because the current estimate of the
increment of the gradients is too large, which can happen during the
equilibrium iterations. Such failures are reported by the
:cxx:`ExitStatus::recoverableError` status.

In this case, the Newton solver keeps the current direction of the
correction but divides its amplitude by two, until the behaviour
integration succeeds or the maximum number of iterations is reached
(see `Issue 206 <https://github.com/thelfer/mfem-mgis/issues/206>`__).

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
mesh, a submesh of materials or a submesh of boundaries (see `Issue 466 <https://github.com/thelfer/mfem-mgis/issues/466>`__). The correspondence between the elements of both meshes is given
by :cxx:`MeshDiscretization::getElementsMapping`.

A partial quadrature space defined on a boundary can be built on the
boundary elements of the whole mesh or of a submesh of materials.
Boundary elements oriented differently in a submesh of materials and
in the whole mesh are refused.

The values of a partial quadrature function can be copied by
:cxx:`assign_values` into a function defined on the same location of
another mesh of the same discretization. The values are then copied
element by element, and the call is collective in parallel (see `Issue 476 <https://github.com/thelfer/mfem-mgis/issues/476>`__).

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

Curves post-processings
-----------------------

The :cxx:`PointsSetCurvesPostProcessing` post-processing exports the
values of grid functions along sets of points, such as lines, defined
in the mesh discretization through the ``Points`` and ``PointsSets``
parameters. The values are interpolated using |MFEM|'s interface to the
`gslib` library (see `Issue 250 <https://github.com/thelfer/mfem-mgis/issues/250>`__). The points are only searched once
(see `Issue 454 <https://github.com/thelfer/mfem-mgis/issues/454>`__).

Export of high-order results
----------------------------

The ``ParaviewExportResults`` and
``ParaviewExportIntegrationPointResultsAtNodes`` post-processings accept
the ``HighOrderOutput`` boolean parameter, to export the results using
high-order elements (see `Issue 507 <https://github.com/thelfer/mfem-mgis/issues/507>`__).

Post-processings with several behaviour integrators per material
----------------------------------------------------------------

The resultant of the inner forces on a boundary, the mean thermodynamic
forces and the stored and dissipated energies now sum the contributions
of all the behaviour integrators defined on a material (see `Issue 452 <https://github.com/thelfer/mfem-mgis/issues/452>`__).

Ordering of the degrees of freedom
----------------------------------

The ``FiniteElementSpaceOrdering`` parameter allows ordering the degrees
of freedom by vector dimension (``byVDIM``) instead of by nodes
(``byNODES``, the default). The ``Elasticity`` strategy of the
``HypreBoomerAMG`` preconditioner requires ``byVDIM`` (see `Issue 471 <https://github.com/thelfer/mfem-mgis/issues/471>`__).

Linear solvers
--------------

- The ``StrongThreshold`` parameter of the ``HypreBoomerAMG``
  preconditioner has been added (see `Issue 495 <https://github.com/thelfer/mfem-mgis/issues/495>`__). For elasticity
  problems, a large value, such as 0.9, is often better.
- The system options of the ``HypreBoomerAMG`` preconditioner are now
  taken into account (see `Issue 460 <https://github.com/thelfer/mfem-mgis/issues/460>`__).
- The ``MUMPSSolver`` warns, on the main MPI process, when it is used
  with more than one MPI process and ``OMP_NUM_THREADS`` greater than 1,
  because this configuration may lead to an oversubscription of the
  computational resources (see `Issue 506 <https://github.com/thelfer/mfem-mgis/issues/506>`__).

Validation of parameters
------------------------

The :cxx:`ParametersValidator` class eases the parsing and the
validation of parameters (see `Issue 293 <https://github.com/thelfer/mfem-mgis/issues/293>`__). Unknown parameters are now
reported on the main entry points instead of being silently ignored
(see `Issue 380 <https://github.com/thelfer/mfem-mgis/issues/380>`__).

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
`Issue 512 <https://github.com/thelfer/mfem-mgis/issues/512>`__):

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

Additional convergence criteria
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Some use cases require a deeper access to the state of the nonlinear
solver than the residual, e.g. to manipulate the parameters of the
problem until a target is achieved during the resolution. Additional
convergence criteria, deriving from
:cxx:`AbstractNonLinearSolverConvergenceCriterion`, can be registered
on the nonlinear solver of a problem using
:cxx:`AbstractNonLinearEvolutionProblem::addAdditionalConvergenceCriterion`
(see `Issue 268 <https://github.com/thelfer/mfem-mgis/issues/268>`__):

.. code:: c++

   problem.addAdditionalConvergenceCriterion(
       ctx, std::make_shared<MyCriterion>()) |
       or_die;

They are checked in addition to the configured criteria: the nonlinear
solver converges when all of them are satisfied. Besides the
:cxx:`isSatisfied` method, called at each iteration, a criterion may
override the :cxx:`prepareStep` and :cxx:`afterPrediction` hooks,
called respectively before and after the prediction of the solution.
Those criteria are not supported when the nonlinear solver is provided
by `PETSc`.

Issues fixed
============

- `Issue 512 <https://github.com/thelfer/mfem-mgis/issues/512>`__: Allow to set several convergence criteria to a non linear
  solver
- `Issue 511 <https://github.com/thelfer/mfem-mgis/issues/511>`__: Potential null-pointer dereference of `this->solver` in
  `computePrediction` when PETSc is used
- `Issue 507 <https://github.com/thelfer/mfem-mgis/issues/507>`__: Exporting higher order results
- `Issue 506 <https://github.com/thelfer/mfem-mgis/issues/506>`__: Add a warning when using the MUMPS solver with more than
  one MPI process and `OMP_NUM_THREADS` is greater than 1
- `Issue 505 <https://github.com/thelfer/mfem-mgis/issues/505>`__: Element-wise convergence criteria
- `Issue 503 <https://github.com/thelfer/mfem-mgis/issues/503>`__: Add correction to HypreILU fix
- `Issue 501 <https://github.com/thelfer/mfem-mgis/issues/501>`__: HypreILU preconditioner doesn't retain parameters
- `Issue 498 <https://github.com/thelfer/mfem-mgis/issues/498>`__: `LAST_ITERATE_OPERATOR` is identical to `ELASTIC`
- `Issue 495 <https://github.com/thelfer/mfem-mgis/issues/495>`__: Add `StrongThreshold` option to BoomerAMG preconditioner
- `Issue 494 <https://github.com/thelfer/mfem-mgis/issues/494>`__: Inconsistent iterative solver convergence checking in
  `L2Projection.cxx`
- `Issue 491 <https://github.com/thelfer/mfem-mgis/issues/491>`__: Simulation: the message of a failed time step describes
  its first sub-step
- `Issue 490 <https://github.com/thelfer/mfem-mgis/issues/490>`__: Remove
  `AbstractNonLinearEvolutionProblem::getFiniteElementDiscretizationPointer`
- `Issue 488 <https://github.com/thelfer/mfem-mgis/issues/488>`__: Handle partial quadrature spaces by value rather than using
  shared pointers
- `Issue 486 <https://github.com/thelfer/mfem-mgis/issues/486>`__: Memoize the results of `areEquivalent` in the finite
  element discretization
- `Issue 482 <https://github.com/thelfer/mfem-mgis/issues/482>`__: MPI functions on a MeshDiscretization and
  updateGridFunction with no function
- `Issue 478 <https://github.com/thelfer/mfem-mgis/issues/478>`__: Memoize the results of `getElementsMapping`
- `Issue 477 <https://github.com/thelfer/mfem-mgis/issues/477>`__: synchronize `Context` to merge error messages on MPI
  processes
- `Issue 476 <https://github.com/thelfer/mfem-mgis/issues/476>`__: Fix :cxx:`assign_values`
- `Issue 475 <https://github.com/thelfer/mfem-mgis/issues/475>`__: Error handling in :cxx:`updateGridFunction`
- `Issue 474 <https://github.com/thelfer/mfem-mgis/issues/474>`__: Add function :cxx:`isMPIRootProcess` and remove tests
  :cxx:`getMPIrank() == 0`
- `Issue 471 <https://github.com/thelfer/mfem-mgis/issues/471>`__: Allow ordering the degrees of freedom by vector dimension
  (`byVDIM`)
- `Issue 469 <https://github.com/thelfer/mfem-mgis/issues/469>`__: Prediction: the reference residual norm includes the
  essential dofs
- `Issue 467 <https://github.com/thelfer/mfem-mgis/issues/467>`__: Prediction: wrong imposed values with an iterative linear
  solver
- `Issue 466 <https://github.com/thelfer/mfem-mgis/issues/466>`__: Refactor partial quadrature space to better support spaces
  on boundaries
- `Issue 463 <https://github.com/thelfer/mfem-mgis/issues/463>`__: `run()` called again: initialization tasks and initial
  post-processings re-executed at each call
- `Issue 462 <https://github.com/thelfer/mfem-mgis/issues/462>`__: `Simulation` built on a problem implementation: `setup`
  never called, loading never applied
- `Issue 460 <https://github.com/thelfer/mfem-mgis/issues/460>`__: BoomerAMG system options have no effect on mfem-mgis spaces
- `Issue 458 <https://github.com/thelfer/mfem-mgis/issues/458>`__: Missing checks on behaviours and projected functions
- `Issue 456 <https://github.com/thelfer/mfem-mgis/issues/456>`__: Coupling schemes: an element that fails on a single rank
  makes that rank exit while the others call the following elements
- `Issue 454 <https://github.com/thelfer/mfem-mgis/issues/454>`__: The GSLIB interpolator searches the points again at each
  call
- `Issue 452 <https://github.com/thelfer/mfem-mgis/issues/452>`__: Post-processings only consider the first behaviour
  integrator of a material
- `Issue 450 <https://github.com/thelfer/mfem-mgis/issues/450>`__: Curve post-processings change the integration rules of the
  computational mesh
- `Issue 445 <https://github.com/thelfer/mfem-mgis/issues/445>`__: Simulation aborts at the last time step when
  `BalanceTimeIncrement` is false
- `Issue 444 <https://github.com/thelfer/mfem-mgis/issues/444>`__: A failed hypre Krylov solver makes the next hypre solver
  abort
- `Issue 443 <https://github.com/thelfer/mfem-mgis/issues/443>`__: Periodic problem: the corner detection threshold depends on
  the unit of the mesh
- `Issue 442 <https://github.com/thelfer/mfem-mgis/issues/442>`__: `computeStressInGlobalFrame` returns zeros for orthotropic
  materials
- `Issue 440 <https://github.com/thelfer/mfem-mgis/issues/440>`__: In parallel, the resultant force on a boundary depends on
  the partitioning
- `Issue 433 <https://github.com/thelfer/mfem-mgis/issues/433>`__: Fix crashes, undefined behaviour and inverted conditions
- `Issue 431 <https://github.com/thelfer/mfem-mgis/issues/431>`__: CI ignores doxygen warnings
- `Issue 429 <https://github.com/thelfer/mfem-mgis/issues/429>`__: ex1 and ex3 sources shall only live in mm
- `Issue 427 <https://github.com/thelfer/mfem-mgis/issues/427>`__: satoh, rve and mox examples are duplicates from mm-examples
- `Issue 424 <https://github.com/thelfer/mfem-mgis/issues/424>`__: Documentation of MM-examples is outdated
- `Issue 421 <https://github.com/thelfer/mfem-mgis/issues/421>`__: `initialize` does not initialize hypre
- `Issue 420 <https://github.com/thelfer/mfem-mgis/issues/420>`__: Follow-up of PR 417
- `Issue 418 <https://github.com/thelfer/mfem-mgis/issues/418>`__: `solve` does not report why it failed
- `Issue 416 <https://github.com/thelfer/mfem-mgis/issues/416>`__: ex2 is computed in small strain and its test checks
  nothing
- `Issue 414 <https://github.com/thelfer/mfem-mgis/issues/414>`__: ex1 uses deprecated stuff
- `Issue 412 <https://github.com/thelfer/mfem-mgis/issues/412>`__: `mfem_mgis::abort` loses the pending output
- `Issue 409 <https://github.com/thelfer/mfem-mgis/issues/409>`__: ex1 never checks its results
- `Issue 407 <https://github.com/thelfer/mfem-mgis/issues/407>`__: Spack install guide is outdated
- `Issue 405 <https://github.com/thelfer/mfem-mgis/issues/405>`__: CI could be faster
- `Issue 404 <https://github.com/thelfer/mfem-mgis/issues/404>`__: Remove deprecated methods of `AbstractNonLinearEvolutionProblem`
- `Issue 401 <https://github.com/thelfer/mfem-mgis/issues/401>`__: Add `debug` build to CI
- `Issue 399 <https://github.com/thelfer/mfem-mgis/issues/399>`__: CI: use spack-packages develop and the mfem-mgis recipe
- `Issue 396 <https://github.com/thelfer/mfem-mgis/issues/396>`__: HypreBoomerAMG `Elasticity` strategy aborts with MFEM 4.10
- `Issue 395 <https://github.com/thelfer/mfem-mgis/issues/395>`__: Various fixes - I
- `Issue 393 <https://github.com/thelfer/mfem-mgis/issues/393>`__: Build without MPI fails
- `Issue 390 <https://github.com/thelfer/mfem-mgis/issues/390>`__: CI: remove unused steps
- `Issue 388 <https://github.com/thelfer/mfem-mgis/issues/388>`__: CI: bump spack to 1.2.2
- `Issue 385 <https://github.com/thelfer/mfem-mgis/issues/385>`__: CI: doxygen rebuilds all dependencies and outdated runs
  are not cancelled
- `Issue 383 <https://github.com/thelfer/mfem-mgis/issues/383>`__: Some tests cannot fail
- `Issue 382 <https://github.com/thelfer/mfem-mgis/issues/382>`__: Various fixes
- `Issue 380 <https://github.com/thelfer/mfem-mgis/issues/380>`__: Unknown parameters silently ignored on the main entry
  points
- `Issue 379 <https://github.com/thelfer/mfem-mgis/issues/379>`__: `addBehaviourIntegrator(ctx, ...)` calls two throwing
  helpers from a `noexcept` function
- `Issue 377 <https://github.com/thelfer/mfem-mgis/issues/377>`__: `UseMultiMaterialNonLinearIntegrator = false` is ignored
- `Issue 375 <https://github.com/thelfer/mfem-mgis/issues/375>`__: `solve(ctx, ...)` calls the deprecated overload of `setup`,
  which throws; `setup` executed several times per solve
- `Issue 374 <https://github.com/thelfer/mfem-mgis/issues/374>`__: Residual lambda testing the Jacobian predicate: empty
  unknowns vector for the Faltus integrator
- `Issue 373 <https://github.com/thelfer/mfem-mgis/issues/373>`__: Construction of a `std::span<const real, N>` without
  checking the data size
- `Issue 370 <https://github.com/thelfer/mfem-mgis/issues/370>`__: Default size `max()` in the quadrature function views:
  `getStoredEnergy` and `getDissipatedEnergy` always fail
- `Issue 368 <https://github.com/thelfer/mfem-mgis/issues/368>`__: Uniform external variables and properties: the size is
  compared to that of all the variables
- `Issue 366 <https://github.com/thelfer/mfem-mgis/issues/366>`__: No check of the hypothesis or of the kinematics of a
  behaviour supplied to an integrator
- `Issue 362 <https://github.com/thelfer/mfem-mgis/issues/362>`__: Out-of-line members of the public API not exported with the
  default visibility
- `Issue 360 <https://github.com/thelfer/mfem-mgis/issues/360>`__: View returned on a destroyed storage in the function-based
  evaluators
- `Issue 358 <https://github.com/thelfer/mfem-mgis/issues/358>`__: Uniform heat source: material identifiers resolved as
  boundaries
- `Issue 356 <https://github.com/thelfer/mfem-mgis/issues/356>`__: `copy<N>` does not compile for N ≥ 5 and loses the first
  value
- `Issue 354 <https://github.com/thelfer/mfem-mgis/issues/354>`__: `PartialQuadratureFunctionsSet`: the material duplicate
  check is dead
- `Issue 352 <https://github.com/thelfer/mfem-mgis/issues/352>`__: `computeMeasure` and `computeIntegral` return 0 on all
  ranks other than 0
- `Issue 350 <https://github.com/thelfer/mfem-mgis/issues/350>`__: Factory of finite strain integrators: null pointer
  dereference
- `Issue 348 <https://github.com/thelfer/mfem-mgis/issues/348>`__: `RotationMatrixEvaluator::check` returns false on the
  success path
- `Issue 346 <https://github.com/thelfer/mfem-mgis/issues/346>`__: Sub-stepping not allowed: the temporal sequence is silently
  abandoned
- `Issue 344 <https://github.com/thelfer/mfem-mgis/issues/344>`__: `Simulation` calls the deprecated overload of `setup`,
  which throws, from a `noexcept` function
- `Issue 341 <https://github.com/thelfer/mfem-mgis/issues/341>`__: PETSc path: the behaviour is only integrated if a material
  carries at least two integrators
- `Issue 339 <https://github.com/thelfer/mfem-mgis/issues/339>`__: The quadrature space identifier is never incremented
- `Issue 338 <https://github.com/thelfer/mfem-mgis/issues/338>`__: Any non-uniform external variable or material property
  makes `setup` fail
- `Issue 336 <https://github.com/thelfer/mfem-mgis/issues/336>`__: Inverted `if constexpr` condition: the rotation of the
  thermodynamic forces writes to the null address
- `Issue 335 <https://github.com/thelfer/mfem-mgis/issues/335>`__: Add linear solver information to the `SimulationOutput`
- `Issue 333 <https://github.com/thelfer/mfem-mgis/issues/333>`__: Fix Faltus correction
- `Issue 331 <https://github.com/thelfer/mfem-mgis/issues/331>`__: Fix `IterativeCouplingScheme`
- `Issue 329 <https://github.com/thelfer/mfem-mgis/issues/329>`__: The number of time steps may become larger than the
  maximum number of time steps
- `Issue 327 <https://github.com/thelfer/mfem-mgis/issues/327>`__: Fix spelling of `TimeIncrementComputer` in `Simulation`
- `Issue 325 <https://github.com/thelfer/mfem-mgis/issues/325>`__: Increase the robustness of the prediction of the next time
  step in `Simulation`
- `Issue 323 <https://github.com/thelfer/mfem-mgis/issues/323>`__: Fix outputs of the `Simulation` class
- `Issue 321 <https://github.com/thelfer/mfem-mgis/issues/321>`__: Fix handling of parameter `MaximalRelativeRemainder` in
  `Simulation`
- `Issue 319 <https://github.com/thelfer/mfem-mgis/issues/319>`__: Fix `OrthotropicBidimensionalMicromorphicDamageBehaviourIntegrator`
- `Issue 317 <https://github.com/thelfer/mfem-mgis/issues/317>`__: Fix computation of the rotation matrix in
  `FBarOrthotropicPlaneStrainBehaviourIntegrator`
- `Issue 315 <https://github.com/thelfer/mfem-mgis/issues/315>`__: Fix computation of the heat source when predicting the
  solution
- `Issue 313 <https://github.com/thelfer/mfem-mgis/issues/313>`__: Fix export of coordinates in `PointsSetCurves`
- `Issue 310 <https://github.com/thelfer/mfem-mgis/issues/310>`__: Fix `assign_values`
- `Issue 309 <https://github.com/thelfer/mfem-mgis/issues/309>`__: Fix `computeStressInGlobalFrame`
- `Issue 307 <https://github.com/thelfer/mfem-mgis/issues/307>`__: Fix `checkIfBehaviourIntegratorsAreDefined`
- `Issue 305 <https://github.com/thelfer/mfem-mgis/issues/305>`__: [heat-transfer] `setup` always fails in plane stress
- `Issue 303 <https://github.com/thelfer/mfem-mgis/issues/303>`__: [heat-transfer] Fix temperature interpolation in
  `TransientHeatTransferBehaviourIntegrator`
- `Issue 301 <https://github.com/thelfer/mfem-mgis/issues/301>`__: Fix assembly when several behaviour integrators are defined
- `Issue 300 <https://github.com/thelfer/mfem-mgis/issues/300>`__: Compilation bug with gcc 11.2.0
- `Issue 296 <https://github.com/thelfer/mfem-mgis/issues/296>`__: Add a developer guideline in the developer's guide
- `Issue 294 <https://github.com/thelfer/mfem-mgis/issues/294>`__: Add an abstract class for nonlinear solvers
- `Issue 293 <https://github.com/thelfer/mfem-mgis/issues/293>`__: Add `ParametersValidator` to ease parsing of parameters
- `Issue 292 <https://github.com/thelfer/mfem-mgis/issues/292>`__: Remove deprecated usage of `getMaterial` in
  `ParaviewExportIntegrationPointResultsAtNodesBase::getPartialQuadratureFunctionViews`
  and `ParaviewExportIntegrationPointResultsAtNodesBase::getResultDescription`
- `Issue 290 <https://github.com/thelfer/mfem-mgis/issues/290>`__: Add support for partial quadratures spaces on boundaries
- `Issue 288 <https://github.com/thelfer/mfem-mgis/issues/288>`__: master doesn't build without MPI
- `Issue 286 <https://github.com/thelfer/mfem-mgis/issues/286>`__: updateGridFunction dilutes interface values when the
  functions do not cover all the materials of the mesh
- `Issue 284 <https://github.com/thelfer/mfem-mgis/issues/284>`__: NonLinearModel does not export the initial state
- `Issue 281 <https://github.com/thelfer/mfem-mgis/issues/281>`__: Nodal export of integration point results uses the node
  index as an integration point index
- `Issue 279 <https://github.com/thelfer/mfem-mgis/issues/279>`__: ParaviewExportResults silently ignores unknown parameters
- `Issue 277 <https://github.com/thelfer/mfem-mgis/issues/277>`__: NonLinearModel calls the deprecated solve and loses the
  caller's context
- `Issue 275 <https://github.com/thelfer/mfem-mgis/issues/275>`__: UniformHeatSourceBoundaryCondition: only the last
  integration point contributes to the residual
- `Issue 273 <https://github.com/thelfer/mfem-mgis/issues/273>`__: Fix forgotten change while parallel execution bug in
  behaviour integration
- `Issue 270 <https://github.com/thelfer/mfem-mgis/issues/270>`__: FirstIterationConvergenceCriterion never triggers coupling
  iterations + wrong post-processing time
- `Issue 268 <https://github.com/thelfer/mfem-mgis/issues/268>`__: Add additional convergence checks to the Newton solver
- `Issue 266 <https://github.com/thelfer/mfem-mgis/issues/266>`__: Parallel execution bug in behaviour integration
- `Issue 264 <https://github.com/thelfer/mfem-mgis/issues/264>`__: Installation from the doc fails on a fresh setup
- `Issue 262 <https://github.com/thelfer/mfem-mgis/issues/262>`__: Refactor creation of submeshes and associated finite
  element spaces to handle it through MeshDiscretization and
  FiniteElementSpacesManager
- `Issue 260 <https://github.com/thelfer/mfem-mgis/issues/260>`__: Refactor commented examples documentation
- `Issue 257 <https://github.com/thelfer/mfem-mgis/issues/257>`__: Allow NewtonSolver to discard linear solver failures
- `Issue 254 <https://github.com/thelfer/mfem-mgis/issues/254>`__: Missing parameter option for GMRESSolver
- `Issue 253 <https://github.com/thelfer/mfem-mgis/issues/253>`__: Incomplete linear solver convergence checks in
  NonLinearEvolutionProblemImplementation.cxx and NewtonSolver.cxx
- `Issue 250 <https://github.com/thelfer/mfem-mgis/issues/250>`__: Add `Curve` and `LineCurve` using `gslib`
- `Issue 248 <https://github.com/thelfer/mfem-mgis/issues/248>`__: Improve `PartialQuadratureFunction` interface
- `Issue 246 <https://github.com/thelfer/mfem-mgis/issues/246>`__: Fix the definition of the data stride in one constructor
  of `ImmutablePartialQuadratureFunctionView`
- `Issue 245 <https://github.com/thelfer/mfem-mgis/issues/245>`__: Check the size of the unknown when defining bricks
- `Issue 243 <https://github.com/thelfer/mfem-mgis/issues/243>`__: [cmake] Remove useless and buggy
  `FindMFrontGenericInterface.cmake`
- `Issue 240 <https://github.com/thelfer/mfem-mgis/issues/240>`__: Small bug in `LinearSolverFactory.cxx`
- `Issue 239 <https://github.com/thelfer/mfem-mgis/issues/239>`__: Use `mfem::out` as the default output stream in
  `mgis::Context`, disable logging in non `MPI-root` processes
- `Issue 237 <https://github.com/thelfer/mfem-mgis/issues/237>`__: [cmake] Add a build-tests target
- `Issue 233 <https://github.com/thelfer/mfem-mgis/issues/233>`__: Enable `FirstIterationConvergenceCriterion` for multi-model
  simulations
- `Issue 228 <https://github.com/thelfer/mfem-mgis/issues/228>`__: Improve the timer management by using `Context` instead of
  a global variable
- `Issue 226 <https://github.com/thelfer/mfem-mgis/issues/226>`__: Enabling the use of an encapsulating model when designing
  point-wise models
- `Issue 224 <https://github.com/thelfer/mfem-mgis/issues/224>`__: Add timers for multiphysics separation
- `Issue 221 <https://github.com/thelfer/mfem-mgis/issues/221>`__: Compiling issue - TBB is now required
- `Issue 217 <https://github.com/thelfer/mfem-mgis/issues/217>`__: [performance] synchronize success of the `setup` methods
  at a higher level to minimize collective communications
- `Issue 215 <https://github.com/thelfer/mfem-mgis/issues/215>`__: [mechanics] Implement Faltus 2026 regularization
- `Issue 214 <https://github.com/thelfer/mfem-mgis/issues/214>`__: [mechanics] Add F-Bar finite elements
- `Issue 213 <https://github.com/thelfer/mfem-mgis/issues/213>`__:  Add a simple way to resolve dependencies (material
  properties, external state variables) of a :cxx:`NonLinearEvolutionProblem`
  using the gradients, thermodynamic forces and internal state variables
  of another one.
- `Issue 211 <https://github.com/thelfer/mfem-mgis/issues/211>`__: Add coupling schemes and models
- `Issue 209 <https://github.com/thelfer/mfem-mgis/issues/209>`__: Introduce the :cxx:`Simulation` class
- `Issue 206 <https://github.com/thelfer/mfem-mgis/issues/206>`__: Line-search-like handling of behaviour integration failures
- `Issue 203 <https://github.com/thelfer/mfem-mgis/issues/203>`__: Fix CI and OperaHPC tests
- `Issue 200 <https://github.com/thelfer/mfem-mgis/issues/200>`__: automatically assign materials and boundaries's names from
  |mfem|'s attributes
- `Issue 198 <https://github.com/thelfer/mfem-mgis/issues/198>`__: Add the ability to define multiple behaviour integrators on
  the same material
- `Issue 193 <https://github.com/thelfer/mfem-mgis/issues/193>`__: Add support for other types of search operators for
  computing a prediction of the solution at the end of the time step
- `Issue 192 <https://github.com/thelfer/mfem-mgis/issues/192>`__: Take external forces into account when computing the
  prediction of the solution
- `Issue 188 <https://github.com/thelfer/mfem-mgis/issues/188>`__: retrieve information about a quadrature space
- `Issue 185 <https://github.com/thelfer/mfem-mgis/issues/185>`__: [post-processing] Strange result with
  `ParaviewExportIntegrationPointResultsAtNodes`
- `Issue 164 <https://github.com/thelfer/mfem-mgis/issues/164>`__: [post-processing] Add the ability to retrieve the value of
  a `GridFunction` at a given point
- `Issue 155 <https://github.com/thelfer/mfem-mgis/issues/155>`__: Support for point-wise models
- `Issue 149 <https://github.com/thelfer/mfem-mgis/issues/149>`__: work on the prediction of the solution
