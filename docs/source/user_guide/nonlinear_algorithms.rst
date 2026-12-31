.. _mfem_mgis_nonlinear_algorithms:

==============================
Available nonlinear algorithms
==============================

.. contents:: Table of Contents
   :depth: 2
   :local:
   :backlinks: none

Prediction of the solution
==========================

By default, a nonlinear evolution problem uses the solution at the
beginning of the time step, modified by applying Dirichlet boundary
conditions, as the initial guess of the solution at the end of the time
step, see below for details.

This can be changed by using the :cxx:`setPredictionPolicy`
method, as follows:

.. tab-set-code::

   .. code-block:: c++

     // use the elastic operator by default
     mechanics.setPredictionPolicy(
        {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});

   .. code-block:: python

     # use the elastic operator by default
     mechanics.setPredictionPolicy(
         Strategy="BEGINNING_OF_TIME_STEP_PREDICTION", Operator="ELASTIC")

When multi-point constraints are added to the problem, the prediction
takes them into account, using the same enforcement strategy as each
constraint: the constraints enforced by elimination are eliminated in the
prediction linear system and the constraints enforced by Lagrange
multipliers enter the coupled KKT system of the prediction, whose solution
yields the predicted Lagrange multipliers, which warm start the next
resolution. For a linear problem, the constrained prediction is the
exact solution of the constrained linear problem. See
:ref:`mfem_mgis_multi_point_constraints`.

The prediction strategies which solve a linear system are ignored, and the
default one is used, if a contact is resolved by the
``InteriorPointContact`` method: this contact would be absent from the
system.

Available strategies
--------------------

Default prediction (:cxx:`PredictionStrategy::DEFAULT_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

By default, a nonlinear evolution problem uses the solution at the
beginning of the time step, modified by applying Dirichlet boundary
conditions, as the initial guess of the solution at the end of the time
step.

.. warning::

   In mechanics, this may lead to very high increments of the deformation
   gradients or the strain in the neighboring elements of boundaries where
   evolving displacements are imposed.
   
Prediction for the state at the beginning of the time step (:cxx:`PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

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

.. note::

   Internally, the :cxx:`computePrediction` methods of the
   `NonLinearResolutionImplementation` classes computes the opposite of the 
   prediction.

Prediction based on a behaviour integration with constant gradients (:cxx:`PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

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

.. note::

   Internally, the :cxx:`computePrediction` methods of the
   `NonLinearResolutionImplementation` classes computes the opposite of the 
   prediction.

Newton algorithm
================

The default nonlinear solver is the Newton's algorithm. It is selected
through the ``Newton`` name of the nonlinear solver factory, which maps
to the :cxx:`NewtonSolver` facade: this facade internally instantiates,
depending on the problem, :cxx:`UnconstrainedNewtonSolver`, for the
problems without multi-point constraints, and
:cxx:`ConstrainedNewtonSolver`, for the problems with multi-point
constraints; the multi-point constraints can therefore be added after
the solver is selected, see `Newton algorithm with multi-point
constraints`_. The inner solvers are also available directly, through
the ``UnconstrainedNewton`` and ``ConstrainedNewton`` names. Both solvers
inherit from :cxx:`NewtonSolverBase`, which holds the Newton iteration
loop, itself inheriting from the algorithm-neutral
:cxx:`NonLinearSolverBase`, so that the future solvers which do not
require the jacobian of the problem, like the Broyden-type ones, inherit
from :cxx:`NonLinearSolverBase` without inheriting the Newton loop.

Let :math:`\mathbb{u}^{(n)}` be the estimate of the solution at the
:math:`n^{\text{th}}` iteration. The Newton's algorithm determines a new
estimate :math:`\mathbb{u}^{(n+1)}` of the solution by computing a
correction :math:`\delta\,\mathbb{u}^{(n)}` as follows:

.. math::

   \mathbb{K}\,\cdot\,\delta\,\mathbb{u}^{(n)} = \ets{\mathbb{F}_{e}}^{(n)}-\ets{\mathbb{F}_{i}}^{(n)}

where:

- :math:`\mathbb{K}` denotes one of the search operator.
- :math:`\ets{\mathbb{F}_{e}}^{(n)}` denotes current estimate of the
  external forces at the end of the time step.
- :math:`\ets{\mathbb{F}_{i}}^{(n)}` denotes current estimate of the inner
  forces at the end of the time step.

Currently, the search operator is given by the consistent tangent operator.

The new estimate :math:`\mathbb{u}^{(n+1)}` is calculated as follows:

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}+\delta\,\mathbb{u}^{(n)}

Handling of integration failure
-------------------------------

When the new estimate leads to an integration failure, a new estimate of
the solution is calculated by keeping the same search direction but by
reducing the amplitude of the correction by a factor :math:`2` as
follows:

.. math::

   \mathbb{u}^{(n+1)} = \mathbb{u}^{(n)}+\frac{1}{2}\,\delta\,\mathbb{u}^{(n)}

This reduction of the amplitude is repeated until an estimation of the
solution that does not lead to an integration failure is found.

Convergence criteria
====================

The nonlinear solvers decide whether the iterations shall be pursued
using a convergence criterion, which is evaluated at each iteration
from the residual :math:`r = \ets{\mathbb{F}_{e}}-\ets{\mathbb{F}_{i}}`.

By default, the Newton algorithm checks that the L2 norm of the
residual does not exceed the greater between the product of the
relative tolerance by the norm of the reference residual and the
absolute tolerance:

.. math::

   \Vert r \Vert_2 \le \max\left(\eta_{\mathrm{rel}}\,\Vert r_0
   \Vert_2,\,\eta_{\mathrm{abs}}\right)

where :math:`\eta_{\mathrm{rel}}` and :math:`\eta_{\mathrm{abs}}` are
respectively the :param:`RelativeTolerance` and the
:param:`AbsoluteTolerance` parameters of the solver and :math:`r_0` is
the reference residual. The reference residual is the norm of the
residual evaluated at the predicted state, i.e. at the state predicted
at the beginning of the time step according to the prediction strategy
(see `Prediction of the solution`_). When no prediction is performed,
e.g. when the default prediction strategy is used, the norm of the
residual computed at the first iteration is used as the reference
value.

The convergence criterion can be changed by passing the
:param:`ConvergenceCriterion` parameter to
:cxx:`setSolverParameters`, as follows:

.. tab-set-code::

   .. code-block:: c++

     problem.setSolverParameters(
         ctx, {{"VerbosityLevel", 0},
               {"MaximumNumberOfIterations", 50},
               {"ConvergenceCriterion",
                mfem_mgis::Parameters{{"ElementaryResidual",
                                       mfem_mgis::Parameters{{"RelativeTolerance",
                                                              1e-8}}}}}}) |
         or_die;

   .. code-block:: python

     problem.setSolverParameters(
         VerbosityLevel=0, MaximumNumberOfIterations=50,
         ConvergenceCriterion={"ElementaryResidual": {"RelativeTolerance": 1e-8}})

The :param:`ConvergenceCriterion` parameter must be a dictionary with
a unique entry, whose key is the name of the criterion and whose value
is a dictionary holding the parameters of the criterion. The
:param:`RelativeTolerance` and :param:`AbsoluteTolerance` parameters
are mutually exclusive with the :param:`ConvergenceCriterion` and
:param:`ConvergenceCriteria` parameters, as criteria carry their own
tolerances.

Several convergence criteria can be configured at the same time by
passing the :param:`ConvergenceCriteria` parameter, which accepts a
list of criteria. The nonlinear solver converges when all of them are
satisfied:

.. tab-set-code::

   .. code-block:: c++

     problem.setSolverParameters(
         ctx, {{"VerbosityLevel", 0},
               {"MaximumNumberOfIterations", 50},
               {"ConvergenceCriteria",
                mfem_mgis::list{
                    mfem_mgis::dict{{"L2",
                                     mfem_mgis::dict{{"RelativeTolerance",
                                                     1e-8}}}},
                    mfem_mgis::dict{{"ElementaryResidual",
                                     mfem_mgis::dict{{"RelativeTolerance",
                                                     1e-8}}}}}}}}) |
         or_die;

   .. code-block:: python

     problem.setSolverParameters(
         VerbosityLevel=0, MaximumNumberOfIterations=50,
         ConvergenceCriteria=[{"L2": {"RelativeTolerance": 1e-8}},
                              {"ElementaryResidual": {"RelativeTolerance": 1e-8}}])

Each entry of the list must be a dictionary with a unique entry, whose
key is the name of the criterion and whose value is a dictionary
holding the parameters of the criterion, as for the
:param:`ConvergenceCriterion` parameter. The
:param:`ConvergenceCriteria` and :param:`ConvergenceCriterion`
parameters are mutually exclusive and the list shall not be empty.

Available criteria
------------------

L2 norm of the residual (:cxx:`L2ConvergenceCriterion`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`L2ConvergenceCriterion` criterion, which is registered as
``L2``, is satisfied when the L2 norm of the residual satisfies the
inequality given above. It accepts the following parameters:

- :param:`RelativeTolerance`: the relative tolerance
  :math:`\eta_{\mathrm{rel}}`, which defaults to zero,
- :param:`AbsoluteTolerance`: the absolute tolerance
  :math:`\eta_{\mathrm{abs}}`, which defaults to zero.

.. note::

   When neither the :param:`ConvergenceCriterion` nor the
   :param:`ConvergenceCriteria` parameter is passed to
   :cxx:`setSolverParameters`, a default :cxx:`L2ConvergenceCriterion`
   is built internally from the :param:`RelativeTolerance` and
   :param:`AbsoluteTolerance` parameters of the solver, so that the
   Newton algorithm performs the check of the L2 norm of the residual
   described above. These two parameters are forwarded to the criterion
   by the subsequent calls to :cxx:`setSolverParameters`, which shall
   not configure a criterion, as the :param:`RelativeTolerance` and
   :param:`AbsoluteTolerance` parameters are mutually exclusive with
   the :param:`ConvergenceCriterion` and
   :param:`ConvergenceCriteria` parameters.

Element-wise norm of the residual (:cxx:`ElementaryResidualConvergenceCriterion`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :cxx:`ElementaryResidualConvergenceCriterion` criterion, which is
registered as ``ElementaryResidual``, checks that the residual is small
enough in every element of the mesh. At each nonlinear iteration, the
residual is restricted to each element :math:`e` owned by the current
process and the criterion is satisfied when

.. math::

   \forall e,\quad
   \Vert r|_e \Vert_2 \le \max\left(\eta_{\mathrm{rel}}\,R_e,\,
   \eta_{\mathrm{abs}}\right)

where :math:`\Vert r|_e \Vert_2` is the Euclidean norm of the
restriction of the residual to the degrees of freedom of the element
:math:`e` and :math:`R_e` is the reference residual associated with
the element :math:`e`. Unlike the L2 norm of the residual, which can
be satisfied while the residual is large in a few elements, this
criterion ensures that the residual is small enough in every element
of the mesh.

The reference residual :math:`R_e` is computed from the behaviour
integrators of the mesh. Only the behaviour integrators that are able
to compute the reference elementary residual norm, see
:cxx:`AbstractBehaviourIntegrator`, are taken into account, which
requires the :param:`ReferenceThermodynamicForceAmplitude` parameter to
be set when the behaviour integrator is added to the non linear
evolution problem, as follows:

.. tab-set-code::

   .. code-block:: c++

     problem.addBehaviourIntegrator(
         ctx, "Mechanics", 1, "libBehaviour.so", "BehaviourName",
         {{"ReferenceThermodynamicForceAmplitude",
           mfem_mgis::Parameters{{"Value", 150e6}}}}) |
         or_die;

   .. code-block:: python

     problem.addBehaviourIntegrator(
         "Mechanics", 1, "libBehaviour.so", "BehaviourName",
         ReferenceThermodynamicForceAmplitude={"Value": 150e6})

The :param:`Value` key can only be used if the behaviour declares a
unique thermodynamic force. When the behaviour declares several
thermodynamic forces that may have different magnitudes, the
:param:`Values` key must be used instead. It is associated with a
dictionary mapping the name of some thermodynamic forces declared by the
behaviour to their reference amplitude. This dictionary must contain at
least one entry:

.. tab-set-code::

   .. code-block:: c++

     problem.addBehaviourIntegrator(
         ctx, "Mechanics", 1, "libBehaviour.so", "BehaviourName",
         {{"ReferenceThermodynamicForceAmplitude",
           mfem_mgis::Parameters{{"Values",
                                  mfem_mgis::Parameters{{"Force1", 150e6},
                                                        {"Force2", 30e6}}}}}}) |
         or_die;

   .. code-block:: python

     problem.addBehaviourIntegrator(
         "Mechanics", 1, "libBehaviour.so", "BehaviourName",
         ReferenceThermodynamicForceAmplitude={
             "Values": {"Force1": 150e6, "Force2": 30e6}})

The :param:`Value` and :param:`Values` keys are mutually exclusive and
no unknown thermodynamic force is accepted when the :param:`Values` key
is used. The thermodynamic forces whose reference amplitude is not
provided do not contribute to the reference elementary residual norm.
The elements whose material has no behaviour integrator able to compute
the reference elementary residual norm are not tested. An error is
reported if no element is tested, so that the criterion is never
vacuously satisfied.

For each thermodynamic force component, a reference load family is
defined by setting this component to the reference thermodynamic force
amplitude associated with the thermodynamic force it belongs to and the
other components to zero at the integration points of the element. The
norms of the inner forces generated by the members of the family are
summed over all the components and all the behaviour integrators able
to compute the reference elementary residual norm. The criterion
ignores the global reference residual norm set by the non linear
evolution problem, i.e. the norm of the residual evaluated at the
predicted state.

.. note::

   The :param:`ReferenceThermodynamicForceAmplitude` parameter is
   supported by the behaviour integrators generated by
   :cxx:`BehaviourIntegratorFactory`.

The criterion accepts the following parameters:

- :param:`RelativeTolerance`: the relative tolerance
  :math:`\eta_{\mathrm{rel}}`, which defaults to zero,
- :param:`AbsoluteTolerance`: the absolute tolerance
  :math:`\eta_{\mathrm{abs}}`, which defaults to zero.

.. note::

   In parallel, the residual is gathered over all the processes so
   that the restriction is exact for every element owned by the
   current process, and the results are combined over all the
   processes so that the criterion is satisfied at the same
   iterations everywhere.

Additional convergence criteria
===============================

The convergence criteria configured through the
:param:`ConvergenceCriterion` or :param:`ConvergenceCriteria` parameters
only depend on the residual. Some use cases require a deeper
access to the state of the non linear solver, e.g. to manipulate the
parameters of the problem until a target is achieved during the
resolution. This is the purpose of the additional convergence criteria,
which are registered on the non linear solver and checked in addition
to the configured criterion. They are implemented by deriving from
:cxx:`NonLinearSolverConvergenceCriterionBase`, which provides neutral
default implementations of the methods of
:cxx:`AbstractNonLinearSolverConvergenceCriterion`, the base class of
the criteria registered in the factory, so that a criterion only has to
implement :cxx:`isSatisfied`.

A criterion implements :cxx:`isSatisfied`, which is called at each
iteration of the non linear solver, see :cxx:`NewtonSolverBase::Mult`, and
may optionally override two hooks whose default implementations do
nothing:

- :cxx:`prepareStep`, which is called by
  :cxx:`NonLinearEvolutionProblemImplementationBase::setup` and can be
  used to ensure that some parameters are set correctly for the
  prediction,
- :cxx:`afterPrediction`, which is called by
  :cxx:`NonLinearEvolutionProblemImplementationBase::solve` once the
  prediction has been computed and before the iterations start, and can
  be used to set the parameters to another value for the non linear
  solver iterations.

A criterion is registered using
:cxx:`AbstractNonLinearEvolutionProblem::addAdditionalConvergenceCriterion`,
which registers the criterion on the non linear solver of the problem:

.. code-block:: c++

   problem.addAdditionalConvergenceCriterion(
       ctx, std::make_shared<MyCriterion>()) |
       or_die;

The :cxx:`isSatisfied` method receives a
:cxx:`AbstractNonLinearSolverConvergenceCriterion::CheckArguments`
structure holding the current state of the non linear solver:

- :cxx:`r`: the residual,
- :cxx:`reference_residual_norm`: the norm of the residual obtained in
  the prediction or at the first iteration,
- :cxx:`iter`: the current iteration number,
- :cxx:`max_iter`: the maximum number of iterations,
- :cxx:`u`: the current estimate of the unknowns.

The non linear solver converges when the configured criterion (or the
default convergence check, see `Convergence criteria`_) and all the
registered additional criteria are satisfied. Returning `false`
prevents the convergence. A criterion that is not able to evaluate
itself shall register an explicit error message in the execution
context and return `false`, so that the non linear solver does not
converge and the failure is made visible.

For instance, the following criterion refuses the convergence until the
third iteration is reached:

.. code-block:: c++

   struct MyCriterion : public mfem_mgis::NonLinearSolverConvergenceCriterionBase {
     [[nodiscard]] bool isSatisfied(
         mfem_mgis::Context& ctx,
         const mfem_mgis::AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
         const noexcept override {
       return s.iter >= 3;  // the convergence is refused during the first iterations
     }
   };  // end of struct MyCriterion

.. warning::

   The additional convergence criteria are only supported by the built-in
   non linear solvers. Registering a criterion fails when PETSc is used,
   since :cxx:`mfem::PetscNonlinearSolver` does not derive from
   :cxx:`AbstractNonLinearSolver`. Registered criteria remain registered
   for the lifetime of the non linear solver.

.. note::

   In parallel, the values returned by the :cxx:`isSatisfied` methods
   must be the same on all processes, since the non linear solver
   decides from them whether to iterate again. As a safety net, the
   combination of the results of the configured criterion and of all
   the registered additional criteria is synchronized over the
   communicator of the finite element space of the problem: the
   convergence requires that all the processes agree. The side effects
   of the criteria, e.g. the manipulation of the problem parameters,
   are not synchronized and shall be consistent across the processes.

Newton algorithm with multi-point constraints
=============================================

When multi-point constraints, see :ref:`mfem_mgis_multi_point_constraints`,
are added to a nonlinear evolution problem, the constraints are enforced
by the :cxx:`ConstrainedNewtonSolver` nonlinear solver, the unique
constrained solver of the library, selected through the ``NonLinearSolver``
parameter of the problem or, when the ``Newton`` name of the nonlinear
solver factory, or no name at all, is used, by the :cxx:`NewtonSolver`
facade dispatching to it as soon as the problem has constraints, see
`Newton algorithm`_. Each constraint chooses its enforcement
strategy, see :cxx:`AbstractConstraint::getStrategy`: the constraints
whose strategy is ``Elimination`` (the default) are enforced by
elimination and the constraints whose strategy is ``LagrangeMultipliers``
are enforced by Lagrange multipliers, in a single Newton solve:

.. tab-set-code::

   .. code-block:: c++

     auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
         ctx,
         mfem_mgis::Parameters{
             ...,
             {"NonLinearSolver",
              mfem_mgis::Parameters{{"ConstrainedNewton",
                                     mfem_mgis::Parameters{}}}},
             ...}) |
         or_die;

   .. code-block:: python

     problem = mfem_mgis.NonLinearEvolutionProblem(
         ...,
         NonLinearSolver={"ConstrainedNewton": {}},
         ...)

Like any other nonlinear solver of the library, this solver accepts the
``VerbosityLevel``, ``RelativeTolerance``, ``AbsoluteTolerance`` and
``MaximumNumberOfIterations`` parameters, as well as the
``ConvergenceCriterion`` and ``ConvergenceCriteria`` parameters. These
parameters can be passed as sub-parameters of the ``NonLinearSolver``
parameter or set with the :cxx:`setSolverParameters` method of the problem.
The tolerances parameterize the default L2 convergence criterion, which is
evaluated on the residual projected onto the null space of the constraints
enforced by elimination, augmented with the transposed residual of the
constraints enforced by Lagrange multipliers, see below.

This solver additionally accepts the ``MaximumActiveSetIterations``
parameter, which sets the maximum number of active-set iterations performed
for unilateral constraints. This parameter is optional, defaults to 100 and
must be a strictly positive integer. It is also accepted by the
:cxx:`NewtonSolver` facade.

The constraints whose strategy is ``Elimination``, i.e. the constraints
:math:`\mathbb{C}\,\mathbb{u} = \mathbb{d}`, are enforced by elimination.
The degrees of freedom are split into primary (free)
degrees of freedom and secondary (slaved) degrees of freedom, one per
constraint row, such that each block of constraints can be solved
independently:

.. math::

   \mathbb{u}_{s} = \mathbb{B}_{s}^{-1}\left(\mathbb{d} -
   \mathbb{B}_{p}\,\mathbb{u}_{p}\right)

In sequential computations, the solution is parameterized as
:math:`\mathbb{u} = \mathbb{g}+\mathbb{T}\,\mathbb{u}_{p}`, where
:math:`\mathbb{g}` is a particular solution of
:math:`\mathbb{C}\,\mathbb{g} = \mathbb{d}` and :math:`\mathbb{T}` is a
lifting map such that :math:`\mathbb{C}\,\mathbb{T} = 0`. At each Newton
iteration, the residual is projected onto the null space of the
constraints, :math:`\mathbb{r}_{c}=\mathbb{T}^{T}\,\mathbb{r}`, and the
jacobian is reduced, :math:`\mathbb{K}_{c}=\mathbb{T}^{T}\,\mathbb{K}\,
\mathbb{T}`. The linear system

.. math::

   \mathbb{K}_{c}\,\cdot\,\mathbb{c}_{p}=\mathbb{r}_{c}

is solved with the linear solver set in the problem and the correction is
lifted back to the full space, :math:`\mathbb{c}=\mathbb{T}\,
\mathbb{c}_{p}`, so that the constraints are satisfied exactly at each
iteration. The initial guess is projected onto the feasible set defined
by the constraints before running the Newton iterations.

.. note::

   The reduced system is solved with the linear solver set via the
   :cxx:`setEliminationLinearSolver` method of the problem when it is
   provided. Otherwise the main linear solver of the problem is reused: this
   is reasonable when the main linear solver is direct, but an iterative
   solver relies on a preconditioner built for the whole system, which may
   not be suited to the reduced system. An error is therefore reported when
   the main linear solver is iterative, at least one constraint is enforced by
   elimination and no elimination linear solver is provided, see
   :ref:`mfem_mgis_multi_point_constraints`.

In parallel computations, the same strategy is applied using the
processor-local projection operator :math:`\mathbb{P}` associated with
the elimination: the residual is projected onto the null space of the
constraints, :math:`\mathbb{r}_{c}=\mathbb{P}^{T}\,\mathbb{r}`, and the
jacobian is reduced, :math:`\mathbb{K}_{c}=\mathbb{P}^{T}\,\mathbb{K}\,
\mathbb{P}`, the zero rows associated with the slaved degrees of freedom
being replaced by identity rows, and the correction is lifted back to the
full space, :math:`\mathbb{c}=\mathbb{P}\,\mathbb{c}_{c}`.

Enforcing the constraints by Lagrange multipliers
-------------------------------------------------

The constraints whose strategy is ``LagrangeMultipliers``, i.e. the
constraints :math:`\mathbb{M}\,\mathbb{u} = \mathbb{d}_M`, are enforced
by Lagrange multipliers. Let :math:`\mathbb{B} = \mathbb{M}\,
\mathbb{T}` and :math:`\mathbb{d} = \mathbb{d}_M − \mathbb{M}\,
\mathbb{g}` be their expression in the primary unknowns of the
elimination; when no constraint is enforced by elimination, the lifting
map is the identity, :math:`\mathbb{g} = \mathbb{0}`, and
:math:`\mathbb{B} = \mathbb{M}`. At each Newton iteration, the coupled
KKT system

.. math::

   \begin{bmatrix} \mathbb{K}_{c} + \mathbb{B}^{T}\,\mathbb{W}\,\mathbb{B}
   & \mathbb{B}^{T} \\ \mathbb{B} & \mathbb{0} \end{bmatrix}
   \cdot
   \begin{bmatrix} \delta\mathbb{u}_{p} \\ \delta\boldsymbol{\lambda}
   \end{bmatrix}
   =
   \begin{bmatrix} -\mathbb{r}_{c} - \mathbb{B}^{T}\left(\boldsymbol{\lambda}
   + \mathbb{W}\left(\mathbb{M}\,\mathbb{u} - \mathbb{d}_M\right)\right)
   \\ \mathbb{d} - \mathbb{B}
   \,\mathbb{u}_{p} \end{bmatrix}

is solved with the linear solver set in the problem, where
:math:`\mathbb{K}_{c}=\mathbb{T}^{T}\,\mathbb{K}\,\mathbb{T}` is the
reduced jacobian, :math:`\mathbb{r}_{c}=\mathbb{T}^{T}\,\mathbb{r}` the
projected residual of the problem, :math:`\mathbb{r}` the residual of
the problem and :math:`\boldsymbol{\lambda}` the Lagrange multipliers,
which are updated at each iteration. The constrained degrees of freedom
of the multiplier constraints remain unknowns: the multipliers are
first-class unknowns, returned by the :cxx:`getConstraintMultipliers`
method of the problem, together with the multipliers of the constraints
enforced by elimination.

The residual monitored by the Newton iterations is augmented with the
transposed multiplier constraint residual
:math:`\mathbb{M}^{T}\,\mathbb{W}\left(\mathbb{M}\,\mathbb{u} -
\mathbb{d}_M\right)`, so that it does not vanish
at an estimate of the solution which satisfies the equilibrium equations
without satisfying the multiplier constraints, which would prevent the
Newton iterations from enforcing them. The :math:`(1, 1)` block of the
coupled system is the associated jacobian
:math:`\mathbb{K}_{c} + \mathbb{B}^{T}\,\mathbb{W}\,\mathbb{B}`.
:math:`\mathbb{W}` is a diagonal matrix built from the diagonal terms of
:math:`\mathbb{K}` associated with each row of :math:`\mathbb{M}` and from the
norms of these rows: the residual of the constraints is then a force, which can
be compared to the residual of the problem and to the absolute tolerance,
whatever the units. The fixed points of the iterations are the solutions of the
classical KKT system

.. math::

   \mathbb{A}\,\mathbb{u}+\mathbb{C}^{T}\,\boldsymbol{\lambda}
   =\mathbb{f},\quad \mathbb{C}\,\mathbb{u}=\mathbb{d}

where :math:`\mathbb{C}` and :math:`\mathbb{d}` gather the rows of all
the constraints, whatever their strategy.

The unilateral constraints are handled by the same active-set method for
both strategies and the multipliers on the active rows are the nodal contact
forces divided by the scale factors of the rows. The active-set method and the
enforcement machinery are described in depth in the theory manual, see
:ref:`mfem_mgis_theory_constraint_enforcement`, and in the user guide, see
:ref:`mfem_mgis_multi_point_constraints`.

.. warning::

   The coupled KKT system is indefinite: when constraints are enforced by
   Lagrange multipliers, the linear solver set in the problem must be able
   to handle indefinite systems, e.g. :cxx:`UMFPackSolver` in sequential
   computations and :cxx:`MUMPSSolver` in parallel computations. In
   parallel computations the coupled KKT system is assembled as a
   :cxx:`mfem::HypreParMatrix` in an ordering where the multiplier rows
   are interleaved with the degrees of freedom of the process owning
   them: the rows of the constraints enforced by Lagrange multipliers
   must be processor-local, i.e. the columns of a row must be numbered in
   the local true degrees of freedom of the process owning the row, and
   an error is registered otherwise. A constraint tying degrees of
   freedom of several processes is enforced by tie rows with global
   columns, assembled as the off-diagonal entries of the coupled system,
   and a custom constraint may supply rows with global columns through
   :cxx:`AbstractConstraint::getGlobalRows`. See the theory manual.

.. warning::

   The value of the constraints may depend on the time, but not
   on the solution. The degrees of freedom involved in a constraint must
   not be handled by Dirichlet boundary conditions. The constrained Newton
   solver is not supported when PETSc is used, since
   :cxx:`mfem::PetscNonlinearSolver` bypasses the nonlinear solvers of the
   library. The Lagrange multipliers associated with the constraints can
   be recovered with the :cxx:`getConstraintMultipliers` method of the
   problem, see :ref:`mfem_mgis_multi_point_constraints`.
