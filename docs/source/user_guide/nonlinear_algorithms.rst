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

.. code-block:: c++

   // use the elastic operator by default
   mechanics.setPredictionPolicy(
      {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});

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

The default nonlinear solver is the Newton's algorithm.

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

.. _mfem_mgis_additional_convergence_criteria:

Additional convergence criteria
===============================

By default, the nonlinear solver accepts a time step when the residual norm
satisfies:

.. math::

   \|\mathbb{r}\| \le \max\paren{\varepsilon_{r}\,\|\mathbb{r}_0\|,\; \varepsilon_{a}}

where :math:`\|\mathbb{r}_0\|` is the reference residual norm and
:math:`\varepsilon_{r}`, :math:`\varepsilon_{a}` are the relative and absolute
tolerances set via :cxx:`setSolverParameters`.

Custom stopping conditions, early divergence aborts, or per-iteration parameter
updates can be attached through :cxx:`AbstractAdditionalConvergenceCriterion`
(``MFEMMGIS/NonLinearSolvers/AbstractAdditionalConvergenceCriterion.hxx``).

Interface and registration
--------------------------

Derive from :cxx:`mfem_mgis::AbstractAdditionalConvergenceCriterion` and
implement three hooks:

- :cxx:`void helper() noexcept`: called during ``setup`` before computing the
  prediction (typically used to restore nominal parameters for prediction).
- :cxx:`void reset() noexcept`: called during ``solve`` after prediction and
  before iteration ``0`` (typically used to initialize solver or behaviour
  parameters for the nonlinear loop).
- :cxx:`std::optional<bool> check(Context& ctx, const CheckArguments& args) noexcept`:
  called at every iteration before computing the Newton correction.

``CheckArguments`` exposes ``residual_norm``, ``reference_residual_norm``,
``iter``, ``max_iter``, ``converged`` (the standard residual test), and ``u``.
Returning ``true`` accepts convergence; returning ``false`` forces another
iteration even when ``args.converged`` is ``true``; returning ``std::nullopt``
(for example via :cxx:`ctx.registerErrorMessage`) aborts resolution as failed.
Criteria can veto convergence or abort, but cannot force convergence while
``args.converged`` is ``false``.

Register criteria on the problem's solver via :cxx:`getSolver()`:

.. code-block:: c++

   #include "MFEMMGIS/NonLinearSolvers/AbstractAdditionalConvergenceCriterion.hxx"

   auto crit = std::make_shared<MyConvergenceCriterion>(/* ... */);
   problem.getSolver().addAdditionalConvergenceCriterion(crit);

When several criteria are registered, all of them are evaluated in order at
each iteration without short-circuiting on ``false``, unless an earlier
criterion returns ``std::nullopt``.

Example
-------

The following criterion arms a behaviour parameter (e.g., tangent damping
``alpha_tangent``) at iteration ``0``, relaxes it to zero once converged, and
forces one final check on the un-damped problem:

.. code-block:: c++

   struct TangentContinuationCriterion final
       : mfem_mgis::AbstractAdditionalConvergenceCriterion {
     TangentContinuationCriterion(mfem_mgis::NonLinearEvolutionProblem& p,
                                  mfem_mgis::Context& c,
                                  const mfem_mgis::real a0)
         : problem(p), ctx(c), alpha0(a0) {}

     void helper() noexcept override {
       // Keep nominal state during prediction
       this->failed = !this->setAlpha(this->ctx, 0);
     }

     void reset() noexcept override {
       this->relaxed = false;
       this->failed = !this->setAlpha(this->ctx, this->alpha0);
     }

     [[nodiscard]] std::optional<bool> check(
         mfem_mgis::Context& c, const CheckArguments& args) noexcept override {
       if (this->failed) {
         return c.registerErrorMessage("failed to update tangent parameter");
       }
       if (!args.converged) {
         return false;
       }
       if (!this->relaxed) {
         if (!this->setAlpha(c, 0)) {
           return {};
         }
         this->relaxed = true;
         return false;
       }
       return true;
     }

    private:
     [[nodiscard]] bool setAlpha(mfem_mgis::Context& c,
                                 const mfem_mgis::real val) noexcept {
       auto om = this->problem.getMaterial(c, "Bulk", 0);
       if (mfem_mgis::isInvalid(om)) {
         return false;
       }
       mgis::behaviour::setParameter(om->b, "alpha_tangent", val);
       return true;
     }

     mfem_mgis::NonLinearEvolutionProblem& problem;
     mfem_mgis::Context& ctx;
     mfem_mgis::real alpha0;
     bool relaxed = false;
     bool failed = false;
   };

.. note::

   - **Within-step update lag**: behaviour integration and residual evaluation
     precede :cxx:`check()`. Consequently, :cxx:`setLinearSolver` in
     :cxx:`check()` applies to the **current** iteration ``args.iter``, whereas
     constitutive parameter or field updates take effect on iteration
     ``args.iter + 1``.
   - **Uniform material properties**: scalar properties set on an integrator
     are copied during ``setup`` before :cxx:`helper()`. For within-step
     continuation, update behaviour parameters (:cxx:`mgis::behaviour::setParameter`)
     or external-storage fields (:cxx:`QPEvaluator` or ``std::span<real>``).
   - **PETSc**: additional convergence criteria apply to native
     :cxx:`AbstractNonLinearSolver` solvers only, not ``usePETSc()``.

For details on the solver integration and call order, see
:ref:`mfem_mgis_developer_guide_nonlinear_solvers`.
