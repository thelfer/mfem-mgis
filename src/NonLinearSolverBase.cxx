/*!
 * \file   src/NonLinearSolverBase.cxx
 * \brief  This file implements the `NonLinearSolverBase` class
 * \author Thomas Helfer
 * \date   29/03/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <memory>
#include <optional>
#include <utility>
#include <vector>
#include <mfem/fem/bilinearform.hpp>
#include <mfem/fem/bilininteg.hpp>
#include <mfem/fem/gridfunc.hpp>
#include <mfem/fem/linearform.hpp>
#include <mfem/fem/lininteg.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pbilinearform.hpp>
#include <mfem/fem/pgridfunc.hpp>
#include <mfem/fem/plinearform.hpp>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/RebuildingLinearSolver.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/AbstractDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/Constraints/FrictionAccumulation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionFactory.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverBase.hxx"

namespace mfem_mgis {

  template <bool parallel>
  static void checkSolverOperator(
      const NonLinearEvolutionProblemImplementation<parallel> &p) {
    MFEM_ASSERT(p.Height() == p.Width(),
                "checkSolverOperator: "
                "a square operator is required.");
    static_cast<void>(p);
  }  // end of checkSolverOperator

#ifdef MFEM_USE_MPI

  NonLinearSolverBase::NonLinearSolverBase(
      NonLinearEvolutionProblemImplementation<true> &p)
      : AbstractNonLinearSolver(p),
        problem(p),
        is_parallel_computation(true) {
    this->oper = &p;
    this->height = p.Height();
    this->width = p.Width();
    this->iterative_mode = true;
    this->comm = p.getFiniteElementSpace().GetComm();
    this->addNewUnknownsEstimateActions([&p](const mfem::Vector &u) {
      return p.integrate(
          u, IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR, {});
    });
    this->convergence_criterion_generator =
        [&p](Context &ctx, std::string_view n,
             const Parameters &params) noexcept {
          return NonLinearSolverConvergenceCriterionFactory::get().generate(
              ctx, n, p, params);
        };
  }  // end of NonLinearSolverBase

#endif /* MFEM_USE_MPI */

  NonLinearSolverBase::NonLinearSolverBase(
      NonLinearEvolutionProblemImplementation<false> &p)
      : AbstractNonLinearSolver(p),
        problem(p),
        is_parallel_computation(false) {
    checkSolverOperator(p);
    this->oper = &p;
    this->height = p.Height();
    this->width = p.Width();
    this->iterative_mode = true;
    this->addNewUnknownsEstimateActions([&p](const mfem::Vector &u) {
      return p.integrate(
          u, IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR, {});
    });
    this->convergence_criterion_generator =
        [&p](Context &ctx, std::string_view n,
             const Parameters &params) noexcept {
          return NonLinearSolverConvergenceCriterionFactory::get().generate(
              ctx, n, p, params);
        };
  }  // end of NonLinearSolverBase

  bool NonLinearSolverBase::setSolverParameters(
      Context &ctx, const Parameters &params) noexcept {
    auto allowed_parameters = getIterativeSolverParametersList();
    allowed_parameters.push_back("DiscardLinearSolverFailure");
    allowed_parameters.push_back("ConvergenceCriterion");
    allowed_parameters.push_back("ConvergenceCriteria");
    if (!checkParameters(ctx, params, allowed_parameters)) {
      return false;
    }
    if (contains(params, "ConvergenceCriterion") &&
        contains(params, "ConvergenceCriteria")) {
      return ctx.registerErrorMessage(
          "the ConvergenceCriterion and ConvergenceCriteria parameters are "
          "mutually exclusive");
    }
    // the tolerances of the solver parameterize the default L2 convergence
    // criterion; they are not allowed once a convergence criterion has been
    // configured through the ConvergenceCriterion or ConvergenceCriteria
    // parameter, as such criteria carry their own tolerances
    if ((contains(params, "ConvergenceCriterion") ||
         contains(params, "ConvergenceCriteria") ||
         this->convergence_criteria_are_user_defined) &&
        (contains(params, "RelativeTolerance") ||
         contains(params, "AbsoluteTolerance"))) {
      return ctx.registerErrorMessage(
          "the RelativeTolerance and AbsoluteTolerance parameters are mutually "
          "exclusive with the ConvergenceCriterion and ConvergenceCriteria "
          "parameters");
    }
    const auto osubparams =
        extract(ctx, params, getIterativeSolverParametersList());
    if (isInvalid(osubparams)) {
      return false;
    }
    if (!mfem_mgis::setSolverParameters(ctx, *this, *osubparams)) {
      return false;
    }
    if (contains(params, "DiscardLinearSolverFailure")) {
      const auto ob = get<bool>(ctx, params, "DiscardLinearSolverFailure");
      if (isInvalid(ob)) {
        return false;
      }
      this->discardLinearSolverFailure = *ob;
    }
    if (contains(params, "ConvergenceCriterion")) {
      const auto ocparams =
          get<Parameters>(ctx, params, "ConvergenceCriterion");
      if (isInvalid(ocparams)) {
        return false;
      }
      const auto ofa = extractFactoryArgument(ctx, *ocparams);
      if (isInvalid(ofa)) {
        return false;
      }
      auto criterion =
          this->convergence_criterion_generator(ctx, ofa->first, ofa->second);
      if (isInvalid(criterion)) {
        return false;  // the error message has been registered by the factory
      }
      this->convergence_criteria.clear();
      this->convergence_criteria.push_back(std::move(criterion));
      this->convergence_criteria_are_user_defined = true;
    } else if (contains(params, "ConvergenceCriteria")) {
      const auto ocparams =
          get<std::vector<Parameter>>(ctx, params, "ConvergenceCriteria");
      if (isInvalid(ocparams)) {
        return false;
      }
      if (ocparams->empty()) {
        return ctx.registerErrorMessage(
            "the ConvergenceCriteria parameter must not be empty");
      }
      auto criteria = std::vector<
          std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>>{};
      criteria.reserve(ocparams->size());
      for (const auto& p : *ocparams) {
        const auto ocp = get<Parameters>(ctx, p);
        if (isInvalid(ocp)) {
          return false;
        }
        const auto ofa = extractFactoryArgument(ctx, *ocp);
        if (isInvalid(ofa)) {
          return false;
        }
        auto criterion = this->convergence_criterion_generator(ctx, ofa->first,
                                                               ofa->second);
        if (isInvalid(criterion)) {
          return false;  // the error message has been registered by the factory
        }
        criteria.push_back(std::move(criterion));
      }
      this->convergence_criteria = std::move(criteria);
      this->convergence_criteria_are_user_defined = true;
    } else if (this->convergence_criteria.empty()) {
      // no convergence criterion has been configured yet: the default L2
      // criterion is built from the tolerances of the solver, which have been
      // set by the call to mfem_mgis::setSolverParameters above
      auto criterion = this->convergence_criterion_generator(
          ctx, "L2",
          Parameters{{"RelativeTolerance", this->rel_tol},
                     {"AbsoluteTolerance", this->abs_tol}});
      if (isInvalid(criterion)) {
        return false;  // the error message has been registered by the factory
      }
      this->convergence_criteria.push_back(std::move(criterion));
    } else if (contains(params, "RelativeTolerance") ||
               contains(params, "AbsoluteTolerance")) {
      // the tolerances are forwarded to the existing criteria, which are not
      // instantiated again
      for (const auto& criterion : this->convergence_criteria) {
        if (!criterion->setRelativeTolerance(ctx, this->rel_tol)) {
          return false;
        }
        if (!criterion->setAbsoluteTolerance(ctx, this->abs_tol)) {
          return false;
        }
      }
    }
    return true;
  }  // end of setSolverParameters

  void NonLinearSolverBase::SetOperator(const mfem::Operator &) {
    raise("NonLinearSolverBase::SetOperator: invalid call");
  }  // end of SetOperator

  void NonLinearSolverBase::SetPreconditioner(Solver &) {
    raise("NonLinearSolverBase::SetPreconditioner: invalid call");
  }  // end of SetPreconditioner

  void NonLinearSolverBase::setLinearSolver(LinearSolver &s) noexcept {
    this->prec = &s;
    this->prec->iterative_mode = false;
  }  // end of setLinearSolver

  real NonLinearSolverBase::GetInitialNorm() const noexcept {
    if (isValid(this->global_residual_reference_norm)) {
      return *(this->global_residual_reference_norm);
    }
    return real{};
  }  // end of GetInitialNorm

  bool NonLinearSolverBase::setGlobalResidualReferenceNorm(
      Context &ctx, const real v) noexcept {
    if (!this->convergence_criteria.empty()) {
      // the criteria are responsible for checking the given value
      for (const auto& criterion : this->convergence_criteria) {
        if (!criterion->setGlobalResidualReferenceNorm(ctx, v)) {
          return false;
        }
      }
    } else if (v <= 0) {
      return ctx.registerErrorMessage(
          "non positive value given for the reference norm of the residual");
    }
    for (const auto& criterion : this->additional_convergence_criteria) {
      if (!criterion->setGlobalResidualReferenceNorm(ctx, v)) {
        return false;
      }
    }
    // the value is mirrored to keep `GetInitialNorm` and the logging
    // consistent
    this->global_residual_reference_norm = v;
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void NonLinearSolverBase::unsetGlobalResidualReferenceNorm() noexcept {
    for (const auto& criterion : this->convergence_criteria) {
      criterion->unsetGlobalResidualReferenceNorm();
    }
    for (const auto& criterion : this->additional_convergence_criteria) {
      criterion->unsetGlobalResidualReferenceNorm();
    }
    this->global_residual_reference_norm.reset();
  }  // end of unsetGlobalResidualReferenceNorm

  void NonLinearSolverBase::setContext(Context &ctx) noexcept {
    this->ctx_ptr = &ctx;
  }  // end of setContext

  void NonLinearSolverBase::unsetContext() noexcept { this->ctx_ptr = nullptr; }

  std::vector<Parameter> NonLinearSolverBase::getIterationsInformation()
      const noexcept {
    return this->iterations_information;
  }  // end of getIterationsInformation

  bool NonLinearSolverBase::isLinearSolverFailureDiscarded() const noexcept {
    return this->discardLinearSolverFailure;
  }  // end of isLinearSolverFailureDiscarded

  void NonLinearSolverBase::computeResidual(mfem::Vector &r,
                                            const mfem::Vector &u) const {
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    this->oper->Mult(u, r);
  }  // end of computeResidual

  mfem::Operator &NonLinearSolverBase::getJacobian(
      const mfem::Vector &u) const {
    auto profiler =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "NS::getJacobian", this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    return this->oper->GetGradient(u);
  }  // end of getJacobian

  void NonLinearSolverBase::addNewUnknownsEstimateActions(
      std::function<bool(const mfem::Vector &)> a) noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "NS::addNewUnknownsEstimateActions",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    if (a) {
      this->nue_actions.push_back(std::move(a));
    }
  }  // end of addNewUnknownsEstimateActions

  bool NonLinearSolverBase::processNewUnknownsEstimate(
      const mfem::Vector &u) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "NS::processNewUnknownsEstimate",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    for (const auto &a : this->nue_actions) {
      if (!a(u)) {
        return false;
      }
    }
    return true;
  }  // end of processNewUnknownsEstimate

  void NonLinearSolverBase::addAdditionalConvergenceCriterion(
      std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
      noexcept {
    this->additional_convergence_criteria.push_back(std::move(criterion));
  }  // end of addAdditionalConvergenceCriterion

  bool
  NonLinearSolverBase::processAdditionalConvergenceCriterionIsSatisfied(
      Context& ctx, const bool base_converged,
      const AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
      const noexcept {
    auto profiler =
        this->ctx_ptr != nullptr
            ? this->ctx_ptr->startNewProfiling(
                  "NS::processAdditionalConvergenceCriterionIsSatisfied",
                  this->ctx_ptr->isProfilingEnabled())
            : mgis::ProfilingSection{};
    bool cv = base_converged;
    // isSatisfied must be called for each element of the list, in case it
    // manipulates some values as a side effect
    for (const auto& criterion : this->additional_convergence_criteria) {
      const auto satisfied = criterion->isSatisfied(ctx, s);
      cv = cv && satisfied;
    }
#ifdef MFEM_USE_MPI
    if (this->comm != MPI_COMM_NULL) {
      // the convergence state must be the same on all processes, since the
      // solver decides from it whether to iterate again (see the contract of
      // `AbstractNonLinearSolverConvergenceCriterion::isSatisfied`). The
      // results are therefore synchronized: convergence requires that all
      // processes agree. The synchronization covers the configured criteria
      // as well as the additional ones: their verdicts are folded into `cv`
      // above, and a configured criterion whose verdict may differ across
      // processes would otherwise fork the solver, see the A4 audit finding
      cv = isTrueOnAllProcesses(this->comm, cv);
    }
#endif /* MFEM_USE_MPI */
    return cv;
  }  // end of processAdditionalConvergenceCriterionIsSatisfied

  void
  NonLinearSolverBase::processAdditionalConvergenceCriterionAfterPrediction(
      Context& ctx) noexcept {
    // the lifecycle hooks are received by all the criteria: the configured
    // ones, which drive the convergence of the solver, and the additional
    // ones, which complement it, see the M9 audit finding
    for (auto& criterion : this->convergence_criteria) {
      criterion->afterPrediction(ctx);
    }
    for (auto& criterion : this->additional_convergence_criteria) {
      criterion->afterPrediction(ctx);
    }
  }  // end of processAdditionalConvergenceCriterionAfterPrediction

  void NonLinearSolverBase::processAdditionalConvergenceCriterionPrepareStep(
      Context& ctx) noexcept {
    // see processAdditionalConvergenceCriterionAfterPrediction
    for (auto& criterion : this->convergence_criteria) {
      criterion->prepareStep(ctx);
    }
    for (auto& criterion : this->additional_convergence_criteria) {
      criterion->prepareStep(ctx);
    }
  }  // end of processAdditionalConvergenceCriterionPrepareStep

  bool NonLinearSolverBase::areMultiPointConstraintsEnforced()
      const noexcept {
    return false;
  }  // end of areMultiPointConstraintsEnforced

  bool NonLinearSolverBase::getLagrangeMultipliers(
      Context &ctx, mfem::Vector &) const noexcept {
    return ctx.registerErrorMessage(
        "getLagrangeMultipliers: the Lagrange multipliers of the multi-point "
        "constraints are only available when the constraints are enforced by "
        "the nonlinear solver, such as the 'Newton' (default) or "
        "'ConstrainedNewton' solvers");
  }  // end of getLagrangeMultipliers

  size_type NonLinearSolverBase::getActiveSetIterations() const noexcept {
    return 0;
  }  // end of getActiveSetIterations

  void NonLinearSolverBase::revert() noexcept {
  }  // end of revert

  bool NonLinearSolverBase::checkSetup(Context &ctx) noexcept {
    const auto& constraints = this->problem.getConstraints();
    // multi-point constraints are enforced only by the solvers which support
    // them, see AbstractNonLinearSolver::areMultiPointConstraintsEnforced
    if (!constraints.empty() && !this->areMultiPointConstraintsEnforced()) {
      return ctx.registerErrorMessage(
          "setup: multi-point constraints are enforced only by the 'Newton' "
          "(default) and 'ConstrainedNewton' nonlinear solvers");
    }
    // the solvers of hypre do not inherit from `mfem::IterativeSolver`
    auto* const main_linear_solver =
        this->problem.getLinearSolver().get();
    const bool main_linear_solver_is_iterative =
        main_linear_solver != nullptr &&
        isValid(getNumberOfIterationsAtConvergence(*main_linear_solver));
    const auto is_elimination_used = std::any_of(
        constraints.begin(), constraints.end(), [](const auto& c) noexcept {
          return c->getStrategy() == Strategy::Elimination;
        });
    // the constraints may provide their own linear solver for the constrained
    // resolution, via the LinearSolver method parameter: this solver is used
    // in place of the linear solver of the problem, hence the elimination
    // linear solver is not required
    const bool constraints_have_their_own_linear_solver =
        !constraints.empty() &&
        !getMethodLinearSolver(ctx, *constraints.front()).first.empty();
    if (is_elimination_used && main_linear_solver_is_iterative &&
        this->problem.getEliminationLinearSolver() == nullptr &&
        !constraints_have_their_own_linear_solver) {
      return ctx.registerErrorMessage(
          "setup: the linear solver used for the elimination of the "
          "multi-point constraints must be provided when the main linear "
          "solver is iterative");
    }
#ifdef MFEM_USE_MPI
    // the options of BoomerAMG describe the unknowns of the finite element
    // space (component of each unknown, rigid body modes): with the coupled
    // system, which also has the rows of the multipliers, MFEM aborts or
    // hypre reads the rigid body modes out of their bounds
    const auto is_coupled_system_used = std::any_of(
        constraints.begin(), constraints.end(), [](const auto& c) noexcept {
          return c->getStrategy() == Strategy::LagrangeMultipliers;
        });
    // the preconditioner of the main linear solver: it is hidden by the
    // rebuilding wrapper when the main linear solver is a wrapped hypre
    // solver, see issue #610
    const mfem::Solver* effective_preconditioner =
        this->problem.getLinearSolverPreconditioner().get();
    if (effective_preconditioner == nullptr) {
      if (const auto* w =
              dynamic_cast<const RebuildingLinearSolver*>(main_linear_solver)) {
        effective_preconditioner = w->getUnderlyingPreconditioner();
      }
    }
    if (is_coupled_system_used && (!constraints_have_their_own_linear_solver) &&
        (dynamic_cast<const mfem::HypreBoomerAMG*>(effective_preconditioner) !=
         nullptr)) {
      return ctx.registerErrorMessage(
          "setup: the preconditioner HypreBoomerAMG can't be used when "
          "multi-point constraints are enforced by Lagrange multipliers");
    }
    // the coupled KKT system of the Lagrange multipliers route changes size
    // with the active set, and it is larger than the reduced system solved
    // during the prediction phase: the hypre Krylov solvers (HyprePCG,
    // HypreGMRES, HypreFGMRES) allocate their internal vectors once, at the
    // first setup, and never resize them, hence reusing them across changing
    // sizes reads and writes out of bounds and corrupts the heap, see issue
    // #592. MFEM's own iterative solvers allocate their work vectors at each
    // Mult and are safe. The hypre Krylov solvers built by the linear solver
    // factory are wrapped in a RebuildingLinearSolver, which rebuilds them
    // when the size of the system changes, hence they are safe and the
    // dynamic_cast below fails on them; unwrapped hypre Krylov solvers are
    // still rejected for the coupled route: a direct solver, or a linear
    // solver provided by the constraints, must be used instead
    if (is_coupled_system_used && (!constraints_have_their_own_linear_solver) &&
        main_linear_solver_is_iterative &&
        (dynamic_cast<const mfem::HypreSolver*>(main_linear_solver) !=
         nullptr)) {
      return ctx.registerErrorMessage(
          "setup: the hypre Krylov linear solvers can't be used when "
          "multi-point constraints are enforced by Lagrange multipliers: "
          "the coupled KKT system changes size with the active set and "
          "these solvers do not resize their internal vectors, a direct "
          "solver must be used, see issue #592");
    }
#endif /* MFEM_USE_MPI */
    return true;
  }  // end of checkSetup

  template <bool parallel>
  struct PredictionResult {
    //! \brief prediction of the opposite of the increment of the unknowns
    std::unique_ptr<mfem_mgis::GridFunction<parallel>> mdu;
    //! \brief norm of the initial residual
    const real initial_residual_norm;
  };

  [[nodiscard]] static IntegrationType convertToIntegrationType(
      const PredictionOperator o) noexcept {
    if (o == PredictionOperator::ELASTIC) {
      return IntegrationType::PREDICTION_ELASTIC_OPERATOR;
    } else if (o == PredictionOperator::SECANT) {
      return IntegrationType::PREDICTION_SECANT_OPERATOR;
    } else if (o == PredictionOperator::TANGENT) {
      return IntegrationType::PREDICTION_TANGENT_OPERATOR;
    }
    abort(
        "convertToIntegrationType: internal error, "
        "unsupported prediction operator");
  }  // end of convertToIntegrationType

  [[nodiscard]] static IntegrationType convertToIntegrationType(
      const IntegrationOperator o) noexcept {
    if (o == IntegrationOperator::ELASTIC) {
      return IntegrationType::INTEGRATION_ELASTIC_OPERATOR;
    } else if (o == IntegrationOperator::SECANT) {
      return IntegrationType::INTEGRATION_SECANT_OPERATOR;
    } else if (o == IntegrationOperator::TANGENT) {
      return IntegrationType::INTEGRATION_TANGENT_OPERATOR;
    } else if (o == IntegrationOperator::CONSISTENT_TANGENT) {
      return IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR;
    }
    abort(
        "convertToIntegrationType: internal error, "
        "unsupported integration operator");
  }  // end of convertToIntegrationType

  template <bool parallel>
  [[nodiscard]] static std::optional<PredictionResult<parallel>>
  computePrediction(Context &ctx,
                    NonLinearEvolutionProblemImplementationBase &p,
                    LinearSolver &ls,
                    const real t,
                    const real dt,
                    const bool discardLinearSolverFailure) noexcept {
    // the prediction is friction-aware, see issue #593: the saturated loads
    // of the slipping nodes and the consistent friction tangent are added to
    // the prediction system, with the friction state carried over from the
    // previous resolution. The final resolution is unaffected: it
    // initializes the friction state from the beginning-of-step state and
    // overwrites the prediction. The friction machinery of the coupled
    // assemblies which the prediction shares with the resolution is present
    // (the tangential rows of the sticking nodes and the J_uc^f coupling
    // block): the sticking nodes are handled by the constraint rows, and
    // only the slipping nodes see their saturated load added here
    auto fed = p.getFiniteElementDiscretization();
    auto& fespace = fed.template getFiniteElementSpace<parallel>();
    const auto& u0 = p.getUnknowns(mfem_mgis::bts);
    auto success = [&p, &u0, dt] {
      const auto policy = p.getPredictionPolicy();
      if (policy.strategy ==
          PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION) {
        if (policy.prediction_operator ==
            PredictionOperator::LAST_ITERATE_OPERATOR) {
          if (p.areStiffnessOperatorsFromLastIterationAvailable()) {
            return true;
          }
          return p.integrate(
              u0, convertToIntegrationType(PredictionOperator::ELASTIC), {});
        } else {
          return p.integrate(
              u0, convertToIntegrationType(policy.prediction_operator), {});
        }
      }
      const auto ndt = [&policy, dt] {
        if (policy.null_time_increment) {
          return real{};
        }
        return dt;
      }();
      return p.integrate(
          u0, convertToIntegrationType(policy.integration_operator), ndt);
    }();
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      success = isTrueOnAllProcesses(fed, success);
    }
#endif /* MFEM_USE_MPI */
    if (!success) {
      return ctx.registerErrorMessage("integration failure");
    }
    //
    auto u0_local = mfem_mgis::GridFunction<parallel>(&fespace);
    if constexpr (parallel) {
      u0_local.Distribute(u0);
    } else {
      u0_local = u0;
    }
    auto operators = p.getLinearizedOperators(ctx, u0_local);
    // the failure may be detected by some processes only: it is synchronized,
    // else the failing process would return while the others enter the
    // collective assembly, see the A6 audit finding
    auto operators_valid = isValid(operators);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      operators_valid = isTrueOnAllProcesses(fed, operators_valid);
    }
#endif /* MFEM_USE_MPI */
    if (!operators_valid) {
      return ctx.registerErrorMessage("linearized operators failure");
    }
    //
    auto mdu = std::make_unique<mfem_mgis::GridFunction<parallel>>(&fespace);
    *mdu = 0.0;
    auto a = mfem_mgis::BilinearForm<parallel>(&fespace);
    a.AddDomainIntegrator(operators->K.release());
    auto b = mfem_mgis::LinearForm<parallel>(&fespace);
    if (operators->mFi.get() != nullptr) {
      b.AddDomainIntegrator(operators->mFi.release());
    }
    //
    // a boundary condition may fail on some processes only, e.g. if its
    // degrees of freedom are handled by one process: the whole loop is run on
    // all the processes and the combined status is synchronized, else the
    // failing process would return while the others enter the collective
    // assembly, skipping the remaining boundary conditions, see the A6 audit
    // finding
    auto bc_success = true;
    for (const auto& bc : p.getBoundaryConditions()) {
      if (!bc->addLinearFormIntegrators(ctx, a, b, u0_local, t, dt)) {
        bc_success = false;
      }
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      bc_success = isTrueOnAllProcesses(fed, bc_success);
    }
#endif /* MFEM_USE_MPI */
    if (!bc_success) {
      return ctx.registerErrorMessage("boundary condition linear form failure");
    }
    //
    a.Assemble();
    b.Assemble();
    //
    auto A = [] {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return mfem::HypreParMatrix{};
      } else {
        return mfem::SparseMatrix{};
      }
#else
      return mfem::SparseMatrix{};
#endif /* MFEM_USE_MPI */
    }();
    mfem::Vector B, X;
    //
    auto essential_dofs = p.getEssentialDegreesOfFreedom();
    auto edofs_list = mfem::Array<mfem_mgis::size_type>(essential_dofs.data(),
                                                        essential_dofs.size());
    auto mdu_values = mfem::Vector(fespace.GetTrueVSize());
    mdu_values = 0.0;
    // the increment is computed from the unknowns at the beginning of the time
    // step, and not from the value imposed at this time: both differ if the
    // imposed value does not vanish at the beginning of the first time step or
    // if the boundary condition has been added since the last time step.
    // a boundary condition may fail on some processes only, e.g. if its
    // degrees of freedom are handled by one process
    const auto& dirichlet_bcs = p.getDirichletBoundaryConditions();
    auto imposed_values = mfem::Vector(u0);
    const auto imposed_values_success = std::all_of(
        dirichlet_bcs.begin(), dirichlet_bcs.end(),
        [&ctx, &imposed_values, t, dt](const auto& bc) {
          return bc->updateImposedValues(ctx, imposed_values, t + dt);
        });
    if (!isTrueOnAllProcesses(fed, imposed_values_success)) {
      return {};
    }
    // we impose the opposite of the displacement increment
    for (const auto i : essential_dofs) {
      mdu_values[i] = u0[i] - imposed_values[i];
    }
    if constexpr (parallel) {
      mdu->Distribute(mdu_values);
    } else {
      mdu->SetFromTrueDofs(mdu_values);
    }
    //
    a.FormLinearSystem(edofs_list, *mdu, b, A, X, B);
    const auto& constraints = p.getConstraints();
    if (constraints.empty()) {
      // the essential degrees of freedom are excluded from the norm: the
      // residual of the non linear solver is null for them, and their values
      // in B depend on the diagonal policy (the diagonal of the stiffness in
      // sequential, one in parallel)
      const auto norm = [&B, &fespace, &essential_dofs] {
        auto r = B;
        for (const auto i : essential_dofs) {
          r[i] = real{0};
        }
        if constexpr (parallel) {
          return std::sqrt(mfem::InnerProduct(fespace.GetComm(), r, r));
        } else {
          return std::sqrt(mfem::InnerProduct(r, r));
        }
      }();
      ls.SetOperator(A);
      ls.Mult(B, X);
      clearHypreErrors();
      // check for convergence
      if ((!discardLinearSolverFailure) && (!hasConverged(ls))) {
        return ctx.registerErrorMessage("linear solver did not converge");
      }
      // an iterative linear solver only approximates the imposed increments,
      // which are known exactly
      for (const auto i : essential_dofs) {
        X[i] = mdu_values[i];
      }
      a.RecoverFEMSolution(X, b, *mdu);
      //
      return PredictionResult<parallel>{.mdu = std::move(mdu),
                                        .initial_residual_norm = norm};
    }
    //
    // === the multi-point constraints are enforced through the shared
    // enforcement mechanism, with the strategies of the constraints ===
    // the constraints enforced by elimination are eliminated, as in the
    // nonlinear solver, and the constraints enforced by Lagrange multipliers
    // enter the coupled KKT system of the prediction, so that the prediction
    // is reaction-aware for them too; the prediction of the multipliers
    // warm starts the next resolution
    auto& enforcement = p.getConstraintEnforcement();
    const auto& fed_pred = p.getFiniteElementDiscretization();
    auto built = enforcement.build(ctx, constraints, fed_pred,
                                   p.getEssentialDegreesOfFreedom(), parallel);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the status must be the same on all the processes
      built = isTrueOnAllProcesses(fed_pred, built);
    }
#endif /* MFEM_USE_MPI */
    if (!built) {
      return {};
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the ties between the processes, if any, are part of the elimination
      // operator `P`; the prolongation is built before the particular
      // solution, whose multiplier action, and before the reference norm,
      // which is the norm of the projected residual
      enforcement.prepareProjector(A);
      const auto pred_comm =
          fed_pred.template getFiniteElementSpace<true>().GetComm();
      if (!enforcement.buildProlongation(ctx, fed_pred, pred_comm)) {
        return {};
      }
    }
#endif /* MFEM_USE_MPI */
    // particular solution `g` of `C g = d(t + dt) - C u_0`, where the
    // right-hand side of each constraint is the increment of its imposed
    // value
    const mfem::Vector& u0_true = u0_local.GetTrueVector();
    const auto N_true = u0_true.Size();
    // u_0 in the global true dof numbering, required by the global rows of
    // the constraints whose columns span several processes: in parallel
    // computations, the local true vectors are gathered
    const mfem::Vector* u0_global = &u0_true;
#ifdef MFEM_USE_MPI
    auto u0_glob = mfem::Vector{};
    if constexpr (parallel) {
      // the global true dof numbering is the prefix sum of the local true
      // sizes in process order, as the true dof offsets of the finite element
      // space and the global columns of the constraint rows: the local true
      // vectors are gathered
      const auto ltdof = u0_true.Size();
      const auto nranks = getMPISize(fespace.GetComm());
      auto counts = std::vector<int>(nranks, 0);
      MPI_Allgather(&ltdof, 1, MPI_INT, counts.data(), 1, MPI_INT,
                    fespace.GetComm());
      auto displs = std::vector<int>(nranks, 0);
      auto total = 0;
      for (auto rank = 0; rank != nranks; ++rank) {
        displs[rank] = total;
        total += counts[rank];
      }
      u0_glob.SetSize(total);
      MPI_Allgatherv(
          u0_true.GetData(), ltdof, mfem::MPITypeMap<mfem_mgis::real>::mpi_type,
          u0_glob.GetData(), counts.data(), displs.data(),
          mfem::MPITypeMap<mfem_mgis::real>::mpi_type, fespace.GetComm());
      u0_global = &u0_glob;
    }
#endif /* MFEM_USE_MPI */
    std::vector<mfem::Vector> dd(constraints.size());
    std::vector<const mfem::Vector*> rhs(constraints.size());
    for (std::size_t k = 0; k != constraints.size(); ++k) {
      const auto& Bc = constraints[k]->getConstraintMatrix();
      dd[k].SetSize(Bc.Height());
      // a constraint may have no local row, and its matrix may then have no
      // column either, see AbstractConstraint::getGlobalRows
      if (Bc.Height() != 0) {
        Bc.Mult(u0_true, dd[k]);
      }
      const auto& d1 = constraints[k]->getConstraintRHS();
      for (int r = 0; r != Bc.Height(); ++r) {
        dd[k][r] = d1[r] - dd[k][r];
      }
      rhs[k] = &dd[k];
    }
    // right-hand side of the global rows: the increment of the imposed value
    // with respect to the current solution, as for the local rows
    std::vector<mfem::Vector> ddg(constraints.size());
    std::vector<const mfem::Vector*> global_rhs(constraints.size());
    for (std::size_t k = 0; k != constraints.size(); ++k) {
      const auto* const G = constraints[k]->getGlobalRows().get();
      if (G == nullptr) {
        continue;
      }
      ddg[k].SetSize(G->Height());
      G->Mult(*u0_global, ddg[k]);
      const auto& dg1 = constraints[k]->getGlobalRowsRHS();
      for (int r = 0; r != G->Height(); ++r) {
        ddg[k][r] = dg1[r] - ddg[k][r];
      }
      global_rhs[k] = &ddg[k];
    }
    auto g = mfem::Vector(N_true);
    enforcement.particularSolution(rhs, global_rhs, g);
    // the prediction is an iteration of the constrained Newton solver which
    // starts from u_0 + g. The projected residual r_p is T^T (B + A g), where B
    // is the residual of the problem at u_0 for the loads at the end of the
    // time step, completed by the contribution T^T M^T (lambda - W d~) of the
    // constraints enforced by Lagrange multipliers, see
    // `ConstrainedNewtonSolver::computeResidual`
    const auto R = enforcement.multiplier_matrix.Height();
    mfem::Vector r(N_true);
    A.Mult(g, r);
    r += B;
    // snapshot of the residual at the beginning of the time step, before the
    // friction loads are added: it feeds the reference norm, which must not
    // be cancelled down to round-off by the friction loads, see below
    auto r_pre_fric = r;
    // === the friction contributions of the contact constraints involving
    // friction are added to the prediction residual and to the prediction
    // stiffness, see issue #593. The saturated loads of the slipping nodes
    // enter the residual, and the consistent friction tangent enters the
    // stiffness. The friction state has been initialized from the solution at
    // the beginning of the time step, see
    // NonLinearEvolutionProblemImplementationBase::setup: the stick/slip
    // statuses are the converged ones and the directions of the friction
    // forces are frozen, hence the tangent currently vanishes. The normal
    // forces which set the friction bound are the multipliers of the
    // constraints enforced by Lagrange multipliers, warm started by the
    // previous resolution, and a back-computed estimate for the constraints
    // enforced by elimination, recovered from the raw residual of the
    // prediction, the estimate of the solver not being available at
    // prediction time
    mfem::SparseMatrix* friction_tangent = nullptr;
    auto friction_tangent_storage = std::unique_ptr<mfem::SparseMatrix>{};
    auto has_friction_contacts = false;
    auto has_elimination_friction_contacts = false;
    for (const auto& c : constraints) {
      if (const auto* const contact =
              dynamic_cast<const ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          has_friction_contacts = true;
          if (c->getStrategy() == Strategy::Elimination) {
            has_elimination_friction_contacts = true;
          }
        }
      }
    }
    if (has_friction_contacts) {
      // the friction forces are evaluated at the beginning of the time step
      auto friction_forces = mfem::Vector(N_true);
      friction_forces = 0.0;
      friction_tangent_storage =
          std::make_unique<mfem::SparseMatrix>(N_true, N_true);
      auto estimate = mfem::Vector{};
      if (has_elimination_friction_contacts) {
        // the normal forces of the constraints enforced by elimination are
        // back-computed from the raw residual, as the multiplier estimate of
        // the constrained Newton solver is not available at prediction time
        backComputeMultipliers(constraints, enforcement, r, estimate);
      }
      auto friction_success = addFrictionContributions(
          ctx, constraints, u0_true, friction_forces,
          *friction_tangent_storage, enforcement,
          has_elimination_friction_contacts ? &estimate : nullptr);
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // the failure may be detected by some processes only: it is
        // synchronized, else the failing process would return while the
        // others enter the collective assembly
        friction_success = isTrueOnAllProcesses(fed, friction_success);
      }
#endif /* MFEM_USE_MPI */
      if (!friction_success) {
        return ctx.registerErrorMessage(
            "computePrediction: the friction contributions could not be "
            "added");
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // in parallel computations, the essential degrees of freedom are
        // primary degrees of freedom: their residual, zeroed by the
        // prediction system, must not receive the friction forces, which
        // the essential boundary conditions balance, as in
        // ConstrainedNewtonSolver::computeResidual
        for (const auto i : essential_dofs) {
          friction_forces[i] = real{0};
        }
      }
#endif /* MFEM_USE_MPI */
      r += friction_forces;
      // the decision to reduce and add the friction tangent in
      // reducedJacobianParallel is collective: it must be the same on all
      // the processes, a process whose friction tangent vanishes, e.g.
      // because all its contacted nodes stick, carrying an empty matrix,
      // which contributes nothing to the sum, as in
      // ConstrainedNewtonSolver::getJacobian
      auto local_tangent =
          (friction_tangent_storage->MaxNorm() != real{}) ? 1 : 0;
      auto any_tangent = local_tangent;
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        any_tangent = isTrueOnAnyProcess(fespace.GetComm(), local_tangent != 0)
                          ? 1
                          : 0;
      }
#endif /* MFEM_USE_MPI */
      if (any_tangent != 0) {
        // finalize the friction tangent and strip the essential degrees of
        // freedom from it in parallel computations, as in the solver
        finalizeFrictionTangent(*friction_tangent_storage, essential_dofs,
                                parallel);
        friction_tangent = friction_tangent_storage.get();
      }
    }
    // the branch must be the same on all the processes, else the collective
    // calls would not be synchronized: a process may own no multiplier row
    // even though another process does, e.g. when the rows of a constraint
    // are distributed over the processes
    auto has_multipliers = R != 0;
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      has_multipliers = isTrueOnAnyProcess(fespace.GetComm(), has_multipliers);
    }
#endif /* MFEM_USE_MPI */
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      if (has_multipliers) {
        // same characteristic stiffness as
        // `ConstrainedNewtonSolver::computeMultiplierRowStiffnesses`: the
        // reference norm must weigh the multiplier constraints with the
        // stiffness of their own degrees of freedom, row by row, the remote
        // columns of the extra rows being gathered with an allgatherv, see
        // ConstraintEnforcement::computeMultiplierRowStiffnesses
        enforcement.computeMultiplierRowStiffnesses(ctx, fespace.GetComm(), A);
      }
    } else
#endif /* MFEM_USE_MPI */
      if (R != 0) {
        // same characteristic stiffness as
        // `ConstrainedNewtonSolver::computeMultiplierRowStiffnesses`: the
        // reference norm must weigh the multiplier constraints with the
        // stiffness of their own degrees of freedom
        auto diagonal = mfem::Vector{};
        A.GetDiag(diagonal);
        enforcement.computeMultiplierRowStiffnesses(diagonal);
      }
    // the augmented multiplier contribution of the constraints enforced by
    // Lagrange multipliers, which is processor-local. Its transpose product
    // completes the residual, which is the right-hand side of the prediction
    mfem::Vector v;
    if (R != 0) {
      v = enforcement.multipliers;
      for (int row = 0; row != R; ++row) {
        v[row] -= enforcement.getMultiplierRowWeight(row) *
                  enforcement.lifted_multiplier_rhs[row];
      }
    }
    // the product is carried by the parallel multiplier matrix when some
    // row has remote columns, see multiplierTransposeAction and issue
    // #572. It is called unconditionally in parallel computations, as it
    // is collective in that case, even on a process owning no multiplier
    // row
    //
    // The reference norm is the norm of the residual at the beginning of the
    // time step, before the friction loads are added: the friction loads and
    // the constraint lifting can cancel it down to round-off, when the
    // beginning-of-step state is in equilibrium with the carried-over
    // friction, e.g. a time step at constant load after a slip, and a
    // round-off-level reference norm would make the convergence goal
    // unreachable, the Newton residual stalling at the machine precision
    // above it, see issue #593. The reactions of the constraints and the
    // essential degrees of freedom, which are not primary degrees of freedom
    // in sequential computations, are excluded from it
    mfem::Vector r_ref = r_pre_fric;
    enforcement.multiplierTransposeAction(v, r_ref);
    auto r_p_ref =
        mfem::Vector(parallel ? N_true : enforcement.primaryDofs().Size());
    enforcement.projectTranspose(r_ref, r_p_ref);
    const auto norm = [&r_p_ref, &fespace, &essential_dofs] {
      if constexpr (parallel) {
        for (const auto i : essential_dofs) {
          r_p_ref[i] = real{0};
        }
        return std::sqrt(
            mfem::InnerProduct(fespace.GetComm(), r_p_ref, r_p_ref));
      } else {
        return std::sqrt(mfem::InnerProduct(r_p_ref, r_p_ref));
      }
    }();
    // the residual of the prediction system: completed by the friction loads
    // added to r above, and by the augmented multiplier contribution
    mfem::Vector r_norm = r;
    enforcement.multiplierTransposeAction(v, r_norm);
    auto r_p =
        mfem::Vector(parallel ? N_true : enforcement.primaryDofs().Size());
    enforcement.projectTranspose(r_norm, r_p);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      // the essential degrees of freedom are excluded from the right-hand side
      // of the prediction system: their values are imposed exactly afterwards
      for (const auto i : essential_dofs) {
        r_p[i] = real{0};
      }
    }
#endif /* MFEM_USE_MPI */
    // same choice of the linear solver as the constrained Newton solver: the
    // elimination linear solver of the problem when present, the main one
    // otherwise, for the reduced system arising from the elimination of the
    // constraints; the coupled KKT system is solved with the main linear
    // solver, or the one selected by the LinearSolver method parameter, see
    // `ConstrainedNewtonSolver::getCorrectionLinearSolver`
    auto* const elimination_solver = p.getEliminationLinearSolver().get();
    auto& reduced_solver =
        has_multipliers
            ? enforcement.getLinearSolver(ls)
            : enforcement.getLinearSolver(
                  (elimination_solver != nullptr) ? *elimination_solver : ls);
    // increment of the primary degrees of freedom
    auto du_p = mfem::Vector(r_p.Size());
    if ((!parallel) && (r_p.Size() == 0)) {
      // all the degrees of freedom are imposed by the constraints and by the
      // Dirichlet boundary conditions: the increment is `g`
    } else if (!has_multipliers) {
      // no multiplier constraint: the prediction is the solution of the
      // reduced system
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        // the consistent friction tangent of the slipping nodes, if any, is
        // reduced with the same elimination operator and added to the
        // reduced jacobian, as in ConstrainedNewtonSolver::getJacobian
        reduced_solver.SetOperator(
            *enforcement.reducedJacobianParallel(A, friction_tangent));
#endif /* MFEM_USE_MPI */
      } else {
        auto* const J_red = enforcement.reducedJacobian(A);
        if (friction_tangent != nullptr) {
          enforcement.addToReducedJacobian(*friction_tangent);
        }
        reduced_solver.SetOperator(*J_red);
      }
      r_p *= real{-1};
      reduced_solver.Mult(r_p, du_p);
      clearHypreErrors();
      // check for convergence
      if ((!discardLinearSolverFailure) && (!hasConverged(reduced_solver))) {
        return ctx.registerErrorMessage("linear solver did not converge");
      }
    } else {
      // multiplier constraints: the coupled KKT system is solved. In parallel
      // computations, the multiplier unknowns are interleaved with the
      // degrees of freedom of the process owning their constraint rows, see
      // ConstraintEnforcement::assembleCoupledSystemParallel
      if constexpr (parallel) {
#ifdef MFEM_USE_MPI
        enforcement.prepareProjector(A);
        // the consistent friction tangent of the slipping nodes, if any, is
        // reduced with the same elimination operator and added to the
        // reduced jacobian, as in ConstrainedNewtonSolver::getJacobian
        auto* J_red = enforcement.reducedJacobianParallel(A, friction_tangent);
        mfem::Vector b_coupled;
        // the right-hand side is the one of the sequential branch: the
        // projected residual completed by the contribution of the current
        // multipliers, whose transpose product is carried by the parallel
        // multiplier matrix. The unknowns of the multiplier block are then the
        // increments of the multipliers. This is required by the friction
        // coupling, which is the derivative of the friction loads with respect
        // to the multipliers: these loads, evaluated with the current
        // multipliers, are already in the residual, and an unknown equal to
        // the whole multipliers would count them twice.
        // The second block right-hand side is the lifted right-hand side `d~`:
        // the particular solution is passed as the current estimate of the
        // unknowns, so that `d_M - M u` reduces to `d~`, while the slip
        // direction of the friction coupling is evaluated at the beginning of
        // the time step, where the friction loads of the prediction are
        // evaluated, see finding 6.1 of the audit of the RigidBodyContact code
        auto K = enforcement.assembleCoupledSystemParallel(
            ctx, *J_red, r_p, g, b_coupled, &u0_true);
        if (K == nullptr) {
          // the coupled KKT system could not be assembled, see the A10 audit
          // finding
          std::ignore = ctx.registerErrorMessage(
              "computePrediction: the coupled KKT system could not be "
              "assembled");
          return {};
        }
        reduced_solver.SetOperator(*K);
        auto x_coupled = mfem::Vector(N_true + R);
        reduced_solver.Mult(b_coupled, x_coupled);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) && (!hasConverged(reduced_solver))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        // the predicted Lagrange multipliers warm start the next resolution, as
        // in the sequential branch
        for (int row = 0; row != R; ++row) {
          enforcement.multipliers[row] +=
              enforcement.getMultiplierRowScale(row) * x_coupled[N_true + row];
        }
        for (int i = 0; i != du_p.Size(); ++i) {
          du_p[i] = x_coupled[i];
        }
#endif /* MFEM_USE_MPI */
      } else {
        // the prediction solves the coupled KKT system
        //   [[T^T A T + B^T W B, B^T S], [S B, 0]] [du_p; S^-1 dlambda]
        //     = [-r_p; S (d~ - B u_p)],
        // where the multiplier rows are weighted and scaled, so that the
        // system is well conditioned for the iterative linear solvers whatever
        // the units. The right-hand side passed to the enforcement being the
        // increment of the imposed values, the increment of the unknowns is
        // computed from zero: a null solution is passed, while the slip
        // direction of the friction coupling is evaluated at the beginning of
        // the time step, where the friction loads of the prediction are
        // evaluated, see finding 6.1 of the audit of the RigidBodyContact code
        mfem::SparseMatrix A_coupled;
        mfem::Vector b_coupled;
        auto u_null = mfem::Vector(N_true);
        u_null = 0.0;
        auto* const J_red = enforcement.reducedJacobian(A);
        if (friction_tangent != nullptr) {
          // the consistent friction tangent of the slipping nodes is added
          // to the reduced jacobian, as in
          // ConstrainedNewtonSolver::getJacobian
          enforcement.addToReducedJacobian(*friction_tangent);
        }
        enforcement.assembleCoupledSystem(*J_red, r_p, u_null, A_coupled,
                                          b_coupled, &u0_true);
        reduced_solver.SetOperator(A_coupled);
        auto x_coupled = mfem::Vector(r_p.Size() + R);
        reduced_solver.Mult(b_coupled, x_coupled);
        clearHypreErrors();
        // check for convergence
        if ((!discardLinearSolverFailure) && (!hasConverged(reduced_solver))) {
          return ctx.registerErrorMessage("linear solver did not converge");
        }
        for (int i = 0; i != du_p.Size(); ++i) {
          du_p[i] = x_coupled[i];
        }
        // the predicted Lagrange multipliers warm start the next resolution
        for (int row = 0; row != R; ++row) {
          enforcement.multipliers[row] +=
              enforcement.getMultiplierRowScale(row) *
              x_coupled[du_p.Size() + row];
        }
      }
    }
    // the increment of the unknowns is g + T du_p, and `mdu` is its opposite,
    // as the solution at the end of the time step is u_0 - mdu
    enforcement.lift(du_p, X);
    X += g;
    X *= real{-1};
    // an iterative linear solver only approximates the imposed increments,
    // which are known exactly
    for (const auto i : essential_dofs) {
      X[i] = mdu_values[i];
    }
    a.RecoverFEMSolution(X, b, *mdu);
    return PredictionResult<parallel>{.mdu = std::move(mdu),
                                      .initial_residual_norm = norm};
  }  // end of computePrediction

  template <bool parallel>
  [[nodiscard]] static std::optional<real> computePredictionStep(
      Context &ctx,
      NonLinearEvolutionProblemImplementationBase &p,
      AbstractNonLinearSolver &s,
      LinearSolver &ls,
      const real t,
      const real dt) noexcept {
    const auto oresult = computePrediction<parallel>(
        ctx, p, ls, t, dt, s.isLinearSolverFailureDiscarded());
    // the linear solver has been used as the solver of the prediction system:
    // the wiring of the nonlinear solver is restored
    s.setLinearSolver(ls);
    if (isInvalid(oresult)) {
      // the prediction may have built the enforcement data with rows which
      // the solver does not know: they must not be considered up to date by
      // the next resolution
      p.getConstraintEnforcement().reset();
      return {};
    }
    auto& u0 = p.getUnknowns(bts);
    auto& u1 = p.getUnknowns(ets);
    u1 = u0;
    u1 -= oresult->mdu->GetTrueVector();
    const auto onorm = oresult->initial_residual_norm;
    // the residual norm of the prediction can vanish, e.g. for a problem
    // without external load whose state at the beginning of the time step
    // is in equilibrium, as a problem loaded only by multi-point
    // constraints, which the unconstrained linearized predictor ignores:
    // the reference norm is then left unset and the default L2 criterion
    // uses the residual evaluated at the first iteration
    if ((onorm > real{}) && !s.setGlobalResidualReferenceNorm(ctx, onorm)) {
      p.getConstraintEnforcement().reset();
      return {};
    }
    return onorm;
  }  // end of computePredictionStep

  std::optional<real> NonLinearSolverBase::computePrediction(
      Context &ctx, const real t, const real dt) noexcept {
    auto* const linear_solver = this->problem.getLinearSolver().get();
    if (linear_solver == nullptr) {
      return ctx.registerErrorMessage("linear solver not initialized");
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      return computePredictionStep<true>(ctx, this->problem, *this,
                                         *linear_solver, t, dt);
    }
#endif /* MFEM_USE_MPI */
    return computePredictionStep<false>(ctx, this->problem, *this,
                                        *linear_solver, t, dt);
  }  // end of computePrediction

  NonLinearSolverBase::~NonLinearSolverBase() = default;

}  // end of namespace mfem_mgis
