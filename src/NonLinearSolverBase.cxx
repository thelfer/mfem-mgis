/*!
 * \file   src/NonLinearSolverBase.cxx
 * \brief  This file implements the `NonLinearSolverBase` class
 * \author Thomas Helfer
 * \date   29/03/2021
 */

#include <array>
#include <iomanip>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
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
      : AbstractNonLinearSolver(p) {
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
      : AbstractNonLinearSolver(p) {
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

  NonLinearSolverBase::~NonLinearSolverBase() = default;

}  // end of namespace mfem_mgis
