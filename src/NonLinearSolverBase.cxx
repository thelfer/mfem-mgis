/*!
 * \file   src/NonLinearSolverBase.cxx
 * \brief  This file implements the `NonLinearSolverBase` class
 * \author Thomas Helfer
 * \date   29/03/2021
 */

#include <array>
#include <iomanip>
#include <tuple>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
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
    if (!checkParameters(ctx, params, allowed_parameters)) {
      return false;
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
      this->convergence_criterion = std::move(criterion);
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
    if (this->convergence_criterion != nullptr) {
      // the criterion is responsible for checking the given value
      if (!this->convergence_criterion->setGlobalResidualReferenceNorm(ctx,
                                                                       v)) {
        return false;
      }
      // the value is mirrored to keep `GetInitialNorm` and the logging
      // consistent
      this->global_residual_reference_norm = v;
      return true;
    }
    if (v <= 0) {
      return ctx.registerErrorMessage(
          "non positive value given for the reference norm of the residual");
    }
    this->global_residual_reference_norm = v;
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void NonLinearSolverBase::unsetGlobalResidualReferenceNorm() noexcept {
    if (this->convergence_criterion != nullptr) {
      this->convergence_criterion->unsetGlobalResidualReferenceNorm();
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

  void NonLinearSolverBase::addAdditionalConvergenceCriterion(std::shared_ptr<AbstractAdditionalConvergenceCriterion> cv_check) {
    auto profiler = this->ctx_ptr != nullptr 
        ? this->ctx_ptr->startNewProfiling("NS::addAdditionalConvergenceCriterion", this->ctx_ptr->isProfilingEnabled())
        : mgis::ProfilingSection{};
    this->acc_actions.push_back(std::move(cv_check));
  } // end of addAdditionalConvergenceCriterion

  std::optional<bool> NonLinearSolverBase::processAdditionalConvergenceCriterionCheck(Context& ctx, const AbstractAdditionalConvergenceCriterion::CheckArguments& s) const  {
    auto profiler = this->ctx_ptr != nullptr 
        ? this->ctx_ptr->startNewProfiling("NS::processAdditionalConvergenceCriterionCheck", this->ctx_ptr->isProfilingEnabled())
        : mgis::ProfilingSection{};
    bool cv = s.converged;
    bool failure = false;
    // a->check must be called (for each element of the list, in case it manipulates some values as a side effect)
      for (auto& a : this->acc_actions) {
          std::optional<bool> result = a->check(ctx,s);
          if (isInvalid(result)) {
            // `std::nullopt` means that the criterion could not be evaluated
            // (see the contract of
            // `AbstractAdditionalConvergenceCriterion::check`): the solver
            // stops iterating and reports non-convergence. An error message is
            // registered here as a safety net, in case the implementation
            // forgot to register a more explicit one. The remaining criteria
            // are still called, since they may manipulate some values as a
            // side effect.
            std::ignore = ctx.registerErrorMessage(
                "failed to check an additional convergence criterion");
            failure = true;
          } else {
            cv = cv && *result; 
          }
      }
#ifdef MFEM_USE_MPI
    if (!this->acc_actions.empty() && (this->comm != MPI_COMM_NULL)) {
      // the convergence state must be the same on all processes, since the
      // solver decides from it whether to iterate again (see the contract of
      // `AbstractAdditionalConvergenceCriterion::check`). The results are
      // therefore synchronized: the check fails as soon as one process fails
      // to evaluate one criterion (obtained by reducing the negation with a
      // logical AND), and convergence requires that all processes agree
      failure = !isTrueOnAllProcesses(this->comm, !failure);
      cv = isTrueOnAllProcesses(this->comm, cv);
    }
#endif /* MFEM_USE_MPI */
    if (failure) {
      return {};
    }
    return cv;
  }  // end of processAdditionalConvergenceCriterionCheck

  void NonLinearSolverBase::processAdditionalConvergenceCriterionReset()  {
    // auto profiler = this->ctx_ptr != nullptr 
    //     ? this->ctx_ptr->startNewProfiling("NS::processAdditionalConvergenceCriterionReset", this->ctx_ptr->isProfilingEnabled())
    //     : mgis::ProfilingSection{};
    for (auto& a : this->acc_actions) {
      a->reset();
    }
  }  // end of processAdditionalConvergenceCriterionReset
  
  void NonLinearSolverBase::processAdditionalConvergenceCriterionHelper()  {
    // auto profiler = this->ctx_ptr != nullptr 
    //     ? this->ctx_ptr->startNewProfiling("NS::processAdditionalConvergenceCriterionHelper", this->ctx_ptr->isProfilingEnabled())
    //     : mgis::ProfilingSection{};
    for (auto& a : this->acc_actions) {
      a->helper();
    }
  }  // end of processAdditionalConvergenceCriterionHelper
  NonLinearSolverBase::~NonLinearSolverBase() = default;

}  // end of namespace mfem_mgis
