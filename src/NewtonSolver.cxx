/*!
 * \file   src/NewtonSolver.cxx
 * \brief  This file implements the `NewtonSolver` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <utility>
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  NewtonSolver::NewtonSolver(NonLinearEvolutionProblemImplementation<true>& p)
      : AbstractNonLinearSolver(p),
        problem_ptr(&p),
        constrained_solver(std::make_unique<ConstrainedNewtonSolver>(p)),
        unconstrained_solver(std::make_unique<UnconstrainedNewtonSolver>(p)) {}

#endif /* MFEM_USE_MPI */

  NewtonSolver::NewtonSolver(NonLinearEvolutionProblemImplementation<false>& p)
      : AbstractNonLinearSolver(p),
        problem_ptr(&p),
        constrained_solver(std::make_unique<ConstrainedNewtonSolver>(p)),
        unconstrained_solver(std::make_unique<UnconstrainedNewtonSolver>(p)) {}

  const AbstractNonLinearSolver& NewtonSolver::activeSolver() const noexcept {
    return this->problem_ptr->getConstraints().empty()
               ? static_cast<const AbstractNonLinearSolver&>(
                     *this->unconstrained_solver)
               : static_cast<const AbstractNonLinearSolver&>(
                     *this->constrained_solver);
  }  // end of activeSolver

  void NewtonSolver::Mult(const mfem::Vector& b, mfem::Vector& x) const {
    auto& active =
        this->problem_ptr->getConstraints().empty()
            ? static_cast<AbstractNonLinearSolver&>(*this->unconstrained_solver)
            : static_cast<AbstractNonLinearSolver&>(*this->constrained_solver);
    active.Mult(b, x);
    // the statistics collected by the inner solver are copied to the facade,
    // as the problem reads them from the solver it owns
    this->converged = active.GetConverged();
    this->final_iter = active.GetNumIterations();
    this->final_norm = active.GetFinalNorm();
  }  // end of Mult

  bool NewtonSolver::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
    const auto c1 =
        this->constrained_solver->setSolverParameters(ctx, params);
    const auto c2 =
        this->unconstrained_solver->setSolverParameters(ctx, params);
    return c1 && c2;
  }  // end of setSolverParameters

  bool NewtonSolver::isLinearSolverFailureDiscarded() const noexcept {
    return this->unconstrained_solver->isLinearSolverFailureDiscarded();
  }  // end of isLinearSolverFailureDiscarded

  void NewtonSolver::setLinearSolver(LinearSolver& s) noexcept {
    this->constrained_solver->setLinearSolver(s);
    this->unconstrained_solver->setLinearSolver(s);
  }  // end of setLinearSolver

  void NewtonSolver::addNewUnknownsEstimateActions(
      std::function<bool(const mfem::Vector&)> a) noexcept {
    this->constrained_solver->addNewUnknownsEstimateActions(a);
    this->unconstrained_solver->addNewUnknownsEstimateActions(a);
  }  // end of addNewUnknownsEstimateActions

  void NewtonSolver::addAdditionalConvergenceCriterion(
      std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
      noexcept {
    this->constrained_solver->addAdditionalConvergenceCriterion(criterion);
    this->unconstrained_solver->addAdditionalConvergenceCriterion(criterion);
  }  // end of addAdditionalConvergenceCriterion

  bool NewtonSolver::processAdditionalConvergenceCriterionIsSatisfied(
      Context& ctx, const bool base_converged,
      const AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
      const noexcept {
    return this->activeSolver()
        .processAdditionalConvergenceCriterionIsSatisfied(ctx, base_converged,
                                                          s);
  }  // end of processAdditionalConvergenceCriterionIsSatisfied

  void NewtonSolver::processAdditionalConvergenceCriterionAfterPrediction(
      Context& ctx) noexcept {
    // the hook is called once, by the active inner solver only, since the
    // registered criteria are shared by both inner solvers
    if (this->problem_ptr->getConstraints().empty()) {
      this->unconstrained_solver
          ->processAdditionalConvergenceCriterionAfterPrediction(ctx);
    } else {
      this->constrained_solver
          ->processAdditionalConvergenceCriterionAfterPrediction(ctx);
    }
  }  // end of processAdditionalConvergenceCriterionAfterPrediction

  void NewtonSolver::processAdditionalConvergenceCriterionPrepareStep(
      Context& ctx) noexcept {
    // the hook is called once, by the active inner solver only, since the
    // registered criteria are shared by both inner solvers
    if (this->problem_ptr->getConstraints().empty()) {
      this->unconstrained_solver
          ->processAdditionalConvergenceCriterionPrepareStep(ctx);
    } else {
      this->constrained_solver->processAdditionalConvergenceCriterionPrepareStep(
          ctx);
    }
  }  // end of processAdditionalConvergenceCriterionPrepareStep

  bool NewtonSolver::setGlobalResidualReferenceNorm(
      Context& ctx, const real v) noexcept {
    const auto c1 = this->constrained_solver->setGlobalResidualReferenceNorm(
        ctx, v);
    const auto c2 = this->unconstrained_solver->setGlobalResidualReferenceNorm(
        ctx, v);
    return c1 && c2;
  }  // end of setGlobalResidualReferenceNorm

  void NewtonSolver::unsetGlobalResidualReferenceNorm() noexcept {
    this->constrained_solver->unsetGlobalResidualReferenceNorm();
    this->unconstrained_solver->unsetGlobalResidualReferenceNorm();
  }  // end of unsetGlobalResidualReferenceNorm

  real NewtonSolver::GetInitialNorm() const noexcept {
    return this->activeSolver().GetInitialNorm();
  }  // end of GetInitialNorm

  void NewtonSolver::setContext(Context& ctx) noexcept {
    this->constrained_solver->setContext(ctx);
    this->unconstrained_solver->setContext(ctx);
  }  // end of setContext

  void NewtonSolver::unsetContext() noexcept {
    this->constrained_solver->unsetContext();
    this->unconstrained_solver->unsetContext();
  }  // end of unsetContext

  std::vector<Parameter> NewtonSolver::getIterationsInformation()
      const noexcept {
    return this->activeSolver().getIterationsInformation();
  }  // end of getIterationsInformation

  bool NewtonSolver::getLagrangeMultipliers(
      Context& ctx, mfem::Vector& lambda) const noexcept {
    if (this->problem_ptr->getConstraints().empty()) {
      return ctx.registerErrorMessage(
          "NewtonSolver::getLagrangeMultipliers: the problem has no "
          "multi-point constraint");
    }
    return this->constrained_solver->getLagrangeMultipliers(ctx, lambda);
  }  // end of getLagrangeMultipliers

  NewtonSolver::~NewtonSolver() = default;

}  // end of namespace mfem_mgis