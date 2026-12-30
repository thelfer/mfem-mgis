/*!
 * \file   src/NewtonSolver.cxx
 * \brief  This file implements the `NewtonSolver` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <utility>
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  NewtonSolver::NewtonSolver(NonLinearEvolutionProblemImplementation<true>& p)
      : AbstractNonLinearSolver(p),
        problem(p),
        constrained_solver(std::make_unique<ConstrainedNewtonSolver>(p)),
        unconstrained_solver(std::make_unique<UnconstrainedNewtonSolver>(p)) {
    this->height = p.Height();
    this->width = p.Width();
  }  // end of NewtonSolver

#endif /* MFEM_USE_MPI */

  NewtonSolver::NewtonSolver(NonLinearEvolutionProblemImplementation<false>& p)
      : AbstractNonLinearSolver(p),
        problem(p),
        constrained_solver(std::make_unique<ConstrainedNewtonSolver>(p)),
        unconstrained_solver(std::make_unique<UnconstrainedNewtonSolver>(p)) {
    this->height = p.Height();
    this->width = p.Width();
  }  // end of NewtonSolver

  AbstractNonLinearSolver& NewtonSolver::activeSolver() const noexcept {
    if (this->problem.getConstraints().empty()) {
      return *(this->unconstrained_solver);
    }
    return *(this->constrained_solver);
  }  // end of activeSolver

  void NewtonSolver::Mult(const mfem::Vector& b, mfem::Vector& x) const {
    auto& active = this->activeSolver();
    active.Mult(b, x);
    // the statistics collected by the inner solver are copied to the facade,
    // as the problem reads them from the solver it owns
    this->converged = active.GetConverged();
    this->final_iter = active.GetNumIterations();
    this->final_norm = active.GetFinalNorm();
  }  // end of Mult

  bool NewtonSolver::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
    // the constrained solver supports all the parameters of the unconstrained
    // one: it reports the invalid parameters, once
    return this->constrained_solver->setSolverParameters(ctx, params) &&
           this->unconstrained_solver->setSolverParameters(
               ctx,
               remove(params,
                      ConstrainedNewtonSolver::getSpecificParametersList()));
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

  size_type NewtonSolver::getActiveSetIterations() const noexcept {
    // the active inner solver carries the active-set iteration count; the
    // unconstrained solver does not enforce unilateral constraints and returns
    // the default value of 0
    return this->activeSolver().getActiveSetIterations();
  }  // end of NewtonSolver::getActiveSetIterations

  void NewtonSolver::revert() noexcept {
    // the constrained inner solver holds the warm-start solution used to
    // recover the Lagrange multipliers; it is the one which must be
    // invalidated. The unconstrained inner solver caches no such state, see
    // the H3 audit finding
    this->constrained_solver->revert();
  }  // end of NewtonSolver::revert

  void NewtonSolver::processAdditionalConvergenceCriterionAfterPrediction(
      Context& ctx) noexcept {
    // the hook is called once, by the active inner solver only, since the
    // registered criteria are shared by both inner solvers
    this->activeSolver().processAdditionalConvergenceCriterionAfterPrediction(
        ctx);
  }  // end of processAdditionalConvergenceCriterionAfterPrediction

  void NewtonSolver::processAdditionalConvergenceCriterionPrepareStep(
      Context& ctx) noexcept {
    // the hook is called once, by the active inner solver only, since the
    // registered criteria are shared by both inner solvers
    this->activeSolver().processAdditionalConvergenceCriterionPrepareStep(ctx);
  }  // end of processAdditionalConvergenceCriterionPrepareStep

  bool NewtonSolver::checkSetup(Context& ctx) noexcept {
    // the checks are performed by the active inner solver, see
    // NonLinearSolverBase::checkSetup: their verdict does not depend on the
    // inner solver, since the multi-point constraints and the linear solvers
    // are the ones of the problem
    return this->activeSolver().checkSetup(ctx);
  }  // end of checkSetup

  std::optional<real> NewtonSolver::computePrediction(
      Context& ctx, const real t, const real dt) noexcept {
    // the prediction is performed by the active inner solver, see
    // NonLinearSolverBase::computePrediction: it does not depend on the inner
    // solver, since the unknowns, the constraints and the linear solvers are
    // the ones of the problem
    return this->activeSolver().computePrediction(ctx, t, dt);
  }  // end of computePrediction

  bool NewtonSolver::setGlobalResidualReferenceNorm(
      Context& ctx, const real v) noexcept {
    // the registered criteria are shared by both inner solvers
    return this->activeSolver().setGlobalResidualReferenceNorm(ctx, v);
  }  // end of setGlobalResidualReferenceNorm

  void NewtonSolver::unsetGlobalResidualReferenceNorm() noexcept {
    this->activeSolver().unsetGlobalResidualReferenceNorm();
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
    if (this->problem.getConstraints().empty()) {
      return ctx.registerErrorMessage(
          "NewtonSolver::getLagrangeMultipliers: the problem has no "
          "multi-point constraint");
    }
    return this->constrained_solver->getLagrangeMultipliers(ctx, lambda);
  }  // end of getLagrangeMultipliers

  bool NewtonSolver::areMultiPointConstraintsEnforced() const noexcept {
    return true;
  }  // end of areMultiPointConstraintsEnforced

  NewtonSolver::~NewtonSolver() = default;

}  // end of namespace mfem_mgis
