/*!
 * \file   src/AbstractNonLinearSolver.cxx
 * \brief  This file implements the `AbstractNonLinearSolver` class
 * \author Thomas Helfer
 * \date   20/09/2026
 */

#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  AbstractNonLinearSolver::AbstractNonLinearSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : IterativeSolver(p.getFiniteElementSpace().GetComm()) {
  }  // end of AbstractNonLinearSolver

#endif /* MFEM_USE_MPI */

  AbstractNonLinearSolver::AbstractNonLinearSolver(
      NonLinearEvolutionProblemImplementation<false>&) {
  }  // end of AbstractNonLinearSolver

  AbstractNonLinearSolver::~AbstractNonLinearSolver() = default;

  void AbstractNonLinearSolver::revert() noexcept {
  }  // end of AbstractNonLinearSolver::revert

  bool AbstractNonLinearSolver::areMultiPointConstraintsEnforced()
      const noexcept {
    return false;
  }  // end of areMultiPointConstraintsEnforced

  bool AbstractNonLinearSolver::getLagrangeMultipliers(
      Context& ctx, mfem::Vector&) const noexcept {
    return ctx.registerErrorMessage(
        "getLagrangeMultipliers: the Lagrange multipliers of the multi-point "
        "constraints are only available when the constraints are enforced by "
        "the nonlinear solver, such as the 'Newton' (default) or "
        "'ConstrainedNewton' solvers");
  }  // end of getLagrangeMultipliers

  size_type AbstractNonLinearSolver::getActiveSetIterations() const noexcept {
    // the default implementation returns 0: the solvers enforcing unilateral
    // constraints, such as ConstrainedNewtonSolver, override it
    return 0;
  }  // end of getActiveSetIterations

}  // end of namespace mfem_mgis
