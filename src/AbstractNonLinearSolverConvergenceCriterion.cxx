/*!
 * \file   src/AbstractNonLinearSolverConvergenceCriterion.cxx
 * \brief  This file implements the
 * `AbstractNonLinearSolverConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
 */

#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx"

namespace mfem_mgis {

  bool AbstractNonLinearSolverConvergenceCriterion::setGlobalResidualReferenceNorm(
      Context&, const real) noexcept {
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void AbstractNonLinearSolverConvergenceCriterion::unsetGlobalResidualReferenceNorm() noexcept {
  }  // end of unsetGlobalResidualReferenceNorm

  std::optional<real>
  AbstractNonLinearSolverConvergenceCriterion::getGlobalResidualReferenceNorm()
      const noexcept {
    return std::nullopt;
  }  // end of getGlobalResidualReferenceNorm

  bool AbstractNonLinearSolverConvergenceCriterion::setRelativeTolerance(
      Context& ctx, const real) noexcept {
    return ctx.registerErrorMessage(
        "the convergence criterion does not support the RelativeTolerance "
        "parameter");
  }  // end of setRelativeTolerance

  bool AbstractNonLinearSolverConvergenceCriterion::setAbsoluteTolerance(
      Context& ctx, const real) noexcept {
    return ctx.registerErrorMessage(
        "the convergence criterion does not support the AbsoluteTolerance "
        "parameter");
  }  // end of setAbsoluteTolerance

  void AbstractNonLinearSolverConvergenceCriterion::prepareStep(
      Context&) noexcept {
  }  // end of prepareStep

  void AbstractNonLinearSolverConvergenceCriterion::afterPrediction(
      Context&) noexcept {
  }  // end of afterPrediction

  AbstractNonLinearSolverConvergenceCriterion::
      ~AbstractNonLinearSolverConvergenceCriterion() noexcept = default;

}  // end of namespace mfem_mgis
