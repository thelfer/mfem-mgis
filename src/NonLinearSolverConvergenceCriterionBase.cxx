/*!
 * \file   src/NonLinearSolverConvergenceCriterionBase.cxx
 * \brief  This file implements the
 * `NonLinearSolverConvergenceCriterionBase` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionBase.hxx"

namespace mfem_mgis {

  bool NonLinearSolverConvergenceCriterionBase::setGlobalResidualReferenceNorm(
      Context&, const real) noexcept {
    return true;
  }  // end of setGlobalResidualReferenceNorm

  void NonLinearSolverConvergenceCriterionBase::
      unsetGlobalResidualReferenceNorm() noexcept {
  }  // end of unsetGlobalResidualReferenceNorm

  std::optional<real>
  NonLinearSolverConvergenceCriterionBase::getGlobalResidualReferenceNorm()
      const noexcept {
    return std::nullopt;
  }  // end of getGlobalResidualReferenceNorm

  bool NonLinearSolverConvergenceCriterionBase::setRelativeTolerance(
      Context& ctx, const real) noexcept {
    return ctx.registerErrorMessage(
        "the convergence criterion does not support the RelativeTolerance "
        "parameter");
  }  // end of setRelativeTolerance

  bool NonLinearSolverConvergenceCriterionBase::setAbsoluteTolerance(
      Context& ctx, const real) noexcept {
    return ctx.registerErrorMessage(
        "the convergence criterion does not support the AbsoluteTolerance "
        "parameter");
  }  // end of setAbsoluteTolerance

  void NonLinearSolverConvergenceCriterionBase::prepareStep(Context&) noexcept {
  }  // end of prepareStep

  void NonLinearSolverConvergenceCriterionBase::afterPrediction(
      Context&) noexcept {}  // end of afterPrediction

  NonLinearSolverConvergenceCriterionBase::
      ~NonLinearSolverConvergenceCriterionBase() noexcept = default;

}  // end of namespace mfem_mgis