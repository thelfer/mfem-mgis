/*!
 * \file
 * include/MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionBase.hxx
 * \brief  This file declares the `NonLinearSolverConvergenceCriterionBase`
 * class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONBASE_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONBASE_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx"

namespace mfem_mgis {

  /*!
   * \brief base class for the convergence criteria of the nonlinear solvers
   *
   * This class provides neutral default implementations of the methods of
   * `AbstractNonLinearSolverConvergenceCriterion`: the reference residual
   * norm and the tolerances are ignored and the hooks do nothing. A criterion
   * deriving from this class only has to implement `isSatisfied`.
   * \see AbstractNonLinearSolverConvergenceCriterion
   */
  struct MFEM_MGIS_EXPORT NonLinearSolverConvergenceCriterionBase
      : AbstractNonLinearSolverConvergenceCriterion {
    [[nodiscard]] bool setGlobalResidualReferenceNorm(
        Context& ctx, const real v) noexcept override;
    void unsetGlobalResidualReferenceNorm() noexcept override;
    [[nodiscard]] std::optional<real> getGlobalResidualReferenceNorm()
        const noexcept override;
    [[nodiscard]] bool setRelativeTolerance(Context& ctx,
                                            const real v) noexcept override;
    [[nodiscard]] bool setAbsoluteTolerance(Context& ctx,
                                            const real v) noexcept override;
    void prepareStep(Context& ctx) noexcept override;
    void afterPrediction(Context& ctx) noexcept override;
    //! \brief destructor
    ~NonLinearSolverConvergenceCriterionBase() noexcept override;
  };  // end of struct NonLinearSolverConvergenceCriterionBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERCONVERGENCECRITERIONBASE_HXX \
        */
