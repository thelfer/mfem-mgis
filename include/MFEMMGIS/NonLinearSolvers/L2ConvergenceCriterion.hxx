/*!
 * \file   MFEMMGIS/NonLinearSolvers/L2ConvergenceCriterion.hxx
 * \brief  This file declares the `L2ConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_L2CONVERGENCECRITERION_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_L2CONVERGENCECRITERION_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionBase.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameters;
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

  /*!
   * \brief convergence criterion based on the L2 norm of the residual
   *
   * This criterion is satisfied when
   *
   * \f[
   * \Vert r \Vert_2 \le \max\left(\eta_{\mathrm{rel}} \Vert r_0 \Vert_2,
   * \eta_{\mathrm{abs}}\right)
   * \f]
   *
   * where \f$\Vert \cdot \Vert_2\f$ denotes the L2 norm of the residual,
   * \f$\eta_{\mathrm{rel}}\f$ and \f$\eta_{\mathrm{abs}}\f$ are respectively
   * the relative and the absolute tolerances and \f$r_0\f$ is the reference
   * residual. The reference residual can be set with
   * `setGlobalResidualReferenceNorm`. If it is not set, the norm of the
   * residual computed at the first call to `isSatisfied` is used.
   *
   * \note in parallel, the L2 norm of the residual is computed over the
   * communicator of the finite element space of the non linear evolution
   * problem passed to the constructor, so that the criterion is satisfied at
   * the same iterations on all the processes.
   *
   * \note the parameters that can be passed to the constructors are the
   * following ones:
   * - `RelativeTolerance`: relative tolerance \f$\eta_{\mathrm{rel}}\f$, which
   *   defaults to zero
   * - `AbsoluteTolerance`: absolute tolerance \f$\eta_{\mathrm{abs}}\f$, which
   *   defaults to zero
   */
  struct MFEM_MGIS_EXPORT L2ConvergenceCriterion
      : NonLinearSolverConvergenceCriterionBase {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters
     * \throws std::runtime_error if a parameter is invalid
     */
    L2ConvergenceCriterion(NonLinearEvolutionProblemImplementation<true>& p,
                           const Parameters& params);
#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_L2CONVERGENCECRITERION_HXX */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     * \param[in] params: parameters
     * \throws std::runtime_error if a parameter is invalid
     */
    L2ConvergenceCriterion(NonLinearEvolutionProblemImplementation<false>& p,
                           const Parameters& params);
    /*!
     * \brief set the reference value for the norm of the residual
     *
     * The reference value is the norm of the residual evaluated at the
     * predicted state, i.e. at the state predicted at the beginning of the
     * time step according to the prediction strategy of the non linear
     * evolution problem. It is set by the non linear evolution problem before
     * the first iteration of the non linear solver is performed and it is
     * unset once the resolution is achieved. If no reference value is set,
     * e.g. when the default prediction strategy is used, the criterion
     * calibrates itself on the norm of the residual computed at the first
     * iteration.
     *
     * \param[in, out] ctx: execution context
     * \param[in] v: value of the reference residual, must be positive
     * \return true on success
     */
    [[nodiscard]] bool setGlobalResidualReferenceNorm(
        Context& ctx, const real v) noexcept override;
    //! \brief unset the reference residual norm
    void unsetGlobalResidualReferenceNorm() noexcept override;
    /*!
     * \brief return the reference value for the norm of the residual
     * \return the reference value if it is set, an empty optional otherwise
     */
    [[nodiscard]] std::optional<real> getGlobalResidualReferenceNorm()
        const noexcept override;
    /*!
     * \brief set the relative tolerance
     * \param[in] ctx: execution context, unused
     * \param[in] v: relative tolerance
     * \return true
     */
    [[nodiscard]] bool setRelativeTolerance(Context& ctx,
                                            const real v) noexcept override;
    /*!
     * \brief set the absolute tolerance
     * \param[in] ctx: execution context, unused
     * \param[in] v: absolute tolerance
     * \return true
     */
    [[nodiscard]] bool setAbsoluteTolerance(Context& ctx,
                                            const real v) noexcept override;
    /*!
     * \brief check that the L2 norm of the residual does not exceed the
     * greater between the product of the relative tolerance by the norm of
     * the reference residual and the absolute tolerance.
     * \param[in, out] ctx: execution context
     * \param[in] s: current state of the non linear solver
     * \return true if the criterion is satisfied
     */
    [[nodiscard]] bool isSatisfied(
        Context& ctx, const CheckArguments& s) const noexcept override;
    //! \brief destructor
    ~L2ConvergenceCriterion() noexcept override;

   private:
    //! \brief relative tolerance \f$\eta_{\mathrm{rel}}\f$
    real relative_tolerance = real{};
    //! \brief absolute tolerance \f$\eta_{\mathrm{abs}}\f$
    real absolute_tolerance = real{};
    /*!
     * \brief reference value for the norm of the residual
     *
     * \note if this value is not set, it is set to the norm of the residual
     * computed at the first call to `isSatisfied`.
     */
    mutable std::optional<real> global_residual_reference_norm;
#ifdef MFEM_USE_MPI
    //! \brief MPI communicator of the finite element space of the non linear
    //! evolution problem
    MPI_Comm comm = MPI_COMM_NULL;
#endif /* MFEM_USE_MPI */
  };   // end of L2ConvergenceCriterion

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_L2CONVERGENCECRITERION_HXX */
