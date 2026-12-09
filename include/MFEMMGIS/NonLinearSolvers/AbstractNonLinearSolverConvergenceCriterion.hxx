/*!
 * \file
 * MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx
 * \brief  This file declares the
 * `AbstractNonLinearSolverConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVERCONVERGENCECRITERION_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVERCONVERGENCECRITERION_HXX

#include <optional>
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief base class for the convergence criteria of the nonlinear solvers
   *
   * \note the nonlinear solvers use such criteria to decide whether the
   * iterations shall be pursued. The parameters of a criterion are passed to
   * its constructor, while the global reference residual norm, which is used
   * to scale the tolerance when a relative tolerance is considered, is set
   * with `setGlobalResidualReferenceNorm`.
   */
  struct MFEM_MGIS_EXPORT AbstractNonLinearSolverConvergenceCriterion {
    /*!
     * \brief set the global reference value for the norm of the residual
     *
     * The reference value is the norm of the residual evaluated at the
     * predicted state, i.e. at the state predicted at the beginning of the
     * time step according to the prediction strategy of the non linear
     * evolution problem. It is set by the non linear evolution problem before
     * the first iteration of the non linear solver is performed and it is
     * unset once the resolution is achieved. If no reference value is set,
     * e.g. when the default prediction strategy is used, the criteria shall
     * calibrate themselves on the norm of the residual computed at the first
     * iteration.
     *
     * \param[in, out] ctx: execution context
     * \param[in] v: value of the reference residual, must be positive
     * \return true on success
     *
     * \note some criteria do not rely on such a global value and ignore it.
     */
    [[nodiscard]] virtual bool setGlobalResidualReferenceNorm(
        Context& ctx, const real v) noexcept = 0;
    //! \brief unset the global reference residual norm
    virtual void unsetGlobalResidualReferenceNorm() noexcept = 0;
    /*!
     * \brief return the global reference value for the norm of the residual
     * \return the reference value if it is set, an empty optional otherwise
     *
     * \note some criteria do not rely on such a global value and always
     * return an empty optional.
     */
    [[nodiscard]] virtual std::optional<real> getGlobalResidualReferenceNorm()
        const noexcept = 0;
    /*!
     * \brief return if the criterion is satisfied
     * \param[in, out] ctx: execution context
     * \param[in] r: residual
     * \return true if the criterion is satisfied
     *
     * \note in parallel, the returned value must be the same on all processes,
     * since the nonlinear solver decides from it whether to iterate again.
     */
    [[nodiscard]] virtual bool isSatisfied(
        Context& ctx, const mfem::Vector& r) const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractNonLinearSolverConvergenceCriterion() noexcept;
  };  // end of AbstractNonLinearSolverConvergenceCriterion

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVERCONVERGENCECRITERION_HXX \
        */
