/*!
 * \file
 * MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx
 * \brief  This file declares the
 * `AbstractNonLinearSolverConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   09/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVERCONVERGENCECRITERION_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVERCONVERGENCECRITERION_HXX

#include <optional>
#include "mfem/linalg/vector.hpp"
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
   *
   * \note a criterion can be configured through the `ConvergenceCriterion`
   * or `ConvergenceCriteria` parameter of `setSolverParameters`, or
   * registered on an existing solver with
   * `AbstractNonLinearSolver::addAdditionalConvergenceCriterion`. The
   * criteria registered on the solver are checked in addition to the
   * configured criteria: the non linear solver converges when all of them
   * are satisfied.
   *
   * \note all the methods of this class are pure virtual. Neutral default
   * implementations are provided by `NonLinearSolverConvergenceCriterionBase`,
   * so that a criterion only has to implement `isSatisfied`.
   * \see NonLinearSolverConvergenceCriterionBase
   */
  struct MFEM_MGIS_EXPORT AbstractNonLinearSolverConvergenceCriterion {
    /*!
     * \brief structure holding the state of the non linear solver when a
     * convergence criterion is checked
     */
    struct CheckArguments {
      //! \brief residual
      const mfem::Vector& r;
      /*!
       * \brief reference value for the norm of the residual
       *
       * It is the norm of the residual evaluated at the predicted state, or
       * at the first iteration if no prediction is performed.
       */
      const real reference_residual_norm;
      //! \brief current iteration number
      const int iter;
      //! \brief maximum number of iterations allowed by the non linear solver
      const int max_iter;
      //! \brief current estimate of the unknowns
      const mfem::Vector& u;
    };  // end of struct CheckArguments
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
     * Neutral default implementations are provided by
     * `NonLinearSolverConvergenceCriterionBase`.
     */
    [[nodiscard]] virtual bool setGlobalResidualReferenceNorm(
        Context& ctx, const real v) noexcept = 0;
    //! \brief unset the global reference residual norm
    /*!
     * \note a neutral default implementation is provided by
     * `NonLinearSolverConvergenceCriterionBase`
     */
    virtual void unsetGlobalResidualReferenceNorm() noexcept = 0;
    /*!
     * \brief return the global reference value for the norm of the residual
     * \return the reference value if it is set, an empty optional otherwise
     *
     * \note some criteria do not rely on such a global value and always
     * return an empty optional, which is what the neutral default
     * implementation provided by `NonLinearSolverConvergenceCriterionBase`
     * does.
     */
    [[nodiscard]] virtual std::optional<real> getGlobalResidualReferenceNorm()
        const noexcept = 0;
    /*!
     * \brief set the relative tolerance used by the criterion
     *
     * \param[in, out] ctx: execution context
     * \param[in] v: relative tolerance
     * \return true on success
     *
     * \note this method is called by the non linear solvers to forward the
     * `RelativeTolerance` parameter of `setSolverParameters` to the criteria
     * that support it, without generating a new criterion. Not all criteria
     * rely on tolerances: the neutral default implementation provided by
     * `NonLinearSolverConvergenceCriterionBase` registers an error message
     * and returns false.
     */
    [[nodiscard]] virtual bool setRelativeTolerance(Context& ctx,
                                                    const real v) noexcept = 0;
    /*!
     * \brief set the absolute tolerance used by the criterion
     *
     * \param[in, out] ctx: execution context
     * \param[in] v: absolute tolerance
     * \return true on success
     *
     * \note this method is called by the non linear solvers to forward the
     * `AbsoluteTolerance` parameter of `setSolverParameters` to the criteria
     * that support it, without generating a new criterion. Not all criteria
     * rely on tolerances: the neutral default implementation provided by
     * `NonLinearSolverConvergenceCriterionBase` registers an error message
     * and returns false.
     */
    [[nodiscard]] virtual bool setAbsoluteTolerance(Context& ctx,
                                                    const real v) noexcept = 0;
    /*!
     * \brief prepare a time step
     *
     * Called by `NonLinearEvolutionProblemImplementationBase::setup`, via
     * `AbstractNonLinearSolver::processAdditionalConvergenceCriterionPrepareStep`.
     * Can be used to ensure that some parameters are set correctly for the
     * prediction.
     *
     * \param[in, out] ctx: execution context
     *
     * \note a neutral default implementation, which does nothing, is provided
     * by `NonLinearSolverConvergenceCriterionBase`
     */
    virtual void prepareStep(Context& ctx) noexcept = 0;
    /*!
     * \brief called once the prediction has been computed
     *
     * Called by `NonLinearEvolutionProblemImplementationBase::solve`, via
     * `AbstractNonLinearSolver::processAdditionalConvergenceCriterionAfterPrediction`.
     * Can be used to set the parameters to another value for the non linear
     * solver iterations.
     *
     * \param[in, out] ctx: execution context
     *
     * \note a neutral default implementation, which does nothing, is provided
     * by `NonLinearSolverConvergenceCriterionBase`
     */
    virtual void afterPrediction(Context& ctx) noexcept = 0;
    /*!
     * \brief return if the criterion is satisfied
     * \param[in, out] ctx: execution context
     * \param[in] s: current state of the non linear solver
     * \return true if the criterion is satisfied
     *
     * \note a criterion that is not able to evaluate itself shall register
     * an explicit error message in `ctx` and return false, so that the
     * non linear solver does not converge and the failure is made visible.
     *
     * \note in parallel, the returned value must be the same on all processes,
     * since the nonlinear solver decides from it whether to iterate again.
     * As a safety net, the combination of the results of all the criteria
     * checked by the solver is synchronized over the communicator of the
     * finite element space of the problem, but the side effects of the
     * criteria (e.g. the manipulation of the problem parameters) are not
     * synchronized.
     */
    [[nodiscard]] virtual bool isSatisfied(
        Context& ctx, const CheckArguments& s) const noexcept = 0;
    //! \brief destructor
    virtual ~AbstractNonLinearSolverConvergenceCriterion() noexcept;
  };  // end of AbstractNonLinearSolverConvergenceCriterion

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVERCONVERGENCECRITERION_HXX \
        */
