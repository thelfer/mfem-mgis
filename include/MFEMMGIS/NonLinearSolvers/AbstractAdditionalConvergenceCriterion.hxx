/*!
 * \file   MFEMMGIS/NonLinearSolvers/AbstractAdditionalConvergenceCriterion.hxx
 * \brief  This file declares the
 * `AbstractAdditionalConvergenceCriterion` class
 * \author Nicolas Ségala
 * \date   6/08/2026
 */

#ifndef LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTADDITIONALCONVERGENCECRITERION_HXX
#define LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTADDITIONALCONVERGENCECRITERION_HXX

#include <optional>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Config.hxx"

namespace mfem_mgis {

  /*!
   * \brief base class for the additional convergence criteria of the non
   * linear solvers
   *
   * \note an additional convergence criterion is checked at each iteration
   * of the non linear solver and can prevent its convergence. It can also
   * manipulate the problem parameters, e.g. to reach a target during the
   * resolution. See the user guide for details.
   */
  struct MFEM_MGIS_EXPORT AbstractAdditionalConvergenceCriterion {
    /*!
     * \brief structure holding the state of the non linear solver when an
     * additional convergence criterion is checked
     */
    struct CheckArguments {
      //! \brief current norm of the residual
      const real residual_norm;
      /*!
       * \brief norm of the residual obtained in the prediction or at the
       * first iteration
       */
      const real reference_residual_norm;
      //! \brief current iteration number
      const int iter;
      //! \brief maximum number of iterations allowed by the non linear solver
      const int max_iter;
      //! \brief current convergence state of the non linear solver
      const bool converged;
      //! \brief current estimate of the unknowns
      const mfem::Vector& u;
    };  // end of struct CheckArguments
    /*!
     * \brief prepare a time step
     *
     * Called by `NonLinearEvolutionProblemImplementationBase::setup`, via
     * `AbstractNonLinearSolver::processAdditionalConvergenceCriterionPrepareStep`.
     * Can be used to ensure that some parameters are set correctly for the
     * prediction.
     *
     * \param[in, out] ctx: execution context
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
     */
    virtual void afterPrediction(Context& ctx) noexcept = 0;
    /*!
     * \brief return whether the criterion is satisfied
     *
     * Called at each iteration of the non linear solver, via
     * `AbstractNonLinearSolver::processAdditionalConvergenceCriterionIsSatisfied`.
     * Can be used to manipulate the value of parameters until a target is
     * achieved.
     *
     * \param[in, out] ctx: execution context
     * \param[in] s: current state of the non linear solver
     * \return on success, whether this criterion is satisfied: returning
     * `false` prevents convergence, while returning `true` leaves the
     * decision to the other registered criteria and to the base convergence
     * state. On failure, `std::nullopt` is returned: the non linear solver
     * then stops iterating and reports non-convergence. Implementations
     * shall register an explicit error message in `ctx` before returning
     * `std::nullopt`.
     *
     * \note in parallel, the returned value must be the same on all
     * processes, since the non linear solver decides from it whether to
     * iterate again. As a safety net, the combination of the results of all
     * the registered criteria is synchronized over the communicator of the
     * finite element space of the problem, but the side effects of the
     * criteria (e.g. the manipulation of the problem parameters) are not
     * synchronized.
     */
    [[nodiscard]] virtual std::optional<bool> isSatisfied(
        Context& ctx, const CheckArguments& s) noexcept = 0;
    //! \brief destructor
    virtual ~AbstractAdditionalConvergenceCriterion() noexcept = default;
  };  // end of struct AbstractAdditionalConvergenceCriterion

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTADDITIONALCONVERGENCECRITERION_HXX \
        */