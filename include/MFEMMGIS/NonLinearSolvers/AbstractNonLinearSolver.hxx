/*!
 * \file   MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx
 * \brief  This file declares the `AbstractNonLinearSolver` class
 * \author Thomas Helfer
 * \date   20/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVER_HXX

#include <functional>
#include <memory>
#include <optional>
#include <vector>
#include "mfem/linalg/solvers.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolverConvergenceCriterion.hxx"
#include "MFEMMGIS/Parameters.hxx"

namespace mfem_mgis {

  // forward declarations
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;

  /*!
   * \brief base class for nonlinear solvers
   *
   * \note This class inherits from `mfem::IterativeSolver`:
   * `mfem::Operator::Mult` is pure virtual, so child classes must implement
   * it. All the methods declared here are pure virtual: the implementations
   * shared by the built-in solvers are provided by `NonLinearSolverBase`.
   */
  struct MFEM_MGIS_EXPORT AbstractNonLinearSolver
      : public mfem::IterativeSolver {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    AbstractNonLinearSolver(NonLinearEvolutionProblemImplementation<true>& p);
#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVER_HXX */
    //! \brief constructor
    AbstractNonLinearSolver(NonLinearEvolutionProblemImplementation<false>&);
    /*!
     * \brief set the solver parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters
     * \return true on success
     */
    [[nodiscard]] virtual bool setSolverParameters(
        Context& ctx, const Parameters& params) noexcept = 0;
    //! \return if the failure of the linear solver is discarded
    [[nodiscard]] virtual bool isLinearSolverFailureDiscarded()
        const noexcept = 0;
    /*!
     * \brief set the linear solver for inverting the Jacobian.
     * \param[in] s: linear solver
     */
    virtual void setLinearSolver(LinearSolver& s) noexcept = 0;
    /*!
     * \brief add a new action called when a new estimate of the unknowns is
     * available.
     * \param[in] a: action
     */
    virtual void addNewUnknownsEstimateActions(
        std::function<bool(const mfem::Vector&)> a) noexcept = 0;
    /*!
     * \brief register an additional convergence criterion
     *
     * The registered criteria are checked at each iteration of the non
     * linear solver, in addition to the criterion configured through the
     * `ConvergenceCriterion` parameter, and can prevent its convergence,
     * see `AbstractNonLinearSolverConvergenceCriterion`.
     *
     * \param[in] criterion: additional convergence criterion
     */
    virtual void addAdditionalConvergenceCriterion(
        std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
        noexcept = 0;
    /*!
     * \brief check the registered additional convergence criteria
     *
     * \param[in, out] ctx: execution context
     * \param[in] base_converged: convergence state provided by the criterion
     * configured through the `ConvergenceCriterion` parameter, or by the
     * default convergence check
     * \param[in] s: parameters passed to the
     * `AbstractNonLinearSolverConvergenceCriterion::isSatisfied` method
     * \return the conjunction of `base_converged` and the results of all
     * the registered additional convergence criteria
     *
     * \note in parallel, the combination of the results is synchronized over
     * the communicator of the finite element space of the problem, so that
     * the same convergence state is returned on all processes, since the
     * solver decides from it whether to iterate again.
     */
    [[nodiscard]] virtual bool
    processAdditionalConvergenceCriterionIsSatisfied(
        Context& ctx, const bool base_converged,
        const AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
        const noexcept = 0;
    /*!
     * \brief call the `afterPrediction` method of the registered criteria
     *
     * \param[in, out] ctx: execution context
     *
     * \note called once the non-linear solver has computed a prediction,
     * see `NonLinearEvolutionProblemImplementationBase::solve`. All the
     * criteria receive this hook: the configured ones, which drive the
     * convergence of the solver, and the additional ones, which complement
     * it, see the M9 audit finding
     */
    virtual void processAdditionalConvergenceCriterionAfterPrediction(
        Context& ctx) noexcept = 0;
    /*!
     * \brief call the `prepareStep` method of the registered criteria
     *
     * \param[in, out] ctx: execution context
     *
     * \note called when the non-linear solver is setting up, see
     * `NonLinearEvolutionProblemImplementationBase::setup`. All the criteria
     * receive this hook, see
     * `processAdditionalConvergenceCriterionAfterPrediction`
     */
    virtual void processAdditionalConvergenceCriterionPrepareStep(
        Context& ctx) noexcept = 0;
    /*!
     * \brief check the consistency of the nonlinear solver, of the multi-point
     * constraints and of the linear solvers
     *
     * The multi-point constraints are enforced only by the solvers which
     * support them, such as `ConstrainedNewtonSolver`: the check fails when
     * the problem has multi-point constraints and the solver does not enforce
     * them. The linear solvers used for the constrained resolution are checked
     * as well: the elimination of the multi-point constraints requires a
     * direct linear solver when the main linear solver is iterative, unless
     * the constraints provide their own, and the coupled KKT system of the
     * Lagrange multipliers route is not compatible with the
     * `HypreBoomerAMG` preconditioner nor with the hypre Krylov solvers, see
     * issue #592.
     *
     * \param[in, out] ctx: execution context
     * \return true on success
     *
     * \note the implementation provided by `NonLinearSolverBase` performs the
     * checks. It is called by
     * `NonLinearEvolutionProblemImplementationBase::setup` before the setup
     * of the boundary conditions and of the integrators, and is skipped when
     * PETSc is used, since the built-in solvers are then not available and
     * multi-point constraints are rejected
     */
    [[nodiscard]] virtual bool checkSetup(Context& ctx) noexcept = 0;
    /*!
     * \brief compute a prediction of the unknowns at the end of the time step
     *
     * The increment is predicted from the linearized system at the beginning
     * of the time step, the multi-point constraints being taken into account
     * with the strategies of the constraints: the constraints enforced by
     * elimination are eliminated and the constraints enforced by Lagrange
     * multipliers enter the coupled KKT system of the prediction, whose
     * solution warm starts the Lagrange multipliers of the next resolution.
     * The unknowns at the end of the time step are updated and the global
     * reference norm of the residual is set from the norm of the prediction,
     * provided it does not vanish, see
     * `NonLinearEvolutionProblemImplementationBase::solve`.
     *
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return the norm of the initial residual
     *
     * \note the implementation provided by `NonLinearSolverBase` performs the
     * prediction. It is called by
     * `NonLinearEvolutionProblemImplementationBase::solve` when the
     * prediction policy differs from
     * `PredictionStrategy::DEFAULT_PREDICTION`
     */
    [[nodiscard]] virtual std::optional<real> computePrediction(
        Context& ctx, const real t, const real dt) noexcept = 0;
    /*!
     * \brief set the global reference value for the norm of the residual.
     * \param[in, out] ctx: execution context
     * \param[in] v: value of the reference residual
     * \return true on success
     */
    [[nodiscard]] virtual bool setGlobalResidualReferenceNorm(
        Context& ctx, const real v) noexcept = 0;
    //! \brief unset the global reference residual norm
    virtual void unsetGlobalResidualReferenceNorm() noexcept = 0;
    //! \return the initial norm of the residual
    [[nodiscard]] virtual real GetInitialNorm() const noexcept = 0;
    /*!
     * \brief set the current execution context
     *
     * \param[in, out] ctx: execution context
     *
     * \note this execution context is used inside the `Mult` method whose
     * prototype is imposed by `MFEM`'s API.
     */
    virtual void setContext(Context& ctx) noexcept = 0;
    //! \brief unset the execution context
    virtual void unsetContext() noexcept = 0;
    //! \return the information collected during the iterations
    virtual std::vector<Parameter> getIterationsInformation()
        const noexcept = 0;
    /*!
     * \brief state whether the solver enforces the multi-point constraints
     *
     * Multi-point constraints are enforced only by some nonlinear solvers,
     * such as `ConstrainedNewtonSolver`. The implementation provided by
     * `NonLinearSolverBase` returns false, so that a problem does not have to
     * know the type of the solver it uses, see
     * `NonLinearEvolutionProblemImplementationBase::setup` and
     * `NonLinearEvolutionProblemImplementationBase::getConstraintMultipliers`
     *
     * \return true if the solver enforces the multi-point constraints
     */
    [[nodiscard]] virtual bool areMultiPointConstraintsEnforced()
        const noexcept = 0;
    /*!
     * \brief return the Lagrange multipliers of the multi-point constraints
     *
     * \param[in, out] ctx: execution context
     * \param[out] lambda: the Lagrange multipliers, sized as the total number
     * of constraint rows and ordered as the constraint rows
     * \return true on success
     * \note the implementation provided by `NonLinearSolverBase` registers an
     * error, since the solver does not enforce the multi-point constraints;
     * the solvers which enforce them, such as `ConstrainedNewtonSolver`,
     * override it
     */
    [[nodiscard]] virtual bool getLagrangeMultipliers(
        Context& ctx, mfem::Vector& lambda) const noexcept = 0;
    /*!
     * \brief return the number of active-set iterations carried out during the
     * last resolution to stabilise the active sets of the unilateral constraints
     * \note the implementation provided by `NonLinearSolverBase` returns 0;
     * the solvers enforcing unilateral constraints, such as
     * `ConstrainedNewtonSolver`, override it
     */
    [[nodiscard]] virtual size_type getActiveSetIterations() const noexcept = 0;
    /*!
     * \brief revert the transient state of the solver to the beginning of the
     * time step
     * \note the implementation provided by `NonLinearSolverBase` does nothing.
     * Solvers caching state derived from the last resolution, such as the
     * warm-start solution, override it. It is called by
     * `NonLinearEvolutionProblemImplementationBase::revert` when a time step
     * is discarded, e.g. by substepping, so that a retry does not start from
     * the state of the discarded resolution, see the H3 audit finding
     */
    virtual void revert() noexcept = 0;
    //! \brief destructor
    virtual ~AbstractNonLinearSolver() noexcept;
  };  // end of AbstractNonLinearSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_ABSTRACTNONLINEARSOLVER_HXX */
