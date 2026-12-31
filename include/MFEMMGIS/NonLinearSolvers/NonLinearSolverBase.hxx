/*!
 * \file   MFEMMGIS/NonLinearSolvers/NonLinearSolverBase.hxx
 * \brief  This file declares the `NonLinearSolverBase` class
 * \author Thomas Helfer
 * \date   20/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX

#include <optional>
#include "mfem/linalg/solvers.hpp"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"

namespace mfem_mgis {

  // forward declarations
  struct AbstractNonLinearSolverConvergenceCriterion;
  struct NonLinearEvolutionProblemImplementationBase;

  //! \brief base class for nonlinear solvers
  struct MFEM_MGIS_EXPORT NonLinearSolverBase : public AbstractNonLinearSolver {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NonLinearSolverBase(NonLinearEvolutionProblemImplementation<true> &p);
#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NonLinearSolverBase(NonLinearEvolutionProblemImplementation<false> &p);
    //
    void addNewUnknownsEstimateActions(
        std::function<bool(const mfem::Vector &)> a) noexcept override final;
    //
    void addAdditionalConvergenceCriterion(
        std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
        noexcept override final;
    /*!
     * \brief set the solver parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters
     * \return true on success
     * \note the following parameters are supported:
     * - `VerbosityLevel`: the verbosity level,
     * - `RelativeTolerance`: the relative tolerance on the norm of the
     *   residual. This parameter is mutually exclusive with
     *   `ConvergenceCriterion` and `ConvergenceCriteria`,
     * - `AbsoluteTolerance`: the absolute tolerance on the norm of the
     *   residual. This parameter is mutually exclusive with
     *   `ConvergenceCriterion` and `ConvergenceCriteria`,
     * - `MaximumNumberOfIterations`: the maximum number of iterations,
     * - `DiscardLinearSolverFailure`: if true, the failure of the linear
     *   solver is discarded,
     * - `ConvergenceCriterion`: the convergence criterion driving the
     *   convergence of the iterations. It must be a dictionary with a unique
     *   entry made of the name of the criterion and of the parameters passed
     *   to the constructor of the criterion, e.g.
     *   `{ ConvergenceCriterion = { L2 = { RelativeTolerance = 1e-5 } } }`.
     *   See `NonLinearSolverConvergenceCriterionFactory` for the list of the
     *   registered criteria. This parameter is mutually exclusive with
     *   `ConvergenceCriteria`
     * - `ConvergenceCriteria`: the convergence criteria driving the
     *   convergence of the iterations. It must be a list of dictionaries with
     *   a unique entry, each entry being made of the name of a criterion and
     *   of the parameters passed to the constructor of the criterion, e.g.
     *   `{ ConvergenceCriteria = [ { L2 = { RelativeTolerance = 1e-5 } },
     *                              { ElementaryResidual = {} } ] }`.
     *   The non linear solver converges when all the criteria are satisfied.
     *   This parameter is mutually exclusive with `ConvergenceCriterion`
     *
     * \note when neither `ConvergenceCriterion` nor `ConvergenceCriteria` is
     * passed and no criterion has been configured by the user yet, a default
     * `L2` criterion is built from the `RelativeTolerance` and
     * `AbsoluteTolerance` parameters of the solver. These parameters are
     * forwarded to the criterion by the subsequent calls, which shall not
     * configure a criterion, as the criteria carry their own tolerances
     */
    [[nodiscard]] bool setSolverParameters(
        Context &ctx, const Parameters &params) noexcept override;
    [[nodiscard]] bool isLinearSolverFailureDiscarded() const noexcept override;
    void setLinearSolver(LinearSolver &s) noexcept override;
    /*!
     * \brief set the global reference value for the norm of the residual.
     * \param[in, out] ctx: execution context
     * \param[in] v: value of the reference residual, must be positive
     * \return true on success
     */
    [[nodiscard]] bool setGlobalResidualReferenceNorm(
        Context &ctx, const real v) noexcept override;
    void unsetGlobalResidualReferenceNorm() noexcept override;
    //! \return the reference residual norm if set, zero otherwise
    [[nodiscard]] real GetInitialNorm() const noexcept override;
    void setContext(Context &ctx) noexcept override;
    void unsetContext() noexcept override;
    std::vector<Parameter> getIterationsInformation() const noexcept override;
    //! \return false as the multi-point constraints are not enforced by this
    //! solver
    [[nodiscard]] bool areMultiPointConstraintsEnforced()
        const noexcept override;
    /*!
     * \brief register an error: the Lagrange multipliers of the multi-point
     * constraints are not available, since they are not enforced by this
     * solver
     * \param[in, out] ctx: execution context
     * \param[out] lambda: unused
     * \return false
     * \note the solvers which enforce the multi-point constraints, such as
     * `ConstrainedNewtonSolver`, override it
     */
    [[nodiscard]] bool getLagrangeMultipliers(
        Context &ctx, mfem::Vector &lambda) const noexcept override;
    //! \return 0 as no unilateral constraint is enforced by this solver
    [[nodiscard]] size_type getActiveSetIterations() const noexcept override;
    //! \brief do nothing: no transient state is cached by this solver
    void revert() noexcept override;
    /*!
     * \brief check the consistency of the nonlinear solver, of the multi-point
     * constraints and of the linear solvers
     * \param[in, out] ctx: execution context
     * \return true on success
     * \note the solvers which do not enforce the multi-point constraints are
     * rejected when the problem has such constraints; the elimination route
     * requires an elimination linear solver when the main linear solver is
     * iterative and the coupled KKT system of the Lagrange multipliers route
     * is not compatible with the hypre solvers whose internal vectors are
     * allocated once, see issue #592
     */
    [[nodiscard]] bool checkSetup(Context &ctx) noexcept override;
    /*!
     * \brief compute a prediction of the unknowns at the end of the time step
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return the norm of the initial residual
     * \note the unknowns at the end of the time step are updated and the
     * global reference norm of the residual is set from the norm of the
     * prediction, provided it does not vanish, see
     * `AbstractNonLinearSolver::computePrediction`
     */
    [[nodiscard]] std::optional<real> computePrediction(
        Context &ctx, const real t, const real dt) noexcept override;
    //! \brief destructor
    ~NonLinearSolverBase() noexcept;
    //! \brief deleted copy constructor
    NonLinearSolverBase(const NonLinearSolverBase&) = delete;
    //! \brief deleted copy assignment
    NonLinearSolverBase& operator=(const NonLinearSolverBase&) = delete;
    //! \brief deleted move constructor
    NonLinearSolverBase(NonLinearSolverBase&&) = delete;
    //! \brief deleted move assignment
    NonLinearSolverBase& operator=(NonLinearSolverBase&&) = delete;

   protected:
    /*!
     * \brief reference to the non linear evolution problem
     *
     * \note the solver is owned by the problem: its lifetime is included in
     * the one of the problem
     */
    NonLinearEvolutionProblemImplementationBase &problem;
    //! \brief boolean stating if the computations are parallel
    const bool is_parallel_computation;
    /*!
     * \brief not supported, throws an exception
     * \param[in] s: preconditioner, unused
     */
    [[noreturn]] void SetPreconditioner(Solver &s) override;
    /*!
     * \brief not supported, throws an exception
     * \param[in] op: operator, unused
     */
    [[noreturn]] void SetOperator(const mfem::Operator &op) override;
    /*!
     * \brief compute the residual
     * \param[out] r: residual
     * \param[in] u: current estimate of the unknowns
     */
    virtual void computeResidual(mfem::Vector &r, const mfem::Vector &u) const;
    /*!
     * \param[in] u: current estimate of the unknowns
     * \return the jacobian of the system
     */
    virtual mfem::Operator &getJacobian(const mfem::Vector &u) const;
    /*!
     * \brief method called when a new estimate of the unknowns is available.
     * \param[in] u: new unknown estimate
     * \return true on success
     */
    virtual bool processNewUnknownsEstimate(const mfem::Vector &u) const;
    /*!
     * \brief actions performed when a new estimate of the unknowns is
     * available
     */
    std::vector<std::function<bool(const mfem::Vector &)>> nue_actions;

    bool processAdditionalConvergenceCriterionIsSatisfied(
        Context&, const bool,
        const AbstractNonLinearSolverConvergenceCriterion::CheckArguments&)
        const noexcept override final;

    void processAdditionalConvergenceCriterionAfterPrediction(
        Context&) noexcept override final;

    void processAdditionalConvergenceCriterionPrepareStep(
        Context&) noexcept override final;

#ifdef MFEM_USE_MPI
    /*!
     * \brief MPI communicator of the finite element space of the non linear
     * evolution problem
     *
     * \note it is used to synchronize the results of the additional
     * convergence criteria, so that they are the same on all processes, see
     * `processAdditionalConvergenceCriterionIsSatisfied`
     */
    MPI_Comm comm = MPI_COMM_NULL;
#endif /* MFEM_USE_MPI */

    //! \brief additional convergence criteria registered on the solver
    std::vector<std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> >
        additional_convergence_criteria;
    /*!
     * \brief information collected during the iterations
     * This vector is meant to be cleared at the beginning of the Mult method
     */
    mutable std::vector<Parameter> iterations_information;
    /*!
     * \brief data containing the global reference value for the norm of the
     * residual.
     *
     * \note This value can be set before calling `Mult` when a prediction of
     * the solution is made. If this value is not set, it is set to the value of
     * the residual at the first iteration.
     */
    mutable std::optional<real> global_residual_reference_norm;
    /*!
     * \brief convergence criteria driving the convergence of the iterations
     *
     * \note when these criteria are set, the convergence of the iterations is
     * checked through their `isSatisfied` methods, which must all be
     * satisfied. Otherwise, the default convergence check, based on the L2
     * norm of the residual and on the relative and absolute tolerances, is
     * used. See the `ConvergenceCriterion` and `ConvergenceCriteria`
     * parameters of `setSolverParameters`.
     */
    std::vector<std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>>
        convergence_criteria;
    /*!
     * \brief boolean stating if the convergence criteria have been configured
     * by the user through the `ConvergenceCriterion` or `ConvergenceCriteria`
     * parameter
     *
     * \note when this flag is true, the `RelativeTolerance` and
     * `AbsoluteTolerance` parameters are not allowed anymore, as the criteria
     * carry their own tolerances.
     */
    bool convergence_criteria_are_user_defined = false;
    /*!
     * \brief function generating a convergence criterion through the
     * `NonLinearSolverConvergenceCriterionFactory` factory
     *
     * \note this function is set in the constructors, where the non linear
     * evolution problem is known with its parallel or sequential nature
     */
    std::function<std::unique_ptr<AbstractNonLinearSolverConvergenceCriterion>(
        Context &, std::string_view, const Parameters &)>
        convergence_criterion_generator;
    //! \brief pointer to an execution context
    Context *ctx_ptr = nullptr;
    /*!
     * \brief boolean stating if failure of the linear solver must not be
     * checked
     */
    bool discardLinearSolverFailure = false;
  };  // end of NonLinearSolverBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_NONLINEARSOLVERS_NONLINEARSOLVERBASE_HXX */
