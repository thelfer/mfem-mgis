/*!
 * \file   MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx
 * \brief  This file declares the `NewtonSolver` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_NEWTONSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_NEWTONSOLVER_HXX

#include <functional>
#include <memory>
#include <optional>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"
#include "MFEMMGIS/NonLinearSolvers/UnconstrainedNewtonSolver.hxx"

namespace mfem_mgis {

  // forward declarations
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;
  struct NonLinearEvolutionProblemImplementationBase;

  /*!
   * \brief facade dispatching to the unconstrained or the constrained
   * Newton solver depending on the problem
   *
   * This solver is a facade: it inherits directly from
   * `AbstractNonLinearSolver` and internally instantiates
   * `UnconstrainedNewtonSolver`, for the problems without multi-point
   * constraints, and `ConstrainedNewtonSolver`, for the problems with
   * multi-point constraints. The dispatch is done at each call to `Mult`,
   * from the emptiness of the constraint list of the problem, hence the
   * constraints can be added after the solver is selected, and the calls
   * configuring the solver are forwarded to both inner solvers. For the
   * end user, everything is the same: the `Newton` name of the nonlinear
   * solver factory, and the default solver of the problems, select this
   * facade; the explicit names `UnconstrainedNewton` and
   * `ConstrainedNewton` select the inner solvers directly.
   *
   * \see UnconstrainedNewtonSolver, ConstrainedNewtonSolver
   */
  struct MFEM_MGIS_EXPORT NewtonSolver : public AbstractNonLinearSolver {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NewtonSolver(NonLinearEvolutionProblemImplementation<true>& p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    NewtonSolver(NonLinearEvolutionProblemImplementation<false>& p);
    /*!
     * \brief solve the non linear problem
     * \param[in] b: right hand side, unused
     * \param[in, out] x: initial guess, then solution
     * \note the inner solver is selected from the constraint list of the
     * problem at each call
     */
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
    /*!
     * \brief get the Lagrange multipliers associated with the multi-point
     * constraints
     * \param[in, out] ctx: execution context
     * \param[out] lambda: the Lagrange multipliers, sized as the total
     * number of constraint rows, ordered as the constraint rows
     * \return true on success
     * \note the multipliers are recovered from the constrained Newton
     * solver; an error is registered when the problem has no multi-point
     * constraint
     */
    [[nodiscard]] bool getLagrangeMultipliers(
        Context& ctx, mfem::Vector& lambda) const noexcept override;
    //! \return true as the multi-point constraints are enforced by the inner
    //! constrained solver
    [[nodiscard]] bool areMultiPointConstraintsEnforced()
        const noexcept override;
    /*!
     * \brief return the number of active-set iterations carried out during the
     * last resolution, by the active inner solver
     */
    [[nodiscard]] size_type getActiveSetIterations() const noexcept override;
    /*!
     * \brief revert the transient state of the inner solvers, see
     * `AbstractNonLinearSolver::revert` and the H3 audit finding
     */
    void revert() noexcept override;
    //! \brief destructor
    ~NewtonSolver() override;
    //! \brief deleted copy constructor
    NewtonSolver(const NewtonSolver&) = delete;
    //! \brief deleted copy assignment
    NewtonSolver& operator=(const NewtonSolver&) = delete;
    //! \brief deleted move constructor
    NewtonSolver(NewtonSolver&&) = delete;
    //! \brief deleted move assignment
    NewtonSolver& operator=(NewtonSolver&&) = delete;

    /*!
     * \brief set the parameters of both inner solvers
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters
     * \return true on success
     * \note the parameters which are specific to `ConstrainedNewtonSolver` are
     * supported, even if the problem has no multi-point constraint yet
     */
    [[nodiscard]] bool setSolverParameters(
        Context& ctx, const Parameters& params) noexcept override;
    [[nodiscard]] bool isLinearSolverFailureDiscarded()
        const noexcept override;
    void setLinearSolver(LinearSolver& s) noexcept override;
    void addNewUnknownsEstimateActions(
        std::function<bool(const mfem::Vector&)> a) noexcept override;
    void addAdditionalConvergenceCriterion(
        std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion> criterion)
        noexcept override;
    [[nodiscard]] bool processAdditionalConvergenceCriterionIsSatisfied(
        Context& ctx, const bool base_converged,
        const AbstractNonLinearSolverConvergenceCriterion::CheckArguments& s)
        const noexcept override;
    void processAdditionalConvergenceCriterionAfterPrediction(
        Context& ctx) noexcept override;
    void processAdditionalConvergenceCriterionPrepareStep(
        Context& ctx) noexcept override;
    /*!
     * \brief check the consistency of the nonlinear solver, of the multi-point
     * constraints and of the linear solvers
     * \param[in, out] ctx: execution context
     * \return true on success
     * \note the check is performed by the active inner solver, see
     * `NonLinearSolverBase::checkSetup`
     */
    [[nodiscard]] bool checkSetup(Context& ctx) noexcept override;
    /*!
     * \brief compute a prediction of the unknowns at the end of the time step
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return the norm of the initial residual
     * \note the prediction is performed by the active inner solver, see
     * `NonLinearSolverBase::computePrediction`
     */
    [[nodiscard]] std::optional<real> computePrediction(
        Context& ctx, const real t, const real dt) noexcept override;
    [[nodiscard]] bool setGlobalResidualReferenceNorm(
        Context& ctx, const real v) noexcept override;
    void unsetGlobalResidualReferenceNorm() noexcept override;
    [[nodiscard]] real GetInitialNorm() const noexcept override;
    void setContext(Context& ctx) noexcept override;
    void unsetContext() noexcept override;
    std::vector<Parameter> getIterationsInformation()
        const noexcept override;

   private:
    /*!
     * \brief reference to the non linear evolution problem
     *
     * \note the solver is owned by the problem: its lifetime is included in
     * the one of the problem
     */
    NonLinearEvolutionProblemImplementationBase& problem;
    //! \brief inner solver used for the problems with multi-point constraints
    std::unique_ptr<ConstrainedNewtonSolver> constrained_solver;
    //! \brief inner solver used for the problems without multi-point
    //! constraints
    std::unique_ptr<UnconstrainedNewtonSolver> unconstrained_solver;
    /*!
     * \brief return the inner solver selected by the constraint list of the
     * problem
     */
    [[nodiscard]] AbstractNonLinearSolver& activeSolver() const noexcept;
  };  // end of struct NewtonSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_NEWTONSOLVER_HXX */
