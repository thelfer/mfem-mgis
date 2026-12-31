/*!
 * \file   include/MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx
 * \brief  This file declares the `NonLinearEvolutionProblemImplementationBase`
 * class
 * \author Thomas Helfer
 * \date   15/02/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_NONLINEAREVOLUTIONPROBLEMIMPLEMENTATIONBASE_HXX
#define LIB_MFEM_MGIS_NONLINEAREVOLUTIONPROBLEMIMPLEMENTATIONBASE_HXX

#include <memory>
#include <vector>
#include "mfem/linalg/vector.hpp"
#ifdef MFEM_USE_PETSC
#include "mfem/linalg/petsc.hpp"
#endif /* MFEM_USE_PETSC */

#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ConstraintEnforcement.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionManager.hxx"
#include "MFEMMGIS/NonLinearSolvers/AbstractNonLinearSolver.hxx"

namespace mfem_mgis {

  // forward declarations
  struct Parameter;
  struct Parameters;
  struct DirichletBoundaryCondition;
  struct AbstractConstraint;
  struct FiniteElementDiscretization;
  struct Material;
  struct AbstractBehaviourIntegrator;
  struct MultiMaterialNonLinearIntegrator;
  enum struct IntegrationType;
  struct LinearSolverHandler;
  struct AbstractNonLinearSolver;

  /*!
   * \brief class for solving non linear evolution problems.
   *
   * By default, we use the `MultiMaterialNonLinearIntegrator` class to
   * compute the inner forces contributions to the residual.
   *
   * \note the `LoadingEvolutionManager` base class is inherited protectedly:
   * the loading evolutions registered in the problem are accessible through
   * the `addLoadingEvolution`, `containsLoadingEvolution` and
   * `getLoadingEvolution` methods.
   */
  struct MFEM_MGIS_EXPORT NonLinearEvolutionProblemImplementationBase
      : AbstractNonLinearEvolutionProblem,
        protected LoadingEvolutionManager {
    //! \brief a simple alias
    using Hypothesis = mgis::behaviour::Hypothesis;
    //! \brief name of the parameter used to select a nonlinear solver
    static const char* const NonLinearSolver;
    /*!
     * \brief name of the parameter used to activate or deactivate
     * the use of the `MultiMaterialNonLinearIntegrator` class
     */
    static const char* const UseMultiMaterialNonLinearIntegrator;
    //! \return the list of valid parameters
    static std::vector<std::string> getParametersList();
    /*!
     * \brief constructor
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] h: modelling hypothesis
     * \param[in] p: parameters
     */
    NonLinearEvolutionProblemImplementationBase(
        Context& ctx,
        const FiniteElementDiscretization& fed,
        const Hypothesis h,
        const Parameters& p);
    /*!
     * \brief set the macroscopic gradients
     * \param[in] g: macroscopic gradients
     */
    virtual void setMacroscopicGradients(const std::vector<real>& g);
    /*!
     * \brief set the linear solver
     * \param[in, out] ctx: execution context
     * \param[in] s: linear solver
     * \return true on success
     */
    [[nodiscard]] virtual bool updateLinearSolver(
        Context& ctx, std::unique_ptr<LinearSolver> s) noexcept;
    /*!
     * \brief set the linear solver
     * \param[in, out] ctx: execution context
     * \param[in] s: linear solver
     * \param[in] p: linear solver preconditioner
     * \return true on success
     */
    [[nodiscard]] virtual bool updateLinearSolver(
        Context& ctx,
        std::unique_ptr<LinearSolver> s,
        std::unique_ptr<LinearSolverPreconditioner> p) noexcept;
    /*!
     * \brief set the linear solver
     * \param[in, out] ctx: execution context
     * \param[in] s: linear solver handler
     * \return true on success
     */
    [[nodiscard]] virtual bool updateLinearSolver(
        Context& ctx, LinearSolverHandler s) noexcept;
    /*!
     * \brief set the linear solver used for the reduced system arising from
     * the elimination of the multi-point constraints
     * \param[in, out] ctx: execution context
     * \param[in] s: linear solver
     * \return true on success
     */
    [[nodiscard]] virtual bool updateEliminationLinearSolver(
        Context& ctx, std::unique_ptr<LinearSolver> s) noexcept;
    /*!
     * \brief set the linear solver used for the reduced system arising from
     * the elimination of the multi-point constraints
     * \param[in, out] ctx: execution context
     * \param[in] s: linear solver
     * \param[in] p: linear solver preconditioner
     * \return true on success
     */
    [[nodiscard]] virtual bool updateEliminationLinearSolver(
        Context& ctx,
        std::unique_ptr<LinearSolver> s,
        std::unique_ptr<LinearSolverPreconditioner> p) noexcept;
    /*!
     * \brief set the linear solver used for the reduced system arising from
     * the elimination of the multi-point constraints
     * \param[in, out] ctx: execution context
     * \param[in] s: linear solver handler
     * \return true on success
     */
    [[nodiscard]] virtual bool updateEliminationLinearSolver(
        Context& ctx, LinearSolverHandler s) noexcept;
    /*!
     * \brief get the linear solver used for the reduced system arising from
     * the elimination of the multi-point constraints
     * \return the linear solver, empty if it is not set
     */
    [[nodiscard]] OptionalReference<LinearSolver> getEliminationLinearSolver()
        noexcept {
      return this->elimination_linear_solver.get();
    }
    //! \return the main linear solver, empty if it is not set
    [[nodiscard]] OptionalReference<LinearSolver> getLinearSolver() noexcept {
      return this->linear_solver.get();
    }
    /*!
     * \brief return the linear solver preconditioner
     * \return the preconditioner, empty if it is not set
     * \note this method is meant for the nonlinear solvers, see
     * `AbstractNonLinearSolver::checkSetup`; end users shall not need it
     */
    [[nodiscard]] OptionalReference<LinearSolverPreconditioner>
    getLinearSolverPreconditioner() noexcept {
      return this->linear_solver_preconditioner.get();
    }
    /*!
     * \brief method called before each resolution
     *
     * This method must be called before `solve`: this is not done automatically
     * as this is the case for `NonLinearEvolutionProblem::solve`. This is
     * mostly motivated by unit testing, see `PredictionTest` for an example.
     *
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return true on success
     */
    [[nodiscard]] virtual bool setup(Context& ctx,
                                     const real t,
                                     const real dt) noexcept;
    //
    [[nodiscard]] FiniteElementDiscretization getFiniteElementDiscretization()
        const noexcept override;
    [[nodiscard]] Hypothesis getHypothesis() const noexcept override;
    [[nodiscard]] bool setMaterialsNames(
        Context& ctx,
        const std::map<size_type, std::string>& ids) noexcept override;
    [[nodiscard]] bool setBoundariesNames(
        Context& ctx,
        const std::map<size_type, std::string>& ids) noexcept override;
    [[nodiscard]] mfem::Vector& getUnknowns(
        const TimeStepStage ts) noexcept override;
    [[nodiscard]] const mfem::Vector& getUnknowns(
        const TimeStepStage ts) const noexcept override;
    /*!
     * \return the list of material identifiers for which a behaviour
     * integrator has been defined, empty if the multi material support is
     * disabled.
     */
    [[nodiscard]] std::vector<size_type> getAssignedMaterialsIdentifiers()
        const noexcept override;
    [[nodiscard]] std::optional<size_type> getMaterialIdentifier(
        Context& ctx, const Parameter& m) const noexcept override;
    [[nodiscard]] std::optional<size_type> getBoundaryIdentifier(
        Context& ctx, const Parameter& m) const noexcept override;
    [[nodiscard]] std::optional<std::vector<size_type>> getMaterialsIdentifiers(
        Context& ctx, const Parameter& m) const noexcept override;
    [[nodiscard]] std::optional<std::vector<size_type>>
    getBoundariesIdentifiers(Context& ctx,
                             const Parameter& m) const noexcept override;
    OptionalReference<const Material> getMaterial(
        Context& ctx,
        const Parameter& m,
        const size_type b) const noexcept override;
    OptionalReference<Material> getMaterial(
        Context& ctx, const Parameter& m, const size_type b) noexcept override;
    [[nodiscard]] std::optional<size_type> getNumberOfBehaviourIntegrators(
        Context& ctx, const Parameter& m) const noexcept override;
    OptionalReference<const AbstractBehaviourIntegrator> getBehaviourIntegrator(
        Context& ctx,
        const Parameter& m,
        const size_type b) const noexcept override;
    OptionalReference<AbstractBehaviourIntegrator> getBehaviourIntegrator(
        Context& ctx, const Parameter& m, const size_type b) noexcept override;
    OptionalReference<const AbstractBehaviourIntegrator> getBehaviourIntegrator(
        Context& ctx,
        const BehaviourIntegratorIdentifier& obi) const noexcept override;
    OptionalReference<AbstractBehaviourIntegrator> getBehaviourIntegrator(
        Context& ctx,
        const BehaviourIntegratorIdentifier& obi) noexcept override;
    std::optional<std::vector<BehaviourIntegratorIdentifier>>
    addBehaviourIntegrator(Context& ctx,
                           const std::string& n,
                           const Parameter& m,
                           const std::string& l,
                           const std::string& b) noexcept override;
    std::optional<std::vector<BehaviourIntegratorIdentifier>>
    addBehaviourIntegrator(Context& ctx,
                           const std::string& n,
                           const Parameter& m,
                           const std::string& l,
                           const std::string& b,
                           const Parameters& params) noexcept override;
    std::optional<std::vector<BehaviourIntegratorIdentifier>>
    addBehaviourIntegrator(Context& ctx,
                           const std::string& n,
                           const Parameters& params) noexcept override;
    [[nodiscard]] std::vector<size_type> getEssentialDegreesOfFreedom()
        const override;
    [[nodiscard]] bool areStiffnessOperatorsFromLastIterationAvailable()
        const noexcept override;
    [[nodiscard]] std::optional<LinearizedOperators> getLinearizedOperators(
        Context& ctx, const mfem::Vector& U) noexcept override;
    [[nodiscard]] const std::vector<
        std::unique_ptr<AbstractDirichletBoundaryCondition>>&
    getDirichletBoundaryConditions() const noexcept override;
    [[nodiscard]] const std::vector<std::unique_ptr<AbstractBoundaryCondition>>&
    getBoundaryConditions() const noexcept override;
    //! \brief expose the other addBoundaryCondition overloads of the base class
    using AbstractNonLinearEvolutionProblem::addBoundaryCondition;
    /*!
     * \brief add a multi-point constraint
     * \param[in, out] ctx: execution context
     * \param[in] c: multi-point constraint
     * \return true on success
     * \note multi-point constraints are boundary conditions from the user
     * point of view, although their internal treatment is totally different
     * \note the degrees of freedom involved in a multi-point constraint must
     * not be handled by another multi-point constraint or by an essential
     * boundary condition, else an error is registered. For a unilateral
     * constraint, the essential boundary conditions are only checked by the
     * non linear solver, for the active rows
     */
    [[nodiscard]] bool addBoundaryCondition(
        Context& ctx, std::unique_ptr<AbstractConstraint> c) noexcept override;
    /*!
     * \brief add a boundary condition or a multi-point constraint from its
     * name and parameters
     * \param[in, out] ctx: execution context
     * \param[in] n: name of the boundary condition or of the multi-point
     * constraint
     * \param[in] p: parameters of the boundary condition or of the
     * multi-point constraint
     * \return true on success
     * \note the name is looked up in the `ConstraintFactory` and in the
     * `BoundaryConditionFactory`
     * \see AbstractNonLinearEvolutionProblem::addBoundaryCondition
     */
    [[nodiscard]] bool addBoundaryCondition(
        Context& ctx,
        std::string_view n,
        const Parameters& p) noexcept override;
    /*!
     * \brief get the Lagrange multipliers associated with the multi-point
     * constraints
     * \param[in, out] ctx: execution context
     * \param[out] lambda: the Lagrange multipliers, sized as the total
     * number of constraint rows
     * \return true on success
     * \note the multipliers are only available when the constraints are
     * enforced by the :cxx:`ConstrainedNewtonSolver` nonlinear solver
     */
    [[nodiscard]] bool getConstraintMultipliers(
        Context& ctx, mfem::Vector& lambda) noexcept override;
    /*!
     * \brief return the multi-point constraint enforcement mechanism
     * \return the enforcement mechanism, shared by the constrained Newton
     * solver and by the prediction
     * \note this method is meant for the nonlinear solvers and for the
     * prediction; end users shall not need it
     */
    ConstraintEnforcement& getConstraintEnforcement() noexcept {
      return constraint_enforcement;
    }
    /*!
     * \return the list of registered multi-point constraints
     * \warning the returned constraints must not be modified
     */
    [[nodiscard]] const std::vector<std::unique_ptr<AbstractConstraint>>&
    getConstraints() const noexcept;
    [[nodiscard]] bool addLoadingEvolution(
        Context& ctx, std::string_view n, const Parameter& p) noexcept override;
    [[nodiscard]] bool addLoadingEvolution(
        Context& ctx,
        std::string_view n,
        std::shared_ptr<AbstractLoadingEvolution> loading) noexcept override;
    [[nodiscard]] bool containsLoadingEvolution(
        std::string_view n) const noexcept override;
    [[nodiscard]] std::shared_ptr<AbstractLoadingEvolution> getLoadingEvolution(
        Context& ctx, std::string_view n) const noexcept override;
    LoadingEvolutionManager& getLoadingEvolutionManager() noexcept override;
    const LoadingEvolutionManager& getLoadingEvolutionManager()
        const noexcept override;
    void setPredictionPolicy(const PredictionPolicy& p) noexcept override;
    [[nodiscard]] bool setSolverParameters(
        Context& ctx, const Parameters& params) noexcept override;
    /*!
     * \brief register an additional convergence criterion
     * \param[in, out] ctx: execution context
     * \param[in] criterion: additional convergence criterion
     * \return true on success
     * \note this method fails when PETSc is used, since the additional
     * convergence criteria are not supported by `mfem::PetscNonlinearSolver`
     */
    [[nodiscard]] bool addAdditionalConvergenceCriterion(
        Context& ctx,
        std::shared_ptr<AbstractNonLinearSolverConvergenceCriterion>
            criterion) noexcept override;
    [[nodiscard]] PredictionPolicy getPredictionPolicy()
        const noexcept override;
    /*!
     * \brief get the non linear solver
     * \warning this method shall not be called when PETSc is used: the
     * non-linear solver is then not available, since
     * `mfem::PetscNonlinearSolver` does not derive from
     * `AbstractNonLinearSolver`
     */
    [[nodiscard]] AbstractNonLinearSolver& getSolver() noexcept;
    /*!
     * \brief solve the non linear problem over the given time step
     * \param[in, out] ctx: execution context
     * \param[in] t: time at the beginning of the time step
     * \param[in] dt: time increment
     * \return the output of the non linear resolution
     * \note `setup` must be called before
     */
    [[nodiscard]] NonLinearResolutionOutput solve(
        Context& ctx, const real t, const real dt) noexcept override;
    [[nodiscard]] bool revert(Context& ctx) noexcept override;
    [[nodiscard]] bool update(Context& ctx) noexcept override;
    //! \brief destructor
    ~NonLinearEvolutionProblemImplementationBase() override;

   protected:
    /*!
     * \brief declare the degrees of freedom handled by Dirichlet boundary
     * conditions.
     * \param[in] dofs: list of degrees of freedom
     *
     * \note copy is required to create a mutable mfem::Array
     */
    virtual void markDegreesOfFreedomHandledByDirichletBoundaryConditions(
        std::vector<size_type> dofs) = 0;
    /*!
     * \brief check that the given degrees of freedom are handled by no
     * multi-point constraint and, optionally, by no essential boundary
     * condition already registered in the problem
     * \param[in, out] ctx: execution context
     * \param[in] dofs: degrees of freedom handled by the essential boundary
     * condition or by the multi-point constraint being added
     * \param[in] new_constraint: multi-point constraint being added. This
     * shall be null when an essential boundary condition is added: two
     * essential boundary conditions may share degrees of freedom, e.g. at the
     * corner of two adjacent boundaries
     * \return true on success
     *
     * \note the essential boundary conditions and the unilateral constraints
     * are not checked against each other, so that a contact boundary may share
     * nodes with a clamped boundary. If such a node comes into contact, the
     * conflict is reported by `ConstrainedNewtonSolver`
     * \note the elimination strategy used by `ConstrainedNewtonSolver`
     * requires that the blocks of constraints do not share degrees of
     * freedom, and a degree of freedom handled by an essential boundary
     * condition cannot be slaved by a multi-point constraint. In parallel
     * computations, the result of the check must be the same on all the
     * processes, else the computation would be desynchronized
     */
    [[nodiscard]] bool checkDofsAreNotShared(
        Context& ctx,
        const std::vector<size_type>& dofs,
        const AbstractConstraint* const new_constraint) const noexcept;
    /*!
     * \brief set the time increment
     * \param[in] dt: time increment
     */
    virtual void setTimeIncrement(const real dt);
    //! \brief underlying finite element discretization
    FiniteElementDiscretization fe_discretization;
    //! \brief list of Dirichlet boundary conditions
    std::vector<std::unique_ptr<AbstractDirichletBoundaryCondition>>
        dirichlet_boundary_conditions;
    //! \brief list of multi-point constraints
    std::vector<std::unique_ptr<AbstractConstraint>> constraints;
    //! \brief multi-point constraint enforcement mechanism, shared by the
    //! constrained Newton solver and by the prediction
    ConstraintEnforcement constraint_enforcement;
    /*!
     * \brief a boolean value to specify if the initialization phase is still
     * open.
     *
     * This initialization phase ends at the first call to the `setup` method,
     * i.e. at the first call of the `NonLinearEvolutionProblem::solve` method.
     */
    bool initialization_phase = true;
    //! \brief if the stiffness operators of the last iteration are available
    bool hasStiffnessOperatorsBeenComputed = false;
    //! \brief unknowns at the beginning of the time step
    mfem::Vector u0;
    //! \brief unknowns at the end of the time step
    mfem::Vector u1;
    //! \brief nonlinear solver
    std::unique_ptr<AbstractNonLinearSolver> solver;
#ifdef MFEM_USE_PETSC
    //! \brief newton solver
    std::unique_ptr<mfem::PetscNonlinearSolver> petsc_solver;
#endif /* MFEM_USE_PETSC */
    //! \brief linear solver
    std::unique_ptr<LinearSolver> linear_solver;
    //! \brief linear solver preconditioner
    std::unique_ptr<LinearSolverPreconditioner> linear_solver_preconditioner;
    //! \brief linear solver used for the reduced system arising from the
    //! elimination of the multi-point constraints
    std::unique_ptr<LinearSolver> elimination_linear_solver;
    //! \brief preconditioner of the linear solver used for the reduced system
    std::unique_ptr<LinearSolverPreconditioner>
        elimination_linear_solver_preconditioner;
    /*!
     * \brief pointer to the underlying domain integrator
     * The memory associated with this pointer must be released in derived class
     */
    MultiMaterialNonLinearIntegrator* const mgis_integrator = nullptr;
    //! \brief registered boundary conditions
    std::vector<std::unique_ptr<AbstractBoundaryCondition>> boundary_conditions;
    //! \brief prediction policy
    PredictionPolicy prediction_policy;
    //! \brief modelling hypothesis
    const Hypothesis hypothesis;
  };  // end of struct NonLinearEvolutionProblemImplementationBase

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEAREVOLUTIONPROBLEMIMPLEMENTATIONBASE_HXX */
