/*!
 * \file   MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx
 * \brief  This file declares the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX

#include <memory>
#include <string>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ConstraintEnforcement.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolverBase.hxx"

namespace mfem {
  // forward declarations
  class Eliminator;
  class EliminationProjection;
  class HypreParMatrix;
}  // namespace mfem

namespace mfem_mgis {

  // forward declarations
  template <bool parallel>
  struct NonLinearEvolutionProblemImplementation;
  struct AbstractConstraint;
  struct AccelerationAlgorithm;

  /*!
   * \brief implementation of the Newton solver accounting for multi-point
   * constraints
   *
   * This is the unique nonlinear solver enforcing the multi-point
   * constraints registered in the problem, i.e. constraints reading
   * `C u = d`, where `C` is a sparse matrix whose columns are numbered in
   * the true degrees of freedom of the finite element space. Each
   * constraint chooses its enforcement strategy, see
   * `AbstractConstraint::getStrategy`:
   *
   * - the constraints whose strategy is `Strategy::Elimination` are
   *   enforced by elimination. The degrees of freedom are split into
   *   primary (free) degrees of freedom and secondary (slaved) degrees of
   *   freedom, one per constraint row, such that each block of constraints
   *   defined by the row starts of the constraint matrix can be solved
   *   independently: `u_s = B_s^{-1} (d - B_p u_p)`;
   * - the constraints whose strategy is `Strategy::LagrangeMultipliers`
   *   are enforced by Lagrange multipliers through the coupled KKT system
   *   described below.
   *
   * In sequential computations, the solution is parameterized as
   * `u = g + T u_p`, where `g` is a particular solution of `C g = d` for
   * the elimination constraints and `T` is a lifting map such that
   * `C T = 0` (`T` is the identity when no constraint is enforced by
   * elimination). Let `M u = d_M` be the multiplier constraints and
   * `B = M T`, `d = d_M − M g` their expression in the primary unknowns.
   * At each Newton iteration, the coupled system
   *
   * ```
   * [ T^T J T + B^T W B    B^T ] [ du_p ]   [ -T^T ( R(u) + M^T lambda
   * [ B                    0   ] [ dlambda ]   + M^T W (M u - d_M) ) ]
   *                                     = [ d - B u_p                ]
   * ```
   *
   * is solved, where `J` is the jacobian of the problem, `R(u)` its
   * residual and `lambda` the Lagrange multipliers, which are updated at
   * each iteration. The residual monitored by the Newton iterations is
   * the projected augmented residual `T^T ( R(u) + M^T lambda + M^T W (M u -
   * d_M) )`, which vanishes only at a solution satisfying both the
   * equilibrium equations and the multiplier constraints. The rows `M` of
   * the multiplier constraints may depend on the unknowns, e.g. the contact
   * normal of a unilateral contact evaluated at the deformed position of
   * the nodes: they are refreshed at the current estimate at each Newton
   * iteration, see `refreshConstraintRows`, so that the monitored residual
   * is the residual of the continuous constraint and the tangent assembled
   * for the coupled system, curvature term included, is its exact tangent.
   * `W` is a diagonal
   * matrix built from the diagonal terms of `J` associated with each row of `M`
   * and from the norms of these rows: the residual of the constraints is then a
   * force, which can be compared to `R(u)` whatever the units. The rows `B` of
   * the coupled system are scaled likewise, for the iterative linear solvers.
   * When no multiplier constraint is present, the system reduces to the
   * reduced system `T^T J T` and the residual to `T^T R(u)`. The unilateral
   * constraints are handled by the same active-set method for both
   * strategies, the exposed rows being eliminated or multiplied according
   * to the strategy of the constraint.
   *
   * In parallel computations, the constraints are enforced with the same
   * strategies, using the projection operator `P` associated with the
   * elimination: the residual is projected onto the null space of the
   * constraints, `r_c = P^T r`, and the jacobian is reduced, `J_c = P^T J
   * P`, the zero rows introduced by the slaved degrees of freedom being
   * replaced by identity rows. The correction is finally lifted back to the
   * full space, `c = P c_c`. Each block of constraints must be
   * processor-local, i.e. the degrees of freedom involved in a block must be
   * owned by the same process, and a slaved degree of freedom must not be
   * involved in another block. This is ensured by
   * `ImposedNormalDisplacementConstraint`, where blocks are grouped per
   * boundary node. The constraints which tie degrees of freedom of several
   * processes provide a row defining a quantity which must be the same on
   * all the processes, see `AbstractConstraint::getCoarseRow`: a degree of
   * freedom is also slaved on each of these processes, except one. The
   * constraints enforced by Lagrange multipliers are also supported: their
   * rows are processor-local and their columns are numbered in the true
   * degrees of freedom of the process owning the row, and the coupled KKT
   * system is assembled in an interleaved ordering where the degrees of
   * freedom of a process and its multiplier rows form a contiguous global
   * range owned by the process, see
   * `ConstraintEnforcement::assembleCoupledSystemParallel`. The constraints
   * tying degrees of freedom of several processes are rejected when at
   * least one constraint is enforced by Lagrange multipliers.
   *
   * \warning the right-hand side `d` of the constraints may depend on the
   * time at the end of the time step, through the `updateConstraintValue`
   * method, but must not depend on the solution; the exceptions are the
   * unilateral constraints, whose active-set rows are refreshed by
   * `updateActiveSet` between the active-set iterations, and the rows of
   * the constraints enforced by Lagrange multipliers whose geometry
   * depends on the unknowns, which are refreshed at each Newton iteration
   * by `refreshConstraintRows`, see
   * `AbstractConstraint::refreshConstraintRows`
   * \warning the constrained degrees of freedom must not be handled by
   * Dirichlet boundary conditions
   * \see AbstractConstraint
   */
  struct MFEM_MGIS_EXPORT ConstrainedNewtonSolver : public NewtonSolverBase {
#ifdef MFEM_USE_MPI
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    ConstrainedNewtonSolver(NonLinearEvolutionProblemImplementation<true>& p);
#endif /* MFEM_USE_MPI */
    /*!
     * \brief constructor
     * \param[in] p: non linear evolution problem
     */
    ConstrainedNewtonSolver(NonLinearEvolutionProblemImplementation<false>& p);
    /*!
     * \brief solve the non linear problem
     * \param[in] b: right hand side, unused
     * \param[in, out] x: initial guess, then solution
     * \note the initial guess is projected onto the feasible set defined by
     * the constraints before running the Newton iterations
     */
    void Mult(const mfem::Vector& b, mfem::Vector& x) const override;
    /*!
     * \brief get the Lagrange multipliers associated with the multi-point
     * constraints
     * \param[in, out] ctx: execution context
     * \param[out] lambda: the Lagrange multipliers, sized as the total
     * number of constraint rows, ordered as the constraint rows. They
     * represent the forces required to enforce the constraints, in the
     * convention `A x + C^T lambda = f`.
     * \return true on success
     * \note the multipliers of the constraints enforced by Lagrange
     * multipliers are the unknowns of the coupled system, they are returned
     * as stored in the solver. The multipliers of the constraints enforced
     * by elimination are recovered from the solution provided by the last
     * call to `Mult`. In parallel computations, only the elimination
     * strategy is supported and the multipliers are stored on the processes
     * owning the associated constraint rows.
     */
    [[nodiscard]] bool getLagrangeMultipliers(
        Context& ctx, mfem::Vector& lambda) const noexcept override;
    //! \return true as the multi-point constraints are enforced by this solver
    [[nodiscard]] bool areMultiPointConstraintsEnforced()
        const noexcept override;
    /*!
     * \brief set the solver parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters
     * \return true on success
     * \note in addition to the parameters supported by
     * `NonLinearSolverBase::setSolverParameters`, the following parameters are
     * supported:
     * - `MaximumActiveSetIterations`: the maximum number of active-set
     *   iterations performed for unilateral constraints. This parameter is
     *   optional, defaults to 100 and must be a strictly positive integer;
     * - `FrozenTangent`: the constant-operator solve mode of issue #594. This
     *   parameter is optional, defaults to false. When it is true, the jacobian
     *   of the internal Newton solves is assembled once, at the first Newton
     *   iteration of each internal solve, and frozen during the remaining
     *   iterations of the solve, only the right-hand side being updated: the
     *   active-set loop is left untouched and the fixed point of the resolution
     *   is the one of the exact tangent, the rate is not. In parallel
     *   computations the frozen reduced jacobian is a deep copy of the one
     *   owned by the enforcement, which recomputes it at each call;
     * - `Acceleration`: the fixed-point acceleration of the chord iteration
     *   created by the frozen tangent, e.g. `CrossSecant`. This parameter is
     *   optional, defaults to `None`, and is only meaningful when
     *   `FrozenTangent` is true: freezing the tangent drops the curvature and
     *   the material tangent updates, the inner convergence slows down and the
     *   acceleration carries it. The valid values are `None` and the names
     *   registered by `make_acceleration_algorithm`
     */
    [[nodiscard]] bool setSolverParameters(
        Context& ctx, const Parameters& params) noexcept override;
    /*!
     * \return the names of the parameters which are specific to this solver,
     * i.e. which are not supported by the solvers of the problems without
     * multi-point constraints
     */
    [[nodiscard]] static std::vector<std::string>
    getSpecificParametersList() noexcept;
    /*!
     * \brief return the number of active-set iterations carried out during
     * the last resolution to stabilise the active sets of the unilateral
     * constraints
     */
    [[nodiscard]] size_type getActiveSetIterations() const noexcept override;
    /*!
     * \brief discard the warm-start state built during the last resolution, so
     * that a retry after a `revert`, e.g. by substepping, does not start from
     * the discarded solution, see `AbstractNonLinearSolver::revert` and the H3
     * audit finding
     */
    void revert() noexcept override;
    //! \brief destructor
    ~ConstrainedNewtonSolver() override;

   protected:
    /*!
     * \brief compute the residual
     * \param[out] r: residual, projected onto the null space of the
     * constraints. The entries associated with the slaved degrees of freedom
     * are set to zero.
     * \param[in] u: current estimate of the unknowns
     */
    void computeResidual(mfem::Vector& r, const mfem::Vector& u) const override;
    /*!
     * \brief return the jacobian of the system
     * \param[in] u: current estimate of the unknowns
     * \return the reduced jacobian of the problem at `u`, i.e. `T^T J T` in
     * sequential computations and `P^T J P` in parallel computations, where
     * `J` is the jacobian of the problem at `u` and `T` and `P` are
     * respectively the lifting map and the projection operator of the
     * constraints
     */
    mfem::Operator& getJacobian(const mfem::Vector& u) const override;
    /*!
     * \brief compute the correction associated with the given residual
     * \param[out] c: opposite of the Newton correction, lifted back to the
     * full space
     * \param[in] r: residual, projected onto the null space of the
     * constraints
     * \param[in] u: current estimate of the unknowns
     * \return true on success
     */
    bool computeNewtonCorrection(mfem::Vector& c,
                                 const mfem::Vector& r,
                                 const mfem::Vector& u) const noexcept override;
    /*!
     * \return the linear solver provided for the elimination of the
     * constraints when it is set, else the main linear solver
     */
    [[nodiscard]] LinearSolver& getCorrectionLinearSolver()
        const noexcept override;
    /*!
     * \note the residual is the sum of the internal forces and of the forces
     * of the constraints, whose norms are equal at the solution: the round-off
     * errors are proportional to them
     */
    [[nodiscard]] real getMinimalReferenceNorm() const noexcept override;
    /*!
     * \brief post-process the updated estimate of the unknowns: accelerate the
     * chord iteration created by the frozen tangent
     * \param[in, out] x: the updated estimate, i.e. the value of the chord
     * iteration map at the previous estimate; on output, the accelerated
     * estimate, set to the updated estimate when no acceleration is selected
     * or when the extrapolation is degenerate
     * \param[in] c: the correction computed with the frozen jacobian
     * \param[in] update: the one-based index of the fixed-point update within
     * the resolution
     * \return true on success
     * \note the acceleration is applied to the sequence of the iterates of the
     * chord iteration, before the next evaluation of the iteration map: the
     * accelerated iterate is an iteration parameter which may leave the domain
     * where the material is integrable, the integration trial of the next
     * iteration and the reduction of the correction amplitude in case of
     * failure are the guards against it. The iteration history is reset at the
     * first update of each internal solve, see `NewtonSolverBase::Mult`, and
     * at the beginning of each resolution, see `resetFrozenTangentState`. The
     * extrapolation is rejected when it is not finite, the updated estimate
     * being kept in this case. This method does nothing when no acceleration
     * is selected, see the `Acceleration` parameter of `setSolverParameters`
     * \see NewtonSolverBase::postProcessUnknownsEstimate, issue #594
     */
    bool postProcessUnknownsEstimate(mfem::Vector& x,
                                     const mfem::Vector& c,
                                     size_type update) const noexcept override;

   private:
    /*!
     * \brief build the data required to enforce the constraints
     * \return true on success
     * \note this method is called by `Mult` when the data has not been built
     * yet or is not up to date, see `isConstraintDataUpToDate`
     */
    [[nodiscard]] bool buildConstraintData() const noexcept;
    /*!
     * \brief refresh the rows of the constraints enforced by Lagrange
     * multipliers at the current estimate of the unknowns, and sync the
     * enforcement data and the records with them
     * \param[in] u: current estimate of the unknowns
     * \return true on success
     * \note this method is called at each Newton iteration by
     * `computeResidual`: the residual driven to zero is then the residual of
     * the continuous constraint, whose tangent contains the curvature term
     * assembled by the enforcement, so that the Newton iteration on the
     * coupled system is consistent, issue #582. The rows of the constraints
     * enforced by elimination are left untouched: they enter the lifting
     * map, which is rebuilt only at the active-set iterations, see
     * `buildConstraintData`. The records are re-snapshotted, so that
     * `isConstraintDataUpToDate` keeps reporting that the constraint data is
     * up to date: the enforcement data are synced with the refreshed rows
     * \see AbstractConstraint::refreshConstraintRows,
     * ConstraintEnforcement::refreshMultiplierRows
     */
    [[nodiscard]] bool refreshConstraintRows(
        const mfem::Vector& u) const noexcept;
    //! \brief set the sizes of the work vectors from the enforcement data
    void resizeWorkVectors() const noexcept;
    /*!
     * \brief solve the constrained problem, see `Mult`
     * \param[in] b: right-hand side
     * \param[in, out] x: estimate of the unknowns on input, solution on output
     */
    void solveConstrainedProblem(const mfem::Vector& b, mfem::Vector& x) const;
    /*!
     * \return true if the constraint data has been built and if no constraint
     * has been added, no strategy has been changed and no number of rows has
     * been changed since, e.g. because the rigid body of a contact has been
     * changed. The result is the same on all the processes
     */
    [[nodiscard]] bool isConstraintDataUpToDate() const noexcept;
    /*!
     * \brief compute the diagonal of the jacobian of the problem, once per
     * resolution
     * \param[in] u: current estimate of the unknowns
     * \note this call is collective in parallel computations
     */
    void computeJacobianDiagonal(const mfem::Vector& u) const;
    /*!
     * \brief compute the characteristic stiffness of each row of
     * `multiplier_matrix`, if not already done, i.e. the largest diagonal term
     * of the jacobian among the degrees of freedom of the row. The stiffness
     * of the rest of the problem must not be used: it would spoil the
     * reference norm of the residual, hence the tolerances. The stiffnesses
     * are constant during a resolution
     * \param[in] u: current estimate of the unknowns
     */
    void computeMultiplierRowStiffnesses(const mfem::Vector& u) const;
    /*!
     * \brief compute the particular solution of `C g = d`
     * \note this method is called at the beginning of each call to `Mult`,
     * since the right-hand side of the constraints may have been updated
     */
    void computeParticularSolution() const noexcept;
    /*!
     * \brief project the unknowns onto the feasible set defined by the
     * constraints
     * \param[in, out] u: unknowns
     */
    void project(mfem::Vector& u) const noexcept;
    /*!
     * \brief mark the resolution as failed
     * \note this method resets the statistics reported through the MFEM
     * iterative solver interface so that they are consistent with the
     * `converged` flag: the number of iterations is set to zero, the final
     * residual norm to the maximum representable value and the iteration
     * information is cleared. Every failure path of `Mult` shall call it, else
     * `GetNumIterations`, `GetFinalNorm` and `getIterationsInformation` may
     * disagree with `GetConverged`
     */
    void markResolutionFailure() const noexcept;
    /*!
     * \brief reset the state of the constant-operator solve mode: the frozen
     * jacobian, the record that it is set on the linear solver and the
     * acceleration history
     * \note this method is called at the beginning of each resolution, by
     * `solveConstrainedProblem`, when the constraint data are rebuilt, and by
     * `revert`: the frozen jacobian is valid only for the internal solves run
     * with the current constraint data and the current problem state, and the
     * linear solver may be set again between two resolutions
     * \see setSolverParameters, issue #594
     */
    void resetFrozenTangentState() const noexcept;
    /*!
     * \brief diagnose the failure of a resolution involving constraints
     * enforced by Lagrange multipliers
     *
     * Linearly dependent multiplier rows make the coupled KKT system
     * singular: the linear solvers produce estimates which are not usable and
     * the resolution fails with a message about the non convergence, without
     * indicating the cause. The Gram matrix of the rows owned by each process
     * is built and its singularity is detected by an LU decomposition without
     * pivoting: the rows owned by two distinct processes have disjoint
     * supports, except for the extra rows, whose remote columns may fall into
     * the subdomain of another process, so a dependence spanning the rows of
     * several processes through these remote columns is not detected and the
     * caller keeps its generic message. When a dependence is detected, an
     * error message naming the constraints involved in it is registered.
     * \param[in, out] ctx: execution context
     * \note this method is not marked `noexcept`: the Gram matrix is built in
     * a dynamic buffer and an allocation failure shall be reported by the
     * `catch (...)` handler of the caller instead of terminating the process,
     * see the A34 audit finding. It is called by the failure paths of
     * `solveConstrainedProblem` only
     */
    void diagnoseMultiplierRowDependence(Context& ctx) const;
    /*!
     * \brief add the friction contributions of the contact constraints
     * involving friction to the residual and to the jacobian
     * \param[in] u: current estimate of the solution
     * \param[out] residual: residual, to which the friction force is added
     * \param[out] jacobian: jacobian, to which the consistent friction
     * tangent is added
     * \return true on success
     * \note the normal contact multipliers, which set the friction bound, are
     * the normal forces supported by the contacted nodes. For the contact
     * constraints enforced by Lagrange multipliers, they are the multipliers
     * of the coupled system, stored in `ConstraintEnforcement::multipliers`.
     * For the contact constraints enforced by elimination, they are read from
     * the estimate of the multipliers maintained by this solver and refreshed
     * at each Newton step from the residual of the current iterate, so that
     * the bound is self-consistent with the load it generates. A contact
     * constraint enforced by elimination for which no estimate is available
     * yet sees a zero friction bound.
     * \note this method is a thin adapter to the shared friction accumulation
     * `addFrictionContributions`, see
     * `MFEMMGIS/Constraints/FrictionAccumulation.hxx`: it supplies the
     * execution context, the constraints of the problem, the enforcement and
     * the multiplier estimate, and the accumulation itself is shared with
     * the prediction of the unknowns at the beginning of a time step, see
     * issue #593. The friction law is added by the constraint itself, see
     * `ContactConstraintBase::addFrictionContribution`. A failure is registered
     * in the execution context and surfaced by the non linear solver
     * convergence failure
     */
    [[nodiscard]] bool addFrictionContributions(
        const mfem::Vector& u, mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) const noexcept;
    /*!
     * \brief finalize the friction tangent collected by
     * `addFrictionContributions` and strip the essential degrees of freedom
     * from it, so that both branches of `getJacobian` share the same policy
     * \param[in, out] jacobian: friction tangent, not finalized
     * \note thin adapter to the shared `finalizeFrictionTangent`, see
     * `MFEMMGIS/Constraints/FrictionAccumulation.hxx`. The friction tangent
     * is added to the collected matrix without finalizing it, see
     * `ContactConstraintBase::addFrictionContribution`.
     * In parallel computations, the rows and the columns of the essential
     * degrees of freedom are eliminated from the jacobian of the problem,
     * hence from the friction tangent, as the friction residual is zeroed at
     * the essential degrees of freedom by `computeResidual`. In sequential
     * computations there is nothing to strip: the essential degrees of
     * freedom are not primary degrees of freedom, the rows which act on them
     * are withheld by
     * `RigidBodyUnilateralContact::notifyEssentialContactDofs`, and the
     * partial cases hit the enforcement guard
     */
    void finalizeFrictionTangent(mfem::SparseMatrix& jacobian) const noexcept;
    /*!
     * \brief check whether at least one contact constraint involves friction
     * \note this cheap scan allows the solver to skip the friction machinery
     * entirely when no contact involves friction
     */
    [[nodiscard]] bool hasFrictionContacts() const noexcept;
    /*!
     * \brief check whether at least one contact constraint is enforced by the
     * force-as-load splitting route of issue #594
     * \note this cheap scan allows the solver to skip the splitting machinery
     * entirely when no contact uses the splitting route
     * \see ContactConstraintBase::isSplittingEnforced
     */
    [[nodiscard]] bool hasSplittingContacts() const noexcept;
    /*!
     * \brief add the normal contact forces of the contact constraints enforced
     * by the splitting route to the residual
     * \param[in] u: current estimate of the solution
     * \param[out] residual: residual, to which the contact forces are added
     * \return true on success
     * \note the contact forces enter the primal solve as explicit loads, the
     * contact tangent being dropped: the frozen stiffness carries no penalty
     * term, see ContactConstraintBase::addSplittingContribution and issue
     * #594. A failure is registered in the execution context
     */
    [[nodiscard]] bool addSplittingContributions(
        const mfem::Vector& u, mfem::Vector& residual) const noexcept;
    /*!
     * \brief initialize the normal contact force dual variable of the contact
     * constraints enforced by the splitting route at the beginning of a
     * resolution
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step
     * \return true on success
     * \see ContactConstraintBase::initializeSplittingState
     */
    [[nodiscard]] bool initializeSplittingStates(
        Context& ctx, const mfem::Vector& u0) const noexcept;
    /*!
     * \brief initialize the friction state of the contact constraints at the
     * beginning of a resolution
     * \param[in, out] ctx: execution context
     * \param[in] u0: solution at the beginning of the time step
     * \return true on success
     */
    [[nodiscard]] bool initializeFrictionStates(
        Context& ctx, const mfem::Vector& u0) const noexcept;
    /*!
     * \brief update the friction state of the contact constraints involving
     * friction from the solution and the multipliers of the last internal
     * solve
     * \param[in, out] ctx: execution context
     * \param[in] u: solution provided by the last internal solve
     * \param[in] lambda: multipliers provided by the last internal solve
     * \param[in] residual_tolerance: tolerance on the residual, below which a
     * friction force is not significant
     * \param[out] changed: set to true if the exposed constraint data must be
     * rebuilt
     * \param[out] moved: set to true if the friction forces moved, so that
     * the active-set loop must iterate again
     * \return true on success
     */
    [[nodiscard]] bool updateFrictionStates(Context& ctx,
                                            const mfem::Vector& u,
                                            const mfem::Vector& lambda,
                                            const real residual_tolerance,
                                            bool& changed,
                                            bool& moved) const noexcept;
    /*!
     * \brief compute the friction forces, as added to the residual
     * \param[in] u: current estimate of the unknowns
     */
    [[nodiscard]] mfem::Vector computeFrictionForces(
        const mfem::Vector& u) const noexcept;
    /*!
     * \brief check whether at least one contact constraint involves friction
     * and is enforced by elimination
     * \note the estimate of the normal contact forces maintained by this
     * solver is refreshed at each Newton step only in this case: the
     * multipliers of the constraints enforced by Lagrange multipliers are
     * the exact unknowns of the coupled system, see
     * `ConstraintEnforcement::multipliers`
     */
    [[nodiscard]] bool hasEliminationFrictionContacts() const noexcept;
    /*!
     * \brief update the curvature term of the unilateral constraints enforced
     * by elimination
     * \param[in] lambda: Lagrange multipliers, see `getLagrangeMultipliers`
     * \param[in] u: solution of the last internal solve
     * \note the rows eliminated during an internal solve are frozen: they are
     * linearized at the solution `u_k` of the previous one. The forces
     * `H (u - u_k)`, where `H = sum_i lambda_i grad^2 c_i`, are added to the
     * residual, so that the active-set iteration is a Newton iteration on the
     * position of the nodes along the curved surface. They vanish at the
     * solution, as `u = u_k`
     */
    void updateEliminationCurvature(const mfem::Vector& lambda,
                                    const mfem::Vector& u) const;
    /*!
     * \brief add the forces `H (u - u_k)` to a residual
     * \param[in, out] r: residual
     * \param[in] u: current estimate of the unknowns
     * \see updateEliminationCurvature
     */
    void addEliminationCurvatureForces(mfem::Vector& r,
                                       const mfem::Vector& u) const;
    //! \brief boolean stating if the constraint data has been built
    mutable bool constraint_data_is_built = false;
    //! \brief record of a constraint, in constraint order
    struct ConstraintRecord {
      //! \brief the constraint
      const AbstractConstraint* constraint_ptr;
      //! \brief strategy used to enforce the constraint
      Strategy strategy;
      //! \brief number of exposed rows, used to detect that the active set of
      //! a unilateral constraint has changed
      int number_of_rows;
      //! \brief copy of the exposed rows, used to detect that their entries
      //! have changed, e.g. with the time
      mfem::SparseMatrix rows;
      //! \brief copy of the global rows, empty if there are none
      mfem::SparseMatrix global_rows;
    };  // end of struct ConstraintRecord
    //! \brief records of the constraints, in constraint order, used to detect
    //! that a constraint has been added, its strategy or its number of rows
    //! has been changed
    mutable std::vector<ConstraintRecord> constraint_records;
    //! \brief maximum number of active-set iterations performed for
    //! unilateral constraints, set with the `MaximumActiveSetIterations`
    //! parameter of `setSolverParameters` and overridden by the
    //! `MaximumActiveSetIterations` method parameter of the first constraint
    //! when present
    int max_active_set_iterations = 100;
    //! \brief diagonal of the jacobian of the problem, computed at the first
    //! call to `computeJacobianDiagonal` and cleared at the beginning of each
    //! call to `Mult`
    mutable mfem::Vector jacobian_diagonal;
    //! \brief the multi-point constraint enforcement mechanism, shared with
    //! the prediction and the future solvers which do not require the
    //! jacobian of the problem; it is owned by the problem
    ConstraintEnforcement& enforcement;
    //! \brief solution provided by the last call to `Mult`
    mutable mfem::Vector last_solution;
    //! \brief number of active-set iterations carried out during the last
    //! resolution
    mutable size_type active_set_iterations = 0;
    //! \brief true if the force-as-load splitting iteration stalled during
    //! the last call to `solveConstrainedProblem`: `Mult` then disables the
    //! splitting route on the contact constraints and runs the resolution
    //! again with the exact route, the true tangent and the active-set loop,
    //! see issue #594. It is reset at the beginning of each call to `Mult`
    mutable bool splitting_fallback_requested = false;
    //! \brief work vector, sized as the number of primary degrees of freedom
    //! in sequential computations and as the local vector size in parallel
    //! computations
    mutable mfem::Vector work_primary;
    //! \brief work vector, sized as the number of primary degrees of freedom
    //! in sequential computations and as the local vector size in parallel
    //! computations
    mutable mfem::Vector work_correction;
    //! \brief coupled KKT operator
    //! `[[T^T J T + B^T W B, B^T], [B, 0]]`, the multiplier rows being scaled
    mutable std::unique_ptr<mfem::SparseMatrix> coupled_operator;
    //! \brief right-hand side of the coupled system
    mutable mfem::Vector coupled_rhs;
    //! \brief solution of the coupled system
    mutable mfem::Vector coupled_solution;
    //! \brief work vector, sized as the number of multiplier constraint rows
    mutable mfem::Vector work_multiplier_rows;
    //! \brief work vector, sized as the number of true degrees of freedom,
    //! used to collect the friction forces, which are discarded where only
    //! the friction tangent matters
    mutable mfem::Vector work_friction_residual;
    //! \brief estimate of the normal contact multipliers of the constraints
    //! enforced by elimination, ordered as in `getLagrangeMultipliers`,
    //! refreshed at each Newton step from the residual of the current
    //! iterate. It feeds the friction bound of the contact constraints
    //! enforced by elimination. It is kept across the rebuilds of the
    //! constraint data
    mutable mfem::Vector multiplier_estimate;
    //! \brief norm of the internal forces at the last evaluation of the
    //! residual: at the solution, it is the norm of the forces of the
    //! constraints
    mutable real internal_forces_norm = real{};
    //! \brief tolerance on the residual during the last call to
    //! `updateFrictionStates`
    mutable real last_residual_tolerance = real{};
    //! \brief tolerance on the residual of the previous resolution, i.e. the
    //! error on the equilibrium at the beginning of the current one, see
    //! `updateFrictionStates`
    mutable real equilibrium_tolerance = real{};
    //! \brief curvature term of the constraints enforced by elimination, null
    //! if there is none, see `updateEliminationCurvature`
    mutable std::unique_ptr<mfem::SparseMatrix> elimination_curvature;
    //! \brief unknowns at which the curvature term has been evaluated
    mutable mfem::Vector elimination_curvature_origin;
    //! \brief true if the tangent is frozen during the internal Newton
    //! iterations, i.e. if the constant-operator solve mode of issue #594 is
    //! active, see the `FrozenTangent` parameter of `setSolverParameters`
    bool frozen_tangent = false;
    //! \brief reduced jacobian frozen by the constant-operator solve mode,
    //! assembled at the first Newton iteration of the current internal solve
    //! and reused by the remaining ones, only the right-hand side being
    //! updated: the active-set loop is left untouched and the fixed point of
    //! the resolution is the one of the exact tangent, the rate is not. It is
    //! valid only if `frozen_tangent` is true and the operator has been
    //! assembled, see `resetFrozenTangentState`
    mutable std::unique_ptr<mfem::SparseMatrix> frozen_jacobian;
#ifdef MFEM_USE_MPI
    //! \brief reduced jacobian frozen by the constant-operator solve mode in
    //! parallel computations: a deep copy of the reduced jacobian owned by
    //! the enforcement, which recomputes it at each call, so the copy keeps
    //! it alive during the internal solve, only the right-hand side being
    //! updated. It is valid only if `frozen_tangent` is true and the operator
    //! has been assembled, see `resetFrozenTangentState`
    mutable std::unique_ptr<mfem::HypreParMatrix> frozen_jacobian_parallel;
#endif /* MFEM_USE_MPI */
    //! \brief true if the linear solver used for the corrections carries the
    //! frozen jacobian as its operator: `SetOperator` is then skipped by the
    //! next Newton iterations, so that the factorization of the direct solvers
    //! and the setup of the preconditioners of the iterative solvers are
    //! reused. It is cleared by `resetFrozenTangentState` and by the assembly
    //! of the coupled KKT system, whose operator is rebuilt at each Newton
    //! iteration
    mutable bool frozen_jacobian_is_set = false;
    //! \brief fixed-point acceleration of the chord iteration created by the
    //! frozen tangent, null when no acceleration is selected, see the
    //! `Acceleration` parameter of `setSolverParameters`
    mutable std::unique_ptr<AccelerationAlgorithm> acceleration;
    //! \brief work vector, sized as the number of degrees of freedom, holding
    //! the previous estimate recovered from the updated estimate and the
    //! correction: it is the current iterate fed to the acceleration algorithm
    mutable mfem::Vector acceleration_previous_estimate;
    //! \brief work vector, sized as the number of degrees of freedom, holding
    //! the accelerated estimate provided by the acceleration algorithm
    mutable mfem::Vector acceleration_estimate;
  };  // end of struct ConstrainedNewtonSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX */
