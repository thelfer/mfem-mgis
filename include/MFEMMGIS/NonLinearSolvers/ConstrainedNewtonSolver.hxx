/*!
 * \file   MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx
 * \brief  This file declares the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include <optional>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/AbstractConstraint.hxx"
#include "MFEMMGIS/ConstraintEnforcement.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"
#include "MFEMMGIS/NonLinearSolvers/UnconstrainedNewtonSolver.hxx"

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
  struct NonLinearEvolutionProblemImplementationBase;
  struct AbstractConstraint;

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
   * [ T^T J T + B^T B    B^T ] [ du_p ]   [ -T^T ( R(u) + M^T lambda
   * [ B                  0   ] [ dlambda ]   + M^T (M u - d_M) ) ]
   *                                   = [ d - B u_p              ]
   * ```
   *
   * is solved, where `J` is the jacobian of the problem, `R(u)` its
   * residual and `lambda` the Lagrange multipliers, which are updated at
   * each iteration. The residual monitored by the Newton iterations is
   * the projected augmented residual `T^T ( R(u) + M^T lambda + M^T (M u -
   * d_M) )`, which vanishes only at a solution satisfying both the
   * equilibrium equations and the multiplier constraints. When no
   * multiplier constraint is present, the system reduces to the reduced
   * system `T^T J T` and the residual to `T^T R(u)`. The unilateral
   * constraints are handled by the same active-set method for both
   * strategies, the exposed rows being eliminated or multiplied according
   * to the strategy of the constraint.
   *
   * In parallel computations, only the elimination strategy is supported:
   * the same strategy as above is applied using the processor-local
   * projection operator `P` associated with the elimination: the residual
   * is projected onto the null space of the constraints,
   * `r_c = P^T r`, and the jacobian is reduced, `J_c = P^T J P`, the zero
   * rows introduced by the slaved degrees of freedom being replaced by
   * identity rows. The correction is finally lifted back to the full space,
   * `c = P c_c`. Each block of constraints must be processor-local, i.e. the
   * degrees of freedom involved in a block must be owned by the same process,
   * and blocks must not share degrees of freedom. This is ensured by
   * `ImposedNormalDisplacementConstraint`, where blocks are grouped per
   * boundary node. An error is registered when a constraint enforced by
   * Lagrange multipliers is present in a parallel computation, the rows of
   * the coupled system mixing the degrees of freedom of the finite element
   * space with the constraint rows not fitting into the row and column
   * structure of `mfem::HypreParMatrix`.
   *
   * \warning the right-hand side `d` of the constraints may depend on the
   * time at the end of the time step, through the `updateConstraintValue`
   * method, but must not depend on the solution
   * \warning the constrained degrees of freedom must not be handled by
   * Dirichlet boundary conditions
   * \see AbstractConstraint
   */
  struct MFEM_MGIS_EXPORT ConstrainedNewtonSolver
      : public UnconstrainedNewtonSolver {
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
        Context& ctx, mfem::Vector& lambda) const noexcept;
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

   private:
    /*!
     * \brief add the friction contributions of the contact constraints
     * involving friction to the residual and to the jacobian
     * \param[in] u: current estimate of the unknowns
     * \param[out] residual: residual, to which the friction force is added
     * \param[out] jacobian: jacobian, to which the consistent friction
     * tangent is added
     * \return true on success
     * \note the normal contact multipliers, which set the friction bound, are
     * the normal forces supported by the contacted nodes. For the contact
     * constraints enforced by Lagrange multipliers, they are the multipliers
     * of the coupled system, stored in `ConstraintEnforcement::multipliers`.
     * For the contact constraints enforced by elimination, they are read from
     * the estimate of the multipliers maintained by `updateMultiplierEstimate`
     * and refreshed by `computeResidual` or lagged across the internal solves,
     * see `MultiplierEstimate`. A contact constraint enforced by elimination
     * for which no estimate is available yet sees a zero friction bound.
     * \note the friction law is added by the constraint itself, see
     * `ContactConstraintBase::addFrictionContribution`. A failure is registered
     * in the execution context and propagated by the non linear solver
     * convergence failure.
     */
    [[nodiscard]] bool addFrictionContributions(
        const mfem::Vector& u,
        mfem::Vector& residual,
        mfem::SparseMatrix& jacobian) const noexcept;
    /*!
     * \brief return true if at least one contact constraint involves
     * friction
     * \note this cheap scan allows the solver to skip the friction machinery
     * entirely when no contact involves friction
     */
    [[nodiscard]] bool hasFrictionContacts() const noexcept;
    /*!
     * \brief update the friction state of the contact constraints involving
     * friction with the FrictionForce resolution method
     * \param[in] u: solution provided by the last internal solve
     * \param[out] changed: set to true if the exposed constraint data of at
     * least one constraint must be rebuilt
     * \param[out] moved: set to true if the friction contributions moved, so
     * that the active-set loop must iterate again
     * \return true on success
     */
    [[nodiscard]] bool updateFrictionStates(const mfem::Vector& u_ref,
                                            const mfem::Vector& u,
                                            bool& changed,
                                            bool& moved) const noexcept;
    /*!
     * \brief resolve the re-stick of the slipping nodes by an elastic
     * predictor trial
     * \param[in] ctx: execution context
     * \param[in] b: right-hand side of the increment, solved by the trial
     * \param[in] x: current estimate of the unknowns, warm start of the trial
     * \param[in] tie_state: state at which the probed nodes are tied, the
     * trial carrying the tie reaction required to hold each probed node at
     * that state
     * \param[out] changed: set to true if at least one probed node sticks
     * again, i.e. if the friction state changed
     * \return true on success
     * \note the at-rest slipping nodes are tied at the tie state, the
     * increment is solved once with the trial row structure, and a tied node
     * whose tie reaction falls within the friction bound sticks again: the
     * stick to slip bound test and the re-stick decision never see the same
     * solve, which prevents the period-2 oscillation of the re-stick rules
     * evaluating both decisions on the same state. The trial is run before
     * the active-set loop for the per-step trial methods, and within the
     * active-set loop for the refinement phase of the PrimalDualActiveSet
     * method, where the tie state is the current state of the iteration
     */
    [[nodiscard]] bool runElasticPredictorTrial(Context& ctx,
                                                const mfem::Vector& b,
                                                const mfem::Vector& x,
                                                const mfem::Vector& tie_state,
                                                bool& changed) const noexcept;
    /*!
     * \brief check the residual of the constraints enforced by Lagrange
     * multipliers at the given estimate of the unknowns
     * \param[in] ctx: execution context
     * \param[in] u: estimate of the unknowns
     * \return true if the residual is within the multiplier residual
     * tolerance
     * \note this guards against a premature convergence: the residual of the
     * constraints enforced by Lagrange multipliers must be small enough; the
     * rows whose multiplier is prescribed are excluded from the check
     */
    [[nodiscard]] bool checkMultiplierResidual(
        Context& ctx, const mfem::Vector& u) const noexcept;
    /*!
     * \brief fill the multipliers conjugate to the exposed rows of a contact
     * constraint involving friction
     * \param[in] c: constraint
     * \param[in] row_offset: row offset of the constraint in the layout of
     * the multiplier estimate
     * \param[in] multiplier_row_offset: row offset of the constraint in the
     * multiplier matrix of the constraints enforced by Lagrange multipliers
     * \param[out] multipliers: multipliers conjugate to the exposed rows of
     * the constraint, one component per exposed row
     */
    void fillConstraintFrictionMultipliers(
        const AbstractConstraint& c,
        int row_offset,
        int multiplier_row_offset,
        mfem::Vector& multipliers) const noexcept;
    //! \brief rows of the multiplier matrix whose multiplier is prescribed
    //! by the FixedMultiplier friction resolution method, and their
    //! prescribed values
    mutable mfem::Array<int> prescribed_multiplier_rows;
    mutable mfem::Vector prescribed_multiplier_targets;
    //! \brief one boolean per row of the multiplier matrix: 1 if the
    //! multiplier of the row is prescribed
    mutable std::vector<char> prescribed_multiplier_mask;
    /*!
     * \brief recover the Lagrange multipliers associated with the rows of all
     * the constraints from a residual
     * \param[in] residual: residual of the problem at the current estimate of
     * the unknowns
     * \param[out] lambda: the multipliers, ordered as the rows of the
     * constraints, i.e. as in `getLagrangeMultipliers`
     * \note the multipliers of the constraints enforced by elimination are
     * recovered from the components of the residual associated with the
     * slaved degrees of freedom of each block, `lambda_k = -B_s^{-T} r_s`.
     * This recovery is exact at the solution of the constrained problem,
     * where the residual belongs to the range of `C^T`, and is an estimate
     * of the multipliers at any other estimate of the solution. The
     * multipliers of the constraints enforced by Lagrange multipliers are
     * the multipliers stored in the enforcement, divided by the row norms.
     */
    void backComputeMultipliers(const mfem::Vector& residual,
                                mfem::Vector& lambda) const noexcept;
    /*!
     * \brief update the estimate of the Lagrange multipliers from the
     * solution provided by the last internal solve
     * \return true if the estimate moved, i.e. if its size changed or if the
     * maximum absolute variation is greater than the moved tolerance times
     * the maximum of one and of the maximum absolute value of the new
     * estimate
     * \note this method is called after each internal solve of the active-set
     * loop when the friction bound of the contact constraints enforced by
     * elimination is estimated by lagging the multipliers, see
     * `multiplier_estimate`. The estimate is invalidated when the constraint
     * data is rebuilt, since the layout of the rows may have changed.
     */
    [[nodiscard]] bool updateMultiplierEstimate() const noexcept;
    /*!
     * \brief return true if at least one contact constraint involving
     * friction and enforced by elimination selects the given estimate of
     * the normal contact multipliers
     * \param[in] estimate: name of the estimate, i.e. the value of the
     * MultiplierEstimate method parameter of the elimination strategy
     * \note the estimate is a method parameter read from each constraint;
     * the shared estimate maintained by this solver is refreshed according
     * to the selection of the contact constraints enforced by elimination
     */
    [[nodiscard]] bool usesMultiplierEstimate(
        const std::string& estimate) const noexcept;
    /*!
     * \brief build the data required to enforce the constraints
     * \return true on success
     * \note this method is called at the first call to `Mult` if it has not
     * been called yet, and each time the active set of a unilateral
     * constraint changed
     */
    [[nodiscard]] bool buildConstraintData() const noexcept;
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
    //! \brief pointer to the non linear evolution problem
    NonLinearEvolutionProblemImplementationBase* const problem_ptr;
    //! \brief boolean stating if the computations are parallel
    const bool is_parallel_computation;
#ifdef MFEM_USE_MPI
    /*!
     * \brief enforce the coarse couplings of the constraints
     * \param[in, out] z_f: on input the solution `J_c^{-1} r` of the reduced
     * system issued from the local elimination only; on output the corrected
     * reduced solution `dy_c`
     * \param[in] u: current estimate of the unknowns
     * \param[out] c: the Newton correction lifted back to the full space
     * \note some constraints tie degrees of freedom that span several MPI
     * processes, so that their block structure is not processor-local. The
     * local elimination leaves the values taken by these constraints on the
     * different processes free. This method ties them together by solving a
     * bordered system with a star-topology Schur complement, where the
     * reference process is rank 0 and the inner solves are performed with the
     * linear solver set in the problem. See `AbstractConstraint::getCoarseRow`.
     */
    void applyCoarseCorrection(mfem::Vector& z_f,
                               const mfem::Vector& u,
                               mfem::Vector& c) const noexcept;
#endif /* MFEM_USE_MPI */
    //! \brief boolean stating if the constraint data has been built
    mutable bool constraint_data_is_built = false;
    //! \brief the multi-point constraint enforcement mechanism, shared with
    //! the prediction and the future solvers which do not require the
    //! jacobian of the problem; it is owned by the problem
    ConstraintEnforcement& enforcement;
    //! \brief solution provided by the last call to `Mult`
    mutable mfem::Vector last_solution;
    //! \brief work vector, sized as the number of primary degrees of freedom
    //! in sequential computations and as the local vector size in parallel
    //! computations
    mutable mfem::Vector work_primary;
    //! \brief work vector, sized as the number of primary degrees of freedom
    //! in sequential computations and as the local vector size in parallel
    //! computations
    mutable mfem::Vector work_correction;
    //! \brief coupled KKT operator `[[T^T J T + B^T B, B^T], [B, 0]]`
    mutable std::unique_ptr<mfem::SparseMatrix> coupled_operator;
    //! \brief right-hand side of the coupled system
    mutable mfem::Vector coupled_rhs;
    //! \brief solution of the coupled system
    mutable mfem::Vector coupled_solution;
    //! \brief work vector, sized as the number of multiplier constraint rows
    mutable mfem::Vector work_multiplier_rows;
    //! \brief work jacobian, sized as the true vsize, collecting the consistent
    //! tangents of the friction laws in `computeResidual`, where only the
    //! friction force is needed
    mutable std::unique_ptr<mfem::SparseMatrix> work_friction_jacobian;
    //! \brief work residual, sized as the true vsize, discarded in
    //! `getJacobian`, where only the friction tangent is needed
    mutable mfem::Vector work_friction_residual;
    //! \brief estimate of the Lagrange multipliers associated with the rows
    //! of all the constraints, ordered as in `getLagrangeMultipliers`. It
    //! feeds the friction bound of the contact constraints enforced by
    //! elimination and is refreshed at each Newton step when the
    //! `NewtonStep` estimate is selected, or lagged across the internal
    //! solves when the `Lagged` estimate is selected. It is invalidated
    //! when the constraint data is rebuilt.
    mutable mfem::Vector multiplier_estimate;
    //! \brief predictor state at the beginning of the time step, the reference
    //! state of the slip increments: it is stored at the beginning of `Mult`
    //! and passed to the friction contributions of the internal solves, which
    //! the base class signatures of `computeResidual` and `getJacobian` do not
    //! carry; only the contact constraints whose friction resolution method
    //! evaluates a slip-dependent law during the internal solves use it, see
    //! `ContactConstraintBase::addFrictionContribution`
    mutable mfem::Vector friction_reference;
    /*!
     * \brief linear solver selected by the LinearSolver method parameter of
     * the constraints, overriding the linear solver of the problem for the
     * constrained resolution
     */
    mutable std::optional<LinearSolverHandler> method_linear_solver;
  };  // end of struct ConstrainedNewtonSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX */
