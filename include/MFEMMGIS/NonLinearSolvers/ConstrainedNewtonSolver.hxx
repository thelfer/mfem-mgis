/*!
 * \file   MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx
 * \brief  This file declares the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#ifndef LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX
#define LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/general/array.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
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
   * equilibrium equations and the multiplier constraints. `W` is a diagonal
   * matrix built from the diagonal terms of `J` associated with each row of `M`
   * and from the norms of these rows: the residual of the constraints is then a
   * force, which can be compared to `R(u)` whatever the units. The rows `B` of
   * the coupled system are scaled likewise, for the iterative linear solvers.
   * When no
   * multiplier constraint is present, the system reduces to the reduced
   * system `T^T J T` and the residual to `T^T R(u)`. The unilateral
   * constraints are handled by the same active-set method for both
   * strategies, the exposed rows being eliminated or multiplied according
   * to the strategy of the constraint.
   *
   * In parallel computations, only the elimination strategy is supported:
   * the same strategy as above is applied using the projection operator `P`
   * associated with the elimination: the residual is projected onto the null
   * space of the constraints,
   * `r_c = P^T r`, and the jacobian is reduced, `J_c = P^T J P`, the zero
   * rows introduced by the slaved degrees of freedom being replaced by
   * identity rows. The correction is finally lifted back to the full space,
   * `c = P c_c`. Each block of constraints must be processor-local, i.e. the
   * degrees of freedom involved in a block must be owned by the same process,
   * and a slaved degree of freedom must not be involved in another block. This
   * is ensured by `ImposedNormalDisplacementConstraint`, where blocks are
   * grouped per boundary node. The constraints which tie degrees of freedom of several
   * processes provide a row defining a quantity which must be the same on all
   * the processes, see `AbstractConstraint::getCoarseRow`: a degree of freedom
   * is also slaved on each of these processes, except one. An error is registered when a constraint enforced by
   * Lagrange multipliers is present in a parallel computation, the rows of
   * the coupled system mixing the degrees of freedom of the finite element
   * space with the constraint rows not fitting into the row and column
   * structure of `mfem::HypreParMatrix`.
   *
   * \warning the right-hand side `d` of the constraints may depend on the
   * time at the end of the time step, through the `updateConstraintValue`
   * method, but must not depend on the solution; the exception is made for
   * unilateral constraints, whose active-set rows are refreshed by
   * `updateActiveSet` between the active-set iterations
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
     * `NonLinearSolverBase::setSolverParameters`, the following parameter is
     * supported:
     * - `MaximumActiveSetIterations`: the maximum number of active-set
     *   iterations performed for unilateral constraints. This parameter is
     *   optional, defaults to 100 and must be a strictly positive integer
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

   private:
    //! \brief a block of constraints that can be eliminated independently
    struct ConstraintBlock {
      //! \brief the constraint owning the block
      const AbstractConstraint* constraint_ptr;
      //! \brief offset of the constraint rows in the global row numbering
      int row_offset;
      //! \brief index of the first row of the block in the constraint matrix
      int first_row;
      //! \brief index of the last row of the block, excluded
      int last_row;
      //! \brief slaved (secondary) degrees of freedom, one per constraint row
      mfem::Array<int> secondary_dofs;
      //! \brief primary degrees of freedom involved in the block
      mfem::Array<int> primary_dofs;
      //! \brief elimination map `-B_s^{-1} B_p`
      mfem::DenseMatrix elimination_map;
    };  // end of struct ConstraintBlock
    /*!
     * \brief build the data required to enforce the constraints
     * \return true on success
     * \note this method is called by `Mult` when the data has not been built
     * yet or is not up to date, see `isConstraintDataUpToDate`
     */
    [[nodiscard]] bool buildConstraintData() const noexcept;
    /*!
     * \brief build the data required to enforce the constraints
     * \return true if the data has been built on all the processes
     */
    [[nodiscard]] bool updateConstraintData() const noexcept;
    /*!
     * \brief Lagrange multipliers sorted by constraint and by degrees of
     * freedom on which their rows act. This description remains valid when the
     * active sets change
     */
    using MultiplierMap =
        std::multimap<std::pair<const AbstractConstraint*, std::vector<int>>,
                      real>;
    //! \return the current values of the Lagrange multipliers
    [[nodiscard]] MultiplierMap getMultipliersOfRows() const;
    /*!
     * \brief set the Lagrange multipliers. The multipliers of the rows which
     * are not described by the given values are null
     * \param[in] values: values of the multipliers
     */
    void setMultipliersOfRows(MultiplierMap values) const;
    /*!
     * \return true if the constraint data has been built and if no constraint
     * has been added, no strategy has been changed and no number of rows has
     * been changed since, e.g. because the rigid body of a contact has been
     * changed. The result is the same on all the processes
     */
    [[nodiscard]] bool isConstraintDataUpToDate() const noexcept;
    /*!
     * \brief compute the characteristic stiffness of each row of
     * `multiplier_constraint_matrix`, if not already done, i.e. the largest
     * diagonal term of the jacobian among the degrees of freedom of the row.
     * The stiffness of the rest of the problem must not be used: it would
     * spoil the reference norm of the residual, hence the tolerances.
     * The stiffnesses are constant during a resolution
     * \param[in] u: current estimate of the unknowns
     */
    void computeMultiplierRowStiffnesses(const mfem::Vector& u) const;
    /*!
     * \return the weight of a row in the augmented residual, which converts
     * the residual of this row to a force
     * \param[in] row: row of `multiplier_constraint_matrix`
     */
    [[nodiscard]] real getMultiplierRowWeight(const int row) const noexcept;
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
    //! \brief maximum number of active-set iterations performed for
    //! unilateral constraints, set with the `MaximumActiveSetIterations`
    //! parameter of `setSolverParameters`
    int max_active_set_iterations = 100;
#ifdef MFEM_USE_MPI
    /*!
     * \brief a constraint which ties degrees of freedom of several processes
     *
     * The quantity `b u`, where `b` is the local row returned by
     * `AbstractConstraint::getCoarseRow`, must take the same value on all the
     * processes which have constrained degrees of freedom. On each of these
     * processes, except the reference one, a degree of freedom is slaved.
     */
    struct CoarseCoupling {
      //! \brief local row defining the quantity `b u`
      const mfem::SparseMatrix* row;
      //! \brief reference process
      int root;
      //! \brief slaved degree of freedom, -1 if there is none on this process
      int slaved_dof = -1;
      //! \brief entry of the slaved degree of freedom
      real slaved_entry = 0;
    };  // end of struct CoarseCoupling
    /*!
     * \brief build the matrix `P` used in parallel computations, such that
     * `u = g + P u_p` satisfies the constraints, including the coarse couplings
     * \return true on success, false otherwise
     * \note this method must be called by all the processes
     */
    [[nodiscard]] bool buildProlongation() const noexcept;
#endif /* MFEM_USE_MPI */
    //! \brief boolean stating if the constraint data has been built
    mutable bool constraint_data_is_built = false;
    //! \brief eliminators associated with the blocks of constraints
    mutable std::vector<std::unique_ptr<mfem::Eliminator>> eliminators;
    //! \brief blocks of constraints
    mutable std::vector<ConstraintBlock> blocks;
#ifdef MFEM_USE_MPI
    //! \brief constraints which tie degrees of freedom of several processes
    mutable std::vector<CoarseCoupling> coarse_couplings;
    //! \brief elimination of all the constraints, parallel computations
    mutable std::unique_ptr<mfem::HypreParMatrix> prolongation;
#endif /* MFEM_USE_MPI */
    //! \brief projection operator associated with the elimination of the
    //! constraints of the current process
    mutable std::unique_ptr<mfem::EliminationProjection> projector;
    //! \brief particular solution of `C g = d`
    mutable mfem::Vector particular_solution;
    //! \brief solution provided by the last call to `Mult`
    mutable mfem::Vector last_solution;
    //! \brief primary (free) degrees of freedom, i.e. true degrees of
    //! freedom that are not slaved by the constraints
    mutable mfem::Array<int> primary_dofs;
    //! \brief lifting map such that `u = g + T u_p` implies `C u = d`
    mutable std::unique_ptr<mfem::SparseMatrix> lifting_map;
    //! \brief transpose of the lifting map
    mutable std::unique_ptr<mfem::SparseMatrix> lifting_map_transpose;
    //! \brief reduced jacobian, `T^T J T`, sequential computations
    mutable std::unique_ptr<mfem::SparseMatrix> reduced_jacobian;
#ifdef MFEM_USE_MPI
    //! \brief reduced jacobian, `P^T J P`, parallel computations
    mutable std::unique_ptr<mfem::HypreParMatrix> reduced_jacobian_parallel;
#endif /* MFEM_USE_MPI */
    //! \brief work vector, sized as the number of primary degrees of freedom
    //! in sequential computations and as the local vector size in parallel
    //! computations
    mutable mfem::Vector work_primary;
    //! \brief work vector, sized as the number of primary degrees of freedom
    //! in sequential computations and as the local vector size in parallel
    //! computations
    mutable mfem::Vector work_correction;
    //! \brief record of a constraint, in constraint order
    struct ConstraintRecord {
      //! \brief the constraint
      const AbstractConstraint* constraint_ptr;
      //! \brief strategy used to enforce the constraint
      Strategy strategy;
      //! \brief offset of the constraint rows in the global row numbering
      int row_offset;
      //! \brief offset of the rows in `multiplier_constraint_matrix`, -1 for
      //! the constraints enforced by elimination
      int multiplier_offset;
      //! \brief number of rows of the constraint
      int number_of_rows;
    };  // end of struct ConstraintRecord
    //! \brief records of the constraints, in constraint order
    mutable std::vector<ConstraintRecord> constraint_records;
    //! \brief constraint matrix `M` formed with the rows exposed by the
    //! constraints enforced by Lagrange multipliers, ordered as the
    //! constraints
    mutable mfem::SparseMatrix multiplier_constraint_matrix{0, 0};
    //! \brief right-hand side `d_M` of the multiplier constraints, ordered as
    //! `multiplier_constraint_matrix`
    mutable mfem::Vector multiplier_rhs;
    //! \brief Lagrange multipliers associated with the rows of
    //! `multiplier_constraint_matrix`
    mutable mfem::Vector multipliers;
    //! \brief Lagrange multipliers of the last converged resolution
    mutable MultiplierMap last_multipliers;
    //! \brief norms of the rows of `multiplier_constraint_matrix`
    mutable mfem::Vector multiplier_row_norms;
    //! \brief diagonal of the first jacobian of the resolution, empty if not
    //! computed
    mutable mfem::Vector jacobian_diagonal;
    //! \brief characteristic stiffnesses of the rows of
    //! `multiplier_constraint_matrix`, empty if not computed
    mutable mfem::Vector multiplier_row_stiffnesses;
    //! \brief lifted multiplier constraint matrix `B = M T`, acting on the
    //! primary unknowns
    mutable std::unique_ptr<mfem::SparseMatrix> lifted_multiplier_matrix;
    //! \brief lifted right-hand side `d = d_M − M g` of the multiplier
    //! constraints
    mutable mfem::Vector lifted_multiplier_rhs;
    //! \brief coupled KKT operator `[[T^T J T + B^T W B, B^T], [B, 0]]`
    mutable std::unique_ptr<mfem::SparseMatrix> coupled_operator;
    //! \brief right-hand side of the coupled system
    mutable mfem::Vector coupled_rhs;
    //! \brief solution of the coupled system
    mutable mfem::Vector coupled_solution;
    //! \brief work vector, sized as the number of multiplier constraint rows
    mutable mfem::Vector work_multiplier_rows;
  };  // end of struct ConstrainedNewtonSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX */
