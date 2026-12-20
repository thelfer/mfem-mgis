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
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/NonLinearSolvers/NewtonSolver.hxx"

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
   * The multi-point constraints registered in the problem, i.e. constraints
   * reading `C u = d`, where `C` is a sparse matrix whose columns are
   * numbered in the true degrees of freedom of the finite element space, are
   * enforced by elimination. The degrees of freedom are split into primary
   * (free) degrees of freedom and secondary (slaved) degrees of freedom, one
   * per constraint row, such that each block of constraints defined by the
   * row starts of the constraint matrix can be solved independently:
   * `u_s = B_s^{-1} (d - B_p u_p)`.
   *
   * In sequential computations, the solution is parameterized as
   * `u = g + T u_p`, where `g` is a particular solution of `C g = d` and `T`
   * is a lifting map such that `C T = 0`. At each Newton iteration, the
   * residual is projected onto the null space of the constraints,
   * `r_c = T^T r`, and the jacobian is reduced, `J_c = T^T J T`. The linear
   * system `J_c c_p = r_c` is solved with the linear solver set in the
   * problem and the correction is lifted back to the full space,
   * `c = T c_p`, so that the constraints are satisfied exactly at each
   * iteration.
   *
   * In parallel computations, the same strategy is applied using the
   * projection operator `P` associated with the elimination: the residual is projected onto the null space of the constraints,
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
   * is also slaved on each of these processes, except one.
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
  struct MFEM_MGIS_EXPORT ConstrainedNewtonSolver : public NewtonSolver {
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
     * \note the multipliers are recovered from the solution provided by the
     * last call to `Mult`. In parallel computations, the multipliers are
     * stored on the processes owning the associated constraint rows.
     */
    [[nodiscard]] bool getLagrangeMultipliers(
        Context& ctx, mfem::Vector& lambda) const noexcept;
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
     * \note this method is called by `Mult` at the first call, and then if a
     * constraint has been added since the last call
     */
    [[nodiscard]] bool buildConstraintData() const noexcept;
    /*!
     * \brief build the data required to enforce the constraints
     * \return true if the data has been built on all the processes
     */
    [[nodiscard]] bool updateConstraintData() const noexcept;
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
    //! \brief number of constraints when the constraint data has been built
    mutable std::size_t number_of_constraints = 0;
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
  };  // end of struct ConstrainedNewtonSolver

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_NONLINEARSOLVERS_CONSTRAINEDNEWTONSOLVER_HXX */
