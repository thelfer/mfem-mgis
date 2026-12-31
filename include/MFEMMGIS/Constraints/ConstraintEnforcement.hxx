/*!
 * \file   include/MFEMMGIS/Constraints/ConstraintEnforcement.hxx
 * \brief  This file declares the `ConstraintEnforcement` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTENFORCEMENT_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTENFORCEMENT_HXX

#include <algorithm>
#include <map>
#include <memory>
#include <optional>
#include <utility>
#include <vector>
#include <mfem/general/array.hpp>
#include <mfem/linalg/constraints.hpp>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/LinearSolverHandler.hxx"

#ifdef MFEM_USE_MPI
#include <mfem/linalg/hypre.hpp>
#endif /* MFEM_USE_MPI */

namespace mfem_mgis {

  // forward declarations
  struct AbstractConstraint;
  struct FiniteElementDiscretization;

  /*!
   * \brief enforcement mechanism of the multi-point constraints
   *
   * This class encapsulates the machinery used to enforce the multi-point
   * constraints registered in a nonlinear evolution problem, so that it can
   * be shared by the nonlinear solvers, by the prediction and, in the
   * future, by the solvers which do not require the jacobian of the problem,
   * like the Broyden-type ones. The constraints are split by strategy:
   *
   * - the constraints whose strategy is `Strategy::Elimination` are
   *   eliminated: the degrees of freedom are split into primary (free)
   *   degrees of freedom and secondary (slaved) degrees of freedom, one per
   *   constraint row, block per block, with `mfem::Eliminator`; in sequential
   *   computations the elimination is parameterized by the lifting map `T`
   *   such that `u = g + T u_p` implies `C u = d`, and in parallel
   *   computations by the elimination operator `P` such that
   *   `u = g + P u_p` implies `C u = d`, including the coarse couplings which
   *   tie degrees of freedom of several processes, see `buildProlongation`;
   * - the constraints whose strategy is `Strategy::LagrangeMultipliers` are
   *   enforced by Lagrange multipliers: their rows form the constraint matrix
   *   `M` of the coupled KKT system. The multipliers are first-class
   *   unknowns, which can be warm started. In parallel computations, the
   *   multiplier rows are processor-local: the rows of the constraint
   *   matrices are distributed over the processes, each process owning the
   *   rows associated with the degrees of freedom it owns, and the columns
   *   of a row are numbered in the true degrees of freedom of the process
   *   owning the row. The exceptions are the extra rows, the tie rows and
   *   the global rows supplied by `AbstractConstraint::getGlobalRows`, whose
   *   columns span several processes: their local part is appended to the
   *   multiplier matrix and their remote part is carried by the parallel
   *   multiplier matrix, see `ExtraRow`. The coupled system is assembled in
   *   an interleaved ordering, where the degrees of freedom of a process and
   *   its multiplier rows form a contiguous global range owned by the
   *   process, see `assembleCoupledSystemParallel`.
   *
   * The class provides the particular solution of the constraints, the
   * projection of the unknowns onto the feasible set and of the residual onto
   * its null space, the lifting of a correction, the reduced jacobian and the
   * assembly of the coupled KKT system
   *
   * ```
   * [ T^T ( J + H ) T + B^T W B   B^T S ] [ du_p         ]   [ -r_p ] [ S B 0
   * ] [ S^-1 dlambda ] = [ S ( d~ - B u_p ) ]
   * ```
   *
   * where `B = M T`, `r_p = T^T ( r + M^T ( lambda + W ( M u - d_M ) ) )`, `r`
   * is the residual of the problem, `d~` the lifted right-hand side of the
   * multiplier constraints, `W` the weights of the rows, see
   * `getMultiplierRowWeight`, and `S` their scale factors, see
   * `getMultiplierRowScale`. `H` is the curvature term of the consistent
   * linearization of the constraints enforced by Lagrange multipliers,
   * `H = sum_i lambda_i grad^2 c_i`, see `assembleCurvatureHessian`: it makes
   * the Newton iteration on the coupled system consistent with the
   * dependence of the constraint rows on the unknowns. It is optional: the
   * constraints which do not provide the curvature of their rows contribute
   * nothing, which is the quasi-Newton fallback. The rows of the multiplier
   * matrix are equilibrated in `build`: each row is divided by its norm, the
   * multipliers of the equilibrated rows are conjugate to the coupled system
   * and divided by the stored norms when the multipliers are returned, see
   * `multiplier_row_scales`.
   *
   * \warning the constrained degrees of freedom must not be handled by
   * Dirichlet boundary conditions, as checked by the guards of
   * `addBoundaryCondition`
   * \see ConstrainedNewtonSolver, UnconstrainedNewtonSolver
   */
  struct MFEM_MGIS_EXPORT ConstraintEnforcement {
    /*!
     * \brief a block of constraints which can be eliminated independently
     */
    struct Block {
      //! \brief the constraint owning the block
      const AbstractConstraint* constraint;
      //! \brief index of the first row of the block in the constraint matrix
      int first_row;
      //! \brief index of the last row of the block, excluded
      int last_row;
      //! \brief slaved (secondary) degrees of freedom, one per constraint row
      mfem::Array<int> secondary;
      //! \brief primary degrees of freedom involved in the block
      mfem::Array<int> primary;
      //! \brief elimination map `-B_s^{-1} B_p`
      mfem::DenseMatrix elimination_map;
    };  // end of struct Block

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
#endif /* MFEM_USE_MPI */

    /*!
     * \brief build the enforcement data from the constraints registered in
     * the problem
     * \param[in, out] ctx: execution context
     * \param[in] constraints: multi-point constraints, in the order in which
     * they were added to the problem
     * \param[in] fed: finite element discretization
     * \param[in] essential_dofs: degrees of freedom handled by the Dirichlet
     * boundary conditions
     * \param[in] par: boolean stating if the computation is parallel
     * \return true on success
     * \note the Lagrange multipliers of the rows which are still active are
     * preserved, so that a prediction can warm start the next resolution
     */
    [[nodiscard]] bool build(
        Context& ctx,
        const std::vector<std::unique_ptr<AbstractConstraint>>& constraints,
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& essential_dofs,
        bool par) noexcept;
    //! \return true if the enforcement data have been built
    [[nodiscard]] bool isBuilt() const noexcept { return built; }
    //! \return true if the computation is parallel
    [[nodiscard]] bool isParallel() const noexcept { return parallel; }
    /*!
     * \return true if the enforcement data have been built with the given
     * degrees of freedom handled by the Dirichlet boundary conditions
     * \param[in] dofs: degrees of freedom
     */
    [[nodiscard]] bool hasEssentialDegreesOfFreedom(
        const std::vector<size_type>& dofs) const noexcept {
      return std::equal(this->essential_dofs.begin(),
                        this->essential_dofs.end(), dofs.begin(), dofs.end());
    }
    /*!
     * \brief mark the enforcement data as not built, so that they are rebuilt
     * from scratch during the next resolution
     * \note this method is called by
     * `NonLinearEvolutionProblemImplementationBase::revert` when a time step
     * is discarded, e.g. by substepping. It invalidates the data built from
     * the active sets of the discarded resolution, which `build` would
     * otherwise reuse because
     * `ConstrainedNewtonSolver::isConstraintDataUpToDate` only compares
     * constraint pointers, strategies and row counts. `build` clears and
     * rebuilds all the built data, hence marking them as not built is
     * sufficient; the multiplier records are cleared explicitly so that a stale
     * record cannot be used by `restoreMultipliers` before the rebuild.
     */
    void reset() noexcept;

    //! \brief blocks of constraints
    std::vector<Block> blocks;
    //! \brief eliminators associated with the blocks, in block order
    std::vector<std::unique_ptr<mfem::Eliminator>> eliminators;
    //! \brief rows of the constraints enforced by Lagrange multipliers
    mfem::SparseMatrix multiplier_matrix;
    //! \brief norms of the rows of `multiplier_matrix`, computed by `build`
    mutable mfem::Vector multiplier_row_norms;
    //! \brief record of a constraint enforced by Lagrange multipliers, used
    //! to preserve the multipliers when the constraint data are rebuilt
    struct MultiplierRecord {
      //! \brief the constraint
      const AbstractConstraint* constraint;
      //! \brief offset of the rows in `multiplier_matrix`
      int row_offset;
      //! \brief number of rows
      int number_of_rows;
      //! \brief number of interior point friction unknowns of the
      //! constraint: `n_active n_t`, zero when the constraint carries no
      //! interior point friction (issue #599). The friction unknowns follow
      //! the multiplier rows of the coupled system, see
      //! assembleCoupledSystemWithFriction
      std::size_t ipm_number_of_unknowns = 0;
      //! \brief the candidate row of each interior point friction unknown
      //! block, in the extension order
      std::vector<int> ipm_active_rows;
      //! \brief the tangential dimension of the interior point friction
      //! unknowns, `mesh_dimension - 1`
      std::size_t ipm_n_t = 0;
    };  // end of struct MultiplierRecord
    //! \brief records of the constraints enforced by Lagrange multipliers, in
    //! constraint order, set by `build`
    mutable std::vector<MultiplierRecord> multiplier_records;
    //! \brief characteristic stiffness of each row of `multiplier_matrix`,
    //! i.e. the largest diagonal term of the jacobian among the degrees of
    //! freedom of the row, empty if not computed. It is set by
    //! `computeMultiplierRowStiffnesses`, reset by `build`, and it scales the
    //! weights
    //! `getMultiplierRowWeight` so that the multiplier constraint residual is
    //! a force. The stiffness of the rest of the problem must not be used: it
    //! would spoil the reference norm of the residual, hence the tolerances.
    //! The stiffnesses are constant during a resolution
    mutable mfem::Vector multiplier_row_stiffnesses;
    //! \brief projection operator associated with the elimination, parallel
    //! computations; it is built by `prepareProjector`
    std::unique_ptr<mfem::EliminationProjection> projector;
    //! \brief the sparse matrix assembled by `projector->AssembleExact`,
    //! cached by `assembledProjection`: it depends on the eliminators built
    //! by `build` only, not on the current estimate of the unknowns. It is
    //! reset by `build`, together with the projector
    mutable std::unique_ptr<mfem::SparseMatrix> assembled_projection;
#ifdef MFEM_USE_MPI
    //! \brief constraints which tie degrees of freedom of several processes
    std::vector<CoarseCoupling> coarse_couplings;
    //! \brief elimination of all the constraints, parallel computations,
    //! including the coarse couplings; it is built by `buildProlongation`
    std::unique_ptr<mfem::HypreParMatrix> prolongation;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief an extra row of the multiplier matrix, see issue #572
     *
     * An extra row is a row of `multiplier_matrix` which is not a row of a
     * constraint matrix: a tie row, synthesised from the coarse coupling of
     * a constraint enforced by Lagrange multipliers, or a global row supplied
     * by `AbstractConstraint::getGlobalRows`. Its columns span several
     * processes: the local part, whose columns are numbered in the local true
     * dof numbering, is stored in `multiplier_matrix` by `build`, and the
     * remote part, whose columns are numbered in the global true dof
     * numbering, is stored here. The extra rows are assembled as the
     * off-diagonal entries of the coupled system, see
     * `assembleCoupledSystemParallel`. In sequential computations, a global
     * row has no remote column: its columns are numbered in the true dof
     * numbering of the unique process.
     */
    struct ExtraRow {
      //! \brief the constraint owning the row
      const AbstractConstraint* constraint;
      //! \brief reference process of a tie row: the first one with
      //! constrained degrees of freedom; owning process of a global row
      int root;
      //! \brief row of the extra row in `multiplier_matrix`, -1 if this
      //! process does not own one: the reference process and the unconcerned
      //! processes do not own a tie row
      int row = -1;
      //! \brief columns of the local part, in the local true dof numbering
      mfem::Array<int> local_columns;
      //! \brief entries of the local part
      mfem::Array<real> local_entries;
#ifdef MFEM_USE_MPI
      //! \brief global true dof numbers of the remote columns
      mfem::Array<HYPRE_BigInt> remote_columns;
#else
      //! \brief unused: a sequential computation has a single process, hence
      //! all the columns of a global row are local
      mfem::Array<int> remote_columns;
#endif /* MFEM_USE_MPI */
      //! \brief entries of the remote columns: the opposite of the coarse row
      //! of the reference process for a tie row, the entries of the global row
      //! for a global row
      mfem::Array<real> remote_entries;
      //! \brief index of the row in `AbstractConstraint::getGlobalRows`, -1
      //! for a tie row
      int source_row = -1;
    };
    //! \brief extra rows owned by this process and by the other ones, in
    //! constraint order: the tie rows and the global rows, see `ExtraRow`
    std::vector<ExtraRow> extra_rows;
    //! \brief true if at least one process owns an extra row with a remote
    //! column, or a row which involves a degree of freedom slaved by a coarse
    //! coupling, see `buildProlongation`: the multiplier products are carried
    //! by the parallel multiplier matrix
    bool has_remote_columns = false;
    /*!
     * \brief assign the extra rows of the constraints enforced by Lagrange
     * multipliers: the tie rows, synthesised from the coarse couplings in
     * parallel computations, and the global rows supplied by the constraints,
     * split into their local and remote parts
     * \param[in, out] ctx: execution context
     * \param[in] constraints: multi-point constraints
     * \return true on success
     * \note this method is called by `build` before the checking of the
     * constraint matrices: all the collective calls are performed even when a
     * local check fails, so that the processes which fail do not skip the
     * collectives of the other ones. The rows owned by this process are
     * appended to `multiplier_matrix` by `build`, see `ExtraRow`.
     */
    [[nodiscard]] bool synthesiseExtraRows(
        Context& ctx,
        const std::vector<std::unique_ptr<AbstractConstraint>>&
            constraints) noexcept;
#ifdef MFEM_USE_MPI
    /*!
     * \brief build the cached parallel matrices of the extra rows path, see
     * `assembleCoupledSystemParallel`
     * \param[in] comm: communicator
     * \return true on success
     * \note the matrices do not depend on the current estimate of the
     * unknowns: they are built once per enforcement, the flag
     * `coupled_matrices_built` is reset by `build` and `buildProlongation`
     */
    [[nodiscard]] bool buildTieMatrices(MPI_Comm comm) const noexcept;
    /*!
     * \brief add the interior point friction blocks of a record to the local
     * diagonal block and the right-hand side of the parallel coupled system
     * (issue #599, scope 1): the slip rows and the loads are lifted to the
     * primary space by the local projection operator of the elimination and
     * the barrier Hessian is block diagonal per row, hence all the entries
     * are processor-local and no off-diagonal entry is added
     * \param[in] ctx: execution context
     * \param[in] record: the multiplier record of the constraint carrying
     * the interior point friction unknowns
     * \param[in] u: current estimate of the unknowns, local vector
     * \param[in] projection: the local projection operator of the elimination
     * \param[in] off: local position of the first friction unknown of the
     * record in the coupled system
     * \param[in, out] D: local diagonal block of the coupled system
     * \param[in, out] b: right-hand side of the coupled system
     * \return false when the constraint could not build its friction system
     * (the failure is registered by the constraint): the friction blocks are
     * left empty and the resolution fails on the residual, as in the
     * sequential assembly
     */
    [[nodiscard]] bool assembleParallelFrictionRecord(
        Context& ctx,
        const MultiplierRecord& record,
        const mfem::Vector& u,
        const mfem::SparseMatrix& projection,
        int off,
        mfem::SparseMatrix& D,
        mfem::Vector& b) const noexcept;
    /*!
     * \brief (re)build the scaled and weighted lifted matrices of the extra
     * rows path: the coupling rows `S B` and their transpose, feeding the
     * off-diagonal blocks of the coupled KKT system, and the weighted square
     * `B^T W B`, feeding its (1, 1) block, see `assembleCoupledSystemParallel`
     * and issue #577
     * \param[in] comm: communicator
     * \return true on success
     * \note the matrices depend on the characteristic stiffnesses of the
     * multiplier rows: they are rebuilt only when these stiffnesses differ
     * from the ones they were built with. The stiffnesses are the ones of the
     * rows owned by this process, hence the decision to rebuild is reduced
     * over the processes: this method is collective
     */
    [[nodiscard]] bool buildWeightedCoupledMatrices(
        MPI_Comm comm) const noexcept;
    //! \brief communicator used by the extra rows, set by `build`
    MPI_Comm tie_comm = MPI_COMM_NULL;
    //! \brief column map of the parallel multiplier matrix: the remote
    //! columns are borrowed by it and must outlive it
    mutable std::vector<HYPRE_BigInt> tie_col_map;
    //! \brief multiplier matrix as a parallel matrix, extra rows path: its
    //! rows are the multiplier rows of the global multiplier row numbering
    //! and its columns the global true degrees of freedom. It is built by
    //! `buildTieMatrices` and does not depend on the current estimate of the
    //! unknowns
    mutable std::unique_ptr<mfem::HypreParMatrix> multiplier_matrix_parallel;
    //! \brief scaled lifted rows \f$ S B \f$, extra rows path: the coupling
    //! rows of the coupled KKT system, each row being scaled by its row scale
    //! factor, see `buildWeightedCoupledMatrices`
    mutable std::unique_ptr<mfem::HypreParMatrix> scaled_rows;
    //! \brief transpose of the scaled lifted rows, extra rows path
    mutable std::unique_ptr<mfem::HypreParMatrix> scaled_rows_transpose;
    //! \brief weighted square \f$ B^T W B \f$, extra rows path, feeding the
    //! (1, 1) block of the coupled KKT system, see
    //! `buildWeightedCoupledMatrices`
    mutable std::unique_ptr<mfem::HypreParMatrix> weighted_square;
    //! \brief characteristic stiffnesses of the multiplier rows the scaled
    //! and weighted matrices were built with: the matrices are rebuilt when
    //! these stiffnesses change
    mutable mfem::Vector scaled_stiffnesses;
    //! \brief true if the cached parallel matrices of the extra rows path
    //! have been built
    mutable bool coupled_matrices_built = false;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief compute the multiplier action of the rows owned by this process
     * \param[in] u: current estimate of the unknowns, sized as the local true
     * size
     * \param[out] out: the product of the multiplier matrix by u, for the
     * rows owned by this process, sized as `multiplier_matrix.Height()`
     * \note when at least one process owns a row with remote columns, the
     * product is carried by the parallel multiplier matrix
     * `multiplier_matrix_parallel`, whose columns are the global true degrees
     * of freedom: hypre gathers the remote columns, so the rows acting on
     * degrees of freedom owned by other processes are accounted for, whatever
     * the distribution of those columns. Otherwise the product is the local
     * product with `multiplier_matrix`. This is a collective method in the
     * first case, see issue #572.
     */
    void multiplierAction(const mfem::Vector& u,
                          mfem::Vector& out) const noexcept;
    /*!
     * \brief add the transpose multiplier action of the rows owned by this
     * process to a residual
     * \param[in] v: values of the multiplier rows, sized as
     * `multiplier_matrix.Height()`
     * \param[in, out] r: local residual, sized as the local true size
     * \note when at least one process owns a row with remote columns, the
     * product is carried by the parallel multiplier matrix
     * `multiplier_matrix_parallel`: hypre routes the contributions of the
     * rows owned by the other processes to the degrees of freedom they act
     * on, so a row acting on degrees of freedom owned by other processes is
     * accounted for, whatever the distribution of its columns. Otherwise the
     * product is the local transpose product with `multiplier_matrix`. This
     * is a collective method in the first case, see issue #572.
     */
    void multiplierTransposeAction(const mfem::Vector& v,
                                   mfem::Vector& r) const noexcept;
    //! \brief right-hand side of the constraints enforced by Lagrange
    //! multipliers, set by `particularSolution`, ordered as
    //! `multiplier_matrix`
    mutable mfem::Vector multiplier_rhs;
    //! \brief lifted right-hand side `d~` of the multiplier constraints, set
    //! by `particularSolution`
    mutable mfem::Vector lifted_multiplier_rhs;
    //! \brief constraints, in the order in which they were added
    std::vector<const AbstractConstraint*> constraints_order;
    //! \brief lagrange multipliers associated with the rows of
    //! `multiplier_matrix`, which can be warm started. The multipliers are
    //! conjugate to the equilibrated rows, see `multiplier_row_scales`
    mfem::Vector multipliers;
    //! \brief norms of the rows of `multiplier_matrix` before equilibration:
    //! each row of `multiplier_matrix` is divided by its norm in `build` so
    //! that the coupled KKT system is better conditioned when the norms of
    //! the rows vary over the mesh; the multipliers returned by
    //! `ConstrainedNewtonSolver::getLagrangeMultipliers` are divided by these
    //! norms so that they keep their physical units
    mfem::Vector multiplier_row_scales;

    /*!
     * \brief compute the particular solution `g` of `C g = rhs` and the
     * lifted right-hand side `d~` of the multiplier constraints, block per
     * block with `mfem::Eliminator::LagrangeSecondary`
     * \param[in] rhs: right-hand side of each constraint, in constraint
     * order
     * \param[in] global_rhs: right-hand side of the global rows of each
     * constraint, in constraint order, see
     * `AbstractConstraint::getGlobalRowsRHS`; a null or empty pointer when
     * the constraint has no global row. The right-hand sides passed here
     * follow the convention of the caller: the absolute right-hand sides in
     * the nonlinear solver, the increments of the imposed values in the
     * prediction
     * \param[out] g: particular solution, sized as the true vsize of the
     * finite element space; it is stored internally and used by `project`
     */
    void particularSolution(const std::vector<const mfem::Vector*>& rhs,
                            const std::vector<const mfem::Vector*>& global_rhs,
                            mfem::Vector& g) const noexcept;
    /*!
     * \brief project the unknowns onto the feasible set defined by the
     * constraints enforced by elimination: `u = g + T (u - g)_p`, `T` being
     * the lifting map in sequential computations and the elimination operator
     * `P` in parallel computations
     * \param[in, out] u: unknowns
     * \note the values of the degrees of freedom handled by the Dirichlet
     * boundary conditions are preserved: they are fixed by the essential
     * boundary conditions and lie outside the feasible set of the constraints.
     * In sequential computations they are excluded from the primary degrees
     * of freedom, hence from the lifting map; in parallel computations they
     * are primary degrees of freedom and the projection may touch them through
     * a coarse coupling: their values are saved and restored around the
     * projection, see the A3 audit finding
     */
    void project(mfem::Vector& u) const noexcept;
    /*!
     * \brief project the residual onto the null space of the constraints
     * enforced by elimination
     * \param[in] r: residual, sized as the true vsize
     * \param[out] w: projected residual, sized as the number of primary
     * degrees of freedom in sequential computations and as the true vsize in
     * parallel computations
     */
    void projectTranspose(const mfem::Vector& r,
                          mfem::Vector& w) const noexcept;
    /*!
     * \brief lift a correction expressed in the primary degrees of freedom
     * \param[in] du_p: correction, sized as the number of primary degrees of
     * freedom in sequential computations and as the true vsize in parallel
     * computations
     * \param[out] du: lifted correction
     */
    void lift(const mfem::Vector& du_p, mfem::Vector& du) const noexcept;
    //! \return the primary degrees of freedom, i.e. the degrees of freedom
    //! which are neither slaved by a constraint nor handled by a Dirichlet
    //! boundary condition
    [[nodiscard]] const mfem::Array<int>& primaryDofs() const noexcept {
      return primary_dofs;
    }
    /*!
     * \brief compute the reduced jacobian `T^T J T` of sequential
     * computations
     * \param[in] J: jacobian of the problem, sparse matrix
     * \return the reduced jacobian, owned by the enforcement
     * \note the reduced jacobian depends on the current estimate of the
     * unknowns and is computed again at each call
     */
    [[nodiscard]] mfem::SparseMatrix* reducedJacobian(
        const mfem::SparseMatrix& J) const noexcept;
    /*!
     * \brief add a jacobian to the reduced jacobian owned by the enforcement
     * \param[in] J: jacobian to add, sparse matrix, reduced by `T^T J T`
     * \note the jacobian is added in place to the reduced jacobian computed
     * by `reducedJacobian`, so that contributions which are not part of the
     * problem jacobian, e.g. the consistent tangent of a friction law, do not
     * require duplicating the problem jacobian. It shall be called after
     * `reducedJacobian` and the added jacobian shall be finalized
     */
    void addToReducedJacobian(const mfem::SparseMatrix& J) const noexcept;
#ifdef MFEM_USE_MPI
    /*!
     * \brief compute the reduced jacobian `P^T J P` of parallel computations,
     * the zero rows associated with the slaved degrees of freedom being
     * replaced by identity rows
     * \param[in] J: jacobian of the problem, hypre parallel matrix
     * \param[in] J_extra: additional jacobian, e.g. the consistent tangent of
     * a friction law which is not part of the problem jacobian: it is reduced
     * with the same elimination operator and added to the reduced jacobian.
     * It shall be a processor-local sparse matrix sharing the row partitioning
     * of the problem jacobian, finalized, or `nullptr`
     * \return the reduced jacobian, owned by the enforcement
     * \note the reduced jacobian depends on the current estimate of the
     * unknowns and is computed again at each call
     */
    [[nodiscard]] mfem::HypreParMatrix* reducedJacobianParallel(
        const mfem::HypreParMatrix& J,
        mfem::SparseMatrix* J_extra = nullptr) const noexcept;
    /*!
     * \brief build the processor-local projection operator associated with
     * the elimination
     * \param[in] oper: operator of the projection, e.g. the problem operator
     * or the assembled prediction matrix
     */
    void prepareProjector(const mfem::Operator& oper) noexcept;
    /*!
     * \brief the projection matrix of the elimination, assembled and cached:
     * it depends on the eliminators built by `build` and on the operator
     * given to `prepareProjector` only, not on the current estimate of the
     * unknowns, so the coupled assemblies reuse it instead of assembling it
     * at each Newton iteration
     * \return the projection matrix
     * \note the matrix is assembled on the first call and is reset by
     * `build`, together with the projector
     */
    [[nodiscard]] mfem::SparseMatrix& assembledProjection() const noexcept;
    /*!
     * \brief build the matrix `P` used in parallel computations, such that
     * `u = g + P u_p` satisfies the constraints, including the coarse couplings
     * \param[in, out] ctx: execution context
     * \param[in] fed: finite element discretization
     * \param[in] comm: communicator
     * \return true on success, false otherwise
     * \note this method must be called by all the processes, after
     * `prepareProjector`
     */
    [[nodiscard]] bool buildProlongation(Context& ctx,
                                         const FiniteElementDiscretization& fed,
                                         MPI_Comm comm) noexcept;
#endif /* MFEM_USE_MPI */

    //! \return the rows of the constraints enforced by Lagrange multipliers
    [[nodiscard]] const mfem::SparseMatrix& multiplierMatrix() const noexcept {
      return multiplier_matrix;
    }
    /*!
     * \brief compute the characteristic stiffness of each row of
     * `multiplier_matrix`
     * \param[in] diagonal: diagonal of the jacobian of the problem
     */
    void computeMultiplierRowStiffnesses(
        const mfem::Vector& diagonal) const noexcept;
#ifdef MFEM_USE_MPI
    /*!
     * \brief compute the characteristic stiffness of each row of
     * `multiplier_matrix` in parallel computations
     * \param[in] comm: communicator
     * \param[in] J: jacobian of the problem, a hypre parallel matrix
     * \param[in, out] ctx: execution context: a size mismatch is registered
     * in it and the stiffnesses are left unset, rather than aborting out of
     * this noexcept method
     * \note this method must be called by all the processes, even the ones
     * owning no multiplier row, else the collective calls would not be
     * synchronized
     * \note the characteristic stiffness of a row is the largest diagonal term
     * of the jacobian among the degrees of freedom of the row, as in the
     * sequential overload. The columns of the rows of the constraints are
     * processor-local, whereas the remote columns of an extra row are numbered
     * in the global true dof numbering: the diagonal of the jacobian is
     * gathered with an allgatherv under the same partitioning assumption as
     * `true_dof_offsets`, and only when an extra row has a remote column
     */
    void computeMultiplierRowStiffnesses(
        Context& ctx,
        MPI_Comm comm,
        const mfem::HypreParMatrix& J) const noexcept;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief save the Lagrange multipliers. This method must be called at the
     * end of each converged resolution
     */
    void saveMultipliers();
    /*!
     * \brief set the Lagrange multipliers to the values given by the last call
     * to `saveMultipliers`. This method must be called if a resolution failed,
     * so that the next one does not depend on the failed one
     */
    void restoreMultipliers();
    /*!
     * \return the weight of a row in the augmented residual, which converts
     * the residual of this row to a force
     * \param[in] row: row of `multiplier_matrix`
     */
    [[nodiscard]] real getMultiplierRowWeight(const int row) const noexcept {
      const auto n = multiplier_row_norms[row];
      return multiplier_row_stiffnesses[row] / (n * n);
    }
    /*!
     * \brief return the scale factor of a row of the coupled KKT system: the
     * rows `B` of the coupled system and the associated right-hand side are
     * scaled by this factor, so that the system is well conditioned for the
     * iterative linear solvers whatever the units
     * \param[in] row: row of `multiplier_matrix`
     */
    [[nodiscard]] real getMultiplierRowScale(const int row) const noexcept {
      return multiplier_row_stiffnesses[row] / multiplier_row_norms[row];
    }
    /*!
     * \brief sync the multiplier matrix and the right-hand sides derived
     * from it with the rows of the constraints enforced by Lagrange
     * multipliers, after their geometry has been refreshed at the current
     * estimate of the unknowns, see
     * `AbstractConstraint::refreshConstraintRows`
     * \param[in, out] ctx: execution context
     * \return true on success
     * \note the rows of the constraint matrices are re-copied into the
     * multiplier matrix, divided by the stored equilibration scales: the
     * norm of a refreshed row is the row scale times the norm of the unit
     * normal of the row, hence invariant under a geometry refresh, up to the
     * dropped components of the normal: the equilibration of `build` is kept
     * and the multipliers stay conjugate to the equilibrated rows. The
     * lifted right-hand side `d~ = d_M − M g` of the refreshed rows is
     * recomputed, the particular solution `g` being left unchanged by the
     * refresh of the constraints enforced by Lagrange multipliers, and the
     * lifted rows `B = M T` are recomputed in sequential computations. In
     * parallel computations, the cached parallel matrix of the extra rows
     * path is rebuilt collectively, since the multiplier actions use it
     * until the next assembly; the scaled and weighted matrices are rebuilt
     * by the next collective assembly, see
     * `assembleCoupledSystemParallel`. The method shall be called
     * identically on all the processes: it is called at each Newton
     * iteration by `ConstrainedNewtonSolver`, from `computeResidual`
     * \see AbstractConstraint::refreshConstraintRows
     */
    [[nodiscard]] bool refreshMultiplierRows(Context& ctx) noexcept;
    /*!
     * \brief assemble the coupled KKT system
     * \param[in] reduced: reduced jacobian `T^T J T`, sequential computations
     * \param[in] r_p: projected residual, including the contribution of the
     * multiplier constraints
     * \param[in] u: current estimate of the unknowns
     * \param[out] A: coupled operator `[[reduced + B^T W B, B^T S], [S B, 0]]`
     * \param[out] b: right-hand side `[-r_p; S (d~ - B u_p)]`
     * \param[in] coupling_estimate: estimate of the unknowns at which the
     * slip direction of the friction coupling `J_uc^f` is evaluated, or a
     * null pointer, in which case `u` is used. The prediction passes the
     * beginning-of-step state: its friction loads are evaluated there, while
     * the constraint right-hand side of the coupled system is the lifted
     * right-hand side `d~`, measured from the particular solution, hence the
     * two estimates differ, see finding 6.1 of the audit of the
     * RigidBodyContact code
     * \note the multiplier rows are scaled, so that the system is well
     * conditioned for the iterative linear solvers whatever the units. The
     * increments of the multipliers are the solution of the second block row
     * multiplied by `getMultiplierRowScale`
     */
    void assembleCoupledSystem(
        const mfem::SparseMatrix& reduced,
        const mfem::Vector& r_p,
        const mfem::Vector& u,
        mfem::SparseMatrix& A,
        mfem::Vector& b,
        const mfem::Vector* coupling_estimate = nullptr) const noexcept;
    /*!
     * \brief assemble the coupled system with the interior point friction
     * unknowns
     *
     * The friction unknowns of the constraints involving the interior point
     * resolution of the Coulomb friction law (issue #599) follow the
     * multiplier rows of the
     * coupled system: the system extends from `(Np + R)^2` to
     * `(Np + R + n)^2`, `n` the total number of friction unknowns:
     *
     * - the (3, 1) block: the slip rows `d sigma / d u` of the friction
     *   unknowns, lifted to the primary space;
     * - the (1, 3) block: the loads `d(residual) / d T`, lifted to the
     *   primary space: the friction forces enter the residual as the loads
     *   of the structure, exactly as the saturated loads of the augmented
     *   Lagrangian route, but as unknowns of the coupled system;
     * - the (3, 3) block: the barrier Hessian `mu_b H(T)`, symmetric
     *   positive definite at the interior of the balls;
     * - the friction rows of the right-hand side: `-E2`, `E2` the barrier
     *   equations `sigma(u) + mu_b g(T)`, in the convention of the
     *   multiplier rows (the rows are enforced at the updated iterate).
     *
     * The system is indefinite and requires a direct solver, as the coupled
     * KKT system of the Lagrange multipliers route. Only the sequential
     * computations are supported; the friction unknowns are rejected in the
     * parallel computations and under the Elimination strategy, see
     * ConstrainedNewtonSolver::buildConstraintData
     * \param[in, out] ctx: execution context
     * \param[in] reduced: the reduced jacobian, as in `assembleCoupledSystem`
     * \param[in] r_p: the primary residual, as in `assembleCoupledSystem`
     * \param[in] u: current estimate of the solution
     * \param[out] A: the extended coupled system, `(Np + R + n)^2`
     * \param[out] b: the extended right-hand side
     * \param[in] coupling_estimate: as in `assembleCoupledSystem`: the
     * interior point resolution carries no `J_uc^f` coupling, the parameter
     * is unused
     * \see assembleCoupledSystem
     */
    void assembleCoupledSystemWithFriction(
        Context& ctx,
        const mfem::SparseMatrix& reduced,
        const mfem::Vector& r_p,
        const mfem::Vector& u,
        mfem::SparseMatrix& A,
        mfem::Vector& b,
        const mfem::Vector* coupling_estimate = nullptr) const noexcept;
    /*!
     * \brief the total number of interior point friction unknowns of the
     * constraints enforced by Lagrange multipliers
     * \return the sum of `MultiplierRecord::ipm_number_of_unknowns` over
     * the records, zero when no constraint involves the interior point
     * resolution
     */
    [[nodiscard]] std::size_t interiorPointFrictionUnknownCount()
        const noexcept;
    /*!
     * \brief scatter the friction force corrections of the coupled solution
     * \param[in, out] ctx: execution context
     * \param[in] coupled_solution: the solution of the extended coupled
     * system: `[primary; multiplier rows; friction unknowns]`, the friction
     * block following the records order
     * \note the corrections are applied to the friction state of each
     * constraint, as the multiplier increments are applied to
     * `multipliers`: the caller updates the solution with `+correction`
     * \see assembleCoupledSystemWithFriction,
     * ContactConstraintBase::addInteriorPointFrictionCorrections
     */
    void scatterInteriorPointFrictionCorrections(
        Context& ctx, const mfem::Vector& coupled_solution) const noexcept;
#ifdef MFEM_USE_MPI
    /*!
     * \brief assemble the coupled KKT system of parallel computations
     *
     * The multiplier unknowns are interleaved with the degrees of freedom of
     * the process owning their constraint rows: the global row and column
     * space of the coupled system is ordered as
     * `[process 0 degrees of freedom][process 0 multiplier rows]
     * [process 1 degrees of freedom][process 1 multiplier rows] ...`, so
     * that each process owns a contiguous range of the coupled system, as
     * required by `mfem::HypreParMatrix`. The coupled system reads
     *
     * ```
     * [ P^T J P + B^T W B    S B^T ] [ du_p ]   [ -r_p          ]
     * [ S B                  0     ] [ dlambda] = [ S (d_M - M u) ]
     * ```
     *
     * where `P` is the projection operator of the elimination, `B = M P`,
     * `r_p` the projected residual and `d_M - M u` the violation of the
     * multiplier constraints, all processor-local. `W` and `S` are the
     * diagonal matrices of the characteristic stiffnesses of the multiplier
     * rows divided by the squared and by the single row norms, so that the
     * rows of the coupled system are weighted and scaled exactly as in the
     * sequential assembly, see issue #577
     * \param[in] ctx: execution context (the interior point friction systems
     * of the records register their failures in it)
     * \param[in] reduced: reduced jacobian `P^T J P`, hypre parallel matrix
     * in the true degrees of freedom
     * \param[in] r_p: projected residual, local vector
     * \param[in] u: current estimate of the unknowns, local vector; the
     * multiplier right-hand side is `d_M - M u`, hence the prediction passes
     * the particular solution, so that the right-hand side reduces to the
     * lifted right-hand side `d~`
     * \param[out] b: right-hand side of the coupled system, local vector
     * sized as the local degrees of freedom plus the local multiplier rows
     * plus the local interior point friction unknowns
     * \param[in] coupling_estimate: estimate of the unknowns at which the
     * slip direction of the friction coupling `J_uc^f` is evaluated, or a
     * null pointer, in which case `u` is used. The prediction passes the
     * beginning-of-step state, see `assembleCoupledSystem`
     * \param[in] with_friction: extend the coupled system by the interior
     * point friction unknowns of the records (issue #599, scope 1): the
     * Newton resolution passes true, the prediction passes false, as the
     * sequential prediction uses the base coupled system
     * \return the coupled operator, owned by the enforcement, or an empty
     * optional reference if it could not be assembled
     * \note the coupled operator depends on the current estimate of the
     * unknowns and is assembled again at each call. The scaled and weighted
     * matrices of the extra rows path are rebuilt when the characteristic
     * stiffnesses of the multiplier rows change, see
     * `buildWeightedCoupledMatrices`
     * \note the interior point friction unknowns of the records (issue
     * #599, scope 1) follow the multiplier rows of each process in the
     * interleaved ordering: the friction blocks are processor-local (the
     * candidate rows of a node act on the degrees of freedom of the process
     * owning the node, and the barrier Hessian is block diagonal per row),
     * hence they add no off-diagonal entry, on the fast path and on the
     * extra rows path alike: the cached parallel matrices of the extra rows
     * path number the multiplier rows without the friction unknowns, and
     * their remote rows are remapped to the interleaved numbering
     */
    [[nodiscard]] OptionalReference<mfem::HypreParMatrix>
    assembleCoupledSystemParallel(
        Context& ctx,
        const mfem::HypreParMatrix& reduced,
        const mfem::Vector& r_p,
        const mfem::Vector& u,
        mfem::Vector& b,
        const mfem::Vector* coupling_estimate = nullptr,
        const bool with_friction = false) const noexcept;
#endif /* MFEM_USE_MPI */
    /*!
     * \brief get the linear solver of the constrained resolution
     * \param[in] ls: linear solver of the problem
     * \return the linear solver selected by the LinearSolver method parameter
     * when present, the linear solver of the problem otherwise
     */
    [[nodiscard]] LinearSolver& getLinearSolver(
        LinearSolver& ls) const noexcept {
      return this->method_linear_solver.has_value()
                 ? *(this->method_linear_solver->linear_solver)
                 : ls;
    }
    //! \brief destructor
    ~ConstraintEnforcement();

   private:
    //! \brief linear solver selected by the LinearSolver method parameter
    std::optional<LinearSolverHandler> method_linear_solver;
    /*!
     * \brief assemble the curvature term of the consistent linearization of
     * the constraints enforced by Lagrange multipliers
     * \param[in] u: current estimate of the unknowns
     * \return the matrix `H = sum_i lambda_i grad^2 c_i`, where `c_i(u)` is
     * the residual of the `i`-th row of a constraint enforced by Lagrange
     * multipliers as a function of the unknowns, `lambda_i` the multiplier of
     * the row in physical units and `grad^2 c_i` its Hessian with respect to
     * `u`, or `nullptr` if no constraint provides the curvature of its rows:
     * the linearization is then incomplete (quasi-Newton). The multipliers
     * are the current values of the enforcement, so that the term is the
     * Hessian of the Lagrangian of the constraint part at the current
     * estimate of the solution
     * \see AbstractConstraint::accumulateCurvatureHessian
     */
    [[nodiscard]] std::unique_ptr<mfem::SparseMatrix> assembleCurvatureHessian(
        const mfem::Vector& u) const noexcept;
    /*!
     * \brief build the friction coupling block of one multiplier record: the
     * (1, 2) block `J_uc^f` of the variant 5 linearization, shared by the
     * sequential and the parallel coupled assemblies, see
     * `ContactConstraintBase::accumulateFrictionCoupling`
     * \param[in] record: multiplier record of the contact constraint
     * \param[in] u: current estimate of the unknowns
     * \param[in, out] coupling: the coupling block, sized and built by the
     * method
     * \return true if the record carries a non-vanishing coupling, i.e. if at
     * least one node slips with a positive normal contact force. It is false
     * during the compression phases, where no node slips: the caller can then
     * skip the lift and the placement of the block, which would produce
     * nothing
     */
    [[nodiscard]] bool buildRecordFrictionCoupling(
        const MultiplierRecord& record,
        const mfem::Vector& u,
        mfem::SparseMatrix& coupling) const noexcept;
    /*!
     * \brief lagrange multipliers sorted by constraint and by the degrees of
     * freedom on which their rows act. This description remains valid when the
     * active sets change. Several rows of a constraint may act on the same
     * degrees of freedom, e.g. at a corner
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
    void setMultipliersOfRows(MultiplierMap values);
    //! \brief lagrange multipliers of the last converged resolution
    MultiplierMap saved_multipliers;
    //! \brief true if the enforcement data have been built
    bool built = false;
    //! \brief true if the computation is parallel
    bool parallel = false;
    //! \brief true vsize of the finite element space
    size_type N = 0;
    //! \brief primary degrees of freedom
    mfem::Array<int> primary_dofs;
    //! \brief degrees of freedom handled by the Dirichlet boundary conditions,
    //! whose values are preserved by `project`
    mfem::Array<int> essential_dofs;
    //! \brief lifting map, sequential computations
    std::unique_ptr<mfem::SparseMatrix> lifting_map;
    //! \brief transpose of the lifting map
    std::unique_ptr<mfem::SparseMatrix> lifting_map_transpose;
    //! \brief particular solution of the constraints
    mutable mfem::Vector particular_solution;
    //! \brief storage for the last computed reduced jacobian, sequential
    //! computations
    mutable std::unique_ptr<mfem::SparseMatrix> reduced_jacobian;
#ifdef MFEM_USE_MPI
    //! \brief true dof partitioning of the finite element space, parallel
    //! computations: the coupled KKT system interleaves the multiplier rows
    //! with the degrees of freedom of the process owning them, see
    //! `assembleCoupledSystemParallel`
    std::vector<HYPRE_BigInt> true_dof_offsets;
    //! \brief storage for the last computed reduced jacobian, parallel
    //! computations
    mutable std::unique_ptr<mfem::HypreParMatrix> reduced_jacobian_parallel;
    //! \brief storage for the last assembled coupled KKT system, parallel
    //! computations
    mutable std::unique_ptr<mfem::HypreParMatrix> coupled_operator_parallel;
    //! \brief column map of the coupled KKT system: the column map is
    //! borrowed by the coupled operator and must outlive it
    mutable std::vector<HYPRE_BigInt> coupled_cmap;
#endif /* MFEM_USE_MPI */
    //! \brief lifted rows of the multiplier constraints, `B = M T`, sequential
    //! computations
    std::unique_ptr<mfem::SparseMatrix> lifted_multiplier_matrix;
    //! \brief work vector, sized as the number of multiplier rows
    mutable mfem::Vector work_rows;
    //! \brief work vector, sized as the true vsize
    mutable mfem::Vector work_vector;
  };  // end of struct ConstraintEnforcement

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_CONSTRAINTENFORCEMENT_HXX */