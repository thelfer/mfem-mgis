/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContactModel.hxx
 * \brief  This file declares the linear model seam of the Mehrotra interior
 * point iteration and its two instantiations
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTMODEL_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTMODEL_HXX

#include <cstddef>
#include <memory>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#ifdef MFEM_USE_MPI
#include <mfem/linalg/hypre.hpp>
#endif

namespace mfem {
  // forward declaration: the linear solver is held by the extended model
  class Solver;
}  // namespace mfem

namespace mfem_mgis {

  /*!
   * \return the direct solver used by the interior point resolution of the
   * contact in sequential computations. An exception is thrown if `MFEM` is
   * built without `SuiteSparse`
   */
  MFEM_MGIS_EXPORT [[nodiscard]] std::unique_ptr<mfem::Solver>
  makeInteriorPointContactLinearSolver();

  /*!
   * \brief the linear model of the Mehrotra interior point iteration
   *
   * The iteration of `InteriorPointContact::solve` is the skeleton of
   * Algorithm 1 of the paper (the predictor gate, the affine scaling step,
   * the centering exponent, the corrector and the fraction-to-the-boundary
   * rules); the linear algebra underneath it differs between the two routes
   * of the contact-friction resolution: the reduced route condenses the
   * structural degrees of freedom (the dense Schur complement `W`, the
   * dense elimination of the paper), the extended route keeps the sparsity
   * of the structural tangent and of the contact rows (the coupled system
   * of the paper, equation (34)). This
   * abstraction is that difference: the driver works on the flat state
   * vector and on the blocks the model reports, never on the layout itself.
   *
   * The state of the extended model is `[du (m); rt (nd); wt (nd); s (n)]`,
   * the state of the reduced model `[rt (nd); wt (nd); s (n)]`: `rt` the
   * reactions, `wt` the modified kinematic vectors, `s` the auxiliary
   * variables, `du` the displacement correction. The residual and the
   * right-hand sides are flat vectors of the layout of the linear system of
   * the route: for the reduced model `[W rt + q + E s - wt; wt (.) rt;
   * s - ell(wt)]` negated (the affine right-hand side), for the extended
   * model `[A du - B_t^T rt + res; B_t du + w_t + E s - wt; wt (.) rt;
   * s - ell(wt)]` negated.
   *
   * \see InteriorPointContact
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactModel {
    //! \brief destructor
    virtual ~InteriorPointContactModel() = default;
    /*!
     * \brief the number of entries of the state vector
     */
    [[nodiscard]] virtual std::size_t stateSize() const noexcept = 0;
    /*!
     * \brief fill the state at the start of the resolution: the paper's
     * dimensionless point for the cone blocks, the free displacement
     * correction for the extended model
     */
    virtual void startingState(mfem::Vector& state) const = 0;
    /*!
     * \brief the residual of the barrier system at `tau = 0`, negated: the
     * right-hand side of the affine step
     */
    virtual void residual(const mfem::Vector& state, mfem::Vector& r) const = 0;
    /*!
     * \brief add the corrector term to the right-hand side: the Jordan
     * product of the corrections of the kinematic and reaction blocks,
     * negated when the affine correction is included, plus the scalar
     * complementarity `sigma tau` in the normal components of the Jordan
     * block (equation (37) of the paper)
     * \param[in] delta: the correction of the current linear step
     * \param[in] include_affine: the affine correction is included
     * \param[in] sigma_tau: the centering term
     * \param[in, out] rhs: the right-hand side, to which the term is added
     */
    virtual void correctorTerm(const mfem::Vector& delta,
                               const bool include_affine,
                               const real sigma_tau,
                               mfem::Vector& rhs) const = 0;
    /*!
     * \brief the linear step: solve the Jacobian system of the barrier
     * system at the current state with the right-hand side
     * \param[in] state: the current state
     * \param[in] rhs: the right-hand side
     * \param[out] delta: the correction
     * \return false on a singular Jacobian or a failed factorization: the
     * factorization is shared by the affine and the corrector steps of an
     * iteration (the shared-Jacobian invariant): `beginIteration`
     * resets it
     */
    [[nodiscard]] virtual bool linearStep(const mfem::Vector& state,
                                          const mfem::Vector& rhs,
                                          mfem::Vector& delta) const = 0;
    /*!
     * \brief reset the caches of the iteration: the factorization of the
     * linear step is rebuilt once per iteration and shared by the affine
     * and the corrector steps
     */
    virtual void beginIteration() const noexcept = 0;
    /*!
     * \brief the barrier parameter: `tau = rt^T wt / n`
     */
    [[nodiscard]] virtual real barrier(const real* rt,
                                       const real* wt) const = 0;
    /*!
     * \brief the smallest value over the processes of a step length: all the
     * processes shall apply the same step to the global system
     * \param[in] alpha: the step length allowed by the nodes of this process
     * \return the step length allowed by all the nodes
     */
    [[nodiscard]] virtual real reduceStepLength(const real alpha) const {
      return alpha;
    }
    /*!
     * \brief the components of the stopping test (equation (38) of the
     * paper) and of the predictor gate from the residual
     * \param[in] r: the residual (negated)
     * \param[out] primary: the maximum absolute entry of the equilibrium and
     * kinematic blocks
     * \param[out] comp: the maximum cone norm of the Jordan block
     * \param[out] nonsmooth: the maximum absolute entry of the auxiliary
     * block
     * \param[out] norm2: the squared norm of the Jordan block
     * \param[out] norm3: the squared norm of the auxiliary block
     */
    virtual void stoppingBlocks(const mfem::Vector& r,
                                real& primary,
                                real& comp,
                                real& nonsmooth,
                                real& norm2,
                                real& norm3) const = 0;
    /*!
     * \brief the smallest cone determinant over the reaction and kinematic
     * blocks of the state: the interiority diagnostic of the iteration trace
     */
    [[nodiscard]] virtual real minConeDeterminant(
        const mfem::Vector& state) const = 0;
    /*!
     * \brief the pointers to the reaction and kinematic blocks of a state
     * (the layouts are the same for the state and for a correction)
     */
    virtual void coneBlocks(const mfem::Vector& state,
                            const real*& rt,
                            const real*& wt) const = 0;
    /*!
     * \brief extract the solution blocks
     * \param[in] state: the state at the return
     * \param[out] rt: the reactions, `n d` entries
     * \param[out] wt: the modified kinematic vectors, `n d` entries
     * \param[out] s: the auxiliary variables, `n` entries
     * \param[out] du: the displacement correction: empty for the reduced
     * model, `m` entries for the extended one
     */
    virtual void extract(const mfem::Vector& state,
                         mfem::Vector& rt,
                         mfem::Vector& wt,
                         mfem::Vector& s,
                         mfem::Vector& du) const = 0;

   protected:
    /*!
     * \brief the residual of the extended model, the shared implementation
     * of the sequential and the parallel models (the structural operator
     * and its row count differing): `[A du - B_t^T rt + res; B_t du + w_t +
     * E s - wt; wt (.) rt; s - ell(wt)]` negated
     * \param[in] A: the structural tangent of the route (the free structural
     * tangent, sequential model, or the parallel reduced jacobian)
     * \param[in] B_t: the rescaled contact rows
     * \param[in] res: the structural residual without the contact loads
     * \param[in] w_t: the gap-driven kinematic term
     * \param[in] m: the number of rows of `A` (the size of `du`)
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     * \param[in] state: the state, `[du (m); rt (nd); wt (nd); s (n)]`
     * \param[out] r: the residual, of the same layout; sized by the caller
     */
    static void residualExtended(const mfem::Operator& A,
                                 const mfem::Operator& B_t,
                                 const mfem::Vector& res,
                                 const mfem::Vector& w_t,
                                 const std::size_t m,
                                 const int n,
                                 const int d,
                                 const mfem::Vector& state,
                                 mfem::Vector& r);
  };  // end of struct InteriorPointContactModel

  /*!
   * \brief the reduced model: the dense Schur complement route
   *
   * The state is `[rt (nd); wt (nd); s (n)]`: the structural degrees of
   * freedom are condensed out by the caller, which provides `W` and `q`, and
   * the linear step is the dense elimination of the reduced Jacobian of the
   * paper (equation (35)). This model validates the driver on small problems:
   * the contact constraints use the extended one.
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactReducedModel
      : public InteriorPointContactModel {
    /*!
     * \brief constructor
     * \param[in] schur_complement: the Schur complement `B_t A^-1 B_t^T`,
     * `(n d) x (n d)`
     * \param[in] gap_term: the gap-driven term, `n d` entries
     * \param[in] number_of_nodes: the number `n` of contact nodes
     * \param[in] cone_dimension: the cone dimension `d`
     * \warning the model holds its inputs by reference: they shall outlive
     * it (a temporary bound to the constructor dangles)
     */
    InteriorPointContactReducedModel(const mfem::DenseMatrix& schur_complement,
                                     const mfem::Vector& gap_term,
                                     const int number_of_nodes,
                                     const int cone_dimension)
        : W(schur_complement),
          q(gap_term),
          n(number_of_nodes),
          d(cone_dimension) {}
    //! \brief destructor
    ~InteriorPointContactReducedModel() override = default;

    [[nodiscard]] std::size_t stateSize() const noexcept override;
    void startingState(mfem::Vector& state) const override;
    void residual(const mfem::Vector& state, mfem::Vector& r) const override;
    void correctorTerm(const mfem::Vector& delta,
                       const bool include_affine,
                       const real sigma_tau,
                       mfem::Vector& rhs) const override;
    [[nodiscard]] bool linearStep(const mfem::Vector& state,
                                  const mfem::Vector& rhs,
                                  mfem::Vector& delta) const override;
    void beginIteration() const noexcept override;
    [[nodiscard]] real barrier(const real* rt, const real* wt) const override;
    void stoppingBlocks(const mfem::Vector& r,
                        real& primary,
                        real& comp,
                        real& nonsmooth,
                        real& norm2,
                        real& norm3) const override;
    [[nodiscard]] real minConeDeterminant(
        const mfem::Vector& state) const override;
    void coneBlocks(const mfem::Vector& state,
                    const real*& rt,
                    const real*& wt) const override;
    void extract(const mfem::Vector& state,
                 mfem::Vector& rt,
                 mfem::Vector& wt,
                 mfem::Vector& s,
                 mfem::Vector& du) const override;

   private:
    //! \brief the Schur complement `B_t A^-1 B_t^T`
    const mfem::DenseMatrix& W;
    //! \brief the gap-driven term `q = w_t - B_t A^-1 res`
    const mfem::Vector& q;
    //! \brief the number of contact nodes
    const int n;
    //! \brief the cone dimension
    const int d;
    //! the affine correction work vector (the corrector term is computed
    //! twice per iteration: the allocation is avoided after the first)
    mutable std::vector<real> aff;
  };  // end of struct InteriorPointContactReducedModel

  /*!
   * \brief the extended model: the sparse coupled system route
   *
   * The state is `[du (m); rt (nd); wt (nd); s (n)]`: the structural
   * degrees of freedom are kept, and the linear step is the sparse
   * factorization of the coupled system of the paper (equation (34)),
   * factorized once per iteration and shared by the affine and the corrector
   * steps. The contact rows act on the structural degrees of freedom
   * (`B_t`, the rescaled rows of the interior point contact resolution).
   * \see InteriorPointContactExtendedSystem
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactExtendedModel
      : public InteriorPointContactModel {
    /*!
     * \brief constructor
     * \param[in] free_tangent: the free structural tangent, `m x m`
     * \param[in] contact_rows: the rescaled contact rows, `(n d) x m`
     * \param[in] structural_residual: the structural residual without the
     * contact loads, `m` entries
     * \param[in] kinematic_term: the gap-driven kinematic term, `n d` entries
     * \param[in] number_of_nodes: the number `n` of contact nodes
     * \param[in] cone_dimension: the cone dimension `d`
     * \warning the model holds its inputs by reference: they shall outlive
     * it (a temporary bound to the constructor dangles)
     */
    InteriorPointContactExtendedModel(const mfem::SparseMatrix& free_tangent,
                                      const mfem::SparseMatrix& contact_rows,
                                      const mfem::Vector& structural_residual,
                                      const mfem::Vector& kinematic_term,
                                      const int number_of_nodes,
                                      const int cone_dimension)
        : A(free_tangent),
          tangent(&free_tangent),
          B_t(contact_rows),
          res(structural_residual),
          w_t(kinematic_term),
          n(number_of_nodes),
          d(cone_dimension) {}
    //! \brief destructor
    ~InteriorPointContactExtendedModel() override = default;

    [[nodiscard]] std::size_t stateSize() const noexcept override;
    void startingState(mfem::Vector& state) const override;
    void residual(const mfem::Vector& state, mfem::Vector& r) const override;
    void correctorTerm(const mfem::Vector& delta,
                       const bool include_affine,
                       const real sigma_tau,
                       mfem::Vector& rhs) const override;
    /*!
     * \brief assemble the coupled system of the paper (equation (34)): the
     * structural tangent, the contact rows and the node-local Jordan blocks
     * over the state layout `[du (m); rt (nd); wt (nd); s (n)]`
     * \param[in] A: the free structural tangent, `m x m`
     * \param[in] B_t: the rescaled contact rows, `(n d) x m`
     * \param[in] state: the state of the iteration
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     * \param[out] K: the coupled system, not finalized by this method
     * \note the parallel assembler of the extended route mirrors this
     * decomposition block by block
     */
    static void assembleCoupledSystem(const mfem::SparseMatrix& A,
                                      const mfem::SparseMatrix& B_t,
                                      const mfem::Vector& state,
                                      const int n,
                                      const int d,
                                      mfem::SparseMatrix& K);
    /*!
     * \brief add the contact-coupling and Jordan blocks to the coupled
     * system: the structural tangent block is added by the caller (in
     * parallel computations it is copied from the parallel reduced jacobian
     * instead of a local sparse matrix)
     * \param[in] B_t: the rescaled contact rows
     * \param[in] state: the state of the iteration
     * \param[in] n: the number of contact nodes
     * \param[in] d: the cone dimension
     * \param[in, out] K: the coupled system, not finalized
     */
    static void addExtendedBlocks(const mfem::SparseMatrix& B_t,
                                  const mfem::Vector& state,
                                  const int n,
                                  const int d,
                                  mfem::SparseMatrix& K);
#ifdef MFEM_USE_MPI
    /*!
     * \brief assemble the local blocks of the parallel coupled system: the
     * diagonal and off-diagonal CSR of the coupled system in the interleaved
     * ordering (see computeParallelPartition), the diagonal block carrying
     * the structural tangent (copied from the parallel reduced jacobian) and
     * the contact-coupling and Jordan blocks, the off-diagonal block carrying
     * the remote columns of the structural tangent through the column map
     * \param[in, out] ctx: execution context
     * \param[in] comm: communicator
     * \param[in] reduced: the parallel reduced jacobian (primary space)
     * \param[in] B_t: the rescaled contact rows of this process
     * \param[in] state: the state of the iteration, local layout
     * \param[in] local_primary_dofs: true dof numbers of the primary dofs of
     * this process, in local order
     * \param[in] d: the cone dimension
     * \param[out] D: the diagonal block, not finalized by this method
     * \param[out] O: the off-diagonal block, not finalized by this method
     * \param[out] cmap: the column map (sorted and unique)
     * \return false on failure (an off-diagonal column missing from the
     * column map): the message is registered in the context
     * \note the per-node contact rows make every contact coupling diagonal
     * on the owner rank (a node's dofs belong to the owner rank), so no tie
     * matrix is needed here (issue #572 applies to global rows only)
     */
    static bool assembleExtendedBlocksParallel(
        Context& ctx,
        MPI_Comm comm,
        const mfem::HypreParMatrix& reduced,
        const mfem::SparseMatrix& B_t,
        const mfem::Vector& state,
        const std::vector<int>& local_primary_dofs,
        const int d,
        mfem::SparseMatrix& D,
        mfem::SparseMatrix& O,
        std::vector<HYPRE_BigInt>& cmap);
#endif
#ifdef MFEM_USE_MPI
    /*!
     * \brief assemble the coupled system as a parallel matrix: the
     * interleaved ordering `[p0 primary dofs][p0 extended rows][p1 primary
     * dofs][p1 extended rows] ...` (see computeParallelPartition), the
     * diagonal block carrying the structural tangent (copied from the
     * parallel reduced jacobian) and the contact-coupling and Jordan blocks,
     * the off-diagonal block carrying the remote columns of the structural
     * tangent through the column map
     * \param[in, out] ctx: execution context
     * \param[in] comm: communicator
     * \param[in] reduced: the parallel reduced jacobian (primary space)
     * \param[in] B_t: the rescaled contact rows of this process
     * \param[in] state: the state of the iteration, local layout
     * \param[in] local_primary_dofs: true dof numbers of the primary dofs of
     * this process, in local order
     * \param[in] d: the cone dimension
     * \param[out] K: the parallel coupled system
     * \param[out] cmap: the column map, borrowed by K: the caller keeps it
     * alive for as long as K (the A20 pattern)
     * \return false on failure (an off-diagonal column missing from the
     * column map): the message is registered in the context
     * \note the per-node contact rows make every contact coupling diagonal
     * on the owner rank (a node's dofs belong to the owner rank), so no tie
     * matrix is needed here (issue #572 applies to global rows only)
     */
    static bool assembleCoupledSystemParallel(
        Context& ctx,
        MPI_Comm comm,
        const mfem::HypreParMatrix& reduced,
        const mfem::SparseMatrix& B_t,
        const mfem::Vector& state,
        const std::vector<int>& local_primary_dofs,
        const int d,
        std::unique_ptr<mfem::HypreParMatrix>& K,
        std::vector<HYPRE_BigInt>& cmap);
#endif
    /*!
     * \brief the interleaved partitioning of the parallel extended system
     *
     * The global row and column space is ordered as
     * `[p0 primary dofs][p0 extended rows][p1 primary dofs][p1 extended rows]
     * ...`, so that each process owns a contiguous range as required by
     * `mfem::HypreParMatrix`: `oprim[p]` is the first global primary dof of
     * process `p`, `orow[p]` the first global extended row, and `total` the
     * global size. `lookup` maps the true dof number of a primary dof to its
     * interleaved position (sorted by true dof number), for the off-diagonal
     * column map of the structural tangent.
     */
    struct ParallelPartition {
      //! \brief first global primary dof of each process, then the global size
      std::vector<std::int64_t> oprim;
      //! \brief first global extended row of each process
      std::vector<std::int64_t> orow;
      //! \brief the global size of the coupled system
      std::int64_t total = 0;
      //! \brief (true dof number, interleaved position), sorted by true dof
      std::vector<std::pair<std::int64_t, std::int64_t>> lookup;
    };
    /*!
     * \brief compute the interleaved partitioning and the column map
     * \param[in] rank: rank of the process
     * \param[in] size: number of processes
     * \param[in] local_primary: number of primary dofs of each process
     * \param[in] local_rows: number of extended rows of each process
     * (2 n d + n per process)
     * \param[in] own_pairs: (true dof number, local primary position) of the
     * primary dofs owned by this process
     * \return the partitioning and the column map: the pairs of the other
     * processes are gathered by the caller before the call
     */
    static ParallelPartition computeParallelPartition(
        const int rank,
        const int size,
        const std::vector<int>& local_primary,
        const std::vector<int>& local_rows,
        const std::vector<std::pair<int, int>>& own_pairs);
    [[nodiscard]] bool linearStep(const mfem::Vector& state,
                                  const mfem::Vector& rhs,
                                  mfem::Vector& delta) const override;
    void beginIteration() const noexcept override;
    [[nodiscard]] real barrier(const real* rt, const real* wt) const override;
    void stoppingBlocks(const mfem::Vector& r,
                        real& primary,
                        real& comp,
                        real& nonsmooth,
                        real& norm2,
                        real& norm3) const override;
    [[nodiscard]] real minConeDeterminant(
        const mfem::Vector& state) const override;
    void coneBlocks(const mfem::Vector& state,
                    const real*& rt,
                    const real*& wt) const override;
    void extract(const mfem::Vector& state,
                 mfem::Vector& rt,
                 mfem::Vector& wt,
                 mfem::Vector& s,
                 mfem::Vector& du) const override;

   protected:
    /*!
     * \brief constructor for the derived classes, which redefine `linearStep`
     * \param[in] tangent_operator: the structural tangent
     * \param[in] contact_rows: the rescaled contact rows
     * \param[in] residual: the structural residual without the contact loads
     * \param[in] kinematic_term: the gap-driven kinematic term
     * \param[in] number_of_nodes: the number of contact nodes
     * \param[in] cone_dimension: the cone dimension
     */
    InteriorPointContactExtendedModel(const mfem::Operator& tangent_operator,
                                      const mfem::SparseMatrix& contact_rows,
                                      const mfem::Vector& residual,
                                      const mfem::Vector& kinematic_term,
                                      const int number_of_nodes,
                                      const int cone_dimension)
        : A(tangent_operator),
          B_t(contact_rows),
          res(residual),
          w_t(kinematic_term),
          n(number_of_nodes),
          d(cone_dimension) {}
    //! the structural tangent
    const mfem::Operator& A;
    //! the structural tangent if it is a sparse matrix
    const mfem::SparseMatrix* const tangent = nullptr;
    //! the rescaled contact rows
    const mfem::SparseMatrix& B_t;
    //! the structural residual without the contact loads
    const mfem::Vector& res;
    //! the gap-driven kinematic term
    const mfem::Vector& w_t;
    //! the number of contact nodes
    const int n;
    //! the cone dimension
    const int d;
    //! \brief mutable state of the linear step: the factorization is
    //! rebuilt once per iteration and shared by the affine and the corrector
    //! steps (the shared-Jacobian invariant)
    mutable bool factorized = false;
    //! \brief the linear solver of the coupled system: created at the first
    //! factorization of the resolution. \warning the model holds its inputs
    //! (structural tangent, contact rows, residual, kinematic term) by
    //! reference: they shall outlive it
    mutable std::unique_ptr<mfem::Solver> ls;
    //! \brief the coupled system of the current iteration: kept alive so
    //! that the factorization of the affine step serves the corrector step
    //! (the shared-Jacobian invariant)
    mutable mfem::SparseMatrix K;
    //! the affine correction work vector (the corrector term is computed
    //! twice per iteration: the allocation is avoided after the first)
    mutable std::vector<real> aff;;
  };  // end of struct InteriorPointContactExtendedModel

}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTMODEL_HXX */