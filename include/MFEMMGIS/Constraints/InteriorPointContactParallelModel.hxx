/*!
 * \file   include/MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx
 * \brief  This file declares the parallel model of the extended route
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTPARALLELMODEL_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTPARALLELMODEL_HXX

#include <memory>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactModel.hxx"

// the previous headers include the configuration of mfem, which defines
// MFEM_USE_MPI
#ifdef MFEM_USE_MPI
#include <mpi.h>
#include <mfem/linalg/hypre.hpp>

namespace mfem_mgis {

  /*!
   * \brief the extended model of the parallel computations
   *
   * The same linear model as `InteriorPointContactExtendedModel` (the
   * coupled system of the paper, equation (34), one factorization per
   * Mehrotra iteration shared by the affine and the corrector steps),
   * assembled in parallel: the local state is `[du (m_loc); rt (nd_loc);
   * wt (nd_loc); s (n_loc)]` over the interleaved ordering of
   * `computeParallelPartition`, the coupled system is the parallel matrix
   * built by `assembleCoupledSystemParallel`, and the stopping test and the
   * barrier reduce over the processes (the collectives are called
   * uniformly: the driver drives every process with the same control
   * flow).
   * \warning the inputs are held by reference: they shall outlive the model
   */
  struct MFEM_MGIS_EXPORT InteriorPointContactParallelModel
      : public InteriorPointContactModel {
    /*!
     * \brief constructor
     * \param[in] ctx: execution context
     * \param[in] comm: communicator
     * \param[in] reduced: the parallel reduced jacobian (primary space)
     * \param[in] B_t: the rescaled contact rows of this process
     * \param[in] res: the structural residual without the contact loads,
     * local primary part
     * \param[in] w_t: the gap-driven kinematic term, local entries
     * \param[in] local_primary_dofs: true dof numbers of the primary dofs of
     * this process, in local order
     * \param[in] n: the number of contact nodes of this process
     * \param[in] d: the cone dimension
     * \param[in] ls: the linear solver of the coupled system
     */
    InteriorPointContactParallelModel(
        Context& ctx,
        MPI_Comm comm,
        const mfem::HypreParMatrix& reduced,
        const mfem::SparseMatrix& B_t,
        const mfem::Vector& res,
        const mfem::Vector& w_t,
        const std::vector<int>& local_primary_dofs,
        const int n,
        const int d,
        mfem::Solver& ls);
    //! \brief destructor
    ~InteriorPointContactParallelModel() override = default;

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
    [[nodiscard]] real reduceStepLength(const real alpha) const override;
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
    //! \brief execution context (error registration of the assembly)
    Context& ctx;
    //! \brief communicator
    MPI_Comm comm;
    //! \brief the parallel reduced jacobian
    const mfem::HypreParMatrix& reduced;
    //! \brief the rescaled contact rows of this process
    const mfem::SparseMatrix& B_t;
    //! \brief the structural residual without the contact loads
    const mfem::Vector& res;
    //! \brief the gap-driven kinematic term
    const mfem::Vector& w_t;
    //! \brief true dof numbers of the local primary dofs
    const std::vector<int>& local_primary_dofs;
    //! \brief number of contact nodes of this process
    const int n;
    //! \brief cone dimension
    const int d;
    //! \brief the linear solver of the coupled system
    mfem::Solver& ls;
    //! \brief the global number of contact nodes (barrier normalisation)
    int n_global;
    //! \brief the column map, borrowed by K (the A20 pattern): it is
    //! declared before K so that K is destroyed first
    mutable std::vector<HYPRE_BigInt> cmap;
    //! \brief the parallel coupled system, assembled once per iteration
    mutable std::unique_ptr<mfem::HypreParMatrix> K;
    //! the affine correction work vector (the corrector term is computed
    //! twice per iteration: the allocation is avoided after the first)
    mutable std::vector<real> aff;
    //! \brief the factorization of the current iteration is valid
    mutable bool factorized = false;
  };  // end of struct InteriorPointContactParallelModel

}  // namespace mfem_mgis

#endif /* MFEM_USE_MPI */
#endif /* LIB_MFEM_MGIS_CONSTRAINTS_INTERIORPOINTCONTACTPARALLELMODEL_HXX */
