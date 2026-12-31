/*!
 * \file   src/InteriorPointContactParallelModel.cxx
 * \brief  This file implements the parallel model of the extended route
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

// this header defines MFEM_USE_MPI
#include <mfem/config/config.hpp>

#ifdef MFEM_USE_MPI

#include <mpi.h>
#include <mfem/linalg/hypre.hpp>
#include <algorithm>
#include <cmath>
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx"
#include "MFEMMGIS/MPI.hxx"

namespace mfem_mgis {

  InteriorPointContactParallelModel::InteriorPointContactParallelModel(
      Context& ctx,
      MPI_Comm comm,
      const mfem::HypreParMatrix& reduced,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& res,
      const mfem::Vector& w_t,
      const std::vector<int>& local_primary_dofs,
      const int n,
      const int d,
      mfem::Solver& ls)
      : ctx(ctx),
        comm(comm),
        reduced(reduced),
        B_t(B_t),
        res(res),
        w_t(w_t),
        local_primary_dofs(local_primary_dofs),
        n(n),
        d(d),
        ls(ls) {
    // the global number of contact nodes: the barrier normalisation
    int ng = 0;
    int nn = n;
    MPI_Allreduce(&nn, &ng, 1, mfem_mgis::mpi_type<int>, MPI_SUM, comm);
    n_global = ng;
  }  // end of InteriorPointContactParallelModel

  std::size_t InteriorPointContactParallelModel::stateSize() const noexcept {
    const std::size_t m = reduced.NumRows();
    return m + 2 * static_cast<std::size_t>(n) * d + n;
  }

  void InteriorPointContactParallelModel::startingState(
      mfem::Vector& state) const {
    const std::size_t m = reduced.NumRows();
    const std::size_t nd = n * d;
    state.SetSize(stateSize());
    state = 0.0;
    // the paper's dimensionless point for the cone blocks; the displacement
    // correction starts at zero
    for (int i = 0; i != n; ++i) {
      state[m + static_cast<std::size_t>(i) * d + 0] = 1.0;
      state[m + nd + static_cast<std::size_t>(i) * d + 0] = 1.0;
      for (int k = 1; k != d; ++k) {
        state[m + static_cast<std::size_t>(i) * d + k] = 0.1;
        state[m + nd + static_cast<std::size_t>(i) * d + k] = 0.1;
      }
      state[m + 2 * nd + i] = InteriorPointContact::tangentialNorm(
          state.GetData() + m + nd + i * d, d);
    }
    // the displacement correction is null, see
    // `InteriorPointContactExtendedModel::startingState`
  }

  void InteriorPointContactParallelModel::residual(const mfem::Vector& state,
                                                   mfem::Vector& r) const {
    // the shared implementation of the seam (code hygiene audit C.1): the
    // parallel model passes its reduced jacobian and its local row count
    r.SetSize(stateSize());
    InteriorPointContactModel::residualExtended(
        reduced, B_t, res, w_t, static_cast<std::size_t>(reduced.NumRows()), n,
        d, state, r);
  }

  void InteriorPointContactParallelModel::correctorTerm(
      const mfem::Vector& delta,
      const bool include_affine,
      const real sigma_tau,
      mfem::Vector& rhs) const {
    const std::size_t nd = n * d;
    const std::size_t m = reduced.NumRows();
    aff.resize(static_cast<std::size_t>(d));
    for (int i = 0; i != n; ++i) {
      if (include_affine) {
        InteriorPointContact::jprod(delta.GetData() + m + nd + i * d,
                                    delta.GetData() + m + i * d, aff.data(), d);
      } else {
        std::fill(aff.begin(), aff.end(), 0.0);
      }
      for (int k = 0; k != d; ++k) {
        rhs[m + nd + i * d + k] =
            rhs[m + nd + i * d + k] - aff[k] + ((k == 0) ? sigma_tau : 0.0);
      }
    }
  }

  bool InteriorPointContactParallelModel::linearStep(
      const mfem::Vector& state,
      const mfem::Vector& rhs,
      mfem::Vector& delta) const {
    // the coupled system is assembled once per iteration and the
    // factorization is shared by the affine and the corrector steps
    // (shared-Jacobian invariant)
    if (!factorized) {
      if (!InteriorPointContactExtendedModel::assembleCoupledSystemParallel(
              ctx, comm, reduced, B_t, state, local_primary_dofs, d, K, cmap)) {
        return false;
      }
      ls.SetOperator(*K);
      factorized = true;
    }
    ls.Mult(rhs, delta);
    // a singular coupled jacobian surfaces as a non-finite correction, as in
    // the sequential model. The status must be the same on all the processes
    auto finite = true;
    for (int i = 0; i != delta.Size(); ++i) {
      finite = finite && std::isfinite(delta[i]);
    }
    return !isTrueOnAnyProcess(comm, !finite);
  }

  void InteriorPointContactParallelModel::beginIteration() const noexcept {
    factorized = false;
  }

  real InteriorPointContactParallelModel::barrier(const real* rt,
                                                  const real* wt) const {
    real local = 0.0;
    for (int i = 0; i != n; ++i) {
      for (int k = 0; k != d; ++k) {
        local += rt[i * d + k] * wt[i * d + k];
      }
    }
    real tau = 0.0;
    MPI_Allreduce(&local, &tau, 1, mfem_mgis::mpi_type<real>, MPI_SUM, comm);
    return n_global == 0 ? real{} : tau / n_global;
  }

  real InteriorPointContactParallelModel::reduceStepLength(
      const real alpha) const {
    auto smallest = alpha;
    MPI_Allreduce(MPI_IN_PLACE, &smallest, 1, mfem_mgis::mpi_type<real>,
                  MPI_MIN, comm);
    return smallest;
  }

  void InteriorPointContactParallelModel::stoppingBlocks(const mfem::Vector& r,
                                                         real& primary,
                                                         real& comp,
                                                         real& nonsmooth,
                                                         real& norm2,
                                                         real& norm3) const {
    const std::size_t m = reduced.NumRows();
    const std::size_t nd = n * d;
    real local_max[3] = {0.0, 0.0, 0.0};
    real local_sum[2] = {0.0, 0.0};
    // the equilibrium and the kinematic blocks, as in the sequential model
    for (std::size_t i = 0; i != m + nd; ++i) {
      local_max[0] = std::max(local_max[0], std::abs(r[i]));
    }
    for (int i = 0; i != n; ++i) {
      real norm2_i = 0.0;
      for (int k = 0; k != d; ++k) {
        const real v = r[m + nd + i * d + k];
        norm2_i += v * v;
      }
      local_max[1] = std::max(local_max[1], std::sqrt(norm2_i));
      local_sum[0] += norm2_i;
      local_max[2] = std::max(local_max[2], std::abs(r[m + 2 * nd + i]));
      local_sum[1] += r[m + 2 * nd + i] * r[m + 2 * nd + i];
    }
    real global_max[3] = {0.0, 0.0, 0.0};
    real global_sum[2] = {0.0, 0.0};
    MPI_Allreduce(local_max, global_max, 3, mfem_mgis::mpi_type<real>, MPI_MAX,
                  comm);
    MPI_Allreduce(local_sum, global_sum, 2, mfem_mgis::mpi_type<real>, MPI_SUM,
                  comm);
    primary = global_max[0];
    comp = global_max[1];
    nonsmooth = global_max[2];
    norm2 = global_sum[0];
    norm3 = global_sum[1];
  }

  real InteriorPointContactParallelModel::minConeDeterminant(
      const mfem::Vector& state) const {
    // local diagnostic of the iteration trace: the trace is per process
    const std::size_t m = reduced.NumRows();
    const std::size_t nd = n * d;
    real min_det = std::numeric_limits<real>::max();
    for (int i = 0; i != n; ++i) {
      min_det = std::min(min_det, InteriorPointContact::coneDet(
                                      state.GetData() + m + i * d, d));
      min_det = std::min(min_det, InteriorPointContact::coneDet(
                                      state.GetData() + m + nd + i * d, d));
    }
    return min_det;
  }

  void InteriorPointContactParallelModel::coneBlocks(const mfem::Vector& state,
                                                     const real*& rt,
                                                     const real*& wt) const {
    rt = state.GetData() + reduced.NumRows();
    wt = rt + n * d;
  }

  void InteriorPointContactParallelModel::extract(const mfem::Vector& state,
                                                  mfem::Vector& rt,
                                                  mfem::Vector& wt,
                                                  mfem::Vector& s,
                                                  mfem::Vector& du) const {
    const std::size_t m = reduced.NumRows();
    const std::size_t nd = n * d;
    du.SetSize(m);
    rt.SetSize(nd);
    wt.SetSize(nd);
    s.SetSize(n);
    for (std::size_t i = 0; i != m; ++i) {
      du[i] = state[i];
    }
    for (std::size_t i = 0; i != nd; ++i) {
      rt[i] = state[m + i];
      wt[i] = state[m + nd + i];
    }
    for (int i = 0; i != n; ++i) {
      s[i] = state[m + 2 * nd + i];
    }
  }

}  // namespace mfem_mgis

#endif /* MFEM_USE_MPI */