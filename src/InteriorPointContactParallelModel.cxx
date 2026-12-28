/*!
 * \file   src/InteriorPointContactParallelModel.cxx
 * \brief  This file implements the parallel model of the extended route
 * \author Thomas Helfer
 * \date   28/12/2026
 */

// the mfem config chain defines MFEM_USE_MPI: the includes must precede the
// guard below
#include <mpi.h>
#include <mfem/linalg/hypre.hpp>
#include <algorithm>
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx"
#include "MFEMMGIS/MPI.hxx"

#ifdef MFEM_USE_MPI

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
    // the free displacement correction at the starting point:
    // du = A^-1 (B_t^T rt - res)
    mfem::Vector tmp(m);
    B_t.MultTranspose(mfem::Vector(state.GetData() + m, nd), tmp);
    tmp -= res;
    ls.SetOperator(reduced);
    mfem::Vector du(state.GetData(), m);
    ls.Mult(tmp, du);
  }

  void InteriorPointContactParallelModel::residual(const mfem::Vector& state,
                                                   mfem::Vector& r) const {
    const std::size_t m = reduced.NumRows();
    const std::size_t nd = n * d;
    r.SetSize(stateSize());
    mfem::Vector du(state.GetData(), m);
    mfem::Vector rt(state.GetData() + m, nd);
    mfem::Vector wt(state.GetData() + m + nd, nd);
    mfem::Vector s(state.GetData() + m + 2 * nd, n);
    // the equilibrium block: A du - B_t^T rt + res
    mfem::Vector t1(m), t2(m);
    reduced.Mult(du, t1);
    B_t.MultTranspose(rt, t2);
    t1 -= t2;
    t1 += res;
    for (std::size_t i = 0; i != m; ++i) {
      r[i] = -t1[i];
    }
    // the kinematic block: B_t du + w_t + E s - wt
    mfem::Vector t3(nd);
    B_t.Mult(du, t3);
    t3 += w_t;
    for (int i = 0; i != n; ++i) {
      t3[static_cast<std::size_t>(i) * d + 0] += s[i];
    }
    t3 -= wt;
    for (std::size_t i = 0; i != nd; ++i) {
      r[m + i] = -t3[i];
    }
    // the Jordan and auxiliary blocks
    for (int i = 0; i != n; ++i) {
      InteriorPointContact::jprod(wt.GetData() + i * d, rt.GetData() + i * d,
                                  r.GetData() + m + nd + i * d, d);
      r[m + 2 * nd + i] = -(
          s[i] - InteriorPointContact::tangentialNorm(wt.GetData() + i * d, d));
    }
    for (int i = 0; i != n; ++i) {
      for (int k = 0; k != d; ++k) {
        r[m + nd + i * d + k] = -r[m + nd + i * d + k];
      }
    }
  }

  void InteriorPointContactParallelModel::correctorTerm(
      const mfem::Vector& delta,
      const bool include_affine,
      const real sigma_tau,
      mfem::Vector& rhs) const {
    const std::size_t nd = n * d;
    const std::size_t m = reduced.NumRows();
    std::vector<real> aff(static_cast<std::size_t>(d));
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
    // (shared-Jacobian invariant, ipm-soccp-spec.md section 9.6)
    if (!factorized) {
      if (!InteriorPointContactExtendedModel::assembleCoupledSystemParallel(
              ctx, comm, reduced, B_t, state, local_primary_dofs, d, K, cmap)) {
        return false;
      }
      ls.SetOperator(*K);
      factorized = true;
    }
    ls.Mult(rhs, delta);
    return true;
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
    return tau / n_global;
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
    for (std::size_t i = 0; i != m; ++i) {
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