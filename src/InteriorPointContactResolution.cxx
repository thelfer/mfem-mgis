/*!
 * \file   src/InteriorPointContactResolution.cxx
 * \brief  This file implements the `InteriorPointContactResolution` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <mfem/config/config.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <mfem/linalg/operator.hpp>
#include <mfem/linalg/solvers.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/linalg/hypre.hpp>
#include <mpi.h>
#ifdef MFEM_USE_MUMPS
#include <mfem/linalg/mumps.hpp>
#endif
#endif /* MFEM_USE_MPI */
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactCondensedModel.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#ifdef MFEM_USE_MPI
#include "MFEMMGIS/Constraints/InteriorPointContactParallelModel.hxx"
#endif

namespace mfem_mgis {

  InteriorPointContactScaling::InteriorPointContactScaling(
      const mfem::Vector& diagonal,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& res,
      const mfem::Vector& w_t,
      const int d,
      const std::function<real(const real)>& maximum)
      : factors(diagonal.Size()) {
    auto k = real{};
    for (int i = 0; i != B_t.NumNonZeroElems(); ++i) {
      k = std::max(k, std::abs(diagonal[B_t.GetJ()[i]]));
    }
    k = maximum(k);
    // the diagonal is null if the structure has no stiffness
    this->stiffness = k > 0 ? k : real{1};
    auto residual_length = real{};
    for (int i = 0; i != diagonal.Size(); ++i) {
      const auto ki = std::max(this->stiffness, std::abs(diagonal[i]));
      this->factors[i] = std::sqrt(this->stiffness / ki);
      residual_length = std::max(residual_length, std::abs(res[i]) / ki);
    }
    auto penetration = real{};
    auto gap = real{};
    auto slip = real{};
    for (int i = 0; i != w_t.Size(); i += d) {
      penetration = std::max(penetration, -w_t[i]);
      gap = std::max(gap, w_t[i]);
      slip = std::max(
          slip, InteriorPointContact::tangentialNorm(w_t.GetData() + i, d));
    }
    const auto l =
        maximum(std::max({residual_length, penetration, slip, gap / real{10}}));
    // the solution is null if the structure is not loaded
    this->length = l > 0 ? l : real{1};
    // the contact forces balance the residual, or the forces created by the
    // correction of the penetrations, which are smaller than the product of the
    // characteristic stiffness and of the penetrations
    const auto r = std::clamp(
        maximum(std::max(residual_length, penetration / 100)) / this->length,
        real{1e-8}, real{1});
    // the terms of the products of a node which slides are of the order of `r`:
    // the lower bound, proportional to `r`, keeps the tolerance above their
    // round-off errors and below the one of
    // `RigidBodyUnilateralContact::areInteriorPointContactLawsSatisfied`
    this->complementarity = r * std::max(r, real{1e-4});
  }  // end of InteriorPointContactScaling::InteriorPointContactScaling

  real InteriorPointContactScaling::getStiffness() const noexcept {
    return this->stiffness;
  }  // end of InteriorPointContactScaling::getStiffness

  const mfem::Vector& InteriorPointContactScaling::getFactors() const noexcept {
    return this->factors;
  }  // end of InteriorPointContactScaling::getFactors

  real InteriorPointContactScaling::getComplementarity() const noexcept {
    return this->complementarity;
  }  // end of InteriorPointContactScaling::getComplementarity

  void InteriorPointContactScaling::scale(mfem::Vector& res,
                                          mfem::Vector& w_t) const {
    res *= this->factors;
    res /= this->stiffness * this->length;
    w_t /= this->length;
  }  // end of InteriorPointContactScaling::scale

  void InteriorPointContactScaling::unscale(
      InteriorPointContact::Result& result) const {
    // the displacement correction is empty if the driver failed
    if (result.du.Size() == this->factors.Size()) {
      result.du *= this->factors;
      result.du *= this->length;
    }
    result.rt *= this->stiffness * this->length;
    result.wt *= this->length;
    result.s *= this->length;
  }  // end of InteriorPointContactScaling::unscale

  InteriorPointContact::Result
  InteriorPointContactResolution::solveFromSeveralStartingPoints(
      Context& ctx,
      const InteriorPointContactModel& model,
      const int n,
      const int d,
      const real tol,
      const InteriorPointContact::Parameters& params,
      const bool track,
      const std::size_t max_iter) {
    auto result = InteriorPointContact::Result{};
    // factors applied to the starting point and to the tangential parts of its
    // reactions
    constexpr auto factors = std::array<std::array<real, 2>, 6>{
        {{1, 1}, {10, 1}, {1, -1}, {0.1, 1}, {100, 1}, {10, -1}}};
    for (const auto& [point, friction] : factors) {
      auto p = params;
      p.starting_point *= point;
      p.starting_friction *= friction;
      result = InteriorPointContact::solve(ctx, model, n, d, tol, p, track,
                                           max_iter / factors.size());
      if (result.converged) {
        break;
      }
    }
    return result;
  }  // end of InteriorPointContactResolution::solveFromSeveralStartingPoints

#ifdef MFEM_USE_MPI
  bool InteriorPointContactResolution::solveCondensedProblem(
      [[maybe_unused]] Context& ctx,
      [[maybe_unused]] const mfem::HypreParMatrix& A,
      [[maybe_unused]] const mfem::SparseMatrix& B_t,
      [[maybe_unused]] const mfem::Vector& res,
      [[maybe_unused]] const mfem::Vector& w_t,
      [[maybe_unused]] const int d,
      [[maybe_unused]] const real tol,
      [[maybe_unused]] const InteriorPointContact::Parameters& params,
      [[maybe_unused]] const bool track,
      [[maybe_unused]] const std::size_t max_iter,
      [[maybe_unused]] InteriorPointContact::Result& result) {
#if defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE)
    const auto comm = A.GetComm();
    // degrees of freedom of the contact nodes, and their positions in the
    // condensed problem
    auto positions = std::vector<int>(A.NumRows(), -1);
    auto contact_dofs = std::vector<int>{};
    for (int i = 0; i != B_t.NumNonZeroElems(); ++i) {
      const auto dof = B_t.GetJ()[i];
      if (positions[dof] == -1) {
        positions[dof] = static_cast<int>(contact_dofs.size());
        contact_dofs.push_back(dof);
      }
    }
    InteriorPointContactCondensation condensation(A, contact_dofs);
    if (!condensation.isValid()) {
      return false;
    }
    auto forces = res;
    forces.Neg();
    auto condensed_res = condensation.condense(forces);
    condensed_res.Neg();
    if (!condensation.isValid()) {
      return false;
    }
    // contact rows of all the processes
    auto offset = int{};
    const auto number_of_contact_dofs = static_cast<int>(contact_dofs.size());
    MPI_Exscan(&number_of_contact_dofs, &offset, 1, MPI_INT, MPI_SUM, comm);
    auto local_sizes = std::vector<int>(B_t.Height());
    auto local_columns = std::vector<int>(B_t.NumNonZeroElems());
    for (int i = 0; i != B_t.Height(); ++i) {
      local_sizes[i] = B_t.RowSize(i);
    }
    for (int i = 0; i != B_t.NumNonZeroElems(); ++i) {
      local_columns[i] = offset + positions[B_t.GetJ()[i]];
    }
    const auto sizes = gatherOnFirstProcess(comm, local_sizes);
    const auto columns = gatherOnFirstProcess(comm, local_columns);
    const auto values = gatherOnFirstProcess(
        comm, std::vector<real>(B_t.GetData(),
                                B_t.GetData() + B_t.NumNonZeroElems()));
    auto kinematics =
        gatherOnFirstProcess(comm, std::vector<real>(w_t.begin(), w_t.end()));
    if (getMPIRank(comm) == 0) {
      const auto& S = condensation.getSchurComplement();
      const auto n = static_cast<int>(sizes.size()) / d;
      mfem::SparseMatrix rows(n * d, S.Height());
      auto position = std::size_t{};
      for (int i = 0; i != n * d; ++i) {
        for (int j = 0; j != sizes[i]; ++j, ++position) {
          rows.Add(i, columns[position], values[position]);
        }
      }
      rows.Finalize();
      const mfem::Vector condensed_w_t(kinematics.data(), n * d);
      const InteriorPointContactCondensedModel model(S, rows, condensed_res,
                                                     condensed_w_t, n, d);
      result = solveFromSeveralStartingPoints(ctx, model, n, d, tol, params,
                                              track, max_iter);
    }
    auto status = std::array<int, 2>{static_cast<int>(result.converged),
                                     static_cast<int>(result.iterations)};
    MPI_Bcast(status.data(), 2, MPI_INT, 0, comm);
    result.converged = status[0] != 0;
    result.iterations = static_cast<std::size_t>(status[1]);
    if (!result.converged) {
      return false;
    }
    result.du = condensation.expand(result.du);
    const auto distribute = [&comm](mfem::Vector& v, const int size) {
      auto local_values = mfem::Vector(size);
      scatterFromFirstProcess(comm, v.GetData(), local_values.GetData(), size);
      v = local_values;
    };
    distribute(result.rt, B_t.Height());
    distribute(result.wt, B_t.Height());
    distribute(result.s, B_t.Height() / d);
    return condensation.isValid();
#else  /* defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE) */
    return false;
#endif /* defined(MFEM_USE_MUMPS) && !defined(MFEM_USE_SINGLE) */
  }  // end of InteriorPointContactResolution::solveCondensedProblem
#endif /* MFEM_USE_MPI */

  void InteriorPointContactResolution::mapBack(Result& result,
                                               const mfem::SparseMatrix& B_t,
                                               const int d,
                                               const std::vector<real>& mus) {
    // the reactions carry the normal force in their scalar component and the
    // friction force divided by mu in their tangential components
    const auto n = result.driver.rt.Size() / d;
    result.rt = result.driver.rt;
    result.P.SetSize(n);
    result.T.SetSize(n * (d - 1));
    for (int i = 0; i != n; ++i) {
      result.P[i] = result.rt[i * d + 0];
      for (int j = 1; j != d; ++j) {
        result.T[i * (d - 1) + (j - 1)] = mus[i] * result.rt[i * d + j];
      }
    }
    // the contact action of the body on the structure and the displacement
    // correction of the linearized problem
    result.load.SetSize(B_t.Width());
    B_t.MultTranspose(result.rt, result.load);
    result.du = result.driver.du;
  }  // end of InteriorPointContactResolution::mapBack

  void InteriorPointContactResolution::mapBack(Result& result,
                                               const mfem::SparseMatrix& B_t,
                                               const int d,
                                               const real mu) {
    mapBack(result, B_t, d, std::vector<real>(result.driver.rt.Size() / d, mu));
  }  // end of InteriorPointContactResolution::mapBack

  namespace {

    /*!
     * \brief sequential route of the merged resolution: the rows are built,
     * the problem is put in its dimensionless form, the condensed problem is
     * tried when MPI is initialized and the extended coupled system resolves
     * it otherwise
     */
    InteriorPointContactResolution::Result solveSequential(
        Context& ctx,
        mfem::Solver& ls,
        const mfem::SparseMatrix& A,
        const mfem::Vector& res,
        const int d,
        const real tol,
        const InteriorPointContactCandidates& candidates,
        const InteriorPointContact::Parameters& params,
        const bool track,
        const std::size_t max_iter) {
      InteriorPointContactResolution::Result result;
      const auto N = A.Height();
      const auto n = static_cast<int>(candidates.normals.size());
      if ((N <= 0) || (A.Width() != N) || (res.Size() != N) || (d <= 0) ||
          (static_cast<int>(candidates.node_dofs.size()) != n) ||
          (static_cast<int>(candidates.gaps.size()) != n) ||
          (static_cast<int>(candidates.slips.size()) != n) ||
          (static_cast<int>(candidates.mus.size()) != n)) {
        std::ignore = ctx.registerErrorMessage(
            "InteriorPointContactResolution::solve: the sizes of A, res and "
            "the candidate arrays are inconsistent");
        result.failure = "invalid problem";
        return result;
      }
      if (n == 0) {
        // no contact row: the resolution reduces to the free equilibrium
        // correction du = -A^-1 res
        ls.SetOperator(A);
        result.load.SetSize(N);
        result.load = 0.0;
        result.du.SetSize(N);
        mfem::Vector rhs(N);
        rhs = res;
        rhs *= -1.0;
        ls.Mult(rhs, result.du);
        result.driver.converged = true;
        return result;
      }
      // the rescaled rows and the gap-driven kinematic term
      const auto nd = n * d;
      mfem::SparseMatrix B_t(nd, N);
      mfem::Vector w_t(nd);
      if (!RigidBodyUnilateralContact::buildInteriorPointContactRows(
              ctx, d, candidates.mus, candidates.normals, candidates.node_dofs,
              B_t, candidates.gaps, candidates.slips, w_t)) {
        result.failure = "invalid rows";
        return result;
      }
      // the rows are accumulated with Add: they must be finalized before the
      // model and the mapping back read them
      B_t.Finalize();
      // the dimensionless problem
      mfem::Vector diagonal;
      A.GetDiag(diagonal);
      const auto scaling =
          InteriorPointContactScaling(diagonal, B_t, res, w_t, d);
      auto scaled_A = A;
      scaled_A.ScaleRows(scaling.getFactors());
      scaled_A.ScaleColumns(scaling.getFactors());
      scaled_A *= 1 / scaling.getStiffness();
      auto scaled_res = res;
      scaling.scale(scaled_res, w_t);
      auto scaled_params = params;
      scaled_params.complementarity *= scaling.getComplementarity();
      auto is_solved = false;
#ifdef MFEM_USE_MPI
      // `MPI` is not required by the sequential computations
      auto is_mpi_initialized = int{};
      MPI_Initialized(&is_mpi_initialized);
      if (is_mpi_initialized != 0) {
        auto row_starts = std::array<HYPRE_BigInt, 2>{0, N};
        const mfem::HypreParMatrix parallel_A(MPI_COMM_SELF, N,
                                              row_starts.data(), &scaled_A);
        is_solved = InteriorPointContactResolution::solveCondensedProblem(
            ctx, parallel_A, B_t, scaled_res, w_t, d, tol, scaled_params, track,
            max_iter, result.driver);
      }
#endif /* MFEM_USE_MPI */
      if (!is_solved) {
        const InteriorPointContactExtendedModel model(scaled_A, B_t, scaled_res,
                                                      w_t, n, d);
        result.driver =
            InteriorPointContactResolution::solveFromSeveralStartingPoints(
                ctx, model, n, d, tol, scaled_params, track, max_iter);
      }
      scaling.unscale(result.driver);
      if (!result.driver.converged) {
        result.failure = result.driver.failure.empty()
                             ? "the driver did not converge"
                             : result.driver.failure;
        return result;
      }
      InteriorPointContactResolution::mapBack(result, B_t, d, candidates.mus);
      result.stiffness = scaling.getStiffness();
      return result;
    }  // end of solveSequential

#ifdef MFEM_USE_MPI
    /*!
     * \brief parallel route of the merged resolution: the coupled system is
     * assembled in the interleaved ordering, the condensation of the structure
     * on the contact nodes is the default route and the coupled system
     * factorized by MUMPS resolves it otherwise. Every rank participates,
     * whether or not it owns contact rows: the collectives of the driver must
     * stay uniform across the processes
     */
    InteriorPointContactResolution::Result solveParallel(
        Context& ctx,
        [[maybe_unused]] mfem::Solver& ls,
        const mfem::HypreParMatrix& A,
        const mfem::Vector& res_primary,
        const std::vector<int>& primary_dofs,
        const int d,
        const real tol,
        const InteriorPointContactCandidates& candidates,
        const InteriorPointContact::Parameters& params,
        const bool track,
        const std::size_t max_iter) {
      InteriorPointContactResolution::Result result;
      const auto n_loc = static_cast<int>(candidates.normals.size());
      // the builder and the driver accept an empty contact row set: an early
      // return here would deadlock the other ranks
      mfem::SparseMatrix B_t(n_loc * d, A.NumCols());
      mfem::Vector w_t(n_loc * d);
      const auto valid_rows =
          RigidBodyUnilateralContact::buildInteriorPointContactRows(
              ctx, d, candidates.mus, candidates.normals, candidates.node_dofs,
              B_t, candidates.gaps, candidates.slips, w_t);
      if (!isTrueOnAllProcesses(A.GetComm(), valid_rows)) {
        std::ignore = ctx.registerErrorMessage(
            "InteriorPointContactResolution::solve: invalid contact rows");
        result.failure = "invalid rows";
        return result;
      }
      B_t.Finalize();
      // the dimensionless problem, as in the sequential computations
      mfem::Vector diagonal;
      A.GetDiag(diagonal);
      const auto scaling = InteriorPointContactScaling(
          diagonal, B_t, res_primary, w_t, d,
          [comm = A.GetComm()](const real v) {
            auto maximum = v;
            MPI_Allreduce(MPI_IN_PLACE, &maximum, 1, mfem_mgis::mpi_type<real>,
                          MPI_MAX, comm);
            return maximum;
          });
      mfem::SparseMatrix factors(scaling.getFactors());
      const mfem::HypreParMatrix parallel_factors(
          A.GetComm(), A.GetGlobalNumCols(),
          const_cast<HYPRE_BigInt*>(A.GetColStarts()), &factors);
      const auto scaled_A = std::unique_ptr<mfem::HypreParMatrix>(
          mfem::RAP(&A, &parallel_factors));
      *scaled_A *= 1 / scaling.getStiffness();
      auto scaled_res = res_primary;
      scaling.scale(scaled_res, w_t);
      auto scaled_params = params;
      scaled_params.complementarity = scaling.getComplementarity();
      // the resolution of the condensed problem is the default one
      if (!InteriorPointContactResolution::solveCondensedProblem(
              ctx, *scaled_A, B_t, scaled_res, w_t, d, tol, scaled_params,
              track, max_iter, result.driver)) {
#ifdef MFEM_USE_MUMPS
        // the coupled system is factorized by MUMPS (the parallel direct
        // solver): the iterative solver of the problem is not robust on the
        // ill-conditioned saddle systems of the interior point iterations, and
        // the sequential route factorizes its system with a direct solver as
        // well (UMFPack)
        mfem::MUMPSSolver coupled_ls(A.GetComm());
        const InteriorPointContactParallelModel model(
            ctx, A.GetComm(), *scaled_A, B_t, scaled_res, w_t, primary_dofs,
            n_loc, d, coupled_ls);
#else
        const InteriorPointContactParallelModel model(
            ctx, A.GetComm(), *scaled_A, B_t, scaled_res, w_t, primary_dofs,
            n_loc, d, ls);
#endif
        result.driver =
            InteriorPointContactResolution::solveFromSeveralStartingPoints(
                ctx, model, n_loc, d, tol, scaled_params, track, max_iter);
      }
      if (!result.driver.converged) {
        result.failure = result.driver.failure.empty()
                             ? "the driver did not converge"
                             : result.driver.failure;
        return result;
      }
      scaling.unscale(result.driver);
      InteriorPointContactResolution::mapBack(result, B_t, d, candidates.mus);
      result.stiffness = scaling.getStiffness();
      return result;
    }  // end of solveParallel
#endif /* MFEM_USE_MPI */

  }  // namespace

  InteriorPointContactResolution::Result InteriorPointContactResolution::solve(
      Context& ctx,
      mfem::Solver& ls,
      const mfem::Operator& A,
      const mfem::Vector& res_primary,
      const std::vector<int>& primary_dofs,
      const int d,
      const real tol,
      const InteriorPointContactCandidates& candidates,
      const InteriorPointContact::Parameters& params,
      const bool track,
      const std::size_t max_iter) {
#ifdef MFEM_USE_MPI
    const auto* A_par = dynamic_cast<const mfem::HypreParMatrix*>(&A);
#endif
    const auto* A_sp = dynamic_cast<const mfem::SparseMatrix*>(&A);
    if ((A_sp == nullptr)
#ifdef MFEM_USE_MPI
        && (A_par == nullptr)
#endif
    ) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContactResolution::solve: the jacobian must be a "
          "sparse or a hypre parallel matrix");
      Result failure;
      failure.failure = "invalid jacobian";
      return failure;
    }
#ifdef MFEM_USE_MPI
    if (A_par != nullptr) {
      return solveParallel(ctx, ls, *A_par, res_primary, primary_dofs, d, tol,
                           candidates, params, track, max_iter);
    }
#endif
    return solveSequential(ctx, ls, *A_sp, res_primary, d, tol, candidates,
                           params, track, max_iter);
  }  // end of InteriorPointContactResolution::solve

  InteriorPointContactResolution::Result InteriorPointContactResolution::solve(
      Context& ctx,
      mfem::Solver& ls,
      const mfem::SparseMatrix& A,
      const mfem::Vector& res,
      const int d,
      const real mu,
      const std::vector<mfem::Vector>& normals,
      const std::vector<std::vector<int>>& node_dofs,
      const std::vector<real>& gaps,
      const std::vector<mfem::Vector>& slips,
      const real tol,
      const InteriorPointContact::Parameters& params,
      const bool track,
      const std::size_t max_iter) {
    InteriorPointContactCandidates candidates;
    candidates.normals = normals;
    candidates.node_dofs = node_dofs;
    candidates.gaps = gaps;
    candidates.slips = slips;
    candidates.mus.assign(normals.size(), mu);
    return solveSequential(ctx, ls, A, res, d, tol, candidates, params, track,
                           max_iter);
  }  // end of InteriorPointContactResolution::solve

}  // namespace mfem_mgis