/*!
 * \file   src/InteriorPointContactResolution.cxx
 * \brief  This file implements the `InteriorPointContactResolution` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <string>
#include <vector>
#include <mfem/linalg/operator.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/ContactSchurReduction.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"

namespace mfem_mgis {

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
      const std::size_t max_iter,
      const Route route) {
    Result result;
    const auto N = A.Height();
    const auto n = static_cast<int>(normals.size());
    if ((N <= 0) || (A.Width() != N) || (res.Size() != N) || (d <= 0) ||
        (static_cast<int>(node_dofs.size()) != n) ||
        (static_cast<int>(gaps.size()) != n) ||
        (static_cast<int>(slips.size()) != n)) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContactResolution::solve: the sizes of A, res, "
          "normals, node_dofs, gaps and slips are inconsistent");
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
            ctx, d, mu, normals, node_dofs, B_t, gaps, slips, w_t)) {
      result.failure = "invalid rows";
      return result;
    }
    // the rows are accumulated with Add: they must be finalized before the
    // condensation reads them (GetRowColumns) and the mapping back
    B_t.Finalize();
    // the linear route: the reduced condensation (the dense Schur
    // complement, the validation route) or the extended sparse coupled
    // system (the scalable route): the iteration is the same Mehrotra
    // skeleton, the linear algebra is the model's
    if (route == Route::extended) {
      const InteriorPointContactExtendedModel model(A, B_t, res, w_t, n, d);
      result.driver = InteriorPointContact::solve(ctx, model, n, d, tol, params,
                                                  track, max_iter);
    } else {
      // the condensation factorizes the structural tangent once and reuses
      // the factorization for every right-hand side
      const auto reduced =
          ContactSchurReduction::reduce(ctx, ls, A, B_t, res, w_t);
      if (!reduced.failure.empty()) {
        result.failure = reduced.failure;
        return result;
      }
      result.driver = InteriorPointContact::solve(
          ctx, reduced.W, reduced.q, n, d, tol, params, track, max_iter);
    }
    if (!result.driver.converged) {
      result.failure = result.driver.failure.empty()
                           ? "the driver did not converge"
                           : result.driver.failure;
      return result;
    }
    // the mapping back: the reactions carry the normal force in their
    // scalar component (unchanged by the P_mu rescaling) and the friction
    // force divided by mu in their tangential components
    result.rt = result.driver.rt;
    result.P.SetSize(n);
    result.T.SetSize(n * (d - 1));
    for (int i = 0; i != n; ++i) {
      result.P[i] = result.rt[i * d + 0];
      for (int j = 1; j != d; ++j) {
        result.T[i * (d - 1) + (j - 1)] = mu * result.rt[i * d + j];
      }
    }
    // the contact action of the body on the structure and the displacement
    // correction of the linearized problem: the extended route carries the
    // correction in the driver result, the reduced route recovers it from
    // the factorization of the condensation (the solver must not be
    // re-factorized here)
    result.load.SetSize(N);
    B_t.MultTranspose(result.rt, result.load);
    if (route == Route::extended) {
      result.du = result.driver.du;
    } else {
      mfem::Vector du_rhs(N);
      du_rhs = result.load;
      du_rhs -= res;
      result.du.SetSize(N);
      ls.Mult(du_rhs, result.du);
    }
    return result;
  }  // end of InteriorPointContactResolution::solve

}  // namespace mfem_mgis