/*!
 * \file   src/InteriorPointContactResolution.cxx
 * \brief  This file implements the `InteriorPointContactResolution` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <mfem/linalg/operator.hpp>
#include <mfem/linalg/solvers.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"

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

  void InteriorPointContactResolution::mapBack(Result& result,
                                               const mfem::SparseMatrix& B_t,
                                               const int d,
                                               const real mu) {
    // the reactions carry the normal force in their scalar component and the
    // friction force divided by mu in their tangential components
    const auto n = result.driver.rt.Size() / d;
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
    // correction of the linearized problem
    result.load.SetSize(B_t.Width());
    B_t.MultTranspose(result.rt, result.load);
    result.du = result.driver.du;
  }  // end of InteriorPointContactResolution::mapBack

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
    const InteriorPointContactExtendedModel model(scaled_A, B_t, scaled_res,
                                                  w_t, n, d);
    result.driver = solveFromSeveralStartingPoints(
        ctx, model, n, d, tol, scaled_params, track, max_iter);
    scaling.unscale(result.driver);
    if (!result.driver.converged) {
      result.failure = result.driver.failure.empty()
                           ? "the driver did not converge"
                           : result.driver.failure;
      return result;
    }
    mapBack(result, B_t, d, mu);
    result.stiffness = scaling.getStiffness();
    return result;
  }  // end of InteriorPointContactResolution::solve

}  // namespace mfem_mgis