/*!
 * \file   src/InteriorPointContact.cxx
 * \brief  This file implements the `InteriorPointContact` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <tuple>
#include <vector>
#include <mfem/linalg/solvers.hpp>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"

namespace mfem_mgis {

  std::unique_ptr<mfem::Solver> makeInteriorPointContactLinearSolver() {
#ifdef MFEM_USE_SUITESPARSE
    return std::make_unique<mfem::UMFPackSolver>();
#else  /* MFEM_USE_SUITESPARSE */
    mgis::raise(
        "makeInteriorPointContactLinearSolver: the interior point resolution "
        "of the contact requires MFEM to be built with SuiteSparse in "
        "sequential computations");
#endif /* MFEM_USE_SUITESPARSE */
  }  // end of makeInteriorPointContactLinearSolver

  void InteriorPointContact::jprod(const real* x,
                                   const real* y,
                                   real* out,
                                   const int d) {
    real dot = 0.0;
    for (int k = 1; k < d; ++k) {
      dot += x[k] * y[k];
    }
    out[0] = x[0] * y[0] + dot;
    for (int k = 1; k < d; ++k) {
      out[k] = x[0] * y[k] + y[0] * x[k];
    }
  }  // end of InteriorPointContact::jprod

  real InteriorPointContact::coneDet(const real* x, const int d) {
    real norm2 = 0.0;
    for (int k = 1; k < d; ++k) {
      norm2 += x[k] * x[k];
    }
    return x[0] * x[0] - norm2;
  }  // end of InteriorPointContact::coneDet

  real InteriorPointContact::tangentialNorm(const real* wt, const int d) {
    real norm2 = 0.0;
    for (int k = 1; k < d; ++k) {
      norm2 += wt[k] * wt[k];
    }
    return std::sqrt(norm2);
  }  // end of InteriorPointContact::tangentialNorm

  bool InteriorPointContact::isConeStateFeasible(
      const real* rt, const real* wt, const real* s, const int n, const int d) {
    for (int i = 0; i != n; ++i) {
      if (s[i] <= 0.0) {
        return false;
      }
      if ((rt[i * d] <= 0.0) || (coneDet(rt + i * d, d) <= 0.0)) {
        return false;
      }
      if ((wt[i * d] <= 0.0) || (coneDet(wt + i * d, d) <= 0.0)) {
        return false;
      }
    }
    return true;
  }  // end of InteriorPointContact::isConeStateFeasible

  real InteriorPointContact::coneStepBound(const real* x,
                                           const real* dx,
                                           const real shrink,
                                           const int d) {
    // the bound is the minimum of 1 (the full step) and the bounds of the
    // components: tracked with a running minimum, no allocation in this
    // hot path (the step length is computed four times per node per
    // iteration)
    real bound = 1.0;
    // linear constraint on the normal component
    if (dx[0] < 0.0) {
      bound = std::min(bound, -shrink * x[0] / dx[0]);
    }
    // quadratic: a alpha^2 + b alpha + c >= 0
    real a = dx[0] * dx[0];
    real xdotdx = 0.0;
    for (int k = 1; k < d; ++k) {
      a -= dx[k] * dx[k];
      xdotdx += x[k] * dx[k];
    }
    const real b = 2.0 * (shrink * x[0] * dx[0] - shrink * xdotdx);
    const real c = shrink * shrink * InteriorPointContact::coneDet(x, d);
    if (a == 0.0) {
      if (b < 0.0) {
        bound = std::min(bound, -c / b);
      }
    } else {
      const real disc = b * b - 4.0 * a * c;
      if (disc >= 0.0) {
        const real sq = std::sqrt(disc);
        const real r1 = (-b - sq) / (2.0 * a);
        const real r2 = (-b + sq) / (2.0 * a);
        const real lo = std::min(r1, r2);
        const real hi = std::max(r1, r2);
        if (a > 0.0) {
          // the quadratic is non-negative outside (lo, hi): the first
          // positive root bounds the step
          if (lo > 0.0) {
            bound = std::min(bound, lo);
          } else if (hi > 0.0) {
            bound = std::min(bound, hi);
          }
        } else {
          // the quadratic is non-negative inside [lo, hi], lo < 0 < hi:
          // hi bounds the step
          if (hi > 0.0) {
            bound = std::min(bound, hi);
          }
        }
      }
    }
    return bound;
  }  // end of InteriorPointContact::coneStepBound

  real InteriorPointContact::fractionToBoundary(const real* rt,
                                                const real* wt,
                                                const real* drt,
                                                const real* dwt,
                                                const real shrink,
                                                const int n,
                                                const int d) {
    real alpha = 1.0;
    for (int i = 0; i < n; ++i) {
      alpha =
          std::min(alpha, coneStepBound(rt + i * d, drt + i * d, shrink, d));
      alpha =
          std::min(alpha, coneStepBound(wt + i * d, dwt + i * d, shrink, d));
    }
    return alpha;
  }  // end of InteriorPointContact::fractionToBoundary

  namespace {

    // Gaussian elimination with partial pivoting on the flat dim x dim
    // matrix a (eliminated in place: the caller builds the Jacobian fresh
    // for every linear step and discards it, the copy was a wasted
    // dim x dim allocation per step), right-hand side b, solution x
    bool solveDenseFlat(std::vector<real>& a,
                        std::vector<real>& b,
                        std::vector<real>& x,
                        const int dim) {
      for (int k = 0; k < dim; ++k) {
        int p = k;
        for (int i = k + 1; i < dim; ++i) {
          if (std::abs(a[i * dim + k]) > std::abs(a[p * dim + k])) {
            p = i;
          }
        }
        if (std::abs(a[p * dim + k]) < 1e-300) {
          return false;  // singular
        }
        if (p != k) {
          for (int j = k; j < dim; ++j) {
            std::swap(a[k * dim + j], a[p * dim + j]);
          }
          std::swap(b[k], b[p]);
        }
        for (int i = k + 1; i < dim; ++i) {
          const real f = a[i * dim + k] / a[k * dim + k];
          if (f == 0.0) {
            continue;
          }
          for (int j = k; j < dim; ++j) {
            a[i * dim + j] -= f * a[k * dim + j];
          }
          b[i] -= f * b[k];
        }
      }
      x.assign(dim, 0.0);
      for (int i = dim - 1; i >= 0; --i) {
        real s = b[i];
        for (int j = i + 1; j < dim; ++j) {
          s -= a[i * dim + j] * x[j];
        }
        x[i] = s / a[i * dim + i];
      }
      return true;
    }  // end of solveDenseFlat

    // the arrow matrix Arw(x) of a cone vector: x (.) y = Arw(x) y
    void fillArw(const real* x,
                 std::vector<real>& out,
                 const int dim,
                 const int row,
                 const int col,
                 const int d) {
      out[(row + 0) * dim + (col + 0)] = x[0];
      for (int k = 1; k < d; ++k) {
        out[(row + 0) * dim + (col + k)] = x[k];
        out[(row + k) * dim + (col + 0)] = x[k];
      }
      for (int k = 1; k < d; ++k) {
        out[(row + k) * dim + (col + k)] = x[0];
      }
    }  // end of fillArw

  }  // namespace

  InteriorPointContact::Result InteriorPointContact::solve(
      Context& ctx,
      const mfem::DenseMatrix& W,
      const mfem::Vector& q,
      const int n,
      const int d,
      const real tol) {
    return solve(ctx, W, q, n, d, tol, Parameters{});
  }  // end of InteriorPointContact::solve

  InteriorPointContact::Result InteriorPointContact::solve(
      Context& ctx,
      const mfem::DenseMatrix& W,
      const mfem::Vector& q,
      const int n,
      const int d,
      const real tol,
      const Parameters& p,
      const bool track,
      const std::size_t max_iter) {
    if ((n <= 0) || (d < 2) || (q.Size() != n * d) || (W.Height() != n * d) ||
        (W.Width() != n * d)) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContact::solve: the problem must have a positive "
          "number of nodes, a cone dimension of at least 2, and `q` and `W` "
          "with the sizes of the reduced system");
      Result failure;
      failure.failure = "invalid problem";
      return failure;
    }
    // the reduced route: the structural degrees of freedom are condensed
    // out (the dense Schur complement route)
    InteriorPointContactReducedModel model(W, q, n, d);
    return solve(ctx, model, n, d, tol, p, track, max_iter);
  }  // end of InteriorPointContact::solve

  InteriorPointContact::Result InteriorPointContact::solve(
      Context& ctx,
      const InteriorPointContactModel& model,
      const int n,
      const int d,
      const real tol,
      const Parameters& p,
      const bool track,
      const std::size_t max_iter) {
    Result result;
    // a zero node count is valid: a parallel process owning no local contact
    // row runs the driver with empty cone blocks, the reductions of the
    // barrier and of the stopping test keeping the control flow uniform
    // across the processes (the local fraction-to-the-boundary is then 1)
    if ((n < 0) || (d < 2)) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContact::solve: the number of nodes must not be "
          "negative and the cone dimension must be at least 2");
      result.failure = "invalid problem";
      return result;
    }
    const int nd = n * d;
    const std::size_t dim = model.stateSize();
    // the state and the working vectors: the layout is the model's
    mfem::Vector x(dim), r(dim), rhs(dim), delta(dim), xaff(dim);
    // the starting point of the paper for the cone blocks, and a null
    // displacement correction for the extended model
    model.startingState(x);
    x *= p.starting_point;
    if (n != 0) {
      const real* rt = nullptr;
      const real* wt = nullptr;
      model.coneBlocks(x, rt, wt);
      auto* const x_rt = x.GetData() + (rt - x.GetData());
      for (int i = 0; i != n; ++i) {
        for (int k = 1; k != d; ++k) {
          x_rt[i * d + k] *= p.starting_friction;
        }
      }
    }
    real gamma = p.gamma0;
    real stop = 0.0;
    for (std::size_t it = 0; it < max_iter; ++it) {
      // the factorization of the linear step is shared by the affine and
      // the corrector steps of the iteration (shared-Jacobian invariant)
      model.beginIteration();
      // the residual, negated: the right-hand side of the affine step
      model.residual(x, r);
      real primary = 0.0;
      real comp = 0.0;
      real nonsmooth = 0.0;
      real norm2 = 0.0;
      real norm3 = 0.0;
      model.stoppingBlocks(r, primary, comp, nonsmooth, norm2, norm3);
      // the maxima ignore the values which are not numbers, the sums do not:
      // these values appear if the displacements diverge, e.g. if nothing
      // balances the loads
      if (!std::isfinite(norm2 + norm3)) {
        result.iterations = it;
        result.residual = norm2 + norm3;
        result.failure = "non finite residual";
        return result;
      }
      // the stopping test (equation (38) of the paper)
      stop = std::max({primary, nonsmooth, comp / p.complementarity});
      const real* rt = nullptr;
      const real* wt = nullptr;
      model.coneBlocks(x, rt, wt);
      if (track) {
        result.trace.push_back(IterationInfo{it, model.barrier(rt, wt), stop,
                                             model.minConeDeterminant(x)});
      }
      if (stop <= tol) {
        result.converged = true;
        result.iterations = it;
        result.residual = stop;
        break;
      }
      const real tau = model.barrier(rt, wt);
      // the predictor gate (step 3 of Algorithm 1): the non-smooth residual
      // stalls against the complementarity: full centering
      real sigma = p.sigma_max;
      // norm2 and norm3 are already squared norms (the squared Jordan and
      // auxiliary residuals), so this is the paper's gate |s - ell(wt)|^2 <
      // c1 |wt o rt|^2 directly; squaring them again would threshold the
      // ratio at sqrt(c1) instead of c1 (audit v1, finding 4.1)
      if (norm3 < p.c1 * norm2) {
        // the affine scaling step (step 4)
        rhs = r;
        if (!model.linearStep(x, rhs, delta)) {
          std::ignore = ctx.registerErrorMessage(
              "InteriorPointContact::solve: the Jacobian of the affine step "
              "is singular");
          result.failure = "singular Jacobian";
          return result;
        }
        const real* drt = nullptr;
        const real* dwt = nullptr;
        model.coneBlocks(delta, drt, dwt);
        const real alpha_a = model.reduceStepLength(
            fractionToBoundary(rt, wt, drt, dwt, 1.0, n, d));
        // tau_a at the affine point
        for (std::size_t i = 0; i != dim; ++i) {
          xaff[i] = x[i] + alpha_a * delta[i];
        }
        const real* rt_a = nullptr;
        const real* wt_a = nullptr;
        model.coneBlocks(xaff, rt_a, wt_a);
        const real tau_a = model.barrier(rt_a, wt_a);
        const real beta =
            (tau > p.eta1) ? std::max(1.0, p.eta2 * alpha_a * alpha_a) : p.eta3;
        // there is no contact node on any process if tau is null
        sigma = tau > 0.0
                    ? p.sigma_max * std::min(1.0, std::pow(tau_a / tau, beta))
                    : 0.0;
      }
      // the corrector (step 10, equation (37))
      rhs = r;
      model.correctorTerm(delta, sigma < p.c2, sigma * tau, rhs);
      if (!model.linearStep(x, rhs, delta)) {
        std::ignore = ctx.registerErrorMessage(
            "InteriorPointContact::solve: the Jacobian of the corrector "
            "step is singular");
        result.failure = "singular Jacobian";
        return result;
      }
      // the fraction to the boundary (step 11)
      const real* drt = nullptr;
      const real* dwt = nullptr;
      model.coneBlocks(delta, drt, dwt);
      const real alpha = model.reduceStepLength(
          fractionToBoundary(rt, wt, drt, dwt, gamma, n, d));
      if (alpha < p.step_floor) {
        result.iterations = it;
        result.residual = stop;
        result.failure = "step length";
        return result;
      }
      gamma = p.gamma1 + alpha * p.gamma2;      // step 12
      for (std::size_t i = 0; i != dim; ++i) {  // step 13
        x[i] += alpha * delta[i];
      }
      // the linearization of `s = |wt_t|` underestimates the norm if the
      // tangential part of `wt` rotates or, in 2D, changes sign: the next
      // steps would then be stopped by the boundary of the cone. The norm is
      // assigned to `s`, and the normal part of `wt` is increased as much as
      // `s`, which leaves the kinematic equation and the cone satisfied
      auto* const x_wt = x.GetData() + (wt - x.GetData());
      auto* const x_s = x_wt + nd;
      for (int i = 0; i != n; ++i) {
        const auto norm = tangentialNorm(x_wt + i * d, d);
        x_wt[i * d] += std::max(norm - x_s[i], real{});
        x_s[i] = norm;
      }
    }
    if (!result.converged) {
      result.iterations = max_iter;
      result.residual = stop;
      result.failure = "max iterations";
    }
    model.extract(x, result.rt, result.wt, result.s, result.du);
    return result;
  }  // end of InteriorPointContact::solve

  std::size_t InteriorPointContactReducedModel::stateSize() const noexcept {
    return 2 * static_cast<std::size_t>(n) * d + n;
  }

  void InteriorPointContactReducedModel::startingState(
      mfem::Vector& state) const {
    const std::size_t nd = n * d;
    state.SetSize(stateSize());
    state = 0.0;
    for (int i = 0; i != n; ++i) {
      state[static_cast<std::size_t>(i) * d + 0] = 1.0;
      state[nd + static_cast<std::size_t>(i) * d + 0] = 1.0;
      for (int k = 1; k != d; ++k) {
        state[static_cast<std::size_t>(i) * d + k] = 0.1;
        state[nd + static_cast<std::size_t>(i) * d + k] = 0.1;
      }
      state[2 * nd + i] =
          InteriorPointContact::tangentialNorm(state.GetData() + nd + i * d, d);
    }
  }

  void InteriorPointContactReducedModel::residual(const mfem::Vector& state,
                                                  mfem::Vector& r) const {
    const std::size_t nd = n * d;
    r.SetSize(stateSize());
    for (std::size_t i = 0; i != nd; ++i) {
      real s = q[i];
      for (std::size_t j = 0; j != nd; ++j) {
        s += W(i, j) * state[j];
      }
      // E s: s injected in the normal component of wt
      if ((i % static_cast<std::size_t>(d)) == 0) {
        s += state[2 * nd + (i / static_cast<std::size_t>(d))];
      }
      r[i] = s - state[nd + i];
    }
    for (int i = 0; i != n; ++i) {
      InteriorPointContact::jprod(state.GetData() + nd + i * d,
                                  state.GetData() + i * d,
                                  r.GetData() + nd + i * d, d);
      r[2 * nd + i] = state[2 * nd + i] - InteriorPointContact::tangentialNorm(
                                              state.GetData() + nd + i * d, d);
    }
    // the residual is stored negated: the affine right-hand side
    r *= -1.0;
  }

  void InteriorPointContactReducedModel::correctorTerm(
      const mfem::Vector& delta,
      const bool include_affine,
      const real sigma_tau,
      mfem::Vector& rhs) const {
    const std::size_t nd = n * d;
    aff.resize(static_cast<std::size_t>(d));
    for (int i = 0; i != n; ++i) {
      if (include_affine) {
        // the affine correction: dwt (.) drt
        InteriorPointContact::jprod(delta.GetData() + nd + i * d,
                                    delta.GetData() + i * d, aff.data(), d);
      } else {
        std::fill(aff.begin(), aff.end(), 0.0);
      }
      for (int k = 0; k != d; ++k) {
        rhs[nd + i * d + k] =
            rhs[nd + i * d + k] - aff[k] + ((k == 0) ? sigma_tau : 0.0);
      }
    }
  }

  bool InteriorPointContactReducedModel::linearStep(const mfem::Vector& state,
                                                    const mfem::Vector& rhs,
                                                    mfem::Vector& delta) const {
    const std::size_t nd = n * d;
    const std::size_t dim = stateSize();
    // the reduced Jacobian (equation (35) of the paper, reduced)
    std::vector<real> J(dim * dim, 0.0);
    for (std::size_t i = 0; i != nd; ++i) {
      for (std::size_t j = 0; j != nd; ++j) {
        J[i * dim + j] = W(i, j);
      }
      J[i * dim + (nd + i)] = -1.0;  // -I: d R1 / d wt
      // E: column (2nd + i) has 1 at row i*d (the normal injection)
      if ((i % static_cast<std::size_t>(d)) == 0) {
        J[i * dim + (2 * nd + (i / static_cast<std::size_t>(d)))] = 1.0;
      }
    }
    for (int i = 0; i != n; ++i) {
      fillArw(state.GetData() + nd + i * d, J, static_cast<int>(dim),
              static_cast<int>(nd + i * d), static_cast<int>(i * d), d);
      fillArw(state.GetData() + i * d, J, static_cast<int>(dim),
              static_cast<int>(nd + i * d), static_cast<int>(nd + i * d), d);
      // the L block: d ell / d wt, regularized
      const real norm =
          InteriorPointContact::tangentialNorm(state.GetData() + nd + i * d, d);
      if (norm > 0.0) {
        for (int k = 1; k != d; ++k) {
          J[(2 * nd + i) * dim + (nd + i * d + k)] =
              -state[nd + i * d + k] / norm;
        }
      }
      J[(2 * nd + i) * dim + (2 * nd + i)] = 1.0;
    }
    std::vector<real> b(rhs.Size()), x(delta.Size());
    for (std::size_t i = 0; i != dim; ++i) {
      b[i] = rhs[i];
    }
    if (!solveDenseFlat(J, b, x, static_cast<int>(dim))) {
      return false;
    }
    for (std::size_t i = 0; i != dim; ++i) {
      delta[i] = x[i];
    }
    return true;
  }

  void InteriorPointContactReducedModel::beginIteration() const noexcept {}

  real InteriorPointContactReducedModel::barrier(const real* rt,
                                                 const real* wt) const {
    real tau = 0.0;
    for (int i = 0; i != n; ++i) {
      for (int k = 0; k != d; ++k) {
        tau += rt[i * d + k] * wt[i * d + k];
      }
    }
    return tau / n;
  }

  void InteriorPointContactReducedModel::stoppingBlocks(const mfem::Vector& r,
                                                        real& primary,
                                                        real& comp,
                                                        real& nonsmooth,
                                                        real& norm2,
                                                        real& norm3) const {
    const std::size_t nd = n * d;
    primary = 0.0;
    comp = 0.0;
    nonsmooth = 0.0;
    norm2 = 0.0;
    norm3 = 0.0;
    for (std::size_t i = 0; i != nd; ++i) {
      primary = std::max(primary, std::abs(r[i]));
    }
    for (int i = 0; i != n; ++i) {
      real norm2_i = 0.0;
      for (int k = 0; k != d; ++k) {
        const real v = r[nd + i * d + k];
        norm2_i += v * v;
      }
      // the predictor gate norm: the Jordan block
      norm2 += norm2_i;
      comp = std::max(comp, std::sqrt(norm2_i));
      nonsmooth = std::max(nonsmooth, std::abs(r[2 * nd + i]));
      norm3 += r[2 * nd + i] * r[2 * nd + i];
    }
  }

  real InteriorPointContactReducedModel::minConeDeterminant(
      const mfem::Vector& state) const {
    const std::size_t nd = n * d;
    real min_det = std::numeric_limits<real>::max();
    for (int i = 0; i != n; ++i) {
      min_det = std::min(
          min_det, InteriorPointContact::coneDet(state.GetData() + i * d, d));
      min_det = std::min(min_det, InteriorPointContact::coneDet(
                                      state.GetData() + nd + i * d, d));
    }
    return min_det;
  }

  void InteriorPointContactReducedModel::coneBlocks(const mfem::Vector& state,
                                                    const real*& rt,
                                                    const real*& wt) const {
    rt = state.GetData();
    wt = state.GetData() + n * d;
  }

  void InteriorPointContactReducedModel::extract(const mfem::Vector& state,
                                                 mfem::Vector& rt,
                                                 mfem::Vector& wt,
                                                 mfem::Vector& s,
                                                 mfem::Vector& du) const {
    const std::size_t nd = n * d;
    rt.SetSize(nd);
    wt.SetSize(nd);
    s.SetSize(n);
    du.SetSize(0);
    for (std::size_t i = 0; i != nd; ++i) {
      rt[i] = state[i];
      wt[i] = state[nd + i];
    }
    for (int i = 0; i != n; ++i) {
      s[i] = state[2 * nd + i];
    }
  }

  std::size_t InteriorPointContactExtendedModel::stateSize() const noexcept {
    return A.Width() + 2 * static_cast<std::size_t>(n) * d + n;
  }

  void InteriorPointContactExtendedModel::startingState(
      mfem::Vector& state) const {
    const std::size_t nd = n * d;
    const std::size_t m = A.Width();
    state.SetSize(stateSize());
    state = 0.0;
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
    // the displacement correction is null: the one in balance with the initial
    // reactions is not defined if only the contact holds the structure
  }

  void InteriorPointContactModel::residualExtended(const mfem::Operator& A,
                                                   const mfem::Operator& B_t,
                                                   const mfem::Vector& res,
                                                   const mfem::Vector& w_t,
                                                   const std::size_t m,
                                                   const int n,
                                                   const int d,
                                                   const mfem::Vector& state,
                                                   mfem::Vector& r) {
    const std::size_t nd = n * d;
    // `r` is sized by the callers (the state size of the route)
    mfem::Vector du(state.GetData(), m);
    mfem::Vector rt(state.GetData() + m, nd);
    mfem::Vector wt(state.GetData() + m + nd, nd);
    mfem::Vector s(state.GetData() + m + 2 * nd, n);
    // the equilibrium block: A du - B_t^T rt + res
    mfem::Vector t1(m), t2(m);
    A.Mult(du, t1);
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
  }  // end of InteriorPointContactModel::residualExtended

  void InteriorPointContactExtendedModel::residual(const mfem::Vector& state,
                                                   mfem::Vector& r) const {
    // the shared implementation of the seam (code hygiene audit C.1): the
    // sequential model passes its structural tangent
    r.SetSize(stateSize());
    InteriorPointContactModel::residualExtended(
        A, B_t, res, w_t, static_cast<std::size_t>(A.Width()), n, d, state, r);
  }

  void InteriorPointContactExtendedModel::correctorTerm(
      const mfem::Vector& delta,
      const bool include_affine,
      const real sigma_tau,
      mfem::Vector& rhs) const {
    const std::size_t nd = n * d;
    const std::size_t m = A.Width();
    aff.resize(static_cast<std::size_t>(d));
    for (int i = 0; i != n; ++i) {
      if (include_affine) {
        // the affine correction: dwt (.) drt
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

  void InteriorPointContactExtendedModel::addExtendedBlocks(
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& state,
      const int n,
      const int d,
      mfem::SparseMatrix& K) {
    const std::size_t nd = n * d;
    const std::size_t m = B_t.Width();
    // -B_t^T in the equilibrium block and B_t in the kinematic block
    for (std::size_t j = 0; j != nd; ++j) {
      for (int e = 0; e != B_t.RowSize(j); ++e) {
        const int col = B_t.GetRowColumns(j)[e];
        const real val = B_t.GetRowEntries(j)[e];
        K.Add(col, m + j, -val);
        K.Add(m + j, col, val);
      }
    }
    // -I on the kinematic columns and E on the auxiliary columns
    for (std::size_t i = 0; i != nd; ++i) {
      K.Add(m + i, m + nd + i, -1.0);
      if ((i % static_cast<std::size_t>(d)) == 0) {
        K.Add(m + i, m + 2 * nd + (i / static_cast<std::size_t>(d)), 1.0);
      }
    }
    // the Jordan blocks (arrow matrices of wt and rt) and the L block
    std::vector<real> arw(static_cast<std::size_t>(d) * d, 0.0);
    for (int i = 0; i != n; ++i) {
      fillArw(state.GetData() + m + nd + i * d, arw, d, 0, 0, d);
      for (int a = 0; a != d; ++a) {
        for (int b = 0; b != d; ++b) {
          if (arw[a * d + b] != 0.0) {
            K.Add(m + nd + i * d + a, m + i * d + b, arw[a * d + b]);
          }
        }
      }
      std::fill(arw.begin(), arw.end(), 0.0);
      fillArw(state.GetData() + m + i * d, arw, d, 0, 0, d);
      for (int a = 0; a != d; ++a) {
        for (int b = 0; b != d; ++b) {
          if (arw[a * d + b] != 0.0) {
            K.Add(m + nd + i * d + a, m + nd + i * d + b, arw[a * d + b]);
          }
        }
      }
      const real norm = InteriorPointContact::tangentialNorm(
          state.GetData() + m + nd + i * d, d);
      if (norm > 0.0) {
        for (int k = 1; k != d; ++k) {
          K.Add(m + 2 * nd + i, m + nd + i * d + k,
                -state[m + nd + i * d + k] / norm);
        }
      }
      K.Add(m + 2 * nd + i, m + 2 * nd + i, 1.0);
    }
  }  // end of InteriorPointContactExtendedModel::addExtendedBlocks

  void InteriorPointContactExtendedModel::assembleCoupledSystem(
      const mfem::SparseMatrix& A,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& state,
      const int n,
      const int d,
      mfem::SparseMatrix& K) {
    const std::size_t dim = A.Width() + 2 * static_cast<std::size_t>(n) * d + n;
    // the coupled system of the paper (equation (34)): the structural
    // tangent and the contact rows keep their sparsity
    K = mfem::SparseMatrix(dim, dim);
    for (std::size_t i = 0; i != A.Height(); ++i) {
      for (int e = 0; e != A.RowSize(i); ++e) {
        K.Add(i, A.GetRowColumns(i)[e], A.GetRowEntries(i)[e]);
      }
    }
    addExtendedBlocks(B_t, state, n, d, K);
    K.Finalize();
  }  // end of InteriorPointContactExtendedModel::assembleCoupledSystem

  bool InteriorPointContactExtendedModel::linearStep(
      const mfem::Vector& state,
      const mfem::Vector& rhs,
      mfem::Vector& delta) const {
    // the factorization is shared by the affine and the corrector steps of
    // the iteration (shared-Jacobian invariant): `beginIteration` resets it
    if (!factorized) {
      assembleCoupledSystem(*(this->tangent), B_t, state, n, d, K);
      if (!ls) {
        ls = makeInteriorPointContactLinearSolver();
      }
      ls->SetOperator(K);
      factorized = true;
    }
    ls->Mult(rhs, delta);
    // UMFPack does not report a singular factorization: a singular coupled
    // Jacobian surfaces as a non-finite correction. Detect it so the
    // interface contract (false on a singular Jacobian) is reachable on the
    // extended route too (audit v1, finding 1.2)
    for (int i = 0; i != delta.Size(); ++i) {
      if (!std::isfinite(delta[i])) {
        return false;
      }
    }
    return true;
  }  // end of InteriorPointContactExtendedModel::linearStep

#ifdef MFEM_USE_MPI
  bool InteriorPointContactExtendedModel::assembleExtendedBlocksParallel(
      Context& ctx,
      MPI_Comm comm,
      const mfem::HypreParMatrix& reduced,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& state,
      const std::vector<int>& local_primary_dofs,
      const int d,
      mfem::SparseMatrix& D,
      mfem::SparseMatrix& O,
      std::vector<HYPRE_BigInt>& cmap) {
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    const int m = reduced.NumRows();
    const int nd = B_t.Height();
    const int n = nd / d;
    const int L = 2 * nd + n;
    // the local sizes of the partitioning
    std::vector<int> mc(size, 0);
    std::vector<int> Lc(size, 0);
    MPI_Allgather(&m, 1, mfem_mgis::mpi_type<int>, mc.data(), 1,
                  mfem_mgis::mpi_type<int>, comm);
    MPI_Allgather(&L, 1, mfem_mgis::mpi_type<int>, Lc.data(), 1,
                  mfem_mgis::mpi_type<int>, comm);
    // the (true dof, local position) pairs of the local primary dofs: the
    // counts are gathered first (Allgatherv needs the receive counts of
    // every process)
    const int my_count = static_cast<int>(local_primary_dofs.size());
    std::vector<int> counts(size, 0);
    MPI_Allgather(&my_count, 1, mfem_mgis::mpi_type<int>, counts.data(), 1,
                  mfem_mgis::mpi_type<int>, comm);
    std::vector<int> disp(size + 1, 0);
    for (int p = 0; p != size; ++p) {
      disp[p + 1] = disp[p] + counts[p];
    }
    std::vector<int> allg(disp[size], 0);
    MPI_Allgatherv(local_primary_dofs.data(),
                   static_cast<int>(local_primary_dofs.size()),
                   mfem_mgis::mpi_type<int>, allg.data(), counts.data(),
                   disp.data(), mfem_mgis::mpi_type<int>, comm);
    const auto part = computeParallelPartition(rank, size, mc, Lc, {});
    // the column map: (true dof, interleaved position), sorted. The local
    // primary dofs are numbered in the local true dof numbering, while the
    // off-diagonal columns of the reduced jacobian are numbered in the
    // global true dof numbering (the convention of the enforcement, see
    // assembleCoupledSystemParallel): the local numbers are shifted by the
    // global offset of the process, the cumulative count of the columns of
    // the reduced jacobian. The shift is the true dof offset of the
    // enforcement when the primary space spans the true space, which the
    // scope 2 resolution requires (the reduced jacobian acts on the primary
    // displacements)
    std::vector<std::int64_t> col_offset(size + 1, 0);
    for (int p = 0; p != size; ++p) {
      col_offset[p + 1] = col_offset[p] + static_cast<std::int64_t>(mc[p]);
    }
    std::vector<std::pair<std::int64_t, std::int64_t>> map;
    map.reserve(disp[size]);
    for (int r = 0; r != size; ++r) {
      for (int k = disp[r]; k != disp[r + 1]; ++k) {
        map.push_back(
            {col_offset[r] + static_cast<std::int64_t>(allg[k]),
             static_cast<std::int64_t>(part.oprim[r]) + (k - disp[r])});
      }
    }
    std::sort(map.begin(), map.end());
    const auto lookup =
        [&map](const HYPRE_BigInt g) -> std::optional<HYPRE_BigInt> {
      const auto it =
          std::lower_bound(map.begin(), map.end(),
                           std::pair<std::int64_t, std::int64_t>{
                               g, std::numeric_limits<std::int64_t>::min()});
      if ((it != map.end()) && (it->first == g)) {
        return static_cast<HYPRE_BigInt>(it->second);
      }
      return std::nullopt;
    };
    // the diagonal block: the structural tangent (copied from the parallel
    // reduced jacobian) and the contact-coupling and Jordan blocks
    D = mfem::SparseMatrix(m + L, m + L);
    reduced.HostRead();
    // mfem exposes the hypre parcsr matrix through an implicit conversion
    hypre_ParCSRMatrix* pc = reduced;
    auto* dcsr = hypre_ParCSRMatrixDiag(pc);
    for (int i = 0; i != m; ++i) {
      for (int k = dcsr->i[i]; k != dcsr->i[i + 1]; ++k) {
        D.Add(i, dcsr->j[k], dcsr->data[k]);
      }
    }
    addExtendedBlocks(B_t, state, n, d, D);
    D.Finalize();
    // the off-diagonal block: the remote columns of the structural tangent,
    // through the column map
    auto* ocsr = hypre_ParCSRMatrixOffd(pc);
    HYPRE_BigInt* ocolmap = hypre_ParCSRMatrixColMapOffd(pc);
    std::vector<HYPRE_BigInt> cmap_values;
    std::vector<std::tuple<int, int, HYPRE_BigInt>> oentries;
    for (int i = 0; i != m; ++i) {
      for (int k = ocsr->i[i]; k != ocsr->i[i + 1]; ++k) {
        const HYPRE_BigInt g = ocolmap[ocsr->j[k]];
        const auto pos = lookup(g);
        if (!pos) {
          std::ignore = ctx.registerErrorMessage(
              "InteriorPointContactExtendedModel::"
              "assembleExtendedBlocksParallel: "
              "an off-diagonal column of the reduced jacobian is missing "
              "from the column map");
          return false;
        }
        oentries.push_back({i, k, *pos});
        cmap_values.push_back(*pos);
      }
    }
    std::sort(cmap_values.begin(), cmap_values.end());
    cmap_values.erase(std::unique(cmap_values.begin(), cmap_values.end()),
                      cmap_values.end());
    O = mfem::SparseMatrix(m + L, static_cast<int>(cmap_values.size()));
    for (const auto& [i, k, pos] : oentries) {
      const auto it =
          std::lower_bound(cmap_values.begin(), cmap_values.end(), pos);
      O.Add(i, static_cast<int>(it - cmap_values.begin()), ocsr->data[k]);
    }
    O.Finalize();
    cmap = std::move(cmap_values);
    return true;
  }  // end of InteriorPointContactExtendedModel::assembleExtendedBlocksParallel

  bool InteriorPointContactExtendedModel::assembleCoupledSystemParallel(
      Context& ctx,
      MPI_Comm comm,
      const mfem::HypreParMatrix& reduced,
      const mfem::SparseMatrix& B_t,
      const mfem::Vector& state,
      const std::vector<int>& local_primary_dofs,
      const int d,
      std::unique_ptr<mfem::HypreParMatrix>& K,
      std::vector<HYPRE_BigInt>& cmap) {
    // the local blocks: the diagonal and off-diagonal CSR of the coupled
    // system in the interleaved ordering, then the parallel matrix wrapping
    // them (the column map is borrowed by the matrix: the caller keeps it
    // alive, the A20 pattern)
    mfem::SparseMatrix D;
    mfem::SparseMatrix O;
    // the previous operator borrows the column map: it is destroyed before
    // the map is replaced, see the A20 audit finding
    K.reset();
    if (!assembleExtendedBlocksParallel(ctx, comm, reduced, B_t, state,
                                        local_primary_dofs, d, D, O, cmap)) {
      return false;
    }
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    std::vector<int> mc(size, 0);
    std::vector<int> Lc(size, 0);
    const int m_loc = reduced.NumRows();
    const int nd_loc = B_t.Height();
    MPI_Allgather(&m_loc, 1, mfem_mgis::mpi_type<int>, mc.data(), 1,
                  mfem_mgis::mpi_type<int>, comm);
    MPI_Allgather(&nd_loc, 1, mfem_mgis::mpi_type<int>, Lc.data(), 1,
                  mfem_mgis::mpi_type<int>, comm);
    for (auto& v : Lc) {
      v = 2 * v + v / d;
    }
    const auto part = computeParallelPartition(rank, size, mc, Lc, {});
    // the local rows are the contiguous interleaved range
    // [oprim[rank], oprim[rank] + mc[rank] + Lc[rank]): the primary dofs
    // first, then the extended rows (orow[rank] is the first extended row,
    // not the first owned row)
    HYPRE_BigInt my_part[2] = {
        static_cast<HYPRE_BigInt>(part.oprim[rank]),
        static_cast<HYPRE_BigInt>(part.oprim[rank] + mc[rank] + Lc[rank])};
    auto* D_ptr = new mfem::SparseMatrix(std::move(D));
    auto* O_ptr = new mfem::SparseMatrix(std::move(O));
    K.reset(new mfem::HypreParMatrix(comm, part.total, part.total, my_part,
                                     my_part, D_ptr, O_ptr, cmap.data(), true));
    return true;
  }  // end of InteriorPointContactExtendedModel::assembleCoupledSystemParallel

#endif /* MFEM_USE_MPI */

  InteriorPointContactExtendedModel::ParallelPartition
  InteriorPointContactExtendedModel::computeParallelPartition(
      const int rank,
      const int size,
      const std::vector<int>& local_primary,
      const std::vector<int>& local_rows,
      const std::vector<std::pair<int, int>>& own_pairs) {
    ParallelPartition partition;
    partition.oprim.resize(size + 1, 0);
    partition.orow.resize(size + 1, 0);
    for (int p = 0; p != size; ++p) {
      partition.oprim[p + 1] =
          partition.oprim[p] + local_primary[p] + local_rows[p];
    }
    for (int p = 0; p != size; ++p) {
      partition.orow[p] = partition.oprim[p] + local_primary[p];
    }
    partition.total = partition.oprim[size];
    partition.lookup.reserve(own_pairs.size());
    for (const auto& [g, pos] : own_pairs) {
      partition.lookup.push_back(
          {static_cast<std::int64_t>(g),
           static_cast<std::int64_t>(partition.oprim[rank] + pos)});
    }
    std::sort(partition.lookup.begin(), partition.lookup.end());
    return partition;
  }  // end of InteriorPointContactExtendedModel::computeParallelPartition

  void InteriorPointContactExtendedModel::beginIteration() const noexcept {
    factorized = false;
  }

  real InteriorPointContactExtendedModel::barrier(const real* rt,
                                                  const real* wt) const {
    real tau = 0.0;
    for (int i = 0; i != n; ++i) {
      for (int k = 0; k != d; ++k) {
        tau += rt[i * d + k] * wt[i * d + k];
      }
    }
    return tau / n;
  }

  void InteriorPointContactExtendedModel::stoppingBlocks(const mfem::Vector& r,
                                                         real& primary,
                                                         real& comp,
                                                         real& nonsmooth,
                                                         real& norm2,
                                                         real& norm3) const {
    const std::size_t nd = n * d;
    const std::size_t m = A.Width();
    primary = 0.0;
    comp = 0.0;
    nonsmooth = 0.0;
    norm2 = 0.0;
    norm3 = 0.0;
    // the primary block: the structural equilibrium (rows 0..m-1) and the
    // contact kinematics (rows m..m+nd-1) -- the paper's stopping test
    // (equation (38)) takes the max over all four residual blocks; the
    // kinematic rows were omitted from the norm (audit v1, finding 2.3)
    for (std::size_t i = 0; i != m + nd; ++i) {
      primary = std::max(primary, std::abs(r[i]));
    }
    for (int i = 0; i != n; ++i) {
      real norm2_i = 0.0;
      for (int k = 0; k != d; ++k) {
        const real v = r[m + nd + i * d + k];
        norm2_i += v * v;
      }
      // the predictor gate norm: the Jordan block
      norm2 += norm2_i;
      comp = std::max(comp, std::sqrt(norm2_i));
      nonsmooth = std::max(nonsmooth, std::abs(r[m + 2 * nd + i]));
      norm3 += r[m + 2 * nd + i] * r[m + 2 * nd + i];
    }
  }

  real InteriorPointContactExtendedModel::minConeDeterminant(
      const mfem::Vector& state) const {
    const std::size_t nd = n * d;
    const std::size_t m = A.Width();
    real min_det = std::numeric_limits<real>::max();
    for (int i = 0; i != n; ++i) {
      min_det = std::min(min_det, InteriorPointContact::coneDet(
                                      state.GetData() + m + i * d, d));
      min_det = std::min(min_det, InteriorPointContact::coneDet(
                                      state.GetData() + m + nd + i * d, d));
    }
    return min_det;
  }

  void InteriorPointContactExtendedModel::coneBlocks(const mfem::Vector& state,
                                                     const real*& rt,
                                                     const real*& wt) const {
    rt = state.GetData() + A.Width();
    wt = rt + n * d;
  }

  void InteriorPointContactExtendedModel::extract(const mfem::Vector& state,
                                                  mfem::Vector& rt,
                                                  mfem::Vector& wt,
                                                  mfem::Vector& s,
                                                  mfem::Vector& du) const {
    const std::size_t nd = n * d;
    const std::size_t m = A.Width();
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