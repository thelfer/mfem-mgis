/*!
 * \file   src/InteriorPointContact.cxx
 * \brief  This file implements the `InteriorPointContact` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"

namespace mfem_mgis {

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

  real InteriorPointContact::coneStepBound(const real* x,
                                           const real* dx,
                                           const real shrink,
                                           const int d) {
    std::vector<real> bounds{1.0};
    // linear constraint on the normal component
    if (dx[0] < 0.0) {
      bounds.push_back(-shrink * x[0] / dx[0]);
    }
    // quadratic: a alpha^2 + b alpha + c >= 0
    real a = dx[0] * dx[0];
    real xdotdx = 0.0;
    for (int k = 1; k < d; ++k) {
      a -= dx[k] * dx[k];
      xdotdx += x[k] * dx[k];
    }
    const real b = 2.0 * (shrink * x[0] * dx[0] - shrink * xdotdx);
    const real c = shrink * shrink * coneDet(x, d);
    if (a == 0.0) {
      if (b < 0.0) {
        bounds.push_back(-c / b);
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
            bounds.push_back(lo);
          } else if (hi > 0.0) {
            bounds.push_back(hi);
          }
        } else {
          // the quadratic is non-negative inside [lo, hi], lo < 0 < hi:
          // hi bounds the step
          if (hi > 0.0) {
            bounds.push_back(hi);
          }
        }
      }
    }
    return *std::min_element(bounds.begin(), bounds.end());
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
    // matrix a (copied: the caller's matrix is preserved, as in
    // np.linalg.solve: the affine and the corrector steps share the same
    // Jacobian), right-hand side b, solution x
    bool solveDenseFlat(const std::vector<real>& a_in,
                        std::vector<real>& b,
                        std::vector<real>& x,
                        const int dim) {
      std::vector<real> a = a_in;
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
    Result result;
    if ((n <= 0) || (d < 2)) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContact::solve: the problem must have a positive "
          "number of nodes and a cone dimension of at least 2");
      result.failure = "invalid problem";
      return result;
    }
    const int nd = n * d;
    if ((q.Size() != nd) || (W.Height() != nd) || (W.Width() != nd)) {
      std::ignore = ctx.registerErrorMessage(
          "InteriorPointContact::solve: q and W must have the sizes of the "
          "reduced system");
      result.failure = "invalid problem";
      return result;
    }
    const int dim = 2 * nd + n;
    // the state x = [rt (nd); wt (nd); s (n)] and the paper's starting
    // point: rt_i = wt_i = (1.0, 0.1, ..., 0.1), s_i = ell(wt)_i
    std::vector<real> x(dim, 0.0);
    for (int i = 0; i < n; ++i) {
      x[i * d + 0] = 1.0;
      x[nd + i * d + 0] = 1.0;
      for (int k = 1; k < d; ++k) {
        x[i * d + k] = 0.1;
        x[nd + i * d + k] = 0.1;
      }
      x[2 * nd + i] = tangentialNorm(x.data() + nd + i * d, d);
    }
    // the working vectors
    std::vector<real> r1(nd), r2(nd), r3(n), rhs(dim), delta(dim);
    std::vector<real> J(static_cast<std::size_t>(dim) * dim, 0.0);
    // the affine correction of the corrector right-hand side: reset at
    // every iteration (hoisted out of the loop: the allocation was pure
    // overhead), filled only when the affine step is accepted
    std::vector<real> aff(nd, 0.0);
    real gamma = p.gamma0;
    real stop = 0.0;
    for (std::size_t it = 0; it < max_iter; ++it) {
      std::fill(aff.begin(), aff.end(), 0.0);
      // the residual blocks (the SoccpSystem of the prototype)
      for (int i = 0; i < nd; ++i) {
        real s = q[i];
        for (int j = 0; j < nd; ++j) {
          s += W(i, j) * x[j];
        }
        // E s: s injected in the normal component of wt
        if ((i % d) == 0) {
          s += x[2 * nd + (i / d)];
        }
        r1[i] = s - x[nd + i];
      }
      for (int i = 0; i < n; ++i) {
        jprod(x.data() + nd + i * d, x.data() + i * d, r2.data() + i * d, d);
        r3[i] = x[2 * nd + i] - tangentialNorm(x.data() + nd + i * d, d);
      }
      // the stopping test (equation (38) of the paper)
      real comp = 0.0;
      for (int i = 0; i < n; ++i) {
        real norm2 = 0.0;
        for (int k = 0; k < d; ++k) {
          norm2 += r2[i * d + k] * r2[i * d + k];
        }
        comp = std::max(comp, std::sqrt(norm2));
      }
      real max1 = 0.0;
      for (int i = 0; i < nd; ++i) {
        max1 = std::max(max1, std::abs(r1[i]));
      }
      real max3 = 0.0;
      for (int i = 0; i < n; ++i) {
        max3 = std::max(max3, std::abs(r3[i]));
      }
      stop = std::max({max1, max3, comp});
      if (track) {
        real tau_cur = 0.0;
        for (int i = 0; i < nd; ++i) {
          tau_cur += x[nd + i] * x[i];
        }
        real min_det = std::numeric_limits<real>::max();
        for (int i = 0; i < n; ++i) {
          min_det = std::min(min_det, coneDet(x.data() + i * d, d));
          min_det = std::min(min_det, coneDet(x.data() + nd + i * d, d));
        }
        result.trace.push_back(IterationInfo{it, tau_cur / n, stop, min_det});
      }
      if (stop <= tol) {
        result.converged = true;
        result.iterations = it;
        result.residual = stop;
        break;
      }
      real tau = 0.0;
      for (int i = 0; i < nd; ++i) {
        tau += x[nd + i] * x[i];
      }
      tau /= n;
      // the Jacobian (equation (35) of the paper, reduced)
      std::fill(J.begin(), J.end(), 0.0);
      for (int i = 0; i < nd; ++i) {
        for (int j = 0; j < nd; ++j) {
          J[i * dim + j] = W(i, j);
        }
        J[i * dim + (nd + i)] = -1.0;  // -I: d R1 / d wt
        // E: column (2nd + i) has 1 at row i*d (the normal injection)
        if ((i % d) == 0) {
          J[i * dim + (2 * nd + (i / d))] = 1.0;
        }
      }
      for (int i = 0; i < n; ++i) {
        fillArw(x.data() + nd + i * d, J, dim, nd + i * d, i * d, d);
        fillArw(x.data() + i * d, J, dim, nd + i * d, nd + i * d, d);
        // the L block: d ell / d wt, regularized
        const real norm = tangentialNorm(x.data() + nd + i * d, d);
        if (norm > 0.0) {
          for (int k = 1; k < d; ++k) {
            J[(2 * nd + i) * dim + (nd + i * d + k)] =
                -x[nd + i * d + k] / norm;
          }
        }
        J[(2 * nd + i) * dim + (2 * nd + i)] = 1.0;
      }
      // the predictor gate (step 3 of Algorithm 1): the non-smooth
      // residual stalls against the complementarity: full centering
      real norm2 = 0.0;
      real norm3 = 0.0;
      for (int i = 0; i < nd; ++i) {
        norm2 += r2[i] * r2[i];
      }
      for (int i = 0; i < n; ++i) {
        norm3 += r3[i] * r3[i];
      }
      real sigma = 0.998;
      if (norm3 * norm3 < p.c1 * norm2 * norm2) {
        // the affine scaling step (step 4)
        std::copy(r1.begin(), r1.end(), rhs.begin());
        for (int i = 0; i < nd; ++i) {
          rhs[nd + i] = r2[i];
        }
        for (int i = 0; i < n; ++i) {
          rhs[2 * nd + i] = r3[i];
        }
        std::transform(rhs.begin(), rhs.end(), rhs.begin(),
                       [](const real v) { return -v; });
        if (!solveDenseFlat(J, rhs, delta, dim)) {
          std::ignore = ctx.registerErrorMessage(
              "InteriorPointContact::solve: the Jacobian of the affine step "
              "is singular");
          result.failure = "singular Jacobian";
          return result;
        }
        const real alpha_a =
            fractionToBoundary(x.data(), x.data() + nd, delta.data(),
                               delta.data() + nd, 1.0, n, d);
        // tau_a at the affine point
        real tau_a = 0.0;
        for (int i = 0; i < nd; ++i) {
          tau_a += (x[nd + i] + alpha_a * delta[nd + i]) *
                   (x[i] + alpha_a * delta[i]);
        }
        tau_a /= n;
        const real beta =
            (tau > p.eta1) ? std::max(1.0, p.eta2 * alpha_a * alpha_a) : p.eta3;
        sigma = 0.998 * std::min(1.0, std::pow(tau_a / tau, beta));
        if (sigma < p.c2) {
          // the affine correction (step 9)
          std::fill(aff.begin(), aff.end(), 0.0);
          for (int i = 0; i < n; ++i) {
            jprod(delta.data() + nd + i * d, delta.data() + i * d,
                  aff.data() + i * d, d);
          }
        }
      }
      // the corrector (step 10, equation (37))
      for (int i = 0; i < nd; ++i) {
        rhs[i] = -r1[i];
      }
      for (int i = 0; i < n; ++i) {
        for (int k = 0; k < d; ++k) {
          rhs[nd + i * d + k] =
              -r2[i * d + k] - aff[i * d + k] + ((k == 0) ? sigma * tau : 0.0);
        }
      }
      for (int i = 0; i < n; ++i) {
        rhs[2 * nd + i] = -r3[i];
      }
      if (!solveDenseFlat(J, rhs, delta, dim)) {
        std::ignore = ctx.registerErrorMessage(
            "InteriorPointContact::solve: the Jacobian of the corrector "
            "step is singular");
        result.failure = "singular Jacobian";
        return result;
      }
      // the fraction to the boundary (step 11)
      const real alpha =
          fractionToBoundary(x.data(), x.data() + nd, delta.data(),
                             delta.data() + nd, gamma, n, d);
      if (alpha < p.step_floor) {
        result.iterations = it;
        result.residual = stop;
        result.failure = "step length";
        return result;
      }
      gamma = p.gamma1 + alpha * p.gamma2;  // step 12
      for (int i = 0; i < dim; ++i) {       // step 13
        x[i] += alpha * delta[i];
      }
    }
    if (!result.converged) {
      result.iterations = max_iter;
      result.residual = stop;
      result.failure = "max iterations";
    }
    // the solution blocks
    result.rt.SetSize(nd);
    result.wt.SetSize(nd);
    result.s.SetSize(n);
    for (int i = 0; i < nd; ++i) {
      result.rt[i] = x[i];
      result.wt[i] = x[nd + i];
    }
    for (int i = 0; i < n; ++i) {
      result.s[i] = x[2 * nd + i];
    }
    return result;
  }  // end of InteriorPointContact::solve

}  // namespace mfem_mgis