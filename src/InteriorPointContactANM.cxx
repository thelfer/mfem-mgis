/*!
 * \file   src/InteriorPointContactANM.cxx
 * \brief  This file implements the bilinear system of the contact-friction
 * SOCCP for the Asymptotic Numerical Method continuation of the interior
 * point path following (issue #599, phase 3)
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#include <algorithm>
#include <cmath>
#include <utility>
#include "MFEMMGIS/Constraints/InteriorPointContactANM.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include <mfem/linalg/solvers.hpp>

namespace mfem_mgis {

  void InteriorPointContactANMSystem::linearPart(const mfem::Vector& x,
                                                 mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the equilibrium block: A du - B_t^T rt + res
    mfem::Vector du(x.GetData(), m);
    mfem::Vector rt(x.GetData() + m, nd);
    mfem::Vector t1(m), t2(m);
    A.Mult(du, t1);
    B_t.MultTranspose(rt, t2);
    for (std::size_t i = 0; i != m; ++i) {
      out[i] = t1[i] - t2[i] + res[i];
    }
    // the kinematic block: B_t du + w_t + E s - wt
    mfem::Vector t3(nd);
    B_t.Mult(du, t3);
    for (std::size_t i = 0; i != nd; ++i) {
      out[m + i] = t3[i] + w_t[i] - x[m + nd + i];
    }
    // the injection of s in the normal components of the kinematic block
    for (int i = 0; i != n; ++i) {
      out[m + static_cast<std::size_t>(i) * d] += x[m + 2 * nd + i];
    }
    // the Jordan and Hadamard blocks are bilinear: they vanish here
  }  // end of linearPart

  void InteriorPointContactANMSystem::bilinearPart(const mfem::Vector& x,
                                                   const mfem::Vector& xtilde,
                                                   mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the Jordan block: wt ∘ rttilde, per node
    for (int i = 0; i != n; ++i) {
      InteriorPointContact::jprod(
          x.GetData() + m + nd + static_cast<std::size_t>(i) * d,
          xtilde.GetData() + m + static_cast<std::size_t>(i) * d,
          out.GetData() + m + nd + static_cast<std::size_t>(i) * d, d);
    }
    // the Hadamard block: s . stilde - ell(wt) . ell(wttilde), per node: the
    // non-smooth equation is cast as a difference of Hadamard products so
    // that the series expansion is smooth at zero slip
    for (int i = 0; i != n; ++i) {
      const real l_x = InteriorPointContact::tangentialNorm(
          x.GetData() + m + nd + static_cast<std::size_t>(i) * d, d);
      const real l_xt = InteriorPointContact::tangentialNorm(
          xtilde.GetData() + m + nd + static_cast<std::size_t>(i) * d, d);
      out[m + 2 * nd + i] =
          x[m + 2 * nd + i] * xtilde[m + 2 * nd + i] - l_x * l_xt;
    }
  }  // end of bilinearPart

  void InteriorPointContactANMSystem::barrierVector(mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the unit of the Jordan algebra in the Jordan block of each node: the
    // barrier parameter enters the complementarity as tau e
    for (int i = 0; i != n; ++i) {
      out[m + nd + static_cast<std::size_t>(i) * d] = 1.0;
    }
  }  // end of barrierVector

  void InteriorPointContactANMSystem::residual(const mfem::Vector& x,
                                               const real tau,
                                               mfem::Vector& out) const {
    linearPart(x, out);
    const std::size_t sz = out.Size();
    mfem::Vector q(sz);
    bilinearPart(x, x, q);
    for (std::size_t i = 0; i != sz; ++i) {
      out[i] += q[i];
    }
    mfem::Vector F(sz);
    barrierVector(F);
    for (std::size_t i = 0; i != sz; ++i) {
      out[i] -= tau * F[i];
    }
  }  // end of residual

  void InteriorPointContactANMSystem::jacobianApply(const mfem::Vector& x,
                                                    const mfem::Vector& delta,
                                                    mfem::Vector& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    out.SetSize(stateSize());
    out = 0.0;
    // the equilibrium block: A delta_du - B_t^T delta_rt
    mfem::Vector ddu(delta.GetData(), m);
    mfem::Vector drt(delta.GetData() + m, nd);
    mfem::Vector t1(m), t2(m);
    A.Mult(ddu, t1);
    B_t.MultTranspose(drt, t2);
    for (std::size_t i = 0; i != m; ++i) {
      out[i] = t1[i] - t2[i];
    }
    // the kinematic block: B_t delta_du - delta_wt + E delta_s
    mfem::Vector t3(nd);
    B_t.Mult(ddu, t3);
    for (std::size_t i = 0; i != nd; ++i) {
      out[m + i] = t3[i] - delta[m + nd + i];
    }
    for (int i = 0; i != n; ++i) {
      out[m + static_cast<std::size_t>(i) * d] += delta[m + 2 * nd + i];
    }
    // the Jordan block: the derivative of wt ∘ rt is Arw(rt) dwt + Arw(wt)
    // drt, and Arw(a) b = a ∘ b
    for (int i = 0; i != n; ++i) {
      mfem::Vector j1(d), j2(d);
      InteriorPointContact::jprod(
          x.GetData() + m + static_cast<std::size_t>(i) * d,
          delta.GetData() + m + nd + static_cast<std::size_t>(i) * d,
          j1.GetData(), d);
      InteriorPointContact::jprod(
          x.GetData() + m + nd + static_cast<std::size_t>(i) * d,
          delta.GetData() + m + static_cast<std::size_t>(i) * d, j2.GetData(),
          d);
      for (int k = 0; k != d; ++k) {
        out[m + nd + static_cast<std::size_t>(i) * d + k] = j1[k] + j2[k];
      }
    }
    // the Hadamard block: the derivative of s^2 - ell(wt)^2 is 2 s delta_s
    // minus twice the tangential part of wt contracted with the tangential
    // part of delta_wt: d(ell^2) = 2 (wt_T . delta_wt_T)
    for (int i = 0; i != n; ++i) {
      real dot_t = 0.0;
      for (int k = 1; k != d; ++k) {
        dot_t += x[m + nd + static_cast<std::size_t>(i) * d + k] *
                 delta[m + nd + static_cast<std::size_t>(i) * d + k];
      }
      out[m + 2 * nd + i] =
          2.0 * x[m + 2 * nd + i] * delta[m + 2 * nd + i] - 2.0 * dot_t;
    }
  }  // end of jacobianApply

  void InteriorPointContactANMSystem::jacobianMatrix(
      const mfem::Vector& x, mfem::SparseMatrix& out) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    const std::size_t dim = stateSize();
    out = mfem::SparseMatrix(static_cast<int>(dim), static_cast<int>(dim));
    // the equilibrium rows: A du - B_t^T rt, constant blocks
    for (std::size_t i = 0; i != A.Height(); ++i) {
      for (int e = 0; e != A.RowSize(i); ++e) {
        out.Add(i, A.GetRowColumns(i)[e], A.GetRowEntries(i)[e]);
      }
    }
    for (std::size_t i = 0; i != nd; ++i) {
      for (int e = 0; e != B_t.RowSize(i); ++e) {
        out.Add(B_t.GetRowColumns(i)[e], m + i, -B_t.GetRowEntries(i)[e]);
      }
    }
    // the kinematic rows: B_t du - wt + E s, constant blocks
    for (std::size_t i = 0; i != nd; ++i) {
      for (int e = 0; e != B_t.RowSize(i); ++e) {
        out.Add(m + i, B_t.GetRowColumns(i)[e], B_t.GetRowEntries(i)[e]);
      }
    }
    for (std::size_t i = 0; i != nd; ++i) {
      out.Add(m + i, m + nd + i, -1.0);
    }
    for (int i = 0; i != n; ++i) {
      out.Add(m + static_cast<std::size_t>(i) * d, m + 2 * nd + i, 1.0);
    }
    // the Jordan rows: the derivative of wt ∘ rt at the state of the
    // expansion point. The rows of node i are those of the arrow matrices
    // Arw(wt_0) acting on delta_rt and Arw(rt_0) acting on delta_wt, with
    // Arw(a) = [[a_0, a_t^T], [a_t, a_0 I]]
    for (int i = 0; i != n; ++i) {
      const std::size_t ir = m + static_cast<std::size_t>(i) * d;
      const std::size_t iw = m + nd + static_cast<std::size_t>(i) * d;
      // the row of component 0: the first row of both arrow matrices
      out.Add(iw, ir, x[iw]);
      out.Add(iw, iw, x[ir]);
      for (int j = 1; j != d; ++j) {
        out.Add(iw, ir + j, x[iw + j]);
        out.Add(iw, iw + j, x[ir + j]);
      }
      for (int k = 1; k != d; ++k) {
        // the row of component k: the tangential components and the normal
        // component of the states, as in the rows of the arrow matrices
        out.Add(iw + k, ir, x[iw + k]);
        out.Add(iw + k, ir + k, x[iw]);
        out.Add(iw + k, iw, x[ir + k]);
        out.Add(iw + k, iw + k, x[ir]);
      }
    }
    // the Hadamard rows: the derivative of s^2 - ell(wt)^2 reads
    // 2 s delta_s - 2 wt_T . delta_wt_T
    for (int i = 0; i != n; ++i) {
      const std::size_t iw = m + nd + static_cast<std::size_t>(i) * d;
      for (int k = 1; k != d; ++k) {
        out.Add(m + 2 * nd + i, iw + k, -2.0 * x[iw + k]);
      }
      out.Add(m + 2 * nd + i, m + 2 * nd + i, 2.0 * x[m + 2 * nd + i]);
    }
    out.Finalize();
  }  // end of jacobianMatrix

  std::optional<InteriorPointContactANMStep::Result>
  InteriorPointContactANMStep::compute(Context& ctx,
                                       const mfem::Vector& x0,
                                       const real tau0,
                                       const real kappa) const {
    if ((N < 2) || (!std::isfinite(tol)) || (tol <= 0.0)) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the expansion order must be "
          "at least 2 and the tolerance must be positive");
      return std::nullopt;
    }
    if ((tau0 <= 0.0) || (!std::isfinite(tau0))) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the barrier parameter at the "
          "expansion point must be strictly positive");
      return std::nullopt;
    }
    if ((kappa <= 0.0) || (!std::isfinite(kappa))) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the scaling parameter must "
          "be strictly positive");
      return std::nullopt;
    }
    if (x0.Size() != static_cast<int>(sys.stateSize())) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the state at the expansion "
          "point has the wrong size");
      return std::nullopt;
    }
    const std::size_t dim = sys.stateSize();
    // the shifted barrier vector: F~ = F + R(x0, tau0) / tau0 (eq. (48)): the
    // shifted system vanishes at the expansion point even though the Mehrotra
    // iterate does not solve the system exactly
    mfem::Vector r0, F, F_tilde;
    sys.residual(x0, tau0, r0);
    sys.barrierVector(F);
    F_tilde.SetSize(dim);
    for (std::size_t i = 0; i != dim; ++i) {
      F_tilde[i] = F[i] + r0[i] / tau0;
    }
    // the jacobian at the expansion point, factorized once (Algorithm 2)
    mfem::SparseMatrix J;
    sys.jacobianMatrix(x0, J);
    mfem::UMFPackSolver ls;
    ls.SetOperator(J);
    Result res;
    res.x.reserve(N);
    res.tau.reserve(N);
    // the order 1: J xbar_1 = F~ ; tau_1 = kappa / sqrt(1 + ||xbar_1||^2) and
    // x_1 = tau_1 xbar_1, so that tau_1^2 + ||x_1||^2 = kappa^2 (eqs.
    // (51)-(52))
    mfem::Vector xbar1;
    xbar1.SetSize(dim);
    ls.Mult(F_tilde, xbar1);
    for (std::size_t i = 0; i != dim; ++i) {
      if (!std::isfinite(xbar1[i])) {
        ctx.registerErrorMessage(
            "InteriorPointContactANMStep::compute: the jacobian of the "
            "bilinear system at the expansion point is singular");
        return std::nullopt;
      }
    }
    const real tau1 = kappa / std::sqrt(1.0 + xbar1.Norml2() * xbar1.Norml2());
    mfem::Vector x1 = xbar1;
    x1 *= tau1;
    // the first-order coefficient is moved into res.x[0]; the recurrence
    // below reads it back from res.x[0], as x1 is left in a moved-from state
    res.x.push_back(std::move(x1));
    res.tau.push_back(tau1);
    // the orders k >= 2: J xbar_k = - sum_{i=1}^{k-1} Q(x_i, x_{k-i}),
    // tau_k = -tau_1 x_1^T xbar_k / kappa^2 and x_k = (tau_k / tau_1) x_1 +
    // xbar_k, so that x_k^T x_1 + tau_k tau_1 = 0 (eqs. (53)-(55))
    for (size_type k = 2; k <= N; ++k) {
      mfem::Vector rhs(dim), q;
      rhs = 0.0;
      for (size_type i = 1; i <= k - 1; ++i) {
        sys.bilinearPart(res.x[i - 1], res.x[k - i - 1], q);
        rhs.Add(-1.0, q);
      }
      mfem::Vector xbar(dim);
      ls.Mult(rhs, xbar);
      for (std::size_t i = 0; i != dim; ++i) {
        if (!std::isfinite(xbar[i])) {
          ctx.registerErrorMessage(
              "InteriorPointContactANMStep::compute: the jacobian of the "
              "bilinear system at the expansion point is singular");
          return std::nullopt;
        }
      }
      const real tk = -tau1 * (res.x[0] * xbar) / (kappa * kappa);
      mfem::Vector xk = xbar;
      xk.Add(tk / tau1, res.x[0]);
      res.x.push_back(std::move(xk));
      res.tau.push_back(tk);
    }
    // the radius of convergence, eq. (56)
    const real nx1 = res.x.front().Norml2();
    const real nxN = res.x.back().Norml2();
    if ((nx1 <= 0.0) || (nxN <= 0.0)) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the Taylor coefficients "
          "degenerate at the expansion point");
      return std::nullopt;
    }
    res.amax = std::pow(tol * nx1 / nxN, 1.0 / static_cast<real>(N - 1));
    // the rescaling of the scaling parameter (Algorithm 2, lines 10-13)
    res.kappa = kappa;
    if ((nxN > 1e10) || (nxN < 1e-10)) {
      res.kappa = std::pow(1.0 / nxN, 1.0 / static_cast<real>(N));
    }
    return res;
  }  // end of InteriorPointContactANMStep::compute

  void InteriorPointContactANMContinuation::evalSeries(
      const std::vector<mfem::Vector>& xs,
      const std::vector<real>& taus,
      const mfem::Vector& x0,
      const real tau0,
      const real a,
      mfem::Vector& x_out,
      real& tau_out) {
    const auto N = xs.size();
    if (N == 0) {
      x_out = x0;
      tau_out = tau0;
      return;
    }
    // Horner's scheme: sum_{k>=1} a^k x_k = a (x_1 + a (x_2 + ... + a x_N))
    mfem::Vector acc = xs[N - 1];
    real tau_acc = taus[N - 1];
    for (auto j = static_cast<std::size_t>(N) - 1; j-- > 0;) {
      acc *= a;
      acc.Add(1.0, xs[j]);
      tau_acc = a * tau_acc + taus[j];
    }
    x_out = x0;
    x_out.Add(a, acc);
    tau_out = tau0 + a * tau_acc;
  }  // end of InteriorPointContactANMContinuation::evalSeries

  std::optional<real> InteriorPointContactANMContinuation::findTauRoot(
      const std::vector<real>& taus,
      const real tau0,
      const real aLo,
      const real aHi,
      const size_type maxIter,
      const real tol) {
    const auto tauOf = [&taus, tau0](const real a) {
      real s = tau0;
      real apow = 1.0;
      for (const real tk : taus) {
        apow *= a;
        s += apow * tk;
      }
      return s;
    };
    real lo = aLo;
    real hi = aHi;
    const real flo = tauOf(lo);
    const real fhi = tauOf(hi);
    // the bracket must straddle a sign change
    if ((flo > 0.0) == (fhi > 0.0)) {
      return std::nullopt;
    }
    for (size_type it = 0; it != maxIter; ++it) {
      const real mid = 0.5 * (lo + hi);
      if ((mid == lo) || (mid == hi)) {
        break;  // the bracket has reached the machine precision
      }
      const real fm = tauOf(mid);
      if (fm == 0.0) {
        lo = mid;
        hi = mid;
        break;
      }
      if ((fm > 0.0) == (flo > 0.0)) {
        lo = mid;
      } else {
        hi = mid;
      }
      if (std::abs(hi - lo) < tol) {
        break;
      }
    }
    return 0.5 * (lo + hi);
  }  // end of InteriorPointContactANMContinuation::findTauRoot

  bool InteriorPointContactANMContinuation::isFeasible(
      const mfem::Vector& x) const {
    const std::size_t nd = static_cast<std::size_t>(sys.n) * sys.d;
    const std::size_t m = sys.A.Width();
    // s must remain positive
    for (int i = 0; i != sys.n; ++i) {
      if (x[m + 2 * nd + i] <= 0.0) {
        return false;
      }
    }
    // (rt, wt) must remain in the cone: the normal component and the cone
    // determinant are positive
    for (int i = 0; i != sys.n; ++i) {
      const real* rt = x.GetData() + m + static_cast<std::size_t>(i) * sys.d;
      const real* wt =
          x.GetData() + m + nd + static_cast<std::size_t>(i) * sys.d;
      if ((rt[0] <= 0.0) || (InteriorPointContact::coneDet(rt, sys.d) <= 0.0)) {
        return false;
      }
      if ((wt[0] <= 0.0) || (InteriorPointContact::coneDet(wt, sys.d) <= 0.0)) {
        return false;
      }
    }
    return true;
  }  // end of InteriorPointContactANMContinuation::isFeasible

  std::optional<mfem::Vector> InteriorPointContactANMContinuation::refine(
      Context& ctx, const mfem::Vector& x_in, const real tau) const {
    const std::size_t dim = sys.stateSize();
    const std::size_t nd = static_cast<std::size_t>(sys.n) * sys.d;
    const std::size_t m = sys.A.Width();
    mfem::Vector x = x_in;
    mfem::Vector R(dim), negR(dim), delta(dim);
    for (size_type it = 0; it != params.newtonMaxIter; ++it) {
      sys.residual(x, tau, R);
      if (R.Normlinf() < params.tol) {
        return x;
      }
      // the Newton correction of R(., tau): J delta = -R
      mfem::SparseMatrix J;
      sys.jacobianMatrix(x, J);
      mfem::UMFPackSolver ls;
      ls.SetOperator(J);
      for (std::size_t i = 0; i != dim; ++i) {
        negR[i] = -R[i];
      }
      ls.Mult(negR, delta);
      for (std::size_t i = 0; i != dim; ++i) {
        if (!std::isfinite(delta[i])) {
          ctx.registerErrorMessage(
              "InteriorPointContactANMContinuation::refine: the jacobian of "
              "the bilinear system is singular during the refinement");
          return std::nullopt;
        }
      }
      // the cone guard: the greatest step keeping (rt, wt) in the cones
      real alpha = InteriorPointContact::fractionToBoundary(
          x.GetData() + m, x.GetData() + m + nd, delta.GetData() + m,
          delta.GetData() + m + nd, 1.0, sys.n, sys.d);
      // s must remain positive
      for (int i = 0; i != sys.n; ++i) {
        const real ds = delta[m + 2 * nd + i];
        if (ds < 0.0) {
          alpha = std::min(alpha, x[m + 2 * nd + i] / (-ds));
        }
      }
      alpha = std::min(alpha, 1.0);
      if (alpha <= 0.0) {
        break;  // the state is on the cone boundary: no feasible step
      }
      x.Add(alpha, delta);
    }
    sys.residual(x, tau, R);
    if (R.Normlinf() < params.tol) {
      return x;
    }
    return std::nullopt;
  }  // end of InteriorPointContactANMContinuation::refine

  std::optional<InteriorPointContactANMContinuation::Result>
  InteriorPointContactANMContinuation::run(Context& ctx,
                                           const mfem::Vector& x0,
                                           const real tau0) const {
    if ((tau0 <= 0.0) || (!std::isfinite(tau0))) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMContinuation::run: the initial barrier "
          "parameter must be strictly positive");
      return std::nullopt;
    }
    if (x0.Size() != static_cast<int>(sys.stateSize())) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMContinuation::run: the initial state has "
          "the wrong size");
      return std::nullopt;
    }
    if (params.N < 2) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMContinuation::run: the expansion order must "
          "be at least 2");
      return std::nullopt;
    }
    const std::size_t dim = sys.stateSize();
    mfem::Vector x = x0;
    real tau = tau0;
    real kappa = params.kappa0;
    // the smallest barrier seen so far: the reference of the divergence guard
    real tauMinSeen = tau0;
    // the history of the accepted states, for the roll-back
    std::vector<std::pair<mfem::Vector, real>> history;
    history.emplace_back(x, tau);
    mfem::Vector prevX;
    bool hasPrev = false;
    size_type steps = 0;
    mfem::Vector R(dim);
    // the residual at the expansion point: the series solves the shifted
    // system of eq. (48), whose residual is R - (tau/tau_anchor) r0
    mfem::Vector r0(dim);
    InteriorPointContactANMStep anmStep(sys, params.N, params.tol);
    while (steps < params.maxSteps) {
      ++steps;
      // the residual at the anchor point, the one the shift of eq. (48) is
      // built from inside the ANM step
      sys.residual(x, tau, r0);
      // the ANM step at the current expansion point: the barrier shift of
      // eq. (48) is applied inside, from the residual at (x, tau)
      const auto anm = anmStep.compute(ctx, x, tau, kappa);
      if (!anm) {
        return Result{x, tau, false, steps};
      }
      kappa = anm->kappa;
      const auto& xs = anm->x;
      const auto& taus = anm->tau;
      const real amax = anm->amax;
      // the direction: the sign of the first-order term, so that the barrier
      // decreases along the path
      const real dir = (taus[0] > 0.0) ? -1.0 : 1.0;
      const real a = dir * amax;
      // the evaluation of the series at a
      mfem::Vector x_anm;
      real tau_anm;
      evalSeries(xs, taus, x, tau, a, x_anm, tau_anm);
      // the error estimate, eq. (38): the residual at the ANM point
      sys.residual(x_anm, tau_anm, R);
      if (R.Normlinf() < params.tol) {
        return Result{x_anm, tau_anm, true, steps};
      }
      // the flat curve check: the derivative of the barrier at the evaluation
      // point must not vanish, else the path makes no progress toward tau = 0
      real tauDer = 0.0;
      real apow = 1.0;
      for (size_type k = 1; k <= params.N; ++k) {
        tauDer += static_cast<real>(k) * taus[k - 1] * apow;
        apow *= a;
      }
      if (std::abs(tauDer) < 1e-20) {
        return Result{x, tau, false, steps};
      }
      // the root finding: when the barrier became negative, the solution of
      // the problem is the first root of tau(a)
      if (tau_anm < 0.0) {
        const auto root =
            findTauRoot(taus, tau, 0.0, a, 100, 1e-15 * std::abs(a));
        if (root) {
          mfem::Vector x_root;
          real tau_root;
          evalSeries(xs, taus, x, tau, *root, x_root, tau_root);
          sys.residual(x_root, tau_root, R);
          if (R.Normlinf() < params.tol) {
            return Result{x_root, tau_root, true, steps};
          }
        }
      }
      // the acceptance of the step, or the roll-back and the refinement: the
      // series solves the shifted system of eq. (48), so a step is accepted
      // when its residual with respect to that system — R - (tau/tau_anchor)
      // r0 — is below tolANM and the state is feasible. The raw residual
      // drives the success test above, not the acceptance.
      sys.residual(x_anm, tau_anm, R);
      const real ratio = tau_anm / tau;
      for (std::size_t i = 0; i != dim; ++i) {
        R[i] -= ratio * r0[i];
      }
      if ((R.Normlinf() > params.tolANM) || (!isFeasible(x_anm))) {
        x = history.back().first;
        tau = history.back().second;
        if (const auto refined = refine(ctx, x, tau)) {
          x = *refined;
        }
        history.emplace_back(x, tau);
      } else {
        x = x_anm;
        tau = tau_anm;
        history.emplace_back(x, tau);
      }
      // the stopping criteria: the radius collapsed, the barrier grew well
      // above its smallest value (the path turns back), it exceeded the
      // maximum, or the state stagnated
      tauMinSeen = std::min(tauMinSeen, tau);
      if ((amax < 1e-10) || (tau > 1e3 * tauMinSeen) || (tau > params.tauMax)) {
        return Result{x, tau, false, steps};
      }
      if (hasPrev) {
        mfem::Vector dx(dim);
        for (std::size_t i = 0; i != dim; ++i) {
          dx[i] = x[i] - prevX[i];
        }
        const real nx = x.Norml2();
        if ((dx.Norml2() / std::max(nx, 1e-300)) < 1e-20) {
          return Result{x, tau, false, steps};
        }
      }
      prevX = x;
      hasPrev = true;
    }
    return Result{x, tau, false, steps};
  }  // end of InteriorPointContactANMContinuation::run

}  // end of namespace mfem_mgis