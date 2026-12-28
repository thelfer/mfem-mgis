/*!
 * \file   src/InteriorPointContactANM.cxx
 * \brief  This file implements the bilinear system of the contact-friction
 * SOCCP for the Asymptotic Numerical Method continuation of the interior
 * point path following (issue #599, phase 3)
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#include <cmath>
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

}  // end of namespace mfem_mgis