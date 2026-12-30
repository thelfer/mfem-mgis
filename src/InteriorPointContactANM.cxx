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
#include <limits>
#include <utility>
#include "MFEMMGIS/Constraints/InteriorPointContactANM.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include <mfem/linalg/solvers.hpp>

namespace mfem_mgis {

  namespace {

    /*!
     * \brief the continuation management constants of the Asymptotic
     * Numerical Method, taken from the siconos reference implementation
     * (gfc3d_ipm_anm.c): the roll-back ring, the periodic roll-back, the
     * flatness of the barrier derivative and the stuck detection
     */
    //! \brief the number of visited states kept for the roll-backs
    constexpr size_type anm_history = 10;
    //! \brief the maximum number of steps undone by one roll-back
    constexpr size_type anm_roll_back_max = 5;
    //! \brief the barrier derivative is flat below this value
    constexpr real anm_flatness = 1e-20;
    //! \brief the number of consecutive steps without progress that declare
    //! the continuation stuck
    constexpr size_type anm_stuck_steps = 10;
    //! \brief the window of the barrier parameters the steps started from
    constexpr size_type anm_stuck_window = 16;
    //! \brief a step moves the state and the barrier by less than this
    //! relative value: it makes no progress (the series collapsed)
    constexpr real anm_stuck_rel = 1e-10;
    //! \brief the hard stop: the relative change of the state below this
    //! round-off level ends the continuation at once (the paper's Algorithm 3,
    //! the siconos flag 7), without waiting for the stuck counter
    constexpr real anm_hard_stop_rel = 1e-20;
    //! \brief the periodic roll-back: every this many steps while the residual
    //! is above the near threshold, then every this many steps
    constexpr size_type anm_roll_back_period_far = 10;
    constexpr size_type anm_roll_back_period_near = 50;
    //! \brief the residual threshold separating the far and near roll-back
    //! periods
    constexpr real anm_roll_back_error_near = 1e-5;
    //! \brief the cone margin of the refinement step: the greatest step
    //! fraction keeps this fraction of the distance to the cone boundary
    constexpr real anm_cone_margin = 0.99;
    //! \brief the first root of the barrier series: the number of samples
    //! scanned for its first sign change (the siconos anm_find_root) and the
    //! Newton polish iterations that follow the bisection
    constexpr size_type anm_root_samples = 100;
    constexpr size_type anm_root_newton = 5;
    /*! \brief the Pade step extension, taken from the siconos reference
     * (gfc3d_ipm_anm.c): the maximum step length ratio scanned in units of
     * the polynomial radius, the geometric ratio of that scan, and the number
     * of shortening iterations of the safeguard bringing the step back towards
     * the polynomial one */
    constexpr real anm_pade_t_max = 20.0;
    constexpr real anm_pade_t_ratio = 1.02;
    constexpr size_type anm_pade_shorten = 8;

  }  // end of anonymous namespace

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
    // the Hadamard block: s . stilde - wt_T . wttilde_T, per node: the
    // non-smooth equation is cast as a difference of products so that the
    // series expansion is smooth at zero slip. The second term is the
    // polarization of the quadratic part |wt_T|^2 — the tangential dot
    // product, not the product of the tangential norms: the bilinear part of
    // the ANM system must be the polarization of the quadratic part
    // s^2 - |wt_T|^2 (the unique symmetric bilinear form with that diagonal)
    // for the Taylor recurrence to compute the coefficients of the path; the
    // product of norms is not bilinear and gives wrong coefficients from
    // order 3 on (audit II, finding B.3.2)
    for (int i = 0; i != n; ++i) {
      real dot_t = 0.0;
      for (int k = 1; k != d; ++k) {
        dot_t += x.GetData()[m + nd + static_cast<std::size_t>(i) * d + k] *
                 xtilde.GetData()[m + nd + static_cast<std::size_t>(i) * d + k];
      }
      out[m + 2 * nd + i] = x[m + 2 * nd + i] * xtilde[m + 2 * nd + i] - dot_t;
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

  void InteriorPointContactANMSystem::jacobianMatrix(const mfem::Vector& x,
                                                     mfem::SparseMatrix& out,
                                                     real lambda) const {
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
    // the Levenberg-Marquardt regularization: lambda added to the diagonal
    // (damped Newton). It regularizes the vanishing Jordan and Hadamard
    // blocks of the degenerate contacts, where the plain jacobian is
    // singular or ill-conditioned and the Newton step is not a descent
    // direction
    if (lambda > 0.0) {
      for (std::size_t i = 0; i != dim; ++i) {
        out.Add(i, i, lambda);
      }
    }
    out.Finalize();
  }  // end of jacobianMatrix

  bool InteriorPointContactANMSystem::factorize(Context&,
                                                const mfem::Vector& x,
                                                real lambda) const {
    // the jacobian of the recurrence is assembled and factorized once per
    // expansion point: the orders of the series reuse the factorization
    jacobianMatrix(x, anm_J, lambda);
    if (!anm_ls) {
      anm_ls = makeInteriorPointContactLinearSolver();
    }
    anm_ls->SetOperator(anm_J);
    return true;
  }  // end of InteriorPointContactANMSystem::factorize

  bool InteriorPointContactANMSystem::solve(const mfem::Vector& rhs,
                                            mfem::Vector& delta) const {
    if (!anm_ls) {
      return false;
    }
    anm_ls->Mult(rhs, delta);
    return true;
  }  // end of InteriorPointContactANMSystem::solve

  real InteriorPointContactANMSystem::dot(const mfem::Vector& a,
                                          const mfem::Vector& b) const {
    return a * b;
  }  // end of InteriorPointContactANMSystem::dot

  real InteriorPointContactANMSystem::squaredNorm(const mfem::Vector& v) const {
    return v * v;
  }  // end of InteriorPointContactANMSystem::squaredNorm

  real InteriorPointContactANMSystem::infNorm(const mfem::Vector& r) const {
    return r.Normlinf();
  }  // end of InteriorPointContactANMSystem::infNorm

  bool InteriorPointContactANMSystem::isFeasible(const mfem::Vector& x) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    return InteriorPointContact::isConeStateFeasible(
        x.GetData() + m, x.GetData() + m + nd, x.GetData() + m + 2 * nd, n, d);
  }  // end of InteriorPointContactANMSystem::isFeasible

  real InteriorPointContactANMSystem::coneStepLimit(
      const mfem::Vector& x, const mfem::Vector& delta) const {
    const std::size_t nd = static_cast<std::size_t>(n) * d;
    const std::size_t m = A.Width();
    // the cone blocks through the fraction to the boundary, and s through
    // its positivity
    real alpha = InteriorPointContact::fractionToBoundary(
        x.GetData() + m, x.GetData() + m + nd, delta.GetData() + m,
        delta.GetData() + m + nd, 1.0, n, d);
    for (int i = 0; i != n; ++i) {
      const real ds = delta[m + 2 * nd + i];
      if (ds < 0.0) {
        alpha = std::min(alpha, x[m + 2 * nd + i] / (-ds));
      }
    }
    return alpha;
  }  // end of InteriorPointContactANMSystem::coneStepLimit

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
    if (!sys.factorize(ctx, x0)) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the jacobian of the "
          "bilinear system at the expansion point could not be factorized");
      return std::nullopt;
    }
    Result res;
    res.x.reserve(N);
    res.tau.reserve(N);
    // the order 1: J xbar_1 = F~ ; tau_1 = kappa / sqrt(1 + ||xbar_1||^2) and
    // x_1 = tau_1 xbar_1, so that tau_1^2 + ||x_1||^2 = kappa^2 (eqs.
    // (51)-(52))
    mfem::Vector xbar1;
    xbar1.SetSize(dim);
    if (!sys.solve(F_tilde, xbar1)) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the linear solve of the "
          "bilinear system failed at the expansion point");
      return std::nullopt;
    }
    for (std::size_t i = 0; i != dim; ++i) {
      if (!std::isfinite(xbar1[i])) {
        ctx.registerErrorMessage(
            "InteriorPointContactANMStep::compute: the jacobian of the "
            "bilinear system at the expansion point is singular");
        return std::nullopt;
      }
    }
    // tau_1 and the arc length are locals: the consistent rescaling below
    // updates them within the recurrence. The order 1: J xbar_1 = F~ ;
    // tau_1 = kappa / sqrt(1 + ||xbar_1||^2) and x_1 = tau_1 xbar_1, so that
    // tau_1^2 + ||x_1||^2 = kappa^2 (eqs. (51)-(52))
    real tau1 = kappa / std::sqrt(1.0 + sys.squaredNorm(xbar1));
    // the working arc length: rescaled within the recurrence, returned as the
    // scaling of the next step
    real kappa_work = kappa;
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
      if (!sys.solve(rhs, xbar)) {
        ctx.registerErrorMessage(
            "InteriorPointContactANMStep::compute: the linear solve of the "
            "bilinear system failed at the expansion point");
        return std::nullopt;
      }
      for (std::size_t i = 0; i != dim; ++i) {
        if (!std::isfinite(xbar[i])) {
          ctx.registerErrorMessage(
              "InteriorPointContactANMStep::compute: the jacobian of the "
              "bilinear system at the expansion point is singular");
          return std::nullopt;
        }
      }
      const real tk =
          -tau1 * sys.dot(res.x[0], xbar) / (kappa_work * kappa_work);
      mfem::Vector xk = xbar;
      xk.Add(tk / tau1, res.x[0]);
      res.x.push_back(std::move(xk));
      res.tau.push_back(tk);
      // consistent rescaling: when the k-th coefficient leaves [1e-100, 1e100]
      // the path parameter is rescaled (a -> a / ratio, the term e multiplied
      // by ratio^e), so that the coefficients remain in the safe range and the
      // radius of convergence does not explode on a degenerate coefficient.
      // Every coefficient up to the current order is rescaled and the arc
      // length and the first-order barrier coefficient are kept up to date —
      // the consistent version of the siconos reference (the Python reference
      // kept the first-order coefficient stale)
      const real norm_k = std::sqrt(sys.squaredNorm(res.x[k - 1]));
      if ((norm_k >= 1e100) || (norm_k <= 1e-100)) {
        const real ratio = std::pow(1.0 / norm_k, 1.0 / static_cast<real>(k));
        real factor = 1.0;
        for (size_type e = 1; e <= k; ++e) {
          factor *= ratio;
          res.x[e - 1] *= factor;
          res.tau[e - 1] *= factor;
        }
        kappa_work *= ratio;
        tau1 *= ratio;
      }
    }
    // the radius of convergence, eq. (56)
    const real nx1 = std::sqrt(sys.squaredNorm(res.x.front()));
    const real nxN = std::sqrt(sys.squaredNorm(res.x.back()));
    if ((nx1 <= 0.0) || (nxN <= 0.0)) {
      ctx.registerErrorMessage(
          "InteriorPointContactANMStep::compute: the Taylor coefficients "
          "degenerate at the expansion point");
      return std::nullopt;
    }
    res.amax = std::pow(tol * nx1 / nxN, 1.0 / static_cast<real>(N - 1));
    // the arc length of the next step is adapted when the last coefficient
    // leaves [1e-10, 1e10]: a multiplicative adaptation, consistent with the
    // rescaling above (the scaling is kept up to date)
    res.kappa = kappa_work;
    if ((nxN > 1e10) || (nxN < 1e-10)) {
      res.kappa = kappa_work * std::pow(1.0 / nxN, 1.0 / static_cast<real>(N));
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

  real InteriorPointContactANMContinuation::tauSeriesDerivative(
      const std::vector<real>& taus, const real a) {
    // sum_{k>=1} k tau_k a^(k-1), the derivative of the barrier series
    real s = 0.0;
    real apow = 1.0;
    real coeff = 1.0;
    for (const real tk : taus) {
      s += coeff * tk * apow;
      apow *= a;
      ++coeff;
    }
    return s;
  }  // end of InteriorPointContactANMContinuation::tauSeriesDerivative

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
    // tau'(a) = sum_k (k+1) taus[k] a^k: the derivative of the barrier series
    // (the shared helper; the Newton polish of the bisection root uses it)
    // scan the step for the FIRST sign change of tau(a): bisecting the whole
    // bracket would land on an arbitrary root when tau(a) crosses zero several
    // times within the step, whereas the paper computes "the first root of the
    // series" and siconos scans for the first sign change (anm_find_root)
    real a_prev = aLo;
    real f_prev = tauOf(aLo);
    for (size_type k = 1; k <= anm_root_samples; ++k) {
      const real a_k = aLo + (aHi - aLo) * static_cast<real>(k) /
                                 static_cast<real>(anm_root_samples);
      const real f_k = tauOf(a_k);
      if ((f_prev > 0.0) == (f_k > 0.0)) {
        a_prev = a_k;
        f_prev = f_k;
        continue;
      }
      // the first sign change straddles [a_prev, a_k]: bisect it
      real lo = a_prev;
      real hi = a_k;
      real flo = f_prev;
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
          flo = fm;
        } else {
          hi = mid;
        }
        if (std::abs(hi - lo) < tol) {
          break;
        }
      }
      real root = 0.5 * (lo + hi);
      // the Newton polish of the bisection root (the siconos reference)
      for (size_type it = 0; it != anm_root_newton; ++it) {
        const real der = tauSeriesDerivative(taus, root);
        if (der == 0.0) {
          break;
        }
        root -= tauOf(root) / der;
      }
      // reject a root the Newton polish pushed to or beyond the step magnitude
      if (std::abs(root) >= std::abs(aHi)) {
        return std::nullopt;
      }
      return root;
    }
    return std::nullopt;  // the barrier keeps its sign over the step
  }  // end of InteriorPointContactANMContinuation::findTauRoot

  bool InteriorPointContactANMContinuation::isFeasible(
      const mfem::Vector& x) const {
    return sys.isFeasible(x);
  }  // end of InteriorPointContactANMContinuation::isFeasible

  std::optional<mfem::Vector> InteriorPointContactANMContinuation::refine(
      Context& ctx, const mfem::Vector& x_in, const real tau) const {
    const std::size_t dim = sys.stateSize();
    mfem::Vector x = x_in;
    mfem::Vector R(dim), negR(dim), delta(dim);
    for (size_type it = 0; it != params.newtonMaxIter; ++it) {
      sys.residual(x, tau, R);
      if (sys.infNorm(R) < params.refineTol) {
        return x;
      }
      // the Newton correction of R(., tau): J delta = -R, the jacobian
      // factorized at the current state
      if (!sys.factorize(ctx, x)) {
        ctx.registerErrorMessage(
            "InteriorPointContactANMContinuation::refine: the jacobian of "
            "the bilinear system is singular during the refinement");
        return std::nullopt;
      }
      for (std::size_t i = 0; i != dim; ++i) {
        negR[i] = -R[i];
      }
      if (!sys.solve(negR, delta)) {
        ctx.registerErrorMessage(
            "InteriorPointContactANMContinuation::refine: the jacobian of "
            "the bilinear system is singular during the refinement");
        return std::nullopt;
      }
      for (std::size_t i = 0; i != dim; ++i) {
        if (!std::isfinite(delta[i])) {
          ctx.registerErrorMessage(
              "InteriorPointContactANMContinuation::refine: the jacobian of "
              "the bilinear system is singular during the refinement");
          return std::nullopt;
        }
      }
      // the cone guard: the greatest step keeping the state feasible, with a
      // small margin inside the cone (the siconos refinement steps to 0.99 of
      // the cone boundary, keeping the refined point away from the boundary
      // where the jacobian is ill-conditioned)
      real alpha = std::min(anm_cone_margin * sys.coneStepLimit(x, delta), 1.0);
      if (alpha <= 0.0) {
        break;  // the state is on the cone boundary: no feasible step
      }
      x.Add(alpha, delta);
    }
    sys.residual(x, tau, R);
    if (sys.infNorm(R) < params.refineTol) {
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
    // the continuation state: the expansion point and its series management,
    // the roll-back history, the path direction and the counters, the best
    // point seen so far. The phases of the step live in the helpers below
    // (code hygiene audit, D.1): the loop keeps the algorithm's order
    PathState state;
    state.x = x0;
    state.tau = tau0;
    state.kappa = params.kappa0;
    state.tauMinSeen = tau0;
    // the starting point: its direction is the initial value (the first step
    // orients `direction` below); restored as-is if a roll-back reaches it
    state.history.push_back({x0, tau0, params.kappa0, -1.0});
    state.tauStarts.reserve(anm_stuck_window);
    state.xBest = x0;
    state.tauBest = tau0;
    mfem::Vector R(sys.stateSize());
    sys.residual(state.x, state.tau, R);
    state.bestResidual = sys.infNorm(R);
    InteriorPointContactANMStep anmStep(sys, params.N, params.tolSeries);
    while (state.steps < params.maxSteps) {
      ++state.steps;
      // the expansion point is brought back to the central path at the
      // current barrier before the series is computed: the shifted system of
      // eq. (48) is rebuilt from the expansion point inside the ANM step, so
      // an off-path expansion point re-anchors the homotopy on a local path
      // through it and the continuation drifts (audit II, finding B.3.3).
      // The first step keeps the starting point as it is: the shifted system
      // passes through it by construction (the paper's Algorithm 3, line 2).
      // A failed refinement leaves the expansion point unchanged (the series
      // remains valid, less accurate)
      if (!state.firstStep) {
        if (const auto refined = refine(ctx, state.x, state.tau)) {
          state.x = *refined;
        }
      }
      // the progress test, first part: the step starts from a barrier
      // parameter already used within the window (a replayed cycle)
      const auto replayed = noteTauStart(state, state.tau);
      // the ANM step at the current expansion point: the barrier shift of
      // eq. (48) is applied inside, from the residual at (x, tau)
      const auto anm = anmStep.compute(ctx, state.x, state.tau, state.kappa);
      if (!anm) {
        return Result{state.xBest, state.tauBest, false, state.steps};
      }
      state.kappa = anm->kappa;
      const auto& xs = anm->x;
      const auto& taus = anm->tau;
      const real amax = anm->amax;
      // the direction: persistent, oriented from the first-order term on the
      // first step (the barrier decreasing along the path), and reversed at
      // the confirmed turning points of the barrier below
      if (state.firstStep) {
        state.direction = (taus[0] > 0.0) ? -1.0 : 1.0;
        state.firstStep = false;
      }
      const real a = state.direction * amax;
      // the evaluation of the series at a
      mfem::Vector x_anm;
      real tau_anm;
      evalSeries(xs, taus, state.x, state.tau, a, x_anm, tau_anm);
      // the Pade step extension: the [N-1/N-1] rational approximant of the
      // series extends the step beyond the polynomial radius, which is what
      // keeps the continuation following the path when the series diverges
      // at a small radius
      const auto tauDer_pade =
          padeExtend(ctx, xs, taus, state.x, state.tau, a, x_anm, tau_anm, R);
      // the residual at the ANM point: the error estimate, eq. (38). It
      // drives the success test and the best-point tracking
      sys.residual(x_anm, tau_anm, R);
      const real res_anm = sys.infNorm(R);
      noteBest(state, x_anm, tau_anm, res_anm);
      // the success test is the one of the driver, eq. (38), in which the
      // barrier vanishes: every point of the central path, whatever its barrier
      // parameter, satisfies the shifted system
      sys.residual(x_anm, real{}, R);
      if ((sys.infNorm(R) < params.tol) && isFeasible(x_anm)) {
        return Result{x_anm, tau_anm, true, state.steps};
      }
      // the flat curve check: the derivative of the barrier at the evaluation
      // point must not vanish, else the path makes no progress toward tau = 0.
      // It is the Pade derivative when the extension was accepted, the
      // polynomial one otherwise
      const real tauDer =
          tauDer_pade ? *tauDer_pade : tauSeriesDerivative(taus, a);
      if (std::abs(tauDer) < anm_flatness) {
        return Result{state.xBest, state.tauBest, false, state.steps};
      }
      // the monotony management: the first change of monotony of the barrier
      // asks for a roll-back, a change seen at the next step confirms a
      // turning point of the path and reverses the direction
      const auto monotonyRollBack = updateMonotony(state, taus, tauDer);
      // the root finding: when the barrier became negative or the state left
      // the cones, the solution of the problem is the first root of tau(a)
      // (siconos triggers it on mu < 0 or a cone violation, audit II B.3.6)
      if (const auto rootResult =
              tryRootFind(state, xs, taus, a, x_anm, tau_anm, R)) {
        return *rootResult;
      }
      // the history push, the progress test, the stuck counter and the
      // stopping criteria
      if (manageStep(state, x_anm, tau_anm, amax, replayed)) {
        return Result{state.xBest, state.tauBest, false, state.steps};
      }
      // the roll-back decision and execution, or the acceptance of the point
      if (!rollBackOrAccept(ctx, state, monotonyRollBack, res_anm, x_anm,
                            tau_anm)) {
        return Result{state.xBest, state.tauBest, false, state.steps};
      }
    }
    return Result{state.xBest, state.tauBest, false, state.steps};
  }  // end of InteriorPointContactANMContinuation::run

  void InteriorPointContactANMContinuation::noteBest(
      PathState& state,
      const mfem::Vector& x,
      const real tau,
      const real residual) const {
    if (residual < state.bestResidual) {
      state.bestResidual = residual;
      state.xBest = x;
      state.tauBest = tau;
    }
  }  // end of InteriorPointContactANMContinuation::noteBest

  bool InteriorPointContactANMContinuation::noteTauStart(PathState& state,
                                                         const real tau) const {
    auto replayed = false;
    for (const real t : state.tauStarts) {
      if (t == tau) {
        replayed = true;
        break;
      }
    }
    if (state.tauStarts.size() == anm_stuck_window) {
      state.tauStarts.erase(state.tauStarts.begin());
    }
    state.tauStarts.push_back(tau);
    return replayed;
  }  // end of InteriorPointContactANMContinuation::noteTauStart

  std::optional<real> InteriorPointContactANMContinuation::padeExtend(
      Context& ctx,
      const std::vector<mfem::Vector>& xs,
      const std::vector<real>& taus,
      const mfem::Vector& x,
      const real tau,
      const real a,
      mfem::Vector& x_anm,
      real& tau_anm,
      mfem::Vector& R) const {
    if ((params.padeTol <= 0.0) || (params.N < 4)) {
      return std::nullopt;
    }
    const InteriorPointContactANMPade::Parameters pade_params{
        params.N, params.padeTol, anm_pade_t_max, anm_pade_t_ratio,
        anm_pade_shorten};
    InteriorPointContactANMPade pade(sys, pade_params);
    const real t_pade = pade.build(ctx, xs, taus, x, tau, a);
    if (t_pade <= 1.0) {
      return std::nullopt;  // the extension does not lengthen the step
    }
    // the residual of the polynomial point is the reference of the safeguard
    sys.residual(x_anm, tau_anm, R);
    const real res_tol =
        10.0 * sys.infNorm(R) + 1e-13 * (1.0 + x_anm.Normlinf());
    real t = t_pade;
    mfem::Vector x_candidate;
    real tau_candidate = 0.0;
    real tauDer = 0.0;
    auto ok = false;
    for (size_type k = 0; k < anm_pade_shorten && !ok; ++k) {
      if (k != 0) {
        t = 1.0 + 0.5 * (t - 1.0);
      }
      if (t < 1.05) {
        break;  // the step is not longer than the polynomial one
      }
      const auto pr = pade.eval(t);
      if ((pr.tau <= 0.0) || (!sys.isFeasible(pr.x))) {
        continue;  // the Pade point left the feasible set
      }
      sys.residual(pr.x, pr.tau, R);
      ok = sys.infNorm(R) <= res_tol;
      if (ok) {
        x_candidate = pr.x;
        tau_candidate = pr.tau;
        tauDer = pr.tauDer;
      }
    }
    if (!ok) {
      return std::nullopt;  // the safeguard rejected the extension
    }
    x_anm = x_candidate;
    tau_anm = tau_candidate;
    return tauDer;
  }  // end of InteriorPointContactANMContinuation::padeExtend

  bool InteriorPointContactANMContinuation::updateMonotony(
      PathState& state,
      const std::vector<real>& taus,
      const real tauDer) const {
    auto monotonyRollBack = false;
    if (!((std::abs(taus[0]) < anm_flatness) &&
          (std::abs(tauDer) < anm_flatness))) {
      if ((tauDer < -anm_flatness && taus[0] > 0.0) ||
          (tauDer > 0.0 && taus[0] < -anm_flatness)) {
        if (state.lastMonotonyChange == state.steps - 1) {
          state.direction = -state.direction;  // confirmed turning point
        } else {
          monotonyRollBack = true;  // first change: roll back
        }
        state.lastMonotonyChange = state.steps;
      }
    }
    return monotonyRollBack;
  }  // end of InteriorPointContactANMContinuation::updateMonotony

  std::optional<InteriorPointContactANMContinuation::Result>
  InteriorPointContactANMContinuation::tryRootFind(
      PathState& state,
      const std::vector<mfem::Vector>& xs,
      const std::vector<real>& taus,
      const real a,
      const mfem::Vector& x_anm,
      const real tau_anm,
      mfem::Vector& R) const {
    if ((tau_anm >= 0.0) && isFeasible(x_anm)) {
      return std::nullopt;  // the path has not ended
    }
    const auto root =
        findTauRoot(taus, state.tau, 0.0, a, 100, 1e-15 * std::abs(a));
    if (!root) {
      return std::nullopt;
    }
    mfem::Vector x_root;
    real tau_root;
    evalSeries(xs, taus, state.x, state.tau, *root, x_root, tau_root);
    sys.residual(x_root, tau_root, R);
    const real res_root = sys.infNorm(R);
    noteBest(state, x_root, tau_root, res_root);
    sys.residual(x_root, real{}, R);
    if (sys.infNorm(R) < params.tol) {
      return Result{x_root, tau_root, true, state.steps};
    }
    return std::nullopt;
  }  // end of InteriorPointContactANMContinuation::tryRootFind

  bool InteriorPointContactANMContinuation::manageStep(
      PathState& state,
      const mfem::Vector& x_anm,
      const real tau_anm,
      const real amax,
      const bool replayed) const {
    // the step pushes its point onto the history before the roll-back
    // decision: an accepted point may be undone by a later roll-back, as in
    // the siconos reference
    state.history.push_back({x_anm, tau_anm, state.kappa, state.direction});
    if (state.history.size() > anm_history) {
      state.history.erase(state.history.begin());
    }
    // the progress test, second part: the step moves the state and the
    // barrier by round-off only (the series collapsed)
    const std::size_t dim = sys.stateSize();
    real dx = 0.0;
    real nx = 0.0;
    for (std::size_t i = 0; i != dim; ++i) {
      dx = std::max(dx, std::abs(x_anm[i] - state.x[i]));
      nx = std::max(nx, std::abs(state.x[i]));
    }
    // the hard stop: the state has stopped moving at the round-off level
    // (audit II, finding B.3.9): end at once, as the paper (Algorithm 3)
    // and siconos (flag 7) do, rather than counting stalled steps
    if (dx < anm_hard_stop_rel * nx) {
      return true;
    }
    auto no_progress = replayed;
    if ((dx <= anm_stuck_rel * nx) && (std::abs(tau_anm - state.tau) <=
                                       anm_stuck_rel * std::abs(state.tau))) {
      no_progress = true;
    }
    if (no_progress) {
      if (++state.stuck >= anm_stuck_steps) {
        return true;
      }
    } else {
      state.stuck = 0;
    }
    // the stopping criteria: the radius collapsed, the barrier grew well
    // above its smallest value (the path turns back), it exceeded the
    // maximum. The smallest barrier is tracked over the positive values
    // only: a negative barrier must not contaminate the reference, else
    // the continuation would terminate at the first step crossing zero
    // instead of rolling back (audit II, finding B.3.5; the siconos
    // reference guards its minimum the same way)
    if (tau_anm > 0.0) {
      state.tauMinSeen = std::min(state.tauMinSeen, tau_anm);
    }
    return (amax < 1e-10) || (tau_anm > 1e3 * state.tauMinSeen) ||
           (tau_anm > params.tauMax);
  }  // end of InteriorPointContactANMContinuation::manageStep

  bool InteriorPointContactANMContinuation::rollBackOrAccept(
      Context& ctx,
      PathState& state,
      const bool monotonyRollBack,
      const real res_anm,
      const mfem::Vector& x_anm,
      const real tau_anm) const {
    // the roll-back decision: the first change of monotony of the barrier,
    // periodically (every 10 steps while the residual is above the near
    // threshold, then every 50), or when the barrier became negative or the
    // state left the cones (the root of tau(a) was tried above)
    auto roll_back = monotonyRollBack;
    if (((state.sinceRollBack >= anm_roll_back_period_far) &&
         (res_anm > anm_roll_back_error_near)) ||
        ((state.sinceRollBack >= anm_roll_back_period_near) &&
         (res_anm <= anm_roll_back_error_near))) {
      roll_back = true;
    }
    if ((tau_anm < 0.0) || (!isFeasible(x_anm))) {
      roll_back = true;
    }
    if (!roll_back) {
      // the point is accepted: it is already the top of the history
      state.x = x_anm;
      state.tau = tau_anm;
      ++state.sinceRollBack;
      return true;
    }
    // back to an earlier point, brought to the central path by the fixed-tau
    // refinement: up to anm_roll_back_max steps are undone. A failed
    // refinement rejects the point and the roll-back continues further back
    // (siconos accepts a roll-back point only when its refinement succeeds
    // cleanly), and the direction in force at the restored point is restored
    // (audit II, finding B.3.10)
    auto ok = false;
    for (size_type k = 0; (k < anm_roll_back_max) && !ok; ++k) {
      if (state.history.size() > 1) {
        state.history.pop_back();
      }
      const PathPoint& top = state.history.back();
      state.x = top.x;
      state.tau = top.tau;
      state.kappa = top.kappa;
      state.direction = top.direction;
      auto refined = refine(ctx, state.x, state.tau);
      if (!refined) {
        continue;
      }
      state.x = *refined;
      ok = (state.tau > 0.0) && isFeasible(state.x);
    }
    if (!ok) {
      // the roll-backs did not give a point inside the cones
      return false;
    }
    // reset at every roll-back execution (the siconos reference), not only
    // at the periodic trigger
    state.sinceRollBack = 0;
    return true;
  }  // end of InteriorPointContactANMContinuation::rollBackOrAccept

  InteriorPointContactPolish::Result InteriorPointContactPolish::run(
      Context& ctx, const mfem::Vector& x0, const real tau) const {
    const std::size_t dim = sys.stateSize();
    mfem::Vector x = x0;
    mfem::Vector R(dim), R_trial(dim), negR(dim), delta(dim), x_trial(dim);
    sys.residual(x, tau, R);
    real bestResidual = sys.infNorm(R);
    size_type it = 0;
    for (; it < params.maxIter; ++it) {
      if (bestResidual < params.tol) {
        return Result{x, bestResidual, true, it};
      }
      // the Levenberg-Marquardt regularization loop: the plain Newton step
      // (zero regularization) is tried first; when it does not yield a
      // residual-decreasing step -- the jacobian is singular or ill-conditioned
      // at the degenerate contacts, where the Jordan and Hadamard blocks
      // vanish -- the jacobian diagonal is shifted by a growing regularization
      // (damped Newton) and the step retried. The backtracking line search
      // accepts only residual-decreasing steps, so the regularization widens
      // the set of usable directions without ever degrading the accepted step.
      // When every regularization is exhausted without a decreasing step, the
      // iteration has stalled.
      auto accepted = false;
      for (size_type lm = 0; lm <= params.lmMaxRegularization && !accepted;
           ++lm) {
        const real lambda = (lm == 0) ? 0.0
                                      : params.lambdaStart *
                                            std::pow(params.lambdaGrowth,
                                                     static_cast<real>(lm - 1));
        // the Newton direction at the current regularization: J delta = -R
        if (!sys.factorize(ctx, x, lambda)) {
          continue;  // the factorization failed: try a larger regularization
        }
        for (std::size_t i = 0; i != dim; ++i) {
          negR[i] = -R[i];
        }
        if (!sys.solve(negR, delta)) {
          continue;
        }
        auto delta_valid = true;
        for (std::size_t i = 0; i != dim; ++i) {
          if (!std::isfinite(delta[i])) {
            delta_valid = false;
            break;
          }
        }
        if (!delta_valid) {
          continue;  // singular jacobian: try a larger regularization
        }
        // the fraction to the cone boundary: the greatest step keeping the
        // state feasible
        const real alpha_max = sys.coneStepLimit(x, delta);
        if (alpha_max <= 0.0) {
          continue;  // the state is on the cone boundary along this direction
        }
        // the backtracking line search on the residual norm
        real alpha = std::min(params.alpha0, alpha_max);
        while (alpha >= params.alphaMin) {
          x_trial = x;
          x_trial.Add(alpha, delta);
          sys.residual(x_trial, tau, R_trial);
          if (sys.infNorm(R_trial) < bestResidual) {
            accepted = true;
            break;
          }
          alpha *= params.alphaReduce;
        }
      }
      if (!accepted) {
        break;  // the regularization is exhausted: the iteration stalled
      }
      x = x_trial;
      sys.residual(x, tau, R);
      bestResidual = sys.infNorm(R);
    }
    sys.residual(x, tau, R);
    const real final_residual = sys.infNorm(R);
    return Result{x, final_residual, final_residual < params.tol, it};
  }  // end of InteriorPointContactPolish::run

  real InteriorPointContactANMPade::den(const std::vector<real>& d,
                                        const int L,
                                        const real t) {
    real v = d[L];
    for (int j = L - 1; j >= 0; --j) {
      v = v * t + d[j];
    }
    return v;
  }  // end of InteriorPointContactANMPade::den

  void InteriorPointContactANMPade::weights(const std::vector<real>& d,
                                            const int L,
                                            const real t,
                                            std::vector<real>& w) {
    const real dv = den(d, L, t);
    real ti = 1.0;
    for (int i = 1; i <= L; ++i) {
      ti *= t;
      w[i] = ti * den(d, L - i, t) / dv;
    }
  }  // end of InteriorPointContactANMPade::weights

  bool InteriorPointContactANMPade::denominator(const std::vector<real>& R,
                                                const std::size_t ld,
                                                const int L,
                                                const std::vector<real>& c,
                                                std::vector<real>& d) {
    std::vector<real> beta(L, 0.0);
    for (int i = L - 1; i >= 0; --i) {
      real v = -c[i];
      for (int j = i + 1; j < L; ++j) {
        v -= R[i + j * ld] * beta[j];
      }
      if (R[i + i * ld] == 0.0) {
        return false;
      }
      beta[i] = v / R[i + i * ld];
      if (!std::isfinite(beta[i])) {
        return false;
      }
    }
    d.assign(L + 1, 0.0);
    d[0] = 1.0;
    for (int i = 0; i < L; ++i) {
      d[L - i] = beta[i];
    }
    return true;
  }  // end of InteriorPointContactANMPade::denominator

  real InteriorPointContactANMPade::norm(const std::vector<real>& R,
                                         const std::size_t ld,
                                         const int L,
                                         const std::vector<real>& c) {
    real n2 = 0.0;
    for (int i = 0; i < L; ++i) {
      real v = 0.0;
      for (int j = i; j < L; ++j) {
        v += R[i + j * ld] * c[j + 1];
      }
      n2 += v * v;
    }
    return std::sqrt(n2);
  }  // end of InteriorPointContactANMPade::norm

  real InteriorPointContactANMPade::build(
      Context& ctx,
      const std::vector<mfem::Vector>& xCoeffs,
      const std::vector<real>& tauCoeffs,
      const mfem::Vector& x0,
      const real tau0,
      const real h_) {
    const std::size_t N = static_cast<std::size_t>(params.N);
    if ((N < 4) || (xCoeffs.size() < N) || (tauCoeffs.size() < N) ||
        (!std::isfinite(h_)) || (h_ == 0.0)) {
      return 0.0;
    }
    const std::size_t dim = static_cast<std::size_t>(x0.Size());
    ld = N - 1;
    h = h_;
    // the scaled terms of the series: y_k = h^k x_k (x_0 the expansion point,
    // unscaled) and nu_k = h^k tau_k, so that the polynomial step is the sum
    // of the y_k and the Pade step a scan of their weights
    y.assign(N + 1, mfem::Vector(dim));
    nu.assign(N + 1, 0.0);
    y[0] = x0;
    nu[0] = tau0;
    real f = h_;
    for (std::size_t k = 1; k <= N; ++k) {
      y[k] = xCoeffs[k - 1];
      y[k] *= f;
      nu[k] = tauCoeffs[k - 1] * f;
      f *= h_;
    }
    // the orthogonalization of the scaled terms x_1 .. x_{N-1}: modified
    // Gram-Schmidt with reorthogonalization, the triangular factor R carrying
    // the projections. A degenerate term (a zero norm) aborts the build: the
    // approximant is undefined.
    Q.assign(ld, mfem::Vector(dim));
    R.assign(ld * ld, 0.0);
    for (std::size_t j = 0; j < ld; ++j) {
      mfem::Vector q = y[j + 1];
      for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t i = 0; i < j; ++i) {
          const real r = sys.dot(Q[i], q);
          R[i + j * ld] += r;
          q.Add(-r, Q[i]);
        }
      }
      const real nq = std::sqrt(sys.squaredNorm(q));
      if (!(nq > 0.0)) {
        return 0.0;
      }
      R[j + j * ld] = nq;
      q *= 1.0 / nq;
      Q[j] = q;
    }
    // the [N/N-1] approximant: the projection of the highest term y_N on the
    // span of y_1 .. y_{N-1} is the right-hand side of its denominator
    std::vector<real> c(ld + 1, 0.0);
    for (std::size_t i = 0; i < ld; ++i) {
      c[i] = sys.dot(Q[i], y[N]);
    }
    if (!denominator(R, ld, static_cast<int>(ld), c, dN)) {
      return 0.0;
    }
    // the [N-1/N-1] approximant: the projection of y_{N-1} on the same span
    // is the column ld-1 of the triangular factor
    for (std::size_t i = 0; i + 1 < ld; ++i) {
      c[i] = R[i + (ld - 1) * ld];
    }
    if (!denominator(R, ld, static_cast<int>(ld) - 1, c, dM)) {
      return 0.0;
    }
    // the scan of the step length: the largest t in [1, tMax] for which the
    // denominators stay positive on the segment and the two approximants
    // agree within the tolerance, |P_N(t) - P_{N-1}(t)| <= tol |P_N(t) - x_0|
    real t_ok = 0.0;
    for (real t = 1.0; t <= params.tMax; t *= params.tRatio) {
      const real t0 = (t == 1.0) ? 0.0 : t / params.tRatio;
      const int samples = (t == 1.0) ? 50 : 8;
      auto positive = true;
      for (int k = 0; k <= samples && positive; ++k) {
        const real s = t0 + (t - t0) * static_cast<real>(k) / samples;
        if ((den(dN, static_cast<int>(ld), s) <= 0.0) ||
            (den(dM, static_cast<int>(ld) - 1, s) <= 0.0)) {
          positive = false;
        }
      }
      if (!positive) {
        break;
      }
      std::vector<real> w(ld + 1, 0.0), wp(ld + 1, 0.0);
      weights(dN, static_cast<int>(ld), t, w);
      weights(dM, static_cast<int>(ld) - 1, t, wp);
      wp[ld] = 0.0;
      std::vector<real> diff(ld + 1, 0.0);
      for (std::size_t i = 1; i <= ld; ++i) {
        diff[i] = w[i] - wp[i];
      }
      const real difference = norm(R, ld, static_cast<int>(ld), diff);
      if (!(difference <= params.tol * norm(R, ld, static_cast<int>(ld), w))) {
        break;
      }
      t_ok = t;
    }
    return t_ok;
  }  // end of InteriorPointContactANMPade::build

  InteriorPointContactANMPade::Result InteriorPointContactANMPade::eval(
      real t) const {
    const int L = static_cast<int>(ld);
    std::vector<real> w(ld + 1, 0.0);
    weights(dN, L, t, w);
    Result res;
    res.t = t;
    // the state: x_0 plus the weighted higher terms
    res.x = y[0];
    for (std::size_t i = 1; i <= ld; ++i) {
      res.x.Add(w[i], y[i]);
    }
    // the barrier and its derivative with respect to the path parameter (the
    // central difference of the weighted barrier terms)
    real m = nu[0];
    for (std::size_t i = 1; i <= ld; ++i) {
      m += w[i] * nu[i];
    }
    res.tau = m;
    const real e = 1e-6;
    std::vector<real> wp(ld + 1, 0.0);
    real m_plus = nu[0], m_minus = nu[0];
    weights(dN, L, t * (1.0 + e), wp);
    for (std::size_t i = 1; i <= ld; ++i) {
      m_plus += wp[i] * nu[i];
    }
    weights(dN, L, t * (1.0 - e), wp);
    for (std::size_t i = 1; i <= ld; ++i) {
      m_minus += wp[i] * nu[i];
    }
    res.tauDer = (m_plus - m_minus) / (2.0 * e * t * h);
    return res;
  }  // end of InteriorPointContactANMPade::eval

}  // end of namespace mfem_mgis