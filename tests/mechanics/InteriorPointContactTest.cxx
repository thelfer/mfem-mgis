/*!
 * \file   tests/mechanics/InteriorPointContactTest.cxx
 * \brief  Tests of the `InteriorPointContact` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/vector.hpp>

using namespace mfem_mgis;

namespace {

  // a deterministic strictly diagonally dominant symmetric positive
  // definite matrix of the size of the reduced system
  mfem::DenseMatrix makeSpd(const int nd, const int seed) {
    mfem::DenseMatrix W(nd, nd);
    for (int i = 0; i < nd; ++i) {
      for (int j = 0; j < nd; ++j) {
        const int a = std::min(i, j);
        const int b = std::max(i, j);
        W(i, j) = (i == j) ? static_cast<real>(2 * nd + 1)
                           : static_cast<real>(
                                 (1 + (a * 13 + b * 29 + seed * 7) % 5) - 3) /
                                 10.0;
      }
    }
    return W;
  }

  // a deterministic unit tangent direction pattern in the tangent space
  // of dimension d - 1
  std::vector<real> tangentPattern(const int i, const int d) {
    std::vector<real> v(d - 1, 0.0);
    real norm = 0.0;
    for (int k = 0; k < d - 1; ++k) {
      v[k] = std::sin(1.0 + 0.7 * (i + 1) * (k + 2));
      norm += v[k] * v[k];
    }
    norm = std::sqrt(norm);
    for (int k = 0; k < d - 1; ++k) {
      v[k] /= norm;
    }
    return v;
  }

  struct ConstructedProblem {
    mfem::DenseMatrix W;
    mfem::Vector q;
    std::vector<real> rt_star;
    std::vector<real> wt_star;
    std::vector<real> s_star;
    std::vector<std::string> states;
    int n = 0;
    int d = 2;
  };

  // the manufactured problem: a state is prescribed per node and the
  // gap-driven term is derived from the equilibrium, so that the
  // prescribed state is an exact solution of the SOCCP:
  //   stick:    rt = (p, t), |t| = p/2 (interior), wt = 0, s = 0
  //   slip:     rt = (p, -p mhat), wt = (w0, w0 mhat), s = w0
  //   take-off: rt = 0, wt = (1.5 |m|, m), s = |m|
  ConstructedProblem construct(const std::vector<std::string>& states,
                               const int d,
                               const int seed) {
    ConstructedProblem cp;
    cp.n = static_cast<int>(states.size());
    cp.d = d;
    cp.states = states;
    const int nd = cp.n * d;
    cp.W = makeSpd(nd, seed);
    cp.rt_star.assign(nd, 0.0);
    cp.wt_star.assign(nd, 0.0);
    cp.s_star.assign(cp.n, 0.0);
    for (int i = 0; i < cp.n; ++i) {
      const std::vector<real> v = tangentPattern(i, d);
      real vnorm = 0.0;
      for (int k = 0; k < d - 1; ++k) {
        vnorm += v[k] * v[k];
      }
      vnorm = std::sqrt(vnorm);
      if (states[i] == "stick") {
        const real p = 1.0 + 0.3 * i;
        cp.rt_star[i * d + 0] = p;
        for (int k = 0; k < d - 1; ++k) {
          cp.rt_star[i * d + 1 + k] = 0.5 * p * v[k] / vnorm;
        }
      } else if (states[i] == "slip") {
        const real w0 = 0.8 + 0.2 * i;
        const real p = 1.3 * w0;
        cp.rt_star[i * d + 0] = p;
        for (int k = 0; k < d - 1; ++k) {
          cp.rt_star[i * d + 1 + k] = -p * v[k] / vnorm;
        }
        cp.wt_star[i * d + 0] = w0;
        for (int k = 0; k < d - 1; ++k) {
          cp.wt_star[i * d + 1 + k] = w0 * v[k] / vnorm;
        }
        cp.s_star[i] = w0;
      } else {  // take-off
        real mnorm = 0.0;
        std::vector<real> m(d - 1);
        for (int k = 0; k < d - 1; ++k) {
          m[k] = v[k] * (0.3 + 0.1 * i);
          mnorm += m[k] * m[k];
        }
        mnorm = std::sqrt(mnorm);
        cp.wt_star[i * d + 0] = 1.5 * mnorm;
        for (int k = 0; k < d - 1; ++k) {
          cp.wt_star[i * d + 1 + k] = m[k];
        }
        cp.s_star[i] = mnorm;
      }
    }
    // q = wt* - W rt* - E s*
    cp.q.SetSize(nd);
    for (int i = 0; i < nd; ++i) {
      real s = cp.wt_star[i];
      for (int j = 0; j < nd; ++j) {
        s -= cp.W(i, j) * cp.rt_star[j];
      }
      if ((i % d) == 0) {
        s -= cp.s_star[i / d];
      }
      cp.q[i] = s;
    }
    return cp;
  }

  // the classification of the state at a node (the disjunctive law):
  // absolute thresholds, the take-off solution being the cone apex
  std::string stateOf(const std::vector<real>& rt,
                      const std::vector<real>& wt,
                      const int d,
                      const real tol = 1e-9) {
    real maxrt = std::abs(rt[0]);
    for (int k = 1; k < d; ++k) {
      maxrt = std::max(maxrt, std::abs(rt[k]));
    }
    if ((rt[0] < tol) && (maxrt < tol)) {
      return "take-off";
    }
    real mnorm = 0.0;
    for (int k = 1; k < d; ++k) {
      mnorm += wt[k] * wt[k];
    }
    if (std::sqrt(mnorm) < tol) {
      return "stick";
    }
    return "slip";
  }

  // the acceptance criterion (the specification, section 8): the
  // disjunctive law of the paper at the output
  bool lawCheck(const std::vector<real>& rt,
                const std::vector<real>& wt,
                const std::vector<real>& s,
                const int n,
                const int d,
                std::vector<std::string>& states,
                std::string& violations,
                const real tol = 1e-7) {
    bool ok = true;
    states.clear();
    violations.clear();
    for (int i = 0; i < n; ++i) {
      const std::vector<real> rt_i(rt.begin() + i * d,
                                   rt.begin() + (i + 1) * d);
      const std::vector<real> wt_i(wt.begin() + i * d,
                                   wt.begin() + (i + 1) * d);
      const real p = rt_i[0];
      real tnorm = 0.0;
      for (int k = 1; k < d; ++k) {
        tnorm += rt_i[k] * rt_i[k];
      }
      tnorm = std::sqrt(tnorm);
      const real w0 = wt_i[0];
      real mnorm = 0.0;
      for (int k = 1; k < d; ++k) {
        mnorm += wt_i[k] * wt_i[k];
      }
      mnorm = std::sqrt(mnorm);
      if (tnorm > p + tol * std::max(p, 1.0)) {
        ok = false;
        violations +=
            "node " + std::to_string(i) + ": reaction outside the cone; ";
      }
      if (mnorm > w0 + tol * std::max(w0, 1.0)) {
        ok = false;
        violations += "node " + std::to_string(i) +
                      ": kinematic vector outside the cone; ";
      }
      // the Jordan product vanishes, scaled as in the prototype
      std::vector<real> jp(d);
      InteriorPointContact::jprod(wt_i.data(), rt_i.data(), jp.data(), d);
      real jpmax = 0.0, wtmax = 0.0, rtmax = 0.0;
      for (int k = 0; k < d; ++k) {
        jpmax = std::max(jpmax, std::abs(jp[k]));
        wtmax = std::max(wtmax, std::abs(wt_i[k]));
        rtmax = std::max(rtmax, std::abs(rt_i[k]));
      }
      if (jpmax > tol * std::max(1.0, wtmax * rtmax)) {
        ok = false;
        violations += "node " + std::to_string(i) +
                      ": complementarity residual " + std::to_string(jpmax) +
                      "; ";
      }
      if (std::abs(s[i] - mnorm) > tol) {
        ok = false;
        violations += "node " + std::to_string(i) + ": s != |wt_T|; ";
      }
      if ((w0 - s[i]) < -tol) {
        ok = false;
        violations += "node " + std::to_string(i) + ": negative clearance; ";
      }
      states.push_back(stateOf(rt_i, wt_i, d));
    }
    return ok;
  }

  void splitSolution(const InteriorPointContact::Result& r,
                     const int n,
                     const int d,
                     std::vector<real>& rt,
                     std::vector<real>& wt,
                     std::vector<real>& s) {
    rt.assign(r.rt.GetData(), r.rt.GetData() + n * d);
    wt.assign(r.wt.GetData(), r.wt.GetData() + n * d);
    s.assign(r.s.GetData(), r.s.GetData() + n);
  }

}  // namespace

struct InteriorPointContactTest final : public tfel::tests::TestCase {
  InteriorPointContactTest()
      : tfel::tests::TestCase("MFEMMGIS", "InteriorPointContactTest") {
  }  // end of InteriorPointContactTest

  tfel::tests::TestResult execute() override {
    this->testJordanPrimitives();
    this->testConeStepBound();
    this->testConstructed({"stick"}, 3, 7);
    this->testConstructed({"slip"}, 3, 7);
    this->testConstructed({"take-off"}, 3, 7);
    this->testConstructed({"stick", "slip"}, 3, 11);
    this->testConstructed({"slip", "take-off"}, 2, 13);
    this->testConstructed({"stick", "slip", "stick"}, 3, 17);
    this->testConstructed({"stick", "slip"}, 2, 19);
    this->testBruteForceN1();
    this->testMuMapping();
    this->testTrace();
    return this->result;
  }  // end of execute

 private:
  void testJordanPrimitives() {
    // jprod(x, e) = x, e = (1, 0, ..., 0): the unit of the algebra
    std::vector<real> x{2.0, 0.3, -0.4};
    std::vector<real> e{1.0, 0.0, 0.0};
    std::vector<real> out(3);
    InteriorPointContact::jprod(x.data(), e.data(), out.data(), 3);
    TFEL_TESTS_CHECK_EQUAL(out[0], 2.0);
    TFEL_TESTS_CHECK_EQUAL(out[1], 0.3);
    TFEL_TESTS_CHECK_EQUAL(out[2], -0.4);
    // commutativity
    std::vector<real> y{1.5, -0.2, 0.7};
    std::vector<real> out2(3), out3(3);
    InteriorPointContact::jprod(x.data(), y.data(), out2.data(), 3);
    InteriorPointContact::jprod(y.data(), x.data(), out3.data(), 3);
    for (int k = 0; k < 3; ++k) {
      TFEL_TESTS_CHECK(std::abs(out2[k] - out3[k]) < 1e-14);
    }
    // det((1, 0.3, 0.4)) = 1 - 0.09 - 0.16 = 0.75
    std::vector<real> z{1.0, 0.3, 0.4};
    TFEL_TESTS_CHECK(
        std::abs(InteriorPointContact::coneDet(z.data(), 3) - 0.75) < 1e-14);
    // the 3-4-5 tangential norm
    std::vector<real> w{9.0, 3.0, 4.0};
    TFEL_TESTS_CHECK(
        std::abs(InteriorPointContact::tangentialNorm(w.data(), 3) - 5.0) <
        1e-14);
  }

  void testConeStepBound() {
    // the tangential outward step from (1, 0.5, 0): the bound lands on
    // the cone boundary at alpha = 0.5 and is maximal
    std::vector<real> x{1.0, 0.5, 0.0};
    std::vector<real> dx{0.0, 1.0, 0.0};
    const real alpha =
        InteriorPointContact::coneStepBound(x.data(), dx.data(), 1.0, 3);
    TFEL_TESTS_CHECK(std::abs(alpha - 0.5) < 1e-12);
    std::vector<real> y(3);
    for (int k = 0; k < 3; ++k) {
      y[k] = x[k] + alpha * dx[k];
    }
    TFEL_TESTS_CHECK(std::abs(InteriorPointContact::coneDet(y.data(), 3)) <
                     1e-9);
    // one step further leaves the cone
    for (int k = 0; k < 3; ++k) {
      y[k] = x[k] + (alpha * (1.0 + 1e-9)) * dx[k];
    }
    TFEL_TESTS_CHECK(InteriorPointContact::coneDet(y.data(), 3) < 0.0);
    // the negative normal direction from (2, 0, 0): the quadratic binds
    // at alpha = 2 (x0 reaches |xbar|), capped at 1
    std::vector<real> x2{2.0, 0.0, 0.0};
    std::vector<real> dx2{-1.0, 0.0, 0.0};
    const real alpha2 =
        InteriorPointContact::coneStepBound(x2.data(), dx2.data(), 1.0, 3);
    TFEL_TESTS_CHECK(std::abs(alpha2 - 1.0) < 1e-12);
    // the zero correction: the full step
    std::vector<real> zero(3, 0.0);
    TFEL_TESTS_CHECK(std::abs(InteriorPointContact::coneStepBound(
                                  x.data(), zero.data(), 1.0, 3) -
                              1.0) < 1e-14);
  }

  void testConstructed(const std::vector<std::string>& states,
                       const int d,
                       const int seed) {
    auto ctx = Context{};
    const ConstructedProblem cp = construct(states, d, seed);
    const int nd = cp.n * d;
    const auto r =
        InteriorPointContact::solve(ctx, cp.W, cp.q, cp.n, d, 1e-10,
                                    InteriorPointContact::Parameters{}, true);
    if (!r.converged) {
      std::cerr << "[constructed d=" << d << " seed=" << seed << "] not "
                << "converged: failure '" << r.failure << "', residual "
                << r.residual << ", iterations " << r.iterations << std::endl;
      for (const auto& info : r.trace) {
        std::cerr << "  it " << info.iteration << ": barrier " << info.barrier
                  << ", residual " << info.residual << ", min_det "
                  << info.min_det << std::endl;
      }
    }
    TFEL_TESTS_ASSERT(r.converged);
    std::vector<real> rt, wt, s;
    splitSolution(r, cp.n, d, rt, wt, s);
    std::vector<std::string> got;
    std::string violations;
    const bool ok_law = lawCheck(rt, wt, s, cp.n, d, got, violations);
    real dist = 0.0;
    for (int i = 0; i < nd; ++i) {
      dist = std::max(dist, std::abs(rt[i] - cp.rt_star[i]));
      dist = std::max(dist, std::abs(wt[i] - cp.wt_star[i]));
    }
    for (int i = 0; i < cp.n; ++i) {
      dist = std::max(dist, std::abs(s[i] - cp.s_star[i]));
    }
    const bool ok_states = (got == cp.states);
    if (!ok_law || !ok_states || (dist >= 1e-6)) {
      std::cerr << "[constructed d=" << d << " seed=" << seed << "] "
                << "converged " << r.converged << ", law " << ok_law
                << ", states " << ok_states << ", dist " << dist << ": "
                << violations << " got ";
      for (const auto& st : got) {
        std::cerr << st << " ";
      }
      std::cerr << "(expected ";
      for (const auto& st : cp.states) {
        std::cerr << st << " ";
      }
      std::cerr << ")" << std::endl;
    }
    TFEL_TESTS_CHECK(ok_law);
    TFEL_TESTS_CHECK(dist < 1e-6);
    TFEL_TESTS_CHECK(ok_states);
  }

  void testBruteForceN1() {
    // n = 1, d = 2: the five candidates of the specification, each solved
    // linearly and checked for feasibility; the IPM solution must match
    // the feasible one
    auto ctx = Context{};
    mfem::DenseMatrix W(2, 2);
    W(0, 0) = 2.0;
    W(0, 1) = 0.3;
    W(1, 0) = 0.3;
    W(1, 1) = 3.0;
    mfem::Vector q(2);
    q[0] = -0.2;
    q[1] = 0.7;
    struct Candidate {
      std::string name;
      std::vector<real> x;  // [rt (2); wt (2); s (1)]
      bool feasible;
    };
    std::vector<Candidate> cands;
    // take-off: rt = 0, wt = q + E s, s = |q_1|
    {
      const real s0 = std::abs(q[1]);
      std::vector<real> x{0.0, 0.0, q[0] + s0, q[1], s0};
      const bool feasible = (x[2] >= 0.0) && (std::abs(x[3]) <= x[2] + 1e-12);
      cands.push_back({"take-off", x, feasible});
    }
    // stick A: wt = 0, rt = -W^-1 q
    {
      const real det = W(0, 0) * W(1, 1) - W(0, 1) * W(1, 0);
      std::vector<real> rt{-(W(1, 1) * q[0] - W(0, 1) * q[1]) / det,
                           -(-W(1, 0) * q[0] + W(0, 0) * q[1]) / det};
      std::vector<real> x{rt[0], rt[1], 0.0, 0.0, 0.0};
      const bool feasible =
          (rt[0] >= 0.0) && (std::abs(rt[1]) <= rt[0] + 1e-12);
      cands.push_back({"stick(wt=0)", x, feasible});
    }
    // stick B: rt = 0, wt = q: requires q_1 = 0 and q_0 >= 0
    {
      std::vector<real> x{0.0, 0.0, q[0], q[1], 0.0};
      const bool feasible = (std::abs(q[1]) < 1e-12) && (q[0] >= 0.0);
      cands.push_back({"stick(rt=0)", x, feasible});
    }
    // slip c > 0: rt = (c, c), wt = (w0, -w0), s = w0
    {
      // c (W_00 + W_01) = -q_0; c (W_10 + W_11) + w0 = -q_1
      const real c = -q[0] / (W(0, 0) + W(0, 1));
      const real w0 = -q[1] - c * (W(1, 0) + W(1, 1));
      std::vector<real> x{c, c, w0, -w0, w0};
      const bool feasible = (c > 0.0) && (w0 >= 0.0);
      cands.push_back({"slip+", x, feasible});
    }
    // slip c < 0: rt = (-c, c), wt = (w0, w0), s = w0
    {
      // c (-W_00 + W_01) = -q_0; c (-W_10 + W_11) - w0 = -q_1
      const real c = -q[0] / (-W(0, 0) + W(0, 1));
      const real w0 = c * (-W(1, 0) + W(1, 1)) + q[1];
      std::vector<real> x{-c, c, w0, w0, w0};
      const bool feasible = (c < 0.0) && (w0 >= 0.0);
      cands.push_back({"slip-", x, feasible});
    }
    int n_feasible = 0;
    for (const auto& c : cands) {
      if (c.feasible) {
        ++n_feasible;
      }
    }
    TFEL_TESTS_CHECK(n_feasible > 0);
    const auto r = InteriorPointContact::solve(ctx, W, q, 1, 2, 1e-12);
    TFEL_TESTS_ASSERT(r.converged);
    std::vector<real> rt, wt, s;
    splitSolution(r, 1, 2, rt, wt, s);
    std::vector<real> x{rt[0], rt[1], wt[0], wt[1], s[0]};
    real best = 1e30;
    std::string best_name;
    for (const auto& c : cands) {
      if (!c.feasible) {
        continue;
      }
      real dist = 0.0;
      for (int k = 0; k < 5; ++k) {
        dist = std::max(dist, std::abs(x[k] - c.x[k]));
      }
      if (dist < best) {
        best = dist;
        best_name = c.name;
      }
    }
    TFEL_TESTS_CHECK(best < 1e-6);
    TFEL_TESTS_CHECK(best_name == "slip-");
  }

  void testMuMapping() {
    // the mu rescaling mapping: a physical slip problem (P = 2, mu = 0.3,
    // slip (0.5, 0.1), d = 3), resolved on the rescaled problem (mu = 1
    // cone) and mapped back: the saturation, the opposite direction and
    // the scalar complementarity in physical units
    auto ctx = Context{};
    const real mu = 0.3, P = 2.0;
    const std::vector<real> sigma{0.5, 0.1};
    const real snorm = std::sqrt(sigma[0] * sigma[0] + sigma[1] * sigma[1]);
    const std::vector<real> rt{P, -P * sigma[0] / snorm, -P * sigma[1] / snorm};
    const std::vector<real> wt{mu * snorm, mu * sigma[0], mu * sigma[1]};
    const std::vector<real> s{mu * snorm};
    const int d = 3;
    mfem::DenseMatrix W = makeSpd(d, 41);
    mfem::Vector q(d);
    for (int i = 0; i < d; ++i) {
      real v = wt[i];
      for (int j = 0; j < d; ++j) {
        v -= W(i, j) * rt[j];
      }
      if (i == 0) {
        v -= s[0];
      }
      q[i] = v;
    }
    const auto r = InteriorPointContact::solve(ctx, W, q, 1, d, 1e-12);
    TFEL_TESTS_ASSERT(r.converged);
    std::vector<real> rt_o, wt_o, s_o;
    splitSolution(r, 1, d, rt_o, wt_o, s_o);
    // map back: T = mu rt_T; sigma = wt_T / mu; gamma = wt_0 - s
    const std::vector<real> T{mu * rt_o[1], mu * rt_o[2]};
    const std::vector<real> sig{wt_o[1] / mu, wt_o[2] / mu};
    const real gamma = wt_o[0] - s_o[0];
    const real P_o = rt_o[0];
    const real sn = std::sqrt(sig[0] * sig[0] + sig[1] * sig[1]);
    TFEL_TESTS_CHECK(std::abs(std::sqrt(T[0] * T[0] + T[1] * T[1]) - mu * P_o) <
                     1e-6);
    TFEL_TESTS_CHECK(T[0] * sig[0] + T[1] * sig[1] < 0.0);
    const real par = std::sqrt(
        (T[0] + mu * P_o * sig[0] / sn) * (T[0] + mu * P_o * sig[0] / sn) +
        (T[1] + mu * P_o * sig[1] / sn) * (T[1] + mu * P_o * sig[1] / sn));
    TFEL_TESTS_CHECK(par < 1e-6);
    TFEL_TESTS_CHECK(std::abs((gamma + mu * sn) * P_o + T[0] * sig[0] +
                              T[1] * sig[1]) < 1e-6);
    TFEL_TESTS_CHECK(gamma > -1e-7);
  }

  void testTrace() {
    // the iteration trace: the iterates are strictly interior at every
    // iteration, the residual converges and the iteration count is
    // bounded
    auto ctx = Context{};
    const ConstructedProblem cp = construct({"stick", "slip"}, 3, 11);
    const auto r =
        InteriorPointContact::solve(ctx, cp.W, cp.q, cp.n, 3, 1e-12,
                                    InteriorPointContact::Parameters{}, true);
    TFEL_TESTS_ASSERT(r.converged);
    TFEL_TESTS_CHECK(!r.trace.empty());
    TFEL_TESTS_CHECK(r.trace.size() <= 50u);
    for (const auto& info : r.trace) {
      TFEL_TESTS_CHECK(info.min_det > 0.0);
    }
    TFEL_TESTS_CHECK(r.trace.back().residual <= 1e-12);
    TFEL_TESTS_CHECK(r.trace.front().barrier > r.trace.back().barrier);
  }
};

TFEL_TESTS_GENERATE_PROXY(InteriorPointContactTest, "InteriorPointContactTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointContactTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main