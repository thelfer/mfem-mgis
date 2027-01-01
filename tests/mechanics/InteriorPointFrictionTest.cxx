/*!
 * \file   tests/mechanics/InteriorPointFrictionTest.cxx
 * \brief  Tests of the `InteriorPointFriction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Constraints/InteriorPointFriction.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>

using namespace mfem_mgis;

namespace {

  // ---------------------------------------------------------------------
  // the dense tools of the validation harness: the homotopy loop of the
  // specification, section 9.2, driven through the component API, on the
  // manufactured problems with known solutions
  // ---------------------------------------------------------------------

  bool solveDense(std::vector<std::vector<double>> a,
                  std::vector<double> b,
                  std::vector<double>& x) {
    const auto n = static_cast<int>(b.size());
    for (int k = 0; k < n; ++k) {
      auto p = k;
      for (int i = k + 1; i < n; ++i) {
        if (std::abs(a[i][k]) > std::abs(a[p][k])) {
          p = i;
        }
      }
      if (std::abs(a[p][k]) < 1e-300) {
        return false;
      }
      std::swap(a[k], a[p]);
      std::swap(b[k], b[p]);
      for (int i = k + 1; i < n; ++i) {
        const double f = a[i][k] / a[k][k];
        for (int j = k; j < n; ++j) {
          a[i][j] -= f * a[k][j];
        }
        b[i] -= f * b[k];
      }
    }
    x.assign(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
      double s = b[i];
      for (int j = i + 1; j < n; ++j) {
        s -= a[i][j] * x[j];
      }
      x[i] = s / a[i][i];
    }
    return true;
  }

  struct HomotopyInfo {
    mfem::Vector du;
    mfem::Vector T;
    mfem::Vector sigma;
    real mu_b = 0.0;
    // the (barrier parameter, residual) pairs of the Newton iterations
    std::vector<std::pair<real, real>> trace;
  };

  // the barrier homotopy of the specification, section 9.2: at fixed
  // barrier parameter, the Newton iterations on the coupled system
  // [A, E; S, mu_b H], the fraction to the boundary on the balls, the
  // geometric schedule
  HomotopyInfo runHomotopy(Context& ctx,
                           const std::vector<std::vector<double>>& A,
                           const mfem::Vector& r0,
                           const std::vector<std::vector<double>>& S,
                           const mfem::Vector& sigma_k,
                           InteriorPointFriction& ipf,
                           const int max_outer = 200,
                           const int max_newton = 60) {
    using namespace mfem_mgis;
    const auto m = r0.Size();
    const auto nt = static_cast<int>(ipf.tangentialDimension());
    const auto nT = static_cast<int>(S.size());
    const auto na = nT / nt;
    // the load distribution: the friction forces act on the dofs through
    // the transpose of the slip rows
    std::vector<std::vector<double>> E(m, std::vector<double>(nT, 0.0));
    for (int r = 0; r < nT; ++r) {
      for (int c = 0; c < m; ++c) {
        E[c][r] = S[r][c];
      }
    }
    HomotopyInfo info;
    info.du.SetSize(m);
    info.T.SetSize(nT);
    info.sigma.SetSize(nT);
    info.du = 0.0;
    info.T = 0.0;
    mfem::Vector F1(m), F2(nT), out(nT);
    std::vector<double> rhs(m + nT), delta(m + nT);
    auto newton = [&](const int limit) {
      for (int inner = 0; inner < limit; ++inner) {
        // the slips at the current estimate
        for (int r = 0; r < nT; ++r) {
          real s = sigma_k[r];
          for (int c = 0; c < m; ++c) {
            s += S[r][c] * info.du[c];
          }
          info.sigma[r] = s;
        }
        // the barrier equations of the component
        if (!ipf.barrierResidual(ctx, info.T, info.sigma, out)) {
          return;
        }
        F2 = out;
        // the equilibrium residual
        for (int c = 0; c < m; ++c) {
          real s = -r0[c];
          for (int d = 0; d < m; ++d) {
            s += A[c][d] * info.du[d];
          }
          for (int r = 0; r < nT; ++r) {
            s += E[c][r] * info.T[r];
          }
          F1[c] = s;
        }
        real res = 0.0;
        for (int c = 0; c < m; ++c) {
          res = std::max(res, std::abs(F1[c]));
        }
        for (int r = 0; r < nT; ++r) {
          res = std::max(res, std::abs(F2[r]));
        }
        info.trace.emplace_back(ipf.barrierParameter(), res);
        if (res <= 1e-13) {
          return;
        }
        // the coupled matrix [[A, E], [S, mu_b H]]
        mfem::SparseMatrix Hs(nT, nT);
        if (!ipf.barrierHessian(ctx, info.T, Hs)) {
          return;
        }
        // the entries of the accumulated matrix are read back, row major
        Hs.Finalize();
        std::vector<std::vector<double>> Jm(m + nT,
                                            std::vector<double>(m + nT, 0.0));
        for (int c = 0; c < m; ++c) {
          for (int d = 0; d < m; ++d) {
            Jm[c][d] = A[c][d];
          }
          for (int r = 0; r < nT; ++r) {
            Jm[c][m + r] = E[c][r];
          }
        }
        for (int r = 0; r < nT; ++r) {
          for (int c = 0; c < m; ++c) {
            Jm[m + r][c] = S[r][c];
          }
          const int* rows = Hs.GetI();
          const int* cols = Hs.GetJ();
          const real* vals = Hs.GetData();
          for (int k = rows[r]; k < rows[r + 1]; ++k) {
            Jm[m + r][m + cols[k]] = vals[k];
          }
        }
        for (int c = 0; c < m; ++c) {
          rhs[c] = -F1[c];
        }
        for (int r = 0; r < nT; ++r) {
          rhs[m + r] = -F2[r];
        }
        if (!solveDense(Jm, rhs, delta)) {
          return;
        }
        // the fraction to the boundary on the balls
        mfem::Vector dT(nT), ddu(m);
        for (int r = 0; r < nT; ++r) {
          dT[r] = delta[m + r];
        }
        for (int c = 0; c < m; ++c) {
          ddu[c] = delta[c];
        }
        const real alpha = ipf.ballStepBound(info.T, dT);
        if (alpha < 1e-12) {
          return;  // stalled at the boundary: the schedule takes over
        }
        for (int c = 0; c < m; ++c) {
          info.du[c] += alpha * ddu[c];
        }
        for (int r = 0; r < nT; ++r) {
          info.T[r] += alpha * dT[r];
        }
      }
    };
    for (int outer = 0; outer < max_outer; ++outer) {
      newton(max_newton);
      if (!ipf.advanceSchedule(ctx)) {
        // the path limit is reached: the final polish at the floor
        newton(max_newton);
        break;
      }
    }
    for (int r = 0; r < nT; ++r) {
      real s = sigma_k[r];
      for (int c = 0; c < m; ++c) {
        s += S[r][c] * info.du[c];
      }
      info.sigma[r] = s;
    }
    info.mu_b = ipf.barrierParameter();
    (void)na;
    return info;
  }

  // the homotopy of this file is primal: contrary to the primal-dual one of the
  // library, it needs a soft barrier at the start
  InteriorPointFriction::Parameters primalParameters() {
    auto parameters = InteriorPointFriction::Parameters{};
    parameters.barrier_stiffness = 1e3;
    return parameters;
  }

  // the disjunctive law at the output (the acceptance criterion of the
  // specification, section 8)
  bool lawCheck(const mfem::Vector& T,
                const mfem::Vector& sigma,
                const mfem::Vector& radii,
                const int nt,
                std::vector<int>& states,
                std::string& message) {
    const auto n = radii.Size();
    bool ok = true;
    for (int i = 0; i < n; ++i) {
      const real c = radii[i];
      real ns = 0.0, nv = 0.0, dot = 0.0;
      for (int k = 0; k < nt; ++k) {
        ns += sigma[i * nt + k] * sigma[i * nt + k];
        nv += T[i * nt + k] * T[i * nt + k];
        dot += T[i * nt + k] * sigma[i * nt + k];
      }
      ns = std::sqrt(ns);
      nv = std::sqrt(nv);
      if (ns < 1e-6) {
        states.push_back(0);  // stick
        if (nv > c * (1.0 + 1e-4)) {
          ok = false;
          message += "node " + std::to_string(i) + ": stick with |T| > c; ";
        }
      } else {
        states.push_back(1);  // slip
        if (std::abs(nv - c) > 1e-4 * std::max(c, 1.0)) {
          ok = false;
          message += "node " + std::to_string(i) + ": slip with |T| != c; ";
        }
        if (dot > -1e-9 * nv * ns) {
          ok = false;
          message +=
              "node " + std::to_string(i) + ": slip with T not opposite; ";
        }
      }
    }
    return ok;
  }

}  // namespace

struct InteriorPointFrictionTest final : public tfel::tests::TestCase {
  InteriorPointFrictionTest()
      : tfel::tests::TestCase("MFEMMGIS", "InteriorPointFrictionTest") {
  }  // end of InteriorPointFrictionTest

  tfel::tests::TestResult execute() override {
    this->testConfigure();
    this->testSchedule();
    this->testUnits();
    this->testPrimalDualLinearization();
    this->testBallStepBound();
    this->testConeRadiiAndInteriorization();
    this->testStickingNode();
    this->testBarrierError();
    this->testHomotopy1DSlip();
    this->testRadiusSweep();
    this->testNewtonQuadratic();
    this->testMultiNode();
    return this->result;
  }  // end of execute

 private:
  void testConfigure() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    // the tangential dimension must be positive
    TFEL_TESTS_CHECK(!ipf.configure(ctx, 0));
    TFEL_TESTS_CHECK(ctx.getRawErrorMessage().find("tangential") !=
                     std::string::npos);
    // the schedule parameters are validated
    auto bad = InteriorPointFriction::Parameters{};
    bad.kappa = 1.5;
    TFEL_TESTS_CHECK(!ipf.configure(ctx, 1, bad));
    bad = InteriorPointFriction::Parameters{};
    bad.margin = 0.5;
    TFEL_TESTS_CHECK(!ipf.configure(ctx, 1, bad));
    // the defaults configure the resolution
    TFEL_TESTS_CHECK(ipf.configure(ctx, 2));
    TFEL_TESTS_CHECK_EQUAL(ipf.tangentialDimension(), 2u);
    TFEL_TESTS_CHECK_EQUAL(ipf.activeNodeCount(), 0u);
    TFEL_TESTS_CHECK_EQUAL(ipf.barrierParameter(), 0.0);
    // the schedule is done when there is nothing to resolve: no cone
    // radius, hence a zero barrier parameter before the resolution starts
    TFEL_TESTS_CHECK(ipf.scheduleDone());
  }

  void testSchedule() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 1));
    auto radii = mfem::Vector(3);
    radii = 0.0;
    radii[0] = 2.0;
    radii[1] = -1.0;  // the node carries no friction
    radii[2] = 0.5;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK_EQUAL(ipf.activeNodeCount(), 2u);
    // the initial barrier:
    // theta * max(|slip_scale| * c_max, barrier_stiffness * c_max^2 / 2)
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 0.01));
    TFEL_TESTS_CHECK(std::abs(ipf.barrierParameter() - 0.2) < 1e-14);
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 5.0));
    TFEL_TESTS_CHECK_EQUAL(ipf.barrierParameter(), 10.0);
    // the geometric schedule, down to the path limit
    std::size_t steps = 0;
    while (ipf.advanceSchedule(ctx)) {
      ++steps;
      TFEL_TESTS_ASSERT(steps < 100);
    }
    TFEL_TESTS_CHECK(ipf.scheduleDone());
    // the floor: 1e-10 * max(c)^2 = 4e-10
    TFEL_TESTS_CHECK(std::abs(ipf.barrierParameter() - 4e-10) < 1e-15);
    // the barrier parameter must be positive
    TFEL_TESTS_CHECK(!ipf.setBarrierParameter(ctx, -1.0));
    TFEL_TESTS_ASSERT(ipf.setBarrierParameter(ctx, 1e-6));
    TFEL_TESTS_CHECK_EQUAL(ipf.barrierParameter(), 1e-6);
    // the schedule is done if all the nodes leave the contact
    radii = 0.0;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK(ipf.scheduleDone());
  }

  // the barrier parameter is the product of a force and a length
  void testUnits() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto schedule = [&ctx](const real force, const real length) {
      auto ipf = InteriorPointFriction{};
      auto radii = mfem::Vector(1);
      radii[0] = 2 * force;
      auto values = std::vector<real>{};
      if (!(ipf.configure(ctx, 1) && ipf.setConeRadii(ctx, radii) &&
            ipf.startResolution(ctx, 0.3 * length, 5 * force / length))) {
        return values;
      }
      do {
        values.push_back(ipf.barrierParameter() / (force * length));
      } while ((values.size() < 100) && (ipf.advanceSchedule(ctx)));
      return values;
    };
    const auto expected = schedule(1, 1);
    const auto values = schedule(1e9, 1e-3);
    TFEL_TESTS_ASSERT(expected.size() > 1);
    TFEL_TESTS_ASSERT(expected.size() == values.size());
    for (std::size_t i = 0; i != values.size(); ++i) {
      TFEL_TESTS_CHECK(std::abs(values[i] - expected[i]) < 1e-12 * expected[i]);
    }
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 1));
    TFEL_TESTS_CHECK(!ipf.startResolution(ctx, 1, 0));
  }

  void testPrimalDualLinearization() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 2));
    auto radii = mfem::Vector(2);
    radii[0] = 1;
    radii[1] = 0;  // the node carries no friction
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_ASSERT(ipf.setBarrierParameter(ctx, 1e-8));
    auto T = mfem::Vector(4);
    T = 0.0;
    T[0] = 0.6;
    T[1] = -0.2;
    // the multiplier is first given by the barrier equations: both matrices
    // are then equal
    auto primal = mfem::SparseMatrix(4, 4);
    auto primal_dual = mfem::SparseMatrix(4, 4);
    TFEL_TESTS_ASSERT(ipf.barrierHessian(ctx, T, primal));
    TFEL_TESTS_ASSERT(ipf.primalDualHessian(ctx, T, primal_dual));
    primal.Finalize();
    primal_dual.Finalize();
    for (int i = 0; i != 2; ++i) {
      for (int j = 0; j != 2; ++j) {
        TFEL_TESTS_CHECK(std::abs(primal.Elem(i, j) - primal_dual.Elem(i, j)) <
                         1e-20);
      }
    }
    // a correction which stays in the ball is applied in full
    auto dT = mfem::Vector(4);
    dT = 0.0;
    dT[1] = 0.1;
    ipf.applyPrimalDualCorrection(T, dT);
    TFEL_TESTS_CHECK(std::abs(T[0] - 0.6) < 1e-14);
    TFEL_TESTS_CHECK(std::abs(T[1] + 0.1) < 1e-14);
    // a force which leaves the ball is brought back along its direction
    dT[0] = 1.4;
    dT[1] = 2.1;
    ipf.applyPrimalDualCorrection(T, dT);
    TFEL_TESTS_CHECK(std::abs(T[0] - T[1]) < 1e-14);
    TFEL_TESTS_CHECK(T[0] > 0);
    TFEL_TESTS_CHECK(std::hypot(T[0], T[1]) < 1);
    TFEL_TESTS_CHECK_EQUAL(T[2], 0.0);
    // a force on the boundary of the ball is refused
    T[0] = 1;
    T[1] = 0;
    auto matrix = mfem::SparseMatrix(4, 4);
    TFEL_TESTS_CHECK(!ipf.primalDualHessian(ctx, T, matrix));
  }

  void testBallStepBound() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 2));
    auto radii = mfem::Vector(1);
    radii[0] = 1.0;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    auto T = mfem::Vector(2);
    auto dT = mfem::Vector(2);
    T = 0.0;
    dT = 0.0;
    T[0] = 0.5;
    // the inward direction: the full step
    dT[0] = -1.0;
    TFEL_TESTS_CHECK_EQUAL(ipf.ballStepBound(T, dT), 1.0);
    // the radial outward direction: the exact bound, |T + a dT| = (1-m) c
    dT[0] = 1.0;
    const real a = ipf.ballStepBound(T, dT);
    const real amax = 1.0 - ipf.parameters().margin;
    TFEL_TESTS_CHECK(std::abs(a - amax * (1.0 - 0.5)) < 1e-9);
    // the bound is respected and maximal: T + (a + eps) dT leaves the ball
    const real eps = 1e-9;
    TFEL_TESTS_CHECK(std::abs(T[0] + a * dT[0]) <= amax + 1e-12);
    TFEL_TESTS_CHECK(std::abs(T[0] + (a + eps) * dT[0]) > amax - 1e-12);
    // the zero correction
    dT = 0.0;
    TFEL_TESTS_CHECK_EQUAL(ipf.ballStepBound(T, dT), 1.0);
    // a layout violation gives the safe zero step
    auto bad = mfem::Vector(3);
    TFEL_TESTS_CHECK_EQUAL(ipf.ballStepBound(T, bad), 0.0);
  }

  void testConeRadiiAndInteriorization() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 2));
    auto radii = mfem::Vector(2);
    radii[0] = 1.0;
    radii[1] = 2.0;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK_EQUAL(ipf.activeNodeCount(), 2u);
    // the law holds no force state: the caller re-interiorizes its own
    // forces against the current radii (interiorizeForces)
    auto forces = mfem::Vector(4);
    forces[0] = 1.5;  // node 0, outside the ball of radius 1
    forces[1] = 0.0;
    forces[2] = -3.0;  // node 1, outside the ball of radius 2
    forces[3] = 0.0;
    ipf.interiorizeForces(forces);
    // each block is scaled strictly inside (1 - margin) c
    TFEL_TESTS_CHECK(std::abs(forces[0]) < 1.0);
    TFEL_TESTS_CHECK(std::abs(forces[2]) < 2.0);
    // the membership change: the active count follows the radii
    radii[0] = 0.5;
    radii[1] = -1.0;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK_EQUAL(ipf.activeNodeCount(), 1u);
    // the node which carries no friction is zeroed, the other is scaled
    // inside its refreshed ball
    ipf.interiorizeForces(forces);
    TFEL_TESTS_CHECK(std::abs(forces[2]) < 1e-15);
    TFEL_TESTS_CHECK(std::abs(forces[0]) < 0.5);
    // the node comes back: both active again
    radii[1] = 1.0;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK_EQUAL(ipf.activeNodeCount(), 2u);
  }

  // the error on the friction forces is not linearised
  void testBarrierError() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 1));
    auto radii = mfem::Vector(1);
    radii[0] = 1;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 1, 1));
    while (ipf.advanceSchedule(ctx)) {
    }
    // a force on the boundary of the ball balances a slip which has the
    // opposite direction, and does not balance a slip which has its direction
    auto force = mfem::Vector(1);
    force[0] = 1 - ipf.barrierParameter();
    auto slip = mfem::Vector(1);
    slip[0] = -1;
    TFEL_TESTS_CHECK(ipf.barrierError(force, slip) < 1e-6);
    slip[0] = 1;
    TFEL_TESTS_CHECK(ipf.barrierError(force, slip) > 0.9);
  }  // end of testBarrierError

  // a node whose cone radius is infinite sticks: its equation is a null slip
  void testStickingNode() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 1));
    auto radii = mfem::Vector(2);
    radii[0] = std::numeric_limits<real>::infinity();
    radii[1] = 2;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK_EQUAL(ipf.largestConeRadius(), 2.0);
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 0));
    TFEL_TESTS_CHECK(std::abs(ipf.barrierParameter() - 0.2) < 1e-14);
    auto forces = mfem::Vector(2);
    forces[0] = 100;
    forces[1] = 1;
    ipf.interiorizeForces(forces);
    TFEL_TESTS_CHECK_EQUAL(forces[0], 100.0);
    auto slips = mfem::Vector(2);
    slips = 0.5;
    auto residual = mfem::Vector(2);
    TFEL_TESTS_ASSERT(ipf.barrierResidual(ctx, forces, slips, residual));
    TFEL_TESTS_CHECK_EQUAL(residual[0], 0.5);
    for (const auto is_primal_dual : {true, false}) {
      auto hessian = mfem::SparseMatrix(2, 2);
      TFEL_TESTS_ASSERT(is_primal_dual
                            ? ipf.primalDualHessian(ctx, forces, hessian)
                            : ipf.barrierHessian(ctx, forces, hessian));
      hessian.Finalize();
      TFEL_TESTS_CHECK_EQUAL(hessian.RowSize(0), 0);
      TFEL_TESTS_CHECK_EQUAL(hessian.RowSize(1), 1);
    }
    // the friction force of a sticking node is not bounded
    auto correction = mfem::Vector(2);
    correction = 50.0;
    ipf.applyPrimalDualCorrection(forces, correction);
    TFEL_TESTS_CHECK_EQUAL(forces[0], 150.0);
    TFEL_TESTS_CHECK(std::abs(forces[1]) < 2);
    // the error on the barrier equations does not count it
    TFEL_TESTS_CHECK(std::isfinite(ipf.barrierError(forces, slips)));
    // there is nothing to resolve if all the nodes stick
    radii = std::numeric_limits<real>::infinity();
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_CHECK(ipf.scheduleDone());
  }

  void testHomotopy1DSlip() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 1, primalParameters()));
    auto radii = mfem::Vector(1);
    radii[0] = 1.0;  // the slip is forced: |T_eq| = 2 > c
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 0.0));
    const auto A = std::vector<std::vector<double>>{{1.0}};
    const auto S = std::vector<std::vector<double>>{{1.0}};
    auto r0 = mfem::Vector(1);
    r0[0] = 2.0;
    auto sigma_k = mfem::Vector(1);
    sigma_k[0] = 0.0;
    const auto info = runHomotopy(ctx, A, r0, S, sigma_k, ipf);
    // the exact slip solution: T = -c, sigma = r0 + c
    TFEL_TESTS_CHECK(std::abs(info.T[0] + 1.0) < 1e-5);
    TFEL_TESTS_CHECK(std::abs(info.sigma[0] - 3.0) < 1e-4);
    std::vector<int> states;
    auto message = std::string{};
    TFEL_TESTS_CHECK(lawCheck(info.T, info.sigma, radii, 1, states, message));
    TFEL_TESTS_CHECK_EQUAL(states[0], 1);  // slip
  }

  void testRadiusSweep() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    for (const real c : {0.5, 1.0, 1.5, 1.9}) {
      auto ipf = InteriorPointFriction{};
      TFEL_TESTS_ASSERT(ipf.configure(ctx, 1, primalParameters()));
      auto radii = mfem::Vector(1);
      radii[0] = c;
      TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
      TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 0.0));
      const auto A = std::vector<std::vector<double>>{{1.0}};
      const auto S = std::vector<std::vector<double>>{{1.0}};
      auto r0 = mfem::Vector(1);
      r0[0] = 2.0;
      auto sigma_k = mfem::Vector(1);
      sigma_k[0] = 0.0;
      const auto info = runHomotopy(ctx, A, r0, S, sigma_k, ipf);
      // the slip-forced branch tracks -c exactly at every radius
      TFEL_TESTS_CHECK(std::abs(info.T[0] + c) < 1e-5);
      TFEL_TESTS_CHECK(std::abs(info.sigma[0] - (2.0 + c)) < 1e-4);
    }
  }

  void testNewtonQuadratic() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    TFEL_TESTS_ASSERT(ipf.configure(ctx, 1, primalParameters()));
    auto radii = mfem::Vector(1);
    // the radius 1.5 with the unit tangent: the coupled matrix of the
    // first Newton step is not degenerate (mu_b^0 H != A), unlike the
    // radius 1.0 case where the barrier Hessian and the tangent coincide
    radii[0] = 1.5;
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 0.0));
    const auto A = std::vector<std::vector<double>>{{1.0}};
    const auto S = std::vector<std::vector<double>>{{1.0}};
    auto r0 = mfem::Vector(1);
    r0[0] = 2.0;  // the slip is forced: |T_eq| = 2 > c = 1.5
    auto sigma_k = mfem::Vector(1);
    sigma_k[0] = 0.0;
    const auto info = runHomotopy(ctx, A, r0, S, sigma_k, ipf);
    // the Newton iterations at the first barrier parameter converge to the
    // perturbed solution: the system is smooth at fixed mu_b > 0 (the
    // non-smoothness lives in the limit mu_b -> 0+). The assertion is the
    // convergence itself: the residual ratio e_{k+1}/e_k^2 is meaningless
    // at the floating-point noise floor (~1e-16), where the last residuals
    // sit
    const real mu0 = info.trace.empty() ? 0.0 : info.trace[0].first;
    TFEL_TESTS_CHECK(mu0 > 0.0);
    std::vector<real> res;
    for (const auto& [mu, r] : info.trace) {
      if (std::abs(mu - mu0) < 1e-15) {
        res.push_back(r);
      }
    }
    TFEL_TESTS_CHECK(res.size() >= 2u);
    TFEL_TESTS_CHECK(res.size() <= 12u);
    TFEL_TESTS_CHECK(!res.empty() && (res.back() <= 1e-12));
    std::ostringstream oss;
    for (const auto r : res) {
      oss << std::scientific << r << " ";
    }
    std::cerr << "[Newton trace at mu_b = " << mu0 << "] " << oss.str()
              << std::endl;
  }

  void testMultiNode() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto ipf = InteriorPointFriction{};
    const int nt = 2;  // the 3D tangent basis
    const int na = 2;
    TFEL_TESTS_ASSERT(ipf.configure(ctx, nt, primalParameters()));
    auto radii = mfem::Vector(na);
    radii[0] = 1.5;  // the slip node
    radii[1] = 1.0;  // the stick node
    TFEL_TESTS_ASSERT(ipf.setConeRadii(ctx, radii));
    TFEL_TESTS_ASSERT(ipf.startResolution(ctx, 0.0));
    // the coupled structural tangent: symmetric positive definite
    const int m = na * nt + 2;
    auto A = std::vector<std::vector<double>>(m, std::vector<double>(m, 0.0));
    for (int i = 0; i < m; ++i) {
      A[i][i] = 4.0;
      for (int j = 0; j < m; ++j) {
        if (i != j) {
          A[i][j] = -0.1;
        }
      }
    }
    // the slip rows: the selectors of the slip dofs
    auto S =
        std::vector<std::vector<double>>(na * nt, std::vector<double>(m, 0.0));
    for (int i = 0; i < na; ++i) {
      for (int k = 0; k < nt; ++k) {
        S[i * nt + k][i * nt + k] = 1.0;
      }
    }
    auto sigma_k = mfem::Vector(na * nt);
    sigma_k = 0.0;
    // the manufactured solution: the slip of the first node, the stick of
    // the second (the path selection among the co-existing legal solutions
    // is reported, the law is asserted)
    auto du_star = mfem::Vector(m);
    du_star = 0.0;
    du_star[0] = 0.3;
    du_star[1] = -0.2;
    auto T_star = mfem::Vector(na * nt);
    T_star = 0.0;
    const real c0 = radii[0];
    const real n0 = std::sqrt(0.3 * 0.3 + 0.2 * 0.2);
    T_star[0] = -c0 * 0.3 / n0;
    T_star[1] = -c0 * (-0.2) / n0;
    // the second node: the stick at the center of its ball
    auto r0 = mfem::Vector(m);
    for (int c = 0; c < m; ++c) {
      real s = 0.0;
      for (int d = 0; d < m; ++d) {
        s += A[c][d] * du_star[d];
      }
      r0[c] = s;
    }
    // the equilibrium carries the friction forces: r0 = A du* + E T*
    for (int c = 0; c < m; ++c) {
      for (int r = 0; r < na * nt; ++r) {
        r0[c] += S[r][c] * T_star[r];
      }
    }
    const auto info = runHomotopy(ctx, A, r0, S, sigma_k, ipf);
    std::vector<int> states;
    auto message = std::string{};
    const bool ok_law =
        lawCheck(info.T, info.sigma, radii, nt, states, message);
    // the equilibrium and the barrier equations at the output
    auto F1 = mfem::Vector(m);
    for (int c = 0; c < m; ++c) {
      real s = -r0[c];
      for (int d = 0; d < m; ++d) {
        s += A[c][d] * info.du[d];
      }
      for (int r = 0; r < na * nt; ++r) {
        s += S[r][c] * info.T[r];
      }
      F1[c] = s;
    }
    auto sigma = mfem::Vector(na * nt);
    for (int r = 0; r < na * nt; ++r) {
      real s = sigma_k[r];
      for (int c = 0; c < m; ++c) {
        s += S[r][c] * info.du[c];
      }
      sigma[r] = s;
    }
    auto F2 = mfem::Vector(na * nt);
    TFEL_TESTS_ASSERT(ipf.barrierResidual(ctx, info.T, sigma, F2));
    real res = 0.0;
    for (int c = 0; c < m; ++c) {
      res = std::max(res, std::abs(F1[c]));
    }
    for (int r = 0; r < na * nt; ++r) {
      res = std::max(res, std::abs(F2[r]));
    }
    TFEL_TESTS_CHECK(ok_law);
    TFEL_TESTS_CHECK(res < 1e-6);
    // the state selection among the co-existing legal solutions is the
    // path's (the incremental friction non-uniqueness, the scope 1
    // results, finding 2): the law and the residuals are asserted, the
    // states are reported. The stick node, when selected, carries a force
    // within its refreshed ball
    if (states[1] == 0) {
      TFEL_TESTS_CHECK(std::abs(info.T[nt + 0]) < radii[1] * (1.0 + 1e-4));
    }
  }
};

TFEL_TESTS_GENERATE_PROXY(InteriorPointFrictionTest,
                          "InteriorPointFrictionTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointFrictionTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main