/*!
 * \file   tests/InteriorPointContactANMTest.cxx
 * \brief  Algebraic tests of the bilinear system of the contact-friction
 * SOCCP for the Asymptotic Numerical Method continuation (issue #599,
 * phase 3): the linear and bilinear parts are checked against an explicit
 * computation, the bilinear form against its linearity, and the Jacobian
 * against a finite-difference derivative of the residual
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactANM.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>

using namespace mfem_mgis;

namespace {

  constexpr int n = 2;  // contact nodes
  constexpr int d = 2;  // cone dimension
  constexpr int m = 4;  // structural dofs

  // a deterministic, diagonally dominant structural tangent
  mfem::SparseMatrix makeA() {
    mfem::SparseMatrix A(m, m);
    for (int i = 0; i != m; ++i) {
      A.Add(i, i, 4.0);
      if (i > 0) {
        A.Add(i, i - 1, -0.5);
        A.Add(i - 1, i, -0.5);
      }
    }
    A.Finalize();
    return A;
  }

  // the rescaled contact rows: one block of d rows per node
  mfem::SparseMatrix makeBt() {
    mfem::SparseMatrix B(n * d, m);
    for (int i = 0; i != n; ++i) {
      B.Add(i * d + 0, i + 0, -1.0);
      B.Add(i * d + 1, i + 1, 0.3);
    }
    B.Finalize();
    return B;
  }

  mfem::Vector makeVector(const std::vector<real>& v) {
    mfem::Vector x(v.size());
    for (std::size_t k = 0; k != v.size(); ++k) {
      x[k] = v[k];
    }
    return x;
  }

  // an explicit sparse matrix-vector product, read row major: it is
  // independent of the library matrix operators
  std::vector<real> spmv(const mfem::SparseMatrix& M,
                         const std::vector<real>& x) {
    std::vector<real> y(M.Height(), 0.0);
    for (int r = 0; r != M.Height(); ++r) {
      for (int j = 0; j != M.RowSize(r); ++j) {
        y[r] += M.GetRowEntries(r)[j] * x[M.GetRowColumns(r)[j]];
      }
    }
    return y;
  }

  // the explicit transpose product M^T x
  std::vector<real> spmtv(const mfem::SparseMatrix& M,
                          const std::vector<real>& x) {
    std::vector<real> y(M.Width(), 0.0);
    for (int r = 0; r != M.Height(); ++r) {
      for (int j = 0; j != M.RowSize(r); ++j) {
        y[M.GetRowColumns(r)[j]] += M.GetRowEntries(r)[j] * x[r];
      }
    }
    return y;
  }

  real tangentialNorm(const std::vector<real>& wt_block) {
    real norm2 = 0.0;
    for (std::size_t k = 1; k != wt_block.size(); ++k) {
      norm2 += wt_block[k] * wt_block[k];
    }
    return std::sqrt(norm2);
  }

}  // namespace

struct InteriorPointContactANMTest final : public tfel::tests::TestCase {
  InteriorPointContactANMTest()
      : tfel::tests::TestCase("MFEMMGIS", "InteriorPointContactANMTest") {}

  tfel::tests::TestResult execute() override {
    this->testLinearPart();
    this->testBilinearPart();
    this->testBilinearity();
    this->testBarrierVector();
    this->testResidualDecomposition();
    this->testJacobianFiniteDifference();
    this->testJacobianMatrixConsistency();
    this->testTaylorRecurrence();
    this->testDegenerateInputs();
    this->testEvalSeries();
    this->testFindTauRoot();
    this->testIsFeasible();
    this->testRefine();
    this->testPolish();
    this->testPade();
    this->testContinuation();
    return this->result;
  }

 private:
  // the state layout: [du (m); rt (nd); wt (nd); s (n)]
  static std::vector<real> makeState(double shift) {
    const std::size_t nd = n * d;
    std::vector<real> x(m + 2 * nd + n);
    for (std::size_t i = 0; i != x.size(); ++i) {
      x[i] = 0.1 * static_cast<double>(i + 1) + shift;
    }
    // a non-degenerate cone configuration: the normal components dominate
    for (int i = 0; i != n; ++i) {
      x[m + nd + i * d + 0] = 2.0;  // wt normal
      x[m + i * d + 0] = 1.5;       // rt normal
    }
    return x;
  }

  void testLinearPart() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x(xv.size());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x[i] = xv[i];
    }
    mfem::Vector out;
    sys.linearPart(x, out);
    const std::size_t nd = n * d;
    // du, rt, wt, s
    std::vector<real> du(xv.begin(), xv.begin() + m);
    std::vector<real> rt(xv.begin() + m, xv.begin() + m + nd);
    std::vector<real> wt(xv.begin() + m + nd, xv.begin() + m + 2 * nd);
    std::vector<real> s(xv.begin() + m + 2 * nd, xv.end());
    const auto Adu = spmv(A, du);
    const auto Brt = spmtv(B, rt);
    const auto Bdu = spmv(B, du);
    const std::vector<real> resv(res.GetData(), res.GetData() + m);
    const std::vector<real> wtv(w_t.GetData(), w_t.GetData() + nd);
    // the equilibrium block: A du - B_t^T rt + res
    for (int i = 0; i != m; ++i) {
      TFEL_TESTS_CHECK(std::abs(out[i] - (Adu[i] - Brt[i] + resv[i])) < 1e-12);
    }
    // the kinematic block: B_t du + w_t + E s - wt
    for (int i = 0; i != n; ++i) {
      for (int k = 0; k != d; ++k) {
        real expected = Bdu[i * d + k] + wtv[i * d + k] - wt[i * d + k];
        if (k == 0) {
          expected += s[i];
        }
        TFEL_TESTS_CHECK(std::abs(out[m + i * d + k] - expected) < 1e-12);
      }
    }
    // the Jordan and Hadamard blocks vanish in the linear part
    for (std::size_t i = m + nd; i != out.Size(); ++i) {
      TFEL_TESTS_CHECK(std::abs(out[i]) < 1e-12);
    }
  }

  void testBilinearPart() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x(xv.size());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x[i] = xv[i];
    }
    mfem::Vector out;
    sys.bilinearPart(x, x, out);
    const std::size_t nd = n * d;
    // the Jordan block: wt ∘ wt (Q(x,x)): per node, the Jordan product of
    // wt with rt... Q(x,x) uses wt of the first argument and rt of the
    // second: here both are x, so wt ∘ rt
    for (int i = 0; i != n; ++i) {
      const std::vector<real> wb(xv.begin() + m + nd + i * d,
                                 xv.begin() + m + nd + (i + 1) * d);
      const std::vector<real> rb(xv.begin() + m + i * d,
                                 xv.begin() + m + (i + 1) * d);
      real dot = 0.0;
      for (int k = 1; k != d; ++k) {
        dot += wb[k] * rb[k];
      }
      // out[0] = wb[0]*rb[0] + dot
      TFEL_TESTS_CHECK(std::abs(out[m + nd + i * d] - (wb[0] * rb[0] + dot)) <
                       1e-12);
      for (int k = 1; k != d; ++k) {
        TFEL_TESTS_CHECK(std::abs(out[m + nd + i * d + k] -
                                  (wb[0] * rb[k] + rb[0] * wb[k])) < 1e-12);
      }
    }
    // the Hadamard block: s^2 - ell(wt)^2
    for (int i = 0; i != n; ++i) {
      const std::vector<real> wb(xv.begin() + m + nd + i * d,
                                 xv.begin() + m + nd + (i + 1) * d);
      const real si = xv[m + 2 * nd + i];
      TFEL_TESTS_CHECK(std::abs(out[m + 2 * nd + i] -
                                (si * si - tangentialNorm(wb) *
                                               tangentialNorm(wb))) < 1e-12);
    }
    // the equilibrium and kinematic blocks vanish in the bilinear part
    for (std::size_t i = 0; i != m + nd; ++i) {
      TFEL_TESTS_CHECK(std::abs(out[i]) < 1e-12);
    }
  }

  void testBilinearity() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::vector<real> x1v = makeState(0.0);
    auto toVector = [](const std::vector<real>& v) {
      mfem::Vector x(v.size());
      for (std::size_t i = 0; i != v.size(); ++i) {
        x[i] = v[i];
      }
      return x;
    };
    const mfem::Vector x1 = toVector(x1v);
    // the linearity in the first argument is checked for a second state whose
    // tangential components are co-directed with the first one (shift 0.37)
    // and for a second state whose tangential components are anti-parallel
    // (shift -0.7: the tangential component of the first node flips sign).
    // The anti-parallel case is the discriminating one: a bilinear form whose
    // Hadamard row is the product of the tangential norms instead of their
    // dot product (not bilinear: the norm is not linear) satisfies the
    // co-directed case and violates it here — the diagonal agreements
    // (the residual and the Jacobian) hold for both forms, so this check is
    // the only one that sees the difference (audit II, finding B.3.2).
    for (const real shift : {0.37, -0.7}) {
      const std::vector<real> x2v = makeState(shift);
      const mfem::Vector x2 = toVector(x2v);
      std::vector<real> sum(x1v.size());
      for (std::size_t i = 0; i != sum.size(); ++i) {
        sum[i] = x1v[i] + x2v[i];
      }
      const mfem::Vector sumv = toVector(sum);
      // (x1 + x2, x1): linearity in the first argument
      mfem::Vector q_sum, q_1, q_2;
      sys.bilinearPart(sumv, x1, q_sum);
      sys.bilinearPart(x1, x1, q_1);
      sys.bilinearPart(x2, x1, q_2);
      for (std::size_t i = 0; i != q_sum.Size(); ++i) {
        TFEL_TESTS_CHECK(std::abs(q_sum[i] - (q_1[i] + q_2[i])) < 1e-11);
      }
      // (x1, x1 + x2): linearity in the second argument
      mfem::Vector q_sump, q_1p, q_2p;
      sys.bilinearPart(x1, sumv, q_sump);
      sys.bilinearPart(x1, x1, q_1p);
      sys.bilinearPart(x1, x2, q_2p);
      for (std::size_t i = 0; i != q_sump.Size(); ++i) {
        TFEL_TESTS_CHECK(std::abs(q_sump[i] - (q_1p[i] + q_2p[i])) < 1e-11);
      }
    }
  }

  void testBarrierVector() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    mfem::Vector F;
    sys.barrierVector(F);
    const std::size_t nd = n * d;
    TFEL_TESTS_CHECK(F.Size() == sys.stateSize());
    for (std::size_t i = 0; i != F.Size(); ++i) {
      // the unit of the Jordan algebra: normal component of each node block
      const bool is_jordan_normal =
          (i >= m + nd) && (i < m + 2 * nd) && ((i - (m + nd)) % d == 0);
      TFEL_TESTS_CHECK(std::abs(F[i] - (is_jordan_normal ? 1.0 : 0.0)) < 1e-12);
    }
  }

  void testResidualDecomposition() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x(xv.size());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x[i] = xv[i];
    }
    mfem::Vector r0, lin, q;
    sys.residual(x, 0.0, r0);
    sys.linearPart(x, lin);
    sys.bilinearPart(x, x, q);
    for (std::size_t i = 0; i != r0.Size(); ++i) {
      TFEL_TESTS_CHECK(std::abs(r0[i] - (lin[i] + q[i])) < 1e-12);
    }
    // residual(x, tau) - residual(x, 0) = -tau F
    const real tau = 0.3;
    mfem::Vector rt_tau, F;
    sys.residual(x, tau, rt_tau);
    sys.barrierVector(F);
    for (std::size_t i = 0; i != r0.Size(); ++i) {
      TFEL_TESTS_CHECK(std::abs((rt_tau[i] - r0[i]) + tau * F[i]) < 1e-12);
    }
  }

  void testJacobianFiniteDifference() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::vector<real> xv = makeState(0.0);
    const std::vector<real> dv = makeState(0.61);
    // a direction with zero mean so that it is not a pure shift
    std::vector<real> delta(xv.size());
    for (std::size_t i = 0; i != delta.size(); ++i) {
      delta[i] = dv[i] - xv[i];
    }
    auto toVector = [](const std::vector<real>& v) {
      mfem::Vector x(v.size());
      for (std::size_t i = 0; i != v.size(); ++i) {
        x[i] = v[i];
      }
      return x;
    };
    const mfem::Vector x = toVector(xv);
    const mfem::Vector deltav = toVector(delta);
    const real tau = 0.3;
    const real eps = 1e-7;
    // (residual(x + eps delta) - residual(x - eps delta)) / (2 eps)
    std::vector<real> xp(xv.size()), xm(xv.size());
    for (std::size_t i = 0; i != xp.size(); ++i) {
      xp[i] = xv[i] + eps * delta[i];
      xm[i] = xv[i] - eps * delta[i];
    }
    mfem::Vector rp, rm, fd, ja;
    sys.residual(toVector(xp), tau, rp);
    sys.residual(toVector(xm), tau, rm);
    sys.jacobianApply(x, deltav, ja);
    fd.SetSize(rp.Size());
    for (std::size_t i = 0; i != rp.Size(); ++i) {
      fd[i] = (rp[i] - rm[i]) / (2.0 * eps);
    }
    real max_err = 0.0;
    for (std::size_t i = 0; i != fd.Size(); ++i) {
      max_err = std::max(max_err, std::abs(fd[i] - ja[i]));
    }
    // the residual is piecewise polynomial of degree two in the state (the
    // linear part is affine, the bilinear part quadratic): the central
    // difference is exact up to round-off
    TFEL_TESTS_CHECK(max_err < 1e-6);
  }

  // the explicit jacobian assembled by jacobianMatrix must be the matrix of
  // the matrix-free jacobian checked against the finite-difference derivative
  // above: the two are compared on several states and directions
  void testJacobianMatrixConsistency() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::size_t dim = sys.stateSize();
    auto toVector = [](const std::vector<real>& v) {
      mfem::Vector x(v.size());
      for (std::size_t i = 0; i != v.size(); ++i) {
        x[i] = v[i];
      }
      return x;
    };
    for (const real shift : {0.0, 0.61, -0.3}) {
      const mfem::Vector x = toVector(makeState(shift));
      mfem::SparseMatrix K;
      sys.jacobianMatrix(x, K);
      TFEL_TESTS_CHECK_EQUAL(static_cast<std::size_t>(K.Height()), dim);
      TFEL_TESTS_CHECK_EQUAL(static_cast<std::size_t>(K.Width()), dim);
      for (int trial = 0; trial != 3; ++trial) {
        const mfem::Vector delta =
            toVector(makeState(shift + 0.1 * (trial + 1)));
        mfem::Vector Kdelta(dim), Jdelta(dim);
        K.Mult(delta, Kdelta);
        sys.jacobianApply(x, delta, Jdelta);
        real err = 0.0;
        for (std::size_t i = 0; i != dim; ++i) {
          err = std::max(err, std::abs(Kdelta[i] - Jdelta[i]));
        }
        // both are exact linear operators: they differ by round-off only
        TFEL_TESTS_CHECK(err < 1e-10);
      }
    }
  }

  // the Taylor recurrence of Algorithm 2: the first-order term solves the
  // linearised system with the shifted barrier and satisfies the arc-length
  // constraint, the higher orders carry the bilinear terms of the lower
  // orders and the same constraint, and the radius of convergence follows
  // eq. (56). The identities are checked with the matrix-free jacobian, so
  // that they transitively validate the explicit assembly of the step
  void testTaylorRecurrence() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const std::size_t dim = sys.stateSize();
    mfem::Vector x0(dim);
    const std::vector<real> xv = makeState(0.0);
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x0[i] = xv[i];
    }
    const real tau0 = 0.3;
    constexpr size_type N = 5;
    constexpr real kappa = 1.0;
    constexpr real tol = 1e-8;
    InteriorPointContactANMStep step(sys, N, tol);
    Context ctx;
    const auto maybe = step.compute(ctx, x0, tau0, kappa);
    TFEL_TESTS_ASSERT(maybe.has_value());
    const auto& r = *maybe;
    TFEL_TESTS_CHECK_EQUAL(r.x.size(), N);
    TFEL_TESTS_CHECK_EQUAL(r.tau.size(), N);
    // the shifted barrier vector: F~ = F + R(x0, tau0) / tau0 (eq. (48))
    mfem::Vector r0, F, F_tilde;
    sys.residual(x0, tau0, r0);
    sys.barrierVector(F);
    F_tilde.SetSize(dim);
    for (std::size_t i = 0; i != dim; ++i) {
      F_tilde[i] = F[i] + r0[i] / tau0;
    }
    // the order 1: J x_1 = tau_1 F~ and tau_1^2 + ||x_1||^2 = kappa^2
    {
      mfem::Vector ja;
      sys.jacobianApply(x0, r.x[0], ja);
      real err = 0.0;
      for (std::size_t i = 0; i != dim; ++i) {
        err = std::max(err, std::abs(ja[i] - r.tau[0] * F_tilde[i]));
      }
      TFEL_TESTS_CHECK(err < 1e-9);
      const real constraint =
          r.tau[0] * r.tau[0] + r.x[0].Norml2() * r.x[0].Norml2();
      TFEL_TESTS_CHECK(std::abs(constraint - kappa * kappa) < 1e-9);
    }
    // the orders k >= 2: J x_k - tau_k F~ + sum_{i=1}^{k-1} Q(x_i, x_{k-i}) = 0
    // and x_k^T x_1 + tau_k tau_1 = 0
    for (size_type k = 2; k <= N; ++k) {
      mfem::Vector ja, sum_q, q;
      sys.jacobianApply(x0, r.x[k - 1], ja);
      sum_q.SetSize(dim);
      sum_q = 0.0;
      for (size_type i = 1; i <= k - 1; ++i) {
        sys.bilinearPart(r.x[i - 1], r.x[k - i - 1], q);
        sum_q.Add(1.0, q);
      }
      real err = 0.0;
      for (std::size_t i = 0; i != dim; ++i) {
        err = std::max(err,
                       std::abs(ja[i] - r.tau[k - 1] * F_tilde[i] + sum_q[i]));
      }
      TFEL_TESTS_CHECK(err < 1e-8);
      const real ortho = (r.x[k - 1] * r.x[0]) + r.tau[k - 1] * r.tau[0];
      TFEL_TESTS_CHECK(std::abs(ortho) < 1e-8);
    }
    // the radius of convergence, eq. (56)
    const real expected_amax =
        std::pow(tol * r.x[0].Norml2() / r.x[N - 1].Norml2(), 1.0 / (N - 1));
    TFEL_TESTS_CHECK(std::abs(r.amax - expected_amax) < 1e-12);
  }

  // the inconsistent inputs are refused with an empty optional: the barrier
  // parameter and the scaling must be positive, the expansion order at least
  // 2 and the state of the size of the system
  void testDegenerateInputs() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    mfem::Vector x0(sys.stateSize());
    const std::vector<real> xv = makeState(0.0);
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x0[i] = xv[i];
    }
    Context ctx;
    const InteriorPointContactANMStep step(sys, 5, 1e-8);
    TFEL_TESTS_ASSERT(!step.compute(ctx, x0, 0.0, 1.0).has_value());
    TFEL_TESTS_ASSERT(!step.compute(ctx, x0, -0.1, 1.0).has_value());
    TFEL_TESTS_ASSERT(!step.compute(ctx, x0, 0.3, 0.0).has_value());
    TFEL_TESTS_ASSERT(!step.compute(ctx, x0, 0.3, -1.0).has_value());
    const InteriorPointContactANMStep small(sys, 1, 1e-8);
    TFEL_TESTS_ASSERT(!small.compute(ctx, x0, 0.3, 1.0).has_value());
    mfem::Vector bad(3);
    TFEL_TESTS_ASSERT(!step.compute(ctx, bad, 0.3, 1.0).has_value());
  }

  static InteriorPointContactANMContinuation::Parameters makeParams() {
    return InteriorPointContactANMContinuation::Parameters{
        /*tol=*/1e-9,
        /*tolSeries=*/1e-9,
        /*refineTol=*/1e-9,
        /*N=*/5,
        /*kappa0=*/1.0,
        /*tauMax=*/1.0e3,
        /*maxSteps=*/60,
        /*newtonMaxIter=*/60};
  }

  // the series evaluation (Horner) must match the explicit sum
  void testEvalSeries() {
    constexpr std::size_t dim = 3;
    constexpr std::size_t N = 3;
    const real xc[N][dim] = {
        {0.5, -0.2, 0.7}, {0.1, -0.4, 0.3}, {0.05, 0.9, 0.02}};
    const real tc[N] = {0.4, -0.3, 0.15};
    std::vector<mfem::Vector> xs(N);
    std::vector<real> taus(N);
    for (std::size_t k = 0; k != N; ++k) {
      xs[k].SetSize(dim);
      for (std::size_t i = 0; i != dim; ++i) {
        xs[k][i] = xc[k][i];
      }
      taus[k] = tc[k];
    }
    const real x0v[dim] = {1.0, 2.0, 3.0};
    mfem::Vector x0(dim);
    for (std::size_t i = 0; i != dim; ++i) {
      x0[i] = x0v[i];
    }
    const real tau0 = 0.5;
    for (const real a : {0.0, 0.1, -0.3, 0.7, 1.0, -1.0}) {
      mfem::Vector x_out;
      real tau_out;
      InteriorPointContactANMContinuation::evalSeries(xs, taus, x0, tau0, a,
                                                      x_out, tau_out);
      // the explicit sum x0 + sum_{k>=1} a^k x_k
      mfem::Vector ref = x0;
      real tau_ref = tau0;
      real apow = 1.0;
      for (std::size_t k = 0; k != N; ++k) {
        apow *= a;
        for (std::size_t i = 0; i != dim; ++i) {
          ref[i] += apow * xs[k][i];
        }
        tau_ref += apow * taus[k];
      }
      for (std::size_t i = 0; i != dim; ++i) {
        TFEL_TESTS_CHECK(std::abs(x_out[i] - ref[i]) < 1e-14);
      }
      TFEL_TESTS_CHECK(std::abs(tau_out - tau_ref) < 1e-14);
    }
  }

  // the root finder must locate the first root of the barrier series in a
  // bracketing interval and refuse a bracket without a sign change
  void testFindTauRoot() {
    // tau(a) = 1 - a: root at a = 1
    const auto r1 = InteriorPointContactANMContinuation::findTauRoot(
        {-1.0}, 1.0, 0.0, 2.0, 200, 1e-14);
    TFEL_TESTS_ASSERT(r1.has_value());
    TFEL_TESTS_CHECK(std::abs(*r1 - 1.0) < 1e-10);
    // tau(a) = a - a^2: root at a = 1 in [0.5, 2]
    const auto r2 = InteriorPointContactANMContinuation::findTauRoot(
        {1.0, -1.0}, 0.0, 0.5, 2.0, 200, 1e-14);
    TFEL_TESTS_ASSERT(r2.has_value());
    TFEL_TESTS_CHECK(std::abs(*r2 - 1.0) < 1e-10);
    // tau(a) = 1 + a is positive on [0, 2]: no root
    const auto r3 = InteriorPointContactANMContinuation::findTauRoot(
        {1.0}, 1.0, 0.0, 2.0, 200, 1e-14);
    TFEL_TESTS_ASSERT(!r3.has_value());
    // a negative bracket (aHi < aLo): tau(a) = 1 - a on [-2, 0] ... tau(-2)=3,
    // tau(0)=1, both positive: no root; with tau0 = -1: tau(a) = -1 - a on
    // [-2, 0]: tau(-2)=1, tau(0)=-1, root at a = -1
    const auto r4 = InteriorPointContactANMContinuation::findTauRoot(
        {-1.0}, -1.0, 0.0, -2.0, 200, 1e-14);
    TFEL_TESTS_ASSERT(r4.has_value());
    TFEL_TESTS_CHECK(std::abs(*r4 - (-1.0)) < 1e-10);
  }

  // the feasibility test: s positive and (rt, wt) in the cones
  void testIsFeasible() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const auto params = makeParams();
    InteriorPointContactANMContinuation cont(sys, params);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x(sys.stateSize());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x[i] = xv[i];
    }
    TFEL_TESTS_ASSERT(cont.isFeasible(x));
    // a negative s makes the state infeasible
    const std::size_t m = A.Width();
    const std::size_t nd = n * d;
    mfem::Vector y = x;
    y[m + 2 * nd + 0] = -1.0;
    TFEL_TESTS_ASSERT(!cont.isFeasible(y));
    // an rt block outside the cone (tangential larger than the normal)
    mfem::Vector z = x;
    z[m + 1] = 10.0;
    TFEL_TESTS_ASSERT(!cont.isFeasible(z));
    // a wt block outside the cone
    mfem::Vector w = x;
    w[m + nd + 1] = 10.0;
    TFEL_TESTS_ASSERT(!cont.isFeasible(w));
  }

  // the cone-guarded Newton refinement: when it converges, the refined state
  // is feasible and its residual is below the convergence tolerance; refining
  // a converged state is a fixed point. Refinement always terminates.
  void testRefine() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const auto params = makeParams();
    InteriorPointContactANMContinuation cont(sys, params);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x(sys.stateSize());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x[i] = xv[i];
    }
    Context ctx;
    const real tau = 0.3;
    if (const auto refined = cont.refine(ctx, x, tau)) {
      mfem::Vector R;
      sys.residual(*refined, tau, R);
      TFEL_TESTS_CHECK(R.Normlinf() < params.refineTol);
      TFEL_TESTS_ASSERT(cont.isFeasible(*refined));
      // a converged state is a fixed point of the refinement
      if (const auto again = cont.refine(ctx, *refined, tau)) {
        mfem::Vector R2;
        sys.residual(*again, tau, R2);
        TFEL_TESTS_CHECK(R2.Normlinf() < params.refineTol);
        TFEL_TESTS_ASSERT(cont.isFeasible(*again));
      }
    }
    // the refinement terminates on an infeasible input as well (the cone
    // guard clips the step): only the termination is required here
    mfem::Vector infeasible = x;
    infeasible[sys.A.Width() + 1] = 10.0;
    (void)cont.refine(ctx, infeasible, tau);
  }

  // the globalized Newton polish: it converges at a fixed barrier, a
  // converged state is a fixed point, and it terminates on an infeasible
  // input (the cone guard clips the step)
  void testPolish() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const InteriorPointContactPolish::Parameters params{
        /*maxIter=*/60,
        /*tol=*/1e-9,
        /*alpha0=*/1.0,
        /*alphaReduce=*/0.5,
        /*alphaMin=*/1e-12,
        /*lambdaStart=*/1e-6,
        /*lambdaGrowth=*/10.0,
        /*lmMaxRegularization=*/8};
    InteriorPointContactPolish polish(sys, params);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x(sys.stateSize());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x[i] = xv[i];
    }
    Context ctx;
    const real tau = 0.3;
    const auto result = polish.run(ctx, x, tau);
    TFEL_TESTS_CHECK(result.converged);
    TFEL_TESTS_CHECK(result.residual < params.tol);
    TFEL_TESTS_CHECK(result.iterations <= params.maxIter);
    TFEL_TESTS_ASSERT(sys.isFeasible(x));
    // a converged state is a fixed point of the polish
    const auto again = polish.run(ctx, result.x, tau);
    TFEL_TESTS_CHECK(again.converged);
    TFEL_TESTS_CHECK(again.residual < params.tol);
    // the polish terminates on an infeasible input as well: only the
    // termination is required here
    mfem::Vector infeasible = x;
    infeasible[sys.A.Width() + 1] = 10.0;
    (void)polish.run(ctx, infeasible, tau);
  }

  // the Pade step extension: it builds the [N-1/N-1] approximant of a series
  // and evaluates it. The degenerate inputs (an expansion order below 4, a
  // null step) are refused; a well-formed series gives a non-negative step
  // length and a finite evaluation.
  void testPade() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    Context ctx;
    const std::size_t dim = static_cast<std::size_t>(sys.stateSize());
    // a series of order 5: the state coefficients are the powers of the index
    // (linearly independent, so the orthogonalization is non-degenerate), the
    // barrier coefficients positive and decaying
    constexpr std::size_t N = 5;
    std::vector<mfem::Vector> xCoeffs(N);
    std::vector<real> tauCoeffs(N);
    for (std::size_t k = 1; k <= N; ++k) {
      xCoeffs[k - 1].SetSize(dim);
      for (std::size_t i = 0; i != dim; ++i) {
        real p = 1.0;
        for (std::size_t e = 1; e != k; ++e) {
          p *= static_cast<real>(i + 1);
        }
        xCoeffs[k - 1][i] = 1e-4 * p;
      }
      tauCoeffs[k - 1] = -0.05 / static_cast<real>(k);
    }
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x0(dim);
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x0[i] = xv[i];
    }
    const real tau0 = 0.3;
    const real h = 0.1;
    // the expansion order must be at least 4 for the approximant to be defined
    const InteriorPointContactANMPade::Parameters small{
        /*N=*/3, /*tol=*/1e-6, /*tMax=*/20.0, /*tRatio=*/1.02, /*shorten=*/8};
    InteriorPointContactANMPade pade_small(sys, small);
    const real t_small = pade_small.build(ctx, xCoeffs, tauCoeffs, x0, tau0, h);
    TFEL_TESTS_CHECK(std::abs(t_small) < 1e-15);
    // a well-formed series: a non-negative step length and a finite evaluation
    const InteriorPointContactANMPade::Parameters params{
        /*N=*/5, /*tol=*/1e-6, /*tMax=*/20.0, /*tRatio=*/1.02, /*shorten=*/8};
    InteriorPointContactANMPade pade(sys, params);
    const real t = pade.build(ctx, xCoeffs, tauCoeffs, x0, tau0, h);
    TFEL_TESTS_CHECK(std::isfinite(t));
    TFEL_TESTS_CHECK(t >= 0.0);
    if (t > 0.0) {
      const auto evaluated = pade.eval(t);
      TFEL_TESTS_CHECK(std::isfinite(evaluated.tau));
      TFEL_TESTS_CHECK(std::isfinite(evaluated.tauDer));
      for (std::size_t i = 0; i != dim; ++i) {
        TFEL_TESTS_CHECK(std::isfinite(evaluated.x[i]));
      }
    }
    // a null step is refused
    const real t_null = pade.build(ctx, xCoeffs, tauCoeffs, x0, tau0, 0.0);
    TFEL_TESTS_CHECK(std::abs(t_null) < 1e-15);
  }

  // the continuation loop: it terminates, returns a valid result, refuses the
  // inconsistent inputs, and when it converges the final state solves the
  // system at a vanishing barrier
  void testContinuation() {
    const auto A = makeA();
    const auto B = makeBt();
    const auto res = makeVector({0.1, -0.2, 0.05, 0.3});
    const auto w_t = makeVector({0.01, 0.02, -0.03, 0.04});
    InteriorPointContactANMSystem sys(A, B, res, w_t, n, d);
    const auto params = makeParams();
    InteriorPointContactANMContinuation cont(sys, params);
    const std::vector<real> xv = makeState(0.0);
    mfem::Vector x0(sys.stateSize());
    for (std::size_t i = 0; i != xv.size(); ++i) {
      x0[i] = xv[i];
    }
    Context ctx;
    const auto result = cont.run(ctx, x0, 0.3);
    TFEL_TESTS_ASSERT(result.has_value());
    // the continuation drives the barrier down from its initial value
    TFEL_TESTS_CHECK(result->tau < 0.3);
    TFEL_TESTS_CHECK(result->steps <= params.maxSteps);
    if (result->success) {
      // the solution: the residual vanishes at the returned state
      mfem::Vector R;
      sys.residual(result->x, result->tau, R);
      TFEL_TESTS_CHECK(R.Normlinf() < params.tol);
    }
    // the inconsistent inputs are refused
    TFEL_TESTS_ASSERT(!cont.run(ctx, x0, 0.0).has_value());
    TFEL_TESTS_ASSERT(!cont.run(ctx, x0, -0.1).has_value());
    mfem::Vector bad(3);
    TFEL_TESTS_ASSERT(!cont.run(ctx, bad, 0.3).has_value());
  }
};

TFEL_TESTS_GENERATE_PROXY(InteriorPointContactANMTest,
                          "InteriorPointContactANMTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointContactANMTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main