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
      TFEL_TESTS_CHECK(std::abs(out[m + nd + i * d] -
                                (wb[0] * rb[0] + dot)) < 1e-12);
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
                                (si * si - tangentialNorm(wb) * tangentialNorm(wb))) <
                       1e-12);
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
    const std::vector<real> x2v = makeState(0.37);
    auto toVector = [](const std::vector<real>& v) {
      mfem::Vector x(v.size());
      for (std::size_t i = 0; i != v.size(); ++i) {
        x[i] = v[i];
      }
      return x;
    };
    const mfem::Vector x1 = toVector(x1v);
    const mfem::Vector x2 = toVector(x2v);
    // (x1 + x2, x1): linearity in the first argument
    std::vector<real> sum(x1v.size());
    for (std::size_t i = 0; i != sum.size(); ++i) {
      sum[i] = x1v[i] + x2v[i];
    }
    const mfem::Vector sumv = toVector(sum);
    mfem::Vector q_sum, q_1, q_2;
    sys.bilinearPart(sumv, x1, q_sum);
    sys.bilinearPart(x1, x1, q_1);
    sys.bilinearPart(x2, x1, q_2);
    for (std::size_t i = 0; i != q_sum.Size(); ++i) {
      TFEL_TESTS_CHECK(std::abs(q_sum[i] - (q_1[i] + q_2[i])) < 1e-11);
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