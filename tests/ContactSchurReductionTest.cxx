/*!
 * \file   tests/ContactSchurReductionTest.cxx
 * \brief  Tests of the `ContactSchurReduction` class
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Constraints/ContactSchurReduction.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/densemat.hpp>
#include <mfem/linalg/vector.hpp>
#include <mfem/linalg/solvers.hpp>

using namespace mfem_mgis;

namespace {

  // the free structural tangent: symmetric positive definite tridiagonal
  mfem::SparseMatrix makeA(const int N) {
    mfem::SparseMatrix A(N, N);
    for (int i = 0; i < N; ++i) {
      A.Add(i, i, 3.0);
      if (i > 0) {
        A.Add(i, i - 1, -0.5);
        A.Add(i - 1, i, -0.5);
      }
    }
    A.Finalize();
    return A;
  }

  // the contact row matrix (nd x N), full row rank: the normal and tangential
  // rows of each node (cone dimension d = 2) acting on two dofs
  mfem::SparseMatrix makeBt(const int nd, const int N) {
    mfem::SparseMatrix B(nd, N);
    for (int j = 0; j < nd; ++j) {
      const int base = (j / 2) * 2;
      B.Add(j, base + (j % 2), 1.0);
      B.Add(j, base + (1 - (j % 2)), 0.3);
    }
    B.Finalize();
    return B;
  }

  // the tangential norm ell(wt)_i = |wt_i,T|
  real tangentialNorm(const mfem::Vector& u, const int i, const int d) {
    real norm2 = 0.0;
    for (int k = 1; k < d; ++k) {
      norm2 += u[i * d + k] * u[i * d + k];
    }
    return std::sqrt(norm2);
  }

  // the injection of the auxiliary variables in the normal components: E s
  void injectE(const mfem::Vector& s, mfem::Vector& Es, const int d) {
    Es.SetSize(s.Size() * d);
    Es = 0.0;
    for (int i = 0; i < s.Size(); ++i) {
      Es[i * d] = s[i];
    }
  }

}  // namespace

struct ContactSchurReductionTest final : public tfel::tests::TestCase {
  ContactSchurReductionTest()
      : tfel::tests::TestCase("MFEMMGIS", "ContactSchurReductionTest") {
  }  // end of ContactSchurReductionTest

  tfel::tests::TestResult execute() override {
    this->testReducedFormEquivalence();
    this->testSchurSymmetry();
    this->testInvalidProblem();
    return this->result;
  }  // end of execute

 private:
  void testReducedFormEquivalence() {
    // the manufactured extended solution: du, u and r are chosen, w_t and
    // res are derived from the equilibrium and the kinematics, and the
    // condensation must recover W and q such that W r + q + E s = u
    const int N = 6, n = 2, d = 2;
    const int nd = n * d;
    const mfem::SparseMatrix A = makeA(N);
    const mfem::SparseMatrix B = makeBt(nd, N);
    mfem::Vector du(N), u(nd), r(nd);
    du[0] = 0.1;
    du[1] = -0.2;
    du[2] = 0.3;
    du[3] = 0.05;
    du[4] = -0.1;
    du[5] = 0.15;
    u[0] = 1.0;
    u[1] = 0.3;
    u[2] = 1.2;
    u[3] = -0.4;
    r[0] = 0.8;
    r[1] = 0.2;
    r[2] = 1.0;
    r[3] = -0.3;
    mfem::Vector s(n);
    for (int i = 0; i < n; ++i) {
      s[i] = tangentialNorm(u, i, d);
    }
    mfem::Vector Es(nd);
    injectE(s, Es, d);
    // w_t = u - B du - E s
    mfem::Vector Bdu(nd), w_t(nd);
    B.Mult(du, Bdu);
    w_t = u;
    w_t -= Bdu;
    w_t -= Es;
    // res = B^T r - A du
    mfem::Vector Btr(N), Adu(N), res(N);
    B.MultTranspose(r, Btr);
    A.Mult(du, Adu);
    res = Btr;
    res -= Adu;
    // the condensation
    auto ctx = Context{};
    mfem::UMFPackSolver solver;
    const auto result =
        ContactSchurReduction::reduce(ctx, solver, A, B, res, w_t);
    if (!result.failure.empty()) {
      std::cerr << "condensation failed: " << result.failure << std::endl;
    }
    TFEL_TESTS_ASSERT(result.failure.empty());
    // W r + q + E s = u
    mfem::Vector Wr(nd), lhs(nd);
    Wr = 0.0;
    for (int i = 0; i < nd; ++i) {
      real acc = 0.0;
      for (int j = 0; j < nd; ++j) {
        acc += result.W(i, j) * r[j];
      }
      Wr[i] = acc;
    }
    lhs = Wr;
    lhs += result.q;
    lhs += Es;
    real err = 0.0;
    for (int i = 0; i < nd; ++i) {
      err = std::max(err, std::abs(lhs[i] - u[i]));
    }
    if (err >= 1e-10) {
      std::cerr << "reduced form residual " << err << std::endl;
    }
    TFEL_TESTS_CHECK(err < 1e-10);
  }

  void testSchurSymmetry() {
    // W = B_t A^-1 B_t^T is symmetric (A symmetric positive definite)
    const int N = 6, n = 2, d = 2;
    const int nd = n * d;
    const mfem::SparseMatrix A = makeA(N);
    const mfem::SparseMatrix B = makeBt(nd, N);
    mfem::Vector res(N), w_t(nd);
    res = 0.0;
    res[0] = 1.0;
    w_t = 0.0;
    w_t[0] = 0.5;
    auto ctx = Context{};
    mfem::UMFPackSolver solver;
    const auto result =
        ContactSchurReduction::reduce(ctx, solver, A, B, res, w_t);
    TFEL_TESTS_ASSERT(result.failure.empty());
    real asym = 0.0;
    for (int i = 0; i < nd; ++i) {
      for (int j = 0; j < nd; ++j) {
        asym = std::max(asym, std::abs(result.W(i, j) - result.W(j, i)));
      }
    }
    TFEL_TESTS_CHECK(asym < 1e-12);
  }

  void testInvalidProblem() {
    // B_t width 6 does not match A height 4: the condensation must report
    // the failure
    const mfem::SparseMatrix A = makeA(4);
    const mfem::SparseMatrix B = makeBt(4, 6);
    mfem::Vector res(4), w_t(4);
    auto ctx = Context{};
    mfem::UMFPackSolver solver;
    const auto result =
        ContactSchurReduction::reduce(ctx, solver, A, B, res, w_t);
    TFEL_TESTS_CHECK(result.failure == "invalid problem");
  }
};

TFEL_TESTS_GENERATE_PROXY(ContactSchurReductionTest,
                          "ContactSchurReductionTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("ContactSchurReductionTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
