/*!
 * \file   tests/InteriorPointContactRowsTest.cxx
 * \brief  Tests of the rescaled contact rows assembly of the interior point
 * contact resolution
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/vector.hpp>

using namespace mfem_mgis;

namespace {

  // an entry of a finalized sparse matrix: zero when absent
  real entry(const mfem::SparseMatrix& M, const int i, const int j) {
    const auto* const cols = M.GetRowColumns(i);
    const auto* const vals = M.GetRowEntries(i);
    for (int e = 0; e < M.RowSize(i); ++e) {
      if (cols[e] == j) {
        return static_cast<real>(vals[e]);
      }
    }
    return 0.0;
  }

  mfem::Vector makeNormal(const std::vector<real>& v) {
    mfem::Vector n(v.size());
    for (std::size_t k = 0; k != v.size(); ++k) {
      n[k] = v[k];
    }
    return n;
  }

}  // namespace

struct InteriorPointContactRowsTest final : public tfel::tests::TestCase {
  InteriorPointContactRowsTest()
      : tfel::tests::TestCase("MFEMMGIS", "InteriorPointContactRowsTest") {
  }  // end of InteriorPointContactRowsTest

  tfel::tests::TestResult execute() override {
    this->testTwoDimensions();
    this->testThreeDimensions();
    this->testInvalidSizes();
    return this->result;
  }  // end of execute

 private:
  void testTwoDimensions() {
    // two nodes, d = 2: node 0 (dofs 0,1) normal (1,0), node 1 (dofs 2,3)
    // normal (0,1). The tangent basis of (1,0) is (0,1) and of (0,1) is
    // (-1,0), scaled by mu
    const int d = 2, N = 4;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeNormal({1.0, 0.0}),
                                               makeNormal({0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}, {2, 3}};
    const std::vector<real> gaps = {0.5, 0.7};
    mfem::SparseMatrix B_t(2 * d, N);
    mfem::Vector w_t(2 * d);
    auto ctx = Context{};
    const bool ok = RigidBodyUnilateralContact::buildInteriorPointContactRows(
        ctx, d, mu, normals, node_dofs, B_t, gaps, w_t);
    if (!ok) {
      std::cerr << "assembly failed" << std::endl;
    }
    TFEL_TESTS_ASSERT(ok);
    B_t.Finalize();
    // node 0: normal row (1,0), tangential row mu*(0,1)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 0) - 1.0) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 1)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 0)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 1) - mu) < 1e-12);
    // node 1: normal row (0,1), tangential row mu*(-1,0)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 2)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 3) - 1.0) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 3, 2) + mu) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 3, 3)) < 1e-12);
    // w_t first cut: the normal block carries the gap, the tangential vanishes
    TFEL_TESTS_CHECK(std::abs(w_t[0] - 0.5) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[1]) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[2] - 0.7) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[3]) < 1e-12);
  }

  void testThreeDimensions() {
    // one node, d = 3: normal (0,0,1), the tangent basis is t1 = (0,-1,0)
    // and t2 = (1,0,0), scaled by mu
    const int d = 3, N = 3;
    const real mu = 0.4;
    const std::vector<mfem::Vector> normals = {makeNormal({0.0, 0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1, 2}};
    const std::vector<real> gaps = {0.4};
    mfem::SparseMatrix B_t(1 * d, N);
    mfem::Vector w_t(1 * d);
    auto ctx = Context{};
    const bool ok = RigidBodyUnilateralContact::buildInteriorPointContactRows(
        ctx, d, mu, normals, node_dofs, B_t, gaps, w_t);
    TFEL_TESTS_ASSERT(ok);
    B_t.Finalize();
    // normal row (0,0,1)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 0)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 1)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 2) - 1.0) < 1e-12);
    // tangential row 1: mu*(0,-1,0)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 0)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 1) + mu) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 2)) < 1e-12);
    // tangential row 2: mu*(1,0,0)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 0) - mu) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 1)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 2)) < 1e-12);
    // w_t first cut: the normal block carries the gap, the tangential vanish
    TFEL_TESTS_CHECK(std::abs(w_t[0] - 0.4) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[1]) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[2]) < 1e-12);
  }

  void testInvalidSizes() {
    // B_t height does not match n*d: the assembly must report the failure
    const int d = 2;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeNormal({1.0, 0.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}};
    const std::vector<real> gaps = {0.5};
    mfem::SparseMatrix B_t(2 * d + 1, 4);  // wrong height
    mfem::Vector w_t(2 * d);
    auto ctx = Context{};
    const bool ok = RigidBodyUnilateralContact::buildInteriorPointContactRows(
        ctx, d, mu, normals, node_dofs, B_t, gaps, w_t);
    TFEL_TESTS_CHECK(!ok);
  }
};

TFEL_TESTS_GENERATE_PROXY(InteriorPointContactRowsTest,
                          "InteriorPointContactRowsTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointContactRowsTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
