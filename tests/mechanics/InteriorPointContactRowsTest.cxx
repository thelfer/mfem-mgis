/*!
 * \file   tests/mechanics/InteriorPointContactRowsTest.cxx
 * \brief  Tests of the rescaled contact rows assembly of the interior point
 * contact resolution
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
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
    // (-1,0), scaled by mu. The slips are not orthogonal to the normals, so
    // the tangential block of w_t exercises the projection on the tangent
    // basis: node 0 slip (0.2,0.1) -> basis component 0.1 (the normal
    // component 0.2 does not leak), node 1 slip (0.5,-0.2) -> -0.5
    const int d = 2, N = 4;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeNormal({1.0, 0.0}),
                                               makeNormal({0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}, {2, 3}};
    const std::vector<real> gaps = {0.5, 0.7};
    const std::vector<mfem::Vector> slips = {makeNormal({0.2, 0.1}),
                                             makeNormal({0.5, -0.2})};
    mfem::SparseMatrix B_t(2 * d, N);
    mfem::Vector w_t(2 * d);
    auto ctx = Context{};
    const bool ok = RigidBodyUnilateralContact::buildInteriorPointContactRows(
        ctx, d, mu, normals, node_dofs, B_t, gaps, slips, w_t);
    if (!ok) {
      std::cerr << "assembly failed" << std::endl;
    }
    TFEL_TESTS_ASSERT(ok);
    B_t.Finalize();
    // node 0: normal row -(1,0), tangential row mu*(0,1)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 0) + 1.0) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 1)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 0)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 1) - mu) < 1e-12);
    // node 1: normal row -(0,1), tangential row mu*(-1,0)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 2)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 3) + 1.0) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 3, 2) + mu) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 3, 3)) < 1e-12);
    // w_t: the normal block carries the gap, the tangential block mu times
    // the slip projected on the tangent basis (the RR-7727 construction:
    // the tangential part of the previous gap, the stick reference of the
    // slip, subtracted from the current tangential gap)
    TFEL_TESTS_CHECK(std::abs(w_t[0] - 0.5) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[1] - mu * 0.1) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[2] - 0.7) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[3] - mu * -0.5) < 1e-12);
  }

  void testThreeDimensions() {
    // one node, d = 3: normal (0,0,1), the tangent basis is t1 = (0,-1,0)
    // and t2 = (1,0,0), scaled by mu. The slip (1,2,0.5) projects on
    // t1 with -2 and on t2 with 1 (the normal component 0.5 does not leak)
    const int d = 3, N = 3;
    const real mu = 0.4;
    const std::vector<mfem::Vector> normals = {makeNormal({0.0, 0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1, 2}};
    const std::vector<real> gaps = {0.4};
    const std::vector<mfem::Vector> slips = {makeNormal({1.0, 2.0, 0.5})};
    mfem::SparseMatrix B_t(1 * d, N);
    mfem::Vector w_t(1 * d);
    auto ctx = Context{};
    const bool ok = RigidBodyUnilateralContact::buildInteriorPointContactRows(
        ctx, d, mu, normals, node_dofs, B_t, gaps, slips, w_t);
    TFEL_TESTS_ASSERT(ok);
    B_t.Finalize();
    // normal row -(0,0,1)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 0)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 1)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 0, 2) + 1.0) < 1e-12);
    // tangential row 1: mu*(0,-1,0)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 0)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 1) + mu) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 1, 2)) < 1e-12);
    // tangential row 2: mu*(1,0,0)
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 0) - mu) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 1)) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(entry(B_t, 2, 2)) < 1e-12);
    // w_t: gap in the normal block, mu times the slip in the tangent basis
    TFEL_TESTS_CHECK(std::abs(w_t[0] - 0.4) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[1] - mu * -2.0) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t[2] - mu * 1.0) < 1e-12);
    // a vanishing slip gives the first cut of the normal block only: the
    // slip of a node which has not moved since the beginning of the time
    // step carries no tangential bias
    mfem::SparseMatrix B_t0(1 * d, N);
    mfem::Vector w_t0(1 * d);
    const std::vector<mfem::Vector> zero_slips = {makeNormal({0.0, 0.0, 0.0})};
    TFEL_TESTS_ASSERT(RigidBodyUnilateralContact::buildInteriorPointContactRows(
        ctx, d, mu, normals, node_dofs, B_t0, gaps, zero_slips, w_t0));
    B_t0.Finalize();
    TFEL_TESTS_CHECK(std::abs(w_t0[0] - 0.4) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t0[1]) < 1e-12);
    TFEL_TESTS_CHECK(std::abs(w_t0[2]) < 1e-12);
  }

  void testInvalidSizes() {
    const int d = 2;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeNormal({1.0, 0.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}};
    const std::vector<real> gaps = {0.5};
    const std::vector<mfem::Vector> slips = {makeNormal({0.1, 0.0})};
    // B_t height does not match n*d: the assembly must report the failure
    {
      mfem::SparseMatrix B_t(2 * d + 1, 4);  // wrong height
      mfem::Vector w_t(2 * d);
      auto ctx = Context{};
      TFEL_TESTS_CHECK(
          !RigidBodyUnilateralContact::buildInteriorPointContactRows(
              ctx, d, mu, normals, node_dofs, B_t, gaps, slips, w_t));
    }
    // a slip vector of the wrong size: the assembly must report the failure
    {
      mfem::SparseMatrix B_t(2 * d, 4);
      mfem::Vector w_t(2 * d);
      auto ctx = Context{};
      const std::vector<mfem::Vector> bad_slips = {makeNormal({0.1, 0.0, 0.0})};
      TFEL_TESTS_CHECK(
          !RigidBodyUnilateralContact::buildInteriorPointContactRows(
              ctx, d, mu, normals, node_dofs, B_t, gaps, bad_slips, w_t));
    }
    // a missing slip: the assembly must report the failure
    {
      mfem::SparseMatrix B_t(2 * d, 4);
      mfem::Vector w_t(2 * d);
      auto ctx = Context{};
      const std::vector<mfem::Vector> missing;
      TFEL_TESTS_CHECK(
          !RigidBodyUnilateralContact::buildInteriorPointContactRows(
              ctx, d, mu, normals, node_dofs, B_t, gaps, missing, w_t));
    }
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
