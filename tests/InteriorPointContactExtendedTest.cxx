/*!
 * \file   tests/InteriorPointContactExtendedTest.cxx
 * \brief  Tests of the extended sparse route of the contact-friction SOCCP
 * resolution: the reduced and extended linear models of the Mehrotra
 * iteration, driven on the same manufactured problem, must converge to the
 * same solution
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
#include "MFEMMGIS/Constraints/ContactSchurReduction.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContact.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactModel.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include <mfem/linalg/sparsemat.hpp>
#include <mfem/linalg/solvers.hpp>
#include <mfem/linalg/vector.hpp>

using namespace mfem_mgis;

namespace {

  mfem::Vector makeVector(const std::vector<real>& v) {
    mfem::Vector x(v.size());
    for (std::size_t k = 0; k != v.size(); ++k) {
      x[k] = v[k];
    }
    return x;
  }

  // the free structural tangent: unit isotropic springs on every dof
  mfem::SparseMatrix makeA(const int N, const real k = 1.0) {
    mfem::SparseMatrix A(N, N);
    for (int i = 0; i != N; ++i) {
      A.Add(i, i, k);
    }
    A.Finalize();
    return A;
  }

}  // namespace

struct InteriorPointContactExtendedTest final : public tfel::tests::TestCase {
  InteriorPointContactExtendedTest()
      : tfel::tests::TestCase("MFEMMGIS", "InteriorPointContactExtendedTest") {}

  tfel::tests::TestResult execute() override {
    this->testTwoDimensions();
    this->testThreeDimensions();
    this->testParallelPartition();
    return this->result;
  }

 private:
  // run both routes on the same manufactured problem and compare the
  // solution blocks: the reduced route condenses the structural dofs (the
  // dense Schur complement), the extended route keeps them (the sparse
  // coupled system): the Mehrotra iteration is the same skeleton
  void runBoth(const int d,
               const std::vector<mfem::Vector>& normals,
               const std::vector<std::vector<int>>& node_dofs,
               const std::vector<real>& gaps,
               const std::vector<mfem::Vector>& slips,
               const std::vector<real>& res,
               const char* name) {
    const int n = static_cast<int>(normals.size());
    const int N = static_cast<int>(res.size());
    const real mu = 0.3;
    // the rescaled rows and the gap-driven kinematic term
    mfem::SparseMatrix B_t(n * d, N);
    mfem::Vector w_t(n * d);
    auto rows_ctx = Context{};
    TFEL_TESTS_ASSERT(RigidBodyUnilateralContact::buildInteriorPointContactRows(
        rows_ctx, d, mu, normals, node_dofs, B_t, gaps, slips, w_t));
    B_t.Finalize();
    // the reduced route: the condensation, then the dense driver
    mfem::UMFPackSolver ls;
    auto ctx = Context{};
    const auto reduced = ContactSchurReduction::reduce(ctx, ls, makeA(N), B_t,
                                                       makeVector(res), w_t);
    TFEL_TESTS_ASSERT(reduced.failure.empty());
    const auto r_red =
        InteriorPointContact::solve(ctx, reduced.W, reduced.q, n, d, 1e-10);
    if (!r_red.converged) {
      std::cerr << name
                << ": the reduced route did not converge: " << r_red.failure
                << std::endl;
    }
    TFEL_TESTS_ASSERT(r_red.converged);
    // the extended route: the sparse coupled system. The model holds its
    // inputs by reference: they shall outlive it
    const mfem::SparseMatrix A = makeA(N);
    const mfem::Vector res_v = makeVector(res);
    const InteriorPointContactExtendedModel model(A, B_t, res_v, w_t, n, d);
    const auto r_ext = InteriorPointContact::solve(ctx, model, n, d, 1e-10);
    if (!r_ext.converged) {
      std::cerr << name
                << ": the extended route did not converge: " << r_ext.failure
                << std::endl;
    }
    TFEL_TESTS_ASSERT(r_ext.converged);
    // the solution blocks agree
    for (int i = 0; i != n * d; ++i) {
      TFEL_TESTS_CHECK(std::abs(r_red.rt[i] - r_ext.rt[i]) < 1e-9);
      TFEL_TESTS_CHECK(std::abs(r_red.wt[i] - r_ext.wt[i]) < 1e-9);
    }
    for (int i = 0; i != n; ++i) {
      TFEL_TESTS_CHECK(std::abs(r_red.s[i] - r_ext.s[i]) < 1e-9);
    }
    // the displacement correction of the extended route is the free
    // equilibrium correction at the reactions: du = A^-1 (B_t^T rt - res)
    mfem::Vector tmp(N);
    B_t.MultTranspose(r_ext.rt, tmp);
    tmp -= res_v;
    mfem::UMFPackSolver ls2;
    ls2.SetOperator(A);
    mfem::Vector du_ref(N);
    ls2.Mult(tmp, du_ref);
    for (int i = 0; i != N; ++i) {
      TFEL_TESTS_CHECK(std::abs(du_ref[i] - r_ext.du[i]) < 1e-9);
    }
    // the Coulomb law holds at the returned reactions (the cone and the
    // saturation of the slip branch)
    for (int i = 0; i != n; ++i) {
      const real P = r_ext.rt[i * d + 0];
      real norm2 = 0.0;
      for (int k = 1; k != d; ++k) {
        norm2 += r_ext.rt[i * d + k] * r_ext.rt[i * d + k];
      }
      TFEL_TESTS_CHECK(P >= -1e-9);
      // the cone in the rescaled variables: |rt_T| <= rt_0 (mu is absorbed
      // by the rescaling of the rows)
      TFEL_TESTS_CHECK(std::sqrt(norm2) <= P + 1e-9);
    }
    std::cerr << name << ": iterations red " << r_red.iterations << " ext "
              << r_ext.iterations << std::endl;
  }

  void testTwoDimensions() {
    // stick: the node is on the surface, the tangential force is below the
    // bound, the slip vanishes
    this->runBoth(2, {makeVector({0.0, 1.0})}, {{0, 1}}, {0.0},
                  {makeVector({0.0, 0.0})}, {0.5, -2.0}, "stick");
    // slip: the tangential residual is above the bound, the reaction is on
    // the cone boundary, opposite to the slip
    this->runBoth(2, {makeVector({0.0, 1.0})}, {{0, 1}}, {0.0},
                  {makeVector({0.0, 0.0})}, {5.0, -2.0}, "slip");
    // take-off: the node is clear of the body, no force
    this->runBoth(2, {makeVector({0.0, 1.0})}, {{0, 1}}, {0.5},
                  {makeVector({0.0, 0.0})}, {0.0, 5.0}, "take-off");
  }

  void testParallelPartition() {
    // mock two-rank partitioning (no MPI: the partitioning is pure logic):
    // rank 0 owns 3 primary dofs and 4 extended rows, rank 1 owns 2 and 3
    const std::vector<int> local_primary = {3, 2};
    const std::vector<int> local_rows = {4, 3};
    const auto p0 =
        InteriorPointContactExtendedModel::computeParallelPartition(
            0, 2, local_primary, local_rows,
            {{12, 2}, {10, 0}, {11, 1}});
    // oprim = [0, 7, 12], orow = [3, 9], total = 12
    TFEL_TESTS_CHECK(p0.oprim[0] == 0);
    TFEL_TESTS_CHECK(p0.oprim[1] == 7);
    TFEL_TESTS_CHECK(p0.oprim[2] == 12);
    TFEL_TESTS_CHECK(p0.orow[0] == 3);
    TFEL_TESTS_CHECK(p0.orow[1] == 9);
    TFEL_TESTS_CHECK(p0.total == 12);
    // the column map is sorted by true dof number: the out-of-order input is
    // sorted, and the positions are the interleaved ones of rank 0
    TFEL_TESTS_CHECK(p0.lookup.size() == 3);
    TFEL_TESTS_CHECK(p0.lookup[0].first == 10);
    TFEL_TESTS_CHECK(p0.lookup[0].second == 0);
    TFEL_TESTS_CHECK(p0.lookup[1].first == 11);
    TFEL_TESTS_CHECK(p0.lookup[1].second == 1);
    TFEL_TESTS_CHECK(p0.lookup[2].first == 12);
    TFEL_TESTS_CHECK(p0.lookup[2].second == 2);
    const auto p1 =
        InteriorPointContactExtendedModel::computeParallelPartition(
            1, 2, local_primary, local_rows, {{21, 1}, {20, 0}});
    // rank 1 positions start at its primary offset, 7
    TFEL_TESTS_CHECK(p1.lookup[0].first == 20);
    TFEL_TESTS_CHECK(p1.lookup[0].second == 7);
    TFEL_TESTS_CHECK(p1.lookup[1].first == 21);
    TFEL_TESTS_CHECK(p1.lookup[1].second == 8);
  }

  void testThreeDimensions() {
    // stick in 3D: the normal is (0,0,1), the tangent basis of the rows is
    // t1 = (0,-1,0) and t2 = (1,0,0)
    this->runBoth(3, {makeVector({0.0, 0.0, 1.0})}, {{0, 1, 2}}, {0.0},
                  {makeVector({0.0, 0.0, 0.0})}, {-0.1, -0.3, -2.0},
                  "stick-3d");
  }
};

TFEL_TESTS_GENERATE_PROXY(InteriorPointContactExtendedTest,
                          "InteriorPointContactExtendedTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointContactExtendedTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main