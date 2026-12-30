/*!
 * \file   tests/InteriorPointContactResolutionTest.cxx
 * \brief  Tests of the condensed resolution of the contact-friction SOCCP
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Constraints/InteriorPointContactResolution.hxx"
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

  // the hand-computed solution of a one-node two dimensional problem: the
  // contact normal is (0,1) (the structure is below the body), the tangent
  // basis of the rows is t1 = (-1,0); the equilibrium reads
  // k du = B_t^T rt - res and the kinematics the clearance g - du_y and the
  // slip -du_x (the slip since the beginning of the time step, zero here)
  struct Case2D {
    std::vector<real> res;   // the structural residual
    real gap = 0.0;          // the gap at the current estimate
    std::vector<real> rt;    // the reactions, rescaled variables
    std::vector<real> du;    // the displacement correction
    std::vector<real> load;  // the contact action on the structure
    std::vector<real> T;     // the friction forces in the tangent basis
  };

  // stick: the slip vanishes, the tangential force is the residual tangential
  // component, the normal force the residual normal component
  Case2D stick_case() {
    return Case2D{.res = {0.5, -2.0},
                  .gap = 0.0,
                  .rt = {2.0, -5.0 / 3.0},
                  .du = {0.0, 0.0},
                  .load = {0.5, -2.0},
                  .T = {-0.5}};
  }

  // slip: the reaction is on the cone boundary, opposite to the slip: with
  // mu P = 0.6 and the tangential residual 5, the correction is
  // du_x = (0.6 - 5)/k and the tangential reaction -P
  Case2D slip_case() {
    return Case2D{.res = {5.0, -2.0},
                  .gap = 0.0,
                  .rt = {2.0, -2.0},
                  .du = {-4.4, 0.0},
                  .load = {0.6, -2.0},
                  .T = {-0.6}};
  }

  // take-off: the node is clear of the body and carries no force: the
  // correction is the free equilibrium correction
  Case2D takeoff_case() {
    return Case2D{.res = {0.0, 5.0},
                  .gap = 0.5,
                  .rt = {0.0, 0.0},
                  .du = {0.0, -5.0},
                  .load = {0.0, 0.0},
                  .T = {0.0}};
  }

  // a model whose linear solver returns values which are not numbers
  struct FailingLinearSolverModel final : InteriorPointContactReducedModel {
    using InteriorPointContactReducedModel::InteriorPointContactReducedModel;
    bool linearStep(const mfem::Vector& state,
                    const mfem::Vector&,
                    mfem::Vector& delta) const override {
      delta.SetSize(state.Size());
      delta = std::numeric_limits<real>::quiet_NaN();
      return true;
    }
  };

}  // namespace

struct InteriorPointContactResolutionTest final : public tfel::tests::TestCase {
  InteriorPointContactResolutionTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "InteriorPointContactResolutionTest") {}

  tfel::tests::TestResult execute() override {
    this->testTwoDimensions();
    this->testReducedRoute();
    this->testMixedNodes();
    this->testThreeDimensions();
    this->testStructureHeldByContact();
    this->testIndefiniteTangent();
    this->testProblemWithoutSolution();
    this->testStiffDegreesOfFreedom();
    this->testSmallForces();
    this->testNoContactRows();
    this->testInvalidSizes();
    this->testFailureOfTheLinearSolver();
    return this->result;
  }

 private:
  // check a component of the result against a hand-computed value
  void checkComponent(const char* what,
                      const mfem::Vector& v,
                      const int i,
                      const real expected,
                      const real tolerance) {
    TFEL_TESTS_CHECK(std::abs(v[i] - expected) < tolerance);
    if (!(std::abs(v[i] - expected) < tolerance)) {
      std::cerr << what << "[" << i << "]: " << v[i] << " != " << expected
                << std::endl;
    }
  }

  // run a one-node two dimensional case and check the mapping back
  void run2D(const Case2D& c,
             const char* name,
             const InteriorPointContactResolution::Route route =
                 InteriorPointContactResolution::Route::extended) {
    const int d = 2, N = 2;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeVector({0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}};
    const std::vector<real> gaps = {c.gap};
    const std::vector<mfem::Vector> slips = {makeVector({0.0, 0.0})};
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    const auto result = InteriorPointContactResolution::solve(
        ctx, solver, makeA(N), makeVector(c.res), d, mu, normals, node_dofs,
        gaps, slips, 1e-10, InteriorPointContact::Parameters{}, false, 200,
        route);
    TFEL_TESTS_ASSERT(result.failure.empty());
    TFEL_TESTS_ASSERT(result.driver.converged);
    checkComponent(name, result.rt, 0, c.rt[0], 1e-8);
    checkComponent(name, result.rt, 1, c.rt[1], 1e-8);
    checkComponent(name, result.du, 0, c.du[0], 1e-8);
    checkComponent(name, result.du, 1, c.du[1], 1e-8);
    checkComponent(name, result.P, 0, c.rt[0], 1e-8);
    checkComponent(name, result.T, 0, c.T[0], 1e-8);
    checkComponent(name, result.load, 0, c.load[0], 1e-8);
    checkComponent(name, result.load, 1, c.load[1], 1e-8);
  }

  void testTwoDimensions() {
    run2D(stick_case(), "stick");
    run2D(slip_case(), "slip");
    run2D(takeoff_case(), "take-off");
  }

  // the reduced route (the dense Schur condensation, the validation route)
  // solves the same SOCCP as the extended route: the same hand-computed
  // values are checked. The ANM fallback is route-independent (it always runs
  // on the extended system), so this validates the reduced driver and the
  // mapping back, the parts specific to the route
  void testReducedRoute() {
    run2D(stick_case(), "reduced-stick",
          InteriorPointContactResolution::Route::reduced);
    run2D(slip_case(), "reduced-slip",
          InteriorPointContactResolution::Route::reduced);
    run2D(takeoff_case(), "reduced-take-off",
          InteriorPointContactResolution::Route::reduced);
  }

  void testMixedNodes() {
    // two decoupled nodes: stick and slip at the same time, the states
    // emerging from the path node by node
    const int d = 2, N = 4;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeVector({0.0, 1.0}),
                                               makeVector({0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}, {2, 3}};
    const std::vector<real> gaps = {0.0, 0.0};
    const std::vector<mfem::Vector> slips = {makeVector({0.0, 0.0}),
                                             makeVector({0.0, 0.0})};
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    const auto result = InteriorPointContactResolution::solve(
        ctx, solver, makeA(N), makeVector({0.5, -2.0, 5.0, -2.0}), d, mu,
        normals, node_dofs, gaps, slips, 1e-10);
    TFEL_TESTS_ASSERT(result.failure.empty());
    TFEL_TESTS_ASSERT(result.driver.converged);
    // node 0: stick, node 1: slip
    checkComponent("mixed", result.P, 0, 2.0, 1e-8);
    checkComponent("mixed", result.P, 1, 2.0, 1e-8);
    checkComponent("mixed", result.T, 0, -0.5, 1e-8);
    checkComponent("mixed", result.T, 1, -0.6, 1e-8);
    checkComponent("mixed", result.du, 0, 0.0, 1e-8);
    checkComponent("mixed", result.du, 1, 0.0, 1e-8);
    checkComponent("mixed", result.du, 2, -4.4, 1e-8);
    checkComponent("mixed", result.du, 3, 0.0, 1e-8);
  }

  void testThreeDimensions() {
    // one node, d = 3: the normal is (0,0,1), the tangent basis of the rows
    // is t1 = (0,-1,0) and t2 = (1,0,0); the stick state carries the
    // tangential reaction in both components
    const int d = 3, N = 3;
    const real mu = 0.4;
    const std::vector<mfem::Vector> normals = {makeVector({0.0, 0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1, 2}};
    const std::vector<real> gaps = {0.0};
    const std::vector<mfem::Vector> slips = {makeVector({0.0, 0.0, 0.0})};
    // the residual is the contact action at equilibrium (du = 0):
    // load = -P n + mu t1 rt_1 + mu t2 rt_2 with rt = (2, 0.75, -0.25)
    const std::vector<real> res = {-0.1, -0.3, -2.0};
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    const auto result = InteriorPointContactResolution::solve(
        ctx, solver, makeA(N), makeVector(res), d, mu, normals, node_dofs, gaps,
        slips, 1e-10);
    TFEL_TESTS_ASSERT(result.failure.empty());
    TFEL_TESTS_ASSERT(result.driver.converged);
    checkComponent("3d", result.rt, 0, 2.0, 1e-8);
    checkComponent("3d", result.rt, 1, 0.75, 1e-8);
    checkComponent("3d", result.rt, 2, -0.25, 1e-8);
    checkComponent("3d", result.P, 0, 2.0, 1e-8);
    checkComponent("3d", result.T, 0, 0.3, 1e-8);
    checkComponent("3d", result.T, 1, -0.1, 1e-8);
    checkComponent("3d", result.du, 0, 0.0, 1e-8);
    checkComponent("3d", result.du, 1, 0.0, 1e-8);
    checkComponent("3d", result.du, 2, 0.0, 1e-8);
    checkComponent("3d", result.load, 0, -0.1, 1e-8);
    checkComponent("3d", result.load, 1, -0.3, 1e-8);
    checkComponent("3d", result.load, 2, -2.0, 1e-8);
  }

  // a pressed and sheared node, whose tangential displacement is only held by
  // the friction: the tangential stiffness of the structure is positive, null
  // or negative. The solution shall not depend on the units
  void testStructureHeldByContact() {
    const auto mu = real{0.3};
    const auto stiffness = real{1e3};
    for (const auto d : {2, 3}) {
      auto normal = mfem::Vector(d);
      normal = 0.0;
      normal[d - 1] = 1.0;
      auto slip = mfem::Vector(d);
      slip = 0.0;
      auto dofs = std::vector<int>(d);
      for (int i = 0; i != d; ++i) {
        dofs[i] = i;
      }
      for (const auto force : {1e-6, 1e-3, 1., 1e6}) {
        for (const auto length : {1e-3, 1.}) {
          // ratio of the shear force to the Coulomb bound: no equilibrium
          // exists above one if the structure has no tangential stiffness. With
          // a negative stiffness, the node may also slide, which is an unstable
          // equilibrium: the shear force is far from the bound
          for (const auto [tangential_ratio, shear_ratio] :
               {std::pair{1., 0.5}, std::pair{0., 0.5}, std::pair{0., 0.9},
                std::pair{-0.01, 0.5}, std::pair{0., 1.5}}) {
            const auto k = stiffness * force / length;
            auto A = mfem::SparseMatrix(d, d);
            for (int i = 0; i != d; ++i) {
              A.Add(i, i, (i == d - 1) ? k : tangential_ratio * k);
            }
            A.Finalize();
            auto res = mfem::Vector(d);
            res = 0.0;
            res[0] = shear_ratio * mu * force;
            res[d - 1] = -force;
            mfem::UMFPackSolver solver;
            auto ctx = Context{};
            const auto result = InteriorPointContactResolution::solve(
                ctx, solver, A, res, d, mu, {normal}, {dofs}, {0.0}, {slip},
                1e-12);
            if (shear_ratio > 1) {
              TFEL_TESTS_CHECK(!result.failure.empty());
              continue;
            }
            TFEL_TESTS_CHECK(result.failure.empty());
            if (!result.failure.empty()) {
              continue;
            }
            // the node sticks: the contact balances the loads
            for (int i = 0; i != d; ++i) {
              checkComponent("held", result.load, i, res[i], 1e-5 * force);
              checkComponent("held", result.du, i, 0.0, 1e-5 * force / k);
            }
          }
        }
      }
    }
  }  // end of testStructureHeldByContact

  // solve a one-node two dimensional problem. The contact normal is (0,1) and
  // there is no slip at the current estimate
  static InteriorPointContactResolution::Result solveOneNodeProblem(
      const mfem::SparseMatrix& A,
      const std::vector<real>& res,
      const real gap,
      const real mu) {
    const std::vector<mfem::Vector> normals = {makeVector({0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}};
    const std::vector<real> gaps = {gap};
    const std::vector<mfem::Vector> slips = {makeVector({0.0, 0.0})};
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    return InteriorPointContactResolution::solve(
        ctx, solver, A, makeVector(res), 2, mu, normals, node_dofs, gaps, slips,
        1e-10);
  }

  // a symmetric 2 x 2 structural tangent
  static mfem::SparseMatrix makeTangent(const real xx,
                                        const real xy,
                                        const real yy) {
    mfem::SparseMatrix A(2, 2);
    A.Add(0, 0, xx);
    A.Add(0, 1, xy);
    A.Add(1, 0, xy);
    A.Add(1, 1, yy);
    A.Finalize();
    return A;
  }

  // the structural tangent is computed without the contact: it may have a
  // negative direction, although the structure held by the contact is stable.
  // The solution of each problem is the only one of the four states of the
  // node (open, sticking, sliding in both directions) which is admissible
  void testIndefiniteTangent() {
    // sliding: the slip follows from the equilibrium in the direction x and
    // the pressure from the one in the direction y
    const auto r = solveOneNodeProblem(makeTangent(-1, -1, 4), {4, -4}, 0, 0.5);
    TFEL_TESTS_CHECK(r.failure.empty());
    if (r.failure.empty()) {
      checkComponent("indefinite", r.du, 0, 12, 1e-6);
      checkComponent("indefinite", r.du, 1, 0, 1e-6);
      checkComponent("indefinite", r.P, 0, 16, 1e-6);
    }
    const auto r2 =
        solveOneNodeProblem(makeTangent(-1, -1, 2), {-2, -4}, 0.5, 0.5);
    TFEL_TESTS_CHECK(r2.failure.empty());
    if (r2.failure.empty()) {
      checkComponent("indefinite", r2.du, 0, -8.0 / 3, 1e-6);
      checkComponent("indefinite", r2.du, 1, 0.5, 1e-6);
    }
  }

  // none of the four states of the node is admissible: the resolution must
  // fail and not return a root of the equations which violates the laws of
  // contact and friction
  void testProblemWithoutSolution() {
    const auto r =
        solveOneNodeProblem(makeTangent(3, -1, -1), {2, -1}, -0.5, 0.5);
    TFEL_TESTS_CHECK(!r.failure.empty());
    TFEL_TESTS_CHECK(!r.driver.converged);
  }

  // a node of the structure, which is not in contact, is much stiffer than the
  // contact node, and its large residual must not degrade the precision
  void testStiffDegreesOfFreedom() {
    const auto k = real{1e5};
    auto A = mfem::SparseMatrix(3, 3);
    for (const auto i : {0, 1}) {
      A.Add(i, i, 2);
    }
    A.Add(1, 2, -1);
    A.Add(2, 1, -1);
    A.Add(2, 2, k);
    A.Finalize();
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    // the stiff degree of freedom moves by one and pushes the node on the body
    const auto r = InteriorPointContactResolution::solve(
        ctx, solver, A, makeVector({0.1, 0, -k}), 2, 0.3,
        {makeVector({0.0, 1.0})}, {{0, 1}}, {0.0}, {makeVector({0.0, 0.0})},
        1e-10);
    TFEL_TESTS_ASSERT(r.failure.empty());
    checkComponent("stiff", r.du, 0, 0, 1e-8);
    checkComponent("stiff", r.du, 1, 0, 1e-8);
    checkComponent("stiff", r.du, 2, 1, 1e-8);
    checkComponent("stiff", r.P, 0, 1, 1e-8);
    checkComponent("stiff", r.load, 0, 0.1, 1e-8);
  }

  // a node of a soft structure in contact, and a distant node of a stiff one:
  // the contact force is small with respect to the products of the stiffnesses
  // and of the gaps
  void testSmallForces() {
    auto A = mfem::SparseMatrix(4, 4);
    A.Add(0, 0, 1);
    A.Add(1, 1, 1);
    A.Add(2, 2, 1e6);
    A.Add(3, 3, 1e6);
    A.Finalize();
    const auto normal = makeVector({0.0, 1.0});
    const auto slip = makeVector({0.0, 0.0});
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    const auto r = InteriorPointContactResolution::solve(
        ctx, solver, A, makeVector({0, -1e-3, 0, 0}), 2, 0.3, {normal, normal},
        {{0, 1}, {2, 3}}, {0.0, 1.0}, {slip, slip}, 1e-10);
    TFEL_TESTS_ASSERT(r.failure.empty());
    checkComponent("small forces", r.P, 0, 1e-3, 1e-9);
    checkComponent("small forces", r.P, 1, 0, 1e-9);
    checkComponent("small forces", r.du, 1, 0, 1e-9);
  }

  void testNoContactRows() {
    // no candidate row: the resolution reduces to the free equilibrium
    // correction du = -A^-1 res
    const int d = 2, N = 2;
    const std::vector<mfem::Vector> normals;
    const std::vector<std::vector<int>> node_dofs;
    const std::vector<real> gaps;
    const std::vector<mfem::Vector> slips;
    mfem::UMFPackSolver solver;
    auto ctx = Context{};
    const auto result = InteriorPointContactResolution::solve(
        ctx, solver, makeA(N), makeVector({0.5, -2.0}), d, 0.3, normals,
        node_dofs, gaps, slips, 1e-10);
    TFEL_TESTS_ASSERT(result.failure.empty());
    TFEL_TESTS_ASSERT(result.driver.converged);
    checkComponent("none", result.du, 0, -0.5, 1e-12);
    checkComponent("none", result.du, 1, 2.0, 1e-12);
    checkComponent("none", result.load, 0, 0.0, 1e-12);
    checkComponent("none", result.load, 1, 0.0, 1e-12);
    TFEL_TESTS_ASSERT(result.P.Size() == 0);
    TFEL_TESTS_ASSERT(result.T.Size() == 0);
  }

  void testFailureOfTheLinearSolver() {
    auto W = mfem::DenseMatrix(2, 2);
    W = 0.0;
    W(0, 0) = W(1, 1) = 1.0;
    const auto q = makeVector({-1.0, 0.1});
    const auto model = FailingLinearSolverModel{W, q, 1, 2};
    auto ctx = Context{};
    TFEL_TESTS_CHECK(
        !InteriorPointContact::solve(ctx, model, 1, 2, 1e-10).converged);
    TFEL_TESTS_CHECK(
        !InteriorPointContactResolution::solveFromSeveralStartingPoints(
             ctx, model, 1, 2, 1e-10, InteriorPointContact::Parameters{})
             .converged);
  }  // end of testFailureOfTheLinearSolver

  void testInvalidSizes() {
    const int d = 2;
    const real mu = 0.3;
    const std::vector<mfem::Vector> normals = {makeVector({0.0, 1.0})};
    const std::vector<std::vector<int>> node_dofs = {{0, 1}};
    const std::vector<real> gaps = {0.0};
    const std::vector<mfem::Vector> slips = {makeVector({0.0, 0.0})};
    mfem::UMFPackSolver solver;
    // a slip vector of the wrong size
    {
      auto ctx = Context{};
      const std::vector<mfem::Vector> bad_slips = {makeVector({0.0, 0.0, 0.0})};
      TFEL_TESTS_CHECK(!InteriorPointContactResolution::solve(
                            ctx, solver, makeA(2), makeVector({0.0, 0.0}), d,
                            mu, normals, node_dofs, gaps, bad_slips, 1e-10)
                            .failure.empty());
    }
    // a residual of the wrong size
    {
      auto ctx = Context{};
      TFEL_TESTS_CHECK(!InteriorPointContactResolution::solve(
                            ctx, solver, makeA(2), makeVector({0.0, 0.0, 0.0}),
                            d, mu, normals, node_dofs, gaps, slips, 1e-10)
                            .failure.empty());
    }
    // a normal of the wrong size: the rows assembly fails
    {
      auto ctx = Context{};
      const std::vector<mfem::Vector> bad_normals = {
          makeVector({0.0, 1.0, 0.0})};
      TFEL_TESTS_CHECK(!InteriorPointContactResolution::solve(
                            ctx, solver, makeA(2), makeVector({0.0, 0.0}), d,
                            mu, bad_normals, node_dofs, gaps, slips, 1e-10)
                            .failure.empty());
    }
  }
};

TFEL_TESTS_GENERATE_PROXY(InteriorPointContactResolutionTest,
                          "InteriorPointContactResolutionTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("InteriorPointContactResolutionTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main