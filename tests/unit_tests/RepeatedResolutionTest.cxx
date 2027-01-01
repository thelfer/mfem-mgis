/*!
 * \file   tests/unit_tests/RepeatedResolutionTest.cxx
 * \brief  Tests that a non linear evolution problem can be solved several
 * times within the same time step and that update and revert are correctly
 * taken into account.
 *
 * The problem is solved twice per time step. The first resolution uses a
 * prediction strategy and a relative convergence criterion; its initial
 * residual norm provides the reference norm of the resolution. The second
 * resolution disables the prediction and builds an absolute convergence
 * criterion from the reference norm of the first resolution, so that both
 * resolutions share the same effective criterion. Both must converge to the
 * same solution.
 *
 * The update and revert operations are then checked: revert discards the
 * state at the end of the time step (u1 = u0) while update commits it
 * (u0 = u1), so that the next time step starts from the committed state.
 *
 * \author Thomas Helfer
 * \date   24/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief test parameters, filled by main
mfem_mgis::unit_tests::TestParameters test_parameters;

/*!
 * \brief parameters of the non linear evolution problem used by the checks
 * \return the problem parameters
 */
static mfem_mgis::Parameters problemParameters() {
  using namespace mfem_mgis;
  return Parameters{{"MeshFileName", test_parameters.mesh_file},
                    {"FiniteElementFamily", "H1"},
                    {"FiniteElementOrder", test_parameters.order},
                    {"UnknownsSize", 3},
                    {"Hypothesis", "Tridimensional"},
                    {"Parallel", bool(test_parameters.parallel)}};
}

/*!
 * \brief set up a non linear evolution problem governed by an isotropic
 * linear elastic behaviour, clamped on the first boundary of the mesh and
 * pulled along x on the second one. The pulling displacement grows with
 * time, so that the solution evolves from one time step to the next one
 * \param[in, out] ctx: execution context
 * \param[in, out] problem: non linear evolution problem
 */
static void setupProblem(mgis::Context& ctx,
                         mfem_mgis::NonLinearEvolutionProblem& problem) {
  using namespace mfem_mgis;
  auto or_die = ctx.getFatalFailureHandler();
  // the mesh contains elements labelled with two different attributes, hence
  // two materials. A linear elastic behaviour is used: the tangent operator
  // is fixed, so that the state at the end of a resolution is exactly solution
  // of the next one and the second resolution converges without iteration
  for (const size_type m : {1, 2}) {
    problem.addBehaviourIntegrator(ctx, "Mechanics", m,
                                   test_parameters.library,
                                   test_parameters.behaviour) |
        or_die;
    auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
    // Lamé coefficients of a material with E = 200 GPa and nu = 0.3
    constexpr const auto lambda = 1.153846153846153e11;
    constexpr const auto mu = 7.692307692307692e10;
    for (auto* s : {&mat.s0, &mat.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           lambda) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", mu) |
          or_die;
    }
  }
  // clamped on the first boundary, displacement along x on the second one
  const auto fed = problem.getFiniteElementDiscretization();
  for (size_type c = 0; c != 3; ++c) {
    problem.addBoundaryCondition(
        ctx,
        make_unique<UniformDirichletBoundaryCondition>(ctx, fed, 1, c) |
            or_die) |
        or_die;
  }
  // the pulling displacement vanishes at t = 0. The case of an imposed
  // displacement which is not consistent with the unknowns at the beginning
  // of the time step is treated by ConstraintNonRegressionTest
  problem.addBoundaryCondition(
      ctx,
      make_unique<UniformDirichletBoundaryCondition>(
          ctx, fed, 2, 0,
          [](const real t) noexcept { return 1e-3 * t; }) |
          or_die) |
      or_die;
  unit_tests::setLinearSolver(may_abort, ctx, problem, test_parameters);
  // a default set of solver parameters; the individual checks adjust them
  problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                    {"RelativeTolerance", 1e-10},
                                    {"AbsoluteTolerance", 0.},
                                    {"MaximumNumberOfIterations", 50}}) |
      or_die;
}  // end of setupProblem

/*!
 * \brief copy the unknowns into a plain vector
 * \param[in] v: vector of unknowns
 * \return the copy
 */
static std::vector<mfem_mgis::real> snapshot(const mfem::Vector& v) {
  std::vector<mfem_mgis::real> s(v.Size());
  for (mfem_mgis::size_type i = 0; i != v.Size(); ++i) {
    s[i] = v[i];
  }
  return s;
}

/*!
 * \brief maximum absolute difference between two vectors
 * \param[in] a: first vector
 * \param[in] b: second vector
 * \return the maximum absolute difference
 */
static mfem_mgis::real maxDiff(const std::vector<mfem_mgis::real>& a,
                               const std::vector<mfem_mgis::real>& b) {
  auto d = mfem_mgis::real{};
  for (std::size_t i = 0; i != a.size(); ++i) {
    d = std::max(d, std::abs(a[i] - b[i]));
  }
  return d;
}

struct RepeatedResolutionTest final : public tfel::tests::TestCase {
  RepeatedResolutionTest()
      : tfel::tests::TestCase("MFEMMGIS", "RepeatedResolutionTest") {
  }  // end of RepeatedResolutionTest
  tfel::tests::TestResult execute() override {
    auto ctx = mgis::Context{};
    this->checkRepeatedResolution(ctx);
    this->checkUpdateAndRevert(ctx);
    return this->result;
  }  // end of execute

 private:
  /*!
   * \brief solve the same problem twice per time step. The first resolution
   * uses a prediction and a relative criterion, the second one disables the
   * prediction and uses an absolute criterion built from the reference norm
   * of the first resolution. Both must converge to the same solution. The
   * time step is then committed with update
   * \param[in, out] ctx: execution context
   */
  void checkRepeatedResolution(mgis::Context& ctx);
  /*!
   * \brief check that revert discards the state at the end of the time step
   * (u1 = u0) while it is kept by update (u0 = u1). The problem is solved at
   * a non trivial time so that the state at the end of the time step differs
   * from the state at its beginning
   * \param[in, out] ctx: execution context
   */
  void checkUpdateAndRevert(mgis::Context& ctx);
};  // end of struct RepeatedResolutionTest

void RepeatedResolutionTest::checkRepeatedResolution(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto oproblem =
      construct<NonLinearEvolutionProblem>(ctx, problemParameters());
  TFEL_TESTS_ASSERT(isValid(oproblem));
  auto& problem = *oproblem;
  setupProblem(ctx, problem);
  constexpr const auto nbsteps = size_type{3};
  for (size_type i = 0; i != nbsteps; ++i) {
    const auto t = real(i);
    const auto dt = real{1};
    // the first resolution uses a prediction and a tight relative criterion;
    // its initial residual norm (the residual at the beginning of the time
    // step) provides the reference norm of the resolution
    problem.setPredictionPolicy(
        {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    TFEL_TESTS_ASSERT(problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-12},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", 50}}));
    const auto r1 = problem.solve(ctx, t, dt);
    if (!r1.status) {
      getErrorStream() << "non convergence of the first resolution at step "
                       << i + 1 << "\n"
                       << ctx.getErrorMessage() << "\n";
    }
    TFEL_TESTS_ASSERT(r1.status);
    const auto reference_norm = r1.initial_residual_norm;
    TFEL_TESTS_CHECK(reference_norm > real{});
    const auto u1_first = snapshot(problem.getUnknowns(ets));
    // the second resolution disables the prediction and uses an absolute
    // convergence criterion built from the reference norm of the first
    // resolution, so that both resolutions share the same effective criterion.
    // It starts from the state at the end of the previous resolution, which
    // is solution of the time step, hence the residual is built once and the
    // convergence criterion is already met: no iteration is required
    problem.setPredictionPolicy(
        {.strategy = PredictionStrategy::DEFAULT_PREDICTION});
    TFEL_TESTS_ASSERT(problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 0.},
              {"AbsoluteTolerance", reference_norm * 1e-10},
              {"MaximumNumberOfIterations", 50}}));
    const auto r2 = problem.solve(ctx, t, dt);
    if (!r2.status) {
      getErrorStream() << "non convergence of the second resolution at step "
                       << i + 1 << "\n"
                       << ctx.getErrorMessage() << "\n";
    }
    TFEL_TESTS_ASSERT(r2.status);
    // the second resolution at step i + 1 should converge without any
    // iteration because the convergence criterion is already met
    TFEL_TESTS_CHECK_EQUAL(r2.iterations, 0);
    // the state at the end of the time step is left unchanged by the second
    // resolution and matches the solution of the first one
    const auto u1_second = snapshot(problem.getUnknowns(ets));
    const auto d = maxDiff(u1_first, u1_second);
    if (d > 1e-12) {
      getErrorStream() << "the second resolution at step " << i + 1
                       << " does not match the first one (max diff: " << d
                       << ")\n";
    }
    TFEL_TESTS_CHECK(d <= 1e-12);
    // update commits the state at the end of the time step: the beginning of
    // the next time step must be the committed state
    const auto u1 = snapshot(problem.getUnknowns(ets));
    TFEL_TESTS_ASSERT(problem.update(ctx));
    const auto u0 = snapshot(problem.getUnknowns(bts));
    TFEL_TESTS_CHECK(maxDiff(u1, u0) <= 1e-14);
  }
}  // end of checkRepeatedResolution

void RepeatedResolutionTest::checkUpdateAndRevert(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto oproblem =
      construct<NonLinearEvolutionProblem>(ctx, problemParameters());
  TFEL_TESTS_ASSERT(isValid(oproblem));
  auto& problem = *oproblem;
  setupProblem(ctx, problem);
  problem.setPredictionPolicy(
      {.strategy = PredictionStrategy::DEFAULT_PREDICTION});
  // solve at a non trivial time: the state at the end of the time step
  // differs from the state at its beginning
  const auto r = problem.solve(ctx, real{1}, real{1});
  if (!r.status) {
    getErrorStream() << "non convergence of the resolution\n"
                     << ctx.getErrorMessage() << "\n";
  }
  TFEL_TESTS_ASSERT(r.status);
  const auto u0_snapshot = snapshot(problem.getUnknowns(bts));
  const auto u1_snapshot = snapshot(problem.getUnknowns(ets));
  // sanity check: the time step changed the state
  TFEL_TESTS_CHECK(maxDiff(u0_snapshot, u1_snapshot) >= 1e-12);
  // revert discards the state at the end of the time step: u1 = u0
  TFEL_TESTS_ASSERT(problem.revert(ctx));
  const auto u1_after_revert = snapshot(problem.getUnknowns(ets));
  TFEL_TESTS_CHECK(maxDiff(u0_snapshot, u1_after_revert) <= 1e-14);
  // after a revert, solving again the same time step reproduces the same
  // state at the end of the time step
  const auto r2 = problem.solve(ctx, real{1}, real{1});
  if (!r2.status) {
    getErrorStream() << "non convergence of the resolution after revert\n"
                     << ctx.getErrorMessage() << "\n";
  }
  TFEL_TESTS_ASSERT(r2.status);
  const auto u1_after_resolved = snapshot(problem.getUnknowns(ets));
  TFEL_TESTS_CHECK(maxDiff(u1_snapshot, u1_after_resolved) <= 1e-8);
  // update commits the state at the end of the time step: u0 = u1
  TFEL_TESTS_ASSERT(problem.update(ctx));
  const auto u0_after_update = snapshot(problem.getUnknowns(bts));
  TFEL_TESTS_CHECK(maxDiff(u1_snapshot, u0_after_update) <= 1e-14);
}  // end of checkUpdateAndRevert

TFEL_TESTS_GENERATE_PROXY(RepeatedResolutionTest, "RepeatedResolutionTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  //
  mfem_mgis::unit_tests::parseCommandLineOptions(test_parameters, argc,
                                                 argv);
  //
  auto& m = tfel::tests::TestManager::getTestManager();
#ifdef MFEM_USE_MPI
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    m.addTestOutput(std::cout);
    m.addXMLTestOutput("RepeatedResolutionTest.xml");
  }
#else
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("RepeatedResolutionTest.xml");
#endif /* MFEM_USE_MPI */
  //
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main