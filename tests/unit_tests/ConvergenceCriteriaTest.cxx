/*!
 * \file   tests/unit_tests/ConvergenceCriteriaTest.cxx
 * \brief  Tests of the ConvergenceCriteria parameter of the non linear solvers
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cstdlib>
#include <iostream>
#include <string>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief parameters of the test
static mfem_mgis::unit_tests::TestParameters params;

//! \brief reference thermodynamic force amplitude used in the tests
static constexpr mfem_mgis::real reference_amplitude = 150e6;

struct ConvergenceCriteriaTest final : public tfel::tests::TestCase {
  ConvergenceCriteriaTest()
      : tfel::tests::TestCase("MFEMMGIS", "ConvergenceCriteriaTest") {}
  tfel::tests::TestResult execute() override {
    this->testDefaultCriterion();
    this->testDefaultCriterionWithZeroTolerances();
    this->testDefaultCriterionRefreshed();
    this->testUserCriterionNotReplaced();
    this->testMultipleCriteria();
    this->testMutuallyExclusiveParameters();
    this->testTolerancesNotAllowedWithCriteria();
    this->testEmptyList();
    this->testUnsatisfiableCriterion();
    return this->result;
  }

 private:
  /*!
   * \brief set up a non linear evolution problem governed by a linear elastic
   * behaviour, clamped on the first boundary of the mesh and pulled on the
   * second one
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   */
  static void setup_problem(mfem_mgis::Context& ctx,
                            mfem_mgis::NonLinearEvolutionProblem& problem) {
    using namespace mfem_mgis;
    auto or_raise = ctx.getThrowingFailureHandler();
    // the mesh contains elements labelled with two different attributes, hence
    // two materials. The behaviour integrators are able to compute the
    // reference elementary residual norm because the reference thermodynamic
    // force amplitude is set
    for (const size_type m : {1, 2}) {
      problem.addBehaviourIntegrator(
          ctx, "Mechanics", m, params.library, params.behaviour,
          Parameters{{"ReferenceThermodynamicForceAmplitude",
                      Parameters{{"Value", reference_amplitude}}}}) |
          or_raise;
      auto& mat = problem.getMaterial(ctx, m, 0) | or_raise;
      for (auto* s : {&mat.s0, &mat.s1}) {
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_raise;
        mgis::behaviour::setMaterialProperty(ctx, *s, "YoungModulus", 200e9) |
            or_raise;
        mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.3) |
            or_raise;
      }
    }
    // clamped on the first boundary, displacement along x on the second one
    const auto fed = problem.getFiniteElementDiscretization();
    for (size_type c = 0; c != 3; ++c) {
      problem.addBoundaryCondition(
          ctx,
          make_unique<UniformDirichletBoundaryCondition>(ctx, fed, 1, c) |
              or_raise) |
          or_raise;
    }
    problem.addBoundaryCondition(
        ctx,
        make_unique<UniformDirichletBoundaryCondition>(
            ctx, fed, 2, 0, [](const real t) noexcept { return 1e-3 * t; }) |
            or_raise) |
        or_raise;
    unit_tests::setLinearSolver(may_abort, ctx, problem, params);
  }  // end of setup_problem

  /*!
   * \brief when no convergence criterion is configured through the
   * ConvergenceCriterion or ConvergenceCriteria parameter, the resolution
   * converges: the default L2 criterion built from the tolerances of the
   * solver is used
   */
  void testDefaultCriterion() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-8},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", 50}}) |
        or_raise;
    const auto output = problem.solve(ctx, 0, 1);
    if (!output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution with the default convergence criterion did not "
             "converge: "
          << ctx.getErrorMessage() << '\n';
    }
    TFEL_TESTS_CHECK(output.status);
  }  // end of testDefaultCriterion

  /*!
   * \brief the default L2 criterion is built from the tolerances of the
   * solver: zero tolerances prevent the convergence
   */
  void testDefaultCriterionWithZeroTolerances() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    constexpr auto max_iter = 3;
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 0.},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", max_iter}}) |
        or_raise;
    const auto output = problem.solve(ctx, 0, 1);
    // the default L2 criterion built from zero tolerances is never satisfied,
    // so the convergence is prevented until the maximum number of iterations
    // is reached
    TFEL_TESTS_CHECK(!output.status);
    TFEL_TESTS_CHECK(output.iterations == max_iter);
  }  // end of testDefaultCriterionWithZeroTolerances

  /*!
   * \brief the default L2 criterion is refreshed at each call to
   * setSolverParameters passing only solver parameters, so that the last
   * tolerances are the ones used by the resolution
   */
  void testDefaultCriterionRefreshed() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    // the default L2 criterion is first built from zero tolerances...
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 0.},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", 3}}) |
        or_raise;
    // ...and refreshed from the new tolerances passed by the next call, which
    // passes only solver parameters: the resolution converges, as the
    // criterion built from the zero tolerances would have prevented it
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-8},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", 50}}) |
        or_raise;
    const auto output = problem.solve(ctx, 0, 1);
    if (!output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution with the refreshed default convergence criterion "
             "did not converge: "
          << ctx.getErrorMessage() << '\n';
    }
    TFEL_TESTS_CHECK(output.status);
  }  // end of testDefaultCriterionRefreshed

  /*!
   * \brief a criterion configured through the ConvergenceCriterion parameter
   * is not replaced by the default L2 criterion by a subsequent call to
   * setSolverParameters passing only solver parameters
   */
  void testUserCriterionNotReplaced() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    constexpr auto max_iter = 3;
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", max_iter},
              {"ConvergenceCriterion",
               Parameters{{"ElementaryResidual",
                           Parameters{{"RelativeTolerance", 0.},
                                      {"AbsoluteTolerance", 0.}}}}}}) |
        or_raise;
    // this call passes only solver parameters: the criterion configured by
    // the user shall be kept
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", max_iter}}) |
        or_raise;
    // the elementary residual criterion is never satisfied, so the resolution
    // fails
    const auto output = problem.solve(ctx, 0, 1);
    TFEL_TESTS_CHECK(!output.status);
    TFEL_TESTS_CHECK(output.iterations == max_iter);
  }  // end of testUserCriterionNotReplaced

  /*!
   * \brief several convergence criteria can be configured through the
   * ConvergenceCriteria parameter and the resolution converges when all of
   * them are satisfied
   */
  void testMultipleCriteria() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", 50},
              {"ConvergenceCriteria",
               list{Parameters{{"L2", Parameters{{"RelativeTolerance", 1e-8}}}},
                    Parameters{{"ElementaryResidual",
                                Parameters{{"RelativeTolerance",
                                            1e-8}}}}}}}) |
        or_raise;
    const auto output = problem.solve(ctx, 0, 1);
    if (!output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution with several convergence criteria did not "
             "converge: "
          << ctx.getErrorMessage() << '\n';
    }
    TFEL_TESTS_CHECK(output.status);
  }  // end of testMultipleCriteria

  /*!
   * \brief the ConvergenceCriterion and ConvergenceCriteria parameters are
   * mutually exclusive
   */
  void testMutuallyExclusiveParameters() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    TFEL_TESTS_CHECK(isInvalid(problem.setSolverParameters(
        ctx, {{"ConvergenceCriterion", Parameters{{"L2", Parameters{}}}},
              {"ConvergenceCriteria",
               list{Parameters{{"L2", Parameters{}}}}}})));
  }  // end of testMutuallyExclusiveParameters

  /*!
   * \brief the RelativeTolerance and AbsoluteTolerance parameters are
   * mutually exclusive with the ConvergenceCriterion and ConvergenceCriteria
   * parameters, whether they are passed in the same call or in a call coming
   * after the configuration of a criterion
   */
  void testTolerancesNotAllowedWithCriteria() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    // the tolerances are not allowed in a call configuring a criterion
    TFEL_TESTS_CHECK(isInvalid(problem.setSolverParameters(
        ctx, {{"RelativeTolerance", 1e-8},
              {"ConvergenceCriterion", Parameters{{"L2", Parameters{}}}}})));
    TFEL_TESTS_CHECK(isInvalid(problem.setSolverParameters(
        ctx, {{"AbsoluteTolerance", 0.},
              {"ConvergenceCriteria",
               list{Parameters{{"L2", Parameters{}}}}}})));
    // configure a criterion...
    problem.setSolverParameters(
        ctx, {{"ConvergenceCriterion", Parameters{{"L2", Parameters{}}}}}) |
        or_raise;
    // ...the tolerances are not allowed anymore
    TFEL_TESTS_CHECK(isInvalid(problem.setSolverParameters(
        ctx, {{"RelativeTolerance", 1e-8}})));
    TFEL_TESTS_CHECK(isInvalid(problem.setSolverParameters(
        ctx, {{"AbsoluteTolerance", 0.}})));
  }  // end of testTolerancesNotAllowedWithCriteria

  /*!
   * \brief the ConvergenceCriteria parameter must not be empty
   */
  void testEmptyList() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    TFEL_TESTS_CHECK(
        isInvalid(problem.setSolverParameters(ctx, {{"ConvergenceCriteria",
                                                    list{}}})));
  }  // end of testEmptyList

  /*!
   * \brief the non linear solver converges when all the configured criteria
   * are satisfied: an unsatisfiable criterion makes the resolution fail
   */
  void testUnsatisfiableCriterion() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    constexpr auto max_iter = 3;
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", max_iter},
              {"ConvergenceCriteria",
               list{Parameters{{"L2", Parameters{{"RelativeTolerance", 1e-8}}}},
                    Parameters{{"ElementaryResidual",
                                Parameters{{"RelativeTolerance", 0.},
                                           {"AbsoluteTolerance", 0.}}}}}}}) |
        or_raise;
    const auto output = problem.solve(ctx, 0, 1);
    // the elementary residual criterion is never satisfied, so the
    // convergence is prevented until the maximum number of iterations is
    // reached
    TFEL_TESTS_CHECK(!output.status);
    TFEL_TESTS_CHECK(output.iterations == max_iter);
  }  // end of testUnsatisfiableCriterion
};

TFEL_TESTS_GENERATE_PROXY(ConvergenceCriteriaTest, "ConvergenceCriteriaTest");

int main(int argc, char** argv) {
  //
  using namespace mfem_mgis;
  //
  mfem_mgis::initialize(argc, argv);
  //
  unit_tests::parseCommandLineOptions(params, argc, argv);
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  if (params.parallel) {
    m.addXMLTestOutput("ParallelConvergenceCriteriaTest-" +
                       std::to_string(
                           mfem_mgis::getMPISizeForDefaultCommunicator()) +
                       "-" +
                       std::to_string(
                           mfem_mgis::getMPIRankForDefaultCommunicator()) +
                       ".xml");
  } else {
    m.addXMLTestOutput("ConvergenceCriteriaTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main