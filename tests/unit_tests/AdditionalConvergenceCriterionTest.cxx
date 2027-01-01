/*!
 * \file   tests/unit_tests/AdditionalConvergenceCriterionTest.cxx
 * \brief  Tests of the additional convergence criteria mechanisms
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
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearSolvers/NonLinearSolverConvergenceCriterionBase.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief parameters of the test
static mfem_mgis::unit_tests::TestParameters params;

namespace {

  /*!
   * \brief a criterion that refuses the convergence until a given number of
   * iterations is reached. It also counts the calls to the hooks.
   */
  struct ForcingCriterion final
      : public mfem_mgis::NonLinearSolverConvergenceCriterionBase {
    //! \brief minimum number of iterations
    const int min_iter;
    //! \brief number of calls to `prepareStep`
    mutable int n_prepare_step = 0;
    //! \brief number of calls to `afterPrediction`
    mutable int n_after_prediction = 0;
    //! \brief number of calls to `isSatisfied`
    mutable int n_is_satisfied = 0;

    explicit ForcingCriterion(const int n) noexcept : min_iter(n) {}

    void prepareStep(mfem_mgis::Context&) noexcept override {
      ++this->n_prepare_step;
    }

    void afterPrediction(mfem_mgis::Context&) noexcept override {
      ++this->n_after_prediction;
    }

    [[nodiscard]] bool isSatisfied(
        mfem_mgis::Context&, const CheckArguments& s) const noexcept override {
      ++this->n_is_satisfied;
      // the convergence is refused until the requested number of iterations
      // is reached; beyond that, the criterion does not prevent the
      // convergence and the base convergence state rules
      return s.iter >= this->min_iter;
    }
  };  // end of struct ForcingCriterion

  /*!
   * \brief a criterion that always fails to evaluate itself
   */
  struct FailingCriterion final
      : public mfem_mgis::NonLinearSolverConvergenceCriterionBase {
    [[nodiscard]] bool isSatisfied(
        mfem_mgis::Context& ctx,
        const CheckArguments&) const noexcept override {
      std::ignore = ctx.registerErrorMessage("failing criterion");
      // the criterion is not satisfied and the error explains why, so that
      // the non linear solver does not converge
      return false;
    }
  };  // end of struct FailingCriterion

  /*!
   * \brief a criterion whose decision depends on the MPI rank: it returns
   * `true` on the main process and `false` elsewhere, thus violating the MPI
   * consistency contract. As the combination of the results is
   * synchronized, the convergence state is the same on all processes and
   * the convergence is prevented everywhere.
   */
  struct DivergingCriterion final
      : public mfem_mgis::NonLinearSolverConvergenceCriterionBase {
    [[nodiscard]] bool isSatisfied(
        mfem_mgis::Context&, const CheckArguments&) const noexcept override {
#ifdef MFEM_USE_MPI
      return mfem_mgis::getMPIRankForDefaultCommunicator() == 0;
#else  /* MFEM_USE_MPI */
      return true;
#endif /* MFEM_USE_MPI */
    }
  };  // end of struct DivergingCriterion

}  // end of anonymous namespace

struct AdditionalConvergenceCriterionTest final : public tfel::tests::TestCase {
  AdditionalConvergenceCriterionTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "AdditionalConvergenceCriterionTest") {
  }  // end of AdditionalConvergenceCriterionTest
  tfel::tests::TestResult execute() override {
    this->testForcedIterations();
    this->testFailingCriterion();
    this->testDivergingCriterion();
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
    // two materials
    for (const size_type m : {1, 2}) {
      problem.addBehaviourIntegrator(ctx, "Mechanics", m, params.library,
                                     params.behaviour) |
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
          ctx, make_unique<UniformDirichletBoundaryCondition>(ctx, fed, 1, c) |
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
   * \brief a criterion can force the non linear solver to iterate: the
   * convergence is refused until the requested number of iterations is
   * reached and the `prepareStep` and `afterPrediction` hooks are called
   * once
   */
  void testForcedIterations() {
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
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-12},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_raise;
    auto criterion = std::make_shared<ForcingCriterion>(3);
    TFEL_TESTS_CHECK(problem.addAdditionalConvergenceCriterion(ctx, criterion));
    const auto output = problem.solve(ctx, 0, 1);
    if (!output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution with the forcing criterion did not converge: "
          << ctx.getErrorMessage() << '\n';
    }
    TFEL_TESTS_CHECK(output.status);
    TFEL_TESTS_CHECK(output.iterations >= 3);
    // the criterion is checked at each iteration, starting from the first one
    TFEL_TESTS_CHECK(criterion->n_is_satisfied >= 4);
    // the prepareStep and afterPrediction hooks are called once per resolution
    TFEL_TESTS_CHECK(criterion->n_after_prediction == 1);
    TFEL_TESTS_CHECK(criterion->n_prepare_step == 1);
  }  // end of testForcedIterations

  /*!
   * \brief a criterion that fails to evaluate itself prevents the convergence
   * and an error message is registered in the execution context
   */
  void testFailingCriterion() {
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
    constexpr auto max_iter = 5;
    problem.setSolverParameters(ctx,
                                {{"VerbosityLevel", 0},
                                 {"RelativeTolerance", 1e-12},
                                 {"AbsoluteTolerance", 0.},
                                 {"MaximumNumberOfIterations", max_iter}}) |
        or_raise;
    auto criterion = std::make_shared<FailingCriterion>();
    TFEL_TESTS_CHECK(problem.addAdditionalConvergenceCriterion(ctx, criterion));
    const auto output = problem.solve(ctx, 0, 1);
    // the criterion is never satisfied, so the convergence is prevented
    // until the maximum number of iterations is reached
    TFEL_TESTS_CHECK(!output.status);
    TFEL_TESTS_CHECK(output.iterations == max_iter);
    // the error registered by the criterion itself is propagated
    const auto msg = ctx.getErrorMessage(false);
    TFEL_TESTS_CHECK(msg.find("failing criterion") != std::string::npos);
  }  // end of testFailingCriterion

  /*!
   * \brief the results of the criteria are synchronized over the MPI ranks:
   * a criterion returning different values on different processes does not
   * make the ranks iterate a different number of times
   */
  void testDivergingCriterion() {
#ifdef MFEM_USE_MPI
    if (params.parallel != 1) {
      return;  // the test only makes sense in parallel
    }
    using namespace mfem_mgis;
    constexpr auto max_iter = 10;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        { "Parallel",
                          bool(params.parallel) }});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    setup_problem(ctx, problem);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-12},
                                      {"AbsoluteTolerance", 0.},
                                      { "MaximumNumberOfIterations",
                                        max_iter }}) |
        or_raise;
    auto criterion = std::make_shared<DivergingCriterion>();
    TFEL_TESTS_CHECK(problem.addAdditionalConvergenceCriterion(ctx, criterion));
    const auto output = problem.solve(ctx, 0, 1);
    // the main process would accept the convergence as soon as the base
    // criterion is satisfied, but the results being synchronized, the
    // convergence is prevented on all processes and the maximum number of
    // iterations is reached everywhere
    TFEL_TESTS_CHECK(!output.status);
    TFEL_TESTS_CHECK(output.iterations == max_iter);
#endif /* MFEM_USE_MPI */
  }    // end of testDivergingCriterion
};

TFEL_TESTS_GENERATE_PROXY(AdditionalConvergenceCriterionTest,
                          "AdditionalConvergenceCriterionTest");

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
    m.addXMLTestOutput(
        "ParallelAdditionalConvergenceCriterionTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("AdditionalConvergenceCriterionTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main