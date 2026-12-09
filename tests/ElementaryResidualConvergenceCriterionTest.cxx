/*!
 * \file   tests/ElementaryResidualConvergenceCriterionTest.cxx
 * \brief  Tests of the ElementaryResidualConvergenceCriterion class
 * \date   09/12/2026
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/ElementaryResidualConvergenceCriterion.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  //! \brief parameters of the test
  mfem_mgis::unit_tests::TestParameters params;

}  // end of anonymous namespace

struct ElementaryResidualConvergenceCriterionTest final
    : public tfel::tests::TestCase {
  ElementaryResidualConvergenceCriterionTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "ElementaryResidualConvergenceCriterionTest") {
  }  // end of ElementaryResidualConvergenceCriterionTest
  tfel::tests::TestResult execute() override {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto oproblem = construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 3},
                        {"Hypothesis", "Tridimensional"},
                        {"Parallel", bool(params.parallel)}});
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    // the mesh contains elements labelled with two different attributes, hence
    // two materials
    for (const size_type m : {1, 2}) {
      problem.addBehaviourIntegrator(ctx, "Mechanics", m, params.library,
                                     params.behaviour) |
          or_die;
      auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
      for (auto* s : {&mat.s0, &mat.s1}) {
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, *s, "YoungModulus", 200e9) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.3) |
            or_die;
      }
    }
    // clamped on the first boundary, displacement along x on the second one
    const auto fed = problem.getFiniteElementDiscretization();
    for (size_type c = 0; c != 3; ++c) {
      problem.addBoundaryCondition(
          ctx, make_unique<UniformDirichletBoundaryCondition>(ctx, fed, 1, c) |
                   or_die) |
          or_die;
    }
    problem.addBoundaryCondition(
        ctx,
        make_unique<UniformDirichletBoundaryCondition>(
            ctx, fed, 2, 0, [](const real t) noexcept { return 1e-3 * t; }) |
            or_die) |
        or_die;
    unit_tests::setLinearSolver(may_abort, ctx, problem, params);

    const auto run_direct_tests = [&]<typename Impl>(Impl& impl) {
      this->test1(impl);
      this->test2(impl);
      this->test3(impl);
      this->test4(impl);
      this->test5(impl);
      this->test6(impl);
    };
#ifdef MFEM_USE_MPI
    if (params.parallel == 1) {
      run_direct_tests(oproblem->getImplementation<true>());
    } else {
      run_direct_tests(oproblem->getImplementation<false>());
    }
#else
    run_direct_tests(oproblem->getImplementation<false>());
#endif
    this->test7(problem);
    this->test8(problem);
    return this->result;
  }

 private:
  /*!
   * \brief a non positive reference residual norm is rejected
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test1(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(problem, {});
    TFEL_TESTS_CHECK(!criterion.setReferenceResidualNorm(lctx, -1.));
    TFEL_TESTS_CHECK(!criterion.setReferenceResidualNorm(lctx, 0.));
  }  // end of test1

  /*!
   * \brief the zero residual satisfies the criterion
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test2(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(
        problem, {{"RelativeTolerance", 1e-8}});
    TFEL_TESTS_CHECK(criterion.setReferenceResidualNorm(lctx, 1.));
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, r));
  }  // end of test2

  /*!
   * \brief a non zero residual does not satisfy the criterion with zero
   * tolerances
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test3(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(problem, {});
    TFEL_TESTS_CHECK(criterion.setReferenceResidualNorm(lctx, 1.));
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    TFEL_TESTS_CHECK(!criterion.isSatisfied(lctx, r));
  }  // end of test3

  /*!
   * \brief the absolute tolerance is honoured
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test4(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(
        problem, {{"AbsoluteTolerance", 1e30}});
    TFEL_TESTS_CHECK(criterion.setReferenceResidualNorm(lctx, 1.));
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, r));
  }  // end of test4

  /*!
   * \brief the criterion calibrates itself on the first residual if no
   * reference value is provided
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test5(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(
        problem, {{"RelativeTolerance", 1e30}});
    TFEL_TESTS_CHECK(!criterion.getReferenceResidualNorm().has_value());
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, r));
    // the criterion calibrates itself on the global norm of the residual, so
    // that the reference value is the same on all the processes
    auto expected = std::sqrt(real(r.Size()));
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      auto sq = real(r.Size());
      MPI_Allreduce(MPI_IN_PLACE, &sq, 1, MPI_DOUBLE, MPI_SUM,
                    fespace.GetComm());
      expected = std::sqrt(sq);
    }
#endif /* MFEM_USE_MPI */
    const auto orv = criterion.getReferenceResidualNorm();
    TFEL_TESTS_CHECK(orv.has_value() &&
                     std::abs(*orv - expected) <= 1e-12 * expected);
  }  // end of test5

  /*!
   * \brief the reference residuals are computed again when the reference
   * residual norm changes
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test6(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(
        problem, {{"RelativeTolerance", 1.}});
    TFEL_TESTS_CHECK(criterion.setReferenceResidualNorm(lctx, 1e12));
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, r));
    TFEL_TESTS_CHECK(criterion.setReferenceResidualNorm(lctx, 1e-12));
    TFEL_TESTS_CHECK(!criterion.isSatisfied(lctx, r));
  }  // end of test6

  /*!
   * \brief the resolution converges when the elementary residual convergence
   * criterion is used
   * \param[in] problem: non linear evolution problem
   */
  void test7(mfem_mgis::NonLinearEvolutionProblem& problem) {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-12},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", 50},
              {"ConvergenceCriterion",
               Parameters{{"ElementaryResidual",
                           Parameters{{"RelativeTolerance", 1e-8}}}}}}) |
        or_die;
    const auto output = problem.solve(ctx, 0, 1);
    if (!output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution with the elementary residual convergence "
             "criterion did not converge: "
          << ctx.getErrorMessage() << '\n';
    }
    TFEL_TESTS_CHECK(output.status);
  }  // end of test7

  /*!
   * \brief the criterion is actually used: an unsatisfiable criterion makes
   * the resolution fail
   * \param[in] problem: non linear evolution problem
   */
  void test8(mfem_mgis::NonLinearEvolutionProblem& problem) {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-12},
              {"AbsoluteTolerance", 0.},
              {"MaximumNumberOfIterations", 3},
              {"ConvergenceCriterion",
               Parameters{{"ElementaryResidual",
                           Parameters{{"RelativeTolerance", 0.},
                                      {"AbsoluteTolerance", 0.}}}}}}) |
        or_die;
    const auto output = problem.solve(ctx, 0, 1);
    TFEL_TESTS_CHECK(!output.status);
  }  // end of test8
};

TFEL_TESTS_GENERATE_PROXY(ElementaryResidualConvergenceCriterionTest,
                          "ElementaryResidualConvergenceCriterionTest");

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
        "ParallelElementaryResidualConvergenceCriterionTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("ElementaryResidualConvergenceCriterionTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main