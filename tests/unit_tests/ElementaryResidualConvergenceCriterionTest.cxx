/*!
 * \file   tests/unit_tests/ElementaryResidualConvergenceCriterionTest.cxx
 * \brief  Tests of the ElementaryResidualConvergenceCriterion class
 * \date   09/12/2026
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
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/ElementaryResidualConvergenceCriterion.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief parameters of the test
static mfem_mgis::unit_tests::TestParameters params;

namespace {

  //! \brief build the arguments passed to `isSatisfied`
  mfem_mgis::AbstractNonLinearSolverConvergenceCriterion::CheckArguments
  make_check_arguments(const mfem::Vector& r, const mfem::Vector& u) {
    return {.r = r,
            .reference_residual_norm = 1.,
            .iter = 0,
            .max_iter = 0,
            .u = u};
  }

}  // end of anonymous namespace

//! \brief reference thermodynamic force amplitude used in the tests
static constexpr mfem_mgis::real reference_amplitude = 150e6;

struct ElementaryResidualConvergenceCriterionTest final
    : public tfel::tests::TestCase {
  ElementaryResidualConvergenceCriterionTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "ElementaryResidualConvergenceCriterionTest") {
  }  // end of ElementaryResidualConvergenceCriterionTest
  tfel::tests::TestResult execute() override {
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
    // the mesh contains elements labelled with two different attributes, hence
    // two materials
    for (const size_type m : {1, 2}) {
      // the behaviour integrators are able to compute the reference
      // elementary residual norm because the reference thermodynamic force
      // amplitude is set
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

    const auto run_direct_tests = [&]<typename Impl>(Impl& impl) {
      this->test1(impl);
      this->test2(impl);
      this->test3(impl);
      this->test4(impl);
      this->test5(impl);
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
    this->test6();
    this->testValues();
    this->testUntestedMaterials();
    this->test7(problem);
    this->test8(problem);
    return this->result;
  }

 private:
  /*!
   * \brief the global reference residual norm is ignored by the criterion
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   */
  template <bool parallel>
  void test1(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto lctx = Context{};
    ElementaryResidualConvergenceCriterion criterion(problem, {});
    // the reference residuals are computed from the reference thermodynamic
    // force amplitude of the behaviour integrators, hence the global reference
    // residual norm is ignored
    TFEL_TESTS_CHECK(criterion.setGlobalResidualReferenceNorm(lctx, -1.));
    TFEL_TESTS_CHECK(criterion.setGlobalResidualReferenceNorm(lctx, 1.));
    TFEL_TESTS_CHECK(!isValid(criterion.getGlobalResidualReferenceNorm()));
    criterion.unsetGlobalResidualReferenceNorm();
    TFEL_TESTS_CHECK(!isValid(criterion.getGlobalResidualReferenceNorm()));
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
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    auto u = mfem::Vector(fespace.GetTrueVSize());
    u = 0.;
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, make_check_arguments(r, u)));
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
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    auto u = mfem::Vector(fespace.GetTrueVSize());
    u = 0.;
    TFEL_TESTS_CHECK(!criterion.isSatisfied(lctx, make_check_arguments(r, u)));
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
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    auto u = mfem::Vector(fespace.GetTrueVSize());
    u = 0.;
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, make_check_arguments(r, u)));
  }  // end of test4

  /*!
   * \brief the criterion does not calibrate itself on the residual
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
    auto& fespace = problem.getFiniteElementSpace();
    auto r = mfem::Vector(fespace.GetTrueVSize());
    r = 0.;
    for (auto i = 0; i != r.Size(); ++i) {
      r[i] = 1.;
    }
    auto u = mfem::Vector(fespace.GetTrueVSize());
    u = 0.;
    TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, make_check_arguments(r, u)));
    // the global reference residual norm is never set by the criterion
    TFEL_TESTS_CHECK(!isValid(criterion.getGlobalResidualReferenceNorm()));
  }  // end of test5

  /*!
   * \brief an error is reported if no element is tested, i.e. if no behaviour
   * integrator is able to compute the reference elementary residual norm
   */
  void test6() {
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
    // the behaviour integrator is declared without the reference thermodynamic
    // force amplitude parameter
    oproblem->addBehaviourIntegrator(ctx, "Mechanics", 1, params.library,
                                     params.behaviour) |
        or_raise;
    const auto check = [&]<typename Impl>(Impl& impl) {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(impl, {});
      auto& fespace = impl.getFiniteElementSpace();
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 1.;
      auto u = mfem::Vector(fespace.GetTrueVSize());
      u = 0.;
      // no element is tested, hence the criterion is not satisfied and an
      // error is reported
      TFEL_TESTS_CHECK(!criterion.isSatisfied(lctx, make_check_arguments(r, u)));
      const auto msg = lctx.getErrorMessage(false);
      TFEL_TESTS_CHECK(msg.find("ReferenceThermodynamicForceAmplitude") !=
                       std::string::npos);
    };
#ifdef MFEM_USE_MPI
    if (params.parallel == 1) {
      check(oproblem->getImplementation<true>());
    } else {
      check(oproblem->getImplementation<false>());
    }
#else
    check(oproblem->getImplementation<false>());
#endif
  }  // end of test6

  /*!\
   * \brief the Values parameter is accepted and the invalid values of the
   * ReferenceThermodynamicForceAmplitude parameter are rejected
   */
  void testValues() {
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
    // the Values parameter can be used even if a unique thermodynamic force
    // is declared
    for (const size_type m : {1, 2}) {
      problem.addBehaviourIntegrator(
          ctx, "Mechanics", m, params.library, params.behaviour,
          Parameters{
              {"ReferenceThermodynamicForceAmplitude",
               Parameters{{"Values", Parameters{{"FirstPiolaKirchhoffStress",
                                                 reference_amplitude}}}}}}) |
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
    const auto check = [&]<typename Impl>(Impl& impl) {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(impl, {});
      auto& fespace = impl.getFiniteElementSpace();
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 0.;
      auto u = mfem::Vector(fespace.GetTrueVSize());
      u = 0.;
      TFEL_TESTS_CHECK(criterion.isSatisfied(lctx, make_check_arguments(r, u)));
    };
#ifdef MFEM_USE_MPI
    if (params.parallel == 1) {
      check(problem.getImplementation<true>());
    } else {
      check(problem.getImplementation<false>());
    }
#else
    check(problem.getImplementation<false>());
#endif
    // the Value and Values parameters are mutually exclusive
    {
      auto lctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          lctx, "Mechanics", 1, params.library, params.behaviour,
          Parameters{
              {"ReferenceThermodynamicForceAmplitude",
               Parameters{{"Value", reference_amplitude},
                          {"Values", Parameters{{"FirstPiolaKirchhoffStress",
                                                 reference_amplitude}}}}}})));
    }
    // no unknown thermodynamic force is accepted
    {
      auto lctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          lctx, "Mechanics", 1, params.library, params.behaviour,
          Parameters{
              {"ReferenceThermodynamicForceAmplitude",
               Parameters{{"Values", Parameters{{"Unknown", 150e6}}}}}})));
    }
    // the Values parameter must contain at least one entry
    {
      auto lctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          lctx, "Mechanics", 1, params.library, params.behaviour,
          Parameters{
              {"ReferenceThermodynamicForceAmplitude",
               Parameters{{"Values", Parameters{}}}}})));
    }
  }  // end of testValues

  /*!
   * \brief the elements whose material has no behaviour integrator able to
   * compute the reference elementary residual norm are not tested and the
   * resolution converges
   */
  void testUntestedMaterials() {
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
    // the first material has a reference thermodynamic force amplitude, but
    // not the second one: the elements of the second material are not tested
    for (const size_type m : {1, 2}) {
      if (m == 1) {
        problem.addBehaviourIntegrator(
            ctx, "Mechanics", m, params.library, params.behaviour,
            Parameters{{"ReferenceThermodynamicForceAmplitude",
                        Parameters{{"Value", reference_amplitude}}}}) |
            or_raise;
      } else {
        problem.addBehaviourIntegrator(ctx, "Mechanics", m, params.library,
                                       params.behaviour) |
            or_raise;
      }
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
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", 50},
              {"ConvergenceCriterion",
               Parameters{{"ElementaryResidual",
                           Parameters{{"RelativeTolerance", 1e-8}}}}}}) |
        or_raise;
    const auto output = problem.solve(ctx, 0, 1);
    if (!output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution with untested materials did not converge: "
          << ctx.getErrorMessage() << '\n';
    }
    TFEL_TESTS_CHECK(output.status);
  }  // end of testUntestedMaterials

  /*!
   * \brief the resolution converges when the elementary residual convergence
   * criterion is used
   * \param[in] problem: non linear evolution problem
   */
  void test7(mfem_mgis::NonLinearEvolutionProblem& problem) {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", 50},
              {"ConvergenceCriterion",
               Parameters{{"ElementaryResidual",
                           Parameters{{"RelativeTolerance", 1e-8}}}}}}) |
        or_raise;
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
    auto or_raise = ctx.getThrowingFailureHandler();
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"MaximumNumberOfIterations", 3},
              {"ConvergenceCriterion",
               Parameters{{"ElementaryResidual",
                           Parameters{{"RelativeTolerance", 0.},
                                      {"AbsoluteTolerance", 0.}}}}}}) |
        or_raise;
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