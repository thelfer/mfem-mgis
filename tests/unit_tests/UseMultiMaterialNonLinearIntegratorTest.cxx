/*!
 * \file   tests/unit_tests/UseMultiMaterialNonLinearIntegratorTest.cxx
 * \brief  This test checks that the `UseMultiMaterialNonLinearIntegrator`
 * parameter of a non linear evolution problem is taken into account.
 * \date   24/09/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cstdlib>
#include <iostream>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"

struct {
  const char* mesh_file = nullptr;
  int parallel = 0;
} parameters;

struct UseMultiMaterialNonLinearIntegratorTest final
    : public tfel::tests::TestCase {
  UseMultiMaterialNonLinearIntegratorTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "UseMultiMaterialNonLinearIntegratorTest") {
  }  // end of UseMultiMaterialNonLinearIntegratorTest
  tfel::tests::TestResult execute() override {
    this->test1();
    this->test2();
    this->test3();
    return this->result;
  }

 private:
  //! \return the parameters of the non linear evolution problem
  static mfem_mgis::Parameters getProblemParameters() {
    return {{"MeshFileName", parameters.mesh_file},
            {"FiniteElementFamily", "H1"},
            {"FiniteElementOrder", 1},
            {"UnknownsSize", 3},
            {"NumberOfUniformRefinements", parameters.parallel ? 1 : 0},
            {"Hypothesis", "Tridimensional"},
            {"Parallel", bool(parameters.parallel)}};
  }
  //! \brief the multi-material integrator is used by default
  void test1() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem =
        construct<NonLinearEvolutionProblem>(ctx, getProblemParameters());
    TFEL_TESTS_ASSERT(isValid(oproblem));
    TFEL_TESTS_CHECK(
        isValid(oproblem->getNumberOfBehaviourIntegrators(ctx, 1)));
  }
  //! \brief the multi-material integrator can be disabled
  void test2() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto params = getProblemParameters();
    params.insert(throwing, "UseMultiMaterialNonLinearIntegrator", false);
    auto oproblem = construct<NonLinearEvolutionProblem>(ctx, params);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    TFEL_TESTS_CHECK(
        isInvalid(oproblem->getNumberOfBehaviourIntegrators(ctx, 1)));
    TFEL_TESTS_CHECK(ctx.getRawErrorMessage() ==
                     "support for mgis integrator has been disabled");
  }
  //! \brief a value of the wrong type is reported
  void test3() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto params = getProblemParameters();
    params.insert(throwing, "UseMultiMaterialNonLinearIntegrator", 1);
    auto oproblem = construct<NonLinearEvolutionProblem>(ctx, params);
    TFEL_TESTS_CHECK(isInvalid(oproblem));
  }
};

TFEL_TESTS_GENERATE_PROXY(UseMultiMaterialNonLinearIntegratorTest,
                          "UseMultiMaterialNonLinearIntegratorTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&parameters.parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (parameters.mesh_file == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  if (parameters.parallel) {
    m.addXMLTestOutput(
        "ParallelUseMultiMaterialNonLinearIntegratorTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("UseMultiMaterialNonLinearIntegratorTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}
