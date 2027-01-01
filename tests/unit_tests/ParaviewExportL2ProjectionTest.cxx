/*!
 * \file   tests/unit_tests/ParaviewExportL2ProjectionTest.cxx
 * \brief  Test of the `Method` parameter of the
 * `ParaviewExportIntegrationPointResultsAtNodes` post-processing: the
 * integration points results are mapped onto the nodes of the mesh through
 * a continuous L2 projection
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cstdlib>
#include <iostream>
#include <optional>
#include <string>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "mfem/general/optparser.hpp"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

struct {
  const char* mesh_file = nullptr;
  const char* library = nullptr;
  int parallel = 0;
  int order = 1;
} parameters;

struct ParaviewExportL2ProjectionTest final : public tfel::tests::TestCase {
  ParaviewExportL2ProjectionTest()
      : tfel::tests::TestCase("MFEMMGIS", "ParaviewExportL2ProjectionTest") {
  }  // end of ParaviewExportL2ProjectionTest
  tfel::tests::TestResult execute() override {
    this->test1();
    this->test2();
    return this->result;
  }

 private:
  //! \return the parameters of the non linear evolution problem
  static mfem_mgis::Parameters getProblemParameters() {
    return {{"MeshFileName", parameters.mesh_file},
            {"FiniteElementFamily", "H1"},
            {"FiniteElementOrder", parameters.order},
            {"UnknownsSize", 3},
            {"NumberOfUniformRefinements", parameters.parallel ? 1 : 0},
            {"Hypothesis", "Tridimensional"},
            {"Parallel", bool(parameters.parallel)}};
  }
  /*!
   * \brief build a problem with a behaviour integrator based on
   * `IsotropicLinearHardeningPlasticity`, which provides the
   * `EquivalentPlasticStrain` internal state variable
   * \return the built problem
   */
  std::optional<mfem_mgis::NonLinearEvolutionProblem> buildProblem() {
    auto ctx = mfem_mgis::Context{};
    auto oproblem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
        ctx, getProblemParameters());
    TFEL_TESTS_ASSERT(mfem_mgis::isValid(oproblem));
    TFEL_TESTS_ASSERT(mfem_mgis::isValid(oproblem->addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library,
        "IsotropicLinearHardeningPlasticity")));
    return oproblem;
  }
  /*!
   * \brief the results are mapped onto the nodes through an L2 projection
   */
  void test1() {
    using namespace mfem_mgis;
    auto oproblem = buildProblem();
    auto& p = *oproblem;
    const std::string prefix =
        std::string{"ParaviewExportL2ProjectionTest-"} +
        (parameters.parallel ? "parallel" : "sequential");
    auto ctx = Context{};
    TFEL_TESTS_CHECK(p.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", prefix},
         {"Method", "L2Projection"},
         {"Results", "EquivalentPlasticStrain"}}));
    TFEL_TESTS_CHECK(p.executeInitialPostProcessings(ctx, 0));
    TFEL_TESTS_CHECK(p.executePostProcessings(ctx, 0, 1));
    // the collection holds the initial export and the export at the end of
    // the time step and declares the exported field
    TFEL_TESTS_CHECK(mfem_mgis::unit_tests::checkExportedFields(
        prefix, 2, {"EquivalentPlasticStrain"}));
  }
  /*!
   * \brief an unsupported method and an unknown linear solver are reported
   * cleanly
   */
  void test2() {
    using namespace mfem_mgis;
    auto oproblem = buildProblem();
    auto& p = *oproblem;
    const std::string prefix = "ParaviewExportL2ProjectionTest-Invalid";
    // an unsupported export method is reported cleanly
    auto ctx = Context{};
    TFEL_TESTS_CHECK(!p.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", prefix + "-Method"},
         {"Method", "NoSuchMethod"},
         {"Results", "EquivalentPlasticStrain"}}));
    TFEL_TESTS_CHECK(ctx.getErrorMessage().find("unsupported export method") !=
                     std::string::npos);
    // an unknown linear solver is reported cleanly
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!p.addPostProcessing(
        ctx2, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", prefix + "-Solver"},
         {"Method", "L2Projection"},
         {"LinearSolver", "NoSuchSolver"},
         {"Results", "EquivalentPlasticStrain"}}));
    TFEL_TESTS_CHECK(ctx2.getErrorMessage().find("no linear solver called") !=
                     std::string::npos);
  }
};

TFEL_TESTS_GENERATE_PROXY(ParaviewExportL2ProjectionTest,
                          "ParaviewExportL2ProjectionTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&parameters.library, "-l", "--library", "Material library.");
  args.AddOption(&parameters.order, "-o", "--order",
                 "Finite element order (polynomial degree).");
  args.AddOption(&parameters.parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (parameters.mesh_file == nullptr) ||
      (parameters.library == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  if (parameters.parallel) {
    m.addXMLTestOutput(
        "ParallelParaviewExportL2ProjectionTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("ParaviewExportL2ProjectionTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}