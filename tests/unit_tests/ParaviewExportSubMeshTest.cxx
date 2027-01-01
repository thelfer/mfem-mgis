/*!
 * \file   tests/unit_tests/ParaviewExportSubMeshTest.cxx
 * \brief  Test of the mesh selection made by the
 * `ParaviewExportIntegrationPointResultsAtNodes` post-processing when the
 * materials on which the exported quantities are defined do not cover the
 * whole mesh: the field is exported on the submesh covered by these
 * materials, as `exportToVTK` does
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
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/VTKExport.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

struct {
  const char* mesh_file = nullptr;
  const char* library = nullptr;
  int parallel = 0;
  int order = 1;
} parameters;

struct ParaviewExportSubMeshTest final : public tfel::tests::TestCase {
  ParaviewExportSubMeshTest()
      : tfel::tests::TestCase("MFEMMGIS", "ParaviewExportSubMeshTest") {
  }  // end of ParaviewExportSubMeshTest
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
            {"FiniteElementOrder", parameters.order},
            {"UnknownsSize", 3},
            {"NumberOfUniformRefinements", parameters.parallel ? 1 : 0},
            {"Hypothesis", "Tridimensional"},
            {"Parallel", bool(parameters.parallel)}};
  }
  /*!
   * \brief build a problem on a two-material mesh with a behaviour
   * integrator defined on the material 1 only
   * \return the built problem
   */
  std::optional<mfem_mgis::NonLinearEvolutionProblem> buildProblem() {
    auto ctx = mfem_mgis::Context{};
    auto oproblem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
        ctx, getProblemParameters());
    TFEL_TESTS_ASSERT(mfem_mgis::isValid(oproblem));
    // the mesh holds a second material, without behaviour integrator
    TFEL_TESTS_ASSERT(mfem_mgis::isValid(oproblem->addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library, "IsotropicLinearElasticity")));
    return oproblem;
  }
  /*!
   * \brief the post-processing is exported on the submesh covered by the
   * materials on which the quantities are defined
   */
  void test1() {
    using namespace mfem_mgis;
    auto oproblem = buildProblem();
    auto& p = *oproblem;
    // the materials are not given: the assigned materials are used, hence the
    // exported field is defined on the material 1 only
    auto ctx = Context{};
    TFEL_TESTS_CHECK(p.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName",
          std::string{"ParaviewExportSubMeshTest-"} +
              (parameters.parallel ? "parallel" : "sequential")},
         {"Results", "Strain"}}));
    TFEL_TESTS_CHECK(p.executeInitialPostProcessings(ctx, 0));
    const auto prefix = std::string{"ParaviewExportSubMeshTest-"} +
                        (parameters.parallel ? "parallel" : "sequential");
    // the collection holds the initial export and declares the exported
    // field: the export would have failed if the post-processing had
    // selected the whole mesh, as the material 2 has no behaviour integrator
    TFEL_TESTS_CHECK(
        unit_tests::checkExportedFields(prefix, 1, {"Strain"}));
  }
  /*!
   * \brief the Materials parameter selects the exported materials and a
   * material without behaviour integrator cannot be exported
   */
  void test2() {
    using namespace mfem_mgis;
    auto oproblem = buildProblem();
    auto& p = *oproblem;
    const auto prefix = std::string{"ParaviewExportSubMeshTest-Materials-"} +
                        (parameters.parallel ? "parallel" : "sequential");
    // the material 1 is selected explicitly
    auto ctx = Context{};
    TFEL_TESTS_CHECK(
        p.addPostProcessing(ctx, "ParaviewExportIntegrationPointResultsAtNodes",
                            {{"OutputFileName", prefix + "-1"},
                             {"Materials", std::vector<Parameter>{1}},
                             {"Results", "Strain"}}));
    TFEL_TESTS_CHECK(p.executeInitialPostProcessings(ctx, 0));
    // the material 2 has no behaviour integrator: it cannot be exported
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!p.addPostProcessing(
        ctx2, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName", prefix + "-2"},
         {"Materials", std::vector<Parameter>{1, 2}},
         {"Results", "Strain"}}));
    const auto message = ctx2.getErrorMessage();
    TFEL_TESTS_CHECK(
        message.find("no behaviour integrator provides the result 'Strain' "
                     "on material '2'") != std::string::npos);
  }
  /*!
   * \brief exportToVTK exports fields defined on a subset of the materials of
   * the mesh: the fields share a unique submesh
   */
  void test3() {
    using namespace mfem_mgis;
    auto oproblem = buildProblem();
    auto& p = *oproblem;
    auto ctx = Context{};
    auto or_raise = ctx.getThrowingFailureHandler();
    auto& b = p.getBehaviourIntegrator(ctx, 1, 0) | or_raise;
    auto& m = b.getMaterial(ctx) | or_raise;
    auto strain = getGradient(ctx, m, "Strain") | or_raise;
    auto stress = getThermodynamicForce(ctx, m, "Stress") | or_raise;
    const std::vector<ImmutablePartialQuadratureFunctionView> fcts{
        strain.view(), stress.view()};
    TFEL_TESTS_CHECK(
        exportToVTK(ctx, fcts,
                    Parameters{{"OutputDirectory",
                                "ParaviewExportSubMeshTest-VTK-Output"}}));
    // the collection declares both exported fields
    TFEL_TESTS_CHECK(mfem_mgis::unit_tests::checkExportedFields(
        "ParaviewExportSubMeshTest-VTK-Output", 1, {"Strain", "Stress"}));
  }
};

TFEL_TESTS_GENERATE_PROXY(ParaviewExportSubMeshTest,
                          "ParaviewExportSubMeshTest");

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
        "ParallelParaviewExportSubMeshTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("ParaviewExportSubMeshTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}