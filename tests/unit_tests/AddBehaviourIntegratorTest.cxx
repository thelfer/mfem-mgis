/*!
 * \file   tests/unit_tests/AddBehaviourIntegratorTest.cxx
 * \brief  This test checks the non throwing versions of the
 * `addBehaviourIntegrator` method: errors are reported in the execution
 * context and the identifiers of the added behaviour integrators are
 * returned.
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
#include "MFEMMGIS/BehaviourIntegratorIdentifier.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"

struct {
  const char* mesh_file = nullptr;
  const char* library = nullptr;
  const char* behaviour = nullptr;
  int parallel = 0;
} parameters;

struct AddBehaviourIntegratorTest final : public tfel::tests::TestCase {
  AddBehaviourIntegratorTest()
      : tfel::tests::TestCase("MFEMMGIS", "AddBehaviourIntegratorTest") {
  }  // end of AddBehaviourIntegratorTest
  tfel::tests::TestResult execute() override {
    this->test1();
    this->test2();
    this->test3();
    this->test4();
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
  //! \brief unknown material
  void test1() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem =
        construct<NonLinearEvolutionProblem>(ctx, getProblemParameters());
    TFEL_TESTS_ASSERT(isValid(oproblem));
    const auto r = oproblem->addBehaviourIntegrator(
        ctx, "Mechanics", "UnknownMaterial", "libBehaviour.so",
        "IsotropicLinearElasticity");
    TFEL_TESTS_CHECK(isInvalid(r));
    TFEL_TESTS_CHECK(!ctx.getErrorMessage().empty());
  }
  //! \brief multi-material integrator disabled
  void test2() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto params = getProblemParameters();
    params.insert(throwing, "UseMultiMaterialNonLinearIntegrator", false);
    auto oproblem = construct<NonLinearEvolutionProblem>(ctx, params);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    const auto r = oproblem->addBehaviourIntegrator(
        ctx, "Mechanics", 1, "libBehaviour.so", "IsotropicLinearElasticity");
    TFEL_TESTS_CHECK(isInvalid(r));
    TFEL_TESTS_CHECK(ctx.getRawErrorMessage() ==
                     "NonLinearEvolutionProblemImplementationBase::"
                     "addBehaviourIntegrator: multi material support has been "
                     "disabled");
  }
  //! \brief the identifiers of the added behaviour integrators are returned
  void test3() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem =
        construct<NonLinearEvolutionProblem>(ctx, getProblemParameters());
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    // a behaviour integrator is added to the unique material of the mesh
    const auto obis = problem.addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library, parameters.behaviour);
    TFEL_TESTS_ASSERT(isValid(obis));
    TFEL_TESTS_CHECK(obis->size() == 1);
    TFEL_TESTS_CHECK(obis->at(0).material == 1);
    TFEL_TESTS_CHECK(obis->at(0).identifier == 0);
    // the added behaviour integrator can be fetched through its identifier
    const auto& obi0 = problem.getBehaviourIntegrator(ctx, obis->at(0));
    TFEL_TESTS_ASSERT(isValid(obi0));
    const auto& obi1 = problem.getBehaviourIntegrator(ctx, 1, 0);
    TFEL_TESTS_ASSERT(isValid(obi1));
    TFEL_TESTS_CHECK(&(*obi0) == &(*obi1));
    // the const overload is usable as well
    const auto& cproblem = *oproblem;
    const auto& obi2 = cproblem.getBehaviourIntegrator(ctx, obis->at(0));
    TFEL_TESTS_ASSERT(isValid(obi2));
    TFEL_TESTS_CHECK(&(*obi0) == &(*obi2));
    // the overload taking additional parameters can be used as well: the
    // second behaviour integrator of the material has the identifier 1
    const auto obis2 = problem.addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library, parameters.behaviour, {});
    TFEL_TESTS_ASSERT(isValid(obis2));
    TFEL_TESTS_CHECK(obis2->size() == 1);
    TFEL_TESTS_CHECK(obis2->at(0).material == 1);
    TFEL_TESTS_CHECK(obis2->at(0).identifier == 1);
    // invalid identifiers are reported in the execution context
    auto ctx2 = Context{};
    const auto bad1 = BehaviourIntegratorIdentifier{.material = 42, .identifier = 0};
    TFEL_TESTS_CHECK(isInvalid(problem.getBehaviourIntegrator(ctx2, bad1)));
    TFEL_TESTS_CHECK(!ctx2.getErrorMessage().empty());
    auto ctx3 = Context{};
    const auto bad2 = BehaviourIntegratorIdentifier{.material = 1, .identifier = 42};
    TFEL_TESTS_CHECK(isInvalid(problem.getBehaviourIntegrator(ctx3, bad2)));
    TFEL_TESTS_CHECK(!ctx3.getErrorMessage().empty());
  }
  //! \brief the overload taking a dictionary of parameters
  void test4() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem =
        construct<NonLinearEvolutionProblem>(ctx, getProblemParameters());
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    // the `Material` parameter is required
    {
      auto ctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          ctx, "Mechanics",
          dict{{"Library", parameters.library},
               {"Behaviour", parameters.behaviour}})));
      TFEL_TESTS_CHECK(!ctx.getErrorMessage().empty());
    }
    // the `Library` parameter is required
    {
      auto ctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          ctx, "Mechanics",
          dict{{"Material", 1}, {"Behaviour", parameters.behaviour}})));
      TFEL_TESTS_CHECK(!ctx.getErrorMessage().empty());
    }
    // the `Behaviour` parameter is required
    {
      auto ctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          ctx, "Mechanics",
          dict{{"Material", 1}, {"Library", parameters.library}})));
      TFEL_TESTS_CHECK(!ctx.getErrorMessage().empty());
    }
    // unknown parameters are rejected
    {
      auto ctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          ctx, "Mechanics",
          dict{{"Material", 1},
               {"Library", parameters.library},
               {"Behaviour", parameters.behaviour},
               {"NoSuchParameter", 1}})));
      TFEL_TESTS_CHECK(!ctx.getErrorMessage().empty());
    }
    // the type of the `Library` parameter is checked
    {
      auto ctx = Context{};
      TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
          ctx, "Mechanics",
          dict{{"Material", 1},
               {"Library", 1},
               {"Behaviour", parameters.behaviour}})));
      TFEL_TESTS_CHECK(!ctx.getErrorMessage().empty());
    }
    // the behaviour integrator is added and its identifier is returned
    const auto obis = problem.addBehaviourIntegrator(
        ctx, "Mechanics",
        dict{{"Material", 1},
             {"Library", parameters.library},
             {"Behaviour", parameters.behaviour}});
    TFEL_TESTS_ASSERT(isValid(obis));
    TFEL_TESTS_CHECK(obis->size() == 1);
    TFEL_TESTS_CHECK(obis->at(0).material == 1);
    TFEL_TESTS_CHECK(obis->at(0).identifier == 0);
    // the behaviour integrator can be fetched through its identifier
    const auto& bi = problem.getBehaviourIntegrator(ctx, obis->at(0));
    TFEL_TESTS_ASSERT(isValid(bi));
    // the `Regularization` parameter is passed to the behaviour integrator:
    // the FBar regularization requires a finite strain behaviour
    {
      auto ctx = Context{};
      auto oproblem =
          construct<NonLinearEvolutionProblem>(ctx, getProblemParameters());
      TFEL_TESTS_ASSERT(isValid(oproblem));
      const auto obis = oproblem->addBehaviourIntegrator(
          ctx, "Mechanics",
          dict{{"Material", 1},
               {"Library", parameters.library},
               {"Behaviour", "SaintVenantKirchhoffElasticity"},
               {"Regularization", dict{{"FBar", dict{}}}}});
      TFEL_TESTS_ASSERT(isValid(obis));
      TFEL_TESTS_CHECK(obis->size() == 1);
      TFEL_TESTS_CHECK(obis->at(0).material == 1);
      TFEL_TESTS_CHECK(obis->at(0).identifier == 0);
    }
  }
};

TFEL_TESTS_GENERATE_PROXY(AddBehaviourIntegratorTest,
                          "AddBehaviourIntegratorTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&parameters.library, "-l", "--library", "Material library.");
  args.AddOption(&parameters.behaviour, "-b", "--behaviour",
                 "Name of the behaviour.");
  args.AddOption(&parameters.parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (parameters.mesh_file == nullptr) ||
      (parameters.library == nullptr) || (parameters.behaviour == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  //
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  if (parameters.parallel) {
    m.addXMLTestOutput(
        "ParallelAddBehaviourIntegratorTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("AddBehaviourIntegratorTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}
