/*!
 * \file   tests/unit_tests/ReferenceThermodynamicForceAmplitudeTest.cxx
 * \brief  Tests of the ReferenceThermodynamicForceAmplitude parameter for
 * behaviours declaring several thermodynamic forces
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
#include <optional>
#include <string>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief parameters of the test
static mfem_mgis::unit_tests::TestParameters params;

//! \brief reference thermodynamic force amplitude used in the tests
static constexpr mfem_mgis::real reference_amplitude = 150e6;

namespace {

  /*!
   * \brief construct a bidimensional micromorphic problem, whose behaviour
   * declares two thermodynamic forces, see MicromorphicDamageII.mfront
   * \param[in, out] ctx: execution context
   * \return the constructed problem
   */
  [[nodiscard]] auto construct_problem(mfem_mgis::Context& ctx) {
    using namespace mfem_mgis;
    return construct<NonLinearEvolutionProblem>(
        ctx, Parameters{{"MeshFileName", params.mesh_file},
                        {"FiniteElementFamily", "H1"},
                        {"FiniteElementOrder", 1},
                        {"UnknownsSize", 1},
                        {"Hypothesis", "PlaneStrain"},
                        {"NumberOfUniformRefinements", params.parallel ? 1 : 0},
                        {"Parallel", bool(params.parallel)}});
  }  // end of construct_problem

}  // end of anonymous namespace

struct ReferenceThermodynamicForceAmplitudeTest final
    : public tfel::tests::TestCase {
  ReferenceThermodynamicForceAmplitudeTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "ReferenceThermodynamicForceAmplitudeTest") {}
  tfel::tests::TestResult execute() override {
    this->testBothForces();
    this->testSingleForce();
    this->testEmptyValues();
    this->testUnknownForce();
    this->testValueWithSeveralForces();
    return this->result;
  }

 private:
  /*!
   * \brief the Values parameter can provide an amplitude for each thermodynamic
   * force declared by the behaviour
   */
  void testBothForces() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct_problem(ctx);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    TFEL_TESTS_CHECK(isValid(problem.addBehaviourIntegrator(
        ctx, "MicromorphicDamage", 5, params.library, params.behaviour,
        Parameters{{"ReferenceThermodynamicForceAmplitude",
                    Parameters{{"Values",
                                Parameters{{"MicromorphicDamageDualForce",
                                            reference_amplitude},
                                           {"MicromorphicDamageGradientDualForce",
                                            reference_amplitude}}}}}})));
  }  // end of testBothForces

  /*!
   * \brief the Values parameter can provide an amplitude for only some of the
   * thermodynamic forces declared by the behaviour
   */
  void testSingleForce() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct_problem(ctx);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    TFEL_TESTS_CHECK(isValid(problem.addBehaviourIntegrator(
        ctx, "MicromorphicDamage", 5, params.library, params.behaviour,
        Parameters{{"ReferenceThermodynamicForceAmplitude",
                    Parameters{{"Values",
                                Parameters{{"MicromorphicDamageDualForce",
                                            reference_amplitude}}}}}})));
  }  // end of testSingleForce

  /*!
   * \brief the Values parameter must contain at least one entry
   */
  void testEmptyValues() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct_problem(ctx);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
        ctx, "MicromorphicDamage", 5, params.library, params.behaviour,
        Parameters{{"ReferenceThermodynamicForceAmplitude",
                    Parameters{{"Values", Parameters{}}}}})));
  }  // end of testEmptyValues

  /*!
   * \brief no unknown thermodynamic force is accepted
   */
  void testUnknownForce() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct_problem(ctx);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
        ctx, "MicromorphicDamage", 5, params.library, params.behaviour,
        Parameters{{"ReferenceThermodynamicForceAmplitude",
                    Parameters{{"Values",
                                Parameters{{"UnknownForce",
                                            reference_amplitude}}}}}})));
  }  // end of testUnknownForce

  /*!
   * \brief the Value parameter can only be used if the behaviour declares a
   * unique thermodynamic force
   */
  void testValueWithSeveralForces() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto oproblem = construct_problem(ctx);
    TFEL_TESTS_ASSERT(isValid(oproblem));
    auto& problem = *oproblem;
    TFEL_TESTS_CHECK(isInvalid(problem.addBehaviourIntegrator(
        ctx, "MicromorphicDamage", 5, params.library, params.behaviour,
        Parameters{{"ReferenceThermodynamicForceAmplitude",
                    Parameters{{"Value", reference_amplitude}}}})));
  }  // end of testValueWithSeveralForces
};

TFEL_TESTS_GENERATE_PROXY(ReferenceThermodynamicForceAmplitudeTest,
                          "ReferenceThermodynamicForceAmplitudeTest");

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
    m.addXMLTestOutput("ParallelReferenceThermodynamicForceAmplitudeTest-" +
                       std::to_string(
                           mfem_mgis::getMPISizeForDefaultCommunicator()) +
                       "-" +
                       std::to_string(
                           mfem_mgis::getMPIRankForDefaultCommunicator()) +
                       ".xml");
  } else {
    m.addXMLTestOutput("ReferenceThermodynamicForceAmplitudeTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main