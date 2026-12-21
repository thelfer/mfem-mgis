/*!
 * \file   tests/LoadingEvolutionBoundaryConditionsTest.cxx
 * \brief  Tests of the boundary conditions making use of loading evolutions
 * \author Thomas Helfer
 * \date   21/12/2026
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/linalg/vector.hpp"
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"

struct LoadingEvolutionBoundaryConditionsTest final
    : public tfel::tests::TestCase {
  LoadingEvolutionBoundaryConditionsTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "LoadingEvolutionBoundaryConditionsTest") {
  }  // end of LoadingEvolutionBoundaryConditionsTest

  tfel::tests::TestResult execute() override {
    this->testUniformDirichlet();
    this->testUniformImposedPressure();
    return this->result;
  }

 private:
  //! \brief build a finite element discretization based on a 2D Cartesian
  //! mesh
  [[nodiscard]] mfem_mgis::FiniteElementDiscretization buildDiscretization(
      mfem_mgis::Context& ctx) {
    using namespace mfem_mgis;
    auto or_die = ctx.getThrowingFailureHandler();
    auto mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
    return construct<FiniteElementDiscretization>(
               ctx, std::make_shared<Mesh<false>>(std::move(mesh)),
               Parameters{{"FiniteElementFamily", "H1"},
                          {"FiniteElementOrder", 1},
                          {"UnknownsSize", 2}}) |
           or_die;
  }  // end of buildDiscretization

  void testUniformDirichlet() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = this->buildDiscretization(ctx);
    // the loading evolution is built from a set of time/value pairs
    auto evolution = LoadingEvolutionFactory::get().generate(
        ctx, "Data",
        Parameters{{"Values", Parameters{{"0.0", 0.0}, {"1.0", 1.0}}}});
    TFEL_TESTS_ASSERT(isValid(evolution));
    auto bc = construct<UniformDirichletBoundaryCondition>(
        ctx, fed, 1, 0,
        std::shared_ptr<AbstractLoadingEvolution>(std::move(evolution)));
    TFEL_TESTS_ASSERT(isValid(bc));
    // the imposed values are provided by the loading evolution
    const auto dofs = bc->getHandledDegreesOfFreedom();
    TFEL_TESTS_CHECK(!dofs.empty());
    auto u = mfem::Vector(fed.getFiniteElementSpace<false>().GetTrueVSize());
    u = 0.0;
    bc->updateImposedValues(u, 0.5);
    for (const auto dof : dofs) {
      TFEL_TESTS_CHECK(std::abs(u[dof] - 0.5) < 1e-14);
    }
    auto du = mfem::Vector(u.Size());
    du = 0.0;
    bc->setImposedValuesIncrements(du, 0.0, 1.0, 1.0);
    for (const auto dof : dofs) {
      TFEL_TESTS_CHECK(std::abs(du[dof] - 1.0) < 1e-14);
    }
    // a null loading evolution is rejected
    TFEL_TESTS_CHECK(isInvalid(construct<UniformDirichletBoundaryCondition>(
        ctx, fed, 1, 0, std::shared_ptr<AbstractLoadingEvolution>{})));
    // backward compatibility: a std::function is wrapped on the fly
    auto bc2 = construct<UniformDirichletBoundaryCondition>(
        ctx, fed, 2, 1, [](const real t) noexcept { return 2.0 * t; });
    TFEL_TESTS_ASSERT(isValid(bc2));
    const auto dofs2 = bc2->getHandledDegreesOfFreedom();
    auto u2 = mfem::Vector(u.Size());
    u2 = 0.0;
    bc2->updateImposedValues(u2, 1.5);
    for (const auto dof : dofs2) {
      TFEL_TESTS_CHECK(std::abs(u2[dof] - 3.0) < 1e-14);
    }
  }  // end of testUniformDirichlet

  void testUniformImposedPressure() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = this->buildDiscretization(ctx);
    // the loading evolution is built from a formula
    auto evolution = LoadingEvolutionFactory::get().generate(
        ctx, "Formula", Parameters{{"Formula", "1e2 * t"}});
    TFEL_TESTS_ASSERT(isValid(evolution));
    auto bc = construct<UniformImposedPressureBoundaryCondition>(
        ctx, fed, 1,
        std::shared_ptr<AbstractLoadingEvolution>(std::move(evolution)));
    TFEL_TESTS_ASSERT(isValid(bc));
    // the pressure is set at the end of the time step
    TFEL_TESTS_CHECK(bc->setup(ctx, 0.0, 1.0));
    // a loading evolution which fails is reported through the context
    auto failing = std::make_shared<FunctionLoadingEvolution>(
        [](const real) -> real { throw std::runtime_error("test"); });
    auto bc2 = construct<UniformImposedPressureBoundaryCondition>(ctx, fed, 1,
                                                                  failing);
    TFEL_TESTS_ASSERT(isValid(bc2));
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!bc2->setup(ctx2, 0.0, 1.0));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find("test") !=
                     std::string::npos);
    // backward compatibility: a std::function is wrapped on the fly
    auto bc3 = construct<UniformImposedPressureBoundaryCondition>(
        ctx, fed, 2, [](const real t) noexcept { return t; });
    TFEL_TESTS_ASSERT(isValid(bc3));
    TFEL_TESTS_CHECK(bc3->setup(ctx, 0.0, 1.0));
    // a null loading evolution is rejected
    TFEL_TESTS_CHECK(
        isInvalid(construct<UniformImposedPressureBoundaryCondition>(
            ctx, fed, 1, std::shared_ptr<AbstractLoadingEvolution>{})));
  }  // end of testUniformImposedPressure
};

TFEL_TESTS_GENERATE_PROXY(LoadingEvolutionBoundaryConditionsTest,
                          "LoadingEvolutionBoundaryConditionsTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("LoadingEvolutionBoundaryConditionsTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main