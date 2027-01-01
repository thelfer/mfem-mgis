/*!
 * \file   tests/unit_tests/LoadingEvolutionBoundaryConditionsTest.cxx
 * \brief  Tests of the boundary conditions making use of loading evolutions
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <functional>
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
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Loading/AbstractLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionManager.hxx"

struct LoadingEvolutionBoundaryConditionsTest final
    : public tfel::tests::TestCase {
  LoadingEvolutionBoundaryConditionsTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "LoadingEvolutionBoundaryConditionsTest") {
  }  // end of LoadingEvolutionBoundaryConditionsTest

  tfel::tests::TestResult execute() override {
    this->testUniformDirichlet();
    this->testFailingDirichletLoadingEvolution();
    this->testUniformImposedPressure();
    this->testProblemLoadingEvolutions();
    this->testLazyLoadingEvolution();
    this->testGuards();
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

  //! \brief build a non linear evolution problem based on a 2D Cartesian mesh
  [[nodiscard]] mfem_mgis::NonLinearEvolutionProblem buildProblem(
      mfem_mgis::Context& ctx) {
    using namespace mfem_mgis;
    auto or_die = ctx.getThrowingFailureHandler();
    auto fed = this->buildDiscretization(ctx);
    return construct<NonLinearEvolutionProblem>(
               ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
           or_die;
  }  // end of buildProblem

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
    TFEL_TESTS_CHECK(bc->updateImposedValues(ctx, u, 0.5));
    for (const auto dof : dofs) {
      TFEL_TESTS_CHECK(std::abs(u[dof] - 0.5) < 1e-14);
    }
    auto du = mfem::Vector(u.Size());
    du = 0.0;
    TFEL_TESTS_CHECK(bc->setImposedValuesIncrements(ctx, du, 0.0, 1.0, 1.0));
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
    TFEL_TESTS_CHECK(bc2->updateImposedValues(ctx, u2, 1.5));
    for (const auto dof : dofs2) {
      TFEL_TESTS_CHECK(std::abs(u2[dof] - 3.0) < 1e-14);
    }
  }  // end of testUniformDirichlet

  void testFailingDirichletLoadingEvolution() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = this->buildDiscretization(ctx);
    auto u = mfem::Vector(fed.getFiniteElementSpace<false>().GetTrueVSize());
    // the loading evolution throws exceptions: they are caught and reported
    // through the context and no exception propagates
    auto failing = std::make_shared<FunctionLoadingEvolution>(
        [](const real) -> real { throw std::runtime_error("test"); });
    auto bc = construct<UniformDirichletBoundaryCondition>(
        ctx, fed, 1, 0,
        std::shared_ptr<AbstractLoadingEvolution>(std::move(failing)));
    TFEL_TESTS_ASSERT(isValid(bc));
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!bc->updateImposedValues(ctx2, u, 0.5));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find("test") !=
                     std::string::npos);
    TFEL_TESTS_CHECK(!bc->setImposedValuesIncrements(ctx2, u, 0.0, 1.0, 1.0));
    // an unknown loading evolution is reported through the context
    auto problem = this->buildProblem(ctx);
    auto bc2 = construct<UniformDirichletBoundaryCondition>(
        ctx, problem,
        Parameters{{"Boundary", 1},
                   {"Component", 0},
                   {"LoadingEvolution", std::string{"ramp"}}});
    TFEL_TESTS_ASSERT(isValid(bc2));
    auto ctx3 = Context{};
    TFEL_TESTS_CHECK(!bc2->updateImposedValues(ctx3, u, 0.5));
    TFEL_TESTS_CHECK(ctx3.getRawErrorMessage().find(
                         "no loading evolution named 'ramp' registered") !=
                     std::string::npos);
    TFEL_TESTS_CHECK(!bc2->setImposedValuesIncrements(ctx3, u, 0.0, 1.0, 1.0));
  }  // end of testFailingDirichletLoadingEvolution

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
        std::shared_ptr<AbstractLoadingEvolution>(std::move(evolution)),
        true);
    TFEL_TESTS_ASSERT(isValid(bc));
    // the pressure is set at the end of the time step
    TFEL_TESTS_CHECK(bc->setup(ctx, 0.0, 1.0));
    // a loading evolution which fails is reported through the context
    auto failing = std::make_shared<FunctionLoadingEvolution>(
        [](const real) -> real { throw std::runtime_error("test"); });
    auto bc2 = construct<UniformImposedPressureBoundaryCondition>(ctx, fed, 1,
                                                                  failing,
                                                                  true);
    TFEL_TESTS_ASSERT(isValid(bc2));
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!bc2->setup(ctx2, 0.0, 1.0));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find("test") !=
                     std::string::npos);
    // backward compatibility: a std::function is wrapped on the fly
    auto bc3 = construct<UniformImposedPressureBoundaryCondition>(
        ctx, fed, 2, [](const real t) noexcept { return t; }, true);
    TFEL_TESTS_ASSERT(isValid(bc3));
    TFEL_TESTS_CHECK(bc3->setup(ctx, 0.0, 1.0));
    // a null loading evolution is rejected
    TFEL_TESTS_CHECK(
        isInvalid(construct<UniformImposedPressureBoundaryCondition>(
            ctx, fed, 1, std::shared_ptr<AbstractLoadingEvolution>{},
            true)));
  }  // end of testUniformImposedPressure

  void testProblemLoadingEvolutions() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto problem = this->buildProblem(ctx);
    // a loading evolution is registered from parameters
    TFEL_TESTS_CHECK(problem.addLoadingEvolution(
        ctx, "pull",
        Parameters{
            {"Data",
             Parameters{{"Values", Parameters{{"0.0", 0.0}, {"1.0", 1.0}}}}}}));
    TFEL_TESTS_CHECK(problem.containsLoadingEvolution("pull"));
    TFEL_TESTS_CHECK(!problem.containsLoadingEvolution("ramp"));
    // a registered loading evolution can be retrieved
    const auto evolution = problem.getLoadingEvolution(ctx, "pull");
    TFEL_TESTS_ASSERT(isValid(evolution));
    const auto value = evolution->getValue(ctx, 0.5);
    TFEL_TESTS_ASSERT(isValid(value));
    TFEL_TESTS_CHECK(std::abs(*value - 0.5) < 1e-14);
    // a loading evolution is registered from a shared pointer
    auto ramp = LoadingEvolutionFactory::get().generate(
        ctx, "Data",
        Parameters{{"Values", Parameters{{"0.0", 0.0}, {"2.0", 4.0}}}});
    TFEL_TESTS_ASSERT(isValid(ramp));
    TFEL_TESTS_CHECK(problem.addLoadingEvolution(
        ctx, "ramp",
        std::shared_ptr<AbstractLoadingEvolution>(std::move(ramp))));
    TFEL_TESTS_CHECK(problem.containsLoadingEvolution("ramp"));
    // registering a loading evolution with the same name fails
    auto ramp2 = LoadingEvolutionFactory::get().generate(
        ctx, "Data",
        Parameters{{"Values", Parameters{{"0.0", 0.0}, {"1.0", 1.0}}}});
    TFEL_TESTS_ASSERT(isValid(ramp2));
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!problem.addLoadingEvolution(
        ctx2, "ramp",
        std::shared_ptr<AbstractLoadingEvolution>(std::move(ramp2))));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find(
                         "has already been registered") != std::string::npos);
    // the manager can be retrieved
    TFEL_TESTS_CHECK(problem.getLoadingEvolutionManager().contains("pull"));
    const auto& cproblem = problem;
    TFEL_TESTS_CHECK(cproblem.getLoadingEvolutionManager().contains("ramp"));
  }  // end of testProblemLoadingEvolutions

  void testLazyLoadingEvolution() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto problem = this->buildProblem(ctx);
    // the boundary condition is built before the loading evolution is
    // declared
    auto bc = construct<UniformImposedPressureBoundaryCondition>(
        ctx, problem,
        Parameters{{"Boundary", 1}, {"LoadingEvolution", std::string{"ramp"}}});
    TFEL_TESTS_ASSERT(isValid(bc));
    // the loading evolution is not yet registered: the setup fails
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!bc->setup(ctx2, 0.0, 1.0));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find(
                         "no loading evolution named 'ramp' registered") !=
                     std::string::npos);
    // the loading evolution is declared after the boundary condition...
    TFEL_TESTS_CHECK(problem.addLoadingEvolution(
        ctx, "ramp",
        std::make_shared<FunctionLoadingEvolution>(
            [](const real t) noexcept { return 2.0 * t; })));
    // ...and is retrieved lazily by the boundary condition
    TFEL_TESTS_CHECK(bc->setup(ctx, 0.0, 1.0));
  }  // end of testLazyLoadingEvolution

  void testGuards() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto problem1 = this->buildProblem(ctx);
    auto problem2 = this->buildProblem(ctx);
    const std::function<real(const real)> identity = [](const real t) noexcept {
      return t;
    };
    // a pressure boundary condition built for problem1...
    auto bc = make_unique<UniformImposedPressureBoundaryCondition>(
        ctx, problem1,
        Parameters{{"Boundary", 1}, {"LoadingEvolution", identity}});
    TFEL_TESTS_ASSERT(isValid(bc));
    // ...cannot be added to problem2
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!problem2.addBoundaryCondition(ctx2, std::move(bc)));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find(
                         "references another nonlinear evolution problem") !=
                     std::string::npos);
    // ...but can be added to problem1
    auto bc1 = make_unique<UniformImposedPressureBoundaryCondition>(
        ctx, problem1,
        Parameters{{"Boundary", 1}, {"LoadingEvolution", identity}});
    TFEL_TESTS_ASSERT(isValid(bc1));
    TFEL_TESTS_CHECK(problem1.addBoundaryCondition(ctx, std::move(bc1)));
    // a Dirichlet boundary condition built for problem1...
    auto bc2 = make_unique<UniformDirichletBoundaryCondition>(
        ctx, problem1,
        Parameters{
            {"Boundary", 2}, {"Component", 0}, {"LoadingEvolution", identity}});
    TFEL_TESTS_ASSERT(isValid(bc2));
    // ...cannot be added to problem2
    auto ctx3 = Context{};
    TFEL_TESTS_CHECK(!problem2.addBoundaryCondition(
        ctx3,
        std::unique_ptr<AbstractDirichletBoundaryCondition>(std::move(bc2))));
    TFEL_TESTS_CHECK(ctx3.getRawErrorMessage().find(
                         "references another nonlinear evolution problem") !=
                     std::string::npos);
  }  // end of testGuards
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