/*!
 * \file   tests/unit_tests/BoundaryConditionFactoryTest.cxx
 * \brief  Tests of the `BoundaryConditionFactory` class and of the
 * `addBoundaryCondition` method taking the name and the parameters of a
 * boundary condition
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <array>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include "mfem/mesh/mesh.hpp"
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/PeriodicNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/BoundaryConditionFactory.hxx"
#include "MFEMMGIS/BoundaryConditions/ImposedDirichletBoundaryConditionAtClosestNode.hxx"

struct BoundaryConditionFactoryTest final : public tfel::tests::TestCase {
  BoundaryConditionFactoryTest()
      : tfel::tests::TestCase("MFEMMGIS", "BoundaryConditionFactoryTest") {
  }  // end of BoundaryConditionFactoryTest

  tfel::tests::TestResult execute() override {
    this->testFactory();
    this->testAddBoundaryCondition();
    this->testClosestNode();
    this->testPeriodicProblem();
    return this->result;
  }

 private:
  void testFactory() {
    using namespace mfem_mgis;
    auto& factory = BoundaryConditionFactory::get();
    TFEL_TESTS_CHECK(factory.contains("UniformDirichlet"));
    TFEL_TESTS_CHECK(factory.contains("UniformImposedPressure"));
    TFEL_TESTS_CHECK(factory.contains("UniformHeatSource"));
    TFEL_TESTS_CHECK(!factory.contains("Unknown"));
  }  // end of testFactory

  void testAddBoundaryCondition() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
    auto fed = construct<FiniteElementDiscretization>(
        ctx, std::make_shared<Mesh<false>>(std::move(mesh)),
        Parameters{{"FiniteElementFamily", "H1"},
                   {"FiniteElementOrder", 1},
                   {"UnknownsSize", 2}});
    TFEL_TESTS_ASSERT(isValid(fed));
    auto problem = construct<NonLinearEvolutionProblem>(
        ctx, *fed, Parameters{{"Hypothesis", "PlaneStrain"}});
    TFEL_TESTS_ASSERT(isValid(problem));
    // adding a Dirichlet boundary condition from its name and parameters
    TFEL_TESTS_CHECK(problem->addBoundaryCondition(
        ctx, "UniformDirichlet",
        Parameters{{"Boundary", 1}, {"Component", 0}}));
    TFEL_TESTS_CHECK(problem->getDirichletBoundaryConditions().size() == 1);
    // adding a pressure boundary condition from its name and parameters
    const auto pressure = std::function<real(const real)>(
        [](const real t) noexcept { return t; });
    TFEL_TESTS_CHECK(problem->addBoundaryCondition(
        ctx, "UniformImposedPressure",
        Parameters{{"Boundary", 2}, {"LoadingEvolution", pressure}}));
    TFEL_TESTS_CHECK(problem->getBoundaryConditions().size() == 1);
    // a raw number is converted to a constant loading evolution
    TFEL_TESTS_CHECK(problem->addBoundaryCondition(
        ctx, "UniformImposedPressure",
        Parameters{{"Boundary", 3}, {"LoadingEvolution", 5.0}}));
    TFEL_TESTS_CHECK(problem->getBoundaryConditions().size() == 2);
    // unknown name
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(
        !problem->addBoundaryCondition(ctx2, "Unknown", Parameters{}));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find(
                         "no boundary condition or multi-point constraint "
                         "named 'Unknown' declared") != std::string::npos);
    // invalid parameters
    auto ctx3 = Context{};
    TFEL_TESTS_CHECK(!problem->addBoundaryCondition(
        ctx3, "UniformDirichlet", Parameters{{"Boundary", 1}}));
    TFEL_TESTS_CHECK(ctx3.getRawErrorMessage().find(
                         "parameter 'Component' is not declared") !=
                     std::string::npos);
    // the factory can be used directly
    auto ctx4 = Context{};
    TFEL_TESTS_CHECK(BoundaryConditionFactory::get().generate(
        ctx4, "UniformDirichlet", *problem,
        Parameters{{"Boundary", 3}, {"Component", 1}}));
    TFEL_TESTS_CHECK(problem->getDirichletBoundaryConditions().size() == 2);
  }  // end of testAddBoundaryCondition

  //! \brief build a finite element discretization based on a 3D Cartesian mesh
  [[nodiscard]] static std::optional<mfem_mgis::FiniteElementDiscretization>
  buildDiscretization3D(mfem_mgis::Context& ctx) {
    using namespace mfem_mgis;
    auto mesh = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
    return construct<FiniteElementDiscretization>(
        ctx, std::make_shared<Mesh<false>>(std::move(mesh)),
        Parameters{{"FiniteElementFamily", "H1"},
                   {"FiniteElementOrder", 1},
                   {"UnknownsSize", 3}});
  }  // end of buildDiscretization3D

  void testClosestNode() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = buildDiscretization3D(ctx);
    TFEL_TESTS_ASSERT(isValid(fed));
    // this class derives directly from `AbstractDirichletBoundaryCondition`
    auto bc = construct<ImposedDirichletBoundaryConditionAtClosestNode>(
        ctx, *fed, std::array<real, 3u>{0, 0, 0}, 0);
    TFEL_TESTS_ASSERT(isValid(bc));
    TFEL_TESTS_CHECK(bc->getHandledDegreesOfFreedom().size() == 1);
    TFEL_TESTS_CHECK(bc->getLoadingEvolutionManager() == nullptr);
  }  // end of testClosestNode

  void testPeriodicProblem() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed = buildDiscretization3D(ctx);
    TFEL_TESTS_ASSERT(isValid(fed));
    auto problem = PeriodicNonLinearEvolutionProblem(ctx, *fed);
    // Dirichlet boundary conditions are not allowed in periodic problems
    auto ctx2 = Context{};
    TFEL_TESTS_CHECK(!problem.addBoundaryCondition(
        ctx2, "UniformDirichlet",
        Parameters{{"Boundary", 1}, {"Component", 0}}));
    TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find("invalid call") !=
                     std::string::npos);
    TFEL_TESTS_CHECK(problem.getDirichletBoundaryConditions().empty());
    // the other boundary conditions are
    const auto pressure = std::function<real(const real)>(
        [](const real t) noexcept { return t; });
    TFEL_TESTS_CHECK(problem.addBoundaryCondition(
        ctx, "UniformImposedPressure",
        Parameters{{"Boundary", 2}, {"LoadingEvolution", pressure}}));
  }  // end of testPeriodicProblem
};

TFEL_TESTS_GENERATE_PROXY(BoundaryConditionFactoryTest,
                          "BoundaryConditionFactoryTest");

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("BoundaryConditionFactoryTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main