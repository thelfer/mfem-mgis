/*!
 * \file   tests/AxisymmetricalCalculationsTest.cxx
 * \brief  Tests of the axisymmetrical weighting of the integrals performed by
 * the behaviour integrators and the boundary conditions
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/fem/nonlinearform.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/fem/pnonlinearform.hpp"
#endif /* MFEM_USE_MPI */
#include "mfem/linalg/vector.hpp"
#include "mfem/linalg/densemat.hpp"
#include "mfem/general/optparser.hpp"
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/BehaviourIntegratorBase.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformHeatSourceBoundaryCondition.hxx"

//! \brief parameters of the test
struct {
  const char* mesh_file = nullptr;
  const char* library = nullptr;
  int parallel = 0;
} parameters;

namespace {

  /*!
   * \brief a dummy behaviour integrator used to check the weight of the
   * integration points provided by `BehaviourIntegratorBase`
   */
  struct WeightTestBehaviourIntegrator final
      : mfem_mgis::BehaviourIntegratorBase {
    /*!
     * \brief constructor
     * \param[in] fed: finite element discretization
     * \param[in] m: material attribute
     * \param[in] b_ptr: behaviour
     */
    WeightTestBehaviourIntegrator(
        const mfem_mgis::FiniteElementDiscretization& fed,
        const mfem_mgis::size_type m,
        std::unique_ptr<const mfem_mgis::Behaviour> b_ptr)
        : BehaviourIntegratorBase(buildQuadratureSpace(fed, m),
                                  std::move(b_ptr)) {}
    const mfem::IntegrationRule& getIntegrationRule(
        const mfem::FiniteElement& e,
        const mfem::ElementTransformation&) const override {
      return mfem::IntRules.Get(e.GetGeomType(), 2);
    }
    bool integrate(const mfem::FiniteElement&,
                   mfem::ElementTransformation&,
                   const mfem::Vector&,
                   const mfem_mgis::IntegrationType) override {
      return true;
    }
    void computeInnerForces(mfem::Vector&,
                            const mfem::FiniteElement&,
                            mfem::ElementTransformation&) override {}
    void updateResidual(mfem::Vector&,
                        const mfem::FiniteElement&,
                        mfem::ElementTransformation&,
                        const mfem::Vector&) override {}
    void updateJacobian(mfem::DenseMatrix&,
                        const mfem::FiniteElement&,
                        mfem::ElementTransformation&,
                        const mfem::Vector&) override {}

   private:
    //! \return the quadrature space of the dummy behaviour integrator
    static mfem_mgis::PartialQuadratureSpace buildQuadratureSpace(
        const mfem_mgis::FiniteElementDiscretization& fed,
        const mfem_mgis::size_type m) {
      auto selector = [](const mfem::FiniteElement& e,
                         const mfem::ElementTransformation&)
          -> const mfem::IntegrationRule& {
        return mfem::IntRules.Get(e.GetGeomType(), 2);
      };
      return mfem_mgis::PartialQuadratureSpace(
          fed, mfem_mgis::LocationIdentifier{mfem_mgis::MaterialIdentifier{m}},
          selector);
    }
  };  // end of struct WeightTestBehaviourIntegrator

}  // end of anonymous namespace

struct AxisymmetricalCalculationsTest final : public tfel::tests::TestCase {
  AxisymmetricalCalculationsTest()
      : tfel::tests::TestCase("MFEMMGIS", "AxisymmetricalCalculationsTest") {
  }  // end of AxisymmetricalCalculationsTest
  tfel::tests::TestResult execute() override {
    this->testIntegrationPointWeight();
    this->testImposedPressure();
    this->testHeatSource();
    return this->result;
  }

 private:
  /*!
   * \brief build a finite element discretization of the annulus
   * \param[in, out] ctx: execution context
   * \return the finite element discretization, an empty optional on failure
   */
  [[nodiscard]] std::optional<mfem_mgis::FiniteElementDiscretization>
  buildDiscretization(mgis::Context& ctx) const {
    return mfem_mgis::construct<mfem_mgis::FiniteElementDiscretization>(
        ctx, mfem_mgis::Parameters{
                 {"MeshFileName", std::string{parameters.mesh_file}},
                 {"FiniteElementFamily", "H1"},
                 {"FiniteElementOrder", 1},
                 {"UnknownsSize", 2},
                 {"Parallel", bool(parameters.parallel)}});
  }  // end of buildDiscretization
  /*!
   * \brief the weight of the integration points takes the modelling
   * hypothesis into account: under the axisymmetrical hypotheses, the domain
   * is a solid of revolution whose axis is the z axis and the volume measure
   * is \f$ \mathrm{d}V = 2\pi r\,\mathrm{d}S \f$, where \f$ r \f$ is the
   * radius of the integration point
   * \param[in, out] ctx: execution context
   */
  void testIntegrationPointWeight() {
    using namespace mgis::behaviour;
    using namespace mfem_mgis;
    auto ctx = Context{};
    // the mesh is the rectangle [1, 2] x [0, 1] of the (r, z) plane: the
    // measure of the associated solid of revolution is
    // 2 pi int_0^1 int_1^2 r dr dz = 3 pi and the measure of the rectangle
    // is 1
    const auto ofed = this->buildDiscretization(ctx);
    TFEL_TESTS_ASSERT(isValid(ofed));
    const auto& fed = *ofed;
    // axisymmetrical behaviour
    const auto b1 = load(parameters.library, "IsotropicLinearElasticity",
                         Hypothesis::AXISYMMETRICAL);
    WeightTestBehaviourIntegrator bi1(fed, 1, std::make_unique<Behaviour>(b1));
    TFEL_TESTS_CHECK(std::abs((computeMeasure(bi1)) - (3.0 * M_PI)) < (1e-12));
    // plane strain behaviour: the measure is the area of the rectangle
    const auto b2 = load(parameters.library, "IsotropicLinearElasticity",
                         Hypothesis::PLANESTRAIN);
    WeightTestBehaviourIntegrator bi2(fed, 1, std::make_unique<Behaviour>(b2));
    TFEL_TESTS_CHECK(std::abs((computeMeasure(bi2)) - (1.0)) < (1e-14));
  }  // end of testIntegrationPointWeight
  /*!
   * \brief the pressure boundary condition built from an axisymmetrical
   * problem applies a pressure load weighted by the circumference of the
   * circle described by the integration points: the resultant of the load
   * applied on the boundary r = 2 of the annulus is 4 pi p
   * \param[in, out] ctx: execution context
   */
  void testImposedPressure() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    auto problem =
        construct<NonLinearEvolutionProblem>(
            ctx, Parameters{{"MeshFileName", std::string{parameters.mesh_file}},
                            {"FiniteElementFamily", "H1"},
                            {"FiniteElementOrder", 1},
                            {"UnknownsSize", 2},
                            {"Hypothesis", "Axisymmetrical"},
                            {"UseMultiMaterialNonLinearIntegrator", false},
                            {"NumberOfUniformRefinements",
                             parameters.parallel ? 1 : 0},
                            {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    constexpr auto p0 = 3.0;
    auto bc = mfem_mgis::make_unique<UniformImposedPressureBoundaryCondition>(
        ctx, problem,
        Parameters{
            {"Boundary", 2},
            {"LoadingEvolution", std::function<real(const real)>{
                                     [](const real) noexcept { return p0; }}}});
    TFEL_TESTS_ASSERT(isValid(bc));
    // the pressure is imposed at the end of the time step
    TFEL_TESTS_ASSERT(bc->setup(ctx, 0.0, 1.0));
    auto fed = problem.getFiniteElementDiscretization();
    const auto ntsize = getTrueVSize(fed);
    auto u = mfem::Vector(ntsize);
    u = 0.0;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      auto& pfes = fed.getFiniteElementSpace<true>();
      mfem::ParNonlinearForm form(&pfes);
      TFEL_TESTS_ASSERT(bc->addNonlinearFormIntegrator(ctx, form, u));
      mfem::Vector r(ntsize);
      form.Mult(u, r);
      auto local = real{0};
      for (int i = 0; i != r.Size(); ++i) {
        local += r[i];
      }
      auto resultant = real{0};
      MPI_Allreduce(&local, &resultant, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      // the resultant of the pressure load applied on the boundary r = 2 of
      // the annulus [1, 2] x [0, 1] is p 2 pi r h = 4 pi p
      TFEL_TESTS_CHECK(std::abs((resultant) - (4.0 * M_PI * p0)) < (1e-10));
      return;
    }
#endif /* MFEM_USE_MPI */
    auto& fespace = fed.getFiniteElementSpace<false>();
    mfem::NonlinearForm form(&fespace);
    TFEL_TESTS_ASSERT(bc->addNonlinearFormIntegrator(ctx, form, u));
    mfem::Vector r(ntsize);
    form.Mult(u, r);
    auto resultant = real{0};
    for (int i = 0; i != r.Size(); ++i) {
      resultant += r[i];
    }
    // the resultant of the pressure load applied on the boundary r = 2 of
    // the annulus [1, 2] x [0, 1] is p 2 pi r h = 4 pi p
    TFEL_TESTS_CHECK(std::abs((resultant) - (4.0 * M_PI * p0)) < (1e-10));
    // the load stiffness matrix is the derivative of the residual with
    // respect to the unknowns: it is checked by finite differences
    auto delta = mfem::Vector(u.Size());
    for (size_type i = 0; i != u.Size(); ++i) {
      delta[i] =
          std::sin(0.7 * static_cast<real>(i + 1)) + 0.3 * static_cast<real>(i);
    }
    constexpr auto h = 1e-6;
    auto up = mfem::Vector(u);
    auto um = mfem::Vector(u);
    for (size_type i = 0; i != u.Size(); ++i) {
      up[i] = u[i] + h * delta[i];
      um[i] = u[i] - h * delta[i];
    }
    auto R_up = mfem::Vector(u.Size());
    auto R_um = mfem::Vector(u.Size());
    form.Mult(up, R_up);
    form.Mult(um, R_um);
    auto fd = mfem::Vector(u.Size());
    auto Gd = mfem::Vector(u.Size());
    form.GetGradient(u).Mult(delta, Gd);
    for (size_type i = 0; i != u.Size(); ++i) {
      fd[i] = (R_up[i] - R_um[i]) / (2 * h);
    }
    auto scale = 0.0;
    for (size_type i = 0; i != u.Size(); ++i) {
      scale = std::max(scale, std::abs(Gd[i]));
    }
    for (size_type i = 0; i != u.Size(); ++i) {
      TFEL_TESTS_CHECK(std::abs(Gd[i] - fd[i]) <= 1e-6 * scale);
    }
  }  // end of testImposedPressure
  /*!
   * \brief the heat source boundary condition built from an axisymmetrical
   * problem applies a heat source weighted by the circumference of the
   * circle described by the integration points: the resultant of the heat
   * source applied on the annulus is 3 pi q
   * \param[in, out] ctx: execution context
   */
  void testHeatSource() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    auto problem =
        construct<NonLinearEvolutionProblem>(
            ctx, Parameters{{"MeshFileName", std::string{parameters.mesh_file}},
                            {"FiniteElementFamily", "H1"},
                            {"FiniteElementOrder", 1},
                            {"UnknownsSize", 1},
                            {"Hypothesis", "Axisymmetrical"},
                            {"UseMultiMaterialNonLinearIntegrator", false},
                            {"NumberOfUniformRefinements",
                             parameters.parallel ? 1 : 0},
                            {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    constexpr auto q0 = 2.0;
    auto bc = mfem_mgis::make_unique<UniformHeatSourceBoundaryCondition>(
        ctx, problem,
        Parameters{
            {"Material", 1},
            {"LoadingEvolution", std::function<real(const real)>{
                                     [](const real) noexcept { return q0; }}}});
    TFEL_TESTS_ASSERT(isValid(bc));
    TFEL_TESTS_ASSERT(bc->setup(ctx, 0.0, 1.0));
    auto fed = problem.getFiniteElementDiscretization();
    const auto ntsize = getTrueVSize(fed);
    auto u = mfem::Vector(ntsize);
    u = 0.0;
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      auto& pfes = fed.getFiniteElementSpace<true>();
      mfem::ParNonlinearForm form(&pfes);
      TFEL_TESTS_ASSERT(bc->addNonlinearFormIntegrator(ctx, form, u));
      mfem::Vector r(ntsize);
      form.Mult(u, r);
      auto local = real{0};
      for (int i = 0; i != r.Size(); ++i) {
        local += r[i];
      }
      auto resultant = real{0};
      MPI_Allreduce(&local, &resultant, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      // the resultant of the heat source applied on the annulus [1, 2] x
      // [0, 1] is q 2 pi int_1^2 r dr = 3 pi q
      TFEL_TESTS_CHECK(std::abs((resultant) - (3.0 * M_PI * q0)) < (1e-10));
      return;
    }
#endif /* MFEM_USE_MPI */
    auto& fespace = fed.getFiniteElementSpace<false>();
    mfem::NonlinearForm form(&fespace);
    TFEL_TESTS_ASSERT(bc->addNonlinearFormIntegrator(ctx, form, u));
    mfem::Vector r(ntsize);
    form.Mult(u, r);
    auto resultant = real{0};
    for (int i = 0; i != r.Size(); ++i) {
      resultant += r[i];
    }
    // the resultant of the heat source applied on the annulus [1, 2] x [0, 1]
    // is q 2 pi int_1^2 r dr = 3 pi q
    TFEL_TESTS_CHECK(std::abs((resultant) - (3.0 * M_PI * q0)) < (1e-10));
  }  // end of testHeatSource
};   // end of struct AxisymmetricalCalculationsTest

TFEL_TESTS_GENERATE_PROXY(AxisymmetricalCalculationsTest,
                          "AxisymmetricalCalculationsTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&parameters.library, "-l", "--library", "Material library.");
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
        "ParallelAxisymmetricalCalculationsTest-" +
        std::to_string(mfem_mgis::getMPISizeForDefaultCommunicator()) + "-" +
        std::to_string(mfem_mgis::getMPIRankForDefaultCommunicator()) + ".xml");
  } else {
    m.addXMLTestOutput("AxisymmetricalCalculationsTest.xml");
  }
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}