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
#include "mfem/fem/intrules.hpp"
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
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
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
    this->testL2Projection();
    this->testImplicitGradientRegularization();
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
  /*!
   * \brief build the finite element discretization of the annulus used by
   * the projection tests
   * \param[in, out] ctx: execution context
   * \return the finite element discretization, an empty optional on failure
   */
  [[nodiscard]] std::optional<mfem_mgis::FiniteElementDiscretization>
  buildProjectionDiscretization(mgis::Context& ctx) const {
    using namespace mfem_mgis;
    return construct<FiniteElementDiscretization>(
        ctx,
        Parameters{{"MeshFileName", std::string{parameters.mesh_file}},
                   {"FiniteElementFamily", "H1"},
                   {"FiniteElementOrder", 2},
                   {"UnknownsSize", 1},
                   {"NumberOfUniformRefinements", parameters.parallel ? 1 : 0},
                   {"Parallel", bool(parameters.parallel)}});
  }  // end of buildProjectionDiscretization
  /*!
   * \brief build the partial quadrature function \f$ r^3 \f$ defined with
   * the axisymmetrical hypothesis, used by the projection tests
   *
   * \note the integration rule is of high enough order to integrate exactly
   * the integrands involved in the projection and in the checks. The partial
   * quadrature space holds a reference to the finite element discretization,
   * which shall therefore outlive it.
   * \param[in] fed: finite element discretization
   * \return the partial quadrature function, a null pointer on failure
   */
  [[nodiscard]] std::shared_ptr<mfem_mgis::PartialQuadratureFunction>
  buildProjectionFunction(
      const mfem_mgis::FiniteElementDiscretization& fed) const {
    using namespace mfem_mgis;
    auto qspace = PartialQuadratureSpace(
        fed, MaterialIdentifier{.id = 1},
        [](const mfem::FiniteElement& e,
           const mfem::ElementTransformation&) noexcept
        -> const mfem::IntegrationRule& {
          return mfem::IntRules.Get(e.GetGeomType(), 12);
        },
        Hypothesis::AXISYMMETRICAL);
    // the projected function is \f$ r^3 \f$: \f$ r^2 \f$ would belong to
    // the finite element space of the affine mesh, hence its projection would
    // be exact for any measure
    return PartialQuadratureFunction::evaluate(
        qspace, [](const real x, const real) noexcept { return x * x * x; });
  }  // end of buildProjectionFunction
  /*!
   * \brief check that the projection residual \f$ p_h - f \f$ is orthogonal
   * to the finite element space with respect to the axisymmetrical measure
   * \f$ 2\pi r\,\mathrm{d}S \f$, i.e. that
   * \f[ \int_\Omega (p_h - f)\,N_a\,2\pi r\,\mathrm{d}S = 0 \f]
   * for each basis function \f$ N_a \f$
   * \param[in] r: result of the projection
   */
  void checkProjectionOrthogonality(
      const mfem_mgis::L2ProjectionResult<false>& r) {
    using namespace mfem_mgis;
    auto& result = *r.result;
    auto& fes = getFiniteElementSpace(result);
    const auto ndofs = fes.GetTrueVSize();
    auto residual = mfem::Vector(ndofs);
    auto load = mfem::Vector(ndofs);
    residual = 0.0;
    load = 0.0;
    mfem::Vector shape;
    constexpr auto two_pi = 2 * 3.14159265358979323846;
    for (int e = 0; e != fes.GetNE(); ++e) {
      const auto& fe = *(fes.GetFE(e));
      auto& tr = *(fes.GetElementTransformation(e));
      const auto& ir = mfem::IntRules.Get(fe.GetGeomType(), 12);
      auto vdofs = mfem::Array<int>{};
      fes.GetElementDofs(e, vdofs);
      shape.SetSize(fe.GetDof());
      for (int i = 0; i != ir.GetNPoints(); ++i) {
        const auto& ip = ir.IntPoint(i);
        tr.SetIntPoint(&ip);
        fe.CalcShape(ip, shape);
        auto x0 = std::array<real, 3>{};
        auto initial_point = mfem::Vector{x0.data(), 3};
        tr.Transform(ip, initial_point);
        const auto fval = x0[0] * x0[0] * x0[0];  // f = r^3
        const auto w = ip.weight * tr.Weight() * two_pi * x0[0];
        auto p_h = real{0};
        for (int a = 0; a != fe.GetDof(); ++a) {
          p_h += shape[a] * result(vdofs[a]);
        }
        for (int a = 0; a != fe.GetDof(); ++a) {
          residual(vdofs[a]) += (p_h - fval) * shape[a] * w;
          load(vdofs[a]) += fval * shape[a] * w;
        }
      }
    }
    auto scale = 0.0;
    auto max_residual = 0.0;
    for (int a = 0; a != ndofs; ++a) {
      scale = std::max(scale, std::abs(load[a]));
      max_residual = std::max(max_residual, std::abs(residual[a]));
    }
    TFEL_TESTS_CHECK(max_residual <= 1e-8 * scale);
  }  // end of checkProjectionOrthogonality
  /*!
   * \brief the L2 projection of a partial quadrature function defined with
   * the axisymmetrical hypothesis accounts for the volume measure of the
   * solid of revolution: the projection residual is orthogonal to the finite
   * element space with respect to the measure \f$ 2\pi r\,\mathrm{d}S \f$
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   */
  template <bool parallel>
  void testL2Projection_impl(mgis::Context& ctx) {
    using namespace mfem_mgis;
    auto ofed = this->buildProjectionDiscretization(ctx);
    TFEL_TESTS_ASSERT(isValid(ofed));
    auto& fed = *ofed;
    auto fct = this->buildProjectionFunction(fed);
    TFEL_TESTS_ASSERT(fct != nullptr);
    auto& fespace = fed.getFiniteElementSpace<parallel>();
    auto s = LinearSolverFactory<parallel>::getFactory().generate(
        ctx, "CGSolver", fespace,
        {{"VerbosityLevel", 0},
         {"AbsoluteTolerance", 1e-12},
         {"RelativeTolerance", 1e-12},
         {"MaximumNumberOfIterations", 5000}});
    TFEL_TESTS_ASSERT(isValid(s));
    const auto oresult = computeL2Projection<parallel>(ctx, s, {*fct});
    TFEL_TESTS_ASSERT(isValid(oresult));
    // the orthogonality of the projection residual is checked in sequential
    // computations only, because the values of the shared degrees of freedom
    // are not guaranteed to be synchronized on all the processes
    if constexpr (!parallel) {
      this->checkProjectionOrthogonality(*oresult);
    }
  }  // end of testL2Projection_impl
  void testL2Projection() {
    auto ctx = mgis::Context{};
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      this->testL2Projection_impl<true>(ctx);
      return;
    }
#endif /* MFEM_USE_MPI */
    this->testL2Projection_impl<false>(ctx);
  }  // end of testL2Projection
  /*!
   * \brief the implicit gradient regularisation of a partial quadrature
   * function defined with the axisymmetrical hypothesis accounts for the
   * volume measure of the solid of revolution. The regularised field is only
   * checked to be computable, the orthogonality of the residual no longer
   * holds
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   */
  template <bool parallel>
  void testImplicitGradientRegularization_impl(mgis::Context& ctx) {
    using namespace mfem_mgis;
    auto ofed = this->buildProjectionDiscretization(ctx);
    TFEL_TESTS_ASSERT(isValid(ofed));
    auto& fed = *ofed;
    auto fct = this->buildProjectionFunction(fed);
    TFEL_TESTS_ASSERT(fct != nullptr);
    auto& fespace = fed.getFiniteElementSpace<parallel>();
    auto s = LinearSolverFactory<parallel>::getFactory().generate(
        ctx, "CGSolver", fespace,
        {{"VerbosityLevel", 0},
         {"AbsoluteTolerance", 1e-12},
         {"RelativeTolerance", 1e-12},
         {"MaximumNumberOfIterations", 5000}});
    TFEL_TESTS_ASSERT(isValid(s));
    const auto oresult =
        computeImplicitGradientRegularization<parallel>(ctx, s, {*fct}, 0.1);
    TFEL_TESTS_ASSERT(isValid(oresult));
  }  // end of testImplicitGradientRegularization_impl
  void testImplicitGradientRegularization() {
    auto ctx = mgis::Context{};
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      this->testImplicitGradientRegularization_impl<true>(ctx);
      return;
    }
#endif /* MFEM_USE_MPI */
    this->testImplicitGradientRegularization_impl<false>(ctx);
  }  // end of testImplicitGradientRegularization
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