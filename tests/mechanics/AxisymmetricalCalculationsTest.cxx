/*!
 * \file   tests/mechanics/AxisymmetricalCalculationsTest.cxx
 * \brief  Tests of the axisymmetrical weighting of the integrals performed by
 * the behaviour integrators and the boundary conditions
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <array>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include "mfem/mesh/mesh.hpp"
#include "mfem/fem/fespace.hpp"
#include "mfem/fem/intrules.hpp"
#include "mfem/fem/nonlinearform.hpp"
#include "mfem/fem/linearform.hpp"
#include "mfem/fem/bilinearform.hpp"
#include "mfem/fem/coefficient.hpp"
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
#include "MFEMMGIS/BidimensionalMicromorphicDamageBehaviourIntegrator.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/BehaviourIntegratorBase.hxx"
#include "MFEMMGIS/IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator.hxx"
#include "MFEMMGIS/AxisymmetricalUtilities.hxx"
#include "MGIS/Behaviour/MaterialStateManager.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformHeatSourceBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief parameters of the test
struct {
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
     * \param[in] h: modelling hypothesis of the partial quadrature space
     * \param[in] b_ptr: behaviour
     */
    WeightTestBehaviourIntegrator(
        const mfem_mgis::FiniteElementDiscretization& fed,
        const mfem_mgis::size_type m,
        const mfem_mgis::Hypothesis h,
        std::unique_ptr<const mfem_mgis::Behaviour> b_ptr)
        : BehaviourIntegratorBase(buildQuadratureSpace(fed, m, h),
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
        const mfem_mgis::size_type m,
        const mfem_mgis::Hypothesis h) {
      auto selector = [](const mfem::FiniteElement& e,
                         const mfem::ElementTransformation&)
          -> const mfem::IntegrationRule& {
        return mfem::IntRules.Get(e.GetGeomType(), 2);
      };
      return mfem_mgis::PartialQuadratureSpace(
          fed, mfem_mgis::LocationIdentifier{mfem_mgis::MaterialIdentifier{m}},
          selector, h);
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
    this->testProjectionOfAnAffineFunction();
    this->testInvalidMesh();
    this->testImplicitGradientRegularization();
    this->testDiscretizationBasedBoundaryConditions();
    if (!parameters.parallel) {
      this->testWorkOfThePressure();
      this->testImposedPressureSmallStrain();
      this->testOneDimensionalProblem();
      this->testMixedHypotheses();
      this->testBehaviourIntegrators();
    }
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
                 {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {1.5, 0.5}, {4, 4})},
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
    WeightTestBehaviourIntegrator bi1(fed, 1, Hypothesis::AXISYMMETRICAL,
                                      std::make_unique<Behaviour>(b1));
    TFEL_TESTS_CHECK(std::abs((computeMeasure(bi1)) - (3.0 * M_PI)) < (1e-12));
    // plane strain behaviour: the measure is the area of the rectangle
    const auto b2 = load(parameters.library, "IsotropicLinearElasticity",
                         Hypothesis::PLANESTRAIN);
    WeightTestBehaviourIntegrator bi2(fed, 1, Hypothesis::PLANESTRAIN,
                                      std::make_unique<Behaviour>(b2));
    TFEL_TESTS_CHECK(std::abs((computeMeasure(bi2)) - (1.0)) < (1e-14));
    // the weights of the behaviour integrator and of its partial quadrature
    // space can not differ
    TFEL_TESTS_CHECK_THROW(
        WeightTestBehaviourIntegrator(fed, 1, Hypothesis::PLANESTRAIN,
                                      std::make_unique<Behaviour>(b1)),
        std::exception);
    // behaviour integrators which are not specific to a modelling hypothesis
    const auto b3 = load(parameters.library, "MicromorphicDamageII",
                         Hypothesis::AXISYMMETRICAL);
    BidimensionalMicromorphicDamageBehaviourIntegrator bi3(
        fed, 1, std::make_unique<Behaviour>(b3));
    TFEL_TESTS_CHECK(std::abs(computeMeasure(bi3) - 3 * M_PI) < 1e-12);
    TFEL_TESTS_CHECK_THROW(BidimensionalMicromorphicDamageBehaviourIntegrator(
                               fed, 1, std::unique_ptr<const Behaviour>{}),
                           std::exception);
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
            ctx, Parameters{{"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {1.5, 0.5}, {4, 4})},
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
            ctx, Parameters{{"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {1.5, 0.5}, {4, 4})},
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
        Parameters{{"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {1.5, 0.5}, {4, 4})},
                   {"FiniteElementFamily", "H1"},
                   {"FiniteElementOrder", 2},
                   {"UnknownsSize", 1},
                   {"NumberOfUniformRefinements", parameters.parallel ? 1 : 0},
                   {"Parallel", bool(parameters.parallel)}});
  }  // end of buildProjectionDiscretization
  /*!
   * \brief build a partial quadrature function defined with the
   * axisymmetrical hypothesis, used by the projection tests
   *
   * \note the integration rule is of high enough order to integrate exactly
   * the integrands involved in the projection and in the checks. The partial
   * quadrature space holds a reference to the finite element discretization,
   * which shall therefore outlive it.
   * \param[in] fed: finite element discretization
   * \param[in] f: function of the radius and of the height
   * \return the partial quadrature function, a null pointer on failure
   */
  template <typename Function>
  [[nodiscard]] std::shared_ptr<mfem_mgis::PartialQuadratureFunction>
  buildProjectionFunction(const mfem_mgis::FiniteElementDiscretization& fed,
                          const Function& f) const {
    using namespace mfem_mgis;
    auto qspace = PartialQuadratureSpace(
        fed, MaterialIdentifier{.id = 1},
        [](const mfem::FiniteElement& e,
           const mfem::ElementTransformation&) noexcept
            -> const mfem::IntegrationRule& {
          return mfem::IntRules.Get(e.GetGeomType(), 12);
        },
        Hypothesis::AXISYMMETRICAL);
    return PartialQuadratureFunction::evaluate(qspace, f);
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
    // the projected function is \f$ r^3 \f$: \f$ r^2 \f$ would belong to
    // the finite element space of the affine mesh, hence its projection would
    // be exact for any measure
    auto fct = this->buildProjectionFunction(
        fed, [](const real x, const real) noexcept { return x * x * x; });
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
   * volume measure of the solid of revolution. The regularised field is
   * compared to the solution of
   * \f$ u - l^2 (u'' + u'/r) = r^2 \f$ on the annulus, whose derivative
   * vanishes on both boundaries
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   */
  template <bool parallel>
  void testImplicitGradientRegularization_impl(mgis::Context& ctx) {
    using namespace mfem_mgis;
    auto ofed = this->buildProjectionDiscretization(ctx);
    TFEL_TESTS_ASSERT(isValid(ofed));
    auto& fed = *ofed;
    constexpr auto l = real{0.4};
    auto fct = this->buildProjectionFunction(
        fed, [](const real x, const real) noexcept { return x * x; });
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
        computeImplicitGradientRegularization<parallel>(ctx, s, {*fct}, l);
    TFEL_TESTS_ASSERT(isValid(oresult));
    // the solution is r^2 + 4 l^2 + a I0(r / l) + b K0(r / l)
    const auto di = [](const real r) {
      return std::cyl_bessel_i(1., r / l) / l;
    };
    const auto dk = [](const real r) {
      return -std::cyl_bessel_k(1., r / l) / l;
    };
    const auto det = di(1) * dk(2) - di(2) * dk(1);
    const auto a = (4 * dk(1) - 2 * dk(2)) / det;
    const auto b = (2 * di(2) - 4 * di(1)) / det;
    auto solution = mfem::FunctionCoefficient([&](const mfem::Vector& x) {
      const auto r = x[0];
      return r * r + 4 * l * l + a * std::cyl_bessel_i(0., r / l) +
             b * std::cyl_bessel_k(0., r / l);
    });
    TFEL_TESTS_CHECK(oresult->result->ComputeL2Error(solution) < 1.5e-3);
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
  /*!
   * \brief build a finite element discretization of the rectangle
   * \f$ [r_0, r_0 + 1] \times [0, 1] \f$ of the \f$ (r, z) \f$ plane
   * \param[in, out] ctx: execution context
   * \param[in] t: type of the elements
   * \param[in] r0: smallest radius
   * \param[in] order: order of the finite elements
   * \param[in] d: number of components of the unknowns
   * \param[in] curved: boolean stating if the lines \f$ z = 0 \f$ and
   * \f$ z = 1 \f$ are replaced by parabolas, using elements of order 2
   */
  template <bool parallel = false>
  [[nodiscard]] static mfem_mgis::FiniteElementDiscretization buildRectangle(
      mgis::Context& ctx,
      const mfem::Element::Type t,
      const mfem_mgis::real r0,
      const int order,
      const mfem_mgis::size_type d,
      const bool curved = false) {
    using namespace mfem_mgis;
    auto mesh = mfem::Mesh::MakeCartesian2D(4, 3, t, true, 1., 1.);
    if (curved) {
      mesh.SetCurvature(2);
    }
    mesh.Transform([r0, curved](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y[0] += r0;
      if (curved) {
        y[1] += x[0] * (1 - x[0]) / 2;
      }
    });
    auto collection = std::make_shared<mfem::H1_FECollection>(order, 2);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      return FiniteElementDiscretization(
          ctx, std::make_shared<mfem::ParMesh>(MPI_COMM_WORLD, mesh),
          collection, d);
    }
#endif /* MFEM_USE_MPI */
    if constexpr (!parallel) {
      return FiniteElementDiscretization(
          ctx, std::make_shared<mfem::Mesh>(mesh), collection, d);
    }
  }  // end of buildRectangle
  /*!
   * \brief volume of the solid of revolution generated by a displaced mesh
   * \param[in] fespace: finite element space
   * \param[in] u: displacements
   */
  [[nodiscard]] static mfem_mgis::real computeVolume(
      mfem::FiniteElementSpace& fespace, const mfem::Vector& u) {
    auto displacements = mfem::GridFunction(&fespace);
    displacements = u;
    auto g = mfem::DenseMatrix{};
    auto x = mfem::Vector(2);
    auto v = mfem::Vector(2);
    auto volume = mfem_mgis::real{};
    for (int e = 0; e != fespace.GetNE(); ++e) {
      auto& tr = *(fespace.GetElementTransformation(e));
      const auto& ir = mfem::IntRules.Get(fespace.GetFE(e)->GetGeomType(), 12);
      for (int i = 0; i != ir.GetNPoints(); ++i) {
        const auto& ip = ir.IntPoint(i);
        tr.SetIntPoint(&ip);
        displacements.GetVectorGradient(tr, g);
        displacements.GetVectorValue(tr, ip, v);
        tr.Transform(ip, x);
        const auto jacobian = (1 + g(0, 0)) * (1 + g(1, 1)) - g(0, 1) * g(1, 0);
        volume += ip.weight * tr.Weight() * jacobian * 2 * M_PI * (x[0] + v[0]);
      }
    }
    return volume;
  }  // end of computeVolume
  /*!
   * \brief the work of a uniform pressure applied on the whole boundary of a
   * solid of revolution is the product of the pressure and of the variation of
   * its volume. This gives a reference for the nodal forces and, by finite
   * differences, for the load stiffness matrix of a deformed boundary. The
   * forms used by the prediction must give the same results
   */
  void testWorkOfThePressure() {
    using namespace mfem_mgis;
    constexpr auto p0 = real{2.5};
    constexpr auto h = real{1e-4};
    for (const auto t :
         {mfem::Element::QUADRILATERAL, mfem::Element::TRIANGLE}) {
      for (const auto order : {1, 2, 3}) {
        auto ctx = Context{};
        auto or_die = ctx.getThrowingFailureHandler();
        auto fed = buildRectangle(ctx, t, 0.5, order, 2);
        auto problem = NonLinearEvolutionProblem(
            ctx, fed, Hypothesis::AXISYMMETRICAL,
            Parameters{{"UseMultiMaterialNonLinearIntegrator", false}});
        auto& fespace = fed.getFiniteElementSpace<false>();
        const auto n = fespace.GetTrueVSize();
        auto u = mfem::Vector(n);
        auto d = mfem::Vector(n);
        for (int i = 0; i != n; ++i) {
          u[i] = 0.02 * std::sin(1.3 * (i + 1));
          d[i] = std::cos(0.7 * (i + 1));
        }
        auto boundary_conditions = std::vector<
            std::unique_ptr<UniformImposedPressureBoundaryCondition>>{};
        mfem::NonlinearForm form(&fespace);
        mfem::BilinearForm a(&fespace);
        mfem::LinearForm b(&fespace);
        for (const auto id : {1, 2, 3, 4}) {
          auto bc =
              mfem_mgis::make_unique<UniformImposedPressureBoundaryCondition>(
                  ctx, problem,
                  Parameters{{"Boundary", id},
                             {"LoadingEvolution",
                              std::function<real(const real)>{
                                  [](const real) noexcept { return p0; }}}}) |
              or_die;
          bc->setup(ctx, 0, 1) | or_die;
          bc->addNonlinearFormIntegrator(ctx, form, u) | or_die;
          bc->addLinearFormIntegrators(ctx, a, b, u, 0, 1) | or_die;
          boundary_conditions.push_back(std::move(bc));
        }
        auto r = mfem::Vector(n);
        form.Mult(u, r);
        for (int i = 0; i != n; ++i) {
          auto up = u;
          auto um = u;
          up[i] += h;
          um[i] -= h;
          const auto force =
              p0 * (computeVolume(fespace, up) - computeVolume(fespace, um)) /
              (2 * h);
          TFEL_TESTS_CHECK(std::abs(r[i] - force) < 1e-8);
        }
        auto up = u;
        auto um = u;
        up.Add(h, d);
        um.Add(-h, d);
        auto rp = mfem::Vector(n);
        auto rm = mfem::Vector(n);
        auto kd = mfem::Vector(n);
        form.Mult(up, rp);
        form.Mult(um, rm);
        form.GetGradient(u).Mult(d, kd);
        a.Assemble();
        a.Finalize();
        b.Assemble();
        auto kd2 = mfem::Vector(n);
        a.SpMat().Mult(d, kd2);
        for (int i = 0; i != n; ++i) {
          TFEL_TESTS_CHECK(std::abs(kd[i] - (rp[i] - rm[i]) / (2 * h)) < 1e-8);
          TFEL_TESTS_CHECK(std::abs(kd[i] - kd2[i]) < 1e-12);
          TFEL_TESTS_CHECK(std::abs(std::abs(r[i]) - std::abs(b[i])) < 1e-12);
        }
      }
    }
  }  // end of testWorkOfThePressure
  /*!
   * \brief with the small strain hypothesis, the pressure is applied on the
   * initial boundary: the resultant does not depend on the displacements
   */
  void testImposedPressureSmallStrain() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    auto fed = buildRectangle(ctx, mfem::Element::QUADRILATERAL, 1., 2, 2);
    auto problem = NonLinearEvolutionProblem(
        ctx, fed, Hypothesis::AXISYMMETRICAL,
        Parameters{{"UseMultiMaterialNonLinearIntegrator", false}});
    auto bc = mfem_mgis::make_unique<UniformImposedPressureBoundaryCondition>(
                  ctx, problem,
                  Parameters{{"Boundary", 2},
                             {"SmallStrainHypothesis", true},
                             {"LoadingEvolution",
                              std::function<real(const real)>{
                                  [](const real) noexcept { return 3.; }}}}) |
              or_die;
    auto& fespace = fed.getFiniteElementSpace<false>();
    mfem::NonlinearForm form(&fespace);
    auto u = mfem::Vector(fespace.GetTrueVSize());
    auto r = mfem::Vector(fespace.GetTrueVSize());
    u = 0.1;
    bc->setup(ctx, 0, 1) | or_die;
    bc->addNonlinearFormIntegrator(ctx, form, u) | or_die;
    form.Mult(u, r);
    TFEL_TESTS_CHECK(std::abs(r.Sum() - 12 * M_PI) < 1e-10);
  }  // end of testImposedPressureSmallStrain
  /*!
   * \brief one dimensional problems are axisymmetrical: the pressure applied
   * at a point is multiplied by the circumference of the circle described by
   * this point, and it is directed along the outward normal
   */
  void testOneDimensionalProblem() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    auto mesh = mfem::Mesh::MakeCartesian1D(4, 1.);
    mesh.Transform([](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y[0] += 1;
    });
    auto fed = FiniteElementDiscretization(
        ctx, std::make_shared<mfem::Mesh>(mesh),
        std::make_shared<mfem::H1_FECollection>(1, 1), 1);
    auto problem = NonLinearEvolutionProblem(
        ctx, fed, Hypothesis::AXISYMMETRICALGENERALISEDPLANESTRAIN,
        Parameters{{"UseMultiMaterialNonLinearIntegrator", false}});
    const auto generate = [&](const int id, const bool b) {
      return mfem_mgis::make_unique<UniformImposedPressureBoundaryCondition>(
          ctx, problem,
          Parameters{{"Boundary", id},
                     {"SmallStrainHypothesis", b},
                     {"LoadingEvolution",
                      std::function<real(const real)>{
                          [](const real) noexcept { return 1.; }}}});
    };
    for (const auto id : {1, 2}) {
      // the radius of the boundary is its identifier
      auto bc = generate(id, true) | or_die;
      mfem::NonlinearForm form(&(fed.getFiniteElementSpace<false>()));
      auto u = mfem::Vector(5);
      auto r = mfem::Vector(5);
      u = 0.;
      bc->setup(ctx, 0, 1) | or_die;
      bc->addNonlinearFormIntegrator(ctx, form, u) | or_die;
      form.Mult(u, r);
      TFEL_TESTS_CHECK(std::abs(r.Sum() - (id == 1 ? -2 * M_PI : 4 * M_PI)) <
                       1e-12);
    }
    // the axial component of the deformation gradient is not known
    TFEL_TESTS_CHECK(isInvalid(generate(2, false)));
  }  // end of testOneDimensionalProblem
  //! \brief the radius of the points of the mesh must be positive
  template <bool parallel>
  void testInvalidMesh_impl() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto fed =
        buildRectangle<parallel>(ctx, mfem::Element::QUADRILATERAL, -0.5, 1, 2);
    const auto p = Parameters{{"UseMultiMaterialNonLinearIntegrator", false}};
    TFEL_TESTS_CHECK_THROW(
        NonLinearEvolutionProblem(ctx, fed, Hypothesis::AXISYMMETRICAL, p),
        std::exception);
    // no such restriction for the other hypotheses
    auto problem =
        NonLinearEvolutionProblem(ctx, fed, Hypothesis::PLANESTRAIN, p);
    TFEL_TESTS_CHECK(problem.getHypothesis() == Hypothesis::PLANESTRAIN);
  }  // end of testInvalidMesh_impl
  void testInvalidMesh() {
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      this->testInvalidMesh_impl<true>();
      return;
    }
#endif /* MFEM_USE_MPI */
    this->testInvalidMesh_impl<false>();
  }  // end of testInvalidMesh
  /*!
   * \brief the functions projected together must be defined with the same
   * measure, their modelling hypotheses may differ otherwise
   */
  void testMixedHypotheses() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto mesh = mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL,
                                            true, 1., 1.);
    mesh.SetAttribute(1, 2);
    mesh.SetAttributes();
    auto fed = FiniteElementDiscretization(
        ctx, std::make_shared<mfem::Mesh>(mesh),
        std::make_shared<mfem::H1_FECollection>(1, 2), 1);
    const auto generate = [&fed](const size_type id,
                                 const std::optional<Hypothesis> h) {
      auto qspace = PartialQuadratureSpace(
          fed, MaterialIdentifier{.id = id},
          [](const mfem::FiniteElement& e,
             const mfem::ElementTransformation&) noexcept
              -> const mfem::IntegrationRule& {
            return mfem::IntRules.Get(e.GetGeomType(), 2);
          },
          h);
      return PartialQuadratureFunction::evaluate(
          qspace, [](const real, const real) noexcept { return 1.; });
    };
    auto s = LinearSolverFactory<false>::getFactory().generate(
        ctx, "CGSolver", fed.getFiniteElementSpace<false>(),
        {{"VerbosityLevel", 0}, {"MaximumNumberOfIterations", 100}});
    TFEL_TESTS_ASSERT(isValid(s));
    const auto f1 = generate(1, Hypothesis::PLANESTRAIN);
    const auto f2 = generate(1, Hypothesis::AXISYMMETRICAL);
    const auto f3 = generate(2, std::nullopt);
    TFEL_TESTS_CHECK(isValid(computeL2Projection<false>(ctx, s, {*f1, *f3})));
    TFEL_TESTS_CHECK(isInvalid(computeL2Projection<false>(ctx, s, {*f2, *f3})));
  }  // end of testMixedHypotheses
  /*!
   * \brief a boundary condition built from a finite element discretization
   * does not take the axisymmetrical modelling hypotheses into account: an
   * axisymmetrical problem refuses it, while a plane problem accepts it. A
   * boundary condition built from the problem inherits the hypothesis of the
   * problem and is accepted
   * \tparam parallel: boolean stating if the computation is parallel
   */
  template <bool parallel>
  void testDiscretizationBasedBoundaryConditions_impl() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    auto fed =
        buildRectangle<parallel>(ctx, mfem::Element::QUADRILATERAL, 1., 1, 2);
    auto axisymmetrical_problem = NonLinearEvolutionProblem(
        ctx, fed, Hypothesis::AXISYMMETRICAL,
        Parameters{{"UseMultiMaterialNonLinearIntegrator", false}});
    auto plane_problem = NonLinearEvolutionProblem(
        ctx, fed, Hypothesis::PLANESTRAIN,
        Parameters{{"UseMultiMaterialNonLinearIntegrator", false}});
    // the pressure boundary condition built from the discretization is
    // refused by the axisymmetrical problem
    auto pressure = std::make_unique<UniformImposedPressureBoundaryCondition>(
        fed, 1, [](const real) noexcept { return 1.; }, true);
    TFEL_TESTS_CHECK(
        !axisymmetrical_problem.addBoundaryCondition(ctx, std::move(pressure)));
    // it can be added to a plane problem
    auto plane_pressure =
        std::make_unique<UniformImposedPressureBoundaryCondition>(
            fed, 1, [](const real) noexcept { return 1.; }, true);
    TFEL_TESTS_CHECK(
        plane_problem.addBoundaryCondition(ctx, std::move(plane_pressure)));
    // the heat source boundary condition built from the discretization is
    // refused as well
    auto heat_source = std::make_unique<UniformHeatSourceBoundaryCondition>(
        fed, 1, [](const real) noexcept { return 1.; });
    TFEL_TESTS_CHECK(!axisymmetrical_problem.addBoundaryCondition(
        ctx, std::move(heat_source)));
    // a boundary condition built from the problem is accepted
    auto problem_pressure =
        mfem_mgis::make_unique<UniformImposedPressureBoundaryCondition>(
            ctx, axisymmetrical_problem,
            Parameters{{"Boundary", 1},
                       {"LoadingEvolution",
                        std::function<real(const real)>{
                            [](const real) noexcept { return 1.; }}}}) |
        or_die;
    TFEL_TESTS_CHECK(axisymmetrical_problem.addBoundaryCondition(
        ctx, std::move(problem_pressure)));
  }  // end of testDiscretizationBasedBoundaryConditions_impl
  void testDiscretizationBasedBoundaryConditions() {
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      this->testDiscretizationBasedBoundaryConditions_impl<true>();
      return;
    }
#endif /* MFEM_USE_MPI */
    this->testDiscretizationBasedBoundaryConditions_impl<false>();
  }  // end of testDiscretizationBasedBoundaryConditions
  /*!
   * \brief check the projections, by a resolution and element by element, of a
   * function which belongs to the finite element space. Its two components are
   * either uniform or proportional to the radius
   * \param[in] fed: finite element discretization
   * \param[in] l: location on which the function is defined
   * \param[in] uniform: boolean stating if the function is uniform. The rule is
   * then the one of the behaviour integrators, otherwise it integrates the
   * right hand side exactly
   */
  template <bool parallel>
  void checkProjection(mfem_mgis::FiniteElementDiscretization& fed,
                       const mfem_mgis::LocationIdentifier& l,
                       const bool uniform) {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto qspace = PartialQuadratureSpace(
        fed, l,
        [uniform](const mfem::FiniteElement& e,
                  const mfem::ElementTransformation& tr)
            -> const mfem::IntegrationRule& {
          const auto o = uniform ? 2 * tr.OrderGrad(&e)
                                 : e.GetOrder() + 2 * tr.Order() + tr.OrderW();
          return mfem::IntRules.Get(e.GetGeomType(), o);
        },
        Hypothesis::AXISYMMETRICAL);
    const auto component = PartialQuadratureFunction::evaluate(
        qspace, [uniform](const real x, const real) noexcept {
          return uniform ? real{1} : x;
        });
    TFEL_TESTS_ASSERT(component != nullptr);
    auto f = PartialQuadratureFunction(qspace, 2);
    const auto values = component->getValues();
    for (std::size_t i = 0; i != values.size(); ++i) {
      f.getValues()[2 * i] = values[i];
      f.getValues()[2 * i + 1] = -3 * values[i];
    }
    auto expected = mfem::VectorFunctionCoefficient(
        2, [uniform](const mfem::Vector& x, mfem::Vector& v) {
          v[0] = uniform ? real{1} : x[0];
          v[1] = -3 * v[0];
        });
    auto s = LinearSolverFactory<parallel>::getFactory().generate(
        ctx, "CGSolver", fed.template getFiniteElementSpace<parallel>(),
        {{"VerbosityLevel", 0},
         {"AbsoluteTolerance", 1e-14},
         {"RelativeTolerance", 1e-13},
         {"MaximumNumberOfIterations", 5000}});
    TFEL_TESTS_ASSERT(isValid(s));
    const auto oresult = computeL2Projection<parallel>(ctx, s, {f});
    TFEL_TESTS_ASSERT(isValid(oresult));
    TFEL_TESTS_CHECK(oresult->result->ComputeL2Error(expected) < 1e-10);
    // the projection element by element is performed on the submesh of the
    // location, if any
    const auto g =
        isValid(oresult->submesh)
            ? makeGridFunction<parallel>(ctx, {f}, *(oresult->submesh))
            : makeGridFunction<parallel>(ctx, {f});
    TFEL_TESTS_ASSERT(isValid(g));
    TFEL_TESTS_ASSERT(updateGridFunction<parallel>(ctx, *g, {f}));
    TFEL_TESTS_CHECK(g->ComputeL2Error(expected) < 1e-10);
  }  // end of checkProjection
  /*!
   * \brief the projections of a function of the finite element space are exact,
   * even next to the axis, on a curved mesh or on a boundary which touches the
   * axis
   */
  template <bool parallel>
  void testProjectionOfAnAffineFunction_impl() {
    using namespace mfem_mgis;
    auto ctx = Context{};
    const auto material = MaterialIdentifier{.id = 1};
    const auto boundary = BoundaryIdentifier{.id = 1};
    for (const auto t :
         {mfem::Element::QUADRILATERAL, mfem::Element::TRIANGLE}) {
      for (const auto order : {1, 2, 3}) {
        auto fed = buildRectangle<parallel>(ctx, t, 0., order, 1);
        for (const auto uniform : {true, false}) {
          this->template checkProjection<parallel>(fed, material, uniform);
          this->template checkProjection<parallel>(fed, boundary, uniform);
        }
      }
      auto fed = buildRectangle<parallel>(ctx, t, 0., 2, 1, true);
      this->template checkProjection<parallel>(fed, material, true);
      this->template checkProjection<parallel>(fed, material, false);
      this->template checkProjection<parallel>(fed, boundary, true);
    }
  }  // end of testProjectionOfAnAffineFunction_impl
  void testProjectionOfAnAffineFunction() {
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      this->testProjectionOfAnAffineFunction_impl<true>();
      return;
    }
#endif /* MFEM_USE_MPI */
    this->testProjectionOfAnAffineFunction_impl<false>();
  }  // end of testProjectionOfAnAffineFunction
  /*!
   * \brief the behaviour integrators generated under the axisymmetrical
   * hypothesis compute the circumferential strain: for a uniform radial
   * displacement u_r = 1 and u_z = 0, the strain is (0, 0, 1/r, 0) in the
   * (rr, zz, thta, rz) basis, where r is the radius of the integration point
   */
  void testBehaviourIntegrators() {
    using namespace mfem_mgis;
    using namespace mgis::behaviour;
    auto ctx = Context{};
    auto or_die = ctx.getThrowingFailureHandler();
    const auto ofed = this->buildDiscretization(ctx);
    TFEL_TESTS_ASSERT(isValid(ofed));
    const auto& fed = *ofed;
    // axisymmetrical behaviour
    const auto b = load(parameters.library, "IsotropicLinearElasticity",
                        Hypothesis::AXISYMMETRICAL);
    IsotropicAxisymmetricalStandardSmallStrainMechanicsBehaviourIntegrator bi(
        fed, 1, std::make_unique<Behaviour>(b));
    mgis::behaviour::setMaterialProperty(ctx, bi.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, bi.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, bi.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, bi.s1, "Temperature",
                                              293.15) |
        or_die;
    TFEL_TESTS_ASSERT(bi.setup(ctx, 0.0, 1.0));
    bi.setTimeIncrement(1.0);
    auto& mat = *bi.getMaterial(ctx);
    const auto& fes = fed.getFiniteElementSpace<false>();
    const auto ne = static_cast<size_type>(fes.GetNE());
    const auto gsize = static_cast<size_type>(mat.s1.gradients_stride);
    TFEL_TESTS_ASSERT(gsize == 4u);
    for (size_type i = 0; i != ne; ++i) {
      const auto& e = *(fes.GetFE(static_cast<int>(i)));
      auto& tr = *(fes.GetElementTransformation(static_cast<int>(i)));
      auto vdofs = mfem::Array<int>{};
      fes.GetElementVDofs(static_cast<int>(i), vdofs);
      // u_r = 1, u_z = 0: the dofs of an element are ordered component by
      // component
      auto u = mfem::Vector(vdofs.Size());
      const auto nnodes = e.GetDof();
      for (int k = 0; k != u.Size(); ++k) {
        u[k] = (k < nnodes) ? 1.0 : 0.0;
      }
      TFEL_TESTS_CHECK(bi.integrate(
          e, tr, u, IntegrationType::INTEGRATION_TANGENT_OPERATOR));
      // the strain is (0, 0, 1/r, 0) in the (rr, zz, thta, rz) basis
      const auto& ir = bi.getIntegrationRule(e, tr);
      const auto eoffset =
          bi.getPartialQuadratureSpace().getOffset(tr.ElementNo);
      for (int j = 0; j != ir.GetNPoints(); ++j) {
        const auto& ip = ir.IntPoint(j);
        tr.SetIntPoint(&ip);
        const auto r = getRadius(tr, ip);
        const auto& g = mat.s1.gradients.subspan((eoffset + j) * gsize, gsize);
        TFEL_TESTS_CHECK(std::abs(g[0]) < 1e-12);            // eps_rr
        TFEL_TESTS_CHECK(std::abs(g[1]) < 1e-12);            // eps_zz
        TFEL_TESTS_CHECK(std::abs(g[2] - 1.0 / r) < 1e-12);  // eps_thta
        TFEL_TESTS_CHECK(std::abs(g[3]) < 1e-12);            // eps_rz
      }
    }
  }  // end of testBehaviourIntegrators
};  // end of struct AxisymmetricalCalculationsTest

TFEL_TESTS_GENERATE_PROXY(AxisymmetricalCalculationsTest,
                          "AxisymmetricalCalculationsTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&parameters.library, "-l", "--library", "Material library.");
  args.AddOption(&parameters.parallel, "-p", "--parallel",
                 "choose between serial (-p 0) and parallel (-p 1)");
  args.Parse();
  if ((!args.Good()) || (parameters.library == nullptr)) {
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