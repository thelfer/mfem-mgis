/*!
 * \file   tests/mechanics/ImposedPressureFiniteStrainTest.cxx
 * \brief  Tests of the finite strain formulation of the
 * `UniformImposedPressureBoundaryCondition` class (issue 606)
 *
 * Four checks are performed:
 *
 * - a unit cube made of a Saint-Venant Kirchhoff elastic material is loaded
 *   by a follower pressure applied on the face x = 1, the lateral
 *   displacements being imposed. The exact solution is the homogeneous
 *   deformation u_x = - x alpha, where alpha solves
 *   (lambda + 2 mu) (1 - alpha) (alpha - alpha^2/2) = p, which is compared
 *   to the computed solution;
 *
 * - the nodal forces induced by the pressure on the loaded face are compared
 *   to the nodal forces induced by the small strain formulation of the
 *   boundary condition: for the homogeneous deformation u = (0.1 x, 0.2 y,
 *   0.3 z), the area of the deformed face x = 1 is 1.2 * 1.3 times its
 *   initial area, so the nodal forces induced by the follower pressure must
 *   be 1.56 times the nodal forces induced by the small strain pressure;
 *
 * - the jacobian of the residual induced by the pressure is compared to its
 *   finite difference approximation, as suggested in the bibliography, see
 *   bibliography/finite-strain-pressure-bc-initial-config.md;
 *
 * - the finite strain formulation is rejected when the modelling hypothesis
 *   is plane stress, since the out-of-plane component of the deformation
 *   gradient is not known, whereas it is accepted when the small strain
 *   hypothesis is imposed. The parameters of the boundary condition are
 *   validated: unknown parameters are rejected.
 *
 * \author Thomas Helfer
 * \date   28/12/2026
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
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief pressure applied at the end of the time step
constexpr mfem_mgis::real pressure = 150e6;

//! \brief integration type used to bring the behaviour up to date
constexpr mfem_mgis::IntegrationType integration_type =
    mfem_mgis::IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR;

//! \brief test parameters, filled by main
mfem_mgis::unit_tests::TestParameters test_parameters;

/*!
 * \brief build a tridimensional problem loaded by a constant pressure
 * applied on the face 3 of the unit cube
 *
 * A null material is associated with the problem, so that the residual is
 * only made of the pressure contribution.
 *
 * \param[in, out] ctx: execution context
 * \param[in] small_strain: if true, the small strain formulation of the
 * pressure boundary condition is used
 * \return the problem, empty on failure
 */
static std::optional<mfem_mgis::NonLinearEvolutionProblem> buildPressureProblem(
    mgis::Context& ctx, const bool small_strain) {
  constexpr const auto dim = mfem_mgis::size_type{3};
  auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
      ctx,
      mfem_mgis::Parameters{
          {"MeshFileName", test_parameters.mesh_file},
          {"FiniteElementFamily", "H1"},
          {"FiniteElementOrder", test_parameters.order},
          {"UnknownsSize", dim},
          {"NumberOfUniformRefinements", 0},
          {"Hypothesis", "Tridimensional"},
          {"Parallel", bool(test_parameters.parallel)}});
  if (isInvalid(problem)) {
    return {};
  }
  auto& p = *problem;
  // a null material is associated with the problem: the internal forces and
  // the stiffness matrix vanish, so that the residual and the jacobian are
  // only made of the pressure contribution
  if (!p.addBehaviourIntegrator(ctx, "Mechanics", 1, test_parameters.library,
                                "IsotropicLinearElasticity")) {
    return {};
  }
  auto material = p.getMaterial(ctx, 1, 0);
  if (isInvalid(material)) {
    return {};
  }
  for (auto* const s : {&material->s0, &material->s1}) {
    if (!mgis::behaviour::setMaterialProperty(ctx, *s,
                                              "FirstLameCoefficient", 0.0)) {
      return {};
    }
    if (!mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus",
                                              0.0)) {
      return {};
    }
  }
  auto bc_parameters = mfem_mgis::Parameters{
      {"Boundary", 3},
      {"LoadingEvolution",
       std::function<mfem_mgis::real(const mfem_mgis::real)>(
           [](const mfem_mgis::real) noexcept { return pressure; })}};
  if (small_strain) {
    bc_parameters.replaceOrInsert("SmallStrainHypothesis", true);
  }
  auto bc = mfem_mgis::make_unique<
      mfem_mgis::UniformImposedPressureBoundaryCondition>(ctx, p,
                                                          bc_parameters);
  if (isInvalid(bc)) {
    return {};
  }
  if (!p.addBoundaryCondition(ctx, std::move(bc))) {
    return {};
  }
  // the pressure of the nonlinear form integrator is set by the setup method
  // of the boundary condition
  auto& bcs = p.getBoundaryConditions();
  if (bcs.empty() || !bcs.back()->setup(ctx, 0, 1)) {
    return {};
  }
  return {std::move(p)};
}

struct ImposedPressureFiniteStrainTest final
    : public tfel::tests::TestCase {
  ImposedPressureFiniteStrainTest()
      : tfel::tests::TestCase("MFEMMGIS",
                              "ImposedPressureFiniteStrainTest") {
  }  // end of ImposedPressureFiniteStrainTest
  tfel::tests::TestResult execute() override {
    using namespace mfem_mgis;
    auto ctx = Context{};
    this->checkAnalyticalSolution(ctx);
    if (test_parameters.parallel == 0) {
      // the traction and the jacobian checks are performed in serial
      this->checkFollowerTractionAndTangent(ctx);
      // the plane stress guard and the parameter validation checks are
      // performed in serial
      this->checkGuards(ctx);
    }
    Profiler::OutputManager::printTimeTable(ctx);
    return this->result;
  }  // end of execute

 private:
  /*!
   * \brief check the homogeneous solution of the uniaxial strain problem
   *
   * A unit cube made of a Saint-Venant Kirchhoff elastic material is clamped
   * on the face x = 0, the lateral displacements are imposed on the lateral
   * faces and a follower pressure is applied on the face x = 1. The exact
   * solution is the homogeneous deformation u = (-alpha x, 0, 0), where
   * alpha solves (lambda + 2 mu) (1 - alpha) (alpha - alpha^2/2) = p.
   * \param[in, out] ctx: execution context
   */
  void checkAnalyticalSolution(mgis::Context& ctx);
  /*!
   * \brief check the traction induced by the pressure and the consistency of
   * the associated jacobian matrix
   * \param[in, out] ctx: execution context
   */
  void checkFollowerTractionAndTangent(mgis::Context& ctx);
  /*!
   * \brief check that the finite strain formulation of the pressure boundary
   * condition is rejected under the plane stress hypothesis, whereas it is
   * accepted when the small strain hypothesis is imposed, and that the
   * parameters of the boundary condition are validated
   * \param[in, out] ctx: execution context
   */
  void checkGuards(mgis::Context& ctx);
};  // end of struct ImposedPressureFiniteStrainTest

void ImposedPressureFiniteStrainTest::checkAnalyticalSolution(
    mgis::Context& ctx) {
  using namespace mfem_mgis;
  constexpr const auto dim = size_type{3};
  auto oproblem = construct<NonLinearEvolutionProblem>(
      ctx,
      Parameters{
          {"MeshFileName", test_parameters.mesh_file},
          {"FiniteElementFamily", "H1"},
          {"FiniteElementOrder", test_parameters.order},
          {"UnknownsSize", dim},
          {"NumberOfUniformRefinements", 0},
          {"Hypothesis", "Tridimensional"},
          {"Parallel", bool(test_parameters.parallel)}});
  TFEL_TESTS_ASSERT(isValid(oproblem));
  auto& problem = *oproblem;
  // Saint-Venant Kirchhoff elastic material: this test must be run with a
  // Saint-Venant Kirchhoff behaviour, see tests/CMakeLists.txt
  TFEL_TESTS_ASSERT(isValid(problem.addBehaviourIntegrator(
      ctx, "Mechanics", 1, test_parameters.library,
      test_parameters.behaviour)));
  auto material = problem.getMaterial(ctx, 1, 0);
  TFEL_TESTS_ASSERT(isValid(material));
  const real young = 200e9;
  const real nu = 0.3;
  for (auto* const s : {&material->s0, &material->s1}) {
    TFEL_TESTS_CHECK(mgis::behaviour::setExternalStateVariable(ctx, *s,
                                                               "Temperature",
                                                               293.15));
    TFEL_TESTS_CHECK(mgis::behaviour::setMaterialProperty(ctx, *s,
                                                          "YoungModulus",
                                                          young));
    TFEL_TESTS_CHECK(mgis::behaviour::setMaterialProperty(ctx, *s,
                                                          "PoissonRatio", nu));
  }
  // boundary conditions: the face x = 0 is clamped, the lateral displacements
  // are imposed on the lateral faces and the face x = 1 is loaded by a
  // pressure. The pressure boundary condition is built from parameters, so
  // that the finite strain formulation is used (SmallStrainHypothesis is
  // false by default)
  TFEL_TESTS_ASSERT(problem.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", 5}, {"Component", 0}}));
  for (const auto b : {1, 4}) {
    TFEL_TESTS_ASSERT(problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", b}, {"Component", 1}}));
  }
  for (const auto b : {2, 6}) {
    TFEL_TESTS_ASSERT(problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", b}, {"Component", 2}}));
  }
  TFEL_TESTS_ASSERT(problem.addBoundaryCondition(
      ctx, "UniformImposedPressure",
      Parameters{
          {"Boundary", 3},
          {"LoadingEvolution",
           std::function<real(const real)>([](const real t) noexcept {
             return pressure * t;
           })}}));
  // the prediction step exercises the linear and bilinear form integrators
  // built for the prediction system
  constexpr auto prediction_strategy =
      PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION;
  problem.setPredictionPolicy({.strategy = prediction_strategy});
  // the load stiffness matrix is not symmetric, hence an unsymmetric linear
  // solver is required
  auto ls_parameters = test_parameters;
  ls_parameters.linearsolver = 1;  // GMRESSolver
  unit_tests::setLinearSolver(may_abort, ctx, problem, ls_parameters);
  TFEL_TESTS_ASSERT(problem.setSolverParameters(
      ctx, {{"VerbosityLevel", 0},
            {"RelativeTolerance", 1e-12},
            {"AbsoluteTolerance", 0.},
            {"MaximumNumberOfIterations", 20}}));
  // resolution
  auto r = problem.solve(ctx, real{0}, real{1});
  TFEL_TESTS_ASSERT(r.status);
  // the exact solution is the homogeneous deformation u = (-alpha x, 0, 0),
  // where alpha solves the equilibrium of the loaded face: the traction
  // induced by the pressure, pulled back to the initial configuration with
  // Nanson's formula, is -p J F^{-T} N = -p e_x for this deformation mode,
  // while the first Piola-Kirchhoff stress reads
  // P = (1 - alpha) (lambda + 2 mu) (alpha^2/2 - alpha) e_x, so that
  // (lambda + 2 mu) (1 - alpha) (alpha - alpha^2/2) = p
  const real lambda = young * nu / ((1 + nu) * (1 - 2 * nu));
  const real mu = young / (2 * (1 + nu));
  const auto lambda_plus_2mu = lambda + 2 * mu;
  const auto equilibrium = [&lambda_plus_2mu](const real alpha) noexcept {
    return lambda_plus_2mu * (1 - alpha) * (alpha - alpha * alpha / 2) -
           pressure;
  };
  const auto equilibrium_derivative = [&lambda_plus_2mu](const real alpha)
      noexcept {
        return lambda_plus_2mu *
               ((1 - alpha) * (1 - alpha) - alpha + alpha * alpha / 2);
      };
  // the equation is solved by the Newton method, starting from the small
  // strain solution
  auto alpha = pressure / lambda_plus_2mu;
  for (int i = 0; i != 20; ++i) {
    const auto step = equilibrium(alpha) / equilibrium_derivative(alpha);
    alpha -= step;
    if (std::abs(step) < 1e-15 * alpha) {
      break;
    }
  }
  // check the x-displacement of the nodes of the loaded face
  auto fed = problem.getFiniteElementDiscretization();
  const auto& u1 = problem.getUnknowns(ets);
  auto check_loaded_face = [&]<bool parallel>() {
    auto& mesh = fed.template getMesh<parallel>();
    auto& fespace = fed.template getFiniteElementSpace<parallel>();
    auto local_success = true;
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if (mesh.GetBdrAttribute(i) != 3) {
        continue;
      }
      auto vdofs = mfem::Array<int>{};
      fespace.GetBdrElementVDofs(i, vdofs);
      const auto nnodes = static_cast<size_type>(vdofs.Size()) / dim;
      for (size_type k = 0; k != nnodes; ++k) {
        // the degrees of freedom are ordered by nodes: the x-displacement of
        // the node k is the first degree of freedom of the boundary element
        if (std::abs(u1[vdofs[k]] + alpha) > 1e-9) {
          local_success = false;
        }
      }
    }
    return local_success;
  };
  auto success = true;
#ifdef MFEM_USE_MPI
  if (test_parameters.parallel != 0) {
    success = check_loaded_face.operator()<true>();
    success = isTrueOnAllProcesses(fed, success);
  } else
#endif /* MFEM_USE_MPI */
    success = check_loaded_face.operator()<false>();
  TFEL_TESTS_CHECK(success);
}

void ImposedPressureFiniteStrainTest::checkFollowerTractionAndTangent(
    mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto of = buildPressureProblem(ctx, false);
  auto os = buildPressureProblem(ctx, true);
  TFEL_TESTS_ASSERT(isValid(of));
  TFEL_TESTS_ASSERT(isValid(os));
  auto& pf = *of;
  auto& ps = *os;
  auto& impl_f = pf.getImplementation<false>();
  auto& impl_s = ps.getImplementation<false>();
  auto& mesh = impl_f.getMesh();
  auto& fespace =
      impl_f.getFiniteElementDiscretization().getFiniteElementSpace<false>();
  auto& nodes = *mesh.GetNodes();
  auto& nodes_space = *nodes.FESpace();
  const auto nnodes = static_cast<size_type>(nodes.Size()) / 3;
  // the coordinates of the nodes are stored according to the ordering of the
  // node space, whereas the unknowns are stored according to the ordering of
  // the unknown space
  const auto node_coord = [&nodes, &nodes_space, &nnodes](const size_type n,
                                                          const size_type c) {
    return (nodes_space.GetOrdering() == mfem::Ordering::byVDIM)
               ? nodes[c + 3 * n]
               : nodes[c * nnodes + n];
  };
  const auto set_unknown = [&fespace, &nnodes](auto& u, const size_type n,
                                               const size_type c,
                                               const real v) {
    if (fespace.GetOrdering() == mfem::Ordering::byVDIM) {
      u[c + 3 * n] = v;
    } else {
      u[c * nnodes + n] = v;
    }
  };
  // impose a field to the unknowns
  const auto set_field = [&node_coord, &set_unknown, nnodes](
                             auto& u, const auto& fx, const auto& fy,
                             const auto& fz) {
    for (size_type n = 0; n != nnodes; ++n) {
      const auto x = node_coord(n, 0);
      const auto y = node_coord(n, 1);
      const auto z = node_coord(n, 2);
      set_unknown(u, n, 0, fx(x, y, z));
      set_unknown(u, n, 1, fy(x, y, z));
      set_unknown(u, n, 2, fz(x, y, z));
    }
  };
  auto& u_f = pf.getUnknowns(ets);
  auto& u_s = ps.getUnknowns(ets);
  // the homogeneous deformation u = (0.1 x, 0.2 y, 0.3 z) stretches the area
  // of the deformed face x = 1 by a factor 1.2 * 1.3
  set_field(u_f, [](const auto x, const auto, const auto) { return 0.1 * x; },
            [](const auto, const auto y, const auto) { return 0.2 * y; },
            [](const auto, const auto, const auto z) { return 0.3 * z; });
  u_s = u_f;
  // collect the degrees of freedom of the loaded face
  auto face_dofs = mfem::Array<int>{};
  for (int i = 0; i != mesh.GetNBE(); ++i) {
    if (mesh.GetBdrAttribute(i) != 3) {
      continue;
    }
    auto vdofs = mfem::Array<int>{};
    fespace.GetBdrElementVDofs(i, vdofs);
    for (const auto d : vdofs) {
      face_dofs.Append(d);
    }
  }
  // compare the nodal forces induced by the two formulations: the behaviour
  // must be integrated so that the internal forces and the stiffness matrix
  // are up to date
  TFEL_TESTS_ASSERT(pf.integrate(u_f, integration_type, {}));
  TFEL_TESTS_ASSERT(ps.integrate(u_s, integration_type, {}));
  auto R_f = mfem::Vector(u_f.Size());
  auto R_s = mfem::Vector(u_s.Size());
  impl_f.Mult(u_f, R_f);
  impl_s.Mult(u_s, R_s);
  constexpr auto area_ratio = 1.2 * 1.3;
  for (int i = 0; i != face_dofs.Size(); ++i) {
    const auto d = face_dofs[i];
    const auto expected = area_ratio * R_s[d];
    // some components are null up to the round-off errors, hence the forces are
    // compared to the largest one
    TFEL_TESTS_CHECK(std::abs(R_f[d] - expected) <= 1e-12 * R_f.Normlinf());
  }
  // check that the jacobian of the residual is the derivative of the residual
  // by finite differences, see
  // bibliography/finite-strain-pressure-bc-initial-config.md
  const auto fd_x = [](const auto x, const auto y, const auto) {
    return 0.05 * x * y;
  };
  const auto fd_y = [](const auto, const auto y, const auto z) {
    return -0.03 * y * z;
  };
  const auto fd_z = [](const auto z, const auto, const auto) {
    return 0.02 * z;
  };
  set_field(u_f, fd_x, fd_y, fd_z);
  TFEL_TESTS_ASSERT(pf.integrate(u_f, integration_type, {}));
  auto& u = u_f;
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
  impl_f.Mult(up, R_up);
  impl_f.Mult(um, R_um);
  auto fd = mfem::Vector(u.Size());
  auto Gd = mfem::Vector(u.Size());
  impl_f.GetGradient(u).Mult(delta, Gd);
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
}  // end of checkFollowerTractionAndTangent

void ImposedPressureFiniteStrainTest::checkGuards(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  auto fed = construct<FiniteElementDiscretization>(
      ctx, std::make_shared<Mesh<false>>(std::move(mesh)),
      Parameters{{"FiniteElementFamily", "H1"},
                 {"FiniteElementOrder", 1},
                 {"UnknownsSize", 2}});
  TFEL_TESTS_ASSERT(isValid(fed));
  auto problem = construct<NonLinearEvolutionProblem>(
      ctx, *fed, Parameters{{"Hypothesis", "PlaneStress"}});
  TFEL_TESTS_ASSERT(isValid(problem));
  const auto loading = std::function<real(const real)>(
      [](const real) noexcept { return pressure; });
  // the finite strain formulation is rejected under the plane stress
  // hypothesis, since the out-of-plane component of the deformation gradient
  // is not known...
  auto ctx2 = Context{};
  auto bc = construct<UniformImposedPressureBoundaryCondition>(
      ctx2, *problem,
      Parameters{{"Boundary", 1}, {"LoadingEvolution", loading}});
  TFEL_TESTS_CHECK(isInvalid(bc));
  TFEL_TESTS_CHECK(ctx2.getRawErrorMessage().find("plane stress") !=
                   std::string::npos);
  // ...unless the small strain hypothesis is imposed
  auto ctx3 = Context{};
  auto bc2 = construct<UniformImposedPressureBoundaryCondition>(
      ctx3, *problem,
      Parameters{{"Boundary", 1},
                 {"LoadingEvolution", loading},
                 {"SmallStrainHypothesis", true}});
  TFEL_TESTS_CHECK(isValid(bc2));
  // unknown parameters are rejected by the validator
  auto ctx4 = Context{};
  auto bc3 = construct<UniformImposedPressureBoundaryCondition>(
      ctx4, *problem,
      Parameters{{"Boundary", 1},
                 {"LoadingEvolution", loading},
                 {"UnknownParameter", 42}});
  TFEL_TESTS_CHECK(isInvalid(bc3));
  TFEL_TESTS_CHECK(ctx4.getRawErrorMessage().find(
                       "invalid parameter 'UnknownParameter'") !=
                   std::string::npos);
}  // end of checkGuards

TFEL_TESTS_GENERATE_PROXY(ImposedPressureFiniteStrainTest,
                          "ImposedPressureFiniteStrainTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  //
  mfem_mgis::unit_tests::parseCommandLineOptions(test_parameters, argc,
                                                 argv);
  //
  auto& m = tfel::tests::TestManager::getTestManager();
#ifdef MFEM_USE_MPI
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    m.addTestOutput(std::cout);
    m.addXMLTestOutput("ImposedPressureFiniteStrainTest.xml");
  }
#else
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("ImposedPressureFiniteStrainTest.xml");
#endif /* MFEM_USE_MPI */
  //
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main