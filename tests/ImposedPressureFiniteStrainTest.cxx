/*!
 * \file   tests/ImposedPressureFiniteStrainTest.cxx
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
 *   hypothesis is imposed.
 *
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#ifdef DO_USE_MPI
#include <mpi.h>
#endif
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/IntegrationType.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "UnitTestingUtilities.hxx"

//! \brief pressure applied at the end of the time step
constexpr mfem_mgis::real pressure = 150e6;

//! \brief integration type used to bring the behaviour up to date
constexpr mfem_mgis::IntegrationType integration_type =
    mfem_mgis::IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR;

/*!
 * \brief build a tridimensional problem loaded by a constant pressure
 * applied on the face 3 of the unit cube
 *
 * A null material is associated with the problem, so that the residual is
 * only made of the pressure contribution.
 *
 * \param[in, out] ctx: execution context
 * \param[in] parameters: test parameters
 * \param[in] small_strain: if true, the small strain formulation of the
 * pressure boundary condition is used
 * \return the problem, empty on failure
 */
static std::optional<mfem_mgis::NonLinearEvolutionProblem> buildPressureProblem(
    mgis::Context& ctx,
    const mfem_mgis::unit_tests::TestParameters& parameters,
    const bool small_strain) {
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{3};
  auto problem =
      mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
          ctx,
          mfem_mgis::Parameters{
              {"MeshFileName", parameters.mesh_file},
              {"FiniteElementFamily", "H1"},
              {"FiniteElementOrder", parameters.order},
              {"UnknownsSize", dim},
              {"NumberOfUniformRefinements", 0},
              {"Hypothesis", "Tridimensional"},
              {"Parallel", bool(parameters.parallel)}}) |
      or_die;
  // a null material is associated with the problem: the internal forces and
  // the stiffness matrix vanish, so that the residual and the jacobian are
  // only made of the pressure contribution
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                 "IsotropicLinearElasticity") |
      or_die;
  auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                       0.0) |
      or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", 0.0) |
      or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                       0.0) |
      or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", 0.0) |
      or_die;
  auto bc_parameters = mfem_mgis::Parameters{
      {"Boundary", 3},
      {"LoadingEvolution",
       std::function<mfem_mgis::real(const mfem_mgis::real)>(
           [](const mfem_mgis::real) noexcept { return pressure; })}};
  if (small_strain) {
    bc_parameters.replaceOrInsert("SmallStrainHypothesis", true);
  }
  auto bc = mfem_mgis::make_unique<
      mfem_mgis::UniformImposedPressureBoundaryCondition>(ctx, problem,
                                                          bc_parameters) |
            or_die;
  problem.addBoundaryCondition(ctx, std::move(bc)) | or_die;
  // the pressure of the nonlinear form integrator is set by the setup method
  // of the boundary condition
  auto& bcs = problem.getBoundaryConditions();
  if ((bcs.empty()) || (!bcs.back()->setup(ctx, 0, 1))) {
    return {};
  }
  return {std::move(problem)};
}

/*!
 * \brief check the homogeneous solution of the uniaxial strain problem
 *
 * A unit cube made of a Saint-Venant Kirchhoff elastic material is clamped on
 * the face x = 0, the lateral displacements are imposed on the lateral faces
 * and a follower pressure is applied on the face x = 1. The exact solution
 * is the homogeneous deformation u = (-alpha x, 0, 0), where alpha solves
 * (lambda + 2 mu) (1 - alpha) (alpha - alpha^2/2) = p.
 *
 * \param[in, out] ctx: execution context
 * \param[in] parameters: test parameters
 * \return true on success
 */
static bool testAnalyticalSolution(mgis::Context& ctx,
                                   const mfem_mgis::unit_tests::TestParameters&
                                       parameters) {
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{3};
  auto problem =
      mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
          ctx,
          mfem_mgis::Parameters{
              {"MeshFileName", parameters.mesh_file},
              {"FiniteElementFamily", "H1"},
              {"FiniteElementOrder", parameters.order},
              {"UnknownsSize", dim},
              {"NumberOfUniformRefinements", 0},
              {"Hypothesis", "Tridimensional"},
              {"Parallel", bool(parameters.parallel)}}) |
      or_die;
  // Saint-Venant Kirchhoff elastic material: this test must be run with a
  // Saint-Venant Kirchhoff behaviour, see tests/CMakeLists.txt
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                 parameters.behaviour) |
      or_die;
  auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
  mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                            293.15) |
      or_die;
  mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                            293.15) |
      or_die;
  const mfem_mgis::real young = 200e9;
  const mfem_mgis::real nu = 0.3;
  mgis::behaviour::setMaterialProperty(ctx, m1.s0, "YoungModulus", young) |
      or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s0, "PoissonRatio", nu) |
      or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s1, "YoungModulus", young) |
      or_die;
  mgis::behaviour::setMaterialProperty(ctx, m1.s1, "PoissonRatio", nu) |
      or_die;
  // boundary conditions: the face x = 0 is clamped, the lateral displacements
  // are imposed on the lateral faces and the face x = 1 is loaded by a
  // pressure. The pressure boundary condition is built from parameters, so
  // that the finite strain formulation is used (SmallStrainHypothesis is
  // false by default)
  problem.addUniformDirichletBoundaryCondition(
      ctx, {{"Boundary", 5}, {"Component", 0}}) |
      or_die;
  for (const auto b : {1, 4}) {
    problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", b}, {"Component", 1}}) |
        or_die;
  }
  for (const auto b : {2, 6}) {
    problem.addUniformDirichletBoundaryCondition(
        ctx, {{"Boundary", b}, {"Component", 2}}) |
        or_die;
  }
  problem.addBoundaryCondition(
      ctx, "UniformImposedPressure",
      mfem_mgis::Parameters{
          {"Boundary", 3},
          {"LoadingEvolution",
           std::function<mfem_mgis::real(const mfem_mgis::real)>(
               [](const mfem_mgis::real t) noexcept {
                 return pressure * t;
               })}}) |
      or_die;
  // the prediction step exercises the linear and bilinear form integrators
  // built for the prediction system
  constexpr auto prediction_strategy =
      mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION;
  problem.setPredictionPolicy({.strategy = prediction_strategy});
  // the load stiffness matrix is not symmetric, hence an unsymmetric linear
  // solver is required
  auto ls_parameters = parameters;
  ls_parameters.linearsolver = 1;  // GMRESSolver
  mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                         ls_parameters);
  problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                    {"RelativeTolerance", 1e-12},
                                    {"AbsoluteTolerance", 0.},
                                    {"MaximumNumberOfIterations", 20}}) |
      or_die;
  // resolution
  problem.solve(ctx, 0, 1) | or_die;
  // the exact solution is the homogeneous deformation u = (-alpha x, 0, 0),
  // where alpha solves the equilibrium of the loaded face: the traction
  // induced by the pressure, pulled back to the initial configuration with
  // Nanson's formula, is -p J F^{-T} N = -p e_x for this deformation mode,
  // while the first Piola-Kirchhoff stress reads
  // P = (1 - alpha) (lambda + 2 mu) (alpha^2/2 - alpha) e_x, so that
  // (lambda + 2 mu) (1 - alpha) (alpha - alpha^2/2) = p
  const mfem_mgis::real lambda = young * nu / ((1 + nu) * (1 - 2 * nu));
  const mfem_mgis::real mu = young / (2 * (1 + nu));
  const auto lambda_plus_2mu = lambda + 2 * mu;
  const auto equilibrium =
      [&lambda_plus_2mu](const mfem_mgis::real alpha) noexcept {
        return lambda_plus_2mu * (1 - alpha) * (alpha - alpha * alpha / 2) -
               pressure;
      };
  const auto equilibrium_derivative =
      [&lambda_plus_2mu](const mfem_mgis::real alpha) noexcept {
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
  const auto& u1 = problem.getUnknowns(mfem_mgis::ets);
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
      const auto nnodes = static_cast<mfem_mgis::size_type>(vdofs.Size()) / dim;
      for (mfem_mgis::size_type k = 0; k != nnodes; ++k) {
        // the degrees of freedom are ordered by nodes: the x-displacement of
        // the node k is the first degree of freedom of the boundary element
        const auto e = std::abs(u1[vdofs[k]] + alpha);
        if (e > 1e-9) {
          mfem_mgis::getErrorStream()
              << "invalid x-displacement on the loaded face: " << u1[vdofs[k]]
              << " (expected " << -alpha << ")\n";
          local_success = false;
        }
      }
    }
    return local_success;
  };
  auto success = true;
#ifdef MFEM_USE_MPI
  if (parameters.parallel) {
    success = check_loaded_face.operator()<true>();
    success = mfem_mgis::isTrueOnAllProcesses(fed, success);
  } else
#endif /* MFEM_USE_MPI */
    success = check_loaded_face.operator()<false>();
  return success;
}

/*!
 * \brief check the traction induced by the pressure and the consistency of
 * the associated jacobian matrix
 *
 * The homogeneous deformation u = (0.1 x, 0.2 y, 0.3 z) is imposed to the
 * unknowns of two problems: one is loaded by the follower pressure, the other
 * one by the small strain pressure. The area of the deformed face x = 1 is
 * 1.2 * 1.3 times its initial area, hence the nodal forces induced by the
 * follower pressure must be 1.56 times the nodal forces induced by the small
 * strain pressure. The jacobian of the residual induced by the follower
 * pressure is finally compared to its finite difference approximation.
 *
 * \param[in, out] ctx: execution context
 * \param[in] parameters: test parameters
 * \return true on success
 */
static bool testFollowerTractionAndTangent(
    mgis::Context& ctx,
    const mfem_mgis::unit_tests::TestParameters& parameters) {
  auto of = buildPressureProblem(ctx, parameters, false);
  auto os = buildPressureProblem(ctx, parameters, true);
  if ((isInvalid(of)) || (isInvalid(os))) {
    return false;
  }
  auto& pf = *of;
  auto& ps = *os;
  auto& impl_f = pf.getImplementation<false>();
  auto& impl_s = ps.getImplementation<false>();
  auto& mesh = impl_f.getMesh();
  auto& fespace =
      impl_f.getFiniteElementDiscretization().getFiniteElementSpace<false>();
  auto& nodes = *mesh.GetNodes();
  auto& nodes_space = *nodes.FESpace();
  auto& u_space = fespace;
  const auto nnodes = static_cast<mfem_mgis::size_type>(nodes.Size()) / 3;
  // the coordinates of the nodes are stored according to the ordering of the
  // node space, whereas the unknowns are stored according to the ordering of
  // the unknown space
  const auto node_coord = [&nodes, &nodes_space](
                              const mfem_mgis::size_type n,
                              const mfem_mgis::size_type c) {
    return (nodes_space.GetOrdering() == mfem::Ordering::byVDIM)
               ? nodes[c + 3 * n]
               : nodes[c * (nodes.Size() / 3) + n];
  };
  const auto set_unknown = [&u_space, nnodes](
                               auto& u, const mfem_mgis::size_type n,
                               const mfem_mgis::size_type c,
                               const mfem_mgis::real v) {
    if (u_space.GetOrdering() == mfem::Ordering::byVDIM) {
      u[c + 3 * n] = v;
    } else {
      u[c * nnodes + n] = v;
    }
  };
  // impose a field to the unknowns
  const auto set_field = [&node_coord, &set_unknown, nnodes](
                             auto& u, const auto& fx, const auto& fy,
                             const auto& fz) {
    for (mfem_mgis::size_type n = 0; n != nnodes; ++n) {
      const auto x = node_coord(n, 0);
      const auto y = node_coord(n, 1);
      const auto z = node_coord(n, 2);
      set_unknown(u, n, 0, fx(x, y, z));
      set_unknown(u, n, 1, fy(x, y, z));
      set_unknown(u, n, 2, fz(x, y, z));
    }
  };
  auto& u_f = pf.getUnknowns(mfem_mgis::ets);
  auto& u_s = ps.getUnknowns(mfem_mgis::ets);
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
  if ((!pf.integrate(u_f, integration_type, {})) ||
      (!ps.integrate(u_s, integration_type, {}))) {
    return false;
  }
  auto R_f = mfem::Vector(u_f.Size());
  auto R_s = mfem::Vector(u_s.Size());
  impl_f.Mult(u_f, R_f);
  impl_s.Mult(u_s, R_s);
  constexpr auto area_ratio = 1.2 * 1.3;
  auto success = true;
  for (int i = 0; i != face_dofs.Size(); ++i) {
    const auto d = face_dofs[i];
    const auto expected = area_ratio * R_s[d];
    const auto e = std::abs(R_f[d] - expected);
    if (e > 1e-12 * std::abs(expected)) {
      mfem_mgis::getErrorStream()
          << "invalid nodal force on the loaded face: dof " << d << ": "
          << R_f[d] << " (expected " << expected << ")\n";
      success = false;
    }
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
  if (!pf.integrate(u_f, integration_type, {})) {
    return false;
  }
  auto& u = u_f;
  auto delta = mfem::Vector(u.Size());
  for (mfem_mgis::size_type i = 0; i != u.Size(); ++i) {
    delta[i] =
        std::sin(0.7 * static_cast<mfem_mgis::real>(i + 1)) +
        0.3 * static_cast<mfem_mgis::real>(i);
  }
  constexpr auto h = 1e-6;
  auto up = mfem::Vector(u);
  auto um = mfem::Vector(u);
  for (mfem_mgis::size_type i = 0; i != u.Size(); ++i) {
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
  for (mfem_mgis::size_type i = 0; i != u.Size(); ++i) {
    fd[i] = (R_up[i] - R_um[i]) / (2 * h);
  }
  auto scale = 0.0;
  for (mfem_mgis::size_type i = 0; i != u.Size(); ++i) {
    scale = std::max(scale, std::abs(Gd[i]));
  }
  for (mfem_mgis::size_type i = 0; i != u.Size(); ++i) {
    const auto e = std::abs(Gd[i] - fd[i]);
    if (e > 1e-6 * scale) {
      mfem_mgis::getErrorStream()
          << "invalid jacobian entry: dof " << i << ": " << Gd[i] << " vs "
          << fd[i] << " (finite difference)\n";
      success = false;
    }
  }
  return success;
}

/*!
 * \brief check that the finite strain formulation of the pressure boundary
 * condition is rejected under the plane stress hypothesis, whereas it is
 * accepted when the small strain hypothesis is imposed
 * \param[in, out] ctx: execution context
 * \return true on success
 */
static bool testPlaneStressGuard(mgis::Context& ctx) {
  auto mesh = mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL);
  auto fed = mfem_mgis::construct<mfem_mgis::FiniteElementDiscretization>(
      ctx, std::make_shared<mfem_mgis::Mesh<false>>(std::move(mesh)),
      mfem_mgis::Parameters{{"FiniteElementFamily", "H1"},
                            {"FiniteElementOrder", 1},
                            {"UnknownsSize", 2}});
  if (isInvalid(fed)) {
    return false;
  }
  auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
      ctx, *fed, mfem_mgis::Parameters{{"Hypothesis", "PlaneStress"}});
  if (isInvalid(problem)) {
    return false;
  }
  const auto loading =
      std::function<mfem_mgis::real(const mfem_mgis::real)>(
          [](const mfem_mgis::real) noexcept { return pressure; });
  // the finite strain formulation is rejected...
  auto ctx2 = mgis::Context{};
  auto bc = mfem_mgis::construct<
      mfem_mgis::UniformImposedPressureBoundaryCondition>(
      ctx2, *problem,
      mfem_mgis::Parameters{{"Boundary", 1}, {"LoadingEvolution", loading}});
  if (isValid(bc)) {
    mfem_mgis::getErrorStream()
        << "the finite strain pressure boundary condition shall be rejected "
        << "under the plane stress hypothesis\n";
    return false;
  }
  if (ctx2.getRawErrorMessage().find("plane stress") == std::string::npos) {
    mfem_mgis::getErrorStream()
        << "invalid error message: '" << ctx2.getRawErrorMessage() << "'\n";
    return false;
  }
  // ...unless the small strain hypothesis is imposed
  auto ctx3 = mgis::Context{};
  auto bc2 = mfem_mgis::construct<
      mfem_mgis::UniformImposedPressureBoundaryCondition>(
      ctx3, *problem,
      mfem_mgis::Parameters{{"Boundary", 1},
                            {"LoadingEvolution", loading},
                            {"SmallStrainHypothesis", true}});
  if (isInvalid(bc2)) {
    mfem_mgis::getErrorStream()
        << "the small strain pressure boundary condition shall be accepted "
        << "under the plane stress hypothesis\n";
    return false;
  }
  return true;
}

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  {
    // analytical check of the homogeneous solution
    success = testAnalyticalSolution(ctx, parameters) && success;
  }
  if (!parameters.parallel) {
    // the traction and the jacobian checks are performed in serial
    success = testFollowerTractionAndTangent(ctx, parameters) && success;
    // the plane stress guard check is performed in serial
    success = testPlaneStressGuard(ctx) && success;
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}