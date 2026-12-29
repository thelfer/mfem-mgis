/*!
 * \file   tests/RigidBodyUnilateralContactFrozenTangentTest.cxx
 * \brief  Test of the constant-operator solve mode of the constrained Newton
 * solver (issue #594): a flat rigid punch described by the implicit surface
 * `f(x, y, t) = h(t) - y`, with `h(t) = 1 + g0 - v t`, descends on the top
 * boundary of a unit square in the hypothesis of plane strain, with lambda =
 * mu. The normal displacement is constrained on the left and bottom
 * boundaries, which removes the rigid body modes and makes the problem well
 * posed.
 *
 * The test is the punch test of `RigidBodyUnilateralContactTest`, run with
 * the constant-operator solve mode selected by the `--frozen-tangent` and
 * `--acceleration` options: the jacobian of the internal Newton solves is
 * assembled once, at the first Newton iteration of each internal solve, and
 * frozen during the remaining iterations of the solve, only the right-hand
 * side being updated, while the active-set loop is left untouched. The fixed
 * point of the resolution is the one of the exact tangent, hence the solution
 * must match the analytical solution of the associated linear elasticity
 * problems:
 *
 * ```
 * u(x, y) = ( 0, 0 )                                  (inactive)
 * u(x, y) = ( -(h - 1) x / 3, (h - 1) y )             (active)
 * ```
 *
 * The Lagrange multipliers associated with the contact rows are the nodal
 * contact forces and must be positive.
 *
 * The test also checks that the acceleration of the chord iteration is
 * rejected when the frozen tangent is not selected: the `Acceleration`
 * parameter is only meaningful with the `FrozenTangent` parameter.
 * \author Thomas Helfer
 * \date   29/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  // the case is treated with unit elastic moduli and with elastic moduli
  // given in Pa, for which the absolute tolerance, which is a force, is much
  // larger than the imposed displacements
  for (const auto& [modulus, abs_tol] :
       {std::pair<mfem_mgis::real, mfem_mgis::real>{1.0, 1e-14},
        std::pair<mfem_mgis::real, mfem_mgis::real>{1e11, 1.0}}) {
    // initial gap between the punch and the top boundary
    constexpr const auto g0 = mfem_mgis::real(0.01);
    // downward speed of the punch
    constexpr const auto v = mfem_mgis::real(0.03);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver,
                      mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    // materials: linear elasticity with lambda = mu
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus",
                                         modulus) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the left boundary
    //   (attribute 1) and on the bottom boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    // - the unilateral contact with the rigid punch is prescribed on the
    //   top boundary (attribute 4). The constraint is instantiated by hand
    //   and the outer surface of the rigid body is defined by the equation
    //   f(x, y, t) = 1 + g0 - v t - y = 0, i.e. by the flat punch located
    //   at y = 1 + g0 - v t, descending with the speed v. The derivatives
    //   of f are df_dx = 0 and df_dy = -1
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{4}) |
        or_die;
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    contact->defineRigidBodyOuterSurface(
        ctx,
        [g0, v](const mfem_mgis::real, const mfem_mgis::real y,
                const mfem_mgis::real t) noexcept {
          return 1.0 + g0 - v * t - y;
        },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; }) |
        or_die;
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // the acceleration of the chord iteration is only meaningful with the
    // frozen tangent: the invalid combination is rejected
    if (problem.setSolverParameters(
            ctx, {{"Acceleration", std::string{"CrossSecant"}}})) {
      mfem_mgis::getErrorStream()
          << "the Acceleration parameter without the FrozenTangent parameter "
             "should be rejected\n";
      success = false;
    } else {
      // the expected error message is cleared
      std::ignore = ctx.getErrorMessage();
    }
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters: the constant-operator solve mode and the
    // acceleration of the chord iteration are selected by the test options
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-10},
              {"AbsoluteTolerance", abs_tol},
              {"MaximumNumberOfIterations", 10},
              {"FrozenTangent", bool(parameters.frozen_tangent)},
              {"Acceleration", std::string{parameters.acceleration}}}) |
        or_die;
    // nodes owned by the process, used to evaluate the analytical solution.
    // The finite element order shall be 1, so that each node carries one
    // degree of freedom per component
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
    const auto n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // comparing the solution with the analytical solution
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      // height of the punch at the end of the time step
      const auto h = 1.0 + g0 - v * t;
      // the contact is active once the punch has reached the top boundary
      const auto is_active = h < 1.0;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto& vertex = nodes[node];
        const auto x = vertex[0];
        const auto y = vertex[1];
        // analytical solution for lambda = mu: before the contact the
        // solution vanishes; once the contact is active, the normal
        // displacement on the top boundary is equal to the gap h - 1, the
        // horizontal stress vanishes on the right boundary, hence the
        // horizontal strain is -(h - 1) / 3 and the vertical strain is
        // h - 1
        const auto expected_x = is_active ? -(h - 1.0) * x / 3.0 : 0.0;
        const auto expected_y = is_active ? (h - 1.0) * y : 0.0;
        // NOTE: the true degrees of freedom are numbered component by
        // component, hence the degree of freedom associated with the x
        // component of node `node` is `node` and the one associated with
        // the y component is `nvs + node`
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      mfem_mgis::unit_tests::computeNorms(problem, err, ref_norm);
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints. The contact constraint has been added last, hence its
      // multipliers are the last entries of the vector. They are the nodal
      // contact forces and must be positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = contact_ptr->getConstraintMatrix().Height();
      const auto expected_n_active = is_active ? n_candidates : 0;
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": h = " << h << ", L2 error on the "
          << "displacement: " << err << " (analytical norm: " << ref_norm
          << "), active rows: " << n_active
          << " (expected: " << expected_n_active << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (n_active != expected_n_active) {
        mfem_mgis::getErrorStream()
            << "the number of active rows does not match the expected value\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no contacted
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        mfem_mgis::getOutputStream() << ", nodal contact forces: [" << lam_min
                                     << ", " << lam_max << "]\n";
        if (lam_min < -1e-10 * modulus) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8 * modulus) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be positive (lambda = "
              << lam_max << ")\n";
          success = false;
        }
      }
    }
  }
  // === fixed-point exactness of the constant-operator solve mode ===
  // The fixed point of the chord iteration created by the frozen tangent is
  // the zero of the residual, whatever the frozen jacobian: the solution of
  // the frozen route must be the solution of the exact route. The check runs
  // on the Saint Venant Kirchhoff elasticity, whose tangent depends on the
  // unknowns: the internal Newton solves take several iterations, so the
  // frozen jacobian is actually reused by the remaining iterations of each
  // solve, and the accelerated route exercises the acceleration on a
  // genuinely nonlinear chord sequence. The exact, frozen and accelerated
  // frozen routes are run over the same time loop and their solutions are
  // compared step by step.
  {
    // initial gap between the punch and the top boundary
    constexpr const auto g0 = mfem_mgis::real(0.01);
    // downward speed of the punch
    constexpr const auto v = mfem_mgis::real(0.03);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // the three routes: the exact tangent, the frozen tangent and the frozen
    // tangent with the CrossSecant acceleration of the chord iteration
    const std::vector<std::pair<bool, std::string>> routes{
        {false, "None"}, {true, "None"}, {true, "CrossSecant"}};
    std::vector<std::vector<mfem::Vector>> solutions(routes.size());
    // build the problem of a route: the Saint Venant Kirchhoff elasticity
    // with unit moduli, the boundary conditions of the punch test and the
    // solver parameters of the route
    auto build_problem = [&](const bool frozen,
                             const std::string& acceleration) {
      auto problem =
          mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
              ctx,
              mfem_mgis::Parameters{
                  {"MeshFileName", parameters.mesh_file},
                  {"FiniteElementFamily", "H1"},
                  {"FiniteElementOrder", parameters.order},
                  {"UnknownsSize", dim},
                  {"NumberOfUniformRefinements", 0},  // faster for testing
                  {"Hypothesis", "PlaneStrain"},
                  {"NonLinearSolver",
                   mfem_mgis::Parameters{
                       {parameters.nonlinear_solver,
                        mfem_mgis::Parameters{}}}},
                  {"Parallel", bool(parameters.parallel)}}) |
          or_die;
      // material: Saint Venant Kirchhoff elasticity with unit moduli. The V2
      // behaviour is used: its moduli are material properties, set at run
      // time, where the V1 behaviour carries them as compile-time parameters
      problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                     "SaintVenantKirchhoffElasticityV2") |
          or_die;
      auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
      for (auto* s : {&m1.s0, &m1.s1}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, "YoungModulus", 1.0) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.3) |
            or_die;
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_die;
      }
      // boundary conditions: the same as the punch test
      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                                {"Strategy", parameters.constraint_strategy}}) |
          or_die;
      auto contact =
          mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
              ctx, problem.getFiniteElementDiscretization(),
              std::vector<mfem_mgis::size_type>{4}) |
          or_die;
      contact->setStrategy(
          mfem_mgis::unit_tests::constraintStrategy(parameters));
      contact->defineRigidBodyOuterSurface(
          ctx,
          [g0, v](const mfem_mgis::real, const mfem_mgis::real y,
                  const mfem_mgis::real t) noexcept {
            return 1.0 + g0 - v * t - y;
          },
          [](const mfem_mgis::real, const mfem_mgis::real,
             const mfem_mgis::real) noexcept { return 0.0; },
          [](const mfem_mgis::real, const mfem_mgis::real,
             const mfem_mgis::real) noexcept { return -1.0; }) |
          or_die;
      problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
      mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                             parameters);
      problem.setSolverParameters(
          ctx, {{"VerbosityLevel", 0},
                {"RelativeTolerance", 1e-10},
                {"AbsoluteTolerance", 1e-14},
                {"MaximumNumberOfIterations", 50},
                {"FrozenTangent", frozen},
                {"Acceleration", acceleration}}) |
          or_die;
      return problem;
    };  // end of build_problem
    // run the time loop of a route and store the solutions: false on non
    // convergence, the error message being registered in the context
    auto run_route = [&](mfem_mgis::NonLinearEvolutionProblem& problem,
                         std::vector<mfem::Vector>& solution) -> bool {
      auto t = 0.0;
      const auto dt = 1.0 / nbsteps;
      for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
        auto r = problem.solve(ctx, t, dt);
        if (!r) {
          return false;
        }
        solution.push_back(problem.getUnknowns(mfem_mgis::ets));
        problem.update(ctx) | or_die;
        t += dt;
      }
      return true;
    };  // end of run_route
    // the exact route: its problem is kept alive for the norm reductions
    auto problem_exact = build_problem(false, "None");
    if (!run_route(problem_exact, solutions[0])) {
      mfem_mgis::getErrorStream()
          << "Non convergence of the exact route\n"
          << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
    for (mfem_mgis::size_type route = 1; route != routes.size(); ++route) {
      auto problem = build_problem(routes[route].first, routes[route].second);
      if (!run_route(problem, solutions[route])) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the route " << route << "\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
    }
    // comparing the solutions of the frozen and accelerated routes with the
    // one of the exact route: they must match within the nonlinear tolerance
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      for (mfem_mgis::size_type route = 1; route != routes.size(); ++route) {
        const auto& u_ref = solutions[0][i];
        const auto& u = solutions[route][i];
        if (u.Size() != u_ref.Size()) {
          mfem_mgis::getErrorStream()
              << "the solutions of the routes have different sizes\n";
          return EXIT_FAILURE;
        }
        mfem_mgis::real err = 0.0;
        mfem_mgis::real ref_norm = 0.0;
        for (int k = 0; k != u.Size(); ++k) {
          const auto diff = u(k) - u_ref(k);
          err += diff * diff;
          ref_norm += u_ref(k) * u_ref(k);
        }
        mfem_mgis::unit_tests::computeNorms(problem_exact, err, ref_norm);
        mfem_mgis::getOutputStream()
            << "route " << route << ", step " << i + 1
            << ": L2 error on the displacement: " << err << " (reference norm: "
            << ref_norm << ")\n";
        if (err > 1e-6 * ref_norm + 1e-14) {
          mfem_mgis::getErrorStream()
              << "the solution of the route " << route
              << " does not match the solution of the exact route\n";
          success = false;
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}