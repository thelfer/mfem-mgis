/*!
 * \file   tests/RigidBodyUnilateralContactSplittingFallbackTest.cxx
 * \brief  Test of the stall safeguard of the force-as-load splitting route
 * (issue #594, step 3): when the dual iteration of the splitting route does
 * not converge, the constrained Newton solver falls back to the exact route,
 * the true tangent and the active-set loop, and the resolution must still
 * produce the correct solution.
 *
 * The test is the punch test of `RigidBodyUnilateralContactTest`, run through
 * the splitting route with a starved dual-iteration budget: the splitting
 * iteration of the contact cannot converge within the budget, so it stalls
 * and the solver falls back to the exact route. The solution must match the
 * analytical solution of the associated linear elasticity problem, which
 * checks that the fallback produces the constrained solution.
 *
 * The contact forces are not checked here: after the fallback the constraint
 * is enforced by exposed rows and its forces are the multipliers of the exact
 * route, recovered by `getConstraintMultipliers`; they are checked by the
 * tests of the exact route. The splitting forces, carried by the dual
 * variable, are checked by `RigidBodyUnilateralContactSplittingTest`.
 * \author Thomas Helfer
 * \date   29/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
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
    // multi-point constraints: the normal displacement is constrained on the
    // left and bottom boundaries, and the unilateral contact with the rigid
    // punch is prescribed on the top boundary, enforced by the splitting route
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
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    contact->setSplittingEnforcement(true);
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
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters: the dual-iteration budget is starved so that
    // the splitting iteration stalls and the solver falls back to the exact
    // route. MaximumActiveSetIterations bounds the splitting iteration and,
    // after the fallback, the active-set loop
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-10},
              {"AbsoluteTolerance", abs_tol},
              {"MaximumNumberOfIterations", 10},
              {"MaximumActiveSetIterations", 4}}) |
        or_die;
    // nodes owned by the process, used to evaluate the analytical solution
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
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
      const auto h = 1.0 + g0 - v * t;
      const auto is_active = h < 1.0;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto& vertex = nodes[node];
        const auto x = vertex[0];
        const auto y = vertex[1];
        const auto expected_x = is_active ? -(h - 1.0) * x / 3.0 : 0.0;
        const auto expected_y = is_active ? (h - 1.0) * y : 0.0;
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      mfem_mgis::unit_tests::computeNorms(problem, err, ref_norm);
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": h = " << h << ", L2 error on the "
          << "displacement: " << err << " (analytical norm: " << ref_norm
          << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}