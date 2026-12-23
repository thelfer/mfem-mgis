/*!
 * \file   tests/ImposedNormalDisplacementEvolutionTest.cxx
 * \brief  Test of the multi-point constraints with an evolving constraint
 * value. An evolving normal displacement is imposed on the top boundary of
 * a unit square, while the normal displacement is constrained on the
 * bottom and left boundaries. The solution is compared with the
 * analytical solution of the associated linear elasticity problem,
 * obtained for lambda = mu:
 *
 *   u(x, y) = ( -(1/3) g(t) x, g(t) y )
 *
 * where g(t) is the imposed normal displacement at the end of the time
 * step. The normal of the top boundary points upward, hence the imposed
 * normal displacement is positive upward.
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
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
    // magnitude of the imposed normal displacement at the end of the ramp
    constexpr const auto g_final = mfem_mgis::real(1e-2);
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
    // - the normal displacement is constrained on the bottom boundary
    //   (attribute 1) and on the left boundary (attribute 4), while the
    //   tangential displacement is free. The left boundary constraint
    //   removes the horizontal rigid translation and rotation modes, which
    //   makes the problem well posed. Note that the mesh excludes the corner
    //   segments of the left boundary, so that blocks of constraints do not
    //   share degrees of freedom
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    // - an evolving normal displacement is imposed on the top boundary
    //   (attribute 3). The normal of the top boundary points upward, hence
    //   the imposed normal displacement is positive upward
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{3}},
                              {"Strategy", parameters.constraint_strategy},
                              {"NormalDisplacement",
                               [g_final](const mfem_mgis::real t) noexcept {
                                 return g_final * t;
                               }}}) |
        or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", abs_tol},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // mesh, used to evaluate the analytical solution in sequential
    // computations. The finite element order shall be 1, so that each node
    // carries one degree of freedom per component. In parallel computations,
    // the dof numbering differs from the sequential one, hence the per-node
    // comparison is skipped, as in FractureSurfaceTest
    auto fed = problem.getFiniteElementDiscretization();
    const bool sequential = parameters.parallel == 0;
    const auto* mesh = sequential ? &fed.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    // reference norm of the residual at the first time step
    auto first_norm = mfem_mgis::real{};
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
      // the increment of the loading is constant and the problem is linear,
      // hence the reference norm must not change: it must not contain the
      // reactions of the constraints
      if (i == 0) {
        first_norm = r.initial_residual_norm;
      }
      if (std::abs(r.initial_residual_norm - first_norm) > 1e-6 * first_norm) {
        mfem_mgis::getErrorStream()
            << "invalid reference norm at step " << i + 1 << ": "
            << r.initial_residual_norm << " (first step: " << first_norm
            << ")\n";
        success = false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // comparing the solution with the analytical solution
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (sequential && u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      const auto g = g_final * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      if (sequential) {
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
          const auto x = vertex[0];
          const auto y = vertex[1];
          // analytical solution for lambda = mu: the vertical strain is
          // g and the horizontal stress vanishes, hence the horizontal strain
          // is -g/3
          const auto expected_x = -(g / 3.0) * x;
          const auto expected_y = g * y;
          // NOTE: the true degrees of freedom are numbered component by
          // component, hence the degree of freedom associated with the x
          // component of node `node` is `node` and the one associated with
          // the y component is `nvs + node`
          const auto diff_x = u(node) - expected_x;
          const auto diff_y = u(nvs + node) - expected_y;
          err += diff_x * diff_x + diff_y * diff_y;
          ref_norm += expected_x * expected_x + expected_y * expected_y;
        }
        err = std::sqrt(err);
        ref_norm = std::sqrt(ref_norm);
      }
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": g = " << g
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << ")\n";
      if (sequential && err > 1e-8 * ref_norm) {
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
