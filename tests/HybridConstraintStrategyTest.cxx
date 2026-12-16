/*!
 * \file   tests/HybridConstraintStrategyTest.cxx
 * \brief  Test of the mixed enforcement strategies of the multi-point
 * constraints in the ConstrainedNewtonSolver nonlinear solver: the
 * constraints whose strategy is `Elimination` are enforced by elimination
 * and the constraints whose strategy is `LagrangeMultipliers` are enforced
 * by Lagrange multipliers, in a single Newton solve. Two load cases are
 * considered, on a unit square in the hypothesis of plane strain, with
 * lambda = mu = 1:
 *
 * - an evolving normal displacement g(t) is imposed on the top boundary
 *   (attribute 4) through a constraint enforced by Lagrange multipliers,
 *   while the normal displacement is constrained on the left (attribute 1)
 *   and on the bottom (attribute 2) boundaries through constraints enforced
 *   by elimination. The solution is the analytical solution of the
 *   associated linear elasticity problem:
 *
 *   ```
 *   u(x, y) = ( -g(t) x / 3, g(t) y )
 *   ```
 *
 * - a compressive pressure p(t) is imposed on the top boundary, the
 *   fracture surface constraint is imposed on the right boundary (attribute
 *   3) through a constraint enforced by Lagrange multipliers, and the normal
 *   displacement is constrained on the left and bottom boundaries through
 *   constraints enforced by elimination. The Poisson effect pushes the right
 *   boundary outward, hence the fracture surface constraint becomes active
 *   and the solution is:
 *
 *   ```
 *   u(x, y) = ( 0, -p(t) y / 3 )
 *   ```
 *
 *   The Lagrange multipliers associated with the fracture surface are the
 *   contact pressures and must be positive.
 *
 * Only sequential computations are supported, as constraints enforced by
 * Lagrange multipliers are sequential-only.
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  // tolerance on the Lagrange multipliers associated with the fracture
  // surface; the contact pressures are positive and much larger than the
  // numerical noise
  constexpr const auto lambda_tolerance = mfem_mgis::real{-1e-10};

  /*!
   * \brief add the linear elastic material (lambda = mu = 1) to the problem
   * \param[in, out] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool addMaterial(mgis::Context& ctx,
                   mfem_mgis::NonLinearEvolutionProblem& problem,
                   const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus",
                                         1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    return true;
  }  // end of addMaterial

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  if (parameters.parallel != 0) {
    mfem_mgis::getErrorStream()
        << "parallel computations are not supported\n";
    return EXIT_FAILURE;
  }
  // magnitude of the imposed normal displacement / pressure at the end of
  // the ramp
  constexpr const auto g_final = mfem_mgis::real(1e-2);
  constexpr const auto p_final = mfem_mgis::real(0.1);
  constexpr const auto nbsteps = mfem_mgis::size_type{10};
  {
    // === first load case: equality constraints with mixed strategies ===
    // an evolving normal displacement is imposed on the top boundary
    // (attribute 4) through a constraint enforced by Lagrange multipliers,
    // while the normal displacement is constrained on the left (attribute 1)
    // and on the bottom (attribute 2) boundaries through constraints enforced
    // by elimination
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
    addMaterial(ctx, problem, parameters) | or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the left boundary
    //   (attribute 1) and on the bottom boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed. They are enforced by
    //   elimination
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", "Elimination"}}) |
        or_die;
    // - an evolving normal displacement is imposed on the top boundary
    //   (attribute 4). The normal of the top boundary points upward, hence
    //   the imposed normal displacement is positive upward. This constraint
    //   is enforced by Lagrange multipliers
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                              {"Strategy", "LagrangeMultipliers"},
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
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // mesh, used to evaluate the analytical solution. The finite element
    // order shall be 1, so that each node carries one degree of freedom per
    // component
    auto fed = problem.getFiniteElementDiscretization();
    const auto* mesh = &fed.getMesh<false>();
    const auto nvs = mesh->GetNV();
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
      const auto g = g_final * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto x = vertex[0];
        const auto y = vertex[1];
        // analytical solution for lambda = mu = 1: the normal displacement is
        // imposed on the top boundary, hence the vertical strain is g and the
        // horizontal strain is -g / 3, as the horizontal stress vanishes on
        // the left and right boundaries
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
      mfem_mgis::getOutputStream()
          << "equality case, step " << i + 1 << ": g = " << g
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
    }
  }
  {
    // === second load case: unilateral constraint with mixed strategies ===
    // the fracture surface is imposed on the right boundary (attribute 3)
    // through a constraint enforced by Lagrange multipliers, the normal
    // displacement is constrained on the left and bottom boundaries through
    // constraints enforced by elimination and a compressive pressure is
    // imposed on the top boundary (attribute 4). The Poisson effect pushes
    // the right boundary outward, hence the fracture surface constraint
    // becomes active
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
    addMaterial(ctx, problem, parameters) | or_die;
    // boundary condition: a uniform pressure is imposed on the top boundary
    // (attribute 4). The pressure is compressive, i.e. it pushes the boundary
    // in the direction opposite to the outward normal
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }) |
                 or_die) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the left boundary
    //   (attribute 1) and on the bottom boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed. They are enforced by
    //   elimination
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", "Elimination"}}) |
        or_die;
    // - the fracture surface is imposed on the right boundary (attribute 3).
    //   This constraint is enforced by Lagrange multipliers
    auto fracture_surface =
        mfem_mgis::ConstraintFactory::get().generate(
            ctx, "FractureSurface", problem.getFiniteElementDiscretization(),
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{3}},
                                  {"Strategy", "LagrangeMultipliers"}}) |
        or_die;
    auto* fs_ptr = dynamic_cast<mfem_mgis::FractureSurfaceConstraint*>(
        fracture_surface.get());
    problem.addBoundaryCondition(ctx, std::move(fracture_surface)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto fed = problem.getFiniteElementDiscretization();
    const auto* mesh = &fed.getMesh<false>();
    const auto nvs = mesh->GetNV();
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
      const auto p = p_final * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto y = vertex[1];
        // analytical solution for lambda = mu = 1: the normal displacement
        // vanishes on the left and right boundaries, hence the horizontal
        // strain vanishes and the vertical strain is -p / 3
        const auto expected_x = 0.0;
        const auto expected_y = -(p / 3.0) * y;
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      err = std::sqrt(err);
      ref_norm = std::sqrt(ref_norm);
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints. The fracture surface constraint has been added last, hence
      // its multipliers are the last entries of the vector. They are the
      // contact pressures and must be positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = fs_ptr->getConstraintMatrix().Height();
      mfem_mgis::getOutputStream()
          << "active case, step " << i + 1 << ": p = " << p
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), active rows: " << n_active
          << '\n';
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      // in the active case, the trial solution penetrates everywhere on the
      // constrained boundary, hence all the candidate rows must belong to the
      // active set
      const auto n_candidates =
          fs_ptr->getCandidateConstraintMatrix()->Height();
      if (n_active != n_candidates) {
        mfem_mgis::getErrorStream()
            << "the fracture surface constraint should be active (" << n_active
            << " active rows out of " << n_candidates << ")\n";
        success = false;
      }
      if (n_active != 0) {
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        mfem_mgis::getOutputStream()
            << ", contact pressures: [" << lam_min << ", " << lam_max << "]\n";
        if (lam_min < lambda_tolerance) {
          mfem_mgis::getErrorStream()
              << "the contact pressure must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8) {
          mfem_mgis::getErrorStream()
              << "the contact pressure must be positive (lambda = " << lam_max
              << ")\n";
          success = false;
        }
      }
    }
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main