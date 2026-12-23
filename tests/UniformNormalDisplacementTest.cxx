/*!
 * \file   tests/UniformNormalDisplacementTest.cxx
 * \brief  Test of the uniform normal displacement constraint. The normal
 * displacement is uniform on the top boundary of a unit square in the
 * hypothesis of plane strain, the common value being unknown and resulting
 * from the solution of the problem: the top boundary is submitted to a
 * uniform pressure, the normal displacement is constrained on the bottom and
 * left boundaries and the right boundary is free. The solution is compared
 * with the analytical solution of the associated linear elasticity problem,
 * obtained for lambda = mu = 1:
 *
 *   u(x, y) = ( p(t) x / 8, -3 p(t) y / 8 )
 *
 * where p(t) is the imposed pressure at the end of the time step. The
 * pressure is compressive, hence the top boundary moves downward and the
 * common normal displacement is c(t) = -3 p(t) / 8. The normal of the top
 * boundary points upward, hence the common normal displacement is negative.
 *
 * This analytical solution is exact for the discrete problem: the normal
 * displacement vanishes on the left boundary, the vertical displacement
 * vanishes on the bottom boundary, the right boundary is free and the
 * horizontal stress vanishes everywhere, so that the degrees of freedom left
 * free on the corners where the constraints are not defined carry no
 * residual.
 *
 * Note that, since the pressure is uniform and the domain is a rectangle,
 * the unconstrained solution is affine and hence already feature a uniform
 * normal displacement on the top boundary: the constraint is satisfied
 * passively here. The test validates the construction of the difference
 * rows, the elimination of the resulting single block of constraints and
 * the guards, but an active validation, where the constraint changes the
 * solution, would require a non-uniform load or a non-rectangular domain.
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"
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
  {
    // magnitude of the imposed pressure at the end of the ramp
    constexpr const auto p_final = mfem_mgis::real(0.1);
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
    // materials: linear elasticity with lambda = mu = 1
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // boundary condition: a uniform pressure is imposed on the top boundary
    // (attribute 4). The pressure is compressive, i.e. it pushes the
    // boundary in the direction opposite to the outward normal
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }) |
                 or_die) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the bottom boundary
    //   (attribute 1) and on the left boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed. Note that the mesh
    //   excludes the last segment of the left boundary, so that blocks of
    //   constraints belonging to different constraints do not share degrees
    //   of freedom. The corner node shared by the bottom and left boundaries
    //   belongs to a single block of constraints with two rows. The right
    //   boundary is free, which is consistent with the analytical solution
    //   since the horizontal stress vanishes everywhere
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}}}) |
        or_die;
    // - the normal displacement is uniform on the top boundary (attribute 4).
    //   The common value is unknown and results from the solution of the
    //   problem: it is equal to -3 p / 8 for lambda = mu = 1. The constraint
    //   is built explicitly so that the common normal displacement can be
    //   recovered afterwards
    auto uniform_c =
        mfem_mgis::ConstraintFactory::get().generate(
            ctx, "UniformNormalDisplacement",
            problem.getFiniteElementDiscretization(),
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                                  {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    auto* uniform_ptr =
        dynamic_cast<mfem_mgis::UniformNormalDisplacementConstraint*>(
            uniform_c.get());
    problem.addBoundaryCondition(ctx, std::move(uniform_c)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // mesh, used to evaluate the analytical solution in sequential
    // computations. The finite element order shall be 1, so that each node
    // carries one degree of freedom per component. In parallel computations,
    // the dof numbering differs from the sequential one, hence the per-node
    // comparison is skipped and the test only checks that the resolution
    // converges and that the common normal displacement matches the
    // analytical value
    auto fed = problem.getFiniteElementDiscretization();
    const bool sequential = parameters.parallel == 0;
    const auto* mesh = sequential ? &fed.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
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
      if (sequential && u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      const auto p = p_final * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      if (sequential) {
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
          const auto x = vertex[0];
          const auto y = vertex[1];
          // analytical solution for lambda = mu = 1: the horizontal stress
          // vanishes, the vertical stress on the top boundary is -p, the
          // horizontal strain is p / 8 and the vertical strain is -3 p / 8
          const auto expected_x = (p / 8.0) * x;
          const auto expected_y = -(3.0 * p / 8.0) * y;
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
      // recovering the common normal displacement and comparing it with the
      // analytical value -3 p / 8
      const auto c = uniform_ptr->getUniformNormalDisplacement(u);
      const auto c_ref = -(3.0 * p / 8.0);
      const auto c_err = std::abs(c - c_ref);
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": p = " << p
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), common normal "
          << "displacement: " << c << " (analytical: " << c_ref << ")\n";
      if (sequential && err > 1e-8 * ref_norm) {
        success = false;
      }
      if (c_err > 1e-8 * std::abs(c_ref) + 1e-14) {
        success = false;
      }
      // recovering the Lagrange multipliers of the multi-point constraints:
      // this exercises the recovery path, which scatters the contribution of
      // the tie rows onto the reference process in parallel computations, see
      // issue #572. The multipliers of the tie rows are not exposed, hence
      // the size of the vector is the sum of the constraint matrix heights.
      // This is a collective call in parallel computations, as the recovery
      // of the eliminated constraints multipliers involves a reduction
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      for (auto k = 0; k != lambda.Size(); ++k) {
        if (!std::isfinite(lambda(k))) {
          mfem_mgis::getErrorStream()
              << "the Lagrange multipliers must be finite\n";
          success = false;
          break;
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}