/*!
 * \file   tests/multi_point_constraints/ImposedNormalDisplacement3DTest.cxx
 * \brief  Test of the multi-point constraints in three dimensions. An
 * evolving normal displacement is imposed on the top face of a unit cube,
 * while the normal displacement is constrained on the bottom face and on
 * the interior of the left and front faces. The solution is compared with
 * the analytical solution of the associated linear elasticity problem,
 * obtained for lambda = mu = 1:
 *
 *   u(x, y, z) = ( -(1/4) g(t) x, -(1/4) g(t) y, g(t) z )
 *
 * where g(t) is the imposed normal displacement at the end of the time
 * step. The normals of the boundary faces point outward, hence the imposed
 * normal displacement on the top face is positive upward.
 *
 * The constraints on the left and front faces are restricted to the
 * interior of the faces, so that the sets of nodes associated with the
 * constrained attributes are pairwise disjoint, as required by the
 * elimination strategy. The interior of the left face removes the horizontal
 * rigid translation along x and the rotation about the z axis, the interior
 * of the front face removes the rigid translation along y, and the bottom
 * and top faces remove the rigid translation along z and the rotations
 * about the x and y axes, which makes the problem well posed.
 * \author Thomas Helfer
 * \date   10/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{3};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  if (parameters.parallel != 0) {
    mfem_mgis::getErrorStream()
        << "parallel computations are not supported for the moment\n";
    return EXIT_FAILURE;
  }
  {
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
                {"Hypothesis", "Tridimensional"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {"ConstrainedNewton", mfem_mgis::Parameters{}}}},
                {"Parallel", false}}) |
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
    // multi-point constraints:
    // - the normal displacement is constrained on the bottom face
    //   (attribute 1) and on the interior of the left (attribute 3) and
    //   front (attribute 4) faces, while the tangential displacement is
    //   free. Together with the top face constraint, these constraints
    //   remove all the rigid body modes, which makes the problem well
    //   posed
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 3, 4}}}) |
        or_die;
    // - an evolving normal displacement is imposed on the top face
    //   (attribute 2). The normal of the top face points upward, hence the
    //   imposed normal displacement is positive upward
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{2}},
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
    auto& mesh = fed.getMesh<false>();
    const auto nvs = mesh.GetNV();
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
      if (u.Size() != 3 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      const auto g = g_final * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh.GetVertex(node);
        const auto x = vertex[0];
        const auto y = vertex[1];
        const auto z = vertex[2];
        // analytical solution for lambda = mu = 1: the vertical strain is
        // g and the horizontal stresses vanish. Since the trace of the
        // strain tensor involves the vertical strain, the horizontal
        // strains are -g/(2*(lambda+mu)) = -g/4
        const auto expected_x = -(g / 4.0) * x;
        const auto expected_y = -(g / 4.0) * y;
        const auto expected_z = g * z;
        // NOTE: the true degrees of freedom are numbered component by
        // component, hence the degree of freedom associated with the x
        // component of node `node` is `node`, the one associated with the y
        // component is `nvs + node` and the one associated with the z
        // component is `2 * nvs + node`
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        const auto diff_z = u(2 * nvs + node) - expected_z;
        err += diff_x * diff_x + diff_y * diff_y + diff_z * diff_z;
        ref_norm += expected_x * expected_x + expected_y * expected_y +
                    expected_z * expected_z;
      }
      err = std::sqrt(err);
      ref_norm = std::sqrt(ref_norm);
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": g = " << g
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << ")\n";
      if (err > 1e-8 * ref_norm) {
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
