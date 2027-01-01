/*!
 * \file   tests/multi_point_constraints/ImposedNormalDisplacementUniaxialTensile3DTest.cxx
 * \brief  Test of the multi-point constraints reproducing a cyclic uniaxial
 * tensile test on a unit cube, with all the boundary conditions imposed
 * through multi-point constraints. This test is the multi-point counterpart
 * of UniaxialTensileTest: the axial displacement is imposed on the right
 * face, while the normal displacement is constrained on the left, front and
 * bottom faces. The solution is compared with the analytical solution of the
 * associated linear elasticity problem, obtained for lambda = mu = 1:
 *
 *   u(x, y, z) = ( g(t) x, -(1/4) g(t) y, -(1/4) g(t) z )
 *
 * where g(t) is the imposed axial displacement at the end of the time step.
 * The normal of the right face points in the positive x direction, hence the
 * imposed normal displacement is positive in the positive x direction.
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
    // the axial displacement imposed on the right face goes up to 0.9 %,
    // down to -2.1 % and back up to 1.9 %, like in UniaxialTensileTest
    const auto axial_displacement = [](const mfem_mgis::real t) noexcept {
      if (t < 0.3) {
        return 3e-2 * t;
      } else if (t < 0.6) {
        return 0.009 - 0.1 * (t - 0.3);
      }
      return -0.021 + 0.1 * (t - 0.6);
    };
    constexpr const auto nbsteps = mfem_mgis::size_type{100};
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
    // - the normal displacement is constrained on the left face (attribute
    //   1), on the front face (attribute 2) and on the bottom face
    //   (attribute 3), while the tangential displacement is free. Together
    //   with the right face constraint, these constraints remove all the
    //   rigid body modes, which makes the problem well posed. Note that the
    //   mesh excludes the quads of the front and bottom faces touching the
    //   right face, so that blocks of constraints belonging to different
    //   constraints do not share degrees of freedom. The nodes shared by
    //   several of the constrained faces belong to a single block of
    //   constraints with several rows.
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2, 3}}}) |
        or_die;
    // - an evolving normal displacement is imposed on the right face
    //   (attribute 4). The normal of the right face points in the positive x
    //   direction, hence the imposed normal displacement is positive in the
    //   positive x direction
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                              {"NormalDisplacement", axial_displacement}}) |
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
      const auto g = axial_displacement(t);
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh.GetVertex(node);
        const auto x = vertex[0];
        const auto y = vertex[1];
        const auto z = vertex[2];
        // analytical solution for lambda = mu = 1: the axial strain is g and
        // the transverse stresses vanish, hence the transverse strains are
        // -lambda g / (2 (lambda + mu)) = -g / 4
        const auto expected_x = g * x;
        const auto expected_y = -(g / 4.0) * y;
        const auto expected_z = -(g / 4.0) * z;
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
      // the axial displacement crosses zero at t = 0.39, hence an absolute
      // tolerance is required on the error
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}