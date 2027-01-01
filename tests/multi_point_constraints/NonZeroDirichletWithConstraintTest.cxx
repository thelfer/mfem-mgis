/*!
 * \file   tests/multi_point_constraints/NonZeroDirichletWithConstraintTest.cxx
 * \brief  Checks that the constrained Newton solver preserves the values of
 * non zero Dirichlet boundary conditions in presence of multi-point
 * constraints.
 *
 * The projection of the unknowns onto the feasible set of the constraints
 * enforced by the constrained Newton solver rebuilds the unknowns from the
 * particular solution of the constraints and the lifting map, which carries
 * no essential value: the values imposed by the Dirichlet boundary
 * conditions must be preserved by the projection, else they are erased and
 * the homogeneous problem is solved. This test reproduces a setup where a
 * non zero Dirichlet boundary condition coexists with a multi-point
 * constraint: the plate, a 16x16 grid on the unit square built with the
 * Cartesian mesh generator, is submitted to the uniform
 * vertical displacement `delta` on its top edge (attribute 3), imposed by a
 * Dirichlet boundary condition, while the normal displacement is prescribed
 * to zero on its bottom edge (attribute 1) by the `ImposedNormalDisplacement`
 * multi-point constraint, enforced by Lagrange multipliers or by elimination,
 * and the horizontal displacement is prescribed to zero on its left edge
 * (attribute 4), which prevents the rigid horizontal translation. The
 * resolutions are made with and without prediction.
 *
 * The solution is the uniaxial stress state `sigma_yy = E delta /
 * ((1 - nu^2) H)`, where `H` is the height of the plate: in the
 * plane strain hypothesis the lateral strain is `epsilon_xx = -nu/(1 - nu)
 * epsilon_yy`, hence the displacements
 *
 * ```
 * u_x = -nu/(1 - nu) (delta / H) x,  u_y = (delta / H) y,
 * ```
 *
 * which are checked at every node. Without the preservation of the essential
 * values by the projection, the vertical displacement of the top edge would
 * be erased and the test would fail.
 * \author Thomas Helfer
 * \date   14/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ImposedNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  for (const auto& [strategy, prediction] :
       {std::pair{"LagrangeMultipliers", false},
        std::pair{"LagrangeMultipliers", true}, std::pair{"Elimination", false},
        std::pair{"Elimination", true}}) {
    // material: the linear elasticity of steel (E = 1.3e11, nu = 0.2)
    constexpr const auto young = mfem_mgis::real(1.3e11);
    constexpr const auto poisson = mfem_mgis::real(0.2);
    const auto first_lame =
        young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    const auto shear = young / (2.0 * (1.0 + poisson));
    // height of the plate and imposed vertical displacement: the analytical
    // solution does not depend on the Young's modulus, as the displacement
    // field satisfies the compatibility condition and the boundary
    // conditions for any stiffness
    constexpr const auto height = mfem_mgis::real(1.0);
    constexpr const auto delta = mfem_mgis::real(1.0e-3);
    // number of time steps: the displacement is ramped linearly from zero to
    // its full value over the time interval [0, 1]
    constexpr const auto nbsteps = mfem_mgis::size_type{4};
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {16, 16})},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    // material
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         first_lame) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", shear) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         first_lame) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", shear) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // boundary conditions
    // - the horizontal displacement is prescribed to zero on the left edge
    //   (attribute 4, component x)
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4, 0) |
                 or_die) |
        or_die;
    // - the vertical displacement is prescribed to delta on the top edge
    //   (attribute 3, component y), ramped linearly from zero over the time
    //   interval [0, 1]: this is the non zero Dirichlet boundary condition
    //   whose value must be preserved by the projection onto the feasible
    //   set of the constraints
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3, 1,
                 [delta](const mfem_mgis::real t) noexcept {
                   return delta *
                          std::min(std::max(t, mfem_mgis::real{0.0}),
                                   mfem_mgis::real{1.0});
                 }) |
                 or_die) |
        or_die;
    // - the normal displacement is prescribed to zero on the bottom edge
    //   (attribute 1) by a multi-point constraint
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}},
                              {"Strategy", strategy}}) |
        or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    if (prediction) {
      problem.setPredictionPolicy(
          {.strategy = mfem_mgis::PredictionStrategy::
               BEGINNING_OF_TIME_STEP_PREDICTION});
    }
    // nodes owned by the process, used to evaluate the analytical solution
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
    if (parameters.order != 1) {
      mfem_mgis::getErrorStream()
          << "the test requires a finite element order of 1\n";
      return EXIT_FAILURE;
    }
    // time loop
    auto t = mfem_mgis::real{0.0};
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
    }
    // comparison of the displacement field with the analytical solution of
    // the uniaxial stress state. The true degrees of freedom are numbered
    // component by component, hence the degree of freedom associated with
    // the c component of node `node` is `c * nvs + node`
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    if (u.Size() != dim * nvs) {
      mfem_mgis::getErrorStream()
          << "invalid number of unknowns: " << u.Size() << " instead of "
          << dim * nvs << "\n";
      return EXIT_FAILURE;
    }
    // maximum absolute analytical displacement: max |u_y| = delta
    auto u_max = mfem_mgis::real{0.0};
    auto err_max = mfem_mgis::real{0.0};
    for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
      const auto& vertex = nodes[node];
      const auto x = vertex[0];
      const auto y = vertex[1];
      const std::array<mfem_mgis::real, 2> u_analytic = {
          -(poisson / (1.0 - poisson)) * (delta / height) * x,
          (delta / height) * y};
      for (std::size_t c = 0; c != dim; ++c) {
        u_max = std::max(u_max, std::abs(u_analytic[c]));
        err_max = std::max(err_max,
                           std::abs(u_analytic[c] - u[c * nvs + node]));
      }
    }
#ifdef MFEM_USE_MPI
    if (parameters.parallel != 0) {
      for (auto* v : {&u_max, &err_max}) {
        MPI_Allreduce(MPI_IN_PLACE, v, 1,
                      mfem::MPITypeMap<mfem_mgis::real>::mpi_type, MPI_MAX,
                      mfem_mgis::getMPICommunicator(problem));
      }
    }
#endif /* MFEM_USE_MPI */
    const auto relative_error = err_max / u_max;
    mfem_mgis::getOutputStream()
        << "maximum absolute displacement error: " << err_max
        << ", maximum relative displacement error: " << relative_error
        << "\n";
    // the problem is linear and the analytical field is the exact solution
    // of the discrete problem, hence the error is only due to the linear
    // and nonlinear solver tolerances
    constexpr const auto tolerance = mfem_mgis::real(1.0e-8);
    if (relative_error > tolerance) {
      mfem_mgis::getErrorStream()
          << "the relative displacement error " << relative_error
          << " exceeds the tolerance " << tolerance << "\n";
      success = false;
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}