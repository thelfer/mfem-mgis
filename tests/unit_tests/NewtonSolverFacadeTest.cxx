/*!
 * \file   tests/unit_tests/NewtonSolverFacadeTest.cxx
 * \brief  Test of the NewtonSolver facade, which dispatches to the
 * unconstrained or the constrained Newton solver depending on the problem.
 *
 * The facade is selected by the `Newton` name of the nonlinear solver
 * factory and is the default solver of the problems:
 *
 * - an unconstrained problem is solved by the facade, which dispatches to
 *   the unconstrained Newton solver;
 * - a problem with multi-point constraints is solved by the facade, which
 *   dispatches to the constrained Newton solver, and the Lagrange
 *   multipliers of the constraints are recovered through the facade;
 * - the parameters which are specific to the constrained Newton solver are
 *   accepted by the facade, even before the constraints are added;
 * - the explicit names `UnconstrainedNewton` and `ConstrainedNewton`
 *   select the inner solvers directly: an unconstrained solver cannot
 *   enforce the constraints, and a constrained solver requires at least
 *   one constraint.
 *
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cstdlib>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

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
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  // magnitude of the imposed pressure at the end of the ramp
  constexpr const auto p_final = mfem_mgis::real(0.1);
  constexpr const auto nbsteps = mfem_mgis::size_type{2};
  {
    // === unconstrained problem, default solver ===
    // the problem is fixed on the bottom boundary and submitted to a
    // compressive pressure on the top boundary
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
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!problem.addBoundaryCondition(
            ctx, mfem_mgis::make_unique<
                     mfem_mgis::UniformDirichletBoundaryCondition>(
                     ctx, problem.getFiniteElementDiscretization(), 1, 0))) {
      mfem_mgis::getErrorStream()
          << "the Dirichlet boundary condition should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (!problem.addBoundaryCondition(
            ctx, mfem_mgis::make_unique<
                     mfem_mgis::UniformDirichletBoundaryCondition>(
                     ctx, problem.getFiniteElementDiscretization(), 1, 1))) {
      mfem_mgis::getErrorStream()
          << "the Dirichlet boundary condition should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }, true) |
                 or_die) |
        or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto output = problem.solve(ctx, t, dt);
      if (!output.status) {
        mfem_mgis::getErrorStream()
            << "unconstrained problem: the resolution failed\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
        break;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    mfem_mgis::getOutputStream()
        << "unconstrained problem solved by the default solver: "
        << (success ? "converged\n" : "FAILED\n");
  }
  {
    // === constrained problem, default solver ===
    // the normal displacement is constrained on the bottom (attribute 1) and
    // on the left (attribute 4) boundaries, while a compressive pressure is
    // imposed on the top boundary (attribute 3)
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
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }, true) |
                 or_die) |
        or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto output = problem.solve(ctx, t, dt);
      if (!output.status) {
        mfem_mgis::getErrorStream()
            << "constrained problem: the resolution failed\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
        break;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    // the Lagrange multipliers are recovered through the facade
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream()
          << "the Lagrange multipliers should be recovered\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    } else if (parameters.parallel == 0 && lambda.Size() == 0) {
      mfem_mgis::getErrorStream()
          << "the Lagrange multipliers should not be empty\n";
      success = false;
    }
    mfem_mgis::getOutputStream()
        << "constrained problem solved by the default solver: "
        << (success ? "converged, multipliers recovered\n" : "FAILED\n");
  }
  {
    // === constraint added between two time steps ===
    // the normal displacement of the top boundary (attribute 3) is imposed
    // after a first time step solved with the constrained solver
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
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    constexpr const auto u_top = mfem_mgis::real(1e-3);
    problem.addBoundaryCondition(
        ctx, mfem_mgis::make_unique<
                 mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4, 0) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}}) |
        or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto r = static_cast<bool>(problem.solve(ctx, 0.0, 1.0));
    problem.update(ctx) | or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{
            {"Boundaries", mfem_mgis::list{3}},
            {"NormalDisplacement",
             [](const mfem_mgis::real) noexcept { return u_top; }}}) |
        or_die;
    r = r && static_cast<bool>(problem.solve(ctx, 1.0, 1.0));
    auto u_max = problem.getUnknowns(mfem_mgis::ets).Normlinf();
#ifdef MFEM_USE_MPI
    if (parameters.parallel != 0) {
      MPI_Allreduce(MPI_IN_PLACE, &u_max, 1, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    if ((!r) || (u_max < 0.999 * u_top)) {
      mfem_mgis::getErrorStream()
          << "the constraint added after the first time step is not taken "
             "into account (maximal displacement: "
          << u_max << ")\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  // === parameter which is specific to the constrained solver ===
  // the compression of the top boundary (attribute 3) closes the contact on the
  // right boundary (attribute 2): the active set is stable after two
  // iterations at least
  for (const auto n : {1, 10}) {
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
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10},
                                      {"MaximumActiveSetIterations", n}}) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}}}) |
        or_die;
    problem.addBoundaryCondition(ctx, "FractureSurface",
                                 mfem_mgis::Parameters{{"Boundary", 2}}) |
        or_die;
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }, true) |
                 or_die) |
        or_die;
    const auto converged = static_cast<bool>(problem.solve(ctx, 0.0, 1.0));
    if (converged != (n != 1)) {
      mfem_mgis::getErrorStream()
          << "the MaximumActiveSetIterations parameter is not taken into "
             "account (value: "
          << n << ", converged: " << converged << ")\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    // removing the error message of the expected failure
    std::ignore = ctx.getErrorMessage();
  }
  {
    // === unconstrained solver and constraints: rejected ===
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
                     {"UnconstrainedNewton", mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}}}) |
        or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    auto output = problem.solve(ctx, 0.0, 1.0);
    if (output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution should have failed\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "unconstrained solver and constraints: rejected ("
          << ctx.getErrorMessage() << ")\n";
    }
  }
  {
    // === constrained solver without constraints: rejected ===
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
                     {"ConstrainedNewton", mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    auto output = problem.solve(ctx, 0.0, 1.0);
    if (output.status) {
      mfem_mgis::getErrorStream()
          << "the resolution should have failed\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "constrained solver without constraints: rejected ("
          << ctx.getErrorMessage() << ")\n";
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
