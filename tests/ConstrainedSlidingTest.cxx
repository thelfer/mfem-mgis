/*!
 * \file   tests/ConstrainedSlidingTest.cxx
 * \brief  Test of the multi-point constraints. It reproduces the linear
 * elasticity problem solved by MFEM Example 28: a trapezoid is pushed into a
 * rigid notch, the normal displacement being constrained on the bottom and
 * on the left boundaries, while the tangential displacement is free.
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string_view>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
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
    // materials: linear elasticity with lambda = mu = 1, as in MFEM Example
    // 28
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    const mfem_mgis::real l = 1.0;
    const mfem_mgis::real mu = 1.0;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         l) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", mu) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         l) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", mu) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // boundary conditions: the push force applied on the right boundary
    // (attribute 2), as in MFEM Example 28. The sign of the pressure is
    // such that the force is directed towards the notch.
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 2,
                 [](const mfem_mgis::real) noexcept {
                   return mfem_mgis::real(5e-2);
                 }) |
                 or_die) |
        or_die;
    // multi-point constraints: the normal displacement is constrained on the
    // bottom (attribute 1) and on the left (attribute 4) boundaries, while
    // the tangential displacement is free, as in MFEM Example 28
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the linear solver used for the elimination of the constraints: the
    // reduced system arising from the elimination is solved with this solver.
    // Providing it is mandatory when the main linear solver is iterative, see
    // the validation performed by the problem setup.
    problem.setEliminationLinearSolver(ctx, "CGSolver",
                                       {{"VerbosityLevel", 0},
                                        {"AbsoluteTolerance", 1e-12},
                                        {"RelativeTolerance", 1e-12},
                                        {"MaximumNumberOfIterations", 5000}}) |
        or_die;
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 1},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // solving the problem in one time step
    auto r = problem.solve(ctx, 0, 1);
    if (!r) {
      mfem_mgis::getErrorStream()
          << "Non convergence of the nonlinear algorithm\n"
          << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
    // the reported linear iterations are those of the elimination linear
    // solver. This does not apply when the constraints are enforced by
    // Lagrange multipliers, since the coupled KKT system is then solved with
    // the main linear solver
    if (std::string_view(parameters.constraint_strategy) !=
        "LagrangeMultipliers") {
      for (const auto& i : r.iterations_information) {
        const auto& iteration =
            mfem_mgis::get<mfem_mgis::Parameters>(mfem_mgis::throwing, i);
        if (!mfem_mgis::contains(iteration, "LinearSolver")) {
          mfem_mgis::getErrorStream()
              << "the iterations of the elimination linear solver are missing\n";
          return EXIT_FAILURE;
        }
        const auto& ls = mfem_mgis::get<mfem_mgis::Parameters>(
            mfem_mgis::throwing, iteration, "LinearSolver");
        if (mfem_mgis::get<int>(mfem_mgis::throwing, ls, "NumberOfIterations") <=
            0) {
          mfem_mgis::getErrorStream()
              << "invalid number of iterations of the elimination linear "
              << "solver\n";
          return EXIT_FAILURE;
        }
      }
    }
    // comparing the solution with the reference values obtained with MFEM
    // Example 28. In parallel computations, the dof numbering differs from
    // the sequential one, hence the comparison is skipped and the test only
    // checks that the resolution converges.
    if (parameters.parallel != 0) {
      mfem_mgis::getOutputStream()
          << "parallel computation: convergence checked\n";
    } else if ((parameters.reference_file != nullptr) &&
               (parameters.reference_file[0] != '\0')) {
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      std::ifstream in(parameters.reference_file);
      if (!in) {
        mfem_mgis::getErrorStream() << "cannot open reference file\n";
        return EXIT_FAILURE;
      }
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      auto index = mfem_mgis::size_type{};
      auto value = mfem_mgis::real{};
      while (in >> value) {
        if (index >= u.Size()) {
          mfem_mgis::getErrorStream()
              << "the reference file has more values than the solution\n";
          return EXIT_FAILURE;
        }
        const auto diff = u(index) - value;
        err += diff * diff;
        ref_norm += value * value;
        ++index;
      }
      if (index != u.Size()) {
        mfem_mgis::getErrorStream()
            << "the reference file has less values than the solution\n";
        return EXIT_FAILURE;
      }
      err = std::sqrt(err);
      ref_norm = std::sqrt(ref_norm);
      mfem_mgis::getOutputStream() << "L2 error on the displacement: " << err
                                   << " (reference norm: " << ref_norm << ")\n";
      if (err > 1e-8 * ref_norm) {
        success = false;
      }
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints and comparing them with the reference values. The
      // multipliers are obtained in the convention A x + C^T lambda = f
      if ((parameters.lambda_reference_file != nullptr) &&
          (parameters.lambda_reference_file[0] != '\0')) {
        mfem::Vector lambda;
        if (!problem.getConstraintMultipliers(ctx, lambda)) {
          mfem_mgis::getErrorStream()
              << "cannot recover the Lagrange multipliers\n"
              << ctx.getErrorMessage() << "\n";
          return EXIT_FAILURE;
        }
        std::ifstream lam_in(parameters.lambda_reference_file);
        if (!lam_in) {
          mfem_mgis::getErrorStream()
              << "cannot open Lagrange multipliers reference file\n";
          return EXIT_FAILURE;
        }
        mfem_mgis::real lam_err = 0.0;
        mfem_mgis::real lam_norm = 0.0;
        index = mfem_mgis::size_type{};
        while (lam_in >> value) {
          if (index >= lambda.Size()) {
            mfem_mgis::getErrorStream() << "the Lagrange multipliers "
                                        << "reference file has more values "
                                        << "than the solution\n";
            return EXIT_FAILURE;
          }
          const auto diff = lambda(index) - value;
          lam_err += diff * diff;
          lam_norm += value * value;
          ++index;
        }
        if (index != lambda.Size()) {
          mfem_mgis::getErrorStream()
              << "the Lagrange multipliers reference file has less values "
              << "than the solution\n";
          return EXIT_FAILURE;
        }
        lam_err = std::sqrt(lam_err);
        lam_norm = std::sqrt(lam_norm);
        mfem_mgis::getOutputStream()
            << "L2 error on the Lagrange multipliers: " << lam_err
            << " (reference norm: " << lam_norm << ")\n";
        if (lam_err > 1e-8 * lam_norm) {
          success = false;
        }
      }
    } else {
      mfem_mgis::getErrorStream() << "no reference file specified\n";
      success = false;
    }
  }
  // The elimination linear solver is mandatory when the main linear solver is
  // iterative: combining an iterative main linear solver with no elimination
  // linear solver must fail at setup.
  {
    auto problem2 = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
                        ctx,
                        mfem_mgis::Parameters{
                            {"MeshFileName", parameters.mesh_file},
                            {"FiniteElementFamily", "H1"},
                            {"FiniteElementOrder", parameters.order},
                            {"UnknownsSize", dim},
                            {"NumberOfUniformRefinements", 0},
                            {"Hypothesis", "PlaneStrain"},
                            {"NonLinearSolver",
                             mfem_mgis::Parameters{{"ConstrainedNewton",
                                                    mfem_mgis::Parameters{}}}},
                            {"Parallel", bool(parameters.parallel)}}) |
                    or_die;
    problem2.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}}}) |
        or_die;
    // the iterative solvers of hypre must also be detected
    if (parameters.parallel != 0) {
      problem2.setLinearSolver(ctx, "HyprePCG",
                               {{"VerbosityLevel", 0},
                                {"Tolerance", 1e-12},
                                {"MaximumNumberOfIterations", 5000}}) |
          or_die;
    } else {
      problem2.setLinearSolver(ctx, "CGSolver",
                               {{"VerbosityLevel", 0},
                                {"AbsoluteTolerance", 1e-12},
                                {"RelativeTolerance", 1e-12},
                                {"MaximumNumberOfIterations", 5000}}) |
          or_die;
    }
    if (problem2.solve(ctx, 0, 1)) {
      mfem_mgis::getErrorStream()
          << "the resolution should have failed: the elimination linear solver "
          << "is required when the main linear solver is iterative\n";
      return EXIT_FAILURE;
    }
    // the resolution must have failed because the elimination linear solver is
    // missing, not for some other reason
    if (ctx.getErrorMessage().find("elimination") == std::string::npos) {
      mfem_mgis::getErrorStream()
          << "the resolution failed for an unexpected reason\n"
          << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
