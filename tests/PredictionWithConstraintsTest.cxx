/*!
 * \file   tests/PredictionWithConstraintsTest.cxx
 * \brief  Test of the prediction in the presence of multi-point constraints.
 *
 * The prediction takes the constraints into account, with the strategies of
 * the constraints: the constraints enforced by elimination are eliminated in
 * the prediction linear system and the constraints enforced by Lagrange
 * multipliers enter the coupled KKT system of the prediction, whose solution
 * yields the predicted Lagrange multipliers, which warm start the next
 * resolution. In a problem without external load, loaded only by multi-point
 * constraints, an unconstrained prediction would leave a state that violates
 * the constraints, whereas the constrained prediction is then the exact
 * solution of the constrained linear problem: the residual evaluated at the
 * predicted state vanishes and the Newton iterations converge at the first
 * iteration.
 *
 * The test reproduces the setup of ImposedNormalDisplacementEvolutionTest:
 * an evolving normal displacement g(t) = 1e-2 t is imposed on the top
 * boundary (attribute 3) of a unit square, while the normal displacement is
 * constrained on the bottom (attribute 1) and on the left (attribute 4)
 * boundaries. Three cases are run: all the constraints are enforced by
 * elimination, the constraint imposing the evolving normal displacement is
 * enforced by Lagrange multipliers while the other constraints are enforced
 * by elimination, and all the constraints are enforced by Lagrange
 * multipliers. The three cases also run in parallel computations, where the
 * per-node comparison is skipped, as the dof numbering differs from the
 * sequential one. In sequential computations, the solution is compared with
 * the analytical solution of the associated linear elasticity problem at
 * every step, and the test checks that the Newton iterations converge at the
 * first iteration.
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "UnitTestingUtilities.hxx"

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
    return true;
  }  // end of addMaterial

  /*!
   * \brief run a case: the normal displacement is constrained on the bottom
   * (attribute 1) and on the left (attribute 4) boundaries and an evolving
   * normal displacement is imposed on the top boundary (attribute 3); the
   * strategy of the constraints enforcing the normal displacement is
   * `bottom_strategy` and the strategy of the constraint imposing the
   * evolving normal displacement is `top_strategy`
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] bottom_strategy: strategy of the constraints constraining the
   * normal displacement
   * \param[in] top_strategy: strategy of the constraint imposing the evolving
   * normal displacement
   * \param[in, out] success: state of the test
   */
  void runCase(mgis::Context& ctx,
               const mfem_mgis::unit_tests::TestParameters& parameters,
               const std::string& bottom_strategy,
               const std::string& top_strategy,
               bool& success) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    // magnitude of the imposed normal displacement at the end of the ramp
    constexpr const auto g_final = mfem_mgis::real(1e-2);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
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
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    // the normal displacement is constrained on the bottom (attribute 1) and
    // on the left (attribute 4) boundaries, while the tangential displacement
    // is free
    if (!problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}},
                                  {"Strategy", bottom_strategy}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    // an evolving normal displacement is imposed on the top boundary
    // (attribute 3). The normal of the top boundary points upward, hence the
    // imposed normal displacement is positive upward
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{3}},
                              {"Strategy", top_strategy},
                              {"NormalDisplacement",
                               [g_final](const mfem_mgis::real t) noexcept {
                                 return g_final * t;
                               }}}) |
        or_die;
    // a prediction strategy other than the default one is used: the
    // prediction takes the constraints into account, with their strategies
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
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
    // carries one degree of freedom per component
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
        success = false;
        return;
      }
      // the prediction takes the constraints into account: for this linear
      // problem the constrained prediction is the exact solution of the
      // constrained linear problem, hence the residual evaluated at the
      // predicted state vanishes and the Newton iterations converge at the
      // first iteration; a prediction ignoring the constraints would need
      // one iteration
      if (sequential && r.iterations != 0) {
        mfem_mgis::getErrorStream()
            << "the prediction should take the constraints into account "
               "(number of Newton iterations: "
            << r.iterations << ")\n";
        success = false;
        return;
      }
      // the increment of the loading is constant and the problem is linear,
      // hence the reference norm must not change: it depends neither on the
      // reactions of the constraints nor on their strategies
      if (i == 0) {
        first_norm = r.initial_residual_norm;
      }
      if ((first_norm < 1e-8) ||
          (std::abs(r.initial_residual_norm - first_norm) >
           1e-6 * first_norm)) {
        mfem_mgis::getErrorStream()
            << "invalid reference norm at step " << i + 1 << ": "
            << r.initial_residual_norm << " (first step: " << first_norm
            << ")\n";
        success = false;
        return;
      }
      problem.update(ctx) | or_die;
      t += dt;
      if (!sequential) {
        continue;
      }
      // comparing the solution with the analytical solution
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        success = false;
        return;
      }
      const auto g = g_final * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto x = vertex[0];
        const auto y = vertex[1];
        // analytical solution for lambda = mu = 1: the vertical strain is g
        // and the horizontal stress vanishes, hence the horizontal strain is
        // -g/3
        const auto expected_x = -(g / 3.0) * x;
        const auto expected_y = g * y;
        // NOTE: the true degrees of freedom are numbered component by
        // component, hence the degree of freedom associated with the x
        // component of node `node` is `node` and the one associated with the
        // y component is `nvs + node`
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      err = std::sqrt(err);
      ref_norm = std::sqrt(ref_norm);
      mfem_mgis::getOutputStream()
          << "bottom strategy: " << bottom_strategy
          << ", top strategy: " << top_strategy << ", step " << i + 1
          << ": g = " << g << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
        return;
      }
    }
  }  // end of runCase


}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  // all the constraints are enforced by elimination: the prediction solves
  // the reduced system
  runCase(ctx, parameters, "Elimination", "Elimination", success);
  // the constraint imposing the evolving normal displacement is enforced by
  // Lagrange multipliers, the other constraints by elimination: the
  // prediction solves the coupled KKT system of the multiplier constraints
  runCase(ctx, parameters, "Elimination", "LagrangeMultipliers", success);
  // all the constraints are enforced by Lagrange multipliers: the
  // prediction solves the coupled KKT system, and the predicted multipliers
  // warm start the resolution
  runCase(ctx, parameters, "LagrangeMultipliers", "LagrangeMultipliers",
          success);
  {
    // an increasing pressure is imposed on the top boundary (attribute 3),
    // with a multi-point constraint on the bottom boundary (attribute 1),
    // whose reaction balances the pressure, and a contact with a distant
    // rigid body, which is never active
    auto or_die = ctx.getFatalFailureHandler();
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", mfem_mgis::size_type{2}},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    const auto fed = problem.getFiniteElementDiscretization();
    problem.addBoundaryCondition(
        ctx,
        mfem_mgis::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
            ctx, fed, 4, 0) |
            or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}}) |
        or_die;
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, fed, std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    using mfem_mgis::real;
    contact->defineRigidBodyOuterSurface(
        [](const real, const real y, const real) noexcept { return 100 - y; },
        [](const real, const real, const real) noexcept { return real{0}; },
        [](const real, const real, const real) noexcept { return real{-1}; });
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    problem.addBoundaryCondition(
        ctx, mfem_mgis::make_unique<
                 mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, fed, 3, [](const real t) noexcept { return 1e-2 * t; }) |
                 or_die) |
        or_die;
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto first_norm = real{};
    for (mfem_mgis::size_type i = 0; i != 4; ++i) {
      const auto r = problem.solve(ctx, real(i), real{1});
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      if (i == 0) {
        first_norm = r.initial_residual_norm;
      }
      // the problem is linear, hence the prediction is exact. The increment
      // of the load being constant, so is the reference norm, which must not
      // depend on the reactions of the constraints
      if ((r.iterations != 0) ||
          (std::abs(r.initial_residual_norm - first_norm) >
           1e-8 * first_norm)) {
        mfem_mgis::getErrorStream()
            << "invalid prediction at step " << i + 1
            << " of the loaded problem (number of Newton iterations: "
            << r.iterations << ", reference norm: " << r.initial_residual_norm
            << ", expected: " << first_norm << ")\n";
        success = false;
      }
    }
  }
  {
    // an increasing pressure is imposed on the top boundary (attribute 3),
    // with a multi-point constraint on the bottom boundary (attribute 1),
    // whose reaction balances the pressure, and a contact with a distant
    // rigid body, which is never active
    auto or_die = ctx.getFatalFailureHandler();
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", mfem_mgis::size_type{2}},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    const auto fed = problem.getFiniteElementDiscretization();
    problem.addBoundaryCondition(
        ctx,
        mfem_mgis::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
            ctx, fed, 4, 0) |
            or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}}) |
        or_die;
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, fed, std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    using mfem_mgis::real;
    contact->defineRigidBodyOuterSurface(
        [](const real, const real y, const real) noexcept { return 100 - y; },
        [](const real, const real, const real) noexcept { return real{0}; },
        [](const real, const real, const real) noexcept { return real{-1}; });
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    problem.addBoundaryCondition(
        ctx, mfem_mgis::make_unique<
                 mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, fed, 3, [](const real t) noexcept { return 1e-2 * t; }) |
                 or_die) |
        or_die;
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto first_norm = real{};
    for (mfem_mgis::size_type i = 0; i != 4; ++i) {
      const auto r = problem.solve(ctx, real(i), real{1});
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      if (i == 0) {
        first_norm = r.initial_residual_norm;
      }
      // the problem is linear, hence the prediction is exact. The increment
      // of the load being constant, so is the reference norm, which must not
      // depend on the reactions of the constraints
      if ((r.iterations != 0) ||
          (std::abs(r.initial_residual_norm - first_norm) >
           1e-8 * first_norm)) {
        mfem_mgis::getErrorStream()
            << "invalid prediction at step " << i + 1
            << " of the loaded problem (number of Newton iterations: "
            << r.iterations << ", reference norm: " << r.initial_residual_norm
            << ", expected: " << first_norm << ")\n";
        success = false;
      }
    }
  }
  {
    // an increasing pressure is imposed on the top boundary (attribute 3),
    // with a multi-point constraint on the bottom boundary (attribute 1),
    // whose reaction balances the pressure, and a contact with a distant
    // rigid body, which is never active
    auto or_die = ctx.getFatalFailureHandler();
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", mfem_mgis::size_type{2}},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    const auto fed = problem.getFiniteElementDiscretization();
    problem.addBoundaryCondition(
        ctx,
        mfem_mgis::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
            ctx, fed, 4, 0) |
            or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}}) |
        or_die;
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, fed, std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    using mfem_mgis::real;
    contact->defineRigidBodyOuterSurface(
        [](const real, const real y, const real) noexcept { return 100 - y; },
        [](const real, const real, const real) noexcept { return real{0}; },
        [](const real, const real, const real) noexcept { return real{-1}; });
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    problem.addBoundaryCondition(
        ctx, mfem_mgis::make_unique<
                 mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, fed, 3, [](const real t) noexcept { return 1e-2 * t; }) |
                 or_die) |
        or_die;
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto first_norm = real{};
    for (mfem_mgis::size_type i = 0; i != 4; ++i) {
      const auto r = problem.solve(ctx, real(i), real{1});
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      if (i == 0) {
        first_norm = r.initial_residual_norm;
      }
      // the problem is linear, hence the prediction is exact. The increment
      // of the load being constant, so is the reference norm, which must not
      // depend on the reactions of the constraints
      if ((r.iterations != 0) ||
          (std::abs(r.initial_residual_norm - first_norm) >
           1e-8 * first_norm)) {
        mfem_mgis::getErrorStream()
            << "invalid prediction at step " << i + 1
            << " of the loaded problem (number of Newton iterations: "
            << r.iterations << ", reference norm: " << r.initial_residual_norm
            << ", expected: " << first_norm << ")\n";
        success = false;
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