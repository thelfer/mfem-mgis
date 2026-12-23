/*!
 * \file   tests/PredictionWithConstraintsTest.cxx
 * \brief  Test of the prediction in the presence of multi-point constraints.
 *
 * A prediction strategy other than the default one solves a linearized
 * system which ignores the multi-point constraints: the predicted state
 * violates the constraints and is projected back onto the feasible set by
 * the constrained Newton solver at the beginning of the Newton iterations.
 * In a problem without external load, loaded only by multi-point
 * constraints, the residual of the prediction vanishes at the first time
 * step: the residual reference norm is then left unset and the default L2
 * convergence criterion uses the residual evaluated at the first iteration,
 * see issue #537.
 *
 * The test reproduces the setup of ImposedNormalDisplacementEvolutionTest:
 * an evolving normal displacement g(t) = 1e-2 t is imposed on the top
 * boundary (attribute 3) of a unit square, while the normal displacement is
 * constrained on the bottom (attribute 1) and on the left (attribute 4)
 * boundaries. The solution is compared with the analytical solution of the
 * associated linear elasticity problem in sequential computations. In
 * sequential computations, the test also checks that the prediction takes
 * the constraints into account: for this linear problem the constrained
 * prediction is the exact solution of the constrained linear problem, hence
 * the Newton iterations converge at the first iteration.
 *
 * The test also checks that the reduced system arising from the elimination
 * of the constraints is solved with the elimination linear solver of the
 * problem, as in the constrained Newton solver.
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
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

  //! \brief linear solver that never converges, used to check that the
  //! prediction solves the reduced system arising from the elimination of the
  //! constraints with the elimination linear solver of the problem
  struct NeverConvergingLinearSolver final : mfem::IterativeSolver {
    //! \brief constructor
    NeverConvergingLinearSolver() { this->SetMaxIter(10); }
    //! \brief does nothing and reports the failure to converge
    void Mult(const mfem::Vector&, mfem::Vector& x) const override {
      x = 0.0;
      this->converged = false;
      this->final_iter = this->max_iter;
      this->initial_norm = 1.0;
      this->final_norm = 1.0;
    }
  };  // end of NeverConvergingLinearSolver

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
  // magnitude of the imposed normal displacement at the end of the ramp
  constexpr const auto g_final = mfem_mgis::real(1e-2);
  constexpr const auto nbsteps = mfem_mgis::size_type{10};
  {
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
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    // an evolving normal displacement is imposed on the top boundary
    // (attribute 3). The normal of the top boundary points upward, hence the
    // imposed normal displacement is positive upward
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{3}},
                              {"NormalDisplacement",
                               [g_final](const mfem_mgis::real t) noexcept {
                                 return g_final * t;
                               }}}) |
        or_die;
    // a prediction strategy other than the default one is used: the predicted
    // state violates the multi-point constraints and is projected back onto
    // the feasible set by the constrained Newton solver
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
      // the prediction takes the constraints into account: for this linear
      // problem the constrained prediction is the exact solution of the
      // constrained linear problem, hence the residual evaluated at the
      // predicted state vanishes and the Newton iterations converge at the
      // first iteration; an unconstrained prediction would need one iteration
      if (sequential && r.iterations != 0) {
        mfem_mgis::getErrorStream()
            << "the prediction should take the constraints into account "
               "(number of Newton iterations: "
            << r.iterations << ")\n";
        success = false;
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
        return EXIT_FAILURE;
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
          << "step " << i + 1 << ": g = " << g
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
    }
  }
  {
    // an increasing pressure is imposed on the top boundary (attribute 3),
    // with a multi-point constraint on the bottom boundary (attribute 1),
    // whose reaction balances the pressure, and a contact with a distant
    // rigid body, which is never active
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
        ctx,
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
    // the reduced system arising from the elimination of the multi-point
    // constraints is solved with the elimination linear solver of the problem,
    // as in the constrained Newton solver: the main linear solver never
    // converges, hence the resolution succeeds only if the prediction uses the
    // elimination linear solver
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
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 4}}}) |
        or_die;
    // an evolving normal displacement is imposed on the top boundary
    // (attribute 3)
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{3}},
                              {"NormalDisplacement",
                               [g_final](const mfem_mgis::real t) noexcept {
                                 return g_final * t;
                               }}}) |
        or_die;
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    // the main linear solver never converges
    auto never_converging = mfem_mgis::LinearSolverHandler{};
    never_converging.linear_solver =
        std::make_unique<NeverConvergingLinearSolver>();
    problem.setLinearSolver(ctx, std::move(never_converging)) | or_die;
    // the elimination linear solver, used for the reduced system arising from
    // the elimination of the constraints, converges
    mfem_mgis::unit_tests::setEliminationLinearSolver(mfem_mgis::may_abort, ctx,
                                                      problem, parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto r = problem.solve(ctx, 0, 1);
    if (!r) {
      mfem_mgis::getErrorStream()
          << "Non convergence of the nonlinear algorithm: the prediction "
          << "should solve the reduced system arising from the elimination of "
          << "the constraints with the elimination linear solver\n"
          << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
    problem.update(ctx) | or_die;
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main