/*!
 * \file   tests/FractureSurfaceTest.cxx
 * \brief  Test of the fracture surface constraint, i.e. of the unilateral
 * constraint `n . u <= 0` imposed on the right boundary of a unit square in
 * the hypothesis of plane strain, with lambda = mu = 1. The constraint is
 * handled by an active-set method implemented in the
 * ConstrainedNewtonSolver nonlinear solver. Two load cases are considered:
 *
 * - a compressive pressure is imposed on the right boundary, which is pushed
 *   inward: the gap `n . u` is negative everywhere, hence the constraint is
 *   inactive and the solution is the analytical solution of the associated
 *   linear elasticity problem:
 *
 *   ```
 *   u(x, y) = ( -3 p(t) x / 8, p(t) y / 8 )
 *   ```
 *
 *   where `p(t)` is the imposed pressure at the end of the time step. The
 *   normal of the right boundary points in the positive x direction, hence
 *   the normal displacement is negative and the number of active rows vanishes.
 *
 * - a compressive pressure is imposed on the top boundary: the Poisson effect
 *   pushes the right boundary outward, hence the constraint becomes active and
 *   the normal displacement vanishes on the right boundary. The analytical
 *   solution of the associated equality constrained problem is:
 *
 *   ```
 *   u(x, y) = ( 0, -p(t) y / 3 )
 *   ```
 *
 *   The Lagrange multipliers associated with the fracture surface are the
 *   nodal contact forces and must be positive.
 *
 * The normal displacement is constrained on the left and bottom boundaries,
 * which removes the rigid body modes and makes the problems well posed. In
 * parallel computations, the dof numbering differs from the sequential one,
 * hence the per-node comparison is skipped and the test only checks that the
 * resolution converges and that the multipliers associated with the fracture
 * surface are the positive nodal contact forces.
 *
 * The prediction for the state at the beginning of the time step is enabled:
 * it takes the multi-point constraints into account, with the strategies of
 * the constraints. In the first load case the active set of the unilateral
 * constraint is empty and stable and the problem is linear, hence the
 * prediction is the exact solution of the constrained linear problem and the
 * Newton iterations converge at the first iteration; this checks that the
 * unilateral constraints are handled exactly by the prediction, including
 * the sign convention of the reduced right-hand side of loaded problems. In
 * the other load cases the active set changes at the contact transitions,
 * which the prediction cannot foresee: the test only checks that the
 * resolutions converge.
 *
 * Two additional load cases check the admissible maximal normal displacement
 * set with the `addGap` method, the constraint being then instantiated by
 * hand: a constant gap, for which the constraint is inactive as long as the
 * Poisson effect remains below the gap and active otherwise, and a gap growing
 * linearly with time, for which the right-hand side of the active rows is
 * refreshed at the beginning of each time step.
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
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  // tolerance on the Lagrange multipliers associated with the fracture
  // surface; the nodal contact forces are positive and much larger than the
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
  // magnitude of the imposed pressure at the end of the ramp
  constexpr const auto p_final = mfem_mgis::real(0.1);
  constexpr const auto nbsteps = mfem_mgis::size_type{10};
  {
    // === first load case: the constraint is inactive ===
    // a compressive pressure is imposed on the right boundary (attribute 3),
    // which pushes it inward, hence the gap n . u is negative everywhere and
    // the fracture surface constraint is inactive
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
    // boundary condition: a uniform pressure is imposed on the right boundary
    // (attribute 3). The pressure is compressive, i.e. it pushes the boundary
    // in the direction opposite to the outward normal
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }) |
                 or_die) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the left boundary
    //   (attribute 1) and on the bottom boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    // - the fracture surface is imposed on the right boundary (attribute 3)
    auto fracture_surface =
        mfem_mgis::ConstraintFactory::get().generate(
            ctx, "FractureSurface", problem.getFiniteElementDiscretization(),
            mfem_mgis::Parameters{
                {"Boundaries", mfem_mgis::list{3}},
                {"Strategy", parameters.constraint_strategy}}) |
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
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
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
      // the prediction takes the unilateral constraint into account: the
      // active set is empty and stable in this load case and the problem is
      // linear, hence the prediction is the exact solution of the
      // constrained linear problem and the Newton iterations converge at
      // the first iteration; see the sign convention of the reduced
      // right-hand side in the prediction
      if (r.iterations != 0) {
        mfem_mgis::getErrorStream()
            << "the prediction should take the constraint into account "
               "(number of Newton iterations: "
            << r.iterations << ")\n";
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
          // analytical solution for lambda = mu = 1: the horizontal stress on
          // the right boundary is -p, the vertical stress vanishes everywhere,
          // hence the horizontal strain is -3 p / 8 and the vertical strain
          // is p / 8
          const auto expected_x = -(3.0 * p / 8.0) * x;
          const auto expected_y = (p / 8.0) * y;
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
      // the constraint must be inactive: the gap is negative everywhere, hence
      // no row belongs to the active set
      const auto n_active = fs_ptr->getConstraintMatrix().Height();
      mfem_mgis::getOutputStream()
          << "inactive case, step " << i + 1 << ": p = " << p
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), active rows: " << n_active
          << '\n';
      if (sequential && err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (n_active != 0) {
        mfem_mgis::getErrorStream()
            << "the fracture surface constraint should be inactive\n";
        success = false;
      }
    }
  }
  {
    // === second load case: the constraint is active ===
    // a compressive pressure is imposed on the top boundary (attribute 4): the
    // Poisson effect pushes the right boundary outward, hence the fracture
    // surface constraint becomes active and the normal displacement vanishes
    // on the right boundary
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
    // boundary condition: a uniform pressure is imposed on the top boundary
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }) |
                 or_die) |
        or_die;
    // multi-point constraints: as in the first load case
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    auto fracture_surface =
        mfem_mgis::ConstraintFactory::get().generate(
            ctx, "FractureSurface", problem.getFiniteElementDiscretization(),
            mfem_mgis::Parameters{
                {"Boundaries", mfem_mgis::list{3}},
                {"Strategy", parameters.constraint_strategy}}) |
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
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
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
      }
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints. The fracture surface constraint has been added last, hence
      // its multipliers are the last entries of the vector. They are the
      // nodal contact forces and must be positive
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
      if (sequential && err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      // in the active case, the trial solution penetrates everywhere on the
      // constrained boundary, hence all the candidate rows owned by the
      // process must belong to the active set
      const auto n_candidates =
          fs_ptr->getCandidateConstraintMatrix()->Height();
      if (n_active != n_candidates) {
        mfem_mgis::getErrorStream()
            << "the fracture surface constraint should be active (" << n_active
            << " active rows out of " << n_candidates << ")\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no constrained
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        mfem_mgis::getOutputStream() << ", nodal contact forces: [" << lam_min
                                     << ", " << lam_max << "]\n";
        if (lam_min < lambda_tolerance) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be positive (lambda = "
              << lam_max << ")\n";
          success = false;
        }
      }
    }
  }
  {
    // === third load case: constant admissible maximal normal displacement ===
    // the fracture surface is instantiated by hand and the admissible maximal
    // normal displacement is set with the `addGap` method. The pressure imposed
    // on the top boundary pushes the right boundary outward: as long as the
    // outward motion driven by the Poisson effect remains below the admissible
    // gap the constraint is inactive, otherwise it becomes active and the
    // normal displacement is equal to the gap
    constexpr const auto gap_value = p_final / 32.0;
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
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    auto fracture_surface =
        mfem_mgis::make_unique<mfem_mgis::FractureSurfaceConstraint>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    fracture_surface->setStrategy(
        mfem_mgis::unit_tests::constraintStrategy(parameters));
    fracture_surface->addGap(
        ctx, [](const mfem_mgis::real, const mfem_mgis::real,
                const mfem_mgis::real) noexcept { return gap_value; }) |
        or_die;
    auto* fs_ptr = fracture_surface.get();
    problem.addBoundaryCondition(ctx, std::move(fracture_surface)) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    auto fed = problem.getFiniteElementDiscretization();
    const bool sequential = parameters.parallel == 0;
    const auto* mesh = sequential ? &fed.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    const auto n_candidates = fs_ptr->getCandidateConstraintMatrix()->Height();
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
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (sequential && u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      const auto p = p_final * t;
      // the constraint is active when the outward motion driven by the
      // Poisson effect (p / 8 on the right boundary) exceeds the admissible
      // gap: the normal displacement is then equal to the gap
      const auto is_active = p / 8.0 > gap_value;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      if (sequential) {
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
          const auto x = vertex[0];
          const auto y = vertex[1];
          // analytical solution for lambda = mu = 1: when the constraint is
          // inactive the horizontal strain is p / 8 and the vertical strain is
          // -3 p / 8; when it is active the normal displacement on the right
          // boundary is equal to the gap, hence the horizontal strain is
          // gap_value and the vertical strain is -(p + gap_value) / 3
          const auto expected_x = is_active ? gap_value * x : (p / 8.0) * x;
          const auto expected_y =
              is_active ? -(p + gap_value) * y / 3.0 : -(3.0 * p / 8.0) * y;
          const auto diff_x = u(node) - expected_x;
          const auto diff_y = u(nvs + node) - expected_y;
          err += diff_x * diff_x + diff_y * diff_y;
          ref_norm += expected_x * expected_x + expected_y * expected_y;
        }
        err = std::sqrt(err);
        ref_norm = std::sqrt(ref_norm);
      }
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = fs_ptr->getConstraintMatrix().Height();
      const auto expected_n_active = is_active ? n_candidates : 0;
      mfem_mgis::getOutputStream()
          << "constant gap case, step " << i + 1 << ": p = " << p
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), active rows: " << n_active
          << " (expected: " << expected_n_active << ")\n";
      if (sequential && err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (n_active != expected_n_active) {
        mfem_mgis::getErrorStream()
            << "the number of active rows does not match the expected value\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no constrained
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        if (lam_min < lambda_tolerance) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be positive (lambda = "
              << lam_max << ")\n";
          success = false;
        }
      }
    }
  }
  {
    // === fourth load case: time dependent admissible maximal normal
    // displacement === the admissible gap grows linearly with time, hence the
    // right-hand side of the active rows is refreshed at the beginning of each
    // time step. The Poisson effect driven by the pressure imposed on the top
    // boundary always exceeds the gap, hence the constraint is active from the
    // first step and the normal displacement on the right boundary is equal to
    // the gap
    constexpr const auto gap_rate = p_final / 32.0;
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
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4,
                 [p_final](const mfem_mgis::real t) noexcept {
                   return p_final * t;
                 }) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    auto fracture_surface =
        mfem_mgis::make_unique<mfem_mgis::FractureSurfaceConstraint>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    fracture_surface->setStrategy(
        mfem_mgis::unit_tests::constraintStrategy(parameters));
    fracture_surface->addGap(
        ctx, [](const mfem_mgis::real, const mfem_mgis::real,
                const mfem_mgis::real t) noexcept { return gap_rate * t; }) |
        or_die;
    auto* fs_ptr = fracture_surface.get();
    problem.addBoundaryCondition(ctx, std::move(fracture_surface)) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    problem.setPredictionPolicy(
        {.strategy =
             mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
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
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (sequential && u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      const auto p = p_final * t;
      const auto gap = gap_rate * t;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      if (sequential) {
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
          const auto x = vertex[0];
          const auto y = vertex[1];
          // analytical solution for lambda = mu = 1: the normal displacement
          // on the right boundary is equal to the gap, hence the horizontal
          // strain is equal to the gap (the horizontal displacement vanishing
          // on the left boundary) and the vertical strain is -(p + gap) / 3
          const auto expected_x = gap * x;
          const auto expected_y = -(p + gap) * y / 3.0;
          const auto diff_x = u(node) - expected_x;
          const auto diff_y = u(nvs + node) - expected_y;
          err += diff_x * diff_x + diff_y * diff_y;
          ref_norm += expected_x * expected_x + expected_y * expected_y;
        }
        err = std::sqrt(err);
        ref_norm = std::sqrt(ref_norm);
      }
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = fs_ptr->getConstraintMatrix().Height();
      const auto n_candidates =
          fs_ptr->getCandidateConstraintMatrix()->Height();
      mfem_mgis::getOutputStream()
          << "evolving gap case, step " << i + 1 << ": p = " << p
          << ", gap = " << gap << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), active rows: " << n_active
          << '\n';
      if (sequential && err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (sequential && n_active != n_candidates) {
        mfem_mgis::getErrorStream()
            << "the fracture surface constraint should be active\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no constrained
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        if (lam_min < lambda_tolerance) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be positive (lambda = "
              << lam_max << ")\n";
          success = false;
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
