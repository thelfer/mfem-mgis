/*!
 * \file   RepeatedResolutionTest.cxx
 * \brief  Tests that a non linear evolution problem can be solved several
 * times within the same time step and that update and revert are correctly
 * taken into account.
 *
 * The problem is solved twice per time step. The first resolution uses a
 * prediction strategy and a relative convergence criterion; its initial
 * residual norm provides the reference norm of the resolution. The second
 * resolution disables the prediction and builds an absolute convergence
 * criterion from the reference norm of the first resolution, so that both
 * resolutions share the same effective criterion. Both must converge to the
 * same solution.
 *
 * The update and revert operations are then checked: revert discards the
 * state at the end of the time step (u1 = u0) while update commits it
 * (u0 = u1), so that the next time step starts from the committed state.
 *
 * \author Thomas Helfer
 * \date   24/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief parameters of the non linear evolution problem used by the checks
   * \param[in] parameters: test parameters
   * \return the problem parameters
   */
  mfem_mgis::Parameters problemParameters(
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    using namespace mfem_mgis;
    return Parameters{{"MeshFileName", parameters.mesh_file},
                      {"FiniteElementFamily", "H1"},
                      {"FiniteElementOrder", parameters.order},
                      {"UnknownsSize", 3},
                      {"Hypothesis", "Tridimensional"},
                      {"Parallel", bool(parameters.parallel)}};
  }  // end of problemParameters

  /*!
   * \brief set up a non linear evolution problem governed by an isotropic
   * linear elastic behaviour, clamped on the first boundary of the mesh and
   * pulled along x on the second one. The pulling displacement grows with
   * time, so that the solution evolves from one time step to the next one
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   */
  void setupProblem(mgis::Context& ctx,
                    mfem_mgis::NonLinearEvolutionProblem& problem,
                    const mfem_mgis::unit_tests::TestParameters& parameters) {
    using namespace mfem_mgis;
    auto or_die = ctx.getFatalFailureHandler();
    // the mesh contains elements labelled with two different attributes, hence
    // two materials. A linear elastic behaviour is used: the tangent operator
    // is fixed, so that the state at the end of a resolution is exactly solution
    // of the next one and the second resolution converges without iteration
    for (const size_type m : {1, 2}) {
      problem.addBehaviourIntegrator(ctx, "Mechanics", m, parameters.library,
                                     parameters.behaviour) |
          or_die;
      auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
      // Lamé coefficients of a material with E = 200 GPa and nu = 0.3
      constexpr const auto lambda = 1.153846153846153e11;
      constexpr const auto mu = 7.692307692307692e10;
      for (auto* s : {&mat.s0, &mat.s1}) {
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                             lambda) |
            or_die;
        mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", mu) |
            or_die;
      }
    }
    // clamped on the first boundary, displacement along x on the second one
    const auto fed = problem.getFiniteElementDiscretization();
    for (size_type c = 0; c != 3; ++c) {
      problem.addBoundaryCondition(
          ctx,
          make_unique<UniformDirichletBoundaryCondition>(ctx, fed, 1, c) |
              or_die) |
          or_die;
    }
    // the pulling displacement vanishes at t = 0: the state at the beginning
    // of the first time step (u0 = 0) must be consistent with the imposed
    // values, else the prediction of the first resolution leaves the Dirichlet
    // degrees of freedom of u1 off by the imposed value at t = 0 and the
    // setup of the next resolution alters u1, destroying the warm start
    problem.addBoundaryCondition(
        ctx,
        make_unique<UniformDirichletBoundaryCondition>(
            ctx, fed, 2, 0,
            [](const real t) noexcept { return 1e-3 * t; }) |
            or_die) |
        or_die;
    mfem_mgis::unit_tests::setLinearSolver(may_abort, ctx, problem, parameters);
    // a default set of solver parameters; the individual checks adjust them
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
  }  // end of setupProblem

  /*!
   * \brief copy the unknowns into a plain vector
   * \param[in] v: vector of unknowns
   * \return the copy
   */
  std::vector<mfem_mgis::real> snapshot(const mfem::Vector& v) {
    std::vector<mfem_mgis::real> s(v.Size());
    for (mfem_mgis::size_type i = 0; i != v.Size(); ++i) {
      s[i] = v[i];
    }
    return s;
  }  // end of snapshot

  /*!
   * \brief maximum absolute difference between two vectors
   * \param[in] a: first vector
   * \param[in] b: second vector
   * \return the maximum absolute difference
   */
  mfem_mgis::real maxDiff(const std::vector<mfem_mgis::real>& a,
                          const std::vector<mfem_mgis::real>& b) {
    auto d = mfem_mgis::real{};
    for (mfem_mgis::size_type i = 0; i != a.size(); ++i) {
      d = std::max(d, std::abs(a[i] - b[i]));
    }
    return d;
  }  // end of maxDiff

  /*!
   * \brief solve the same problem twice per time step. The first resolution
   * uses a prediction and a relative criterion, the second one disables the
   * prediction and uses an absolute criterion built from the reference norm
   * of the first resolution. Both must converge to the same solution. The
   * time step is then committed with update
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in, out] success: state of the test
   */
  void checkRepeatedResolution(mgis::Context& ctx,
                               const mfem_mgis::unit_tests::TestParameters&
                                   parameters,
                               bool& success) {
    using namespace mfem_mgis;
    auto or_die = ctx.getFatalFailureHandler();
    auto oproblem =
        construct<NonLinearEvolutionProblem>(ctx, problemParameters(parameters));
    if (isInvalid(oproblem)) {
      getErrorStream() << "the problem should be built\n"
                       << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    auto& problem = *oproblem;
    setupProblem(ctx, problem, parameters);
    constexpr const auto nbsteps = size_type{3};
    for (size_type i = 0; i != nbsteps; ++i) {
      const auto t = real(i);
      const auto dt = real{1};
      // the first resolution uses a prediction and a tight relative
      // criterion; its initial residual norm (the residual at the beginning
      // of the time step) provides the reference norm of the resolution
      problem.setPredictionPolicy(
          {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
      problem.setSolverParameters(
          ctx, {{"VerbosityLevel", 0},
                {"RelativeTolerance", 1e-12},
                {"AbsoluteTolerance", 0.},
                {"MaximumNumberOfIterations", 50}}) |
          or_die;
      const auto r1 = problem.solve(ctx, t, dt);
      if (!r1.status) {
        getErrorStream() << "non convergence of the first resolution at step "
                         << i + 1 << "\n"
                         << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      const auto reference_norm = r1.initial_residual_norm;
      if (!(reference_norm > real{})) {
        getErrorStream()
            << "invalid reference norm from the first resolution: "
            << reference_norm << "\n";
        success = false;
        return;
      }
      const auto u1_first = snapshot(problem.getUnknowns(ets));
      // the second resolution disables the prediction and uses an absolute
      // convergence criterion built from the reference norm of the first
      // resolution, so that both resolutions share the same effective
      // criterion. It starts from the state at the end of the previous
      // resolution, which is solution of the time step, hence the residual is
      // built once and the convergence criterion is already met: no iteration
      // is required
      problem.setPredictionPolicy(
          {.strategy = PredictionStrategy::DEFAULT_PREDICTION});
      problem.setSolverParameters(
          ctx, {{"VerbosityLevel", 0},
                {"RelativeTolerance", 0.},
                {"AbsoluteTolerance", reference_norm * 1e-10},
                {"MaximumNumberOfIterations", 50}}) |
          or_die;
      const auto r2 = problem.solve(ctx, t, dt);
      if (!r2.status) {
        getErrorStream() << "non convergence of the second resolution at step "
                         << i + 1 << "\n"
                         << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      if (r2.iterations != 0) {
        getErrorStream() << "the second resolution at step " << i + 1
                         << " should converge without any iteration because "
                            "the convergence criterion is already met (number "
                            "of iterations: "
                         << r2.iterations << ")\n";
        success = false;
        return;
      }
      // the state at the end of the time step is left unchanged by the second
      // resolution and matches the solution of the first one
      const auto u1_second = snapshot(problem.getUnknowns(ets));
      const auto d = maxDiff(u1_first, u1_second);
      if (d > 1e-12) {
        getErrorStream() << "the second resolution at step " << i + 1
                         << " does not match the first one (max diff: " << d
                         << ")\n";
        success = false;
        return;
      }
      // update commits the state at the end of the time step: the beginning
      // of the next time step must be the committed state
      const auto u1 = snapshot(problem.getUnknowns(ets));
      problem.update(ctx) | or_die;
      const auto u0 = snapshot(problem.getUnknowns(bts));
      if (maxDiff(u1, u0) > 1e-14) {
        getErrorStream()
            << "update did not commit the state at the end of the time step "
               "at step "
            << i + 1 << "\n";
        success = false;
        return;
      }
    }
  }  // end of checkRepeatedResolution

  /*!
   * \brief check that revert discards the state at the end of the time step
   * (u1 = u0) while it is kept by update (u0 = u1). The problem is solved at
   * a non trivial time so that the state at the end of the time step differs
   * from the state at its beginning
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in, out] success: state of the test
   */
  void checkUpdateAndRevert(mgis::Context& ctx,
                            const mfem_mgis::unit_tests::TestParameters&
                                parameters,
                            bool& success) {
    using namespace mfem_mgis;
    auto or_die = ctx.getFatalFailureHandler();
    auto oproblem =
        construct<NonLinearEvolutionProblem>(ctx, problemParameters(parameters));
    if (isInvalid(oproblem)) {
      getErrorStream() << "the problem should be built\n"
                       << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    auto& problem = *oproblem;
    setupProblem(ctx, problem, parameters);
    problem.setPredictionPolicy(
        {.strategy = PredictionStrategy::DEFAULT_PREDICTION});
    // solve at a non trivial time: the state at the end of the time step
    // differs from the state at its beginning
    const auto r = problem.solve(ctx, real{1}, real{1});
    if (!r.status) {
      getErrorStream() << "non convergence of the resolution\n"
                       << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    const auto u0_snapshot = snapshot(problem.getUnknowns(bts));
    const auto u1_snapshot = snapshot(problem.getUnknowns(ets));
    // sanity check: the time step changed the state
    if (maxDiff(u0_snapshot, u1_snapshot) < 1e-12) {
      getErrorStream()
          << "the state at the end of the time step should differ from the "
             "state at its beginning\n";
      success = false;
      return;
    }
    // revert discards the state at the end of the time step: u1 = u0
    problem.revert(ctx) | or_die;
    const auto u1_after_revert = snapshot(problem.getUnknowns(ets));
    if (maxDiff(u0_snapshot, u1_after_revert) > 1e-14) {
      getErrorStream()
          << "revert did not discard the state at the end of the time step\n";
      success = false;
      return;
    }
    // after a revert, solving again the same time step reproduces the same
    // state at the end of the time step
    const auto r2 = problem.solve(ctx, real{1}, real{1});
    if (!r2.status) {
      getErrorStream() << "non convergence of the resolution after revert\n"
                       << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    const auto u1_after_resolved = snapshot(problem.getUnknowns(ets));
    if (maxDiff(u1_snapshot, u1_after_resolved) > 1e-8) {
      getErrorStream()
          << "the state at the end of the time step after revert and a new "
             "resolution differs from the original one\n";
      success = false;
      return;
    }
    // update commits the state at the end of the time step: u0 = u1
    problem.update(ctx) | or_die;
    const auto u0_after_update = snapshot(problem.getUnknowns(bts));
    if (maxDiff(u1_snapshot, u0_after_update) > 1e-14) {
      getErrorStream()
          << "update did not commit the state at the end of the time step\n";
      success = false;
      return;
    }
  }  // end of checkUpdateAndRevert

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  checkRepeatedResolution(ctx, parameters, success);
  if (success) {
    checkUpdateAndRevert(ctx, parameters, success);
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main