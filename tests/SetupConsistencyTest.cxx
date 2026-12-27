/*!
 * \file   tests/SetupConsistencyTest.cxx
 * \brief  Test of the consistency checks performed by the nonlinear solver
 * when the problem is set up.
 *
 * The consistency of the nonlinear solver, of the multi-point constraints
 * and of the linear solvers is checked by the nonlinear solver, see
 * `AbstractNonLinearSolver::checkSetup`, which is called by
 * `NonLinearEvolutionProblemImplementationBase::setup` before the setup of
 * the boundary conditions and of the integrators:
 *
 * - the multi-point constraints are enforced only by the `Newton` (default)
 *   and `ConstrainedNewton` nonlinear solvers: the setup fails when the
 *   problem has multi-point constraints and the selected solver does not
 *   enforce them;
 * - the linear solver used for the elimination of the multi-point constraints
 *   must be provided when the main linear solver is iterative, unless the
 *   constraints provide their own;
 * - the `HypreBoomerAMG` preconditioner and the hypre Krylov linear solvers
 *   are rejected for the coupled KKT system of the Lagrange multipliers
 *   route, whose size changes with the active set, see issue #592.
 *
 * The checks are exercised through `setup`, which fails with a descriptive
 * error message when an inconsistent combination is selected, and succeed
 * when the combination is consistent.
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief a non linear evolution problem whose `setup` method is exposed:
   * the consistency checks are performed by the nonlinear solver, see
   * `AbstractNonLinearSolver::checkSetup`, and are exercised through `setup`
   */
  struct LocalNonLinearEvolutionProblem : mfem_mgis::NonLinearEvolutionProblem {
    using mfem_mgis::NonLinearEvolutionProblem::NonLinearEvolutionProblem;
    using mfem_mgis::NonLinearEvolutionProblem::setup;
  };

  /*!
   * \brief add the linear elastic material (lambda = mu = 1) to the problem
   * \param[in, out] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool addMaterial(mgis::Context& ctx,
                   LocalNonLinearEvolutionProblem& problem,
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
   * \brief build a nonlinear evolution problem on the mesh selected by the
   * test parameters
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] nonlinear_solver: name of the nonlinear solver
   * \return the problem, invalid on failure
   */
  std::optional<LocalNonLinearEvolutionProblem> buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const std::string& nonlinear_solver) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    return mfem_mgis::construct<LocalNonLinearEvolutionProblem>(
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
                        {nonlinear_solver, mfem_mgis::Parameters{}}}},
                   {"Parallel", bool(parameters.parallel)}}) |
           or_die;
  }  // end of buildProblem

  /*!
   * \brief add a multi-point constraint enforcing the normal displacement on
   * the bottom boundary (attribute 1)
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] strategy: enforcement strategy of the constraint
   * \return true on success
   */
  bool addConstraint(mgis::Context& ctx,
                     LocalNonLinearEvolutionProblem& problem,
                     std::string_view strategy) {
    return problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}},
                              {"Strategy", std::string{strategy}}});
  }  // end of addConstraint

  /*!
   * \brief set a direct linear solver for the elimination of the multi-point
   * constraints: UMFPack in sequential computations and MUMPS with the
   * symmetry assumption in parallel computations. CGSolver is used as a
   * fallback when no direct solver is available: the consistency check only
   * requires an elimination linear solver to be provided
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   */
  void setDirectEliminationLinearSolver(
      mgis::Context& ctx,
      LocalNonLinearEvolutionProblem& problem,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
#ifdef MFEM_USE_MPI
    if (parameters.parallel != 0) {
#ifdef MFEM_USE_MUMPS
      problem.setEliminationLinearSolver(ctx, "MUMPSSolver",
                                         {{"Symmetric", true}}) |
          or_die;
#else
      problem.setEliminationLinearSolver(ctx, "CGSolver",
                                         {{"VerbosityLevel", 0}}) |
          or_die;
#endif /* MFEM_USE_MUMPS */
      return;
    }
#endif /* MFEM_USE_MPI */
#ifdef MFEM_USE_SUITESPARSE
    problem.setEliminationLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
#else
    problem.setEliminationLinearSolver(ctx, "CGSolver",
                                       {{"VerbosityLevel", 0}}) |
        or_die;
#endif /* MFEM_USE_SUITESPARSE */
  }  // end of setDirectEliminationLinearSolver

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  // the multi-point constraints are enforced only by the `Newton` (default)
  // and `ConstrainedNewton` nonlinear solvers: the setup fails when the
  // problem has multi-point constraints and the selected solver does not
  // enforce them
  {
    auto problem =
        buildProblem(ctx, parameters, "UnconstrainedNewton") | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!addConstraint(ctx, problem, "Elimination")) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    const auto msg = ctx.getErrorMessage();
    if (setup_ok) {
      mfem_mgis::getErrorStream()
          << "the setup should fail: the multi-point constraints are not "
             "enforced by the UnconstrainedNewton solver\n";
      success = false;
    } else if (msg.find("multi-point constraints are enforced only by the "
                        "'Newton'") == std::string::npos) {
      mfem_mgis::getErrorStream() << "invalid error message: " << msg << "\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "the setup fails when the constraints are not enforced by the "
             "selected nonlinear solver: "
          << msg << "\n";
    }
    ctx.clearErrorMessages();
  }
  // the same problem with a solver which enforces the multi-point
  // constraints: the setup succeeds
  {
    auto problem =
        buildProblem(ctx, parameters, parameters.nonlinear_solver) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!addConstraint(ctx, problem, "Elimination")) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (!problem.setup(ctx, 0.0, 1.0)) {
      mfem_mgis::getErrorStream()
          << "the setup should succeed: the constraints are enforced by the "
          << parameters.nonlinear_solver << " solver\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    ctx.clearErrorMessages();
  }
  // the linear solver used for the elimination of the multi-point constraints
  // must be provided when the main linear solver is iterative
  {
    auto problem =
        buildProblem(ctx, parameters, parameters.nonlinear_solver) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!addConstraint(ctx, problem, "Elimination")) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    problem.setLinearSolver(ctx, "CGSolver", {{"VerbosityLevel", 0}}) | or_die;
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    const auto msg = ctx.getErrorMessage();
    if (setup_ok) {
      mfem_mgis::getErrorStream()
          << "the setup should fail: no elimination linear solver is provided "
             "for the iterative main linear solver\n";
      success = false;
    } else if (msg.find("must be provided when the main linear solver is "
                        "iterative") == std::string::npos) {
      mfem_mgis::getErrorStream() << "invalid error message: " << msg << "\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "the setup fails when the elimination route is left to an "
             "iterative linear solver: "
          << msg << "\n";
    }
    ctx.clearErrorMessages();
  }
  // the same problem with an elimination linear solver: the setup succeeds
  {
    auto problem =
        buildProblem(ctx, parameters, parameters.nonlinear_solver) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!addConstraint(ctx, problem, "Elimination")) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    problem.setLinearSolver(ctx, "CGSolver", {{"VerbosityLevel", 0}}) | or_die;
    setDirectEliminationLinearSolver(ctx, problem, parameters);
    if (!problem.setup(ctx, 0.0, 1.0)) {
      mfem_mgis::getErrorStream()
          << "the setup should succeed: an elimination linear solver is "
             "provided\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    ctx.clearErrorMessages();
  }
#ifdef MFEM_USE_MPI
  // the coupled KKT system of the Lagrange multipliers route changes size
  // with the active set: the solvers whose internal vectors are allocated
  // once are rejected, see issue #592. These checks are only reachable in
  // parallel computations, where the hypre solvers are registered
  if (parameters.parallel != 0) {
    auto& f = mfem_mgis::LinearSolverFactory<true>::getFactory();
    // the options of the BoomerAMG preconditioner describe the unknowns of
    // the finite element space: the preconditioner is rejected for the
    // coupled system, which also has the rows of the multipliers
    {
      auto problem =
          buildProblem(ctx, parameters, parameters.nonlinear_solver) | or_die;
      addMaterial(ctx, problem, parameters) | or_die;
      if (!addConstraint(ctx, problem, "LagrangeMultipliers")) {
        mfem_mgis::getErrorStream()
            << "the multi-point constraint should be accepted\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      }
      auto handler =
          f.generate(ctx, "HypreFGMRES",
                     problem.getFiniteElementDiscretization()
                         .getFiniteElementSpace<true>(),
                     {{"VerbosityLevel", 0},
                      {"Tolerance", 1e-12},
                      {"MaximumNumberOfIterations", 100},
                      {"Preconditioner",
                       mfem_mgis::Parameters{{"Name", "HypreBoomerAMG"}}}});
      if (isInvalid(handler)) {
        mfem_mgis::getErrorStream()
            << "the HypreFGMRES solver with the HypreBoomerAMG preconditioner "
               "should be generated\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      } else {
        problem.setLinearSolver(ctx, std::move(handler)) | or_die;
        const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
        const auto msg = ctx.getErrorMessage();
        if (setup_ok) {
          mfem_mgis::getErrorStream()
              << "the setup should fail: the HypreBoomerAMG preconditioner is "
                 "not compatible with the coupled KKT system\n";
          success = false;
        } else if (msg.find("HypreBoomerAMG can't be used") ==
                   std::string::npos) {
          mfem_mgis::getErrorStream()
              << "invalid error message: " << msg << "\n";
          success = false;
        } else {
          mfem_mgis::getOutputStream()
              << "the setup rejects the HypreBoomerAMG preconditioner for the "
                 "coupled route: "
              << msg << "\n";
        }
        ctx.clearErrorMessages();
      }
    }
    // the hypre Krylov solvers allocate their internal vectors once, at the
    // first setup: they are rejected for the coupled route, whose size
    // changes with the active set, see issue #592
    {
      auto problem =
          buildProblem(ctx, parameters, parameters.nonlinear_solver) | or_die;
      addMaterial(ctx, problem, parameters) | or_die;
      if (!addConstraint(ctx, problem, "LagrangeMultipliers")) {
        mfem_mgis::getErrorStream()
            << "the multi-point constraint should be accepted\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      }
      auto handler = f.generate(ctx, "HyprePCG",
                                problem.getFiniteElementDiscretization()
                                    .getFiniteElementSpace<true>(),
                                {{"VerbosityLevel", 0},
                                 {"Tolerance", 1e-12},
                                 {"MaximumNumberOfIterations", 100}});
      if (isInvalid(handler)) {
        mfem_mgis::getErrorStream()
            << "the HyprePCG solver should be generated\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      } else {
        problem.setLinearSolver(ctx, std::move(handler)) | or_die;
        const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
        const auto msg = ctx.getErrorMessage();
        if (setup_ok) {
          mfem_mgis::getErrorStream()
              << "the setup should fail: the hypre Krylov solvers are not "
                 "compatible with the coupled KKT system, see issue #592\n";
          success = false;
        } else if (msg.find("hypre Krylov linear solvers can't be used") ==
                   std::string::npos) {
          mfem_mgis::getErrorStream()
              << "invalid error message: " << msg << "\n";
          success = false;
        } else {
          mfem_mgis::getOutputStream()
              << "the setup rejects the hypre Krylov solvers for the coupled "
                 "route: "
              << msg << "\n";
        }
        ctx.clearErrorMessages();
      }
    }
#ifdef MFEM_USE_MUMPS
    // a direct linear solver is compatible with the coupled route: the setup
    // succeeds
    {
      auto problem =
          buildProblem(ctx, parameters, parameters.nonlinear_solver) | or_die;
      addMaterial(ctx, problem, parameters) | or_die;
      if (!addConstraint(ctx, problem, "LagrangeMultipliers")) {
        mfem_mgis::getErrorStream()
            << "the multi-point constraint should be accepted\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      }
      auto handler = f.generate(ctx, "MUMPSSolver",
                                problem.getFiniteElementDiscretization()
                                    .getFiniteElementSpace<true>(),
                                {{"Symmetric", true}});
      if (isInvalid(handler)) {
        mfem_mgis::getErrorStream() << "the MUMPSSolver should be generated\n"
                                    << ctx.getErrorMessage() << "\n";
        success = false;
      } else {
        problem.setLinearSolver(ctx, std::move(handler)) | or_die;
        if (!problem.setup(ctx, 0.0, 1.0)) {
          mfem_mgis::getErrorStream()
              << "the setup should succeed: the coupled route is solved with "
                 "a direct linear solver\n"
              << ctx.getErrorMessage() << "\n";
          success = false;
        }
        ctx.clearErrorMessages();
      }
    }
#endif /* MFEM_USE_MUMPS */
  }
#endif /* MFEM_USE_MPI */
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main