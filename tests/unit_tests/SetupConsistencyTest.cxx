/*!
 * \file   tests/unit_tests/SetupConsistencyTest.cxx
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
 * - the `HypreBoomerAMG` preconditioner is rejected for the coupled KKT
 *   system of the Lagrange multipliers route; the hypre Krylov linear solvers
 *   built by the factory are wrapped in a `RebuildingLinearSolver`, which
 *   rebuilds them and their preconditioner when the size of the system
 *   changes, hence they are accepted for the coupled route, see issues #592
 *   and #610.
 *
 * The checks are exercised through `setup`, which fails with a descriptive
 * error message when an inconsistent combination is selected, and succeed
 * when the combination is consistent.
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/RebuildingLinearSolver.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

//! \brief test parameters, filled by main
mfem_mgis::unit_tests::TestParameters test_parameters;

/*!
 * \brief a non linear evolution problem whose `setup` method is exposed: the
 * consistency checks are performed by the nonlinear solver, see
 * `AbstractNonLinearSolver::checkSetup`, and are exercised through `setup`
 */
struct LocalNonLinearEvolutionProblem
    : mfem_mgis::NonLinearEvolutionProblem {
  using mfem_mgis::NonLinearEvolutionProblem::NonLinearEvolutionProblem;
  using mfem_mgis::NonLinearEvolutionProblem::setup;
};

/*!
 * \brief add the linear elastic material (lambda = mu = 1) to the problem
 * \param[in, out] ctx: execution context
 * \param[in] problem: non linear evolution problem
 * \return true on success
 */
static bool addMaterial(mgis::Context& ctx,
                        LocalNonLinearEvolutionProblem& problem) {
  auto or_die = ctx.getFatalFailureHandler();
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, test_parameters.library,
                                 test_parameters.behaviour) |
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
 * \param[in] nonlinear_solver: name of the nonlinear solver
 * \return the problem
 */
static LocalNonLinearEvolutionProblem buildProblem(
    mgis::Context& ctx, std::string_view nonlinear_solver) {
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  return mfem_mgis::construct<LocalNonLinearEvolutionProblem>(
             ctx,
             mfem_mgis::Parameters{
                 {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {16, 16})},
                 {"FiniteElementFamily", "H1"},
                 {"FiniteElementOrder", test_parameters.order},
                 {"UnknownsSize", dim},
                 {"NumberOfUniformRefinements", 0},  // faster for testing
                 {"Hypothesis", "PlaneStrain"},
                 {"NonLinearSolver",
                  mfem_mgis::Parameters{
                      {std::string{nonlinear_solver},
                       mfem_mgis::Parameters{}}}},
                 {"Parallel", bool(test_parameters.parallel)}}) |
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
static bool addConstraint(mgis::Context& ctx,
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
 */
static void setDirectEliminationLinearSolver(
    mgis::Context& ctx, LocalNonLinearEvolutionProblem& problem) {
  auto or_die = ctx.getFatalFailureHandler();
#ifdef MFEM_USE_MPI
  if (test_parameters.parallel != 0) {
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
  problem.setEliminationLinearSolver(ctx, "CGSolver", {{"VerbosityLevel", 0}}) |
      or_die;
#endif /* MFEM_USE_SUITESPARSE */
}  // end of setDirectEliminationLinearSolver

struct SetupConsistencyTest final : public tfel::tests::TestCase {
  SetupConsistencyTest()
      : tfel::tests::TestCase("MFEMMGIS", "SetupConsistencyTest") {
  }  // end of SetupConsistencyTest
  tfel::tests::TestResult execute() override {
    auto ctx = mgis::Context{};
    // the multi-point constraints are enforced only by the `Newton`
    // (default) and `ConstrainedNewton` nonlinear solvers: the setup fails
    // when the problem has multi-point constraints and the selected solver
    // does not enforce them
    this->checkNonEnforcingSolver(ctx);
    // the same problem with a solver which enforces the multi-point
    // constraints: the setup succeeds
    this->checkEnforcingSolver(ctx);
    // the linear solver used for the elimination of the multi-point
    // constraints must be provided when the main linear solver is iterative
    this->checkEliminationLinearSolver(ctx);
#ifdef MFEM_USE_MPI
    // the coupled KKT system of the Lagrange multipliers route changes size
    // with the active set: the HypreBoomerAMG preconditioner is rejected,
    // while the hypre Krylov solvers built by the factory are wrapped in a
    // RebuildingLinearSolver and hence accepted, see issues #592 and #610.
    // These checks are only reachable in parallel computations, where the
    // hypre solvers are registered
    if (test_parameters.parallel != 0) {
      this->checkCoupledKKTSystem(ctx);
    }
#endif /* MFEM_USE_MPI */
    mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
    return this->result;
  }  // end of execute

 private:
  /*!
   * \brief the setup fails when the multi-point constraints are not enforced
   * by the selected nonlinear solver, and succeeds when they are
   * \param[in, out] ctx: execution context
   */
  void checkNonEnforcingSolver(mgis::Context& ctx);
  /*!
   * \brief the setup succeeds when the multi-point constraints are enforced
   * by the selected nonlinear solver
   * \param[in, out] ctx: execution context
   */
  void checkEnforcingSolver(mgis::Context& ctx);
  /*!
   * \brief the setup fails when no elimination linear solver is provided for
   * an iterative main linear solver, and succeeds when one is provided
   * \param[in, out] ctx: execution context
   */
  void checkEliminationLinearSolver(mgis::Context& ctx);
#ifdef MFEM_USE_MPI
  /*!
   * \brief the coupled KKT system of the Lagrange multipliers route rejects
   * the `HypreBoomerAMG` preconditioner, accepts the hypre Krylov solvers
   * built by the factory, which are wrapped in a `RebuildingLinearSolver`,
   * and accepts a direct linear solver, see issues #592 and #610
   * \param[in, out] ctx: execution context
   */
  void checkCoupledKKTSystem(mgis::Context& ctx);
#endif /* MFEM_USE_MPI */
};  // end of struct SetupConsistencyTest

void SetupConsistencyTest::checkNonEnforcingSolver(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto problem = buildProblem(ctx, "UnconstrainedNewton");
  addMaterial(ctx, problem);
  TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "Elimination"));
  const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
  const auto msg = ctx.getErrorMessage();
  if (setup_ok) {
    getErrorStream()
        << "the setup should fail: the multi-point constraints are not "
           "enforced by the UnconstrainedNewton solver\n";
  } else if (msg.find("multi-point constraints are enforced only by the "
                      "'Newton'") == std::string::npos) {
    getErrorStream() << "invalid error message: " << msg << "\n";
  } else {
    getOutputStream()
        << "the setup fails when the constraints are not enforced by the "
           "selected nonlinear solver: "
        << msg << "\n";
  }
  TFEL_TESTS_CHECK(!setup_ok);
  TFEL_TESTS_CHECK(msg.find("multi-point constraints are enforced only by "
                            "the 'Newton'") != std::string::npos);
  ctx.clearErrorMessages();
}  // end of checkNonEnforcingSolver

void SetupConsistencyTest::checkEnforcingSolver(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto problem = buildProblem(ctx, test_parameters.nonlinear_solver);
  addMaterial(ctx, problem);
  TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "Elimination"));
  const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
  if (!setup_ok) {
    getErrorStream() << "the setup should succeed: the constraints are "
                        "enforced by the "
                     << test_parameters.nonlinear_solver << " solver\n"
                     << ctx.getErrorMessage() << "\n";
  }
  TFEL_TESTS_CHECK(setup_ok);
  ctx.clearErrorMessages();
}  // end of checkEnforcingSolver

void SetupConsistencyTest::checkEliminationLinearSolver(mgis::Context& ctx) {
  using namespace mfem_mgis;
  {
    auto problem = buildProblem(ctx, test_parameters.nonlinear_solver);
    addMaterial(ctx, problem);
    TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "Elimination"));
    TFEL_TESTS_ASSERT(
        problem.setLinearSolver(ctx, "CGSolver", {{"VerbosityLevel", 0}}));
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    const auto msg = ctx.getErrorMessage();
    if (setup_ok) {
      getErrorStream()
          << "the setup should fail: no elimination linear solver is provided "
             "for the iterative main linear solver\n";
    } else if (msg.find("must be provided when the main linear solver is "
                        "iterative") == std::string::npos) {
      getErrorStream() << "invalid error message: " << msg << "\n";
    } else {
      getOutputStream()
          << "the setup fails when the elimination route is left to an "
             "iterative linear solver: "
          << msg << "\n";
    }
    TFEL_TESTS_CHECK(!setup_ok);
    TFEL_TESTS_CHECK(msg.find("must be provided when the main linear solver "
                              "is iterative") != std::string::npos);
    ctx.clearErrorMessages();
  }
  {
    auto problem = buildProblem(ctx, test_parameters.nonlinear_solver);
    addMaterial(ctx, problem);
    TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "Elimination"));
    TFEL_TESTS_ASSERT(
        problem.setLinearSolver(ctx, "CGSolver", {{"VerbosityLevel", 0}}));
    setDirectEliminationLinearSolver(ctx, problem);
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    if (!setup_ok) {
      getErrorStream() << "the setup should succeed: an elimination linear "
                          "solver is provided\n"
                       << ctx.getErrorMessage() << "\n";
    }
    TFEL_TESTS_CHECK(setup_ok);
    ctx.clearErrorMessages();
  }
}  // end of checkEliminationLinearSolver

#ifdef MFEM_USE_MPI
void SetupConsistencyTest::checkCoupledKKTSystem(mgis::Context& ctx) {
  using namespace mfem_mgis;
  auto& f = LinearSolverFactory<true>::getFactory();
  // the options of the BoomerAMG preconditioner describe the unknowns of the
  // finite element space: the preconditioner is rejected for the coupled
  // system, which also has the rows of the multipliers
  {
    auto problem = buildProblem(ctx, test_parameters.nonlinear_solver);
    addMaterial(ctx, problem);
    TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "LagrangeMultipliers"));
    auto handler =
        f.generate(ctx, "HypreFGMRES",
                   problem.getFiniteElementDiscretization()
                       .getFiniteElementSpace<true>(),
                   {{"VerbosityLevel", 0},
                    {"Tolerance", 1e-12},
                    {"MaximumNumberOfIterations", 100},
                    {"Preconditioner",
                     Parameters{{"Name", "HypreBoomerAMG"}}}});
    TFEL_TESTS_ASSERT(isValid(handler));
    TFEL_TESTS_ASSERT(
        problem.setLinearSolver(ctx, std::move(handler)));
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    const auto msg = ctx.getErrorMessage();
    if (setup_ok) {
      getErrorStream()
          << "the setup should fail: the HypreBoomerAMG preconditioner is "
             "not compatible with the coupled KKT system\n";
    } else if (msg.find("HypreBoomerAMG can't be used") ==
               std::string::npos) {
      getErrorStream() << "invalid error message: " << msg << "\n";
    } else {
      getOutputStream()
          << "the setup rejects the HypreBoomerAMG preconditioner for the "
             "coupled route: "
          << msg << "\n";
    }
    TFEL_TESTS_CHECK(!setup_ok);
    TFEL_TESTS_CHECK(msg.find("HypreBoomerAMG can't be used") !=
                     std::string::npos);
    ctx.clearErrorMessages();
  }
  // the hypre Krylov solvers built by the factory are wrapped in a
  // RebuildingLinearSolver, which rebuilds them and their preconditioner
  // when the size of the coupled KKT system changes, hence they are accepted
  // for the coupled route, see issue #610
  {
    auto problem = buildProblem(ctx, test_parameters.nonlinear_solver);
    addMaterial(ctx, problem);
    TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "LagrangeMultipliers"));
    auto handler = f.generate(ctx, "HyprePCG",
                              problem.getFiniteElementDiscretization()
                                  .getFiniteElementSpace<true>(),
                              {{"VerbosityLevel", 0},
                               {"Tolerance", 1e-12},
                               {"MaximumNumberOfIterations", 100}});
    TFEL_TESTS_ASSERT(isValid(handler));
    // the generated solver is wrapped so that it can be rebuilt when the
    // size of the system changes
    TFEL_TESTS_CHECK(dynamic_cast<RebuildingLinearSolver*>(
                         handler.linear_solver.get()) != nullptr);
    TFEL_TESTS_ASSERT(problem.setLinearSolver(ctx, std::move(handler)));
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    if (!setup_ok) {
      getErrorStream()
          << "the setup should succeed: the hypre Krylov solvers built by the "
             "factory are rebuilt when the size of the coupled KKT system "
             "changes, see issue #610\n"
       << ctx.getErrorMessage() << "\n";
    }
    TFEL_TESTS_CHECK(setup_ok);
    ctx.clearErrorMessages();
  }
#ifdef MFEM_USE_MUMPS
  // a direct linear solver is compatible with the coupled route: the setup
  // succeeds
  {
    auto problem = buildProblem(ctx, test_parameters.nonlinear_solver);
    addMaterial(ctx, problem);
    TFEL_TESTS_ASSERT(addConstraint(ctx, problem, "LagrangeMultipliers"));
    auto handler = f.generate(ctx, "MUMPSSolver",
                              problem.getFiniteElementDiscretization()
                                  .getFiniteElementSpace<true>(),
                              {{"Symmetric", true}});
    TFEL_TESTS_ASSERT(isValid(handler));
    TFEL_TESTS_ASSERT(problem.setLinearSolver(ctx, std::move(handler)));
    const auto setup_ok = problem.setup(ctx, 0.0, 1.0);
    if (!setup_ok) {
      getErrorStream()
          << "the setup should succeed: the coupled route is solved with a "
             "direct linear solver\n"
          << ctx.getErrorMessage() << "\n";
    }
    TFEL_TESTS_CHECK(setup_ok);
    ctx.clearErrorMessages();
  }
#endif /* MFEM_USE_MUMPS */
}  // end of checkCoupledKKTSystem
#endif /* MFEM_USE_MPI */

TFEL_TESTS_GENERATE_PROXY(SetupConsistencyTest, "SetupConsistencyTest");

int main(int argc, char** argv) {
  //
  mfem_mgis::initialize(argc, argv);
  //
  mfem_mgis::unit_tests::parseCommandLineOptions(test_parameters, argc,
                                                 argv, false);
  //
  auto& m = tfel::tests::TestManager::getTestManager();
#ifdef MFEM_USE_MPI
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    m.addTestOutput(std::cout);
    m.addXMLTestOutput("SetupConsistencyTest.xml");
  }
#else
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("SetupConsistencyTest.xml");
#endif /* MFEM_USE_MPI */
  //
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main