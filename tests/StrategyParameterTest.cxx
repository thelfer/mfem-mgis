/*!
 * \file   tests/StrategyParameterTest.cxx
 * \brief  Test of the Strategy parameter of the multi-point constraints: the
 * parameter reads either the name of the strategy or a dictionary whose
 * single key is the name of the strategy and whose value is a dictionary of
 * the method parameters of the strategy, for instance
 * `{"Strategy", dict{{"Elimination", dict{{"Method", "SchurComplement"}}}}}`.
 * The test checks the parsing of the accepted forms, including the
 * MultiplierEstimate parameter of the elimination strategy which selects how
 * the normal contact multipliers are estimated for the friction law, the
 * rejection of the invalid forms and the fact that the methods which are not
 * implemented yet are rejected by the enforcement machinery with a meaningful
 * error message.
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <memory>
#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  // magnitude of the imposed normal displacement at the end of the ramp
  constexpr const auto g_final = mfem_mgis::real(1e-2);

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
  const auto& fed = problem.getFiniteElementDiscretization();
  const auto& factory = mfem_mgis::ConstraintFactory::get();

  // helper: generate a constraint and check the strategy and the method
  auto check = [&](const mfem_mgis::Parameters& params_in, bool should_succeed,
                   mfem_mgis::Strategy expected_strategy,
                   const std::string& expected_method) {
    auto params = params_in;
    // the constraint requires a boundary set, which is irrelevant here
    params.replaceOrInsert("Boundaries", mfem_mgis::list{1, 2});
    auto c = factory.generate(ctx, "ImposedNormalDisplacement", fed, params);
    if (!should_succeed) {
      if (c) {
        mfem_mgis::getErrorStream()
            << "the Strategy parameter should be rejected\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      return;
    }
    if (!c) {
      mfem_mgis::getErrorStream()
          << "the Strategy parameter should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    if (c->getStrategy() != expected_strategy ||
        c->getStrategyMethod() != expected_method) {
      mfem_mgis::getErrorStream()
          << "invalid strategy or method: got '"
          << (c->getStrategy() == mfem_mgis::Strategy::Elimination
                  ? "Elimination"
                  : "LagrangeMultipliers")
          << "' and '" << c->getStrategyMethod() << "', expected '"
          << (expected_strategy == mfem_mgis::Strategy::Elimination
                  ? "Elimination"
                  : "LagrangeMultipliers")
          << "' and '" << expected_method << "'\n";
      success = false;
    }
  };

  // helper: generate a constraint and check the estimate of the normal
  // contact multipliers read by the MultiplierEstimate parameter
  auto checkEstimate = [&](const mfem_mgis::Parameters& params_in,
                           bool should_succeed,
                           const std::string& expected_estimate) {
    auto params = params_in;
    // the constraint requires a boundary set, which is irrelevant here
    params.replaceOrInsert("Boundaries", mfem_mgis::list{1, 2});
    auto c = factory.generate(ctx, "ImposedNormalDisplacement", fed, params);
    if (!should_succeed) {
      if (c) {
        mfem_mgis::getErrorStream()
            << "the MultiplierEstimate parameter should be rejected\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      }
      return;
    }
    if (!c) {
      mfem_mgis::getErrorStream()
          << "the MultiplierEstimate parameter should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    const auto estimate = mfem_mgis::getMethodMultiplierEstimate(ctx, *c);
    if (estimate != expected_estimate) {
      mfem_mgis::getErrorStream()
          << "invalid multiplier estimate: got '" << estimate << "', expected '"
          << expected_estimate << "'\n";
      success = false;
    }
  };

  // the Strategy parameter is absent: the default strategy and default
  // method are used
  check({}, true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_default_method);
  // the plain string form
  check({{"Strategy", "Elimination"}}, true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_default_method);
  check({{"Strategy", "LagrangeMultipliers"}}, true,
        mfem_mgis::Strategy::LagrangeMultipliers,
        mfem_mgis::lagrange_multipliers_method);
  // the dictionary form
  check({{"Strategy",
          mfem_mgis::dict{
              {"Elimination", mfem_mgis::dict{{"Method", "LiftingMap"}}}}}},
        true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_default_method);
  check({{"Strategy", mfem_mgis::dict{{"Elimination", mfem_mgis::dict{}}}}},
        true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_default_method);
  check({{"Strategy",
          mfem_mgis::dict{{"Elimination",
                           mfem_mgis::dict{{"Method", "SchurComplement"}}}}}},
        true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_schur_complement_method);
  check({{"Strategy",
          mfem_mgis::dict{{"LagrangeMultipliers", mfem_mgis::dict{}}}}},
        true, mfem_mgis::Strategy::LagrangeMultipliers,
        mfem_mgis::lagrange_multipliers_method);
  // the resolution parameters of each method
  check({{"Strategy",
          mfem_mgis::dict{
              {"Elimination", mfem_mgis::dict{{"Method", "LiftingMap"},
                                              {"Tolerance", 1e-10},
                                              {"CoarseCoupling", false},
                                              {"MaximumActiveSetIterations", 5},
                                              {"LinearSolver", "CGSolver"}}}}}},
        true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_default_method);
  check({{"Strategy",
          mfem_mgis::dict{
              {"LagrangeMultipliers",
               mfem_mgis::dict{{"MaximumActiveSetIterations", 5},
                               {"LinearSolver", "CGSolver"},
                               {"MultiplierResidualTolerance", 1e-8}}}}}},
        true, mfem_mgis::Strategy::LagrangeMultipliers,
        mfem_mgis::lagrange_multipliers_method);
  // the estimate of the normal contact multipliers of the elimination
  // strategy: the default estimate is Lagged
  checkEstimate({}, true, mfem_mgis::multiplier_estimate_lagged);
  checkEstimate({{"Strategy", "Elimination"}}, true,
                mfem_mgis::multiplier_estimate_lagged);
  checkEstimate(
      {{"Strategy",
        mfem_mgis::dict{{"Elimination",
                         mfem_mgis::dict{{"MultiplierEstimate", "Lagged"}}}}}},
      true, mfem_mgis::multiplier_estimate_lagged);
  checkEstimate(
      {{"Strategy",
        mfem_mgis::dict{{"Elimination", mfem_mgis::dict{{"MultiplierEstimate",
                                                         "NewtonStep"}}}}}},
      true, mfem_mgis::multiplier_estimate_newton_step);
  // the estimate coexists with the other method parameters
  checkEstimate(
      {{"Strategy",
        mfem_mgis::dict{{"Elimination",
                         mfem_mgis::dict{{"Method", "LiftingMap"},
                                         {"Tolerance", 1e-10},
                                         {"MultiplierEstimate", "NewtonStep"},
                                         {"LinearSolver", "CGSolver"}}}}}},
      true, mfem_mgis::multiplier_estimate_newton_step);
  check({{"Strategy",
          mfem_mgis::dict{
              {"Elimination",
               mfem_mgis::dict{
                   {"LinearSolver",
                    mfem_mgis::dict{
                        {"CGSolver",
                         mfem_mgis::dict{{"RelativeTolerance", 1e-12}}}}}}}}}},
        true, mfem_mgis::Strategy::Elimination,
        mfem_mgis::elimination_default_method);
  // the invalid forms
  check({{"Strategy", "Unknown"}}, false, mfem_mgis::Strategy::Elimination,
        std::string{});
  check({{"Strategy", mfem_mgis::list{1, 2}}}, false,
        mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy", mfem_mgis::dict{{"Unknown", mfem_mgis::dict{}}}}}, false,
        mfem_mgis::Strategy::Elimination, std::string{});
  check(
      {{"Strategy", mfem_mgis::dict{{"Elimination",
                                     mfem_mgis::dict{{"Method", "Unknown"}}}}}},
      false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy",
          mfem_mgis::dict{{"Elimination", mfem_mgis::dict{{"Foo", "bar"}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy", mfem_mgis::dict{{"Elimination", "SchurComplement"}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy", mfem_mgis::dict{{"LagrangeMultipliers",
                                       mfem_mgis::dict{{"Foo", 1}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy", mfem_mgis::dict{{"LagrangeMultipliers",
                                       mfem_mgis::dict{{"Method", "KKT"}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy",
          mfem_mgis::dict{{"Elimination", mfem_mgis::dict{}},
                          {"LagrangeMultipliers", mfem_mgis::dict{}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy", mfem_mgis::dict{{"Elimination",
                                       mfem_mgis::dict{{"Tolerance", 0.0}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check(
      {{"Strategy", mfem_mgis::dict{{"Elimination",
                                     mfem_mgis::dict{{"CoarseCoupling", 1}}}}}},
      false, mfem_mgis::Strategy::Elimination, std::string{});
  check(
      {{"Strategy",
        mfem_mgis::dict{{"Elimination",
                         mfem_mgis::dict{{"MaximumActiveSetIterations", 0}}}}}},
      false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy",
          mfem_mgis::dict{{"LagrangeMultipliers",
                           mfem_mgis::dict{{"Method", "KarushKuhnTucker"}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy",
          mfem_mgis::dict{
              {"LagrangeMultipliers",
               mfem_mgis::dict{{"MaximumActiveSetIterations", "x"}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  // the invalid forms of the MultiplierEstimate parameter: the value must be
  // a string reading Lagged or NewtonStep
  checkEstimate(
      {{"Strategy",
        mfem_mgis::dict{
            {"Elimination", mfem_mgis::dict{{"MultiplierEstimate", 1}}}}}},
      false, std::string{});
  checkEstimate(
      {{"Strategy",
        mfem_mgis::dict{{"Elimination",
                         mfem_mgis::dict{{"MultiplierEstimate", "Unknown"}}}}}},
      false, std::string{});
  // the estimate is meaningless for the Lagrange multipliers strategy, whose
  // multipliers are available during the resolution
  checkEstimate(
      {{"Strategy",
        mfem_mgis::dict{{"LagrangeMultipliers",
                         mfem_mgis::dict{{"MultiplierEstimate", "Lagged"}}}}}},
      false, std::string{});
  check(
      {{"Strategy", mfem_mgis::dict{{"LagrangeMultipliers",
                                     mfem_mgis::dict{{"LinearSolver", ""}}}}}},
      false, mfem_mgis::Strategy::Elimination, std::string{});
  check({{"Strategy",
          mfem_mgis::dict{
              {"LagrangeMultipliers",
               mfem_mgis::dict{{"MultiplierResidualTolerance", -1.0}}}}}},
        false, mfem_mgis::Strategy::Elimination, std::string{});
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return 1;
  }
  // the SchurComplement method is parsed but not implemented yet: the
  // enforcement machinery rejects it with a meaningful error message
  {
    auto constrained_problem =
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
    addMaterial(ctx, constrained_problem, parameters) | or_die;
    if (!constrained_problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{
                {"Boundaries", mfem_mgis::list{1, 2}},
                {"Strategy",
                 mfem_mgis::dict{
                     {"Elimination",
                      mfem_mgis::dict{{"Method", "SchurComplement"}}}}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx,
                                           constrained_problem, parameters);
    constrained_problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-10},
              {"AbsoluteTolerance", 1e-14},
              {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto r = constrained_problem.solve(ctx, 0.0, 0.1);
    if (r) {
      mfem_mgis::getErrorStream()
          << "the resolution should fail: the SchurComplement method is not "
             "implemented yet\n";
      success = false;
    } else if (ctx.getErrorMessage().find("not implemented yet") ==
               std::string::npos) {
      mfem_mgis::getErrorStream()
          << "invalid error message: " << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  // the linear solver given by the first constraint is used for the
  // resolution and the prediction, its convergence is checked and its options
  // are taken into account
  auto solve = [&](const std::string& linear_solver,
                   const mfem_mgis::Parameters& options,
                   const mfem_mgis::Parameter& first,
                   const mfem_mgis::Parameter& second, const bool prediction) {
    auto p = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
                 ctx,
                 mfem_mgis::Parameters{
                     {"MeshFileName", parameters.mesh_file},
                     {"FiniteElementFamily", "H1"},
                     {"FiniteElementOrder", parameters.order},
                     {"UnknownsSize", dim},
                     {"NumberOfUniformRefinements", 0},  // faster for testing
                     {"Hypothesis", "PlaneStrain"},
                     {"Parallel", false}}) |
             or_die;
    addMaterial(ctx, p, parameters) | or_die;
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement",
                           {{"Boundaries", mfem_mgis::list{1, 4}},
                            {"Strategy", first}}) |
        or_die;
    p.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        {{"Boundaries", mfem_mgis::list{3}},
         {"Strategy", second},
         {"NormalDisplacement",
          [](const mfem_mgis::real t) noexcept { return g_final * t; }}}) |
        or_die;
    if (prediction) {
      p.setPredictionPolicy(
          {.strategy = mfem_mgis::PredictionStrategy::
               BEGINNING_OF_TIME_STEP_PREDICTION});
    }
    p.setLinearSolver(ctx, linear_solver, options) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto r = p.solve(ctx, 0.0, 1.0);
    return static_cast<bool>(r);
  };
  if (!parameters.parallel) {
    const auto options =
        mfem_mgis::Parameters{{"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 5000}};
    for (const std::string s : {"Elimination", "LagrangeMultipliers"}) {
      const auto direct = mfem_mgis::dict{
          {s, mfem_mgis::dict{{"LinearSolver", "UMFPackSolver"}}}};
      for (const auto prediction : {false, true}) {
        if (!solve("GMRESSolver", options, direct, s, prediction)) {
          mfem_mgis::getErrorStream()
              << "the resolution with a direct linear solver given by the "
                 "constraints failed (strategy "
              << s << ", prediction " << prediction << ")\n"
              << ctx.getErrorMessage() << "\n";
          success = false;
        }
      }
      // the parameters of the resolution must be given by the first constraint
      if (solve("UMFPackSolver", {}, s, direct, false)) {
        mfem_mgis::getErrorStream()
            << "the LinearSolver parameter of the second constraint should be "
               "rejected\n";
        success = false;
      }
      std::ignore = ctx.getErrorMessage();
    }
    const auto iterative = mfem_mgis::dict{
        {"Elimination",
         mfem_mgis::dict{
             {"LinearSolver", mfem_mgis::dict{{"CGSolver", options}}}}}};
    if (!solve("UMFPackSolver", {}, iterative, "Elimination", false)) {
      mfem_mgis::getErrorStream()
          << "the resolution with an iterative linear solver given by the "
             "constraints failed\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return 1;
  }
  mfem_mgis::finalize();
  return 0;
}  // end of main