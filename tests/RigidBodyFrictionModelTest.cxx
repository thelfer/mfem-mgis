/*!
 * \file   tests/RigidBodyFrictionModelTest.cxx
 * \brief  Test of the FrictionModel parameter of the
 * RigidBodyUnilateralContact constraint: the value of the parameter is a
 * dictionary with a single key, the name of the friction model, associated
 * with a dictionary of the parameters of the model, as extracted by
 * extractFactoryArgument. The only valid key is currently Coulomb and its
 * dictionary accepts the required FrictionCoefficient key, associated with a
 * strictly positive value, the optional Method key, selecting the friction
 * resolution method among FrictionForce, FixedMultiplier, Regularized,
 * SemiSmoothNewton, PrimalDualActiveSet and AugmentedLagrangian, the
 * Regularization key,
 * associated with a strictly positive value, which is the regularization
 * parameter of the friction cone, required for the Regularized and
 * PrimalDualActiveSet methods, the TangentialStiffness key, associated with
 * a strictly positive value, which is the tangential stiffness of the
 * elastic-plastic predictor of the PrimalDualActiveSet method, required for
 * it, the TangentialMultiplier key, selecting the treatment of the
 * tangential multipliers of the SemiSmoothNewton method among Eliminated and
 * Prescribed, the PenaltyStrategy key, selecting the contact penalty scheme
 * of the AugmentedLagrangian method among Adaptive and FixedFactor, and the
 * PenaltyFactor key, associated with a strictly positive value, which is the
 * factor of the element stiffness estimates required for the FixedFactor
 * strategy. The resolution tests are in RigidBodyFrictionTest and
 * RigidBodyFrictionForceTest.
 * \author Thomas Helfer
 * \date   12/12/2026
 */

#include <memory>
#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  constexpr const auto g0 = mfem_mgis::real(0.01);
  constexpr const auto v = mfem_mgis::real(0.03);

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
  const auto& fed = problem.getFiniteElementDiscretization();

  // helper: build the constraint and check the friction model, coefficient
  // and resolution method
  auto check = [&](const mfem_mgis::Parameters& params, bool should_succeed,
                   const std::string& expected_model,
                   mfem_mgis::real expected_coefficient,
                   const std::string& expected_method,
                   const std::string& expected_tangential_multiplier =
                       std::string{},
                   mfem_mgis::real expected_tangential_stiffness = 0.0,
                   const std::string& expected_penalty_strategy = std::string{},
                   mfem_mgis::real expected_penalty_factor = 0.0,
                   const std::string& expected_acceleration = std::string{}) {
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(ctx, fed,
                                                                      params);
    if (!should_succeed) {
      if (contact) {
        mfem_mgis::getErrorStream()
            << "the FrictionModel parameter should be rejected\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      }
      return;
    }
    if (!contact) {
      mfem_mgis::getErrorStream()
          << "the FrictionModel parameter should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    if (contact->getFrictionModel() != expected_model ||
        contact->getFrictionCoefficient() != expected_coefficient) {
      mfem_mgis::getErrorStream()
          << "invalid friction model: got '" << contact->getFrictionModel()
          << "' and " << contact->getFrictionCoefficient() << ", expected '"
          << expected_model << "' and " << expected_coefficient << "\n";
      success = false;
    }
    if (contact->getFrictionMethod() != expected_method) {
      mfem_mgis::getErrorStream()
          << "invalid friction method: got '" << contact->getFrictionMethod()
          << "', expected '" << expected_method << "'\n";
      success = false;
    }
    if (contact->getTangentialStiffness() != expected_tangential_stiffness) {
      mfem_mgis::getErrorStream()
          << "invalid tangential stiffness: got "
          << contact->getTangentialStiffness() << ", expected "
          << expected_tangential_stiffness << "\n";
      success = false;
    }
    if (!expected_tangential_multiplier.empty() &&
        contact->getFrictionTangentialMultiplier() !=
            expected_tangential_multiplier) {
      mfem_mgis::getErrorStream()
          << "invalid tangential multiplier treatment: got '"
          << contact->getFrictionTangentialMultiplier() << "', expected '"
          << expected_tangential_multiplier << "'\n";
      success = false;
    }
    if (!expected_penalty_strategy.empty() &&
        contact->getPenaltyStrategy() != expected_penalty_strategy) {
      mfem_mgis::getErrorStream()
          << "invalid penalty strategy: got '" << contact->getPenaltyStrategy()
          << "', expected '" << expected_penalty_strategy << "'\n";
      success = false;
    }
    if (contact->getPenaltyFactor() != expected_penalty_factor) {
      mfem_mgis::getErrorStream()
          << "invalid penalty factor: got " << contact->getPenaltyFactor()
          << ", expected " << expected_penalty_factor << "\n";
      success = false;
    }
    if (!expected_acceleration.empty() &&
        contact->getAcceleration() != expected_acceleration) {
      mfem_mgis::getErrorStream()
          << "invalid acceleration: got '" << contact->getAcceleration()
          << "', expected '" << expected_acceleration << "'\n";
      success = false;
    }
  };

  // the contact is frictionless when the parameter is absent
  check({{"Boundaries", mfem_mgis::list{4}}}, true, std::string{}, 0.0,
        "FrictionForce");
  // the Coulomb friction model is accepted
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "FrictionForce");
  // the friction resolution method is selected by the Method parameter
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "FrictionForce"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "FrictionForce");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "FixedMultiplier"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "FixedMultiplier");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "Regularized"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Regularization", 1e-3}}}}}},
        true, "Coulomb", 0.7, "Regularized");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "SemiSmoothNewton"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "SemiSmoothNewton", "Eliminated");
  // the treatment of the tangential multipliers of the SemiSmoothNewton
  // method is selected by the TangentialMultiplier parameter
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "SemiSmoothNewton"},
                               {"FrictionCoefficient", 0.7},
                               {"TangentialMultiplier", "Prescribed"}}}}}},
        true, "Coulomb", 0.7, "SemiSmoothNewton", "Prescribed");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "SemiSmoothNewton"},
                               {"FrictionCoefficient", 0.7},
                               {"TangentialMultiplier", "Eliminated"}}}}}},
        true, "Coulomb", 0.7, "SemiSmoothNewton", "Eliminated");
  // the PrimalDualActiveSet method requires the TangentialStiffness and
  // Regularization parameters of its elastic-plastic predictor
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "PrimalDualActiveSet"},
                                          {"FrictionCoefficient", 0.7},
                                          {"TangentialStiffness", 30.0},
                                          {"Regularization", 1e-3}}}}}},
        true, "Coulomb", 0.7, "PrimalDualActiveSet", std::string{}, 30.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "PrimalDualActiveSet"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Regularization", 1e-3}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "PrimalDualActiveSet"},
                                          {"FrictionCoefficient", 0.7},
                                          {"TangentialStiffness", 30.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "PrimalDualActiveSet"},
                                          {"FrictionCoefficient", 0.7},
                                          {"TangentialStiffness", -1.0},
                                          {"Regularization", 1e-3}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "PrimalDualActiveSet"},
                                          {"FrictionCoefficient", 0.7},
                                          {"TangentialStiffness", "x"},
                                          {"Regularization", 1e-3}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the ElasticPlastic method is not user-selectable: it is the internal
  // elastic-plastic predictor of the PrimalDualActiveSet method
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "ElasticPlastic"},
                                          {"FrictionCoefficient", 0.7},
                                          {"TangentialStiffness", 30.0},
                                          {"Regularization", 1e-3}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the AugmentedLagrangian method resolves the contact and the friction by
  // the Uzawa iteration of the augmented Lagrangian method: the normal and
  // tangential contact stiffnesses of the iteration are estimated from the
  // jacobian of the problem, hence no additional parameter is required, and
  // the outer iteration is accelerated by default with the UAnderson method
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        std::string{}, 0.0, "UAnderson");
  // the PenaltyStrategy parameter selects the contact penalty scheme of the
  // AugmentedLagrangian method: Adaptive (the default) samples the penalty
  // from the contact compliance, FixedFactor fixes it at the PenaltyFactor
  // times the element stiffness estimates
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyStrategy", "Adaptive"}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        "Adaptive", 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyStrategy", "FixedFactor"},
                                          {"PenaltyFactor", 100.0}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        "FixedFactor", 100.0);
  // the FixedFactor strategy requires the PenaltyFactor parameter
  check(
      {{"Boundaries", mfem_mgis::list{4}},
       {"FrictionModel",
        mfem_mgis::dict{
            {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                        {"FrictionCoefficient", 0.7},
                                        {"PenaltyStrategy", "FixedFactor"}}}}}},
      false, std::string{}, 0.0, std::string{});
  // the PenaltyFactor parameter requires the FixedFactor strategy
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyFactor", 100.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the invalid forms of the penalty parameters
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyStrategy", "Bogus"}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyStrategy", "FixedFactor"},
                                          {"PenaltyFactor", -1.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyStrategy", "FixedFactor"},
                                          {"PenaltyFactor", "x"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the penalty parameters are rejected for the other friction resolution
  // methods
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "FrictionForce"},
                                          {"FrictionCoefficient", 0.7},
                                          {"PenaltyStrategy", "Adaptive"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the Acceleration parameter selects the fixed-point acceleration of the
  // outer Uzawa iteration of the AugmentedLagrangian method: CrossSecant and
  // UAnderson extrapolate the sequence of lagged reactions toward its fixed
  // point
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Acceleration", "CrossSecant"}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        std::string{}, 0.0, "CrossSecant");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Acceleration", "UAnderson"}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        std::string{}, 0.0, "UAnderson");
  // an invalid acceleration is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Acceleration", "Bogus"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the acceleration is rejected for the other friction resolution methods
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "FrictionForce"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Acceleration", "CrossSecant"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the AndersonMethodOrder and AndersonAlternance parameters tune the
  // UAnderson acceleration: the method order is the number of stored iterates
  // combined and the alternance order is the mixing period. They are accepted
  // with the UAnderson acceleration, read leniently (integer or real)
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "UAnderson"},
                               {"AndersonMethodOrder", 3},
                               {"AndersonAlternance", 2}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        std::string{}, 0.0, "UAnderson");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "UAnderson"},
                               {"AndersonMethodOrder", 3.0},
                               {"AndersonAlternance", 2.0}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", std::string{}, 0.0,
        std::string{}, 0.0, "UAnderson");
  // the Anderson parameters are rejected when the acceleration is not
  // UAnderson, or when they are not integers greater than or equal to one
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "CrossSecant"},
                               {"AndersonMethodOrder", 3}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "None"},
                               {"AndersonMethodOrder", 3}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "UAnderson"},
                               {"AndersonMethodOrder", 0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "UAnderson"},
                               {"AndersonAlternance", -1}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "UAnderson"},
                               {"AndersonMethodOrder", "x"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the acceleration algorithms of the factory are accepted by the
  // Acceleration parameter, and an unknown algorithm is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Steffensen"}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Castem"}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Foo"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the AccelerationTrigger, AccelerationPeriod and AccelerationEpsilon
  // parameters tune the acceleration algorithms: they are accepted when an
  // acceleration is selected and rejected otherwise
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Steffensen"},
                               {"AccelerationTrigger", 4}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Castem"},
                               {"AccelerationPeriod", 3}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "CrossSecant"},
                               {"AccelerationEpsilon", 1e-6}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "None"},
                               {"AccelerationTrigger", 4}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "FrictionForce"},
                               {"FrictionCoefficient", 0.7},
                               {"AccelerationTrigger", 4}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Steffensen"},
                               {"AccelerationTrigger", 0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"Acceleration", "Steffensen"},
                               {"AccelerationEpsilon", -1.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the UzawaTolerance parameter sets the convergence criterion of the outer
  // Uzawa iteration of the AugmentedLagrangian method: it is a strictly
  // positive real, accepted with the method and rejected for the others
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"UzawaTolerance", 1e-8}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "FrictionForce"},
                               {"FrictionCoefficient", 0.7},
                               {"UzawaTolerance", 1e-8}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"UzawaTolerance", 0.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"UzawaTolerance", "x"}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the invalid forms
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Viscous", mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", mfem_mgis::dict{}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{{"Coulomb", mfem_mgis::dict{{"Coefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                                          {"Other", 1.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check(
      {{"Boundaries", mfem_mgis::list{4}},
       {"FrictionModel",
        mfem_mgis::dict{
            {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                                        {"TangentialMultiplier", "Bogus"}}}}}},
      false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                                          {"TangentialMultiplier", 1.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", -0.5}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", "x"}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", 0.7}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", 0.7}}},
         {"Extra", 1.0}},
        false, std::string{}, 0.0, std::string{});
  // an invalid Method value is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InvalidMethod"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  // a non-string Method value is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", 1.0},
                                          {"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the Regularized method requires the Regularization parameter
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "Regularized"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  // a non-positive Regularization value is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "Regularized"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Regularization", -1.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  // a non-real Regularization value is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "Regularized"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Regularization", "x"}}}}}},
        false, std::string{}, 0.0, std::string{});
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return 1;
  }
  // the FixedMultiplier friction resolution method is supported only by
  // the LagrangeMultipliers strategy: the enforcement machinery rejects a
  // contact involving it with another strategy
  {
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, fed,
            mfem_mgis::Parameters{
                {"Boundaries", mfem_mgis::list{4}},
                {"FrictionModel",
                 mfem_mgis::dict{
                     {"Coulomb",
                      mfem_mgis::dict{{"Method", "FixedMultiplier"},
                                      {"FrictionCoefficient", 0.7}}}}}}) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        [g0, v](const mfem_mgis::real, const mfem_mgis::real y,
                const mfem_mgis::real t) noexcept {
          return 1.0 + g0 - v * t - y;
        },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; });
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-5},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto r = problem.solve(ctx, 0.0, 0.1);
    if (r) {
      mfem_mgis::getErrorStream()
          << "the resolution should fail: the FixedMultiplier method is "
          << "supported only by the LagrangeMultipliers strategy\n";
      success = false;
    } else if (ctx.getErrorMessage().find(
                   "supported only by the LagrangeMultipliers strategy") ==
               std::string::npos) {
      mfem_mgis::getErrorStream()
          << "invalid error message: " << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  // the SemiSmoothNewton friction resolution method with the Prescribed
  // treatment of the tangential multipliers prescribes the multipliers of
  // the coupled system, hence it requires the LagrangeMultipliers strategy:
  // the enforcement machinery rejects it for the default Elimination
  // strategy. A dedicated problem is used, since the contact of the block
  // above is already added to the main problem.
  {
    auto problem2 =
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
    const auto& fed2 = problem2.getFiniteElementDiscretization();
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, fed2,
            mfem_mgis::Parameters{
                {"Boundaries", mfem_mgis::list{4}},
                {"FrictionModel",
                 mfem_mgis::dict{
                     {"Coulomb", mfem_mgis::dict{{"Method", "SemiSmoothNewton"},
                                                 {"FrictionCoefficient", 0.7},
                                                 {"TangentialMultiplier",
                                                  "Prescribed"}}}}}}) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        [g0, v](const mfem_mgis::real, const mfem_mgis::real y,
                const mfem_mgis::real t) noexcept {
          return 1.0 + g0 - v * t - y;
        },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; });
    problem2.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem2,
                                           parameters);
    problem2.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                       {"RelativeTolerance", 1e-5},
                                       {"AbsoluteTolerance", 1e-14},
                                       {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto r = problem2.solve(ctx, 0.0, 0.1);
    if (r) {
      mfem_mgis::getErrorStream()
          << "the resolution should fail: the Prescribed treatment of the "
          << "SemiSmoothNewton method requires the LagrangeMultipliers "
          << "strategy\n";
      success = false;
    } else if (ctx.getErrorMessage().find(
                   "requires the LagrangeMultipliers strategy") ==
               std::string::npos) {
      mfem_mgis::getErrorStream()
          << "invalid error message: " << ctx.getErrorMessage() << "\n";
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