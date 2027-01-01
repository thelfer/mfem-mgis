/*!
 * \file   tests/mechanics/RigidBodyFrictionModelTest.cxx
 * \brief  Test of the FrictionModel parameter of the
 * RigidBodyUnilateralContact constraint: the value of the parameter is a
 * dictionary with a single key, the name of the friction model, associated
 * with a dictionary of the parameters of the model, as extracted by
 * extractFactoryArgument. The only valid key is Coulomb and its
 * dictionary accepts the required FrictionCoefficient key, associated with a
 * non-negative value, zero being the frictionless limit, and the optional
 * Method key, selecting the
 * friction resolution method, AugmentedLagrangian by default: the
 * augmentation parameter of the friction law is deduced from the stiffness
 * of the contacted nodes and of their Coulomb bound, or InteriorPoint, the
 * interior point resolution of the Coulomb friction law (issue #599), whose
 * augmented Lagrangian machinery is rejected and whose schedule is tuned by
 * the optional InteriorPoint* keys. The contact is frictionless when the
 * parameter is absent, see issue #547.
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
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
                   {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
              {"Parallel", bool(parameters.parallel)}}) |
      or_die;
  const auto& fed = problem.getFiniteElementDiscretization();

  // the rigid body of the grammar checks: a circle, built by the
  // RigidBodyFactory. The grammar checks do not solve any problem: the rigid
  // body only has to be valid
  const auto body = mfem_mgis::Parameters{
      {"Circle", mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}},
                                       {"Radius", 1.0}}}};

  // helper: build the constraint and check the friction model, coefficient
  // and resolution method
  auto check = [&](const mfem_mgis::Parameters& params, bool should_succeed,
                   const std::string& expected_model,
                   mfem_mgis::real expected_coefficient,
                   const std::string& expected_method,
                   mfem_mgis::real expected_augmentation = 0.0) {
    static_cast<void>(expected_augmentation);
    auto p = params;
    p.replaceOrInsert("Body", body);
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(ctx, fed,
                                                                      p);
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
          << "', expected '" << expected_method << "\n";
      success = false;
    }
  };

  // the contact is frictionless when the parameter is absent
  check({{"Boundaries", mfem_mgis::list{3}}}, true, std::string{}, 0.0,
        "AugmentedLagrangian");
  // the Coulomb friction model is accepted: the resolution method is
  // AugmentedLagrangian by default and the augmentation parameter of the
  // friction law is deduced from the stiffness of the nodes
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  // the friction resolution method is selected by the Method parameter
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian");
  // the invalid forms
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Viscous", mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", mfem_mgis::dict{}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{{"Coulomb",
                           mfem_mgis::dict{{"Coefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                               {"Other", 1.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", -0.5}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the frictionless limit: a zero coefficient is accepted, except with the
  // InteriorPoint resolution, where the ball section of the Coulomb cone
  // degenerates at zero radius
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.0}}}}}},
        true, "Coulomb", 0.0, "AugmentedLagrangian");
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InteriorPointContact"},
                               {"FrictionCoefficient", 0.0}}}}}},
        true, "Coulomb", 0.0, "InteriorPointContact");
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InteriorPoint"},
                               {"FrictionCoefficient", 0.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", "x"}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", 0.7}}},
         {"Extra", 1.0}},
        false, std::string{}, 0.0, std::string{});
  // the AugmentationParameter key was removed from the Coulomb model: the
  // augmentation parameter of the friction law is deduced from the
  // stiffness of the contacted nodes and of their Coulomb bound, and this
  // key, required by the versions where it was mandatory, is now an unknown
  // parameter
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{});
  // an invalid Method value is rejected: the only valid method is the
  // augmented Lagrangian one
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "FrictionForce"},
                               {"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InvalidMethod"},
                               {"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  // a non-string Method value is rejected
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", 1.0},
                               {"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{});
  // the Regularized method of the Coulomb model of the first implementations
  // of this constraint is no longer valid: the regularization parameter is
  // an unknown parameter of the model
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "Regularized"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Regularization", 1e-3}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the interior point resolution of the Coulomb friction law (issue
  // #599): the Method parameter selects it,
  // the augmentation parameter of the augmented Lagrangian law is not
  // required, and the schedule parameters are optional
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7}}}}}},
        true, "Coulomb", 0.7, "InteriorPoint", 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"InteriorPointTheta", 0.5},
                                          {"InteriorPointKappa", 0.2},
                                          {"InteriorPointFloor", 1e-10},
                                          {"InteriorPointMargin", 1e-13}}}}}},
        true, "Coulomb", 0.7, "InteriorPoint", 0.0);
  // the augmented Lagrangian machinery is not part of the interior point
  // resolution: it is rejected
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"Acceleration", "None"}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"UzawaTolerance", 1e-9}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the friction coefficient remains required
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the schedule parameters are validated against their ranges
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"InteriorPointKappa", 1.5}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"InteriorPointMargin", 0.5}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "InteriorPoint"},
                                          {"FrictionCoefficient", 0.7},
                                          {"InteriorPointTheta", -1.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InteriorPoint"},
                               {"FrictionCoefficient", 0.7},
                               {"InteriorPointBarrierStiffness", 2000.0}}}}}},
        true, "Coulomb", 0.7, "InteriorPoint", 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InteriorPoint"},
                               {"FrictionCoefficient", 0.7},
                               {"InteriorPointBarrierStiffness", -1.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the interior point parameters are only meaningful for the interior
  // point resolution of the friction
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InteriorPointContact"},
                               {"FrictionCoefficient", 0.7},
                               {"InteriorPointBarrierStiffness", 2000.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{3}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                                          {"FrictionCoefficient", 0.7},
                                          {"AugmentationParameter", 10.0},
                                          {"InteriorPointTheta", 0.5}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the parameters of the outer iteration and of its acceleration: the valid
  // ones, then the invalid ones with a part of the expected error message. A
  // failure must not modify the friction model
  auto checkParameters = [&](const mfem_mgis::Parameters& options,
                             const std::string& expected_message) {
    auto lctx = mfem_mgis::Context{};
    auto contact = mfem_mgis::RigidBodyUnilateralContact(
        lctx, fed, {{"Body", body}, {"Boundaries", mfem_mgis::list{3}}});
    auto coulomb = mfem_mgis::Parameters{{"FrictionCoefficient", 0.7}};
    coulomb.insert(mfem_mgis::throwing, options);
    const auto accepted = contact.setFrictionModel(
        lctx, mfem_mgis::Parameters{{"Coulomb", coulomb}});
    const auto message = lctx.getErrorMessage();
    const auto expected_model =
        expected_message.empty() ? std::string{"Coulomb"} : std::string{};
    if ((accepted != expected_message.empty()) ||
        (message.find(expected_message) == std::string::npos) ||
        (contact.getFrictionModel() != expected_model)) {
      mfem_mgis::getErrorStream()
          << "friction parameters: expected message '" << expected_message
          << "', got '" << message << "', friction model '"
          << contact.getFrictionModel() << "'\n";
      success = false;
    }
  };
  for (const auto* const a :
       {"None", "UAnderson", "Secant", "CrossSecant", "AlternateSecant",
        "Alternate2Delta", "AlternateDelta2", "CrossedDelta2", "Crossed2Delta",
        "IronsTuck", "Steffensen", "Castem"}) {
    checkParameters({{"Acceleration", a}}, "");
  }
  checkParameters({{"AndersonMethodOrder", 5}, {"AndersonAlternance", 3}}, "");
  checkParameters({{"Acceleration", "Castem"},
                   {"AccelerationTrigger", 4},
                   {"AccelerationPeriod", 3},
                   {"AccelerationEpsilon", 1e-10}},
                  "");
  checkParameters({{"UzawaTolerance", 1e-8}}, "");
  checkParameters({{"Acceleration", "Aitken"}}, "invalid Acceleration");
  checkParameters({{"Acceleration", 1.0}}, "must be a string");
  checkParameters({{"AndersonMethodOrder", 1.5}}, "must be an integer");
  checkParameters({{"AndersonAlternance", 0}}, "must be an integer");
  checkParameters({{"Acceleration", "Secant"}, {"AndersonMethodOrder", 4}},
                  "only meaningful for the UAnderson");
  checkParameters({{"Acceleration", "None"}, {"AccelerationTrigger", 4}},
                  "meaningful for the acceleration algorithms");
  checkParameters({{"Acceleration", "Castem"}, {"AccelerationTrigger", 2}},
                  "greater than or equal to 3");
  checkParameters({{"Acceleration", "Castem"}, {"AccelerationPeriod", 0}},
                  "must be an integer");
  checkParameters({{"Acceleration", "Castem"}, {"AccelerationEpsilon", 0.0}},
                  "strictly positive");
  checkParameters({{"UzawaTolerance", -1e-8}}, "strictly positive");
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return 1;
  }
  mfem_mgis::finalize();
  return 0;
}  // end of main
