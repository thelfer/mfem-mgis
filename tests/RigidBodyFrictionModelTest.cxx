/*!
 * \file   tests/RigidBodyFrictionModelTest.cxx
 * \brief  Test of the FrictionModel parameter of the
 * RigidBodyUnilateralContact constraint: the value of the parameter is a
 * dictionary with a single key, the name of the friction model, associated
 * with a dictionary of the parameters of the model, as extracted by
 * extractFactoryArgument. The only valid key is Coulomb and its
 * dictionary accepts the required FrictionCoefficient key, associated with a
 * strictly positive value, the optional Method key, selecting the friction
 * resolution method, AugmentedLagrangian by default, and the required
 * AugmentationParameter key, associated with a strictly positive value,
 * which is the augmentation parameter of the augmented Lagrangian friction
 * law. The contact is frictionless when the parameter is absent, see
 * issue #547.
 * \author Thomas Helfer
 * \date   26/12/2026
 */

#include <memory>
#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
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

  // the rigid body of the grammar checks: a circle, built by the
  // RigidBodyFactory. The grammar checks do not solve any problem: the rigid
  // body only has to be valid
  const auto body = mfem_mgis::Parameters{
      {"Circle",
       mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}},
                             {"Radius", 1.0}}}};

  // helper: build the constraint and check the friction model, coefficient,
  // resolution method and augmentation parameter
  auto check = [&](const mfem_mgis::Parameters& params, bool should_succeed,
                   const std::string& expected_model,
                   mfem_mgis::real expected_coefficient,
                   const std::string& expected_method,
                   mfem_mgis::real expected_augmentation) {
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
    if (contact->getAugmentationParameter() != expected_augmentation) {
      mfem_mgis::getErrorStream()
          << "invalid augmentation parameter: got "
          << contact->getAugmentationParameter() << ", expected "
          << expected_augmentation << "\n";
      success = false;
    }
  };

  // the contact is frictionless when the parameter is absent
  check({{"Boundaries", mfem_mgis::list{4}}}, true, std::string{}, 0.0,
        "AugmentedLagrangian", 0.0);
  // the Coulomb friction model is accepted: the augmentation parameter is
  // required by the augmented Lagrangian law, the resolution method being
  // AugmentedLagrangian by default
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", 10.0);
  // the friction resolution method is selected by the Method parameter
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "AugmentedLagrangian"},
                               {"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0}}}}}},
        true, "Coulomb", 0.7, "AugmentedLagrangian", 10.0);
  // the invalid forms
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Viscous", mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", mfem_mgis::dict{}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{{"Coulomb",
                           mfem_mgis::dict{{"Coefficient", 0.7},
                                           {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0},
                               {"Other", 1.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", -0.5},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.0},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", "x"},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel", mfem_mgis::dict{{"Coulomb", 0.7}}},
         {"Extra", 1.0}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the augmented Lagrangian law requires the augmentation parameter
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb", mfem_mgis::dict{{"FrictionCoefficient", 0.7}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", -1.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", "x"}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // an invalid Method value is rejected: the only valid method is the
  // augmented Lagrangian one
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "FrictionForce"},
                               {"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "InvalidMethod"},
                               {"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // a non-string Method value is rejected
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", 1.0},
                               {"FrictionCoefficient", 0.7},
                               {"AugmentationParameter", 10.0}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the Regularized method of the Coulomb model of the first implementations
  // of this constraint is no longer valid: the regularization parameter is
  // an unknown parameter of the model
  check({{"Boundaries", mfem_mgis::list{4}},
         {"FrictionModel",
          mfem_mgis::dict{
              {"Coulomb",
               mfem_mgis::dict{{"Method", "Regularized"},
                               {"FrictionCoefficient", 0.7},
                               {"Regularization", 1e-3}}}}}},
        false, std::string{}, 0.0, std::string{}, 0.0);
  // the chatter-treatment layer: 'None' is the default and deactivates the
  // layer, 'CodeAster2026' activates it, any other name is rejected by the
  // parameter and by the setter
  {
    auto check_chatter = [&](const mfem_mgis::Parameters& extra,
                             bool should_succeed, bool expected_active) {
      auto p = extra;
      p.replaceOrInsert("Body", body);
      auto contact =
          mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
              ctx, fed, p);
      if (!should_succeed) {
        if (contact) {
          mfem_mgis::getErrorStream()
              << "the ChatterTreatment parameter should be rejected\n"
              << ctx.getErrorMessage() << "\n";
          success = false;
        }
        return;
      }
      if (!contact) {
        mfem_mgis::getErrorStream()
            << "the ChatterTreatment parameter should be accepted\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      if (contact->hasChatterTreatment() != expected_active) {
        mfem_mgis::getErrorStream()
            << "invalid chatter treatment activity: got "
            << (contact->hasChatterTreatment() ? "active" : "inactive")
            << ", expected " << (expected_active ? "active" : "inactive")
            << "\n";
        success = false;
      }
      if (contact->setChatterTreatment(ctx, "CodeAster2025")) {
        mfem_mgis::getErrorStream()
            << "the invalid chatter treatment name should be rejected by the "
               "setter\n";
        success = false;
      }
      if (!contact->setChatterTreatment(ctx, "CodeAster2026") ||
          (!contact->hasChatterTreatment())) {
        mfem_mgis::getErrorStream()
            << "the chatter treatment 'CodeAster2026' should be accepted by "
               "the setter\n";
        success = false;
      }
      if (!contact->setChatterTreatment(ctx, "None") ||
          contact->hasChatterTreatment() ||
          (contact->getChatterTreatment() != "None")) {
        mfem_mgis::getErrorStream()
            << "the chatter treatment 'None' should deactivate the layer\n";
        success = false;
      }
      if (contact->setChatterTreatment(ctx, "")) {
        mfem_mgis::getErrorStream()
            << "the empty chatter treatment name should be rejected by the "
               "setter\n";
        success = false;
      }
    };
    check_chatter({{"Boundaries", mfem_mgis::list{4}}}, true, false);
    check_chatter({{"Boundaries", mfem_mgis::list{4}},
                   {"ChatterTreatment", "CodeAster2026"}},
                   true, true);
    check_chatter({{"Boundaries", mfem_mgis::list{4}},
                   {"ChatterTreatment", "None"}},
                   true, false);
    check_chatter({{"Boundaries", mfem_mgis::list{4}},
                   {"ChatterTreatment", "CodeAster2025"}},
                   false, false);
    check_chatter({{"Boundaries", mfem_mgis::list{4}},
                   {"ChatterTreatment", 42}},
                   false, false);
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return 1;
  }
  mfem_mgis::finalize();
  return 0;
}  // end of main
