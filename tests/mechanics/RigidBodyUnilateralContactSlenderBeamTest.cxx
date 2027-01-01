/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactSlenderBeamTest.cxx
 * \brief  bending of a slender cantilever by a circle, in one time step
 *
 * The first active rows impose the penetration of the circle to one node: the
 * first residual is of the order of the stiffness of the elements multiplied by
 * the penetration. The contact force is smaller by orders of magnitude, since
 * the beam is slender. The test checks that the solution is in balance with
 * respect to the contact force: a residual which is only small with respect to
 * the first residual is not sufficient.
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"

using mfem_mgis::real;

namespace {

  constexpr auto length = real{100};
  constexpr auto thickness = real{1};
  constexpr auto radius = real{5};
  //! \brief position of the circle along the beam
  constexpr auto position = real{80};
  constexpr auto relative_tolerance = real{1e-6};

  bool check(const std::string& library,
             const mfem_mgis::Strategy strategy,
             const real depth) {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto m = mfem::Mesh::MakeCartesian2D(40, 1, mfem::Element::QUADRILATERAL,
                                         false, length, thickness);
    auto mesh = std::make_shared<Mesh<false>>(m);
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", 2},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto problem = construct<NonLinearEvolutionProblem>(
                       ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, library,
                                   "SaintVenantKirchhoffElasticity") |
        or_die;
    auto& material = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* s : {&material.s0, &material.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the left end is clamped
    for (const auto c : {0, 1}) {
      problem.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 4, c)) |
          or_die;
    }
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{3});
    contact->setStrategy(strategy);
    using list = std::vector<Parameter>;
    const auto body =
        RigidBodyFactory::get().generate(
            ctx, "Circle",
            Parameters{
                {"Center", list{position, thickness + radius}},
                {"Radius", radius},
                {"Motion", Parameters{{"Origin", list{0., 0.}},
                                      {"Velocity", list{0., -depth}}}}}) |
        or_die;
    contact->defineRigidBody(ctx, body) | or_die;
    const auto* const contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    problem.setLinearSolver(ctx, "UMFPackSolver", Parameters{}) | or_die;
    problem.setSolverParameters(ctx, {{"VerbosityLevel", -1},
                                      {"RelativeTolerance", relative_tolerance},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    const auto r = problem.solve(ctx, 0, 1);
    if (!r) {
      std::cerr << "depth " << depth
                << ": no convergence: " << ctx.getErrorMessage() << '\n';
      return false;
    }
    auto multipliers = mfem::Vector{};
    problem.getConstraintMultipliers(ctx, multipliers) | or_die;
    auto forces = mfem::Vector(problem.getUnknowns(ets).Size());
    contact_ptr->getConstraintMatrix().MultTranspose(multipliers, forces);
    const auto force = forces.Norml2();
    const auto ratio = r.final_residual_norm / force;
    std::cout << "depth " << depth << ": contact force " << force
              << ", final residual " << r.final_residual_norm << " (ratio "
              << ratio << "), " << r.iterations << " iterations\n";
    // the reactions of the clamped end are larger than the contact force: the
    // ratio may exceed the tolerance, but not by orders of magnitude
    if (!(ratio < 100 * relative_tolerance)) {
      std::cerr << "depth " << depth << ": the solution is not in balance\n";
      return false;
    }
    return true;
  }  // end of check

  /*!
   * \brief the circle, which deflects the beam at the end of the first step,
   * goes back during the next two ones, without leaving the beam. The contact
   * is active at the beginning of the last two steps: the first
   * residual of these steps contains the displacement imposed by the contact,
   * and is thus also larger than the contact force by orders of magnitude. The
   * deflections being small, the force is proportional to the displacement
   */
  bool checkUnloading(const std::string& library,
                      const mfem_mgis::Strategy strategy) {
    using namespace mfem_mgis;
    // deflection at the end of the first step, and its decrease per step
    constexpr auto first_deflection = real{0.1};
    constexpr auto velocity = real{0.045};
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto m = mfem::Mesh::MakeCartesian2D(40, 1, mfem::Element::QUADRILATERAL,
                                         false, length, thickness);
    auto mesh = std::make_shared<Mesh<false>>(m);
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", 2},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto problem = construct<NonLinearEvolutionProblem>(
                       ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, library,
                                   "SaintVenantKirchhoffElasticity") |
        or_die;
    auto& material = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* s : {&material.s0, &material.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const auto c : {0, 1}) {
      problem.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 4, c)) |
          or_die;
    }
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{3});
    contact->setStrategy(strategy);
    using list = std::vector<Parameter>;
    const auto body =
        RigidBodyFactory::get().generate(
            ctx, "Circle",
            Parameters{
                {"Center", list{position, thickness + radius -
                                              first_deflection - velocity}},
                {"Radius", radius},
                {"Motion", Parameters{{"Origin", list{0., 0.}},
                                      {"Velocity", list{0., velocity}}}}}) |
        or_die;
    contact->defineRigidBody(ctx, body) | or_die;
    const auto* const contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    problem.setLinearSolver(ctx, "UMFPackSolver", Parameters{}) | or_die;
    problem.setSolverParameters(ctx, {{"VerbosityLevel", -1},
                                      {"RelativeTolerance", relative_tolerance},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    auto first_force = real{};
    for (const auto i : {0, 1, 2}) {
      const auto deflection = first_deflection - i * velocity;
      const auto r = problem.solve(ctx, i, 1);
      if (!r) {
        std::cerr << "unloading, deflection " << deflection
                  << ": no convergence: " << ctx.getErrorMessage() << '\n';
        return false;
      }
      auto multipliers = mfem::Vector{};
      problem.getConstraintMultipliers(ctx, multipliers) | or_die;
      auto forces = mfem::Vector(problem.getUnknowns(ets).Size());
      contact_ptr->getConstraintMatrix().MultTranspose(multipliers, forces);
      // the multipliers of a contact in traction are negative
      const auto is_in_traction =
          (multipliers.Size() != 0) && (multipliers.Min() < 0);
      const auto force = forces.Norml2();
      if (i == 0) {
        first_force = force;
      }
      const auto expected_force = first_force * deflection / first_deflection;
      std::cout << "unloading, deflection " << deflection << ": contact force "
                << force << " (expected " << expected_force
                << "), final residual " << r.final_residual_norm << '\n';
      if (is_in_traction ||
          !(std::abs(force - expected_force) < 1e-2 * expected_force)) {
        std::cerr << "unloading, deflection " << deflection
                  << ": invalid contact force\n";
        return false;
      }
      problem.update(ctx) | or_die;
    }
    return true;
  }  // end of checkUnloading

}  // end of anonymous namespace

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  if (argc != 2) {
    std::cerr << "usage: " << argv[0] << " <library>\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  auto success = true;
  for (const auto depth : {real{1}, real{5}}) {
    success = check(argv[1], mfem_mgis::Strategy::LagrangeMultipliers, depth) &&
              success;
  }
  for (const auto depth : {real{0.03}, real{0.1}}) {
    success =
        check(argv[1], mfem_mgis::Strategy::Elimination, depth) && success;
  }
  for (const auto strategy : {mfem_mgis::Strategy::LagrangeMultipliers,
                              mfem_mgis::Strategy::Elimination}) {
    success = checkUnloading(argv[1], strategy) && success;
  }
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
