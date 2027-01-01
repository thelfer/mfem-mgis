/*!
 * \file   tests/unit_tests/MissingLinearSolverTest.cxx
 * \brief  Test of the check performed at the beginning of the solve step:
 * the linear solver must be set
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cstdlib>
#include <iostream>
#include <vector>
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Simulation.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  auto params = unit_tests::TestParameters{};
  unit_tests::parseCommandLineOptions(params, argc, argv, false);
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto problem = construct<NonLinearEvolutionProblem>(
                     ctx, Parameters {{"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(3, {1.0, 1.0, 1.0}, {0.5, 0.5, 0.5}, {1, 1, 1})},
                                     {"FiniteElementFamily", "H1"},
                                     {"FiniteElementOrder", 1},
                                     {"UnknownsSize", 3},
                                     {"Hypothesis", "Tridimensional"},
                                     {"Parallel", bool(params.parallel)}}) |
                 or_die;
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, params.library,
                                 params.behaviour) |
      or_die;
  auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
  mgis::behaviour::setExternalStateVariable(m1.s0, "Temperature", 293.15);
  mgis::behaviour::setExternalStateVariable(m1.s1, "Temperature", 293.15);
  if (m1.b.symmetry == mgis::behaviour::Behaviour::ORTHOTROPIC) {
    // the rotation matrix is required, see BehaviourIntegratorBase::setup
    m1.setRotationMatrix(RotationMatrix3D{std::array<real, 9u>{0, 1, 0,  //
                                                               1, 0, 0,  //
                                                               0, 0, 1}});
  }
  // the linear solver is not set: the solve step must report a clean
  // failure that is not a convergence failure
  const auto output = problem.solve(ctx, 0, 1);
  if (output.status || output.convergenceFailure) {
    std::cerr << "the solve step did not report the missing linear solver "
                 "as a non-convergence failure\n";
    return EXIT_FAILURE;
  }
  // the simulation must not retry the time step with sub-stepping
  auto simulation =
      construct<Simulation>(
          ctx, problem, Parameters{{"Times", std::vector<Parameter>{0., 1.}}}) |
      or_die;
  const auto result = simulation.run(ctx);
  if (result.first != ExitStatus::unrecoverableError) {
    std::cerr << "the simulation did not return an unrecoverable error\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}