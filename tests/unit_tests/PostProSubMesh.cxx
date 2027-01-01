/*!
 * \file   tests/unit_tests/PostProSubMesh.cxx
 * \brief  Tests of the post-processings defined on submeshes
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <cstdlib>
#include <iostream>
#include <functional>
#include <sys/time.h>
#include <sys/resource.h>

#include "mfem/general/optparser.hpp"
#include "mfem/linalg/solvers.hpp"
#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/MFEMForward.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/AnalyticalTests.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/PeriodicNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include <MFEMMGIS/Profiler.hxx>

struct TestParameters {
  const char* mesh_file = "data/beam-tet.mesh";
  const char* behaviour = "IsotropicLinearElasticity";
  const char* library = "src/libBehaviour.so";
  int order = 1;
  int refinement = 3;
  int verbosity = 0;
};

void common_parameters(mfem::OptionsParser& args, TestParameters& p) {
  args.AddOption(&p.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&p.library, "-l", "--library", "Material library.");
  args.AddOption(&p.order, "-o", "--order",
                 "Finite element order (polynomial degree).");
  args.AddOption(&p.refinement, "-r", "--refinement",
                 "refinement level of the mesh, default = 0");
  args.AddOption(&p.verbosity, "-v", "--verbosity", "Linear solver verbosity");

  args.Parse();

  if (!args.Good()) {
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator())
      args.PrintUsage(std::cout);
    mfem_mgis::finalize();
    exit(0);
  }
  if (p.mesh_file == nullptr) {
    if (mfem_mgis::isMPIMainProcessForDefaultCommunicator())
      std::cout << "ERROR: Mesh file missing" << std::endl;
    args.PrintUsage(std::cout);
  }
  if (mfem_mgis::isMPIMainProcessForDefaultCommunicator())
    args.PrintOptions(std::cout);

  mfem_mgis::declareDefaultOptions(args);
}

int main(int argc, char* argv[]) {
  using namespace mgis::behaviour;

  /** mpi initialization here, note that this command initializes the timers */
  mfem_mgis::initialize(argc, argv);

  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();

  // get parameters
  TestParameters p;
  double time = 0.0;
  double dt = 1.0;

  mfem::OptionsParser args(argc, argv);
  common_parameters(args, p);

  auto fed = mfem_mgis::Parameters{
      {"MeshFileName", p.mesh_file},
      {"FiniteElementFamily", "H1"},
      {"FiniteElementOrder", p.order},
      {"UnknownsSize", 3},
      {"Materials", mfem_mgis::Parameters{{"Attr1", 1}, {"Attr2", 2}}},
      {"Boundaries", mfem_mgis::Parameters{{"left", 1}, {"right", 2}}},
      {"NumberOfUniformRefinements", p.refinement},
      {"Hypothesis", "Tridimensional"},
      {"Parallel", true}};

  auto problem =
      mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(ctx, fed) |
      or_die;

  // set material properties
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, p.library, p.behaviour) |
      or_die;
  problem.addBehaviourIntegrator(ctx, "Mechanics", 2, p.library, p.behaviour) |
      or_die;

  auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
  auto& m2 = problem.getMaterial(ctx, 2, 0) | or_die;

  // setting the material properties
  auto set_properties = [&ctx, &or_die](auto& m, const double l,
                                        const double mu) {
    mgis::behaviour::setMaterialProperty(ctx, m.s0, "FirstLameCoefficient", l) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m.s0, "ShearModulus", mu) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m.s1, "FirstLameCoefficient", l) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m.s1, "ShearModulus", mu) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m.s1, "Temperature",
                                              293.15) |
        or_die;
  };
  set_properties(m1, 50, 50);
  set_properties(m2, 1, 1);

  /** Setting Boundaries Conditions */
  problem.addBoundaryCondition(
      ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
               ctx, problem.getFiniteElementDiscretization(), 1, 0) |
               or_die) |
      or_die;
  problem.addBoundaryCondition(
      ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
               ctx, problem.getFiniteElementDiscretization(), 1, 1) |
               or_die) |
      or_die;
  problem.addBoundaryCondition(
      ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
               ctx, problem.getFiniteElementDiscretization(), 1, 2) |
               or_die) |
      or_die;

  problem.addBoundaryCondition(
      ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
               ctx, problem.getFiniteElementDiscretization(), 2, 0) |
               or_die) |
      or_die;
  problem.addBoundaryCondition(
      ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
               ctx, problem.getFiniteElementDiscretization(), 2, 1) |
               or_die) |
      or_die;
  problem.addBoundaryCondition(
      ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
               ctx, problem.getFiniteElementDiscretization(), 2, 2,
               []([[maybe_unused]] const auto t) noexcept { return -1; }) |
               or_die) |
      or_die;

  problem.setSolverParameters(ctx, {{"VerbosityLevel", 1},
                                    {"RelativeTolerance", 1e-6},
                                    {"AbsoluteTolerance", 0.},
                                    {"MaximumNumberOfIterations", 6}}) |
      or_die;

  constexpr int defaultMaxNumOfIt = 50000;  // MaximumNumberOfIterations
  auto solverParameters = mfem_mgis::Parameters{};
  solverParameters.insert(
      mfem_mgis::throwing,
      mfem_mgis::Parameters{{"VerbosityLevel", p.verbosity}});
  solverParameters.insert(
      mfem_mgis::throwing,
      mfem_mgis::Parameters{{"MaximumNumberOfIterations", defaultMaxNumOfIt}});
  solverParameters.insert(mfem_mgis::throwing,
                          mfem_mgis::Parameters{{"Tolerance", 1e-14}});

  auto options = mfem_mgis::Parameters{{"VerbosityLevel", p.verbosity}};
  auto preconditionner =
      mfem_mgis::Parameters{{"Name", "HypreDiagScale"}, {"Options", options}};
  solverParameters.insert(
      mfem_mgis::throwing,
      mfem_mgis::Parameters{{"Preconditioner", preconditionner}});

  // solver HyprePCG
  problem.setLinearSolver(ctx, "HyprePCG", solverParameters) | or_die;

  /** Define your post processings here */
  {
    std::vector<mfem_mgis::Parameter> materials{"Attr1", "Attr2"};
    std::vector<mfem_mgis::Parameter> bdrs{"left", "right"};
    /** You can not define Materials and Boundaries in a single post processing
     */
    problem.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", "TestPPSubMeshOutputDir/AllMesh"},
         {"Materials", materials},
         {"OutputFieldName", "Displacement"},
         {"Verbosity", 1}}) |
        or_die;
    problem.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", "TestPPSubMeshOutputDir/Attribute1"},
         {"OutputFieldName", "Displacement"},
         {"Material", "Attr1"},
         {"Verbosity", 1}}) |
        or_die;
    problem.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", "TestPPSubMeshOutputDir/Attribute2"},
         {"OutputFieldName", "Displacement"},
         {"Material", "Attr2"},
         {"Verbosity", 1}}) |
        or_die;
    problem.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName", "TestPPSubMeshOutputDir/Boundaries"},
         {"OutputFieldName", "Displacement"},
         {"Boundaries", bdrs},
         {"Verbosity", 1}}) |
        or_die;
  }

  /** time increment */
  auto statistics = problem.solve(ctx, time, dt);
  /** Check convergence */
  if (!statistics.status) {
    mfem_mgis::Profiler::Utils::Message("INFO: FAILED");
    mfem_mgis::abort(EXIT_FAILURE);
  }
  time += dt;

  /** Do not forget to update your problem at each timestep */
  problem.update(ctx) | or_die;

  /** Run post processings previously defined */
  problem.executePostProcessings(ctx, time, dt) | or_die;

  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return 0;
}
