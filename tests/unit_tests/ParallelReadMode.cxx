/*!
 * \file   tests/unit_tests/ParallelReadMode.cxx
 * \brief  This test solves a periodic linear elasticity problem on a cube
 * made of two materials and compares the solution to the analytical one. The
 * mesh is read in the mode selected by the --read-mesh-mode option.
 *
 * This problem has a 1D analytic solution along x1 dimension,
 * the solution is constant along the other dimensions which are also
 * periodic.
 *
 * The geometry of the domain is assumed to be as
 * follows:
 *
 *             x2=1  +----------+----------+
 *                   | material | material |
 *                   |    1     |    2     |
 *             x2=0  +----------+----------+
 *                 x1=0                   x1=1
 *
 *
 * Specifically, we approximate the weak form of -div(sigma(u))=0
 * where sigma(u)=lambda*div(u)*I+mu*(grad*u+u*grad) is the stress
 * tensor corresponding to displacement field u, and lambda and mu
 * are the material Lame constants. The boundary conditions are
 * periodic.
 *
 * Mechanical strain:
 *                 eps = E + grad_s v
 *
 *           with  E the given macroscopic strain
 *                 v the periodic displacement fluctuation
 * Displacement:
 *                   u = U + v
 *
 *           with  U the given displacement associated to E
 *                   E = grad_s U
 *
 * The local microscopic strain is equal, on average, to the macroscopic strain:
 *           <eps> = <E>
 * \author Thomas Helfer, Guillaume Latu
 * \date   14/10/2020
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <cstdlib>
#include <iostream>
#include "mfem/general/optparser.hpp"
#include "mfem/linalg/solvers.hpp"
#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/MFEMForward.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/AnalyticalTests.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/PeriodicNonLinearEvolutionProblem.hxx"

constexpr double xmax = 1.;

void (*getSolution(const std::size_t i))(mfem::Vector&, const mfem::Vector&) {
  constexpr const auto xthr = xmax / 2.;
  std::array<void (*)(mfem::Vector&, const mfem::Vector&), 6u> solutions = {
      +[](mfem::Vector& u, const mfem::Vector& x) {
        constexpr const auto gradx = mfem_mgis::real(1) / 3;
        u = mfem_mgis::real{};
        if (x(0) < xthr) {
          u(0) = gradx * x(0);
        } else {
          u(0) = gradx * xthr - gradx * (x(0) - xthr);
        }
      },
      +[](mfem::Vector& u, const mfem::Vector& x) {
        constexpr const auto gradx = mfem_mgis::real(4) / 30;
        u = mfem_mgis::real{};
        if (x(0) < xthr) {
          u(0) = gradx * x(0);
        } else {
          u(0) = gradx * xthr - gradx * (x(0) - xthr);
        }
      },
      +[](mfem::Vector& u, const mfem::Vector& x) {
        constexpr const auto gradx = mfem_mgis::real(4) / 30;
        u = mfem_mgis::real{};
        if (x(0) < xthr) {
          u(0) = gradx * x(0);
        } else {
          u(0) = gradx * xthr - gradx * (x(0) - xthr);
        }
      },
      +[](mfem::Vector& u, const mfem::Vector& x) {
        constexpr const auto gradx = mfem_mgis::real(1) / 3;
        u = mfem_mgis::real{};
        if (x(0) < xthr) {
          u(1) = gradx * x(0);
        } else {
          u(1) = gradx * xthr - gradx * (x(0) - xthr);
        }
      },
      +[](mfem::Vector& u, const mfem::Vector& x) {
        constexpr const auto gradx = mfem_mgis::real(1) / 3;
        u = mfem_mgis::real{};
        if (x(0) < xthr) {
          u(2) = gradx * x(0);
        } else {
          u(2) = gradx * xthr - gradx * (x(0) - xthr);
        }
      },
      +[](mfem::Vector& u, const mfem::Vector&) { u = mfem_mgis::real{}; }};
  return solutions[i];
}

[[nodiscard]] static bool setLinearSolver(
    mfem_mgis::Context& ctx,
    mfem_mgis::AbstractNonLinearEvolutionProblem& p,
    const std::size_t i) noexcept {
  if (i == 0) {
    return p.setLinearSolver(ctx, "GMRESSolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 500}});
  } else if (i == 1) {
    return p.setLinearSolver(ctx, "CGSolver",
                             {{"VerbosityLevel", 1},
                              {"AbsoluteTolerance", 1e-12},
                              {"RelativeTolerance", 1e-12},
                              {"MaximumNumberOfIterations", 500}});
#ifdef MFEM_USE_SUITESPARSE
  } else if (i == 2) {
    return p.setLinearSolver(ctx, "UMFPackSolver", {});
#endif
#ifdef MFEM_USE_MUMPS
  } else if (i == 3) {
    return p.setLinearSolver(ctx, "MUMPSSolver",
                             {{"Symmetric", true}, {"PositiveDefinite", true}});
#endif
  }
  return ctx.registerErrorMessage("unsupported linear solver");
}

[[nodiscard]] static bool setSolverParameters(
    mfem_mgis::Context& ctx,
    mfem_mgis::AbstractNonLinearEvolutionProblem& problem) noexcept {
  return problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                           {"RelativeTolerance", 1e-12},
                                           {"AbsoluteTolerance", 1e-12},
                                           {"MaximumNumberOfIterations", 10}});
}  // end of setSolverParmeters

bool checkSolution(mfem_mgis::Context& ctx,
                   mfem_mgis::NonLinearEvolutionProblem& problem,
                   const std::size_t i) noexcept {
  const auto osuccess = mfem_mgis::compareToAnalyticalSolution(
      ctx, problem, getSolution(i), {{"CriterionThreshold", 1e-7}});
  if (mfem_mgis::isInvalid(osuccess)) {
    mfem_mgis::getErrorStream() << ctx.getErrorMessage() << '\n';
    return false;
  }
  if (!*osuccess) {
    mfem_mgis::getErrorStream() << "Error is greater than threshold\n";
    return false;
  }
  mfem_mgis::getErrorStream() << "Error is lower than threshold\n";
  return true;
}

struct TestParameters {
  const char* mesh_file = nullptr;
  const char* library = nullptr;
  int order = 1;
  int tcase = 0;
  int linearsolver = 0;
  //#ifdef DO_USE_MPI
  bool parallel = true;
  const char* mesh_mode = "FromScratch";
  //#else  /* DO_USE_MPI */
  //  bool parallel = false;
  //  std::string mesh_mode = "FromScratch";
  //#endif /* DO_USE_MPI */
};

TestParameters parseCommandLineOptions(int& argc, char* argv[]) {
  TestParameters p;
  // options treatment
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&p.mesh_file, "-m", "--mesh", "Mesh file to use.");
  args.AddOption(&p.library, "-l", "--library", "Material library.");
  args.AddOption(&p.order, "-o", "--order",
                 "Finite element order (polynomial degree).");
  args.AddOption(&p.tcase, "-t", "--test-case",
                 "identifier of the case : Exx->0, Eyy->1, Ezz->2, Exy->3, "
                 "Exz->4, Eyz->5");
  args.AddOption(&p.mesh_mode, "-rmm", "--read-mesh-mode",
                 "Restart: computation from the last checkpoint. FromScratch: "
                 "read the mesh from scratch");
  args.AddOption(
      &p.linearsolver, "-ls", "--linearsolver",
      "identifier of the linear solver: 0 -> GMRES, 1 -> CG, 2 -> UMFPack");
  //   args.AddOption(&p.parallel, "-p", "--parallel",
  //                  "if true, perform the computation in parallel");
  args.Parse();
  if ((!args.Good()) || (p.mesh_file == nullptr)) {
    args.PrintUsage(mfem_mgis::getOutputStream());
    mfem_mgis::abort(EXIT_FAILURE);
  }
  args.PrintOptions(mfem_mgis::getOutputStream());
  if ((p.tcase < 0) || (p.tcase > 5)) {
    mfem_mgis::getErrorStream() << "Invalid test case\n";
    mfem_mgis::abort(EXIT_FAILURE);
  }
  return p;
}

void executeMFEMMGISTest(mgis::Context& ctx, const TestParameters& p) {
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{3};
  // creating the finite element workspace

  auto fed = construct<mfem_mgis::FiniteElementDiscretization>(
                 ctx, mfem_mgis::Parameters{{"MeshFileName", p.mesh_file},
                                            {"MeshReadMode", p.mesh_mode},
                                            {"FiniteElementFamily", "H1"},
                                            {"FiniteElementOrder", p.order},
                                            {"UnknownsSize", dim},
                                            {"NumberOfUniformRefinements",
                                             p.parallel ? 2 : 0},
                                            {"Parallel", p.parallel}}) |
             or_die;

  {
    // building the non linear problem
    std::vector<mfem_mgis::real> corner1({0., 0., 0.});
    std::vector<mfem_mgis::real> corner2({xmax, xmax, xmax});
    auto problem =
        mfem_mgis::construct<mfem_mgis::PeriodicNonLinearEvolutionProblem>(
            ctx, fed, corner1, corner2) |
        or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, p.library,
                                   "IsotropicLinearElasticity") |
        or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 2, p.library,
                                   "IsotropicLinearElasticity") |
        or_die;
    // materials
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    auto& m2 = problem.getMaterial(ctx, 2, 0) | or_die;
    // setting the material properties
    auto set_properties = [&ctx, &or_die](auto& m, const double l,
                                          const double mu) {
      mgis::behaviour::setMaterialProperty(ctx, m.s0, "FirstLameCoefficient",
                                           l) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s0, "ShearModulus", mu) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s1, "FirstLameCoefficient",
                                           l) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, m.s1, "ShearModulus", mu) |
          or_die;
    };
    set_properties(m1, 100, 75);
    set_properties(m2, 200, 150);
    //
    auto set_temperature = [&ctx, &or_die](auto& m) {
      mgis::behaviour::setExternalStateVariable(ctx, m.s0, "Temperature",
                                                293.15) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, m.s1, "Temperature",
                                                293.15) |
          or_die;
    };
    set_temperature(m1);
    set_temperature(m2);
    // macroscopic strain
    std::vector<mfem_mgis::real> e(6, mfem_mgis::real{});
    if (p.tcase < 3) {
      e[p.tcase] = 1;
    } else {
      e[p.tcase] = 1.41421356237309504880 / 2;
    }
    problem.setMacroscopicGradientsEvolution([e](const double) { return e; });
    //
    setLinearSolver(ctx, problem, p.linearsolver) | or_die;
    setSolverParameters(ctx, problem) | or_die;
    // Add postprocessing and outputs
    problem.addPostProcessing(
        ctx, "ParaviewExportResults",
        {{"OutputFileName",
          "ParallelReadModeTestOutput-" + std::to_string(p.tcase)}}) |
        or_die;
    std::vector<mfem_mgis::Parameter> materials_out{1, 2};
    problem.addPostProcessing(
        ctx, "ParaviewExportIntegrationPointResultsAtNodes",
        {{"OutputFileName",
          "ParallelReadModeTestOutput-Strain-" + std::to_string(p.tcase)},
         {"Materials", {materials_out}},
         {"Results", "Strain"}}) |
        or_die;
    //     problem.addPostProcessing(
    //         "ParaviewExportIntegrationPointResultsAtNodes",
    //         {{"OutputFileName",
    //           "ParallelReadModeTestOutput-Stress-" +
    //           std::to_string(p.tcase)},
    //          {"Materials", {materials_out}},
    //          {"Results", "Stress"}});
    // solving the problem
    problem.solve(ctx, 0, 1) | or_die;
    problem.executePostProcessings(ctx, 0, 1) | or_die;
    checkSolution(ctx, problem, p.tcase) | or_die;
  }
}

int main(int argc, char* argv[]) {
  mfem_mgis::initialize(argc, argv);
  auto ctx = mgis::Context{};
  const auto p = parseCommandLineOptions(argc, argv);
  executeMFEMMGISTest(ctx, p);
  return EXIT_SUCCESS;
}
