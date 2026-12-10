/*!
 * \file   tests/ImposedNormalDisplacementTest.cxx
 * \brief  Test of the multi-point constraints with a non linear resolution.
 * It reproduces the problem solved by MFEM Example 28 with a finite strain
 * Saint Venant Kirchhoff material and an incremental loading.
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <tuple>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NormalSlidingConstraint.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  //! \brief result of a single resolution
  struct RunOutput {
    //! \brief unknowns at the end of the last time step
    std::vector<mfem_mgis::real> u;
    //! \brief maximum constraint violation over all the time steps
    mfem_mgis::real max_constraint_violation = 0.0;
    //! \brief total number of Newton iterations
    mfem_mgis::size_type nb_iterations = 0;
  };  // end of struct RunOutput

  /*!
   * \brief solve the sliding problem with the given load level
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] load: magnitude of the imposed push force
   * \param[in] nbsteps: number of time steps
   * \param[in] check_constraint: constraint used to check the constraint
   * violation
   * \return the output of the resolution, invalid on failure
   */
  std::optional<RunOutput> run(
      mfem_mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const mfem_mgis::real load,
      const mfem_mgis::size_type nbsteps,
      const mfem_mgis::NormalSlidingConstraint& check_constraint,
      const bool export_results = false) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    // building the non linear problem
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
                     {"ConstrainedNewton", mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    // materials: Saint Venant Kirchhoff material with a Young's modulus and
    // a Poisson's ratio such that the first and the second Lamé coefficients
    // are equal to 1, so that the small strain limit coincides with the
    // linear problem solved by MFEM Example 28
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "YoungModulus", 2.5) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "PoissonRatio", 0.25) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "YoungModulus", 2.5) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "PoissonRatio", 0.25) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // boundary conditions: the push force applied on the right boundary
    // (attribute 2), which increases linearly with time
    problem.addBoundaryCondition(
        ctx,
        make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
            ctx, problem.getFiniteElementDiscretization(), 2,
            [load](const mfem_mgis::real t) noexcept { return load * t; }) |
            or_die) |
        or_die;
    // multi-point constraints: the normal displacement is constrained on the
    // bottom (attribute 1) and on the left (attribute 4) boundaries, while
    // the tangential displacement is free, as in MFEM Example 28
    problem.addConstraint(ctx,
                          make_unique<mfem_mgis::NormalSlidingConstraint>(
                              ctx, problem.getFiniteElementDiscretization(),
                              std::vector<mfem_mgis::size_type>{1, 4}) |
                              or_die) |
        or_die;
    // set the linear solver. The UMFPack direct solver is used in sequential
    // computations and MUMPS in parallel computations, so that the linear
    // systems arising at each Newton iteration are solved exactly
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // Paraview export of the results, so that the deformed configuration can
    // be inspected. In Paraview, the *Warp By Vector* filter applied to the
    // displacement field provides the displaced mesh, as MFEM Example 28's
    // displaced.mesh does for GLVis.
    if (export_results) {
      problem.addPostProcessing(ctx, "ParaviewExportResults",
                                {{"OutputFileName",
                                  "ImposedNormalDisplacement"}}) |
          or_die;
    }
    // time loop
    auto output = RunOutput{};
    const auto& B = check_constraint.getConstraintMatrix();
    const auto dt = 1.0 / nbsteps;
    auto t = 0.0;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        std::ignore =
            ctx.registerErrorMessage("non linear solver did not converge");
        return {};
      }
      output.nb_iterations += r.iterations;
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      // checking that the constraints are satisfied
      for (int row = 0; row != B.Height(); ++row) {
        auto violation = mfem_mgis::real{};
        for (int j = 0; j != B.RowSize(row); ++j) {
          violation += B.GetRowEntries(row)[j] * u(B.GetRowColumns(row)[j]);
        }
        violation = std::abs(violation);
        output.max_constraint_violation =
            std::max(output.max_constraint_violation, violation);
      }
      problem.executePostProcessings(ctx, t, dt) | or_die;
      problem.update(ctx) | or_die;
      t += dt;
    }
    // storing the solution
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    output.u.resize(u.Size());
    for (int i = 0; i != u.Size(); ++i) {
      output.u[i] = u(i);
    }
    return output;
  }  // end of run

  /*!
   * \brief read the linear reference solution
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return the reference solution, invalid on failure
   */
  std::optional<std::vector<mfem_mgis::real>> read_reference(
      mfem_mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    std::ifstream in(parameters.reference_file);
    if (!in) {
      std::ignore = ctx.registerErrorMessage("cannot open reference file");
      return {};
    }
    auto ref = std::vector<mfem_mgis::real>{};
    auto value = mfem_mgis::real{};
    while (in >> value) {
      ref.push_back(value);
    }
    return ref;
  }  // end of read_reference

  /*!
   * \brief scale a vector
   * \param[in] v: vector to be scaled
   * \param[in] a: scaling factor
   * \return the scaled vector
   */
  std::vector<mfem_mgis::real> scaled(const std::vector<mfem_mgis::real>& v,
                                      const mfem_mgis::real a) {
    auto w = v;
    for (auto& e : w) {
      e *= a;
    }
    return w;
  }  // end of scaled

  /*!
   * \brief compute the relative L2 difference between two vectors
   * \param[in] u: first vector
   * \param[in] v: second vector
   * \return the relative L2 difference
   */
  mfem_mgis::real relative_difference(const std::vector<mfem_mgis::real>& u,
                                      const std::vector<mfem_mgis::real>& v) {
    auto err = mfem_mgis::real{};
    auto ref_norm = mfem_mgis::real{};
    for (std::size_t i = 0; i != u.size(); ++i) {
      const auto diff = u[i] - v[i];
      err += diff * diff;
      ref_norm += v[i] * v[i];
    }
    return std::sqrt(err) / std::sqrt(ref_norm);
  }  // end of relative_difference

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  {
    constexpr const auto dim = mfem_mgis::size_type{2};
    // magnitude of the push force applied in MFEM Example 28
    constexpr const auto full_load = mfem_mgis::real(5e-2);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // constraint used to check the constraint violation. It is built on a
    // standalone finite element discretization built from the same
    // parameters, hence the constraint matrix is the same as the one held
    // by the problems solved below
    auto fed =
        mfem_mgis::construct<mfem_mgis::FiniteElementDiscretization>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    auto check_constraint =
        mfem_mgis::construct<mfem_mgis::NormalSlidingConstraint>(
            ctx, fed, std::vector<mfem_mgis::size_type>{1, 4}) |
        or_die;
    if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
      // In parallel computations, the dof numbering differs from the
      // sequential one, hence the comparison with the linear reference
      // solution is skipped and the test only checks that the full load
      // resolution converges and that the constraints are satisfied
      auto ofull = run(ctx, parameters, full_load, nbsteps, check_constraint);
      if (!ofull) {
        mfem_mgis::getErrorStream() << "a resolution failed\n"
                                    << ctx.getErrorMessage() << "\n";
        success = false;
      } else {
        constexpr const auto max_violation = mfem_mgis::real(1e-12);
        if (ofull->max_constraint_violation > max_violation) {
          mfem_mgis::getErrorStream()
              << "the constraints are not satisfied: maximum violation = "
              << ofull->max_constraint_violation << "\n";
          success = false;
        }
        mfem_mgis::getOutputStream()
            << "parallel computation: convergence checked\n";
      }
#else  /* MFEM_USE_MPI */
      mfem_mgis::getErrorStream()
          << "parallel computations are not supported\n";
      success = false;
#endif /* MFEM_USE_MPI */
    } else {
      // linear reference solution, obtained as in ConstrainedSlidingTest
      auto ref = read_reference(ctx, parameters);
      if (!ref) {
        success = false;
      } else {
        // first run: the full load, as in MFEM Example 28. The results are
        // exported to Paraview so that the deformed configuration can be
        // inspected
        auto ofull =
            run(ctx, parameters, full_load, nbsteps, check_constraint, true);
        // second and third runs: reduced loads, used to check that the non
        // linear solution converges towards the linear reference solution as
        // the load goes to zero. The relative difference between the non
        // linear solution and the linear reference solution scaled by the
        // load level must behave like O(load)
        constexpr const auto scale1 = mfem_mgis::real(1e-2);
        constexpr const auto scale2 = mfem_mgis::real(1e-3);
        auto orun1 =
            run(ctx, parameters, full_load * scale1, nbsteps, check_constraint);
        auto orun2 =
            run(ctx, parameters, full_load * scale2, nbsteps, check_constraint);
        if (!ofull || !orun1 || !orun2) {
          mfem_mgis::getErrorStream() << "a resolution failed\n"
                                      << ctx.getErrorMessage() << "\n";
          success = false;
        } else {
          // checking the constraint violations
          constexpr const auto max_violation = mfem_mgis::real(1e-12);
          for (const auto& o : {*ofull, *orun1, *orun2}) {
            if (o.max_constraint_violation > max_violation) {
              mfem_mgis::getErrorStream()
                  << "the constraints are not satisfied: maximum violation = "
                  << o.max_constraint_violation << "\n";
              success = false;
            }
          }
          // checking the consistency with the linear reference solution
          const auto err1 =
              relative_difference(orun1->u, scaled(*ref, scale1));
          const auto err2 =
              relative_difference(orun2->u, scaled(*ref, scale2));
          mfem_mgis::getOutputStream()
              << "relative difference with the linear reference solution: "
              << err1 << " (load " << full_load * scale1 << "), " << err2
              << " (load " << full_load * scale2 << ")\n";
          if (!(err2 < 0.5 * err1)) {
            mfem_mgis::getErrorStream()
                << "the non linear solution does not converge towards the "
                   "linear reference solution at the expected rate\n";
            success = false;
          }
          if (!(err2 < 1e-3)) {
            mfem_mgis::getErrorStream()
                << "the non linear solution is too far away from the linear "
                   "reference solution\n";
            success = false;
          }
          mfem_mgis::getOutputStream()
              << "Newton iterations: " << ofull->nb_iterations
              << " (full load), " << orun1->nb_iterations
              << " (reduced load 1), " << orun2->nb_iterations
              << " (reduced load 2)\n";
          mfem_mgis::getOutputStream() << "maximum constraint violations: "
                                       << ofull->max_constraint_violation
                                       << ", " << orun1->max_constraint_violation
                                       << ", " << orun2->max_constraint_violation
                                       << "\n";
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
