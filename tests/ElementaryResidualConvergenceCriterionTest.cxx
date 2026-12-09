/*!
 * \file   tests/ElementaryResidualConvergenceCriterionTest.cxx
 * \brief  Tests of the ElementaryResidualConvergenceCriterion class
 * \date   09/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string_view>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearSolvers/ElementaryResidualConvergenceCriterion.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief run the tests that do not require a full resolution
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in] problem: non linear evolution problem
   * \return true on success
   */
  template <bool parallel>
  bool runDirectTests(
      mfem_mgis::NonLinearEvolutionProblemImplementation<parallel>& problem) {
    using namespace mfem_mgis;
    auto& fespace = problem.getFiniteElementSpace();
    auto success = true;
    auto check = [&success](const bool c, const std::string_view m) {
      if (!c) {
        mfem_mgis::getErrorStream() << "test failed (" << m << ")\n";
        success = false;
      }
    };
    // a non positive reference residual norm is rejected
    {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(problem, {});
      check(!criterion.setReferenceResidualNorm(lctx, -1.),
            "a negative reference residual norm has been accepted");
      check(!criterion.setReferenceResidualNorm(lctx, 0.),
            "a null reference residual norm has been accepted");
    }
    // the zero residual satisfies the criterion
    {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(problem,
                                                {{"RelativeTolerance", 1e-8}});
      check(criterion.setReferenceResidualNorm(lctx, 1.),
            "a valid reference residual norm has been rejected");
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 0.;
      check(criterion.isSatisfied(lctx, r),
            "the zero residual does not satisfy the criterion");
    }
    // a non zero residual does not satisfy the criterion with zero
    // tolerances
    {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(problem, {});
      check(criterion.setReferenceResidualNorm(lctx, 1.),
            "a valid reference residual norm has been rejected");
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 0.;
      for (auto i = 0; i != r.Size(); ++i) {
        r[i] = 1.;
      }
      check(!criterion.isSatisfied(lctx, r),
            "a non zero residual satisfies the zero tolerance criterion");
    }
    // the absolute tolerance is honoured
    {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(problem,
                                                {{"AbsoluteTolerance", 1e30}});
      check(criterion.setReferenceResidualNorm(lctx, 1.),
            "a valid reference residual norm has been rejected");
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 0.;
      for (auto i = 0; i != r.Size(); ++i) {
        r[i] = 1.;
      }
      check(criterion.isSatisfied(lctx, r),
            "a residual smaller than the absolute tolerance is rejected");
    }
    // the criterion calibrates itself on the first residual if no reference
    // value is provided
    {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(problem,
                                                {{"RelativeTolerance", 1e30}});
      check(!criterion.getReferenceResidualNorm().has_value(),
            "the reference residual norm is set before the first iteration");
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 0.;
      for (auto i = 0; i != r.Size(); ++i) {
        r[i] = 1.;
      }
      check(criterion.isSatisfied(lctx, r),
            "the criterion is not satisfied with a huge relative tolerance");
      const auto orv = criterion.getReferenceResidualNorm();
      // the criterion calibrates itself on the global norm of the residual,
      // so that the reference value is the same on all the processes
      auto expected = std::sqrt(real(r.Size()));
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        auto sq = real(r.Size());
        MPI_Allreduce(MPI_IN_PLACE, &sq, 1, MPI_DOUBLE, MPI_SUM,
                      fespace.GetComm());
        expected = std::sqrt(sq);
      }
#endif /* MFEM_USE_MPI */
      check(orv.has_value() && std::abs(*orv - expected) <= 1e-12 * expected,
            "the self-calibrated reference residual norm is invalid");
    }
    // the reference residuals are computed again when the reference residual
    // norm changes
    {
      auto lctx = Context{};
      ElementaryResidualConvergenceCriterion criterion(problem,
                                                {{"RelativeTolerance", 1.}});
      check(criterion.setReferenceResidualNorm(lctx, 1e12),
            "a valid reference residual norm has been rejected");
      auto r = mfem::Vector(fespace.GetTrueVSize());
      r = 0.;
      for (auto i = 0; i != r.Size(); ++i) {
        r[i] = 1.;
      }
      check(criterion.isSatisfied(lctx, r),
            "the criterion is not satisfied with a huge reference residual");
      check(criterion.setReferenceResidualNorm(lctx, 1e-12),
            "a valid reference residual norm has been rejected");
      check(!criterion.isSatisfied(lctx, r),
            "the reference residuals have not been computed again when the "
            "reference residual norm changed");
    }
    return success;
  }  // end of runDirectTests

}  // end of anonymous namespace

int main(int argc, char** argv) {
  using namespace mfem_mgis;
  initialize(argc, argv);
  auto params = unit_tests::TestParameters{};
  unit_tests::parseCommandLineOptions(params, argc, argv);
  auto ctx = Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto problem = construct<NonLinearEvolutionProblem>(
                     ctx, Parameters{{"MeshFileName", params.mesh_file},
                                     {"FiniteElementFamily", "H1"},
                                     {"FiniteElementOrder", 1},
                                     {"UnknownsSize", 3},
                                     {"Hypothesis", "Tridimensional"},
                                     {"Parallel", bool(params.parallel)}}) |
                 or_die;
  // the mesh contains elements labelled with two different attributes, hence
  // two materials
  for (const size_type m : {1, 2}) {
    problem.addBehaviourIntegrator(ctx, "Mechanics", m, params.library,
                                   params.behaviour) |
        or_die;
    auto& mat = problem.getMaterial(ctx, m, 0) | or_die;
    for (auto* s : {&mat.s0, &mat.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "YoungModulus", 200e9) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.3) |
          or_die;
    }
  }
  // clamped on the first boundary, displacement along x on the second one
  auto fed = problem.getFiniteElementDiscretization();
  for (size_type c = 0; c != 3; ++c) {
    problem.addBoundaryCondition(
        ctx, make_unique<UniformDirichletBoundaryCondition>(ctx, fed, 1, c) |
                 or_die) |
        or_die;
  }
  problem.addBoundaryCondition(
      ctx, make_unique<UniformDirichletBoundaryCondition>(
               ctx, fed, 2, 0, [](const real t) noexcept { return 1e-3 * t; }) |
               or_die) |
      or_die;
  unit_tests::setLinearSolver(may_abort, ctx, problem, params);

  auto success = true;

  // tests that do not require a full resolution
#ifdef MFEM_USE_MPI
  if (params.parallel == 1) {
    success = runDirectTests(problem.getImplementation<true>()) && success;
  } else {
    success = runDirectTests(problem.getImplementation<false>()) && success;
  }
#else
  success = runDirectTests(problem.getImplementation<false>()) && success;
#endif

  // the resolution converges when the element-wise convergence criterion is
  // used
  problem.setSolverParameters(
      ctx, {{"VerbosityLevel", 0},
            {"RelativeTolerance", 1e-12},
            {"AbsoluteTolerance", 0.},
            {"MaximumNumberOfIterations", 50},
            {"ConvergenceCriterion",
             Parameters{
                 {"ElementaryResidual", Parameters{{"RelativeTolerance", 1e-8}}}}}}) |
      or_die;
  auto output = problem.solve(ctx, 0, 1);
  if (!output.status) {
    mfem_mgis::getErrorStream()
        << "test failed (the resolution with the element-wise convergence "
           "criterion did not converge: "
        << ctx.getErrorMessage() << ")\n";
    success = false;
  }

  // the criterion is actually used: an unsatisfiable criterion makes the
  // resolution fail
  problem.setSolverParameters(
      ctx,
      {{"VerbosityLevel", 0},
       {"RelativeTolerance", 1e-12},
       {"AbsoluteTolerance", 0.},
       {"MaximumNumberOfIterations", 3},
       {"ConvergenceCriterion",
        Parameters{{"ElementaryResidual", Parameters{{"RelativeTolerance", 0.},
                                              {"AbsoluteTolerance", 0.}}}}}}) |
      or_die;
  output = problem.solve(ctx, 0, 1);
  if (output.status) {
    mfem_mgis::getErrorStream()
        << "test failed (the resolution converged with an unsatisfiable "
           "criterion)\n";
    success = false;
  }

  if (!success) {
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}