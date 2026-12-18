/*!
 * \file   tests/EvolvingRigidBodySurfaceTest.cxx
 * \brief  Mechanism test for the actualisation of the contact normal of the
 * `RigidBodyUnilateralContact` constraint when the position and the shape of
 * the rigid body evolve in time.
 *
 * The rigid body outer surface is a plane whose normal rotates with time:
 * ```
 * f(x, y, t) = y cos(t) - x sin(t) + 2
 * ```
 * so that `grad f = (-sin(t), cos(t))`. The contact is prescribed on the
 * bottom boundary of the unit square, whose outward normal is `(0, -1)`: the
 * contact normal of each candidate row is therefore `(sin(t), -cos(t))`, and
 * the ratio of the x and y entries of each candidate row is `-tan(t)`.
 *
 * Two checks are performed, without solving any problem:
 *
 * - with `defineRigidBodyOuterSurface`, the contact normals are refreshed at
 *   the beginning of each time step: after `updateConstraintValue(ctx, t)`
 *   the ratio of the x and y entries of each candidate row is `-tan(t)`;
 * - with `defineRigidBodyOuterSurfaceWithFixedShape`, the contact normals are
 *   frozen at their initial evaluation (t = 0), where the normal is
 *   `(0, -1)`: the x entry of each candidate row vanishes and stays vanishing
 *   at any time.
 * \author Thomas Helfer
 * \date   13/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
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
  {
    // building the non linear problem: only the finite element discretization
    // is used here, no problem is solved
    auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
                       ctx,
                       mfem_mgis::Parameters{
                           {"MeshFileName", parameters.mesh_file},
                           {"FiniteElementFamily", "H1"},
                           {"FiniteElementOrder", parameters.order},
                           {"UnknownsSize", dim},
                           {"NumberOfUniformRefinements", 0},
                           {"Hypothesis", "PlaneStrain"},
                           {"NonLinearSolver",
                            mfem_mgis::Parameters{{parameters.nonlinear_solver,
                                                   mfem_mgis::Parameters{}}}},
                           {"Parallel", bool(parameters.parallel)}}) |
                   or_die;
    auto fed = problem.getFiniteElementDiscretization();
    const auto* mesh = &fed.getMesh<false>();
    const auto nvs = mesh->GetNV();
    // the rigid body outer surface: a plane whose normal rotates with time
    auto f = [](const mfem_mgis::real x, const mfem_mgis::real y,
                const mfem_mgis::real t) noexcept {
      return y * std::cos(t) - x * std::sin(t) + 2.0;
    };
    auto df_dx = [](const mfem_mgis::real, const mfem_mgis::real,
                    const mfem_mgis::real t) noexcept { return -std::sin(t); };
    auto df_dy = [](const mfem_mgis::real, const mfem_mgis::real,
                    const mfem_mgis::real t) noexcept { return std::cos(t); };
    // the true degrees of freedom are numbered component by component: the
    // degree of freedom associated with the x component of a node is smaller
    // than the degree of freedom associated with its y component
    const auto check_row_normals =
        [&success, nvs](const mfem::SparseMatrix& C, const mfem_mgis::real t,
                        const std::string& case_name) {
          const auto expected_ratio = -std::tan(t);
          for (int r = 0; r != C.Height(); ++r) {
            auto x_entry = mfem_mgis::real{0.0};
            auto y_entry = mfem_mgis::real{0.0};
            auto has_x = false;
            auto has_y = false;
            for (int j = 0; j != C.RowSize(r); ++j) {
              const auto col = C.GetRowColumns(r)[j];
              const auto val = C.GetRowEntries(r)[j];
              if (col < nvs) {
                x_entry = val;
                has_x = true;
              } else {
                y_entry = val;
                has_y = true;
              }
            }
            if (!has_x || !has_y) {
              mfem_mgis::getErrorStream()
                  << case_name << ": candidate row " << r
                  << " does not hold both components of the contact normal\n";
              success = false;
              continue;
            }
            const auto ratio = x_entry / y_entry;
            if (std::abs(ratio - expected_ratio) > 1e-9) {
              mfem_mgis::getErrorStream()
                  << case_name << ": candidate row " << r
                  << ": x/y ratio = " << ratio << " instead of -tan(" << t
                  << ") = " << expected_ratio << "\n";
              success = false;
            }
          }
        };
    // ---- evolving surface: the normals are refreshed at each time step ----
    {
      auto contact =
          mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
              ctx, fed, std::vector<mfem_mgis::size_type>{2}) |
          or_die;
      contact->defineRigidBodyOuterSurface(f, df_dx, df_dy);
      for (const auto t : {0.5, 1.0}) {
        if (!contact->updateConstraintValue(ctx, t)) {
          mfem_mgis::getErrorStream()
              << "evolving surface: updateConstraintValue failed\n"
              << ctx.getErrorMessage() << "\n";
          success = false;
          break;
        }
        check_row_normals(*contact->getCandidateConstraintMatrix(), t,
                          "evolving surface");
      }
      if (success) {
        mfem_mgis::getOutputStream()
            << "evolving surface: the candidate row normals track the surface "
            << "derivatives at the end of each time step\n";
      }
    }
    // ---- fixed shape: the normals are frozen at their initial evaluation ----
    {
      auto contact =
          mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
              ctx, fed, std::vector<mfem_mgis::size_type>{2}) |
          or_die;
      contact->defineRigidBodyOuterSurfaceWithFixedShape(f, df_dx, df_dy);
      for (const auto t : {0.5, 1.0}) {
        if (!contact->updateConstraintValue(ctx, t)) {
          mfem_mgis::getErrorStream()
              << "fixed shape: updateConstraintValue failed\n"
              << ctx.getErrorMessage() << "\n";
          success = false;
          break;
        }
        const auto* C = contact->getCandidateConstraintMatrix();
        for (int r = 0; r != C->Height(); ++r) {
          // the normal is frozen at t = 0, where it is (0, -1): the x entry
          // vanishes
          auto has_x = false;
          auto has_y = false;
          for (int j = 0; j != C->RowSize(r); ++j) {
            const auto col = C->GetRowColumns(r)[j];
            if (col < nvs) {
              has_x = true;
            } else {
              has_y = true;
            }
          }
          if (has_x || !has_y) {
            mfem_mgis::getErrorStream()
                << "fixed shape: candidate row " << r
                << " was refreshed although the shape is fixed (has_x = "
                << has_x << ")\n";
            success = false;
          }
        }
      }
      if (success) {
        mfem_mgis::getOutputStream()
            << "fixed shape: the candidate row normals are frozen at their "
            << "initial evaluation\n";
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}