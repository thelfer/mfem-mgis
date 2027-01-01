/*!
 * \file   tests/mechanics/UnilateralRevertSubSteppingTest.cxx
 * \brief  Regression test for the H3 audit finding: the state of a unilateral
 * constraint must be discarded by `revert`, so that dividing a time step and
 * resolving it in two sub-steps gives the same result as resolving it directly
 * in two time steps from the beginning.
 *
 * Two identical non linear evolution problems with a unilateral contact on a
 * cylinder whose centre moves linearly with time are compared:
 * - problem A solves the full time step [0,1], calls `revert`, then resolves
 *   [0,0.5] and [0.5,1];
 * - problem B resolves [0,0.5] and [0.5,1] directly.
 * The intermediate and final solutions of A and B must be almost identical,
 * the active-set iteration counts reported after each solve must match, and
 * the active set of A must be empty right after the revert. The last check is
 * the sensitive one: without the H3 fix, the active set computed during the
 * discarded full step of A survives the `revert`, although the active-set
 * loop re-derives the correct set anyway, which hides the defect in the
 * solutions.
 *
 * \author Thomas Helfer
 * \date   24/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  /*!
   * \brief an 8x8 unit square, partitioned over the processes in parallel
   * \tparam parallel: boolean stating if the computation is parallel
   * \return the mesh
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh() {
    auto m = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto n = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        partition[i] =
            (n == 1) || (x[0] < 0.5) ? 0 : 1 + static_cast<int>((n - 1) * x[1]);
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
#else  /* MFEM_USE_MPI */
    return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
  }  // end of buildMesh

  /*!
   * \brief copy the unknowns into a plain vector
   * \param[in] v: vector of unknowns
   * \return the copy
   */
  static std::vector<real> snapshot(const mfem::Vector& v) {
    std::vector<real> s(v.Size());
    for (size_type i = 0; i != v.Size(); ++i) {
      s[i] = v[i];
    }
    return s;
  }  // end of snapshot

  /*!
   * \brief maximum absolute difference between two vectors
   * \param[in] a: first vector
   * \param[in] b: second vector
   * \return the maximum absolute difference
   */
  static real maxDiff(const std::vector<real>& a,
                      const std::vector<real>& b) {
    auto d = real{};
    for (size_type i = 0; i != a.size(); ++i) {
      d = std::max(d, std::abs(a[i] - b[i]));
    }
    return d;
  }  // end of maxDiff

  /*!
   * \brief build a non linear evolution problem with a unilateral contact on a
   * cylinder whose centre moves linearly with time. The square is clamped on
   * the boundary 1 and the contact is prescribed on the boundary 3. The centre
   * of the cylinder is yc(t) = 3.06 - 0.16 t, so that the contact is partial
   * and its extent varies with time: at t = 0.5 the cylinder is at yc = 2.98
   * and at t = 1 it is at yc = 2.9, which gives different active sets
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in, out] success: state of the test
   * \return the problem, or an empty optional on failure
   */
  template <bool parallel>
  static std::optional<std::pair<NonLinearEvolutionProblem,
                                 RigidBodyUnilateralContact*>>
  buildContactProblem(Context& ctx, const TestParameters& parameters,
                      bool& success) {
    auto or_die = ctx.getFatalFailureHandler();
    auto ofed =
        construct<FiniteElementDiscretization>(
            ctx, buildMesh<parallel>(),
            Parameters{{"FiniteElementFamily", "H1"},
                       {"FiniteElementOrder", parameters.order},
                       {"UnknownsSize", 2}});
    if (isInvalid(ofed)) {
      getErrorStream() << "the finite element discretization should be built\n"
                       << ctx.getErrorMessage() << "\n";
      success = false;
      return std::nullopt;
    }
    auto& fed = *ofed;
    auto oproblem =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}});
    if (isInvalid(oproblem)) {
      getErrorStream() << "the problem should be built\n"
                       << ctx.getErrorMessage() << "\n";
      success = false;
      return std::nullopt;
    }
    auto& problem = *oproblem;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.0) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const size_type i : {0, 1}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    // the centre of the cylinder moves linearly with time
    const auto yc = [](const real t) noexcept { return 3.06 - 0.16 * t; };
    auto contact =
        std::make_unique<RigidBodyUnilateralContact>(fed, std::vector<size_type>{3});
    // the raw pointer stays valid after the move, as the problem owns the
    // constraint: it allows checking the active set directly
    RigidBodyUnilateralContact* const contact_ptr = contact.get();
    contact->setStrategy(constraintStrategy(parameters));
    contact->defineRigidBodyOuterSurface(
        ctx,
        [yc](const real x, const real y, const real t) noexcept {
          return std::hypot(x - 0.5, y - yc(t)) - 2;
        },
        [yc](const real x, const real y, const real t) noexcept {
          return (x - 0.5) / std::hypot(x - 0.5, y - yc(t));
        },
        [yc](const real x, const real y, const real t) noexcept {
          return (y - yc(t)) / std::hypot(x - 0.5, y - yc(t));
        }) |
        or_die;
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, problem, parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-12},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    return std::make_pair(std::move(*oproblem), contact_ptr);
  }  // end of buildContactProblem

  /*!
   * \brief run the comparison between the revert-and-halve resolution (A) and
   * the fresh two-step resolution (B)
   * \tparam parallel: boolean stating if the computation is parallel
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return true on success
   */
  template <bool parallel>
  static bool execute(Context& ctx, const TestParameters& parameters) {
    auto success = true;
    auto oA = buildContactProblem<parallel>(ctx, parameters, success);
    if (!success) {
      return false;
    }
    auto oB = buildContactProblem<parallel>(ctx, parameters, success);
    if (!success) {
      return false;
    }
    auto& A = oA->first;
    auto& B = oB->first;
    auto* const contactA = oA->second;
    // A: solve the full time step, discard it with revert, then halve it
    auto rA1 = A.solve(ctx, real{0}, real{1});
    if (!rA1.status) {
      getErrorStream() << "the full time step of A should converge\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    // the active set of the discarded full step must not survive the revert:
    // with the H3 fix, the contact resets its active rows and the height of
    // the constraint matrix is back to zero. The check is gated on the height
    // before the revert, as some processes may own no contact row in parallel
    const auto height_before_revert =
        contactA->getConstraintMatrix().Height();
    A.revert(ctx);
    const auto height_after_revert =
        contactA->getConstraintMatrix().Height();
    if ((height_before_revert != 0) && (height_after_revert != 0)) {
      getErrorStream()
          << "the active set of A has not been cleared by revert (height: "
          << height_after_revert << " instead of 0)\n";
      success = false;
    }
    auto rAmid = A.solve(ctx, real{0}, real{0.5});
    if (!rAmid.status) {
      getErrorStream() << "the first sub-step of A should converge\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    const auto uAmid = snapshot(A.getUnknowns(ets));
    A.update(ctx);
    auto rAfinal = A.solve(ctx, real{0.5}, real{0.5});
    if (!rAfinal.status) {
      getErrorStream() << "the second sub-step of A should converge\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    const auto uAfinal = snapshot(A.getUnknowns(ets));
    // B: resolve directly in two time steps
    auto rBmid = B.solve(ctx, real{0}, real{0.5});
    if (!rBmid.status) {
      getErrorStream() << "the first time step of B should converge\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    const auto uBmid = snapshot(B.getUnknowns(ets));
    B.update(ctx);
    auto rBfinal = B.solve(ctx, real{0.5}, real{0.5});
    if (!rBfinal.status) {
      getErrorStream() << "the second time step of B should converge\n"
                       << ctx.getErrorMessage() << "\n";
      return false;
    }
    const auto uBfinal = snapshot(B.getUnknowns(ets));
    // the results must be almost identical
    const auto dMid = maxDiff(uAmid, uBmid);
    const auto dFinal = maxDiff(uAfinal, uBfinal);
    if (dMid > 1e-9) {
      getErrorStream() << "the intermediate solution of A (revert + halve) "
                          "differs from B (max diff: "
                       << dMid << ")\n";
      success = false;
    }
    if (dFinal > 1e-9) {
      getErrorStream() << "the final solution of A (revert + halve) differs "
                          "from B (max diff: "
                       << dFinal << ")\n";
      success = false;
    }
    // the number of active-set iterations must be reported after each solve
    // and be the same for A and B. This assertion documents the user facing
    // contract; note that it is not sensitive to H3 by itself, as the
    // active-set loop re-stabilises whatever its starting set: the sensitive
    // check is the height of the constraint matrix right after the revert
    if (rAmid.active_set_iterations != rBmid.active_set_iterations) {
      getErrorStream()
          << "the number of active-set iterations differs for the first "
             "sub-step (A: "
          << rAmid.active_set_iterations << ", B: "
          << rBmid.active_set_iterations << ")\n";
      success = false;
    }
    if (rAfinal.active_set_iterations != rBfinal.active_set_iterations) {
      getErrorStream()
          << "the number of active-set iterations differs for the second "
             "sub-step (A: "
          << rAfinal.active_set_iterations << ", B: "
          << rBfinal.active_set_iterations << ")\n";
      success = false;
    }
    return success;
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    success = execute<true>(ctx, parameters);
#else
    success = false;
#endif /* MFEM_USE_MPI */
  } else {
    success = execute<false>(ctx, parameters);
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main