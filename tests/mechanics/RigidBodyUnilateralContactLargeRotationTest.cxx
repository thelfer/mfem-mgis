/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactLargeRotationTest.cxx
 * \brief  consistent linearization of the unilateral contact constraint under
 * a large rotation of the indenter, issue #582 (phase 3)
 *
 * An elliptical indenter rotates about its centre while descending on the top
 * boundary of an elastic block, under the finite strain hypothesis. The
 * indenter is eccentric (the semi-axes are 1.6 and 1.0), so the normal of its
 * outer surface rotates significantly during the step: the contact point
 * slides over a significant part of the indenter and the body configuration
 * at the end of the step differs from the configuration at the beginning by
 * 0.4 rad. This is the large-rotation case of the issue: with the frozen
 * normal of the initial scheme the rows of the constraint would point in a
 * direction which differs from the normal at the contact by a macroscopic
 * angle, whereas the consistent linearization refreshes the normal at the
 * deformed position of the nodes at each active-set iteration and assembles
 * the curvature term of the KKT tangent.
 *
 * The test checks, for both a fine (16 steps) and a coarse (1 step) time
 * discretization:
 *
 * 1. the mechanism: every candidate row is aligned with the normal of the
 *    indenter outer surface at the deformed position of the node. The
 *    reference node positions are recovered by projecting the coordinate
 *    functions onto the finite element space, as in
 *    RigidBodyUnilateralContactHertzTest, and the expected normals are
 *    recomputed independently from a rebuilt ellipse. Guards check that the
 *    case is not vacuous: the normal at the deformed position differs from
 *    the normal at the reference position, and the body configuration at the
 *    final time differs from the configuration at the initial time;
 * 2. the coarse and fine solutions agree: the final equilibrium state depends
 *    only on the final position of the indenter, not on the path followed to
 *    reach it.
 *
 * The flat punch regression cases, under which the normal is constant in
 * space and the curvature term vanishes, are
 * RigidBodyUnilateralContactMotionTest and
 * RigidBodyUnilateralContactHertzTest: their analytical solutions are
 * untouched by the consistent linearization.
 *
 * \author Thomas Helfer
 * \date   25/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <vector>
#include <mfem/fem/coefficient.hpp>
#include <mfem/fem/gridfunc.hpp>
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

using tfel::math::makeTVector2D;

namespace {

  //! \brief semi-axis of the elliptical indenter along the body x axis
  constexpr const auto a = mfem_mgis::real(1.6);
  //! \brief semi-axis of the elliptical indenter along the body y axis
  constexpr const auto b = mfem_mgis::real(1.0);
  //! \brief x coordinate of the centre of the indenter
  constexpr const auto cx = mfem_mgis::real(0.5);
  //! \brief y coordinate of the centre of the indenter at t = 0: its lowest
  //! point, at y = cy0 - b = 1.05, lies just above the top boundary of the
  //! block
  constexpr const auto cy0 = mfem_mgis::real(2.05);
  //! \brief total duration of the time loop
  constexpr const auto T = mfem_mgis::real(4.0);
  //! \brief total descent of the indenter
  constexpr const auto descent = mfem_mgis::real(0.15);
  //! \brief angular velocity of the indenter: the body rotates by omega T =
  //! 0.4 rad over the time loop
  constexpr const auto omega = mfem_mgis::real(0.1);
  //! \brief tolerance on the alignment of the rows with the normal at the
  //! deformed position of the nodes
  constexpr const auto alignment_tolerance = mfem_mgis::real(1e-8);
  //! \brief guard on the rotation of the normal between the reference and
  //! deformed positions: below this value the case would not exercise the
  //! deformed-position refresh
  constexpr const auto rotation_guard = mfem_mgis::real(1e-5);
  //! \brief guard on the rotation of the body configuration between the
  //! initial and final times: below this value the case would not exercise
  //! the large rotation
  constexpr const auto configuration_rotation_guard = mfem_mgis::real(1e-3);

  /*!
   * \brief the motion of the indenter: descent with the velocity
   * (0, -descent / T) and rotation with the angular velocity omega. The
   * centre of the ellipse is at the origin of the body frame, so that the
   * rotation is about the centre of the indenter
   */
  mfem_mgis::RigidBodyMotion2D indenter_motion() noexcept {
    return mfem_mgis::RigidBodyMotion2D(
        makeTVector2D(cx, cy0), makeTVector2D(0.0, -descent / T), 0.0, omega);
  }

  /*!
   * \brief the indenter, rebuilt with the same geometry and motion: used by
   * the checks, independently of the constraint
   */
  mfem_mgis::EllipseRigidBody2D buildIndenter() noexcept {
    const auto alpha = 0.0;
    const mfem_mgis::RigidBodyOrientation2D axes{
        {std::cos(alpha), -std::sin(alpha)},
        {std::sin(alpha), std::cos(alpha)}};
    return mfem_mgis::EllipseRigidBody2D(makeTVector2D(0.0, 0.0),
                                         std::array<mfem_mgis::real, 2>{a, b},
                                         axes, indenter_motion());
  }

  /*!
   * \brief build a non linear evolution problem solved with the
   * ConstrainedNewtonSolver: a linear elastic material with lambda = mu = 1
   * in plane strain. The bottom boundary (attribute 1) is clamped, which
   * removes the rigid body modes and makes the problem well posed. It shares
   * no node with the contacted top boundary (attribute 3)
   */
  mfem_mgis::NonLinearEvolutionProblem buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {16, 16})},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {"ConstrainedNewton", mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
            or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m1.s0, &m1.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.0) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const auto i : {0, 1}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    return problem;
  }  // end of buildProblem

  /*!
   * \brief run the indentation with the given number of time steps and check
   * the mechanism: every candidate row must be aligned with the normal of
   * the indenter outer surface at the deformed position of the node, and the
   * case must not be vacuous. The indenter is a rotated, descending ellipse,
   * see the file documentation
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] nbsteps: number of time steps
   * \param[out] n_active: number of active rows at the end of the loop
   * \param[in, out] mech_ok: set to false if a mechanism check fails
   * \return the final unknowns
   */
  mfem::Vector runIndentation(mgis::Context& ctx,
                              const mfem_mgis::unit_tests::TestParameters&
                                  parameters,
                              const mfem_mgis::size_type nbsteps,
                              int& n_active, bool& mech_ok) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildProblem(ctx, parameters);
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    contact->defineRigidBody(ctx,
                             std::make_unique<mfem_mgis::EllipseRigidBody2D>(
                                 buildIndenter())) |
        or_die;
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // the rows of the contact constraint are refreshed at each Newton
    // iteration (`ConstrainedNewtonSolver::refreshConstraintRows`, issue
    // #582): the residual driven to zero is the residual of the continuous
    // constraint, whose tangent contains the curvature term assembled by the
    // enforcement, so that the Newton iteration on the coupled system is
    // consistent and converges quadratically, as in
    // RigidBodyUnilateralContactConsistentLinearizationTest. The iteration
    // cap is the one of that test: without the per-iteration refresh, the
    // aggressive transients of the rotating indenter converged linearly
    // (ratio ~ 0.15) and needed more iterations; see the progress notes of
    // issue #582.
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto t = mfem_mgis::real{};
    const auto dt = T / static_cast<mfem_mgis::real>(nbsteps);
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      if (!problem.solve(ctx, t, dt)) {
        mfem_mgis::getErrorStream()
            << "non convergence of the nonlinear algorithm (" << nbsteps
            << " steps)\n"
            << ctx.getErrorMessage() << "\n";
        std::exit(EXIT_FAILURE);
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    // the candidate rows must be aligned with the normal of the indenter
    // outer surface at the deformed position of the nodes: this is the
    // consistent linearization of the contact constraint, issue #582. The
    // reference position of the nodes is obtained by projecting the
    // coordinate functions onto the finite element space, as in
    // RigidBodyUnilateralContactHertzTest, which avoids any assumption on the
    // numbering of the local degrees of freedom. The true degrees of freedom
    // are numbered component by component, hence the remainder modulo the
    // number of degrees of freedom per component identifies the node and the
    // quotient gives the component, and the finite element order shall be 1
    auto fed = problem.getFiniteElementDiscretization();
    const auto u = problem.getUnknowns(mfem_mgis::ets);
    if (u.Size() != 2 * fed.getMesh<false>().GetNV()) {
      mfem_mgis::getErrorStream()
          << "the test requires a finite element order of 1\n";
      std::exit(EXIT_FAILURE);
    }
    auto& fespace = const_cast<mfem_mgis::FiniteElementSpace<false>&>(
        fed.getFiniteElementSpace<false>());
    const auto n_per_comp = fespace.GetTrueVSize() / 2;
    auto coords = std::vector<std::vector<mfem_mgis::real>>(
        2, std::vector<mfem_mgis::real>(n_per_comp));
    for (auto d = 0; d != 2; ++d) {
      mfem::VectorFunctionCoefficient coeff(
          2, [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
      mfem_mgis::GridFunction<false> f(&fespace);
      f.ProjectCoefficient(coeff);
      mfem::Vector values;
      f.GetTrueDofs(values);
      for (auto t = 0; t != n_per_comp; ++t) {
        coords[d][t] = values[t];
      }
    }
    // the indenter, rebuilt with the same geometry and motion
    const mfem_mgis::EllipseRigidBody2D indenter = buildIndenter();
    // direct check of the refresh contract: the rows must follow an arbitrary
    // estimate of the unknowns, not only the solution of the last active-set
    // iteration. The estimate is perturbed at one of the contacted nodes,
    // the rows are refreshed and their alignment with the normal at the
    // perturbed deformed position is checked; the refresh is then restored
    // at the solution, so that the checks below read the rows at the
    // solution. NOTE: the refresh rebuilds the candidate matrix: the pointer
    // used below to select the perturbed node is re-acquired inside the
    // block, and the pointer read by the main checks is acquired after it
    {
      auto u_pert = u;
      auto pert_node = -1;
      const auto* const cand0 = contact_ptr->getCandidateConstraintMatrix().get();
      for (int r = 0; r != cand0->Height(); ++r) {
        if (cand0->RowSize(r) != 0) {
          pert_node = cand0->GetRowColumns(r)[0] % n_per_comp;
          break;
        }
      }
      if (pert_node == -1) {
        mfem_mgis::getErrorStream()
            << "no candidate row: the refresh check would be vacuous\n";
        mech_ok = false;
      } else {
        // the horizontal component of the node is moved by 1e-2: the normal
        // at the perturbed deformed position differs from the normal at the
        // solution by much more than the alignment tolerance below. A
        // vertical perturbation would be vacuous for a node lying on the
        // axis of the indenter, where the normal is vertical: the horizontal
        // perturbation rotates it everywhere, at worst by the local curvature
        u_pert[pert_node] += mfem_mgis::real(1e-2);
        if (!contact_ptr->refreshConstraintRows(ctx, u_pert)) {
          mfem_mgis::getErrorStream()
              << "refreshConstraintRows failed at the perturbed estimate\n";
          mech_ok = false;
        } else {
          const auto& exposed = contact_ptr->getConstraintMatrix();
          auto worst = mfem_mgis::real{};
          auto perturbed_rotation = mfem_mgis::real{};
          for (int k = 0; k != exposed.Height(); ++k) {
            if (exposed.RowSize(k) == 0) {
              continue;
            }
            const auto node = exposed.GetRowColumns(k)[0] % n_per_comp;
            const auto x_ref =
                makeTVector2D(coords[0][node], coords[1][node]);
            const auto x_pert = makeTVector2D(
                x_ref[0] + u_pert[node],
                x_ref[1] + u_pert[node + n_per_comp]);
            const auto x_sol = makeTVector2D(
                x_ref[0] + u[node], x_ref[1] + u[node + n_per_comp]);
            const auto n_pert = indenter.normal(x_pert, T);
            const auto n_sol = indenter.normal(x_sol, T);
            const auto n_pert_norm =
                std::sqrt(n_pert[0] * n_pert[0] + n_pert[1] * n_pert[1]);
            const auto n_sol_norm =
                std::sqrt(n_sol[0] * n_sol[0] + n_sol[1] * n_sol[1]);
            if ((n_pert_norm == 0.0) || (n_sol_norm == 0.0)) {
              continue;
            }
            perturbed_rotation = std::max(
                perturbed_rotation,
                1.0 - (n_pert[0] * n_sol[0] + n_pert[1] * n_sol[1]) /
                          (n_pert_norm * n_sol_norm));
            auto n_row = std::array<mfem_mgis::real, 2>{0.0, 0.0};
            auto row_norm_sq = mfem_mgis::real{};
            for (int j = 0; j != exposed.RowSize(k); ++j) {
              const auto comp = exposed.GetRowColumns(k)[j] / n_per_comp;
              const auto e = exposed.GetRowEntries(k)[j];
              n_row[comp] += e;
              row_norm_sq += e * e;
            }
            const auto row_norm = std::sqrt(row_norm_sq);
            auto dot = mfem_mgis::real{};
            for (auto c = 0; c != 2; ++c) {
              dot += (n_row[c] / row_norm) * (n_pert[c] / n_pert_norm);
            }
            worst = std::max(worst, std::abs(1.0 - std::abs(dot)));
          }
          if (worst > 1e-8) {
            mfem_mgis::getErrorStream()
                << "the refreshed rows do not follow the perturbed estimate "
                << "(deviation: " << worst << ")\n";
            mech_ok = false;
          }
          if (perturbed_rotation < 1e-5) {
            mfem_mgis::getErrorStream()
                << "the perturbation does not move the normal (rotation: "
                << perturbed_rotation
                << "): the refresh check would be vacuous\n";
            mech_ok = false;
          }
        }
        // the refresh is restored at the solution
        if (!contact_ptr->refreshConstraintRows(ctx, u)) {
          mfem_mgis::getErrorStream()
              << "refreshConstraintRows failed at the solution\n";
          mech_ok = false;
        }
      }
    }
    // the candidate matrix, re-acquired after the refreshes: the main checks
    // read the rows at the solution
    const auto* candidates = contact_ptr->getCandidateConstraintMatrix().get();
    // largest deviation from the unit normal at the deformed position,
    // largest rotation of the normal between the reference and deformed
    // positions and largest rotation of the body configuration between the
    // initial and final times: the two last ones prove that the test case
    // exercises the effect, else the checks would be vacuous
    auto deviation = mfem_mgis::real{};
    auto rotation = mfem_mgis::real{};
    auto configuration_rotation = mfem_mgis::real{};
    for (int r = 0; r != candidates->Height(); ++r) {
      if (candidates->RowSize(r) == 0) {
        continue;
      }
      const auto col0 = candidates->GetRowColumns(r)[0];
      const auto node = col0 % n_per_comp;
      const auto x_ref =
          makeTVector2D(coords[0][node], coords[1][node]);
      const auto x_def = makeTVector2D(
          coords[0][node] + u(node), coords[1][node] + u(node + n_per_comp));
      const auto n_def = indenter.normal(x_def, T);
      const auto n_ref = indenter.normal(x_ref, T);
      const auto n_0 = indenter.normal(x_ref, 0.0);
      const auto n_def_norm = std::sqrt(n_def[0] * n_def[0] + n_def[1] * n_def[1]);
      const auto n_ref_norm = std::sqrt(n_ref[0] * n_ref[0] + n_ref[1] * n_ref[1]);
      const auto n_0_norm = std::sqrt(n_0[0] * n_0[0] + n_0[1] * n_0[1]);
      if ((n_def_norm == 0.0) || (n_ref_norm == 0.0) || (n_0_norm == 0.0)) {
        continue;  // the normal is undefined
      }
      // the row entries are the row scale times the components of the unit
      // contact normal: gathering them by component and normalizing yields
      // the contact normal carried by the row, up to the orientation factor
      // sigma, which is absorbed by the absolute value below
      auto n_row = std::array<mfem_mgis::real, 2>{0.0, 0.0};
      auto row_norm_sq = mfem_mgis::real{};
      for (int j = 0; j != candidates->RowSize(r); ++j) {
        const auto comp = candidates->GetRowColumns(r)[j] / n_per_comp;
        const auto e = candidates->GetRowEntries(r)[j];
        n_row[comp] += e;
        row_norm_sq += e * e;
      }
      const auto row_norm = std::sqrt(row_norm_sq);
      auto dot_def = mfem_mgis::real{};
      for (auto k = 0; k != 2; ++k) {
        dot_def += (n_row[k] / row_norm) * (n_def[k] / n_def_norm);
      }
      const auto cos_def_ref =
          (n_def[0] * n_ref[0] + n_def[1] * n_ref[1]) /
          (n_def_norm * n_ref_norm);
      const auto cos_0_T =
          (n_0[0] * n_ref[0] + n_0[1] * n_ref[1]) / (n_0_norm * n_ref_norm);
      deviation = std::max(deviation, std::abs(1.0 - std::abs(dot_def)));
      rotation = std::max(rotation, 1.0 - cos_def_ref);
      configuration_rotation =
          std::max(configuration_rotation, 1.0 - cos_0_T);
    }
    if (deviation > alignment_tolerance) {
      mfem_mgis::getErrorStream()
          << "the contact rows are not aligned with the normal of the indenter "
          << "outer surface at the deformed position of the nodes (deviation: "
          << deviation << ", " << nbsteps << " steps)\n";
      mech_ok = false;
    }
    if (rotation < rotation_guard) {
      mfem_mgis::getErrorStream()
          << "the normal at the deformed position does not differ from the "
          << "normal at the reference position (rotation: " << rotation
          << "): the test case does not exercise the consistent "
          << "linearization\n";
      mech_ok = false;
    }
    if (configuration_rotation < configuration_rotation_guard) {
      mfem_mgis::getErrorStream()
          << "the body configuration at the final time does not differ from "
          << "the configuration at the initial time (rotation: "
          << configuration_rotation
          << "): the test case does not exercise the large rotation\n";
      mech_ok = false;
    }
    n_active = contact_ptr->getConstraintMatrix().Height();
    mfem_mgis::getOutputStream()
        << nbsteps << " steps: " << n_active << " active rows, deviation "
        << deviation << ", normal rotation " << rotation << ", configuration "
        << "rotation " << configuration_rotation << "\n";
    return u;
  }  // end of runIndentation

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  const auto check = [&success](const bool b,
                                const std::string_view msg) noexcept {
    if (!b) {
      mfem_mgis::getErrorStream()
          << "RigidBodyUnilateralContactLargeRotationTest: " << msg << "\n";
      success = false;
    }
  };
  // the fine discretization is the reference: within a small step the
  // indenter barely moves, so the contact normal is nearly exact whatever
  // the linearization
  int n_active_fine = 0;
  bool mech_ok_fine = true;
  const auto u_fine =
      runIndentation(ctx, parameters, 16, n_active_fine, mech_ok_fine);
  // the coarse discretization: a single large step, within which the
  // indenter rotates by 0.4 rad and the contact point slides over a
  // significant part of the indenter
  int n_active_coarse = 0;
  bool mech_ok_coarse = true;
  const auto u_coarse =
      runIndentation(ctx, parameters, 1, n_active_coarse, mech_ok_coarse);
  check(mech_ok_fine && mech_ok_coarse,
        "the contact rows must be aligned with the normal of the indenter "
        "outer surface at the deformed position of the nodes");
  check(n_active_fine > 0 && n_active_coarse > 0,
        "the contact must be active at the end of the indentation");
  if (u_fine.Size() != u_coarse.Size()) {
    mfem_mgis::getErrorStream()
        << "the two solutions have different sizes\n";
    return EXIT_FAILURE;
  }
  // the coarse solution must match the fine reference: the final state
  // depends only on the final position of the indenter, not on the time
  // discretization
  auto diff_max = mfem_mgis::real{};
  auto ref_max = mfem_mgis::real{};
  for (int k = 0; k != u_fine.Size(); ++k) {
    diff_max = std::max(diff_max, std::abs(u_coarse[k] - u_fine[k]));
    ref_max = std::max(ref_max, std::abs(u_fine[k]));
  }
  const auto eps = std::numeric_limits<mfem_mgis::real>::epsilon();
  const auto diff_rel = diff_max / std::max(ref_max, eps);
  mfem_mgis::getOutputStream() << "max |u| (fine reference) = " << ref_max
                               << "\n";
  mfem_mgis::getOutputStream()
      << "coarse (1 step, " << n_active_coarse
      << " active rows) vs fine (16 steps, " << n_active_fine
      << " active rows): Linf difference = " << diff_max
      << ", relative = " << diff_rel << "\n";
  check(diff_rel < 1e-6,
        "the coarse-step solution does not match the fine-step reference: the "
        "consistent linearization of the contact constraint is not path "
        "independent");
  mfem_mgis::getOutputStream() << (success ? "OK\n" : "FAILED\n");
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}