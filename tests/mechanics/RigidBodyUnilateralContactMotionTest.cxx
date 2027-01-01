/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactMotionTest.cxx
 * \brief  Test of the unilateral contact with a rigid body carrying a
 * prescribed motion.
 *
 * The kinematics of the moving bodies is first checked against hand-made
 * values: a rotating and translating line and a translating circle.
 *
 * The constraint is then checked on the unit square in the hypothesis of
 * plane strain, with lambda = mu = 1:
 *
 * 1. a flat rigid punch, modelled by a LineRigidBody2D translating downward
 * with the speed `v`, descends on the top boundary. The normal displacement
 * is constrained on the left and bottom boundaries. Before the contact, i.e.
 * as long as `h(t) = 1 + g0 - v t > 1`, the constraint is inactive and the
 * solution vanishes. Once the punch has reached the top boundary, the contact
 * is active and the normal displacement on the top boundary is equal to the
 * gap `h(t) - 1`. The analytical solution is
 *
 * ```
 * u(x, y) = ( 0, 0 )                                  (inactive)
 * u(x, y) = ( -(h - 1) x / 3, (h - 1) y )             (active)
 * ```
 *
 * The body translating without rotating, the gap measured at the deformed
 * position of the nodes is exact and the solution does not depend on the
 * small strain hypothesis.
 *
 * 2. a circle of radius 2, modelled by a CircleRigidBody2D translating
 * downward, indents the top boundary, the bottom boundary being clamped. The
 * contact is checked against the invariants of the active-set method: the
 * nodal contact forces are positive and the nodes do not penetrate the body
 * at their deformed position, which is guaranteed by default, where the gap
 * is measured at the deformed position. Under the small strain hypothesis,
 * where the gap is measured at the reference position of the nodes, the
 * solution differs from the default one, because the body is curved.
 *
 * 3. the motion of a rigid body can be added after the constraint has been
 * added to the problem: the LineRigidBody2D of the flat punch is built
 * without motion, the constraint is defined and added, then the motion is
 * added through the handle sharing the body. The contact normal, frozen at
 * the initial time, is refreshed at the beginning of the first time step and
 * the solution matches the analytical solution of the first test.
 * \author Thomas Helfer
 * \date   19/12/2026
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
#include <optional>
#include <string_view>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

using tfel::math::makeTVector2D;
using tfel::math::makeTVector3D;

namespace {

  /*!
   * \brief check the kinematics of the moving rigid bodies against hand-made
   * values
   * \param[in, out] success: set to false if a check fails
   */
  void checkKinematics(bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream()
            << "RigidBodyUnilateralContactMotionTest: " << msg << "\n";
        success = false;
      }
    };
    // a line translating with the velocity (0.1, 0) and rotating with the
    // angular velocity pi/2; the line reads, in the body frame,
    // (x - (1, 0)) . (0, -1) = 0
    const auto w = M_PI / 2;
    const mfem_mgis::RigidBodyMotion2D motion(makeTVector2D(0.0, 0.0),
                                              makeTVector2D(0.1, 0.0), 0.0, w);
    const mfem_mgis::LineRigidBody2D line(makeTVector2D(1.0, 0.0),
                                          makeTVector2D(0.0, -1.0), motion);
    check(line.hasMotion(), "the line should carry a motion");
    const auto t = 1.0;
    const auto x = makeTVector2D(0.5, 0.2);
    // at t = 1, the rotation angle is pi/2 and the origin is at (0.1, 0);
    // writing c = cos(theta) and s = sin(theta), the expected values read:
    // - toLocal(x, t) = transpose(R) . (x - origin), hence
    //   toLocal[1] = -s (x0 - 0.1) + c x1
    // - distance = (toLocal - (1, 0)) . (0, -1) = -toLocal[1]
    // - normal = R . (0, -1) = (s, -c)
    // - velocity = (0.1, 0) + w x (x - origin) =
    //   (0.1 - w x1, w (x0 - 0.1))
    const auto c = std::cos(w * t);
    const auto s = std::sin(w * t);
    const auto dx = x[0] - 0.1 * t;
    // toLocal[1] = -s dx + c x1, hence distance = -toLocal[1]
    const auto expected_distance = s * dx - c * x[1];
    const auto expected_normal = makeTVector2D(s, -c);
    const auto expected_velocity = makeTVector2D(0.1 - w * x[1], w * dx);
    const auto tol = 1e-14;
    check(std::abs(line.distance(x, t) - expected_distance) < tol,
          "invalid distance to the rotating line");
    const auto n = line.normal(x, t);
    check(std::abs(n[0] - expected_normal[0]) < tol &&
              std::abs(n[1] - expected_normal[1]) < tol,
          "invalid normal of the rotating line");
    const auto v = line.velocity(x, t);
    check(std::abs(v[0] - expected_velocity[0]) < tol &&
              std::abs(v[1] - expected_velocity[1]) < tol,
          "invalid velocity of the rotating line");
    // a circle translating downward with the velocity (0, -0.05); the circle
    // reads, in the body frame, |x - (0.5, 0)| = 2
    const mfem_mgis::RigidBodyMotion2D cmotion(
        makeTVector2D(0.0, 3.0), makeTVector2D(0.0, -0.05), 0.0, 0.0);
    const mfem_mgis::CircleRigidBody2D circle(makeTVector2D(0.5, 0.0), 2.0,
                                              cmotion);
    check(circle.hasMotion(), "the circle should carry a motion");
    // at t = 2, the center is at (0.5, 2.9); for x = (0.9, 1.2), the expected
    // values read:
    // - distance = |x - center| - 2 = sqrt(0.4^2 + 1.7^2) - 2
    // - normal = (x - center) / |x - center|
    // - velocity = (0, -0.05)
    const auto tc = 2.0;
    const auto xc = makeTVector2D(0.9, 1.2);
    const auto center = makeTVector2D(0.5, 2.9);
    const auto radial = xc - center;
    const auto radial_norm =
        std::sqrt(radial[0] * radial[0] + radial[1] * radial[1]);
    const auto expected_cd = radial_norm - 2.0;
    const auto expected_cn = radial / radial_norm;
    const auto expected_cv = makeTVector2D(0.0, -0.05);
    check(std::abs(circle.distance(xc, tc) - expected_cd) < tol,
          "invalid distance to the translating circle");
    const auto cn = circle.normal(xc, tc);
    check(std::abs(cn[0] - expected_cn[0]) < tol &&
              std::abs(cn[1] - expected_cn[1]) < tol,
          "invalid normal of the translating circle");
    const auto cv = circle.velocity(xc, tc);
    check(std::abs(cv[0] - expected_cv[0]) < tol &&
              std::abs(cv[1] - expected_cv[1]) < tol,
          "invalid velocity of the translating circle");
    // the Hessian of the signed distance is the gradient of the outward unit
    // normal: check distanceHessian against a central difference of the normal
    // along two independent directions. The circle is curved, so the Hessian
    // is available and reads (I - n ⊗ n) / |x_l - center|
    const auto hess = circle.distanceHessian(xc, tc);
    check(hess.has_value(), "the circle Hessian should be available");
    if (hess.has_value()) {
      const auto eps = 1e-6;
      const auto ht = 1e-6;
      for (const auto& v : {makeTVector2D(1.0, 0.0), makeTVector2D(0.0, 1.0)}) {
        const auto n_p = circle.normal(xc + eps * v, tc);
        const auto n_m = circle.normal(xc - eps * v, tc);
        const auto fd = (n_p - n_m) / (2.0 * eps);
        const auto hd = (*hess) * v;
        check(std::abs(hd[0] - fd[0]) < ht && std::abs(hd[1] - fd[1]) < ht,
              "invalid circle distance Hessian");
      }
    }
    // the ellipse: the Hessian of the signed distance is the shape operator
    // of the parallel surface at distance d, kappa / (1 + d kappa) e ⊗ e,
    // mapped to the global frame; it is checked against a central difference
    // of the normal, as for the circle. The ellipse has semi-axes (1.5, 0.7),
    // is rotated by 0.4 rad in the body frame, translates downward with the
    // velocity (0, -0.1) and rotates with 0.3 rad/s
    const auto alpha = 0.4;
    const mfem_mgis::RigidBodyOrientation2D ellipse_axes{
        {std::cos(alpha), -std::sin(alpha)},
        {std::sin(alpha), std::cos(alpha)}};
    const mfem_mgis::RigidBodyMotion2D ellipse_motion(
        makeTVector2D(0.0, 2.0), makeTVector2D(0.0, -0.1), 0.0, 0.3);
    const mfem_mgis::EllipseRigidBody2D ellipse(
        makeTVector2D(0.3, 0.2), std::array<real, 2>{1.5, 0.7}, ellipse_axes,
        ellipse_motion);
    check(ellipse.hasMotion(), "the ellipse should carry a motion");
    // at t = 1.5 the ellipse has descended by 0.15: the query point lies
    // well below the ellipse, outside
    const auto te = 1.5;
    const auto xe = makeTVector2D(0.5, 0.2);
    const auto ehess = ellipse.distanceHessian(xe, te);
    check(ehess.has_value(), "the ellipse Hessian should be available");
    if (ehess.has_value()) {
      const auto eps_e = 1e-6;
      const auto ht_e = 1e-6;
      for (const auto& v :
           {makeTVector2D(1.0, 0.0), makeTVector2D(0.3, 1.0)}) {
        const auto n_p = ellipse.normal(xe + eps_e * v, te);
        const auto n_m = ellipse.normal(xe - eps_e * v, te);
        const auto fd = (n_p - n_m) / (2.0 * eps_e);
        const auto hd = (*ehess) * v;
        check(std::abs(hd[0] - fd[0]) < ht_e && std::abs(hd[1] - fd[1]) < ht_e,
              "invalid ellipse distance Hessian");
      }
      check(std::abs((*ehess)(0, 1) - (*ehess)(1, 0)) < 1e-14,
            "the ellipse distance Hessian should be symmetric");
    }
    // the ellipsoid: same check, along three independent directions, which
    // pin down the full symmetric matrix. The ellipsoid has semi-axes
    // (1.6, 1.1, 0.5), translates downward and does not rotate
    const tfel::math::tmatrix<3, 3, real> id3{
        {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    const mfem_mgis::RigidBodyMotion3D ellipsoid_motion(
        makeTVector3D(0.0, 0.0, 0.0), makeTVector3D(0.0, 0.0, -0.1), id3,
        makeTVector3D(0.0, 0.0, 0.0));
    const mfem_mgis::EllipsoidRigidBody3D ellipsoid(
        makeTVector3D(0.1, 0.2, 0.3), std::array<real, 3>{1.6, 1.1, 0.5}, id3,
        ellipsoid_motion);
    check(ellipsoid.hasMotion(), "the ellipsoid should carry a motion");
    // at t = 1 the ellipsoid has descended by 0.1: the query point lies below
    // the ellipsoid, outside
    const auto tz = 1.0;
    const auto xz = makeTVector3D(0.3, 0.4, -1.2);
    const auto zhess = ellipsoid.distanceHessian(xz, tz);
    check(zhess.has_value(), "the ellipsoid Hessian should be available");
    if (zhess.has_value()) {
      const auto eps_z = 1e-6;
      const auto ht_z = 1e-6;
      for (const auto& v : {makeTVector3D(1.0, 0.0, 0.0),
                           makeTVector3D(0.2, 1.0, 0.3),
                           makeTVector3D(0.1, 0.2, 1.0)}) {
        const auto n_p = ellipsoid.normal(xz + eps_z * v, tz);
        const auto n_m = ellipsoid.normal(xz - eps_z * v, tz);
        const auto fd = (n_p - n_m) / (2.0 * eps_z);
        const auto hd = (*zhess) * v;
        check(std::abs(hd[0] - fd[0]) < ht_z &&
                  std::abs(hd[1] - fd[1]) < ht_z &&
                  std::abs(hd[2] - fd[2]) < ht_z,
              "invalid ellipsoid distance Hessian");
      }
      auto asymmetry = real{};
      for (auto i = 0; i != 3; ++i) {
        for (auto j = 0; j != 3; ++j) {
          asymmetry = std::max(asymmetry,
                               std::abs((*zhess)(i, j) - (*zhess)(j, i)));
        }
      }
      check(asymmetry < 1e-14,
            "the ellipsoid distance Hessian should be symmetric");
    }
    // a fixed circle carries no motion and its velocity vanishes
    const mfem_mgis::CircleRigidBody2D fixed_circle(makeTVector2D(0.5, 0.0),
                                                    2.0, std::nullopt);
    check(!fixed_circle.hasMotion(), "the fixed circle should carry no motion");
    const auto fv = fixed_circle.velocity(xc, 0.0);
    check(std::abs(fv[0]) < tol && std::abs(fv[1]) < tol,
          "the velocity of the fixed circle should vanish");
    // the kinematics of the 3D motions is checked in the same way; here we
    // only check that a plane translating downward provides the expected
    // distance and normal
    const mfem_mgis::RigidBodyMotion3D motion3d(
        makeTVector3D(0.0, 0.0, 0.0), makeTVector3D(0.0, 0.0, -1.0),
        ::tfel::math::tmatrix<3, 3, real>{
            {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}},
        makeTVector3D(0.0, 0.0, 0.0));
    const mfem_mgis::PlaneRigidBody3D plane(
        makeTVector3D(0.0, 0.0, 1.0), makeTVector3D(0.0, 0.0, -1.0), motion3d);
    // at t = 0.5, the plane reads z = 0.5; for x = (0.2, 0.3, 0.1), the
    // expected distance is 0.5 - 0.1 = 0.4 and the normal is (0, 0, -1)
    const auto x3 = makeTVector3D(0.2, 0.3, 0.1);
    check(std::abs(plane.distance(x3, 0.5) - 0.4) < tol,
          "invalid distance to the translating plane");
    const auto n3 = plane.normal(x3, 0.5);
    check(std::abs(n3[0]) < tol && std::abs(n3[1]) < tol &&
              std::abs(n3[2] + 1.0) < tol,
          "invalid normal of the translating plane");
    check(plane.hasMotion(), "the plane should carry a motion");
    const auto v3 = plane.velocity(x3, 0.5);
    check(std::abs(v3[0]) < tol && std::abs(v3[1]) < tol &&
              std::abs(v3[2] + 1.0) < tol,
          "invalid velocity of the translating plane");
  }  // end of checkKinematics

  /*!
   * \brief build a non linear evolution problem solved with the
   * ConstrainedNewtonSolver: a linear elastic material with lambda = mu = 1
   * in plane strain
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
                {"NumberOfUniformRefinements", 0},  // faster for testing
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
    return problem;
  }  // end of buildProblem

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  checkKinematics(success);
  // 1. the flat rigid punch, modelled by a LineRigidBody2D translating
  // downward, descends on the top boundary of the unit square
  {
    // initial gap between the punch and the top boundary
    constexpr const auto g0 = mfem_mgis::real(0.01);
    // downward speed of the punch
    constexpr const auto v = mfem_mgis::real(0.03);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    auto problem = buildProblem(ctx, parameters);
    // the normal displacement is constrained on the left boundary (attribute
    // 1) and on the bottom boundary (attribute 1), while the tangential
    // displacement is free. These constraints remove the rigid body modes,
    // which makes the problem well posed, and are compatible with the
    // analytical solution used below
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4, 1}}}) |
        or_die;
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    // the outer surface of the punch reads y = 1 + g0 - v t: in the body
    // frame, the line passes through the origin and its outward normal,
    // pointing away from the body, is (0, -1); the motion places the line at
    // y = 1 + g0 - v t in the global frame
    contact->defineRigidBody(
        ctx, std::make_unique<mfem_mgis::LineRigidBody2D>(
                makeTVector2D(0.0, 0.0), makeTVector2D(0.0, -1.0),
                mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 1.0 + g0),
                                             makeTVector2D(0.0, -v), 0.0,
                                             0.0))) |
        or_die;
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // nodes owned by the process, used to evaluate the analytical solution.
    // The finite element order shall be 1, so that each node carries one
    // degree of freedom per component
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
    const auto n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // comparing the solution with the analytical solution
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      // height of the punch at the end of the time step
      const auto h = 1.0 + g0 - v * t;
      // the contact is active once the punch has reached the top boundary
      const auto is_active = h < 1.0;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto& vertex = nodes[node];
        const auto x = vertex[0];
        const auto y = vertex[1];
        // analytical solution for lambda = mu = 1: before the contact the
        // solution vanishes; once the contact is active, the normal
        // displacement on the top boundary is equal to the gap h - 1, the
        // horizontal stress vanishes on the right boundary, hence the
        // horizontal strain is -(h - 1) / 3 and the vertical strain is
        // h - 1
        const auto expected_x = is_active ? -(h - 1.0) * x / 3.0 : 0.0;
        const auto expected_y = is_active ? (h - 1.0) * y : 0.0;
        // NOTE: the true degrees of freedom are numbered component by
        // component, hence the degree of freedom associated with the x
        // component of node `node` is `node` and the one associated with
        // the y component is `nvs + node`
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      mfem_mgis::unit_tests::computeNorms(problem, err, ref_norm);
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints. The contact constraint has been added last, hence its
      // multipliers are the last entries of the vector. They are the nodal
      // contact forces and must be positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = contact_ptr->getConstraintMatrix().Height();
      const auto expected_n_active = is_active ? n_candidates : 0;
      mfem_mgis::getOutputStream()
          << "line punch, step " << i + 1 << ": h = " << h << ", L2 error on "
          << "the displacement: " << err << " (analytical norm: " << ref_norm
          << "), active rows: " << n_active
          << " (expected: " << expected_n_active << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (n_active != expected_n_active) {
        mfem_mgis::getErrorStream()
            << "the number of active rows does not match the expected value\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no contacted
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        mfem_mgis::getOutputStream() << ", nodal contact forces: [" << lam_min
                                     << ", " << lam_max << "]\n";
        if (lam_min < -1e-10) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be positive (lambda = "
              << lam_max << ")\n";
          success = false;
        }
      }
    }
  }
  // 2. the circle indents the top boundary: the gap is measured at the
  // deformed position of the nodes by default and at their reference position
  // under the small strain hypothesis; the two solutions must differ, because
  // the body is curved
  {
    constexpr const auto nbsteps = mfem_mgis::size_type{4};
    // the circle of radius 2, centered at (0.5, 3.1) at t = 0, descends with
    // the speed 0.06: its lowest point reaches y = 1.1 - 0.06 t
    const auto radius = mfem_mgis::real(2.0);
    const auto speed = mfem_mgis::real(0.06);
    auto problem_fs = buildProblem(ctx, parameters);
    // the bottom boundary (attribute 1) is clamped, which removes the rigid
    // body modes and makes the problem well posed. It shares no node with the
    // contacted top boundary (attribute 3), as required by the elimination
    // strategy, even though the normal of the curved body is not aligned with
    // the components of the mesh at the corner nodes
    for (const auto i : {0, 1}) {
      problem_fs.addUniformDirichletBoundaryCondition(
          ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    auto contact_fs =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem_fs.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    contact_fs->defineRigidBody(
        ctx, std::make_unique<mfem_mgis::CircleRigidBody2D>(
                 makeTVector2D(0.5, 3.1), radius,
                 mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 0.0),
                                              makeTVector2D(0.0, -speed), 0.0,
                                              0.0))) |
        or_die;
    auto* contact_fs_ptr = contact_fs.get();
    problem_fs.addBoundaryCondition(ctx, std::move(contact_fs)) | or_die;
    auto problem_ss = buildProblem(ctx, parameters);
    for (const auto i : {0, 1}) {
      problem_ss.addUniformDirichletBoundaryCondition(
          ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    auto contact_ss =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem_ss.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    contact_ss->defineRigidBody(
        ctx, std::make_unique<mfem_mgis::CircleRigidBody2D>(
                 makeTVector2D(0.5, 3.1), radius,
                 mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 0.0),
                                              makeTVector2D(0.0, -speed), 0.0,
                                              0.0))) |
        or_die;
    contact_ss->setSmallStrainHypothesis(true);
    auto* contact_ss_ptr = contact_ss.get();
    problem_ss.addBoundaryCondition(ctx, std::move(contact_ss)) | or_die;
    // set the linear solvers and the solver parameters
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx,
                                           problem_fs, parameters);
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx,
                                           problem_ss, parameters);
    const auto solver_parameters =
        mfem_mgis::Parameters{{"VerbosityLevel", 0},
                              {"RelativeTolerance", 1e-10},
                              {"AbsoluteTolerance", 1e-14},
                              {"MaximumNumberOfIterations", 10}};
    problem_fs.setSolverParameters(ctx, solver_parameters) | or_die;
    problem_ss.setSolverParameters(ctx, solver_parameters) | or_die;
    // nodes owned by the process, used to check the penetration
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem_fs);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
    // the circle, used to evaluate the signed distance at the deformed
    // position of the nodes
    const mfem_mgis::CircleRigidBody2D circle(
        makeTVector2D(0.5, 3.1), radius,
        mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 0.0),
                                     makeTVector2D(0.0, -speed), 0.0, 0.0));
    // time loop: both problems are solved with the same time steps
    auto t = 0.0;
    const auto dt = 1.0;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      t += dt;
      auto r_fs = problem_fs.solve(ctx, t - dt, dt);
      if (!r_fs) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm (finite strain)\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      auto r_ss = problem_ss.solve(ctx, t - dt, dt);
      if (!r_ss) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm (small strain)\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem_fs.update(ctx) | or_die;
      problem_ss.update(ctx) | or_die;
      const auto& u_fs = problem_fs.getUnknowns(mfem_mgis::ets);
      const auto& u_ss = problem_ss.getUnknowns(mfem_mgis::ets);
      if (u_fs.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      // the nodal contact forces must be non negative and the active
      // constraints must be satisfied, for both hypotheses. The contact
      // constraint has been added last, hence its multipliers are the last
      // entries of the vector
      auto checkMultipliers =
          [&success, &ctx](mfem_mgis::NonLinearEvolutionProblem& problem,
                           const mfem_mgis::RigidBodyUnilateralContact& contact,
                           const std::string_view hypothesis) {
            mfem::Vector lambda;
            if (!problem.getConstraintMultipliers(ctx, lambda)) {
              mfem_mgis::getErrorStream()
                  << "cannot recover the Lagrange multipliers\n"
                  << ctx.getErrorMessage() << "\n";
              success = false;
              return;
            }
            const auto n_active = contact.getConstraintMatrix().Height();
            for (int k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
              if (lambda(k) < -1e-8) {
                mfem_mgis::getErrorStream()
                    << "the nodal contact force must be non negative ("
                    << hypothesis << ", lambda = " << lambda(k) << ")\n";
                success = false;
              }
            }
          };
      checkMultipliers(problem_fs, *contact_fs_ptr, "finite strain");
      checkMultipliers(problem_ss, *contact_ss_ptr, "small strain");
      // the gap is measured at the deformed position of the nodes by default:
      // no node penetrates the body. This check requires a finite element
      // order of 1, so that the degrees of freedom are numbered component by
      // component
      const auto umax = static_cast<mfem_mgis::real>(u_fs.Normlinf());
      const auto penetration_tol = 1e-8 * (1.0 + umax);
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto& vertex = nodes[node];
        const auto x_def = makeTVector2D(vertex[0] + u_fs(node),
                                         vertex[1] + u_fs(nvs + node));
        const auto d = circle.distance(x_def, t);
        if (d < -penetration_tol) {
          mfem_mgis::getErrorStream()
              << "the node " << node << " penetrates the body at its "
              << "deformed position (signed distance: " << d << ")\n";
          success = false;
          break;
        }
      }
      // the active constraints must be satisfied
      auto checkConstraints =
          [&success](mfem_mgis::RigidBodyUnilateralContact& contact,
                     const mfem::Vector& u, const std::string_view hypothesis,
                     const std::string_view msg) {
            const auto& C = contact.getConstraintMatrix();
            auto Cu = mfem::Vector(C.Height());
            C.Mult(u, Cu);
            Cu -= contact.getConstraintRHS();
            for (int r = 0; r != C.Height(); ++r) {
              if (std::abs(Cu[r]) > 1e-12) {
                mfem_mgis::getErrorStream()
                    << "invalid displacement (" << hypothesis << ", " << msg
                    << ", row " << r << ", residual: " << Cu[r] << ")\n";
                success = false;
                break;
              }
            }
          };
      checkConstraints(*contact_fs_ptr, u_fs, "finite strain", "circle");
      checkConstraints(*contact_ss_ptr, u_ss, "small strain", "circle");
      // the two solutions must differ, because the body is curved: the gap
      // measured at the deformed position does not reduce to the gap measured
      // at the reference position
      auto du = mfem::Vector(u_fs.Size());
      for (int k = 0; k != du.Size(); ++k) {
        du[k] = u_fs[k] - u_ss[k];
      }
      const auto du_norm =
          du.Size() != 0 ? static_cast<mfem_mgis::real>(du.Normlinf()) : 0.0;
      // the contact is active once the lowest point of the circle has reached
      // the top boundary, i.e. as soon as 1.1 - 0.06 t < 1
      const auto is_active = (1.1 - speed * t) < 1.0;
      mfem_mgis::getOutputStream()
          << "circle, step " << i + 1 << ": t = " << t
          << ", lowest point: " << 1.1 - speed * t
          << ", active rows: " << contact_fs_ptr->getConstraintMatrix().Height()
          << " (finite "
          << "strain) / " << contact_ss_ptr->getConstraintMatrix().Height()
          << " (small strain), Linf difference: " << du_norm << "\n";
      if (is_active && du_norm < 1e-8) {
        mfem_mgis::getErrorStream()
            << "the small strain hypothesis shall change the solution when "
            << "the body is curved\n";
        success = false;
      }
    }
  }
  // 3. the motion of a rigid body can be added after the constraint has been
  // added to the problem: the contact normal, frozen at the initial time, is
  // then refreshed. The flat punch of the first test is used again: the
  // LineRigidBody2D is built without motion, the constraint is defined and
  // added, then the motion is added through the handle sharing the body. The
  // solution must match the analytical solution of the first test
  {
    constexpr const auto g0 = mfem_mgis::real(0.01);
    constexpr const auto v = mfem_mgis::real(0.03);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    auto problem = buildProblem(ctx, parameters);
    // the normal displacement is constrained on the left boundary (attribute
    // 1) and on the bottom boundary (attribute 1), as in the first test
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4, 1}}}) |
        or_die;
    // the line of the punch, built without motion: in the body frame, the
    // line passes through the origin and its outward normal, pointing away
    // from the body, is (0, -1)
    mfem_mgis::RigidBodyHandle punch(
        std::make_unique<mfem_mgis::LineRigidBody2D>(
            makeTVector2D(0.0, 0.0), makeTVector2D(0.0, -1.0), std::nullopt));
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    contact->defineRigidBody(ctx, punch) | or_die;
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // the motion is added after the constraint has been added: the outer
    // surface of the punch reads y = 1 + g0 - v t once the constraint has
    // taken the motion into account
    punch.addMotion(
        ctx, mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 1.0 + g0),
                                          makeTVector2D(0.0, -v), 0.0, 0.0)) |
        or_die;
    // set the linear solver and the solver parameters
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
    const auto n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      if (!problem.solve(ctx, t, dt)) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      // height of the punch at the end of the time step
      const auto h = 1.0 + g0 - v * t;
      // the contact is active once the punch has reached the top boundary
      const auto is_active = h < 1.0;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto& vertex = nodes[node];
        const auto x = vertex[0];
        const auto y = vertex[1];
        // analytical solution, as in the first test
        const auto expected_x = is_active ? -(h - 1.0) * x / 3.0 : 0.0;
        const auto expected_y = is_active ? (h - 1.0) * y : 0.0;
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      mfem_mgis::unit_tests::computeNorms(problem, err, ref_norm);
      // the contact constraint has been added last, hence its multipliers are
      // the last entries of the vector: they are the nodal contact forces and
      // must be positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = contact_ptr->getConstraintMatrix().Height();
      const auto expected_n_active = is_active ? n_candidates : 0;
      mfem_mgis::getOutputStream()
          << "line punch with a motion added after the constraint, step "
          << i + 1 << ": h = " << h << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), active rows: " << n_active
          << " (expected: " << expected_n_active << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        mfem_mgis::getErrorStream()
            << "the solution does not match the analytical solution\n";
        success = false;
      }
      if (n_active != expected_n_active) {
        mfem_mgis::getErrorStream()
            << "the number of active rows does not match the expected value\n";
        success = false;
      }
      if (n_active != 0) {
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
        }
        if (lam_min < -1e-10) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
