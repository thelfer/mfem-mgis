/*!
 * \file   tests/mechanics/RigidBodyFactoryTest.cxx
 * \brief  Test of the rigid body infrastructure: the RigidBodyFactory and
 * the Parameters constructors of the bodies, the motion of the rigid bodies
 * built by an implicit surface, the definition of the rigid bodies at the
 * mesh discretization level (MeshDiscretization::addRigidBody and
 * MeshDiscretization::getRigidBody) and the definition of the rigid body
 * unilateral contact constraint through parameters.
 *
 * 1. the factory builds the six registered bodies from parameters; the
 *    distance of the built bodies is checked against hand-made values; an
 *    unknown name, invalid parameters (non positive radius or semi-axes,
 *    vanishing normal, missing key) are refused and a message is registered;
 * 2. a rigid body built by an implicit surface which does not depend on the
 *    time accepts a rigid-body motion (addMotion): the distance, the normal
 *    and the velocity are checked against hand-made values; a rigid body
 *    built by an implicit surface which depends on the time refuses the
 *    motion and a message is registered;
 * 3. the type-erased handle refuses a null body, reports the spatial
 *    dimension and forwards the motion; copies of a handle share the body;
 * 4. at the mesh discretization level, addRigidBody accepts a handle or
 *    parameters, refuses a name conflicting with a point, a points set, a
 *    material, a boundary or a rigid body, refuses a body whose dimension
 *    differs from the mesh dimension and an empty name; getRigidBody returns
 *    a handle over the registered body, which shares it: a motion added
 *    through the returned handle is seen by the next call;
 * 5. the unilateral contact constraint is built by the ConstraintFactory
 *    from parameters: the Body parameter is either a factory argument or the
 *    name of a rigid body registered in the mesh discretization. The flat
 *    punch problem of RigidBodyUnilateralContactMotionTest is solved through
 *    both paths and compared with the analytical solution; the invalid Body
 *    parameters are refused and a message is registered.
 * \author Thomas Helfer
 * \date   19/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/ConstraintFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

using tfel::math::makeTVector2D;
using tfel::math::makeTVector3D;

namespace {

  //! \brief initial gap between the punch and the top boundary
  constexpr const auto punch_g0 = mfem_mgis::real(0.01);
  //! \brief downward speed of the punch
  constexpr const auto punch_v = mfem_mgis::real(0.03);

  /*!
   * \brief check the rigid bodies built by the RigidBodyFactory from
   * parameters
   * \param[in, out] success: set to false if a check fails
   */
  void checkFactory(bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream() << "RigidBodyFactoryTest: " << msg << "\n";
        success = false;
      }
    };
    auto ctx = mfem_mgis::Context{};
    auto& f = mfem_mgis::RigidBodyFactory::get();
    // the line: the line reads x . (0, 1) = 0 in the body frame, i.e. the
    // x-axis, with the outward normal (0, 1), hence the distance of
    // (0.5, 0.2) is 0.2
    {
      auto h = f.generate(
          ctx, "Line",
          mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0}},
                                {"Normal", mfem_mgis::list{0.0, 1.0}}});
      check(static_cast<bool>(h), "the Line rigid body shall be built");
      if (h) {
        check(h->dimension() == 2, "the Line rigid body shall be 2D");
        check(!h->hasMotion(), "the Line rigid body shall carry no motion");
        check(std::abs(h->distance(makeTVector2D(0.5, 0.2), 0.0) - 0.2) < 1e-14,
              "invalid distance to the Line rigid body");
      }
    }
    // the circle: the circle reads |x - (0.5, 0)| = 2 in the body frame,
    // hence the distance of (0.5, 2.5) is 0.5
    {
      auto h = f.generate(
          ctx, "Circle",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.5, 0.0}},
                                {"Radius", 2.0}});
      check(static_cast<bool>(h), "the Circle rigid body shall be built");
      if (h) {
        check(h->dimension() == 2, "the Circle rigid body shall be 2D");
        check(std::abs(h->distance(makeTVector2D(0.5, 2.5), 0.0) - 0.5) < 1e-14,
              "invalid distance to the Circle rigid body");
      }
    }
    // the circle carrying a motion: the motion translates the circle with
    // the velocity (0, -0.05); at t = 2, the center is at (0.5, -0.1) and
    // the distance of (0.5, 2.5) is 2.4 - 2 = 0.4
    {
      auto h = f.generate(
          ctx, "Circle",
          mfem_mgis::Parameters{
              {"Center", mfem_mgis::list{0.5, 0.0}},
              {"Radius", 2.0},
              {"Motion", mfem_mgis::Parameters{
                             {"Origin", mfem_mgis::list{0.5, 0.0}},
                             {"Velocity", mfem_mgis::list{0.0, -0.05}}}}});
      check(static_cast<bool>(h),
            "the Circle rigid body carrying a motion shall be built");
      if (h) {
        check(h->hasMotion(), "the Circle rigid body shall carry a motion");
        const auto d = h->distance(makeTVector2D(0.5, 2.5), 2.0);
        // at t = 2, the origin is at (0.5, -0.1); the center in the global
        // frame is origin + (0.5, 0) = (1.0, -0.1); the distance of (0.5,
        // 2.5) is |(0.5, 2.5) - (1.0, -0.1)| - 2 = sqrt(0.25 + 6.76) - 2
        const auto expected = std::sqrt(0.25 + 6.76) - 2.0;
        check(std::abs(d - expected) < 1e-14,
              "invalid distance to the moving Circle rigid body");
      }
    }
    // the ellipse: the ellipse reads (x/2)^2 + y^2 = 1 in the body frame,
    // hence the distance of (3, 0) is 1
    {
      auto h = f.generate(
          ctx, "Ellipse",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}},
                                {"SemiAxes", mfem_mgis::list{2.0, 1.0}}});
      check(static_cast<bool>(h), "the Ellipse rigid body shall be built");
      if (h) {
        check(h->dimension() == 2, "the Ellipse rigid body shall be 2D");
        check(std::abs(h->distance(makeTVector2D(3.0, 0.0), 0.0) - 1.0) < 1e-10,
              "invalid distance to the Ellipse rigid body");
      }
    }
    // the plane: the plane reads (x - (0, 0, 1)) . (0, 0, -1) = 0 in the
    // body frame, hence the distance of (0.2, 0.3, 0.4) is 0.6
    {
      auto h = f.generate(
          ctx, "Plane",
          mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0, 1.0}},
                                {"Normal", mfem_mgis::list{0.0, 0.0, -1.0}}});
      check(static_cast<bool>(h), "the Plane rigid body shall be built");
      if (h) {
        check(h->dimension() == 3, "the Plane rigid body shall be 3D");
        check(std::abs(h->distance(makeTVector3D(0.2, 0.3, 0.4), 0.0) - 0.6) <
                  1e-14,
              "invalid distance to the Plane rigid body");
      }
    }
    // the sphere: the sphere reads |x| = 2 in the body frame, hence the
    // distance of (3, 0, 0) is 1
    {
      auto h = f.generate(
          ctx, "Sphere",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0, 0.0}},
                                {"Radius", 2.0}});
      check(static_cast<bool>(h), "the Sphere rigid body shall be built");
      if (h) {
        check(h->dimension() == 3, "the Sphere rigid body shall be 3D");
        check(std::abs(h->distance(makeTVector3D(3.0, 0.0, 0.0), 0.0) - 1.0) <
                  1e-14,
              "invalid distance to the Sphere rigid body");
      }
    }
    // the ellipsoid: the ellipsoid reads (x/2)^2 + (y/3)^2 + z^2 = 1 in the
    // body frame, hence the distance of (4, 0, 0) is 2
    {
      auto h = f.generate(
          ctx, "Ellipsoid",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0, 0.0}},
                                {"SemiAxes", mfem_mgis::list{2.0, 3.0, 1.0}}});
      check(static_cast<bool>(h), "the Ellipsoid rigid body shall be built");
      if (h) {
        check(h->dimension() == 3, "the Ellipsoid rigid body shall be 3D");
        check(std::abs(h->distance(makeTVector3D(4.0, 0.0, 0.0), 0.0) - 2.0) <
                  1e-10,
              "invalid distance to the Ellipsoid rigid body");
      }
    }
    // the inner points of the ellipse and of the ellipsoid. If the semi-axes
    // are equal, the distances are the ones to the circle and to the sphere
    {
      const mfem_mgis::CircleRigidBody2D circle(makeTVector2D(0.5, 0.0), 2.0,
                                                std::nullopt);
      const mfem_mgis::EllipseRigidBody2D ellipse(
          makeTVector2D(0.5, 0.0), {2.0, 2.0},
          mfem_mgis::RigidBodyOrientation2D::Id(), std::nullopt);
      const mfem_mgis::SphereRigidBody3D sphere(makeTVector3D(0.5, 0.0, 1.0),
                                                2.0, std::nullopt);
      const mfem_mgis::EllipsoidRigidBody3D ellipsoid(
          makeTVector3D(0.5, 0.0, 1.0), {2.0, 2.0, 2.0},
          mfem_mgis::RigidBodyOrientation3D::Id(), std::nullopt);
      for (const auto r : {1.5, 1.9, 2.0, 2.1}) {
        const auto x2 = makeTVector2D(0.5 + 0.6 * r, -0.8 * r);
        const auto x3 = makeTVector3D(0.5 + 0.6 * r, -0.8 * r, 1.0);
        check(std::abs(ellipse.distance(x2, 0.0) - circle.distance(x2, 0.0)) <
                  1e-14,
              "the ellipse and the circle shall have the same distance");
        check(norm(ellipse.normal(x2, 0.0) - circle.normal(x2, 0.0)) < 1e-14,
              "the ellipse and the circle shall have the same normal");
        check(std::abs(ellipsoid.distance(x3, 0.0) - sphere.distance(x3, 0.0)) <
                  1e-14,
              "the ellipsoid and the sphere shall have the same distance");
        check(norm(ellipsoid.normal(x3, 0.0) - sphere.normal(x3, 0.0)) < 1e-14,
              "the ellipsoid and the sphere shall have the same normal");
      }
      // (x/2)^2 + y^2 = 1: the closest points of (0, 0.7), (1.9, 0) and (0, 0)
      // are (0, 1), (2, 0) and (0, 1)
      const mfem_mgis::EllipseRigidBody2D e(
          makeTVector2D(0.0, 0.0), {2.0, 1.0},
          mfem_mgis::RigidBodyOrientation2D::Id(), std::nullopt);
      check(
          std::abs(e.distance(makeTVector2D(0.0, 0.7), 0.0) + 0.3) < 1e-14 &&
              std::abs(e.distance(makeTVector2D(1.9, 0.0), 0.0) + 0.1) <
                  1e-14 &&
              std::abs(e.distance(makeTVector2D(0.0, 0.0), 0.0) + 1.0) < 1e-14,
          "invalid distance of the inner points of the Ellipse rigid body");
    }
    // the unknown parameters are refused
    {
      const auto center = mfem_mgis::list{0.0, 0.0};
      for (const auto& p :
           {mfem_mgis::Parameters{
                {"Center", center}, {"Radius", 1.0}, {"Motions", 1.0}},
            mfem_mgis::Parameters{
                {"Center", center},
                {"Radius", 1.0},
                {"Motion", mfem_mgis::Parameters{{"Speed", center}}}}}) {
        ctx.clearErrorMessages();
        check(!f.generate(ctx, "Circle", p),
              "an unknown parameter shall be refused");
        check(!ctx.getErrorMessage().empty(),
              "an error message shall be registered for an unknown parameter");
      }
    }
    // an unknown rigid body is refused and a message is registered
    {
      ctx.clearErrorMessages();
      auto h = f.generate(ctx, "Unknown", mfem_mgis::Parameters{});
      check(!h, "an unknown rigid body shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for an unknown rigid body");
    }
    // a non positive radius is refused
    {
      ctx.clearErrorMessages();
      auto h = f.generate(
          ctx, "Circle",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}},
                                {"Radius", 0.0}});
      check(!h, "a circle of null radius shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a null radius");
      ctx.clearErrorMessages();
      h = f.generate(
          ctx, "Circle",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}},
                                {"Radius", -1.0}});
      check(!h, "a circle of negative radius shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a negative radius");
      ctx.clearErrorMessages();
      h = f.generate(ctx, "Sphere",
                     mfem_mgis::Parameters{
                         {"Center", mfem_mgis::list{0.0, 0.0, 0.0}},
                         {"Radius", std::numeric_limits<real>::quiet_NaN()}});
      check(!h, "a sphere of NaN radius shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a NaN radius");
    }
    // a vanishing normal is refused
    {
      ctx.clearErrorMessages();
      auto h = f.generate(
          ctx, "Line",
          mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0}},
                                {"Normal", mfem_mgis::list{0.0, 0.0}}});
      check(!h, "a line of vanishing normal shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a vanishing normal");
      ctx.clearErrorMessages();
      h = f.generate(
          ctx, "Plane",
          mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0, 0.0}},
                                {"Normal", mfem_mgis::list{0.0, 0.0, 0.0}}});
      check(!h, "a plane of vanishing normal shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a vanishing normal");
    }
    // a non positive semi-axis is refused
    {
      ctx.clearErrorMessages();
      auto h = f.generate(
          ctx, "Ellipse",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}},
                                {"SemiAxes", mfem_mgis::list{0.0, 1.0}}});
      check(!h, "an ellipse of null semi-axis shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a null semi-axis");
    }
    // a missing key is refused
    {
      ctx.clearErrorMessages();
      auto h = f.generate(
          ctx, "Circle",
          mfem_mgis::Parameters{{"Center", mfem_mgis::list{0.0, 0.0}}});
      check(!h, "a circle of missing radius shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a missing key");
    }
  }  // end of checkFactory
  /*!
   * \brief check the motion of the rigid bodies built by an implicit surface
   *
   * A rigid body built by an implicit surface which does not depend on the
   * time accepts a rigid-body motion: the distance and the normal are
   * computed in the body frame and the normal is rotated by the orientation
   * of the motion. A rigid body built by an implicit surface which depends on
   * the time refuses the motion and a message is registered.
   * \param[in, out] success: set to false if a check fails
   */
  void checkGeneralRigidBodyMotion(bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream() << "RigidBodyFactoryTest: " << msg << "\n";
        success = false;
      }
    };
    auto ctx = mfem_mgis::Context{};
    // 2D, time independent: the surface reads y = 1 in the body frame, i.e.
    // f(x) = y - 1 = 0, with the gradient (0, 1). The motion translates the
    // body frame with the origin (0, 3) and the velocity (0, -0.5), so at
    // time t the surface reads y = 4 - 0.5 t in the global frame. For
    // x = (0.2, 1) and t = 2, the distance is 1 - (4 - 1) = -2, the normal is
    // (0, 1) and the velocity is (0, -0.5)
    {
      mfem_mgis::GeneralRigidBody2D body(
          [](const mfem_mgis::Point<2>& x) noexcept { return x[1] - 1.0; },
          [](const mfem_mgis::Point<2>&) noexcept {
            return makeTVector2D(0.0, 1.0);
          });
      check(!body.hasMotion(), "the body shall carry no motion initially");
      const mfem_mgis::RigidBodyMotion2D motion(
          makeTVector2D(0.0, 3.0), makeTVector2D(0.0, -0.5), 0.0, 0.0);
      check(body.addMotion(ctx, motion),
            "a time independent body shall accept a motion");
      check(body.hasMotion(), "the body shall carry a motion");
      const auto x = makeTVector2D(0.2, 1.0);
      const auto t = 2.0;
      check(std::abs(body.distance(x, t) - (-2.0)) < 1e-14,
            "invalid distance to the moving implicit surface");
      const auto n = body.normal(x, t);
      check(std::abs(n[0]) < 1e-14 && std::abs(n[1] - 1.0) < 1e-14,
            "invalid normal of the moving implicit surface");
      const auto v = body.velocity(x, t);
      check(std::abs(v[0]) < 1e-14 && std::abs(v[1] + 0.5) < 1e-14,
            "invalid velocity of the moving implicit surface");
    }
    // 2D, time dependent: the surface reads y = t, i.e. f(x, t) = y - t = 0.
    // The motion shall be refused and a message shall be registered
    {
      ctx.clearErrorMessages();
      mfem_mgis::GeneralRigidBody2D body(
          [](const mfem_mgis::Point<2>& x, const real t) noexcept {
            return x[1] - t;
          },
          [](const mfem_mgis::Point<2>&, const real) noexcept {
            return makeTVector2D(0.0, 1.0);
          });
      const mfem_mgis::RigidBodyMotion2D motion(
          makeTVector2D(0.0, 3.0), makeTVector2D(0.0, -0.5), 0.0, 0.0);
      check(!body.addMotion(ctx, motion),
            "a time dependent body shall refuse a motion");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a time dependent body");
      check(!body.hasMotion(), "the time dependent body shall carry no motion");
      const auto v = body.velocity(makeTVector2D(0.2, 1.0), 0.0);
      check(std::abs(v[0]) < 1e-14 && std::abs(v[1]) < 1e-14,
            "the velocity of a time dependent body shall vanish");
    }
    // 2D, time independent, with a rotation: the surface reads y = 1 in the
    // body frame and the motion rotates it by pi/2 about the origin. The
    // normal (0, 1) of the body frame is rotated to (-1, 0)
    {
      mfem_mgis::GeneralRigidBody2D body(
          [](const mfem_mgis::Point<2>& x) noexcept { return x[1] - 1.0; },
          [](const mfem_mgis::Point<2>&) noexcept {
            return makeTVector2D(0.0, 1.0);
          });
      const mfem_mgis::RigidBodyMotion2D motion(
          makeTVector2D(0.0, 0.0), makeTVector2D(0.0, 0.0), M_PI / 2.0, 0.0);
      check(body.addMotion(ctx, motion),
            "a time independent body shall accept a rotating motion");
      const auto x = makeTVector2D(0.5, 0.5);
      // toLocal(x, 0) = R(-pi/2) x = (0.5, -0.5); the distance is
      // -0.5 - 1 = -1.5; the normal is R(pi/2) (0, 1) = (-1, 0)
      check(std::abs(body.distance(x, 0.0) - (-1.5)) < 1e-14,
            "invalid distance to the rotating implicit surface");
      const auto n = body.normal(x, 0.0);
      check(std::abs(n[0] + 1.0) < 1e-14 && std::abs(n[1]) < 1e-14,
            "invalid normal of the rotating implicit surface");
    }
    // 3D, time independent: the surface reads z = 1 in the body frame, i.e.
    // f(x) = z - 1 = 0, with the gradient (0, 0, 1). The motion translates
    // the body frame with the origin (0, 0, 3) and the velocity (0, 0, -1),
    // so at time t the surface reads z = 4 - t in the global frame
    {
      mfem_mgis::GeneralRigidBody3D body(
          [](const mfem_mgis::Point<3>& x) noexcept { return x[2] - 1.0; },
          [](const mfem_mgis::Point<3>&) noexcept {
            return makeTVector3D(0.0, 0.0, 1.0);
          });
      const mfem_mgis::RigidBodyMotion3D motion(
          makeTVector3D(0.0, 0.0, 3.0), makeTVector3D(0.0, 0.0, -1.0),
          ::tfel::math::tmatrix<3, 3, real>::Id(),
          makeTVector3D(0.0, 0.0, 0.0));
      check(body.addMotion(ctx, motion),
            "a time independent 3D body shall accept a motion");
      check(body.hasMotion(), "the 3D body shall carry a motion");
      const auto x = makeTVector3D(0.2, 0.3, 0.5);
      const auto t = 1.0;
      // at t = 1 the surface reads z = 3; the distance of z = 0.5 is -2.5
      check(std::abs(body.distance(x, t) - (-2.5)) < 1e-14,
            "invalid distance to the moving 3D implicit surface");
      const auto n = body.normal(x, t);
      check(std::abs(n[0]) < 1e-14 && std::abs(n[1]) < 1e-14 &&
                std::abs(n[2] - 1.0) < 1e-14,
            "invalid normal of the moving 3D implicit surface");
      const auto v = body.velocity(x, t);
      check(std::abs(v[0]) < 1e-14 && std::abs(v[1]) < 1e-14 &&
                std::abs(v[2] + 1.0) < 1e-14,
            "invalid velocity of the moving 3D implicit surface");
    }
    // 3D, time dependent: the motion shall be refused
    {
      ctx.clearErrorMessages();
      mfem_mgis::GeneralRigidBody3D body(
          [](const mfem_mgis::Point<3>& x, const real t) noexcept {
            return x[2] - t;
          },
          [](const mfem_mgis::Point<3>&, const real) noexcept {
            return makeTVector3D(0.0, 0.0, 1.0);
          });
      const mfem_mgis::RigidBodyMotion3D motion(
          makeTVector3D(0.0, 0.0, 3.0), makeTVector3D(0.0, 0.0, -1.0),
          ::tfel::math::tmatrix<3, 3, real>::Id(),
          makeTVector3D(0.0, 0.0, 0.0));
      check(!body.addMotion(ctx, motion),
            "a time dependent 3D body shall refuse a motion");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a time dependent 3D "
            "body");
    }
    // 3D, the initial orientation maps the x-axis on the y-axis. It is combined
    // with a rotation around the z-axis
    {
      const real r0[3] = {0.0, -1.0, 0.0};
      const real r1[3] = {1.0, 0.0, 0.0};
      const real r2[3] = {0.0, 0.0, 1.0};
      const mfem_mgis::RigidBodyMotion3D motion(
          makeTVector3D(0.0, 0.0, 0.0), makeTVector3D(0.0, 0.0, 0.0),
          mfem_mgis::RigidBodyOrientation3D{r0, r1, r2},
          makeTVector3D(0.0, 0.0, M_PI / 2.0));
      const mfem_mgis::PlaneRigidBody3D plane(
          makeTVector3D(0.0, 0.0, 0.0), makeTVector3D(1.0, 0.0, 0.0), motion);
      const auto x = makeTVector3D(0.2, 0.3, 0.5);
      check(norm(plane.normal(x, 0.0) - makeTVector3D(0.0, 1.0, 0.0)) < 1e-14,
            "invalid initial orientation of a rotating 3D body");
      check(norm(plane.normal(x, 1.0) - makeTVector3D(-1.0, 0.0, 0.0)) < 1e-14,
            "invalid orientation of a rotating 3D body");
    }
    // an exception thrown by the functions of the user is not fatal
    {
      const mfem_mgis::GeneralRigidBody2D body(
          [](const mfem_mgis::Point<2>&) -> real {
            throw std::runtime_error("undefined surface");
          },
          [](const mfem_mgis::Point<2>&) noexcept {
            return makeTVector2D(0.0, 1.0);
          });
      check(std::isnan(body.distance(makeTVector2D(0.0, 0.0), 0.0)),
            "the distance shall not be finite if the surface throws");
    }
  }  // end of checkGeneralRigidBodyMotion

  /*!
   * \brief check the type-erased handle over a rigid body
   * \param[in, out] success: set to false if a check fails
   */
  void checkHandle(bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream() << "RigidBodyFactoryTest: " << msg << "\n";
        success = false;
      }
    };
    auto ctx = mfem_mgis::Context{};
    // the spatial dimension of the wrapped body is reported
    {
      mfem_mgis::RigidBodyHandle h2(
          std::make_unique<mfem_mgis::LineRigidBody2D>(
              makeTVector2D(0.0, 0.0), makeTVector2D(0.0, -1.0), std::nullopt));
      check(h2.dimension() == 2, "the handle shall report the 2D dimension");
      mfem_mgis::RigidBodyHandle h3(
          std::make_unique<mfem_mgis::PlaneRigidBody3D>(
              makeTVector3D(0.0, 0.0, 0.0), makeTVector3D(0.0, 0.0, -1.0),
              std::nullopt));
      check(h3.dimension() == 3, "the handle shall report the 3D dimension");
    }
    // a null body is refused
    {
      bool caught = false;
      try {
        mfem_mgis::RigidBodyHandle h(
            std::unique_ptr<mfem_mgis::AbstractRigidBody2D>{});
        static_cast<void>(h);
      } catch (const std::exception&) {
        caught = true;
      }
      check(caught, "a null 2D rigid body shall be refused");
      caught = false;
      try {
        mfem_mgis::RigidBodyHandle h(
            std::unique_ptr<mfem_mgis::AbstractRigidBody3D>{});
        static_cast<void>(h);
      } catch (const std::exception&) {
        caught = true;
      }
      check(caught, "a null 3D rigid body shall be refused");
    }
    // the overload of the other spatial family cannot be dispatched: a neutral
    // value is returned instead of throwing std::bad_variant_access out of a
    // noexcept function, see the M7 audit finding. The neutral values are an
    // infinite distance (the point is infinitely far from the outer surface),
    // a null normal (which the consumers of these methods detect) and a null
    // velocity (the body material point does not move)
    {
      mfem_mgis::RigidBodyHandle h2(
          std::make_unique<mfem_mgis::CircleRigidBody2D>(
              makeTVector2D(0.0, 0.0), 1.0, std::nullopt));
      const auto d23 = h2.distance(makeTVector3D(0.5, 0.0, 0.0), 0.0);
      check(std::isinf(d23) && (d23 > 0.0),
            "the 3D distance of a 2D handle shall be infinite");
      check(tfel::math::norm(h2.normal(makeTVector3D(0.5, 0.0, 0.0), 0.0)) == 0.0,
            "the 3D normal of a 2D handle shall be null");
      check(tfel::math::norm(h2.velocity(makeTVector3D(0.5, 0.0, 0.0), 0.0)) == 0.0,
            "the 3D velocity of a 2D handle shall be null");
      mfem_mgis::RigidBodyHandle h3(
          std::make_unique<mfem_mgis::SphereRigidBody3D>(
              makeTVector3D(0.0, 0.0, 0.0), 1.0, std::nullopt));
      check(std::isinf(h3.distance(makeTVector2D(0.5, 0.0), 0.0)),
            "the 2D distance of a 3D handle shall be infinite");
      check(tfel::math::norm(h3.normal(makeTVector2D(0.5, 0.0), 0.0)) == 0.0,
            "the 2D normal of a 3D handle shall be null");
      check(tfel::math::norm(h3.velocity(makeTVector2D(0.5, 0.0), 0.0)) == 0.0,
            "the 2D velocity of a 3D handle shall be null");
    }
    // the motion is forwarded to the wrapped body and copies of the handle
    // share the body
    {
      mfem_mgis::RigidBodyHandle h(
          std::make_unique<mfem_mgis::CircleRigidBody2D>(
              makeTVector2D(0.0, 0.0), 1.0, std::nullopt));
      check(!h.hasMotion(), "the circle shall carry no motion initially");
      const mfem_mgis::RigidBodyMotion2D motion(
          makeTVector2D(0.0, 3.0), makeTVector2D(0.0, 0.0), 0.0, 0.0);
      ctx.clearErrorMessages();
      check(!h.addMotion(ctx, mfem_mgis::RigidBodyMotion3D(
                                  makeTVector3D(0.0, 0.0, 0.0),
                                  makeTVector3D(0.0, 0.0, 0.0),
                                  mfem_mgis::RigidBodyOrientation3D::Id(),
                                  makeTVector3D(0.0, 0.0, 0.0))),
            "a 2D rigid body shall refuse a 3D motion");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a 3D motion");
      check(h.addMotion(ctx, motion), "the handle shall accept a motion");
      check(h.hasMotion(), "the handle shall report the motion");
      // a copy of the handle shares the body: the distance seen through the
      // copy reflects the motion, i.e. the center is at (0, 3) and the
      // distance of (0, 1.5) is 0.5
      mfem_mgis::RigidBodyHandle h_copy = h;
      check(
          std::abs(h_copy.distance(makeTVector2D(0.0, 1.5), 0.0) - 0.5) < 1e-14,
          "copies of the handle shall share the body");
      check(h_copy.hasMotion(), "the copy shall report the motion");
    }
  }  // end of checkHandle

  /*!
   * \brief check the definition of the rigid bodies at the mesh
   * discretization level
   * \param[in, out] success: set to false if a check fails
   * \param[in] parameters: test parameters
   */
  void checkMeshDiscretization(
      bool& success, const mfem_mgis::unit_tests::TestParameters& parameters) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream() << "RigidBodyFactoryTest: " << msg << "\n";
        success = false;
      }
    };
    auto ctx = mfem_mgis::Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto md =
        mfem_mgis::construct<mfem_mgis::MeshDiscretization>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {16, 16})},
                {"Parallel", false},
                {"Materials", mfem_mgis::Parameters{{"beam", 1}}},
                {"Boundaries", mfem_mgis::Parameters{{"top", 3}}},
                {"Points",
                 mfem_mgis::Parameters{{"O", mfem_mgis::list{0.0, 0.0}}}}}) |
        or_die;
    // the point given through the parameters is registered
    {
      const auto op = md.getPoint<2>(ctx, "O");
      check(static_cast<bool>(op), "the point O shall be registered");
    }
    // a rigid body is added through a handle and retrieved by its name; the
    // returned handle shares the body, so a motion added through it is seen
    // by the next call
    {
      mfem_mgis::RigidBodyHandle h(
          std::make_unique<mfem_mgis::CircleRigidBody2D>(
              makeTVector2D(0.0, 0.0), 1.0, std::nullopt));
      check(md.addRigidBody(ctx, "disc", h),
            "a rigid body shall be added through a handle");
      auto ob = md.getRigidBody(ctx, "disc");
      check(static_cast<bool>(ob), "the rigid body disc shall be found");
      if (ob) {
        check(ob->dimension() == 2, "the rigid body disc shall be 2D");
        check(!ob->hasMotion(), "the rigid body disc shall carry no motion");
        const mfem_mgis::RigidBodyMotion2D motion(
            makeTVector2D(0.0, 3.0), makeTVector2D(0.0, 0.0), 0.0, 0.0);
        check(ob->addMotion(ctx, motion),
              "the rigid body disc shall accept a motion");
      }
      auto ob2 = md.getRigidBody(ctx, "disc");
      check(static_cast<bool>(ob2) && ob2->hasMotion(),
            "the motion added through the returned handle shall be seen by "
            "the next call");
      if (ob2) {
        // the center is at (0, 3) and the distance of (0, 1.5) is 0.5
        check(
            std::abs(ob2->distance(makeTVector2D(0.0, 1.5), 0.0) - 0.5) < 1e-14,
            "invalid distance to the moving rigid body disc");
      }
    }
    // a rigid body is added through parameters
    {
      check(md.addRigidBody(ctx, "line",
                            mfem_mgis::Parameters{
                                {"Line",
                                 mfem_mgis::Parameters{
                                     {"Origin", mfem_mgis::list{0.0, 1.0}},
                                     {"Normal", mfem_mgis::list{0.0, -1.0}}}}}),
            "a rigid body shall be added through parameters");
      auto ob = md.getRigidBody(ctx, "line");
      check(static_cast<bool>(ob), "the rigid body line shall be found");
      if (ob) {
        check(ob->dimension() == 2, "the rigid body line shall be 2D");
      }
    }
    // the name shall not conflict with an existing point, points set,
    // material, boundary or rigid body
    {
      ctx.clearErrorMessages();
      // a rigid body shall not conflict with an existing rigid body
      mfem_mgis::RigidBodyHandle h(
          std::make_unique<mfem_mgis::CircleRigidBody2D>(
              makeTVector2D(0.0, 0.0), 1.0, std::nullopt));
      check(!md.addRigidBody(ctx, "disc", h),
            "a rigid body shall not conflict with an existing rigid body");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a conflicting rigid "
            "body");
      // a rigid body shall not conflict with an existing point
      mfem_mgis::RigidBodyHandle h0(
          std::make_unique<mfem_mgis::CircleRigidBody2D>(
              makeTVector2D(0.0, 0.0), 1.0, std::nullopt));
      check(!md.addRigidBody(ctx, "O", h0),
            "a rigid body shall not conflict with an existing point");
      // a point shall not conflict with an existing rigid body
      check(!md.addPoint(ctx, "disc", makeTVector2D(1.0, 1.0)),
            "a point shall not conflict with an existing rigid body");
      // a point shall not conflict with an existing material
      check(!md.addPoint(ctx, "beam", makeTVector2D(1.0, 1.0)),
            "a point shall not conflict with an existing material");
      // two points shall not share the same name
      check(md.addPoint(ctx, "P", makeTVector2D(1.0, 1.0)),
            "a point shall be added");
      check(!md.addPoint(ctx, "P", makeTVector2D(2.0, 2.0)),
            "two points shall not share the same name");
      // a points set shall not conflict with an existing point
      check(!md.addPointsSet(ctx, "O", {makeTVector2D(0.0, 0.0)}),
            "a points set shall not conflict with an existing point");
      // a rigid body shall not conflict with an existing boundary
      mfem_mgis::RigidBodyHandle h2(
          std::make_unique<mfem_mgis::CircleRigidBody2D>(
              makeTVector2D(0.0, 0.0), 1.0, std::nullopt));
      check(!md.addRigidBody(ctx, "top", h2),
            "a rigid body shall not conflict with an existing boundary");
      // an empty name is refused
      check(!md.addRigidBody(ctx, "", h2), "an empty name shall be refused");
      check(!md.addPoint(ctx, "", makeTVector2D(1.0, 1.0)),
            "an empty name shall be refused for a point");
    }
    // a rigid body whose dimension differs from the mesh dimension is refused
    {
      ctx.clearErrorMessages();
      auto h = mfem_mgis::RigidBodyFactory::get().generate(
          ctx, "Plane",
          mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0, 1.0}},
                                {"Normal", mfem_mgis::list{0.0, 0.0, -1.0}}});
      check(static_cast<bool>(h), "the Plane rigid body shall be built");
      if (h) {
        check(!md.addRigidBody(ctx, "plane3d", *h),
              "a 3D rigid body shall be refused by a 2D mesh discretization");
        check(!ctx.getErrorMessage().empty(),
              "an error message shall be registered for a dimension mismatch");
      }
      ctx.clearErrorMessages();
      check(!md.addRigidBody(
                ctx, "plane3d",
                mfem_mgis::Parameters{
                    {"Plane",
                     mfem_mgis::Parameters{
                         {"Origin", mfem_mgis::list{0.0, 0.0, 1.0}},
                         {"Normal", mfem_mgis::list{0.0, 0.0, -1.0}}}}}),
            "a 3D rigid body shall be refused by a 2D mesh discretization "
            "through parameters");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a dimension mismatch");
    }
    // an unknown rigid body is refused and a message is registered
    {
      ctx.clearErrorMessages();
      auto ob = md.getRigidBody(ctx, "unknown");
      check(!ob, "an unknown rigid body shall be refused");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for an unknown rigid body");
    }
  }  // end of checkMeshDiscretization

  /*!
   * \brief build a non linear evolution problem solved with the
   * ConstrainedNewtonSolver: a linear elastic material with lambda = mu = 1
   * in plane strain
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return the problem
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

  /*!
   * \brief solve the flat punch problem and compare the solution with the
   * analytical solution, check the number of active rows and the sign of the
   * nodal contact forces. See RigidBodyUnilateralContactMotionTest for the
   * description of the problem and of the analytical solution.
   * \param[in, out] success: set to false if a check fails
   * \param[in, out] problem: non linear evolution problem
   * \param[in] contact: the contact constraint, added to the problem
   * \param[in] parameters: test parameters
   * \param[in] label: label reported in the output
   */
  void runPunchCheck(bool& success,
                     mfem_mgis::NonLinearEvolutionProblem& problem,
                     const mfem_mgis::RigidBodyUnilateralContact& contact,
                     const mfem_mgis::unit_tests::TestParameters& parameters,
                     const std::string_view label) {
    auto ctx = mgis::Context{};
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // set the linear solver and the solver parameters
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // mesh, used to evaluate the analytical solution in sequential
    // computations. The finite element order shall be 1, so that each node
    // carries one degree of freedom per component
    auto fed = problem.getFiniteElementDiscretization();
    const bool sequential = parameters.parallel == 0;
    const auto* mesh = sequential ? &fed.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    const auto n_candidates = contact.getCandidateConstraintMatrix()->Height();
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm (" << label << ")\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // height of the punch at the end of the time step
      const auto h = 1.0 + punch_g0 - punch_v * t;
      // the contact is active once the punch has reached the top boundary
      const auto is_active = h < 1.0;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      if (sequential) {
        const auto& u = problem.getUnknowns(mfem_mgis::ets);
        if (u.Size() != 2 * nvs) {
          mfem_mgis::getErrorStream()
              << "the test requires a finite element order of 1\n";
          success = false;
          return;
        }
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
          const auto x = vertex[0];
          const auto y = vertex[1];
          // analytical solution for lambda = mu = 1: before the contact the
          // solution vanishes; once the contact is active, the normal
          // displacement on the top boundary is equal to the gap h - 1
          const auto expected_x = is_active ? -(h - 1.0) * x / 3.0 : 0.0;
          const auto expected_y = is_active ? (h - 1.0) * y : 0.0;
          const auto diff_x = u(node) - expected_x;
          const auto diff_y = u(nvs + node) - expected_y;
          err += diff_x * diff_x + diff_y * diff_y;
          ref_norm += expected_x * expected_x + expected_y * expected_y;
        }
        err = std::sqrt(err);
        ref_norm = std::sqrt(ref_norm);
      }
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints. The contact constraint has been added last, hence its
      // multipliers are the last entries of the vector. They are the nodal
      // contact forces and must be positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers (" << label << ")\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      const auto n_active = contact.getConstraintMatrix().Height();
      const auto expected_n_active = is_active ? n_candidates : 0;
      mfem_mgis::getOutputStream()
          << label << ", step " << i + 1 << ": h = " << h
          << ", L2 error on the displacement: " << err
          << " (analytical norm: " << ref_norm << "), active rows: " << n_active
          << " (expected: " << expected_n_active << ")\n";
      if (sequential && err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (n_active != expected_n_active) {
        mfem_mgis::getErrorStream()
            << "the number of active rows does not match the expected value ("
            << label << ")\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no contacted
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
        }
        if (lam_min < -1e-10) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ", " << label << ")\n";
          success = false;
        }
      }
    }
  }  // end of runPunchCheck

  /*!
   * \brief check the definition of the rigid body unilateral contact
   * constraint through parameters
   *
   * The Body parameter is either a factory argument, parsed with
   * extractFactoryArgument and built by the RigidBodyFactory, or the name of
   * a rigid body registered in the mesh discretization with
   * MeshDiscretization::addRigidBody. The flat punch problem is solved
   * through both paths and compared with the analytical solution; the
   * invalid Body parameters are refused and a message is registered.
   * \param[in, out] success: set to false if a check fails
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   */
  void checkConstraintFromParameters(
      bool& success,
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream() << "RigidBodyFactoryTest: " << msg << "\n";
        success = false;
      }
    };
    // the parameters of the line modelling the flat punch: in the body frame,
    // the line passes through the origin and its outward normal, pointing
    // away from the body, is (0, -1); the motion places the line at
    // y = 1 + g0 - v t in the global frame
    const auto line_params = mfem_mgis::Parameters{
        {"Origin", mfem_mgis::list{0.0, 0.0}},
        {"Normal", mfem_mgis::list{0.0, -1.0}},
        {"Motion",
         mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 1.0 + punch_g0}},
                               {"Velocity", mfem_mgis::list{0.0, -punch_v}}}}};
    // 1. the body is a factory argument
    {
      auto problem = buildProblem(ctx, parameters);
      // the normal displacement is constrained on the left boundary
      // (attribute 4) and on the bottom boundary (attribute 1), while the
      // tangential displacement is free
      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4, 1}}}) |
          or_die;
      auto contact =
          mfem_mgis::ConstraintFactory::get().generate(
              ctx, "RigidBodyUnilateralContact",
              problem.getFiniteElementDiscretization(),
              mfem_mgis::Parameters{
                  {"Body", mfem_mgis::Parameters{{"Line", line_params}}},
                  {"Boundaries", mfem_mgis::list{3}}}) |
          or_die;
      auto* contact_ptr =
          dynamic_cast<mfem_mgis::RigidBodyUnilateralContact*>(contact.get());
      problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
      runPunchCheck(success, problem, *contact_ptr, parameters,
                    "factory argument");
    }
    // 2. the body is the name of a rigid body registered in the mesh
    // discretization
    {
      auto problem = buildProblem(ctx, parameters);
      // the same setup as case 1: the normal displacement is constrained on
      // the left boundary (attribute 4) and on the bottom boundary
      // (attribute 1)
      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4, 1}}}) |
          or_die;
      auto fed = problem.getFiniteElementDiscretization();
      mfem_mgis::RigidBodyHandle h(std::make_unique<mfem_mgis::LineRigidBody2D>(
          makeTVector2D(0.0, 0.0), makeTVector2D(0.0, -1.0),
          mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 1.0 + punch_g0),
                                       makeTVector2D(0.0, -punch_v), 0.0,
                                       0.0)));
      check(fed.addRigidBody(ctx, "punch", h),
            "the rigid body punch shall be added to the mesh discretization");
      auto contact =
          mfem_mgis::ConstraintFactory::get().generate(
              ctx, "RigidBodyUnilateralContact", fed,
              mfem_mgis::Parameters{{"Body", "punch"},
                                    {"Boundaries", mfem_mgis::list{3}}}) |
          or_die;
      auto* contact_ptr =
          dynamic_cast<mfem_mgis::RigidBodyUnilateralContact*>(contact.get());
      problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
      runPunchCheck(success, problem, *contact_ptr, parameters, "named body");
    }
    // 3. the SmallStrainHypothesis parameter is accepted
    {
      auto problem = buildProblem(ctx, parameters);
      auto contact =
          mfem_mgis::ConstraintFactory::get().generate(
              ctx, "RigidBodyUnilateralContact",
              problem.getFiniteElementDiscretization(),
              mfem_mgis::Parameters{
                  {"Body", mfem_mgis::Parameters{{"Line", line_params}}},
                  {"Boundaries", mfem_mgis::list{3}},
                  {"SmallStrainHypothesis", true}}) |
          or_die;
      check(contact != nullptr,
            "the constraint shall be built with the SmallStrainHypothesis "
            "parameter");
    }
    // 4. the invalid Body parameters are refused and a message is registered
    {
      auto problem = buildProblem(ctx, parameters);
      const auto boundaries =
          mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{3}}};
      // the Body parameter is missing
      ctx.clearErrorMessages();
      check(!problem.addBoundaryCondition(ctx, "RigidBodyUnilateralContact",
                                          boundaries),
            "the constraint shall be refused without the Body parameter");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered without the Body parameter");
      // the Body parameter is neither a dictionary nor a string
      ctx.clearErrorMessages();
      check(!problem.addBoundaryCondition(
                ctx, "RigidBodyUnilateralContact",
                mfem_mgis::Parameters{{"Body", 42},
                                      {"Boundaries", mfem_mgis::list{3}}}),
            "the constraint shall be refused with an invalid Body parameter");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered with an invalid Body "
            "parameter");
      // the Body parameter is the name of an unknown rigid body
      ctx.clearErrorMessages();
      check(!problem.addBoundaryCondition(
                ctx, "RigidBodyUnilateralContact",
                mfem_mgis::Parameters{{"Body", "unknown"},
                                      {"Boundaries", mfem_mgis::list{3}}}),
            "the constraint shall be refused with an unknown rigid body");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered with an unknown rigid body");
      // the Body parameter describes a rigid body whose dimension differs
      // from the mesh dimension
      ctx.clearErrorMessages();
      check(!problem.addBoundaryCondition(
                ctx, "RigidBodyUnilateralContact",
                mfem_mgis::Parameters{
                    {"Body",
                     mfem_mgis::Parameters{
                         {"Plane",
                          mfem_mgis::Parameters{
                              {"Origin", mfem_mgis::list{0.0, 0.0, 1.0}},
                              {"Normal", mfem_mgis::list{0.0, 0.0, -1.0}}}}}},
                    {"Boundaries", mfem_mgis::list{3}}}),
            "the constraint shall be refused with a 3D rigid body");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered with a 3D rigid body");
    }
  }  // end of checkConstraintFromParameters

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  checkFactory(success);
  checkGeneralRigidBodyMotion(success);
  checkHandle(success);
  checkMeshDiscretization(success, parameters);
  checkConstraintFromParameters(success, ctx, parameters);
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
