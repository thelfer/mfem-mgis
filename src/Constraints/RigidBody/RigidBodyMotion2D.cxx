/*!
 * \file   src/Constraints/RigidBody/RigidBodyMotion2D.cxx
 * \brief  implementation of RigidBodyMotion2D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>

#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  static RigidBodyMotion2D::Arguments motion2D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Origin", "origin of the motion")
            .add<std::vector<Parameter>>("Velocity",
                                         "linear velocity of the motion")
            .add<real>("Angle", "initial angle of the motion")
            .add<real>("AngularVelocity", "angular velocity of the motion");
    validator.validate(ctx, params) | or_raise;
    RigidBodyMotion2D::Arguments args{
        .origin = makePoint<2>(0.0, 0.0),
        .linear_velocity = makeVector<2>(0.0, 0.0),
        .initial_angle = 0.0,
        .angular_velocity = 0.0};
    if (contains(params, "Origin")) {
      args.origin =
          makePoint<2>(ctx, get(may_throw, params, "Origin")) | or_raise;
    }
    if (contains(params, "Velocity")) {
      args.linear_velocity =
          makeVector<2>(ctx, get(may_throw, params, "Velocity")) | or_raise;
    }
    if (contains(params, "Angle")) {
      args.initial_angle = get<real>(may_throw, params, "Angle");
    }
    if (contains(params, "AngularVelocity")) {
      args.angular_velocity = get<real>(may_throw, params, "AngularVelocity");
    }
    return args;
  }  // end of motion2D_arguments

  RigidBodyMotion2D::RigidBodyMotion2D(Arguments args)
      : initial_origin(std::move(args.origin)),
        linear_velocity(std::move(args.linear_velocity)),
        initial_angle(args.initial_angle),
        angular_velocity(args.angular_velocity) {}

  RigidBodyMotion2D::RigidBodyMotion2D(Point<2> o,
                                       Point<2> v,
                                       const real a0,
                                       const real w)
      : RigidBodyMotion2D(Arguments{.origin = std::move(o),
                                    .linear_velocity = std::move(v),
                                    .initial_angle = a0,
                                    .angular_velocity = w}) {}

  RigidBodyMotion2D::RigidBodyMotion2D(Context& ctx, const Parameters& params)
      : RigidBodyMotion2D(motion2D_arguments(may_throw, ctx, params)) {}

  Point<2> RigidBodyMotion2D::position(const real t) const noexcept {
    return initial_origin + linear_velocity * t;
  }

  RigidBodyOrientation2D RigidBodyMotion2D::orientation(
      const real t) const noexcept {
    const real theta = initial_angle + angular_velocity * t;
    const real c = std::cos(theta);
    const real s = std::sin(theta);
    RigidBodyOrientation2D r{};
    r(0, 0) = c;
    r(0, 1) = -s;
    r(1, 0) = s;
    r(1, 1) = c;
    return r;
  }

  Point<2> RigidBodyMotion2D::toGlobal(const Point<2>& local,
                                       const real t) const noexcept {
    return orientation(t) * local + position(t);
  }

  Point<2> RigidBodyMotion2D::toLocal(const Point<2>& global,
                                      const real t) const noexcept {
    return transpose(orientation(t)) * (global - position(t));
  }

  Point<2> RigidBodyMotion2D::velocity(const Point<2>& global,
                                       const real t) const noexcept {
    const Point<2> d = global - position(t);
    // two-dimensional scalar cross product: w × (dx, dy) = (-w dy, w dx);
    // TFEL provides no two-dimensional counterpart of cross_product
    return linear_velocity + tfel::math::makeTVector2D(-angular_velocity * d[1],
                                                       angular_velocity * d[0]);
  }

}  // end of namespace mfem_mgis
