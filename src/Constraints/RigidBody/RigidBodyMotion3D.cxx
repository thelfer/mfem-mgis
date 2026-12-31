/*!
 * \file   src/Constraints/RigidBody/RigidBodyMotion3D.cxx
 * \brief  implementation of RigidBodyMotion3D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>

#include "TFEL/Math/General/IEEE754.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  static RigidBodyMotion3D::Arguments motion3D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Origin", "origin of the motion")
            .add<std::vector<Parameter>>("Velocity",
                                         "linear velocity of the motion")
            .add<std::vector<Parameter>>("AngularVelocity",
                                         "angular velocity of the motion");
    validator.validate(ctx, params) | or_raise;
    RigidBodyMotion3D::Arguments args{
        .origin = makePoint<3>(0.0, 0.0, 0.0),
        .linear_velocity = makeVector<3>(0.0, 0.0, 0.0),
        .initial_orientation = RigidBodyOrientation3D::Id(),
        .angular_velocity = makeVector<3>(0.0, 0.0, 0.0)};
    if (contains(params, "Origin")) {
      args.origin =
          makePoint<3>(ctx, get(may_throw, params, "Origin")) | or_raise;
    }
    if (contains(params, "Velocity")) {
      args.linear_velocity =
          makeVector<3>(ctx, get(may_throw, params, "Velocity")) | or_raise;
    }
    if (contains(params, "AngularVelocity")) {
      args.angular_velocity =
          makeVector<3>(ctx, get(may_throw, params, "AngularVelocity")) |
          or_raise;
    }
    return args;
  }  // end of motion3D_arguments

  RigidBodyMotion3D::RigidBodyMotion3D(Arguments args)
      : initial_origin(std::move(args.origin)),
        linear_velocity(std::move(args.linear_velocity)),
        initial_orientation(std::move(args.initial_orientation)),
        angular_velocity(std::move(args.angular_velocity)) {}

  RigidBodyMotion3D::RigidBodyMotion3D(Point<3> o,
                                       Point<3> v,
                                       RigidBodyOrientation3D r0,
                                       Point<3> w)
      : RigidBodyMotion3D(Arguments{.origin = std::move(o),
                                    .linear_velocity = std::move(v),
                                    .initial_orientation = std::move(r0),
                                    .angular_velocity = std::move(w)}) {}

  RigidBodyMotion3D::RigidBodyMotion3D(Context& ctx, const Parameters& params)
      : RigidBodyMotion3D(motion3D_arguments(may_throw, ctx, params)) {}

  Point<3> RigidBodyMotion3D::position(const real t) const noexcept {
    return initial_origin + linear_velocity * t;
  }

  RigidBodyOrientation3D RigidBodyMotion3D::orientation(
      const real t) const noexcept {
    const auto s = norm(angular_velocity);
    if (tfel::math::ieee754::fpclassify(s) == FP_ZERO) {
      return initial_orientation;
    }
    // Rodrigues formula: rotation by the angle |w| t around the axis w/|w|
    const auto theta = s * t;
    const Point<3> k = angular_velocity / s;
    const real r0[3] = {0.0, -k[2], k[1]};
    const real r1[3] = {k[2], 0.0, -k[0]};
    const real r2[3] = {-k[1], k[0], 0.0};
    const RigidBodyOrientation3D skew{r0, r1, r2};
    const auto skew2 = skew * skew;
    const RigidBodyOrientation3D r = RigidBodyOrientation3D::Id() +
                                     std::sin(theta) * skew +
                                     (1.0 - std::cos(theta)) * skew2;
    return r * initial_orientation;
  }

  Point<3> RigidBodyMotion3D::toGlobal(const Point<3>& local,
                                       const real t) const noexcept {
    return orientation(t) * local + position(t);
  }

  Point<3> RigidBodyMotion3D::toLocal(const Point<3>& global,
                                      const real t) const noexcept {
    return transpose(orientation(t)) * (global - position(t));
  }

  Point<3> RigidBodyMotion3D::velocity(const Point<3>& global,
                                       const real t) const noexcept {
    const Point<3> d = global - position(t);
    return linear_velocity + cross_product(angular_velocity, d);
  }

}  // end of namespace mfem_mgis
