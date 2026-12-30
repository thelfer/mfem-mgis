/*!
 * \file   src/Constraints/RigidBody/PlaneRigidBody3D.cxx
 * \brief  implementation of PlaneRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  static PlaneRigidBody3D::Arguments plane3D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Origin", "origin of the plane",
                                         {.required = true})
            .add<std::vector<Parameter>>(
                "Normal", "normal direction of the plane", {.required = true})
            .add<Parameters>("Motion", "rigid-body motion of the plane");
    validator.validate(ctx, params) | or_raise;
    PlaneRigidBody3D::Arguments args{};
    args.origin =
        makePoint<3>(ctx, get(may_throw, params, "Origin")) | or_raise;
    args.normal =
        makeVector<3>(ctx, get(may_throw, params, "Normal")) | or_raise;
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion3D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of plane3D_arguments

  PlaneRigidBody3D::PlaneRigidBody3D(Arguments args)
      : point(std::move(args.origin)),
        normal_dir(std::move(args.normal)),
        motion(std::move(args.motion)) {
    const auto n = norm(this->normal_dir);
    if (!(n > 0.0)) {
      raise(
          "PlaneRigidBody3D::PlaneRigidBody3D: the normal of the plane "
          "vanishes");
    }
    // the normal is stored as a unit vector, so that the signed distance is
    // the true distance to the plane
    this->normal_dir /= n;
  }

  PlaneRigidBody3D::PlaneRigidBody3D(Point<3> p,
                                     Point<3> n,
                                     std::optional<RigidBodyMotion3D> m)
      : PlaneRigidBody3D(Arguments{.origin = std::move(p),
                                   .normal = std::move(n),
                                   .motion = std::move(m)}) {}

  PlaneRigidBody3D::PlaneRigidBody3D(Context& ctx, const Parameters& params)
      : PlaneRigidBody3D(plane3D_arguments(may_throw, ctx, params)) {}

  real PlaneRigidBody3D::distance(const Point<3>& x,
                                  const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return (x_l - point) | normal_dir;
  }

  Point<3> PlaneRigidBody3D::normal(const Point<3>&,
                                    const real t) const noexcept {
    if (isValid(motion)) {
      return motion->orientation(t) * normal_dir;
    }
    return normal_dir;
  }

  Point<3> PlaneRigidBody3D::velocity(const Point<3>& x,
                                      const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool PlaneRigidBody3D::hasMotion() const noexcept { return isValid(motion); }

  bool PlaneRigidBody3D::addMotion(Context&,
                                   const RigidBodyMotion3D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
