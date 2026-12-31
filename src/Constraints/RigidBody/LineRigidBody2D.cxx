/*!
 * \file   src/Constraints/RigidBody/LineRigidBody2D.cxx
 * \brief  implementation of LineRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  static LineRigidBody2D::Arguments line2D_arguments(attributes::MayThrow,
                                                     Context& ctx,
                                                     const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Origin", "origin of the line",
                                         {.required = true})
            .add<std::vector<Parameter>>(
                "Normal", "normal direction of the line", {.required = true})
            .add<Parameters>("Motion", "rigid-body motion of the line");
    validator.validate(ctx, params) | or_raise;
    LineRigidBody2D::Arguments args{};
    args.origin =
        makePoint<2>(ctx, get(may_throw, params, "Origin")) | or_raise;
    args.normal =
        makeVector<2>(ctx, get(may_throw, params, "Normal")) | or_raise;
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion2D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of line2D_arguments

  LineRigidBody2D::LineRigidBody2D(Arguments args)
      : point(std::move(args.origin)),
        normal_dir(std::move(args.normal)),
        motion(std::move(args.motion)) {
    const auto n = norm(this->normal_dir);
    if (!(n > 0.0)) {
      raise(
          "LineRigidBody2D::LineRigidBody2D: the normal of the line "
          "vanishes");
    }
    // the normal is stored as a unit vector, so that the signed distance is
    // the true distance to the line
    this->normal_dir /= n;
  }

  LineRigidBody2D::LineRigidBody2D(Point<2> p,
                                   Point<2> n,
                                   std::optional<RigidBodyMotion2D> m)
      : LineRigidBody2D(Arguments{.origin = std::move(p),
                                  .normal = std::move(n),
                                  .motion = std::move(m)}) {}

  LineRigidBody2D::LineRigidBody2D(Context& ctx, const Parameters& params)
      : LineRigidBody2D(line2D_arguments(may_throw, ctx, params)) {}

  real LineRigidBody2D::distance(const Point<2>& x,
                                 const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return (x_l - point) | normal_dir;
  }

  Point<2> LineRigidBody2D::normal(const Point<2>&,
                                   const real t) const noexcept {
    if (isValid(motion)) {
      return motion->orientation(t) * normal_dir;
    }
    return normal_dir;
  }

  Point<2> LineRigidBody2D::velocity(const Point<2>& x,
                                     const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool LineRigidBody2D::hasMotion() const noexcept { return isValid(motion); }

  bool LineRigidBody2D::addMotion(Context&,
                                  const RigidBodyMotion2D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
