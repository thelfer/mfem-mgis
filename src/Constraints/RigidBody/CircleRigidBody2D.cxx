/*!
 * \file   src/Constraints/RigidBody/CircleRigidBody2D.cxx
 * \brief  implementation of CircleRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  static CircleRigidBody2D::Arguments circle2D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Center", "center of the circle",
                                         {.required = true})
            .add<real>("Radius", "radius of the circle", {.required = true})
            .add<Parameters>("Motion", "rigid-body motion of the circle");
    validator.validate(ctx, params) | or_raise;
    CircleRigidBody2D::Arguments args{};
    args.center =
        makePoint<2>(ctx, get(may_throw, params, "Center")) | or_raise;
    args.radius = get<real>(may_throw, params, "Radius");
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion2D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of circle2D_arguments

  CircleRigidBody2D::CircleRigidBody2D(Arguments args)
      : center(std::move(args.center)),
        radius(args.radius),
        motion(std::move(args.motion)) {
    if (!(this->radius > 0.0)) {
      raise(
          "CircleRigidBody2D::CircleRigidBody2D: the radius must be "
          "positive");
    }
  }

  CircleRigidBody2D::CircleRigidBody2D(Point<2> c,
                                       real r,
                                       std::optional<RigidBodyMotion2D> m)
      : CircleRigidBody2D(Arguments{
            .center = std::move(c), .radius = r, .motion = std::move(m)}) {}

  CircleRigidBody2D::CircleRigidBody2D(Context& ctx, const Parameters& params)
      : CircleRigidBody2D(circle2D_arguments(may_throw, ctx, params)) {}

  real CircleRigidBody2D::distance(const Point<2>& x,
                                   const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return norm(x_l - center) - radius;
  }

  Point<2> CircleRigidBody2D::normal(const Point<2>& x,
                                     const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<2> d = x_l - center;
    const auto n = norm(d);
    // the normal is undefined at the centre of the body: a null vector is
    // returned, which the consumers of this method detect, see the L5 audit
    // finding
    if (n == real{}) {
      return Point<2>{};
    }
    const Point<2> radial = d / n;
    if (isValid(motion)) {
      return motion->orientation(t) * radial;
    }
    return radial;
  }

  std::optional<tfel::math::tmatrix<2, 2, real>>
  CircleRigidBody2D::distanceHessian(const Point<2>& x,
                                     const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto rho = norm(x_l - center);
    // the normal and the curvature are undefined at the centre of the circle:
    // an empty optional is returned, as for the bodies without curvature
    if (rho == real{}) {
      return std::nullopt;
    }
    // outward unit normal at x, at time t
    const Point<2> n = this->normal(x, t);
    // Hess d = (I - n ⊗ n) / rho: the orthogonal projection onto the tangent
    // plane of the circle scaled by the curvature 1 / rho, which is 1 / radius
    // on the outer surface. The matrix is symmetric
    auto h = tfel::math::tmatrix<2, 2, real>{};
    for (auto i = 0; i != 2; ++i) {
      for (auto j = 0; j != 2; ++j) {
        h(i, j) = ((i == j) ? 1.0 : 0.0) - n[i] * n[j];
      }
    }
    for (auto i = 0; i != 2; ++i) {
      for (auto j = 0; j != 2; ++j) {
        h(i, j) /= rho;
      }
    }
    return h;
  }

  Point<2> CircleRigidBody2D::velocity(const Point<2>& x,
                                       const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool CircleRigidBody2D::hasMotion() const noexcept { return isValid(motion); }

  bool CircleRigidBody2D::addMotion(Context&,
                                    const RigidBodyMotion2D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
