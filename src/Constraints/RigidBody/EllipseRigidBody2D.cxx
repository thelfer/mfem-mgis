/*!
 * \file   src/Constraints/RigidBody/EllipseRigidBody2D.cxx
 * \brief  implementation of EllipseRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "ClosestPointOnEllipsoid.hxx"

namespace mfem_mgis {

  static EllipseRigidBody2D::Arguments ellipse2D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Center", "center of the ellipse",
                                         {.required = true})
            .add<std::vector<Parameter>>("SemiAxes", "semi-axes of the ellipse",
                                         {.required = true})
            .add<Parameters>("Motion", "rigid-body motion of the ellipse");
    validator.validate(ctx, params) | or_raise;
    EllipseRigidBody2D::Arguments args{};
    args.center =
        makePoint<2>(ctx, get(may_throw, params, "Center")) | or_raise;
    const auto semi_axes =
        convert<std::vector<real>>(ctx, get(may_throw, params, "SemiAxes")) |
        or_raise;
    if (semi_axes.size() != 2) {
      raise("the parameter 'SemiAxes' must hold exactly 2 values");
    }
    args.semi_axes = std::array<real, 2>{semi_axes[0], semi_axes[1]};
    args.axes = RigidBodyOrientation2D::Id();
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion2D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of ellipse2D_arguments

  EllipseRigidBody2D::EllipseRigidBody2D(Arguments args)
      : center(std::move(args.center)),
        semi_axes(std::move(args.semi_axes)),
        axes(std::move(args.axes)),
        motion(std::move(args.motion)) {
    for (const auto a : this->semi_axes) {
      if (!(a > 0.0)) {
        raise(
            "EllipseRigidBody2D::EllipseRigidBody2D: the semi-axes must be "
            "positive");
      }
    }
  }

  EllipseRigidBody2D::EllipseRigidBody2D(Point<2> c,
                                         std::array<real, 2> s,
                                         RigidBodyOrientation2D r,
                                         std::optional<RigidBodyMotion2D> m)
      : EllipseRigidBody2D(Arguments{.center = std::move(c),
                                     .semi_axes = std::move(s),
                                     .axes = std::move(r),
                                     .motion = std::move(m)}) {}

  EllipseRigidBody2D::EllipseRigidBody2D(Context& ctx, const Parameters& params)
      : EllipseRigidBody2D(ellipse2D_arguments(may_throw, ctx, params)) {}

  real EllipseRigidBody2D::distance(const Point<2>& x,
                                    const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<2> p = transpose(axes) * (x_l - center);
    const Point<2> q = computeClosestPointOnEllipsoid<2>(p, semi_axes);
    const Point<2> y = center + axes * q;
    const real outside = (p[0] * p[0]) / (semi_axes[0] * semi_axes[0]) +
                         (p[1] * p[1]) / (semi_axes[1] * semi_axes[1]);
    const real d = norm(x_l - y);
    return outside >= 1.0 ? d : -d;
  }

  Point<2> EllipseRigidBody2D::normal(const Point<2>& x,
                                      const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<2> p = transpose(axes) * (x_l - center);
    const Point<2> q = computeClosestPointOnEllipsoid<2>(p, semi_axes);
    // outward normal in the principal frame: grad of (X/a)^2+(Y/b)^2
    Point<2> n =
        tfel::math::makeTVector2D(q[0] / (semi_axes[0] * semi_axes[0]),
                                  q[1] / (semi_axes[1] * semi_axes[1]));
    const auto n_norm = norm(n);
    // the normal is undefined when the gradient vanishes: a null vector is
    // returned, which the consumers of this method detect, as in the circle
    // and the sphere. The closest point of a positive-semi-axes ellipse cannot
    // vanish, so this guard is defensive, see finding 5.3 of the audit of the
    // RigidBodyContact code
    if (!(n_norm > 0.0)) {
      return Point<2>{};
    }
    n = n / n_norm;
    // back to the body frame, then to the global frame
    const Point<2> n_b = axes * n;
    if (isValid(motion)) {
      return motion->orientation(t) * n_b;
    }
    return n_b;
  }

  std::optional<tfel::math::tmatrix<2, 2, real>>
  EllipseRigidBody2D::distanceHessian(const Point<2>& x,
                                      const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<2> p = transpose(axes) * (x_l - center);
    const Point<2> q = computeClosestPointOnEllipsoid<2>(p, semi_axes);
    // signed distance, as in distance
    const auto outside = (p[0] * p[0]) / (semi_axes[0] * semi_axes[0]) +
                         (p[1] * p[1]) / (semi_axes[1] * semi_axes[1]);
    const Point<2> y = center + axes * q;
    const auto d = outside >= 1.0 ? norm(x_l - y) : -norm(x_l - y);
    // curvature and unit tangent at the closest point q, principal frame:
    // q(theta) = (a0 cos(theta), a1 sin(theta)), q'(theta) = (-a0 sin, a1
    // cos), hence |q'|^2 = (a0 q1 / a1)^2 + (a1 q0 / a0)^2 and the curvature
    // reads kappa = a0 a1 / |q'|^3, the cross product of q' and q'' being a0
    // a1
    const auto a0 = semi_axes[0];
    const auto a1 = semi_axes[1];
    const auto u = a0 * q[1] / a1;
    const auto v = a1 * q[0] / a0;
    const auto tangent_sq = u * u + v * v;
    if (!(tangent_sq > 0.0)) {
      // q vanishes: the closest point is undefined, as for the centre of the
      // circle
      return std::nullopt;
    }
    const auto tangent_norm = std::sqrt(tangent_sq);
    const auto kappa = a0 * a1 / (tangent_sq * tangent_norm);
    // the Hessian of the signed distance is the shape operator of the
    // parallel surface at distance d: kappa / (1 + d kappa) times the
    // projector onto the tangent line. It is exact for the points lying
    // outside the ellipse; for the interior points, the signed distance is
    // no longer the distance to the closest point once the centre of
    // curvature along the normal is crossed: an empty optional is returned
    // then, and the linearization of the contact constraint falls back on
    // the deformed-position normal, quasi-Newton
    const auto denominator = 1.0 + d * kappa;
    if (!(denominator > 0.0)) {
      return std::nullopt;
    }
    const auto factor = kappa / denominator;
    // unit tangent, principal frame: q' is proportional to (-u, v)
    const Point<2> e = tfel::math::makeTVector2D(-u, v) / tangent_norm;
    auto h = tfel::math::tmatrix<2, 2, real>{};
    for (auto i = 0; i != 2; ++i) {
      for (auto j = 0; j != 2; ++j) {
        h(i, j) = factor * e[i] * e[j];
      }
    }
    // principal frame -> body frame -> global frame: p = axes^T (x_l -
    // center), hence the Hessian in the body frame reads axes h axes^T, and
    // x_l = toLocal(x, t) = orientation(t)^T (x - position(t)) rotates it:
    // the Hessian in the global frame reads O h_b O^T
    auto h_b = axes * h * transpose(axes);
    if (isValid(motion)) {
      const auto O = motion->orientation(t);
      return O * h_b * transpose(O);
    }
    return h_b;
  }  // end of EllipseRigidBody2D::distanceHessian

  Point<2> EllipseRigidBody2D::velocity(const Point<2>& x,
                                        const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool EllipseRigidBody2D::hasMotion() const noexcept {
    return isValid(motion);
  }

  bool EllipseRigidBody2D::addMotion(Context&,
                                     const RigidBodyMotion2D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
