/*!
 * \file   src/Constraints/RigidBody/EllipseRigidBody2D.cxx
 * \brief  implementation of EllipseRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"

namespace mfem_mgis {

  /*!
   * \brief closest point, in the principal frame of the ellipse
   * `(X/a)^2 + (Y/b)^2 = 1`, of the point `p`
   *
   * Two-dimensional counterpart of the ellipsoid closest point: `q_i =
   * p_i / (1 + mu/a_i^2)` where `mu` solves
   * `sum (p_i / (a_i (1 + mu/a_i^2)))^2 = 1`, found by bisection for an
   * external point (`mu > 0`). A deeply interior point is only approximately
   * handled.
   * \param[in] p: query point, principal frame
   * \param[in] s: the two semi-axis lengths
   * \return the closest point, principal frame
   */
  static Point<2> closestPointOnEllipsePrincipal(const Point<2>& p,
                                                 const std::array<real, 2>& s) {
    const real a = s[0], b = s[1];
    auto level = [&p, a, b](const real mu) {
      const real u0 = p[0] / (a * (1.0 + mu / (a * a)));
      const real u1 = p[1] / (b * (1.0 + mu / (b * b)));
      return u0 * u0 + u1 * u1;
    };
    real lo = 0.0, hi = 1.0;
    while (level(hi) > 1.0) {
      hi *= 2.0;
    }
    for (int it = 0; it != 60; ++it) {
      const real mid = 0.5 * (lo + hi);
      if (level(mid) > 1.0) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    const real mu = 0.5 * (lo + hi);
    return tfel::math::makeTVector2D(p[0] / (1.0 + mu / (a * a)),
                                     p[1] / (1.0 + mu / (b * b)));
  }

  static EllipseRigidBody2D::Arguments ellipse2D_arguments(
      const Parameters& params) {
    Context ctx;
    auto or_raise = ctx.getThrowingFailureHandler();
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
          RigidBodyMotion2D(get<Parameters>(may_throw, params, "Motion"));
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

  EllipseRigidBody2D::EllipseRigidBody2D(const Parameters& params)
      : EllipseRigidBody2D(ellipse2D_arguments(params)) {}

  real EllipseRigidBody2D::distance(const Point<2>& x,
                                    const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<2> p = transpose(axes) * (x_l - center);
    const Point<2> q = closestPointOnEllipsePrincipal(p, semi_axes);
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
    const Point<2> q = closestPointOnEllipsePrincipal(p, semi_axes);
    // outward normal in the principal frame: grad of (X/a)^2+(Y/b)^2
    Point<2> n =
        tfel::math::makeTVector2D(q[0] / (semi_axes[0] * semi_axes[0]),
                                  q[1] / (semi_axes[1] * semi_axes[1]));
    n = n / norm(n);
    // back to the body frame, then to the global frame
    const Point<2> n_b = axes * n;
    if (isValid(motion)) {
      return motion->orientation(t) * n_b;
    }
    return n_b;
  }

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
    return true;
  }

}  // end of namespace mfem_mgis