/*!
 * \file   src/Constraints/RigidBody/EllipsoidRigidBody3D.cxx
 * \brief  implementation of EllipsoidRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief closest point, in the principal frame of the ellipsoid
   * `(X/a)^2 + (Y/b)^2 + (Z/c)^2 = 1`, of the point `p`
   *
   * The closest point `q` satisfies `p - q` aligned with the normal, which
   * yields `q_i = p_i / (1 + mu/a_i^2)` where `mu` solves
   * `sum (p_i / (a_i (1 + mu/a_i^2)))^2 = 1`. For an external point `mu > 0`
   * and the equation is solved by bisection. This covers the contact case; a
   * deeply interior point is only approximately handled.
   * \param[in] p: query point, principal frame
   * \param[in] s: the three semi-axis lengths
   * \return the closest point, principal frame
   */
  static Point<3> closestPointOnEllipsoidPrincipal(
      const Point<3>& p, const std::array<real, 3>& s) {
    const real a = s[0], b = s[1], c = s[2];
    auto level = [&p, a, b, c](const real mu) {
      const real u0 = p[0] / (a * (1.0 + mu / (a * a)));
      const real u1 = p[1] / (b * (1.0 + mu / (b * b)));
      const real u2 = p[2] / (c * (1.0 + mu / (c * c)));
      return u0 * u0 + u1 * u1 + u2 * u2;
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
    return tfel::math::makeTVector3D(p[0] / (1.0 + mu / (a * a)),
                                     p[1] / (1.0 + mu / (b * b)),
                                     p[2] / (1.0 + mu / (c * c)));
  }

  static EllipsoidRigidBody3D::Arguments ellipsoid3D_arguments(
      const Parameters& params) {
    Context ctx;
    auto or_raise = ctx.getThrowingFailureHandler();
    EllipsoidRigidBody3D::Arguments args{};
    args.center =
        makePoint<3>(ctx, get(may_throw, params, "Center")) | or_raise;
    const auto semi_axes =
        convert<std::vector<real>>(ctx, get(may_throw, params, "SemiAxes")) |
        or_raise;
    if (semi_axes.size() != 3) {
      raise("the parameter 'SemiAxes' must hold exactly 3 values");
    }
    args.semi_axes =
        std::array<real, 3>{semi_axes[0], semi_axes[1], semi_axes[2]};
    args.axes = RigidBodyOrientation3D::Id();
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion3D(get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of ellipsoid3D_arguments

  EllipsoidRigidBody3D::EllipsoidRigidBody3D(Arguments args)
      : center(std::move(args.center)),
        semi_axes(std::move(args.semi_axes)),
        axes(std::move(args.axes)),
        motion(std::move(args.motion)) {
    for (const auto a : this->semi_axes) {
      if (!(a > 0.0)) {
        raise(
            "EllipsoidRigidBody3D::EllipsoidRigidBody3D: the semi-axes must "
            "be positive");
      }
    }
  }

  EllipsoidRigidBody3D::EllipsoidRigidBody3D(Point<3> c,
                                             std::array<real, 3> s,
                                             RigidBodyOrientation3D r,
                                             std::optional<RigidBodyMotion3D> m)
      : EllipsoidRigidBody3D(Arguments{.center = std::move(c),
                                       .semi_axes = std::move(s),
                                       .axes = std::move(r),
                                       .motion = std::move(m)}) {}

  EllipsoidRigidBody3D::EllipsoidRigidBody3D(const Parameters& params)
      : EllipsoidRigidBody3D(ellipsoid3D_arguments(params)) {}

  real EllipsoidRigidBody3D::distance(const Point<3>& x,
                                      const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<3> p = transpose(axes) * (x_l - center);
    const Point<3> q = closestPointOnEllipsoidPrincipal(p, semi_axes);
    const Point<3> y = center + axes * q;
    const real outside = (p[0] * p[0]) / (semi_axes[0] * semi_axes[0]) +
                         (p[1] * p[1]) / (semi_axes[1] * semi_axes[1]) +
                         (p[2] * p[2]) / (semi_axes[2] * semi_axes[2]);
    const real d = norm(x_l - y);
    return outside >= 1.0 ? d : -d;
  }

  Point<3> EllipsoidRigidBody3D::normal(const Point<3>& x,
                                        const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<3> p = transpose(axes) * (x_l - center);
    const Point<3> q = closestPointOnEllipsoidPrincipal(p, semi_axes);
    // outward normal in the principal frame: grad of (X/a)^2+(Y/b)^2+(Z/c)^2
    Point<3> n =
        tfel::math::makeTVector3D(q[0] / (semi_axes[0] * semi_axes[0]),
                                  q[1] / (semi_axes[1] * semi_axes[1]),
                                  q[2] / (semi_axes[2] * semi_axes[2]));
    n = n / norm(n);
    // back to the body frame, then to the global frame
    const Point<3> n_b = axes * n;
    if (isValid(motion)) {
      return motion->orientation(t) * n_b;
    }
    return n_b;
  }

  Point<3> EllipsoidRigidBody3D::velocity(const Point<3>& x,
                                          const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool EllipsoidRigidBody3D::hasMotion() const noexcept {
    return isValid(motion);
  }

  bool EllipsoidRigidBody3D::addMotion(Context&,
                                       const RigidBodyMotion3D& m) noexcept {
    this->motion = m;
    return true;
  }

}  // end of namespace mfem_mgis