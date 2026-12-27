/*!
 * \file   src/Constraints/RigidBody/EllipsoidRigidBody3D.cxx
 * \brief  implementation of EllipsoidRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "ClosestPointOnEllipsoid.hxx"

namespace mfem_mgis {

  static EllipsoidRigidBody3D::Arguments ellipsoid3D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Center", "center of the ellipsoid",
                                         {.required = true})
            .add<std::vector<Parameter>>(
                "SemiAxes", "semi-axes of the ellipsoid", {.required = true})
            .add<Parameters>("Motion", "rigid-body motion of the ellipsoid");
    validator.validate(ctx, params) | or_raise;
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
          RigidBodyMotion3D(ctx, get<Parameters>(may_throw, params, "Motion"));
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

  EllipsoidRigidBody3D::EllipsoidRigidBody3D(Context& ctx,
                                             const Parameters& params)
      : EllipsoidRigidBody3D(ellipsoid3D_arguments(may_throw, ctx, params)) {}

  real EllipsoidRigidBody3D::distance(const Point<3>& x,
                                      const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<3> p = transpose(axes) * (x_l - center);
    const Point<3> q = computeClosestPointOnEllipsoid<3>(p, semi_axes);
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
    const Point<3> q = computeClosestPointOnEllipsoid<3>(p, semi_axes);
    // outward normal in the principal frame: grad of (X/a)^2+(Y/b)^2+(Z/c)^2
    Point<3> n =
        tfel::math::makeTVector3D(q[0] / (semi_axes[0] * semi_axes[0]),
                                  q[1] / (semi_axes[1] * semi_axes[1]),
                                  q[2] / (semi_axes[2] * semi_axes[2]));
    const auto n_norm = norm(n);
    // the normal is undefined when the gradient vanishes: a null vector is
    // returned, which the consumers of this method detect, as in the sphere.
    // The closest point of a positive-semi-axes ellipsoid cannot vanish, so
    // this guard is defensive, see finding 5.3 of the audit of the
    // RigidBodyContact code
    if (!(n_norm > 0.0)) {
      return Point<3>{};
    }
    n = n / n_norm;
    // back to the body frame, then to the global frame
    const Point<3> n_b = axes * n;
    if (isValid(motion)) {
      return motion->orientation(t) * n_b;
    }
    return n_b;
  }

  std::optional<tfel::math::tmatrix<3, 3, real>>
  EllipsoidRigidBody3D::distanceHessian(const Point<3>& x,
                                        const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<3> p = transpose(axes) * (x_l - center);
    const Point<3> q = computeClosestPointOnEllipsoid<3>(p, semi_axes);
    // signed distance, as in distance
    const auto outside = (p[0] * p[0]) / (semi_axes[0] * semi_axes[0]) +
                         (p[1] * p[1]) / (semi_axes[1] * semi_axes[1]) +
                         (p[2] * p[2]) / (semi_axes[2] * semi_axes[2]);
    const Point<3> y = center + axes * q;
    const auto d = outside >= 1.0 ? norm(x_l - y) : -norm(x_l - y);
    // outward unit normal at the closest point, principal frame, as in normal
    const Point<3> n_un = tfel::math::makeTVector3D(
        q[0] / (semi_axes[0] * semi_axes[0]),
        q[1] / (semi_axes[1] * semi_axes[1]),
        q[2] / (semi_axes[2] * semi_axes[2]));
    const auto n_norm = norm(n_un);
    if (!(n_norm > 0.0)) {
      // the closest point vanishes: the normal is undefined
      return std::nullopt;
    }
    const Point<3> n = n_un / n_norm;
    // orthonormal tangent basis at the closest point: the coordinate axis
    // which is the least aligned with the normal is crossed with it. The
    // cross product cannot vanish: the least aligned axis is not the one the
    // normal points along, unless the normal vanishes, which is ruled out
    auto k = 0;
    auto best = std::abs(n[0]);
    for (auto i = 1; i != 3; ++i) {
      if (std::abs(n[i]) < best) {
        best = std::abs(n[i]);
        k = i;
      }
    }
    auto v = tfel::math::makeTVector3D(0.0, 0.0, 0.0);
    v[k] = 1.0;
    auto e1 = cross_product(n, v);
    e1 = e1 / norm(e1);
    const auto e2 = cross_product(n, e1);
    // Weingarten map of the ellipsoid at the closest point, restricted to
    // the tangent plane: for F = sum (X_i / a_i)^2 - 1, grad F = 2 (q_i /
    // a_i^2) and Hessian(F) = 2 diag(1 / a_i^2), hence the principal
    // curvatures, positive for a convex body, are the eigenvalues of
    // diag(1 / a_i^2) / |grad F| projected onto the tangent plane. They
    // reduce to 1 / R for a sphere of radius R
    const auto inv = [&](const size_type i) {
      return 1.0 / (semi_axes[i] * semi_axes[i]);
    };
    auto m = std::array<std::array<real, 2>, 2>{};
    for (auto i = 0; i != 2; ++i) {
      const auto& ei = (i == 0) ? e1 : e2;
      for (auto j = 0; j != 2; ++j) {
        const auto& ej = (j == 0) ? e1 : e2;
        auto s = real{};
        for (auto l = 0; l != 3; ++l) {
          s += ei[l] * inv(l) * ej[l];
        }
        m[i][j] = s / n_norm;
      }
    }
    // eigenvalues of the 2x2 symmetric Weingarten map, closed form
    const auto half_diff = (m[0][0] - m[1][1]) / 2.0;
    const auto disc = std::sqrt(half_diff * half_diff + m[0][1] * m[0][1]);
    const auto k1 = (m[0][0] + m[1][1]) / 2.0 + disc;
    const auto k2 = (m[0][0] + m[1][1]) / 2.0 - disc;
    // the Hessian of the signed distance is the shape operator of the
    // parallel surface at distance d: sum_i kappa_i / (1 + d kappa_i) e_i
    // ⊗ e_i. It is exact for the points lying outside the ellipsoid; for
    // the interior points, the signed distance is no longer the distance to
    // the closest point once a centre of curvature along the normal is
    // crossed, i.e. when 1 + d kappa_i vanishes: an empty optional is
    // returned then, and the linearization of the contact constraint falls
    // back on the deformed-position normal, quasi-Newton
    const auto den1 = 1.0 + d * k1;
    const auto den2 = 1.0 + d * k2;
    if (!((den1 > 0.0) && (den2 > 0.0))) {
      return std::nullopt;
    }
    // principal directions in the tangent plane: eigenvectors of the 2x2 map,
    // the one of k1 reading (m01, k1 - m00) up to a scale. It vanishes when
    // the map is diagonal and k1 belongs to the largest diagonal entry
    auto f0 = m[0][1];
    auto f1 = k1 - m[0][0];
    if ((tfel::math::ieee754::fpclassify(f0) == FP_ZERO) &&
        (tfel::math::ieee754::fpclassify(f1) == FP_ZERO)) {
      f0 = (m[0][0] >= m[1][1]) ? 1.0 : 0.0;
      f1 = (m[0][0] >= m[1][1]) ? 0.0 : 1.0;
    }
    const auto f_norm = std::hypot(f0, f1);
    f0 /= f_norm;
    f1 /= f_norm;
    // the second principal direction is orthogonal to the first
    const auto g0 = -f1;
    const auto g1 = f0;
    // Hessian in the principal frame: the principal directions read
    // f = f0 e1 + f1 e2 and g = g0 e1 + g1 e2
    const auto phi1 = k1 / den1;
    const auto phi2 = k2 / den2;
    auto h = tfel::math::tmatrix<3, 3, real>{};
    for (auto i = 0; i != 3; ++i) {
      const auto fi = f0 * e1[i] + f1 * e2[i];
      const auto gi = g0 * e1[i] + g1 * e2[i];
      for (auto j = 0; j != 3; ++j) {
        const auto fj = f0 * e1[j] + f1 * e2[j];
        const auto gj = g0 * e1[j] + g1 * e2[j];
        h(i, j) = phi1 * fi * fj + phi2 * gi * gj;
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
  }  // end of EllipsoidRigidBody3D::distanceHessian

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
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
