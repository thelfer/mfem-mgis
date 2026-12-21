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
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
