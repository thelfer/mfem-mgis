/*!
 * \file   src/Constraints/RigidBody/SphereRigidBody3D.cxx
 * \brief  implementation of SphereRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  static SphereRigidBody3D::Arguments sphere3D_arguments(
      attributes::MayThrow, Context& ctx, const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::vector<Parameter>>("Center", "center of the sphere",
                                         {.required = true})
            .add<real>("Radius", "radius of the sphere", {.required = true})
            .add<Parameters>("Motion", "rigid-body motion of the sphere");
    validator.validate(ctx, params) | or_raise;
    SphereRigidBody3D::Arguments args{};
    args.center =
        makePoint<3>(ctx, get(may_throw, params, "Center")) | or_raise;
    args.radius = get<real>(may_throw, params, "Radius");
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion3D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of sphere3D_arguments

  SphereRigidBody3D::SphereRigidBody3D(Arguments args)
      : center(std::move(args.center)),
        radius(args.radius),
        motion(std::move(args.motion)) {
    if (!(this->radius > 0.0)) {
      raise(
          "SphereRigidBody3D::SphereRigidBody3D: the radius must be "
          "positive");
    }
  }

  SphereRigidBody3D::SphereRigidBody3D(Point<3> c,
                                       real r,
                                       std::optional<RigidBodyMotion3D> m)
      : SphereRigidBody3D(Arguments{
            .center = std::move(c), .radius = r, .motion = std::move(m)}) {}

  SphereRigidBody3D::SphereRigidBody3D(Context& ctx, const Parameters& params)
      : SphereRigidBody3D(sphere3D_arguments(may_throw, ctx, params)) {}

  real SphereRigidBody3D::distance(const Point<3>& x,
                                   const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return norm(x_l - center) - radius;
  }

  Point<3> SphereRigidBody3D::normal(const Point<3>& x,
                                     const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<3> d = x_l - center;
    const auto n = norm(d);
    // the normal is undefined at the centre of the body: a null vector is
    // returned, which the consumers of this method detect, see the L5 audit
    // finding
    if (n == real{}) {
      return Point<3>{};
    }
    const Point<3> radial = d / n;
    if (isValid(motion)) {
      return motion->orientation(t) * radial;
    }
    return radial;
  }

  std::optional<tfel::math::tmatrix<3, 3, real>>
  SphereRigidBody3D::distanceHessian(const Point<3>& x,
                                     const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto rho = norm(x_l - center);
    // the normal and the curvature are undefined at the centre of the sphere:
    // an empty optional is returned, as for the bodies without curvature
    if (rho == real{}) {
      return std::nullopt;
    }
    // outward unit normal at x, at time t
    const Point<3> n = this->normal(x, t);
    // Hess d = (I - n ⊗ n) / rho: the orthogonal projection onto the tangent
    // plane of the sphere scaled by the curvature 1 / rho, which is 1 / radius
    // on the outer surface. The matrix is symmetric
    auto h = tfel::math::tmatrix<3, 3, real>{};
    for (auto i = 0; i != 3; ++i) {
      for (auto j = 0; j != 3; ++j) {
        h(i, j) = ((i == j) ? 1.0 : 0.0) - n[i] * n[j];
      }
    }
    for (auto i = 0; i != 3; ++i) {
      for (auto j = 0; j != 3; ++j) {
        h(i, j) /= rho;
      }
    }
    return h;
  }

  Point<3> SphereRigidBody3D::velocity(const Point<3>& x,
                                       const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool SphereRigidBody3D::hasMotion() const noexcept { return isValid(motion); }

  bool SphereRigidBody3D::addMotion(Context&,
                                    const RigidBodyMotion3D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis
