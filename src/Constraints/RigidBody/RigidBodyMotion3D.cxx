/*!
 * \file   src/Constraints/RigidBody/RigidBodyMotion3D.cxx
 * \brief  implementation of RigidBodyMotion3D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include <cmath>

#include "TFEL/Math/General/IEEE754.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"

namespace mfem_mgis {

  RigidBodyMotion3D::RigidBodyMotion3D(Point<3> o, Point<3> v,
                                       RigidBodyOrientation3D r0, Point<3> w)
      : initial_origin(std::move(o)),
        linear_velocity(std::move(v)),
        initial_orientation(std::move(r0)),
        angular_velocity(std::move(w)) {}

  Point<3> RigidBodyMotion3D::position(const real t) const noexcept {
    return initial_origin + linear_velocity * t;
  }

  RigidBodyOrientation3D RigidBodyMotion3D::orientation(const real t)
      const noexcept {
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
    return RigidBodyOrientation3D::Id() + std::sin(theta) * skew +
           (1.0 - std::cos(theta)) * skew2;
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