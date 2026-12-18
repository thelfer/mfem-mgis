/*!
 * \file   src/Constraints/RigidBody/RigidBodyMotion2D.cxx
 * \brief  implementation of RigidBodyMotion2D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include <cmath>

#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"

namespace mfem_mgis {

  RigidBodyMotion2D::RigidBodyMotion2D(Point<2> o, Point<2> v, const real a0,
                                       const real w)
      : initial_origin(std::move(o)),
        linear_velocity(std::move(v)),
        initial_angle(a0),
        angular_velocity(w) {}

  Point<2> RigidBodyMotion2D::position(const real t) const noexcept {
    return initial_origin + linear_velocity * t;
  }

  RigidBodyOrientation2D RigidBodyMotion2D::orientation(const real t)
      const noexcept {
    const real theta = initial_angle + angular_velocity * t;
    const real c = std::cos(theta);
    const real s = std::sin(theta);
    const real r0[2] = {c, -s};
    const real r1[2] = {s, c};
    return RigidBodyOrientation2D{r0, r1};
  }

  Point<2> RigidBodyMotion2D::toGlobal(const Point<2>& local,
                                       const real t) const noexcept {
    return orientation(t) * local + position(t);
  }

  Point<2> RigidBodyMotion2D::toLocal(const Point<2>& global,
                                      const real t) const noexcept {
    return transpose(orientation(t)) * (global - position(t));
  }

  Point<2> RigidBodyMotion2D::velocity(const Point<2>& global,
                                       const real t) const noexcept {
    const Point<2> d = global - position(t);
    // two-dimensional scalar cross product: w × (dx, dy) = (-w dy, w dx);
    // TFEL provides no two-dimensional counterpart of cross_product
    return linear_velocity +
           tfel::math::makeTVector2D(-angular_velocity * d[1],
                                     angular_velocity * d[0]);
  }

}  // end of namespace mfem_mgis