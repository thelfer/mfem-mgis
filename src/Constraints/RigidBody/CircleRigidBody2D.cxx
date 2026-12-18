/*!
 * \file   src/Constraints/RigidBody/CircleRigidBody2D.cxx
 * \brief  implementation of CircleRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"

namespace mfem_mgis {

  CircleRigidBody2D::CircleRigidBody2D(Point<2> c, real r,
                                       std::optional<RigidBodyMotion2D> m)
      : center(std::move(c)), radius(r), motion(std::move(m)) {}

  real CircleRigidBody2D::distance(const Point<2>& x, const real t)
      const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return norm(x_l - center) - radius;
  }

  Point<2> CircleRigidBody2D::normal(const Point<2>& x, const real t)
      const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<2> radial = (x_l - center) / norm(x_l - center);
    if (isValid(motion)) {
      return motion->orientation(t) * radial;
    }
    return radial;
  }

  Point<2> CircleRigidBody2D::velocity(const Point<2>& x, const real t)
      const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool CircleRigidBody2D::hasMotion() const noexcept {
    return isValid(motion);
  }

}  // end of namespace mfem_mgis