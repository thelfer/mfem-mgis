/*!
 * \file   src/Constraints/RigidBody/LineRigidBody2D.cxx
 * \brief  implementation of LineRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"

namespace mfem_mgis {

  LineRigidBody2D::LineRigidBody2D(Point<2> p, Point<2> n,
                                   std::optional<RigidBodyMotion2D> m)
      : point(std::move(p)), normal_dir(std::move(n)), motion(std::move(m)) {}

  real LineRigidBody2D::distance(const Point<2>& x, const real t)
      const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return (x_l - point) | normal_dir;
  }

  Point<2> LineRigidBody2D::normal(const Point<2>&, const real t)
      const noexcept {
    if (isValid(motion)) {
      return motion->orientation(t) * normal_dir;
    }
    return normal_dir;
  }

  Point<2> LineRigidBody2D::velocity(const Point<2>& x, const real t)
      const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool LineRigidBody2D::hasMotion() const noexcept {
    return isValid(motion);
  }

}  // end of namespace mfem_mgis