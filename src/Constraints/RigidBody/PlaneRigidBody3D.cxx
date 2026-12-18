/*!
 * \file   src/Constraints/RigidBody/PlaneRigidBody3D.cxx
 * \brief  implementation of PlaneRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"

namespace mfem_mgis {

  PlaneRigidBody3D::PlaneRigidBody3D(Point<3> p, Point<3> n,
                                     std::optional<RigidBodyMotion3D> m)
      : point(std::move(p)), normal_dir(std::move(n)), motion(std::move(m)) {}

  real PlaneRigidBody3D::distance(const Point<3>& x, const real t)
      const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return (x_l - point) | normal_dir;
  }

  Point<3> PlaneRigidBody3D::normal(const Point<3>&, const real t)
      const noexcept {
    if (isValid(motion)) {
      return motion->orientation(t) * normal_dir;
    }
    return normal_dir;
  }

  Point<3> PlaneRigidBody3D::velocity(const Point<3>& x, const real t)
      const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool PlaneRigidBody3D::hasMotion() const noexcept {
    return isValid(motion);
  }

}  // end of namespace mfem_mgis