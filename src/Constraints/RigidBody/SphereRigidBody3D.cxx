/*!
 * \file   src/Constraints/RigidBody/SphereRigidBody3D.cxx
 * \brief  implementation of SphereRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MGIS/InvalidResult.hxx"
#include "MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx"

namespace mfem_mgis {

  SphereRigidBody3D::SphereRigidBody3D(Point<3> c, real r,
                                       std::optional<RigidBodyMotion3D> m)
      : center(std::move(c)), radius(r), motion(std::move(m)) {}

  real SphereRigidBody3D::distance(const Point<3>& x, const real t)
      const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    return norm(x_l - center) - radius;
  }

  Point<3> SphereRigidBody3D::normal(const Point<3>& x, const real t)
      const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const Point<3> radial = (x_l - center) / norm(x_l - center);
    if (isValid(motion)) {
      return motion->orientation(t) * radial;
    }
    return radial;
  }

  Point<3> SphereRigidBody3D::velocity(const Point<3>& x, const real t)
      const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool SphereRigidBody3D::hasMotion() const noexcept {
    return isValid(motion);
  }

}  // end of namespace mfem_mgis