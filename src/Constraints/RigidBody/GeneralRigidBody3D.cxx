/*!
 * \file   src/Constraints/RigidBody/GeneralRigidBody3D.cxx
 * \brief  implementation of GeneralRigidBody3D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody3D.hxx"

namespace mfem_mgis {

  GeneralRigidBody3D::GeneralRigidBody3D(
      std::function<real(const Point<3>&, real)> f,
      std::function<Point<3>(const Point<3>&, real)> grad_f)
      : surface_function(std::move(f)), surface_gradient(std::move(grad_f)) {}

  real GeneralRigidBody3D::distance(const Point<3>& x, const real t)
      const noexcept {
    const Point<3> g = surface_gradient(x, t);
    return surface_function(x, t) / norm(g);
  }

  Point<3> GeneralRigidBody3D::normal(const Point<3>& x, const real t)
      const noexcept {
    const Point<3> g = surface_gradient(x, t);
    return g / norm(g);
  }

  Point<3> GeneralRigidBody3D::velocity(const Point<3>&, const real)
      const noexcept {
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool GeneralRigidBody3D::hasMotion() const noexcept { return false; }

}  // end of namespace mfem_mgis