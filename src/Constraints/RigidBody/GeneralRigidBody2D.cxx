/*!
 * \file   src/Constraints/RigidBody/GeneralRigidBody2D.cxx
 * \brief  implementation of GeneralRigidBody2D
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx"

namespace mfem_mgis {

  GeneralRigidBody2D::GeneralRigidBody2D(
      std::function<real(const Point<2>&, real)> f,
      std::function<Point<2>(const Point<2>&, real)> grad_f)
      : surface_function(std::move(f)), surface_gradient(std::move(grad_f)) {}

  real GeneralRigidBody2D::distance(const Point<2>& x, const real t)
      const noexcept {
    const Point<2> g = surface_gradient(x, t);
    return surface_function(x, t) / norm(g);
  }

  Point<2> GeneralRigidBody2D::normal(const Point<2>& x, const real t)
      const noexcept {
    const Point<2> g = surface_gradient(x, t);
    return g / norm(g);
  }

  Point<2> GeneralRigidBody2D::velocity(const Point<2>&, const real)
      const noexcept {
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool GeneralRigidBody2D::hasMotion() const noexcept { return false; }

}  // end of namespace mfem_mgis