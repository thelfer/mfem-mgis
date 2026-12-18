/*!
 * \file   src/Constraints/RigidBody/RigidBodyHandle.cxx
 * \brief  implementation of RigidBodyHandle
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include <variant>

#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"

namespace mfem_mgis {

  RigidBodyHandle::RigidBodyHandle(std::unique_ptr<AbstractRigidBody2D> b)
      : body(std::move(b)) {}

  RigidBodyHandle::RigidBodyHandle(std::unique_ptr<AbstractRigidBody3D> b)
      : body(std::move(b)) {}

  bool RigidBodyHandle::hasMotion() const noexcept {
    return std::visit([](const auto& b) noexcept { return b->hasMotion(); },
                      body);
  }

  real RigidBodyHandle::distance(const Point<2>& x, real t) const noexcept {
    return std::get<std::unique_ptr<AbstractRigidBody2D>>(body)->distance(x, t);
  }

  real RigidBodyHandle::distance(const Point<3>& x, real t) const noexcept {
    return std::get<std::unique_ptr<AbstractRigidBody3D>>(body)->distance(x, t);
  }

  Point<2> RigidBodyHandle::normal(const Point<2>& x, real t) const noexcept {
    return std::get<std::unique_ptr<AbstractRigidBody2D>>(body)->normal(x, t);
  }

  Point<3> RigidBodyHandle::normal(const Point<3>& x, real t) const noexcept {
    return std::get<std::unique_ptr<AbstractRigidBody3D>>(body)->normal(x, t);
  }

  Point<2> RigidBodyHandle::velocity(const Point<2>& x, real t) const noexcept {
    return std::get<std::unique_ptr<AbstractRigidBody2D>>(body)->velocity(x, t);
  }

  Point<3> RigidBodyHandle::velocity(const Point<3>& x, real t) const noexcept {
    return std::get<std::unique_ptr<AbstractRigidBody3D>>(body)->velocity(x, t);
  }

}  // end of namespace mfem_mgis