/*!
 * \file   src/Constraints/RigidBody/RigidBodyHandle.cxx
 * \brief  implementation of RigidBodyHandle
 * \author Thomas Helfer
 * \date   18/12/2026
 */

#include <variant>

#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"

namespace mfem_mgis {

  RigidBodyHandle::RigidBodyHandle(std::unique_ptr<AbstractRigidBody2D> b) {
    if (b.get() == nullptr) {
      raise("RigidBodyHandle::RigidBodyHandle: null rigid body");
    }
    this->body = std::shared_ptr<AbstractRigidBody2D>(std::move(b));
  }

  RigidBodyHandle::RigidBodyHandle(std::unique_ptr<AbstractRigidBody3D> b) {
    if (b.get() == nullptr) {
      raise("RigidBodyHandle::RigidBodyHandle: null rigid body");
    }
    this->body = std::shared_ptr<AbstractRigidBody3D>(std::move(b));
  }

  bool RigidBodyHandle::hasMotion() const noexcept {
    return std::visit([](const auto& b) noexcept { return b->hasMotion(); },
                      body);
  }

  bool RigidBodyHandle::addMotion(Context& ctx,
                                  const RigidBodyMotion2D& motion) noexcept {
    const auto* const b =
        std::get_if<std::shared_ptr<AbstractRigidBody2D>>(&body);
    if (b == nullptr) {
      return ctx.registerErrorMessage(
          "RigidBodyHandle::addMotion: a 2D motion cannot be added to a 3D "
          "rigid body");
    }
    return (*b)->addMotion(ctx, motion);
  }

  bool RigidBodyHandle::addMotion(Context& ctx,
                                  const RigidBodyMotion3D& motion) noexcept {
    const auto* const b =
        std::get_if<std::shared_ptr<AbstractRigidBody3D>>(&body);
    if (b == nullptr) {
      return ctx.registerErrorMessage(
          "RigidBodyHandle::addMotion: a 3D motion cannot be added to a 2D "
          "rigid body");
    }
    return (*b)->addMotion(ctx, motion);
  }

  size_type RigidBodyHandle::dimension() const noexcept {
    return this->body.index() == 0 ? 2 : 3;
  }

  size_type RigidBodyHandle::motionVersion() const noexcept {
    return std::visit([](const auto& b) noexcept { return b->motionVersion(); },
                      body);
  }

  real RigidBodyHandle::distance(const Point<2>& x, real t) const noexcept {
    return std::get<std::shared_ptr<AbstractRigidBody2D>>(body)->distance(x, t);
  }

  real RigidBodyHandle::distance(const Point<3>& x, real t) const noexcept {
    return std::get<std::shared_ptr<AbstractRigidBody3D>>(body)->distance(x, t);
  }

  Point<2> RigidBodyHandle::normal(const Point<2>& x, real t) const noexcept {
    return std::get<std::shared_ptr<AbstractRigidBody2D>>(body)->normal(x, t);
  }

  Point<3> RigidBodyHandle::normal(const Point<3>& x, real t) const noexcept {
    return std::get<std::shared_ptr<AbstractRigidBody3D>>(body)->normal(x, t);
  }

  Point<2> RigidBodyHandle::velocity(const Point<2>& x, real t) const noexcept {
    return std::get<std::shared_ptr<AbstractRigidBody2D>>(body)->velocity(x, t);
  }

  Point<3> RigidBodyHandle::velocity(const Point<3>& x, real t) const noexcept {
    return std::get<std::shared_ptr<AbstractRigidBody3D>>(body)->velocity(x, t);
  }

}  // end of namespace mfem_mgis
