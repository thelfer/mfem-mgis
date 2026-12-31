/*!
 * \file   src/Constraints/RigidBody/RigidBodyHandle.cxx
 * \brief  implementation of RigidBodyHandle
 * \author Thomas Helfer
 * \date   18/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <limits>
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

  // when the handle wraps a body of the other family, the overload cannot be
  // dispatched: std::get would throw std::bad_variant_access out of a noexcept
  // function, terminating the program (M7 audit finding). Neutral values are
  // returned instead: an infinite distance (the point is infinitely far from
  // the outer surface), a null normal (which the consumers of this method
  // detect) and a null velocity (the body material point does not move)
  real RigidBodyHandle::distance(const Point<2>& x, real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody2D>>(&body)) {
      return (*b)->distance(x, t);
    }
    return std::numeric_limits<real>::infinity();
  }

  real RigidBodyHandle::distance(const Point<3>& x, real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody3D>>(&body)) {
      return (*b)->distance(x, t);
    }
    return std::numeric_limits<real>::infinity();
  }

  Point<2> RigidBodyHandle::normal(const Point<2>& x, real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody2D>>(&body)) {
      return (*b)->normal(x, t);
    }
    return Point<2>{};
  }

  Point<3> RigidBodyHandle::normal(const Point<3>& x, real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody3D>>(&body)) {
      return (*b)->normal(x, t);
    }
    return Point<3>{};
  }

  std::optional<tfel::math::tmatrix<2, 2, real>>
  RigidBodyHandle::distanceHessian(const Point<2>& x, real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody2D>>(&body)) {
      return (*b)->distanceHessian(x, t);
    }
    return std::nullopt;
  }

  std::optional<tfel::math::tmatrix<3, 3, real>>
  RigidBodyHandle::distanceHessian(const Point<3>& x, real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody3D>>(&body)) {
      return (*b)->distanceHessian(x, t);
    }
    return std::nullopt;
  }

  Point<2> RigidBodyHandle::velocity(const Point<2>& x,
                                     real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody2D>>(&body)) {
      return (*b)->velocity(x, t);
    }
    return Point<2>{};
  }

  Point<3> RigidBodyHandle::velocity(const Point<3>& x,
                                     real t) const noexcept {
    if (const auto* const b =
            std::get_if<std::shared_ptr<AbstractRigidBody3D>>(&body)) {
      return (*b)->velocity(x, t);
    }
    return Point<3>{};
  }

}  // end of namespace mfem_mgis
