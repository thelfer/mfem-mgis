/*!
 * \file   src/Constraints/RigidBody/RigidBodyFactory.cxx
 * \brief  This file implements the `RigidBodyFactory` class
 * \author Thomas Helfer
 * \date   19/12/2026
 */

#include <tuple>

#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx"

namespace mfem_mgis {

  AbstractRigidBodyGenerator::~AbstractRigidBodyGenerator() noexcept = default;

  RigidBodyFactory& RigidBodyFactory::get() noexcept {
    static RigidBodyFactory f;
    return f;
  }

  RigidBodyFactory::RigidBodyFactory() noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    this->add(ctx, "Line",
              make_unique<RigidBodyGenerator<LineRigidBody2D>>(ctx) | or_die) |
        or_die;
    this->add(
        ctx, "Circle",
        make_unique<RigidBodyGenerator<CircleRigidBody2D>>(ctx) | or_die) |
        or_die;
    this->add(
        ctx, "Ellipse",
        make_unique<RigidBodyGenerator<EllipseRigidBody2D>>(ctx) | or_die) |
        or_die;
    this->add(ctx, "Plane",
              make_unique<RigidBodyGenerator<PlaneRigidBody3D>>(ctx) | or_die) |
        or_die;
    this->add(
        ctx, "Sphere",
        make_unique<RigidBodyGenerator<SphereRigidBody3D>>(ctx) | or_die) |
        or_die;
    this->add(
        ctx, "Ellipsoid",
        make_unique<RigidBodyGenerator<EllipsoidRigidBody3D>>(ctx) | or_die) |
        or_die;
  }  // end of RigidBodyFactory::RigidBodyFactory

  bool RigidBodyFactory::add(
      Context& ctx,
      std::string_view n,
      std::unique_ptr<AbstractRigidBodyGenerator> g) noexcept {
    if (g.get() == nullptr) {
      return ctx.registerErrorMessage("invalid generator");
    }
    if (this->generators.contains(n)) {
      return ctx.registerErrorMessage("a rigid body named '" + std::string{n} +
                                      "' has already been declared");
    }
    this->generators.insert({std::string{n}, std::move(g)});
    return true;
  }  // end of add

  std::optional<RigidBodyHandle> RigidBodyFactory::generate(
      Context& ctx,
      std::string_view n,
      const Parameters& params) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      std::ignore = ctx.registerErrorMessage("no rigid body named '" +
                                             std::string{n} + "' declared");
      return {};
    }
    auto handle = pg->second->operator()(ctx, params);
    if (isInvalid(handle)) {
      return {};
    }
    return handle;
  }  // end of generate

  RigidBodyFactory::~RigidBodyFactory() = default;

}  // end of namespace mfem_mgis
