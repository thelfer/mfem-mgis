/*!
 * \file   src/Constraints/RigidBody/RigidBodyFactory.cxx
 * \brief  This file implements the `RigidBodyFactory` class
 * \author Thomas Helfer
 * \date   19/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <optional>
#include <string>
#include <tuple>

#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx"

namespace mfem_mgis {

  AbstractRigidBodyGenerator::~AbstractRigidBodyGenerator() noexcept = default;

  namespace {

    /*!
     * \brief generator of the mesh-based rigid bodies
     *
     * The spatial dimension of the body is read from the mesh file: the
     * two-dimensional or the three-dimensional class is built accordingly.
     * The mesh file is read once here to select the family and once again by
     * the parameters constructor of the body: the mesh files of the rigid
     * bodies are small surface meshes, hence the cost is negligible at the
     * construction of the body.
     */
    struct MeshRigidBodyGenerator : AbstractRigidBodyGenerator {
      [[nodiscard]] std::optional<RigidBodyHandle> operator()(
          Context& ctx, const Parameters& params) noexcept override {
        try {
          const auto& file = get<std::string>(may_throw, params, "MeshFileName");
          // the mesh file is read by MFEM, which aborts on a missing file:
          // the file is checked first, so that a clean error is registered
          // instead
          checkMeshFileAvailability(file);
          const mfem::Mesh mesh(file.c_str(), 0, 1);
          if (mesh.SpaceDimension() == 2) {
            auto body = make_unique<MeshRigidBody2D>(ctx, params);
            if (isInvalid(body)) {
              return {};
            }
            return RigidBodyHandle(std::move(body));
          }
          if (mesh.SpaceDimension() == 3) {
            auto body = make_unique<MeshRigidBody3D>(ctx, params);
            if (isInvalid(body)) {
              return {};
            }
            return RigidBodyHandle(std::move(body));
          }
          raise("the spatial dimension of the mesh file '" + file + "' is " +
                std::to_string(mesh.SpaceDimension()) +
                ": the mesh-based rigid bodies are two- or three-dimensional");
        } catch (...) {
          std::ignore = registerExceptionInErrorBacktrace(ctx);
          return {};
        }
      }  // end of operator()
      //! \brief destructor
      ~MeshRigidBodyGenerator() noexcept override;
    };  // end of struct MeshRigidBodyGenerator

    MeshRigidBodyGenerator::~MeshRigidBodyGenerator() noexcept = default;

  }  // namespace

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
    this->add(ctx, "Mesh", make_unique<MeshRigidBodyGenerator>(ctx) | or_die) |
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
