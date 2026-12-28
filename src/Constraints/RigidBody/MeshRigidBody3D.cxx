/*!
 * \file   src/Constraints/RigidBody/MeshRigidBody3D.cxx
 * \brief  implementation of MeshRigidBody3D
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <numbers>
#include <string>
#include <utility>
#include <vector>
#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief read the boundary attributes from the parameters of the body
     * \param[in] may_throw: dummy attribute to indicate that this function
     * may throw an exception
     * \param[in] params: parameters of the body
     * \return the identifiers of the boundary elements to extract, empty if
     * the whole boundary must be extracted
     * \throws std::runtime_error if the BoundaryAttributes parameter is
     * invalid
     */
    std::vector<size_type> readBoundaryAttributes(attributes::MayThrow,
                                                  const Parameters& params) {
      std::vector<size_type> boundary_attributes;
      if (contains(params, "BoundaryAttributes")) {
        const auto& p = get(may_throw, params, "BoundaryAttributes");
        if (is<std::vector<Parameter>>(p)) {
          for (const auto& e : get<std::vector<Parameter>>(may_throw, p)) {
            boundary_attributes.push_back(get<size_type>(may_throw, e));
          }
        } else {
          boundary_attributes.push_back(get<size_type>(may_throw, p));
        }
      }
      return boundary_attributes;
    }

  }  // namespace

  static MeshRigidBody3D::Arguments mesh3D_arguments(attributes::MayThrow,
                                                     Context& ctx,
                                                     const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<std::string>(
                "MeshFileName",
                "mesh file whose boundary facets delimit the outer surface of "
                "the rigid body",
                {.required = true})
            .add<std::vector<Parameter>, size_type>(
                "BoundaryAttributes",
                "identifiers of the boundary elements to extract, as a list "
                "of integers or as a single integer; the whole boundary is "
                "extracted if the key is missing")
            .add<bool>("ReverseNormals",
                       "reverse the orientation of the normals of the facets")
            .add<real>("SmoothingAngle",
                       "angle, in degrees, between two neighbouring facets "
                       "under which the normal is interpolated")
            .add<Parameters>("Motion", "rigid-body motion of the body");
    validator.validate(ctx, params) | or_raise;
    MeshRigidBody3D::Arguments args{};
    const auto& file = get<std::string>(may_throw, params, "MeshFileName");
    // the mesh file is read by MFEM, which aborts on a missing file: the
    // file is checked first, so that a clean error is registered instead
    checkMeshFileAvailability(file);
    mfem::Mesh mesh(file.c_str(), 0, 1);
    const auto reverse_normals =
        get_if<bool>(may_throw, params, "ReverseNormals", false);
    args.facets = extractMeshFacets3D(
        mesh, readBoundaryAttributes(may_throw, params), reverse_normals);
    args.smoothing_angle =
        get_if<real>(may_throw, params, "SmoothingAngle", 0.0) *
        std::numbers::pi_v<real> / 180;
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion3D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of mesh3D_arguments

  MeshRigidBody3D::MeshRigidBody3D(Arguments args)
      : facets(std::move(args.facets)), motion(std::move(args.motion)) {
    if (this->facets.empty()) {
      raise(
          "MeshRigidBody3D::MeshRigidBody3D: the rigid body shall be built "
          "from at least one boundary facet");
    }
    if (!((args.smoothing_angle >= 0) &&
          (args.smoothing_angle < std::numbers::pi_v<real> / 2))) {
      raise(
          "MeshRigidBody3D::MeshRigidBody3D: the smoothing angle must be "
          "positive and lower than 90 degrees");
    }
    this->facet_tree.build(this->facets, args.smoothing_angle);
  }

  MeshRigidBody3D::MeshRigidBody3D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals,
      std::optional<RigidBodyMotion3D> m,
      const real smoothing_angle)
      : MeshRigidBody3D(Arguments{
            .facets =
                extractMeshFacets3D(mesh, boundary_attributes, reverse_normals),
            .motion = std::move(m),
            .smoothing_angle = smoothing_angle}) {}

  MeshRigidBody3D::MeshRigidBody3D(Context& ctx, const Parameters& params)
      : MeshRigidBody3D(mesh3D_arguments(may_throw, ctx, params)) {}

  real MeshRigidBody3D::distance(const Point<3>& x,
                                 const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    // NaN if no facet is found, i.e. if x is not finite
    return this->facet_tree.closest(this->facets, x_l).signed_distance;
  }

  Point<3> MeshRigidBody3D::normal(const Point<3>& x,
                                   const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    // gradient of the signed distance in the body frame, then in the global
    // frame. It is the normal of the facet if the closest point lies in its
    // interior
    const Point<3> n =
        this->facet_tree.closest(this->facets, x_l).normal;
    if (isValid(motion)) {
      return motion->orientation(t) * n;
    }
    return n;
  }

  std::optional<tfel::math::tmatrix<3, 3, real>>
  MeshRigidBody3D::distanceHessian(const Point<3>& x,
                                   const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto res = this->facet_tree.closest(this->facets, x_l);
    if (!res.interior) {
      // the closest point lies on an edge or on a corner of the facet: the
      // surface is genuinely non-smooth there, the normal jumps from one facet
      // to the next and the Hessian of the signed distance is not available:
      // the linearization of the contact constraint falls back on the
      // deformed-position normal, quasi-Newton
      return std::nullopt;
    }
    // the closest point lies in the interior of the facet: the signed distance
    // is affine in the neighborhood of x and its Hessian vanishes. If the surface
    // is smoothed, the derivative of the interpolated normal is returned
    auto h = tfel::math::tmatrix<3, 3, real>{};
    this->facet_tree.computeNormalDerivative(this->facets, res, h);
    if (isValid(motion)) {
      const auto O = motion->orientation(t);
      return O * h * transpose(O);
    }
    return h;
  }

  Point<3> MeshRigidBody3D::velocity(const Point<3>& x,
                                     const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector3D(0.0, 0.0, 0.0);
  }

  bool MeshRigidBody3D::hasMotion() const noexcept { return isValid(motion); }

  bool MeshRigidBody3D::addMotion(Context&,
                                  const RigidBodyMotion3D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis