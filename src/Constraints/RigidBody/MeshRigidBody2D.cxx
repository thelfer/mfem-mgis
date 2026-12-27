/*!
 * \file   src/Constraints/RigidBody/MeshRigidBody2D.cxx
 * \brief  implementation of MeshRigidBody2D
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <limits>
#include <string>
#include <utility>
#include <vector>
#include "MGIS/InvalidResult.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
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

  static MeshRigidBody2D::Arguments mesh2D_arguments(attributes::MayThrow,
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
            .add<Parameters>("Motion", "rigid-body motion of the body");
    validator.validate(ctx, params) | or_raise;
    MeshRigidBody2D::Arguments args{};
    const auto& file = get<std::string>(may_throw, params, "MeshFileName");
    // the mesh file is read by MFEM, which aborts on a missing file: the
    // file is checked first, so that a clean error is registered instead
    checkMeshFileAvailability(file);
    mfem::Mesh mesh(file.c_str(), 0, 1);
    const auto reverse_normals =
        get_if<bool>(may_throw, params, "ReverseNormals", false);
    args.facets = extractMeshFacets2D(
        mesh, readBoundaryAttributes(may_throw, params), reverse_normals);
    if (contains(params, "Motion")) {
      args.motion =
          RigidBodyMotion2D(ctx, get<Parameters>(may_throw, params, "Motion"));
    }
    return args;
  }  // end of mesh2D_arguments

  MeshRigidBody2D::MeshRigidBody2D(Arguments args)
      : facets(std::move(args.facets)), motion(std::move(args.motion)) {
    if (this->facets.empty()) {
      raise(
          "MeshRigidBody2D::MeshRigidBody2D: the rigid body shall be built "
          "from at least one boundary facet");
    }
    this->facet_tree.build(this->facets);
  }

  MeshRigidBody2D::MeshRigidBody2D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals,
      std::optional<RigidBodyMotion2D> m)
      : MeshRigidBody2D(Arguments{
            .facets =
                extractMeshFacets2D(mesh, boundary_attributes, reverse_normals),
            .motion = std::move(m)}) {}

  MeshRigidBody2D::MeshRigidBody2D(Context& ctx, const Parameters& params)
      : MeshRigidBody2D(mesh2D_arguments(may_throw, ctx, params)) {}

  real MeshRigidBody2D::distance(const Point<2>& x,
                                 const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto res = this->facet_tree.closest(this->facets, x_l);
    if (res.facet < 0) {
      // the body is built from at least one facet, hence this branch is
      // defensive only
      return std::numeric_limits<real>::quiet_NaN();
    }
    const auto d = std::sqrt(res.squared_distance);
    // the sign is given by the normal of the facet at the closest point: the
    // distance is positive as long as x lies on the outward side of the facet
    auto y = Point<2>{};
    auto interior = false;
    std::ignore = MeshFacetTraits<MeshFacet2D>::closestPoint(
        x_l, this->facets[res.facet], y, interior);
    const auto dot = (x_l - y) | this->facets[res.facet].normal;
    return dot >= 0.0 ? d : -d;
  }

  Point<2> MeshRigidBody2D::normal(const Point<2>& x,
                                   const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto res = this->facet_tree.closest(this->facets, x_l);
    if (res.facet < 0) {
      // defensive branch, see distance
      return Point<2>{};
    }
    // the normal of the facet at the closest point, in the body frame, then
    // in the global frame
    const Point<2> n = this->facets[res.facet].normal;
    if (isValid(motion)) {
      return motion->orientation(t) * n;
    }
    return n;
  }

  std::optional<tfel::math::tmatrix<2, 2, real>>
  MeshRigidBody2D::distanceHessian(const Point<2>& x,
                                   const real t) const noexcept {
    const Point<2> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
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
    // is affine in the neighborhood of x, hence its Hessian vanishes and the
    // consistent linearization of the contact constraint is exact. The rigid
    // body motion maps the body frame to the global frame by a rotation, which
    // leaves the vanishing Hessian unchanged
    return tfel::math::tmatrix<2, 2, real>::zero();
  }

  Point<2> MeshRigidBody2D::velocity(const Point<2>& x,
                                     const real t) const noexcept {
    if (isValid(motion)) {
      return motion->velocity(x, t);
    }
    return tfel::math::makeTVector2D(0.0, 0.0);
  }

  bool MeshRigidBody2D::hasMotion() const noexcept { return isValid(motion); }

  bool MeshRigidBody2D::addMotion(Context&,
                                  const RigidBodyMotion2D& m) noexcept {
    this->motion = m;
    ++this->motion_version;
    return true;
  }

}  // end of namespace mfem_mgis