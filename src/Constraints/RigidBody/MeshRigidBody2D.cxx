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
    const auto q =
        MeshFacetTraits<MeshFacet2D>::query(x_l, this->facets[res.facet]);
    const auto d = std::sqrt(q.squared_distance);
    // the sign is given by the normal of the facet at the closest point: the
    // distance is positive as long as x lies on the outward side of the facet
    const auto dot = (x_l - q.y) | q.normal;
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
    // in the global frame: for a parabolic segment it varies along the facet
    const Point<2> n =
        MeshFacetTraits<MeshFacet2D>::query(x_l, this->facets[res.facet]).normal;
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
      // the closest point lies on an endpoint of the facet: the surface is
      // genuinely non-smooth there, the normal jumps from one facet to the
      // next and the Hessian of the signed distance is not available: the
      // linearization of the contact constraint falls back on the
      // deformed-position normal, quasi-Newton
      return std::nullopt;
    }
    const auto q =
        MeshFacetTraits<MeshFacet2D>::query(x_l, this->facets[res.facet]);
    // the signed distance, as in distance
    const auto d0 = std::sqrt(q.squared_distance);
    const auto d = ((x_l - q.y) | q.normal) >= 0.0 ? d0 : -d0;
    // the Hessian of the signed distance is the shape operator of the
    // parallel surface at distance d: kappa / (1 + d kappa) tau ⊗ tau, kappa
    // and tau being the curvature and the unit tangent of the segment at the
    // closest point. For a flat segment the curvature vanishes and the
    // Hessian vanishes, the signed distance being affine in the neighborhood
    // of x, as in the mesh-based rigid bodies of issue #587; for a parabolic
    // segment the curvature is analytic and the linearization stays exact.
    // The empty optional is returned past the evolute of the segment, i.e.
    // when 1 + d kappa vanishes, as in EllipsoidRigidBody3D
    const auto den = 1.0 + d * q.curvature;
    if (!(den > 0.0)) {
      return std::nullopt;
    }
    const auto phi = q.curvature / den;
    auto h = tfel::math::tmatrix<2, 2, real>{};
    for (auto i = 0; i != 2; ++i) {
      for (auto j = 0; j != 2; ++j) {
        h(i, j) = phi * q.tangent[i] * q.tangent[j];
      }
    }
    // the rigid body motion maps the body frame to the global frame by a
    // rotation: the Hessian in the global frame reads O h O^T
    if (isValid(motion)) {
      const auto O = motion->orientation(t);
      return O * h * transpose(O);
    }
    return h;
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