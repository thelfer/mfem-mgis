/*!
 * \file   src/Constraints/RigidBody/MeshRigidBody3D.cxx
 * \brief  implementation of MeshRigidBody3D
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <limits>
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
    this->facet_tree.build(this->facets);
  }

  MeshRigidBody3D::MeshRigidBody3D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals,
      std::optional<RigidBodyMotion3D> m)
      : MeshRigidBody3D(Arguments{
            .facets =
                extractMeshFacets3D(mesh, boundary_attributes, reverse_normals),
            .motion = std::move(m)}) {}

  MeshRigidBody3D::MeshRigidBody3D(Context& ctx, const Parameters& params)
      : MeshRigidBody3D(mesh3D_arguments(may_throw, ctx, params)) {}

  real MeshRigidBody3D::distance(const Point<3>& x,
                                 const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto res = this->facet_tree.closest(this->facets, x_l);
    if (res.facet < 0) {
      // the body is built from at least one facet, hence this branch is
      // defensive only
      return std::numeric_limits<real>::quiet_NaN();
    }
    const auto q =
        MeshFacetTraits<MeshFacet3D>::query(x_l, this->facets[res.facet]);
    const auto d = std::sqrt(q.squared_distance);
    // the sign is given by the normal of the facet at the closest point: the
    // distance is positive as long as x lies on the outward side of the facet
    const auto dot = (x_l - q.y) | q.normal;
    return dot >= 0.0 ? d : -d;
  }

  Point<3> MeshRigidBody3D::normal(const Point<3>& x,
                                   const real t) const noexcept {
    const Point<3> x_l = isValid(motion) ? motion->toLocal(x, t) : x;
    const auto res = this->facet_tree.closest(this->facets, x_l);
    if (res.facet < 0) {
      // defensive branch, see distance
      return Point<3>{};
    }
    // the normal of the facet at the closest point, in the body frame, then
    // in the global frame: for a second-order patch it varies over the patch
    const Point<3> n =
        MeshFacetTraits<MeshFacet3D>::query(x_l, this->facets[res.facet]).normal;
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
    const auto q =
        MeshFacetTraits<MeshFacet3D>::query(x_l, this->facets[res.facet]);
    // the signed distance, as in distance
    const auto d0 = std::sqrt(q.squared_distance);
    const auto d = ((x_l - q.y) | q.normal) >= 0.0 ? d0 : -d0;
    // the Hessian of the signed distance is the shape operator of the
    // parallel surface at distance d: sum_i kappa_i / (1 + d kappa_i)
    // dir_i ⊗ dir_i, the kappa_i and the dir_i being the principal curvatures
    // and directions of the patch at the closest point, computed from the
    // fundamental forms of the patch. For a flat facet the curvatures vanish
    // and the Hessian vanishes, the signed distance being affine in the
    // neighborhood of x, as in the mesh-based rigid bodies of issue #587; for
    // a second-order patch the curvatures are analytic and the linearization
    // stays exact. The empty optional is returned past the evolute of the
    // patch, i.e. when 1 + d kappa_i vanishes, as in EllipsoidRigidBody3D
    const auto den1 = 1.0 + d * q.curvature1;
    const auto den2 = 1.0 + d * q.curvature2;
    if (!((den1 > 0.0) && (den2 > 0.0))) {
      return std::nullopt;
    }
    const auto phi1 = q.curvature1 / den1;
    const auto phi2 = q.curvature2 / den2;
    auto h = tfel::math::tmatrix<3, 3, real>{};
    for (auto i = 0; i != 3; ++i) {
      for (auto j = 0; j != 3; ++j) {
        h(i, j) = phi1 * q.direction1[i] * q.direction1[j] +
                  phi2 * q.direction2[i] * q.direction2[j];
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