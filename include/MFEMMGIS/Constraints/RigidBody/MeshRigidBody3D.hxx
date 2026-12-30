/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx
 * \brief  a three-dimensional rigid body built from the boundary of a mesh
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHRIGIDBODY3D_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHRIGIDBODY3D_HXX

#include <optional>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshFacets.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"

namespace mfem_mgis {

  /*!
   * \brief a rigid body whose outer surface is the boundary of a mesh
   *
   * The body wraps the boundary facets of a three-dimensional `mfem::Mesh`: the
   * boundary elements selected with the `boundary_attributes` identifiers, or
   * the whole boundary if the list is empty. An element of first order gives a
   * triangle, or two triangles for a quadrilateral, an element of second order
   * gives a curved facet, see MeshFacet3D. The facets are extracted once, at
   * the construction of the body, so that the body outlives the mesh and can be
   * given to several constraints.
   *
   * The signed distance of a global point `x` is the signed minimum distance
   * from `x` to the facets, evaluated in the body frame: the point is
   * mapped to the body frame with `motion->toLocal(x, t)` when the body
   * carries a rigid-body motion, as in GeneralRigidBody3D. The distance
   * is positive if `x` lies outside the body, or beside the surface if this one
   * is open. If the closest point is an edge or a corner, the sign is given by
   * the normals of all the facets sharing it, see MeshFacetTree.
   *
   * By default, the outward unit normal is the one of the closest facet at the
   * closest point: it jumps at the edges and at the corners. The Hessian of the
   * signed distance is its derivative, which vanishes within a flat facet. It
   * is not available at the edges and at the corners, nor beyond a center of
   * curvature of a facet, where an empty optional is returned, see
   * AbstractRigidBody3D::distanceHessian. If a smoothing angle is given, the
   * normal is interpolated between the averaged normals at the nodes of the
   * facets, except at the true edges of the body, and the Hessian is the
   * derivative of this normal.
   *
   * The orientation of the facets follows the orientation of the boundary
   * elements of the mesh: for a consistently oriented mesh the normals point
   * outward. The `reverse_normals` flag reverses them. The body is given to
   * RigidBodyUnilateralContact with a known outward normal, as the analytic
   * bodies, since its normal is fixed by the facet orientation.
   *
   * \note in parallel computations the body must be the same on all the
   * processes: it is built from a sequential mesh, either the mesh file read
   * by the parameters constructor or the mesh provided to the constructor
   * below. A parallel mesh shall not be provided: its boundary elements are
   * distributed over the processes, hence the body would differ from one
   * process to the next.
   * \see MeshRigidBody2D, MeshFacets
   */
  struct MFEM_MGIS_EXPORT MeshRigidBody3D : public AbstractRigidBody3D {
    /*!
     * \brief named arguments of the body
     * \note the fields mirror the constructor parameters; they allow the body
     * to be built with designated initializers
     */
    struct Arguments {
      //! \brief the oriented boundary facets of the body, in the body frame
      std::vector<MeshFacet3D> facets;
      //! \brief the rigid body motion; \c std::nullopt for a fixed body
      std::optional<RigidBodyMotion3D> motion;
      //! \brief angle, in radians, between two neighbouring facets under which
      //! the normal is interpolated, see MeshFacetTree::build
      real smoothing_angle = 0;
    };
    /*!
     * \brief constructor from named arguments
     * \param[in] args: the named arguments
     * \warning an exception is thrown if no facet is provided
     */
    explicit MeshRigidBody3D(Arguments args);
    /*!
     * \brief constructor from a mesh
     * \param[in] mesh: the mesh whose boundary facets delimit the outer
     * surface of the body
     * \param[in] boundary_attributes: identifiers of the boundary elements to
     * extract; the whole boundary is extracted if the list is empty
     * \param[in] reverse_normals: if true, the normal of each facet is
     * reversed
     * \param[in] motion: the rigid body motion; \c std::nullopt for a fixed
     * body
     * \param[in] smoothing_angle: angle, in radians, between two neighbouring
     * facets under which the normal is interpolated, see MeshFacetTree::build
     * \warning an exception is thrown if the spatial dimension of the mesh
     * differs from three, if no facet can be extracted or if one of the
     * extracted facets is degenerate
     */
    MeshRigidBody3D(const mfem::Mesh& mesh,
                    const std::vector<size_type>& boundary_attributes = {},
                    const bool reverse_normals = false,
                    std::optional<RigidBodyMotion3D> motion = std::nullopt,
                    const real smoothing_angle = 0);
    /*!
     * \brief constructor from parameters
     * \param[in, out] ctx: execution context
     * \param[in] params: parameters of the body; the required key is
     * `MeshFileName`, the name of the mesh file whose boundary facets delimit
     * the outer surface of the body. The accepted keys are:
     * - `BoundaryAttributes` (optional): identifiers of the boundary elements
     * to extract, as a list of integers or as a single integer; the whole
     * boundary is extracted if the key is missing;
     * - `ReverseNormals` (optional, boolean): if true, the normal of each
     * facet is reversed;
     * - `SmoothingAngle` (optional): angle, in degrees, between two
     * neighbouring facets under which their common edge is considered as an
     * artefact of the discretization of a smooth surface. The normal is then
     * interpolated between the averaged normals at the nodes. No smoothing by
     * default. It is required by the concave parts of a curved tool described
     * by a mesh of first order: the nodes are attracted by the corners of the
     * facets, where a piecewise constant normal does not allow the equilibrium;
     * - `Motion` (optional): parameters of the rigid body motion, see
     * RigidBodyMotion3D.
     * \warning an exception is thrown if a parameter is invalid, if the mesh
     * file cannot be read, if the spatial dimension of the mesh differs from
     * three or if no facet can be extracted
     * \note the mesh file is read on each process of a parallel computation:
     * the body is replicated, see the class documentation
     */
    MeshRigidBody3D(Context& ctx, const Parameters& params);
    //! \brief signed distance from `x` to the outer surface at time `t`
    real distance(const Point<3>& x, const real t) const noexcept override;
    //! \brief outward unit normal of the outer surface at time `t`
    Point<3> normal(const Point<3>& x, const real t) const noexcept override;
    /*!
     * \brief Hessian of the signed distance to the outer surface at time `t`
     * \note this is the derivative of the normal, which vanishes within a flat
     * facet if the surface is not smoothed: the consistent linearization of the
     * contact constraint is exact for the contacts lying in the interior of a
     * facet. An empty optional is returned at the edges and at the corners,
     * where the surface is genuinely non-smooth, see
     * AbstractRigidBody3D::distanceHessian
     */
    std::optional<tfel::math::tmatrix<3, 3, real>> distanceHessian(
        const Point<3>& x, const real t) const noexcept override;
    //! \brief velocity of the body material point at the contact at time `t`
    Point<3> velocity(const Point<3>& x, const real t) const noexcept override;
    //! \brief reports whether the body carries a rigid-body motion
    bool hasMotion() const noexcept override;
    //! \brief set the rigid body motion
    bool addMotion(Context& ctx,
                   const RigidBodyMotion3D& motion) noexcept override;
    //! \brief the oriented boundary facets of the body, in the body frame
    std::vector<MeshFacet3D> facets;
    //! \brief the rigid body motion, if the body is moving
    std::optional<RigidBodyMotion3D> motion;
    //! \brief the closest point search structure over the facets
    MeshFacetTree<MeshFacet3D> facet_tree;
  };  // end of struct MeshRigidBody3D

}  // end of namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHRIGIDBODY3D_HXX */