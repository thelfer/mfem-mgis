/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/MeshFacets.hxx
 * \brief  the oriented boundary facets of a mesh and the closest-point search
 * structure used by the mesh-based rigid bodies
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_HXX

#include <algorithm>
#include <array>
#include <limits>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Geometry.hxx"  // Point<2>, Point<3>

namespace mfem_mgis {

  /*!
   * \brief an oriented boundary facet of a two-dimensional mesh
   *
   * The facet is the segment delimited by the corner nodes `p0` and `p1` of a
   * boundary element. When the boundary element is of second order, the facet
   * is the parabolic segment going through the corner nodes and the midside
   * node `pm`: the facet stores all the nodes of the boundary element, as in
   * the isoparametric description of the elastic side. `normal` is the outward
   * unit normal, which follows the orientation of the boundary element of the
   * mesh and can be reversed with the `reverse_normals` flag of the extraction:
   * for a parabolic segment it is the normal at the midside node, which is the
   * normal of the chord `p1 - p0`, the tangent of the segment at the midside
   * node being parallel to the chord. The normal at the closest point of a
   * query point is computed from the segment, see MeshFacetQuery2D. `lower`
   * and `upper` are the bounds of the axis-aligned bounding box of the control
   * points, which drives the pruning of the closest-point search: the segment
   * lies within the convex hull of its control points, hence the bound is
   * exact.
   */
  struct MeshFacet2D {
    //! \brief first corner node of the boundary element
    Point<2> p0;
    //! \brief second corner node of the boundary element
    Point<2> p1;
    //! \brief midside node of the boundary element: the segment is parabolic
    //! when `curved` is true, and the field is read otherwise
    Point<2> pm;
    //! \brief outward unit normal of the segment (at the midside node when the
    //! segment is parabolic)
    Point<2> normal;
    //! \brief lower bound of the axis-aligned bounding box of the control points
    Point<2> lower;
    //! \brief upper bound of the axis-aligned bounding box of the control points
    Point<2> upper;
    //! \brief true when the boundary element is of second order: the facet is
    //! the parabolic segment going through p0, pm and p1
    bool curved = false;
  };  // end of struct MeshFacet2D

  /*!
   * \brief an oriented boundary facet of a three-dimensional mesh
   *
   * The facet is the patch of a boundary element: a triangle when the boundary
   * element is a triangle, delimited by the corner nodes `p[0]`, `p[1]` and
   * `p[2]`, a quadrilateral when the boundary element is a quadrilateral,
   * delimited by the four corner nodes `p[0]` to `p[3]`. The corner nodes are
   * stored in the order of the boundary element of the mesh, hence the patch
   * keeps the orientation of the element. When the boundary element is of
   * second order, the patch goes through all the nodes of the element: the
   * midside nodes `m[k]`, which lie on the edges (p[k], p[k+1]) of the patch
   * (the edge (p[2], p[0]) of a triangle, the edge (p[3], p[0]) of a
   * quadrilateral) and, for a second-order quadrilateral, the interior node
   * `center`. A second-order quadrilateral face is a biquadratic patch: the
   * nine nodes of the patch are the four corner nodes, the four midside nodes
   * and the interior node, as in the tensor-product finite element space of
   * the mesh. `normal` is the outward unit normal, which follows the
   * orientation of the boundary element of the mesh and can be reversed with
   * the `reverse_normals` flag of the extraction; the normal at the closest
   * point of a query point is computed from the patch, see MeshFacetQuery3D.
   * `lower` and `upper` are the bounds of the axis-aligned bounding box of the
   * control points, which drives the pruning of the closest-point search: the
   * patch lies within the convex hull of its control points, hence the bound
   * is exact.
   */
  struct MeshFacet3D {
    //! \brief corner nodes of the boundary element, in its order: p[0] to
    //! p[2] for a triangle, p[0] to p[3] for a quadrilateral
    std::array<Point<3>, 4> p{};
    //! \brief midside nodes of the boundary element, read when `curved` is
    //! true: m[k] lies on the edge (p[k], p[k+1]), the index being taken
    //! modulo the number of corners
    std::array<Point<3>, 4> m{};
    //! \brief interior node of a second-order quadrilateral face, read when
    //! `curved` and `quad` are true
    Point<3> center{};
    //! \brief outward unit normal of the patch (at the patch center for a
    //! second-order face)
    Point<3> normal;
    //! \brief lower bound of the axis-aligned bounding box of the control points
    Point<3> lower;
    //! \brief upper bound of the axis-aligned bounding box of the control points
    Point<3> upper;
    //! \brief true when the boundary element is of second order: the patch
    //! goes through all the nodes of the element
    bool curved = false;
    //! \brief true when the boundary element is a quadrilateral: the patch has
    //! four corner nodes, false when it is a triangle
    bool quad = false;
  };  // end of struct MeshFacet3D

  /*!
   * \brief result of the closest-point query on a two-dimensional facet
   *
   * The query returns the closest point of the facet to a query point, with
   * the local frame of the facet at that point: the outward unit normal, the
   * unit tangent and the curvature. For a flat facet (first-order boundary
   * element) the normal is the constant normal of the facet and the curvature
   * vanishes; for a parabolic segment they vary along the segment. The
   * curvature is positive for a convex body, as in EllipsoidRigidBody3D.
   */
  struct MeshFacetQuery2D {
    //! \brief the closest point of the facet, in the body frame
    Point<2> y{};
    //! \brief true if the closest point lies in the relative interior of the
    //! facet, i.e. if it is not one of its two endpoints
    bool interior = false;
    //! \brief squared distance from the query point to the facet
    real squared_distance = std::numeric_limits<real>::max();
    //! \brief outward unit normal at the closest point, in the body frame
    Point<2> normal{};
    //! \brief unit tangent at the closest point, in the body frame: it follows
    //! the orientation of the boundary element
    Point<2> tangent{};
    //! \brief curvature at the closest point, positive for a convex body
    real curvature = real{};
  };  // end of struct MeshFacetQuery2D

  /*!
   * \brief result of the closest-point query on a three-dimensional facet
   *
   * The query returns the closest point of the patch to a query point, with
   * the local frame of the patch at that point: the outward unit normal and
   * the principal curvatures and directions of the patch, seen as the outer
   * surface of the body. For a flat facet (first-order boundary element) the
   * normal is the constant normal of the facet and the curvatures vanish; for
   * a second-order patch they vary over the patch. The curvatures are positive
   * for a convex body, as in EllipsoidRigidBody3D, and the principal
   * directions are unit vectors spanning the tangent plane.
   */
  struct MeshFacetQuery3D {
    //! \brief the closest point of the patch, in the body frame
    Point<3> y{};
    //! \brief true if the closest point lies in the relative interior of the
    //! patch, i.e. if it is not on one of its edges or corners
    bool interior = false;
    //! \brief squared distance from the query point to the patch
    real squared_distance = std::numeric_limits<real>::max();
    //! \brief outward unit normal at the closest point, in the body frame
    Point<3> normal{};
    //! \brief first principal curvature at the closest point, positive for a
    //! convex body
    real curvature1 = real{};
    //! \brief second principal curvature at the closest point, positive for a
    //! convex body
    real curvature2 = real{};
    //! \brief first principal direction at the closest point, unit vector in
    //! the tangent plane, in the body frame
    Point<3> direction1{};
    //! \brief second principal direction at the closest point, unit vector in
    //! the tangent plane, in the body frame
    Point<3> direction2{};
  };  // end of struct MeshFacetQuery3D

  /*!
   * \brief check that a mesh file can be read
   * \param[in] file_name: name of the mesh file
   * \throws std::runtime_error if the file cannot be opened
   * \note the mesh files are read by MFEM, which aborts the process on a
   * missing file: this check turns the abort into a clean error, registered
   * in the context by the throwing machinery of the rigid body constructors
   * and of the rigid body factory
   */
  MFEM_MGIS_EXPORT void checkMeshFileAvailability(const std::string& file_name);

  /*!
   * \brief extract the oriented boundary facets of a two-dimensional mesh
   * \param[in] mesh: the mesh
   * \param[in] boundary_attributes: identifiers of the boundary elements to
   * extract; the whole boundary is extracted if the list is empty
   * \param[in] reverse_normals: if true, the normal of each facet is reversed
   * \return the extracted facets
   * \throws std::runtime_error if the spatial dimension of the mesh differs
   * from two, if a boundary element is not a segment or if one of the
   * extracted facets is degenerate
   * \note the facets describe the boundary elements isoparametrically: a
   * second-order boundary element gives a parabolic segment going through all
   * its nodes. The second-order geometry is read from the nodal grid function
   * of the mesh, as in the isoparametric machinery of the elastic side: a
   * mesh without nodal grid function yields first-order facets only.
   * \note the normal of a facet follows the orientation of the boundary
   * element of the mesh: for a consistently oriented mesh it points outward,
   * else the `reverse_normals` flag reverses it
   */
  MFEM_MGIS_EXPORT std::vector<MeshFacet2D> extractMeshFacets2D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals);
  /*!
   * \brief extract the oriented boundary facets of a three-dimensional mesh
   * \param[in] mesh: the mesh
   * \param[in] boundary_attributes: identifiers of the boundary elements to
   * extract; the whole boundary is extracted if the list is empty
   * \param[in] reverse_normals: if true, the normal of each facet is reversed
   * \return the extracted facets
   * \throws std::runtime_error if the spatial dimension of the mesh differs
   * from three, if a boundary element is neither a triangle nor a
   * quadrilateral or if one of the extracted facets is degenerate
   * \note the facets describe the boundary elements isoparametrically: a
   * second-order boundary element gives a patch going through all its nodes,
   * a quadrilateral face giving a biquadratic patch. The second-order geometry
   * is read from the nodal grid function of the mesh, as in the isoparametric
   * machinery of the elastic side: a mesh without nodal grid function yields
   * first-order facets only.
   * \note the normal of a facet follows the orientation of the boundary
   * element of the mesh: for a consistently oriented mesh it points outward,
   * else the `reverse_normals` flag reverses it
   */
  MFEM_MGIS_EXPORT std::vector<MeshFacet3D> extractMeshFacets3D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals);

  /*!
   * \brief geometric traits of a mesh facet: centroid, axis-aligned bounding
   * box and exact closest point, used by the `MeshFacetTree` search
   * \tparam Facet: facet type, `MeshFacet2D` or `MeshFacet3D`
   */
  template <typename Facet>
  struct MeshFacetTraits;

  template <>
  struct MeshFacetTraits<MeshFacet2D> {
    //! \brief point type the facets are embedded in
    using point_type = Point<2>;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = 2;
    /*!
     * \brief centroid of the facet
     * \param[in] f: the facet
     * \return the mean of the control points of the facet
     */
    [[nodiscard]] static Point<2> centroid(const MeshFacet2D& f) noexcept {
      if (f.curved) {
        return (f.p0 + f.p1 + f.pm) / 3.0;
      }
      return (f.p0 + f.p1) / 2.0;
    }
    /*!
     * \brief closest point of the facet to a point
     * \param[in] x: the point, in the body frame
     * \param[in] f: the facet
     * \param[out] y: the closest point of the segment to `x`
     * \param[out] interior: true if `y` lies in the relative interior of the
     * segment, i.e. if it is not one of its two endpoints
     * \return the squared distance from `x` to the segment
     * \note the algorithm is exact: for a parabolic segment the stationary
     * points of the squared distance are the roots of a cubic, which are
     * computed in closed form, and the minimum is taken over the roots lying
     * in the segment and its endpoints. The signed distance to the segment is
     * not provided here: the sign is given by the normal of the facet at the
     * closest point, see MeshRigidBody2D::distance
     */
    static real closestPoint(const Point<2>& x,
                             const MeshFacet2D& f,
                             Point<2>& y,
                             bool& interior) noexcept;
    /*!
     * \brief closest point of the facet to a point, with the local frame of
     * the facet at that point
     * \param[in] x: the point, in the body frame
     * \param[in] f: the facet
     * \return the result of the query
     * \note the normal, the tangent and the curvature are those of the
     * segment at the closest point: they are exact, the segment being a
     * polynomial curve. For a flat facet they reduce to the constant normal
     * and the vanishing curvature of the segment
     */
    [[nodiscard]] static MeshFacetQuery2D query(const Point<2>& x,
                                                const MeshFacet2D& f) noexcept;
  };  // end of struct MeshFacetTraits<MeshFacet2D>

  template <>
  struct MeshFacetTraits<MeshFacet3D> {
    //! \brief point type the facets are embedded in
    using point_type = Point<3>;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = 3;
    /*!
     * \brief centroid of the facet
     * \param[in] f: the facet
     * \return the mean of the control points of the facet
     */
    [[nodiscard]] static Point<3> centroid(const MeshFacet3D& f) noexcept {
      const auto nc = f.quad ? 4 : 3;
      auto c = Point<3>{};
      for (auto k = 0; k != nc; ++k) {
        c = c + f.p[k];
      }
      auto n = nc;
      if (f.curved) {
        const auto nm = f.quad ? 4 : 3;
        for (auto k = 0; k != nm; ++k) {
          c = c + f.m[k];
        }
        n += nm;
        if (f.quad) {
          c = c + f.center;
          ++n;
        }
      }
      return c / static_cast<real>(n);
    }
    /*!
     * \brief closest point of the facet to a point
     * \param[in] x: the point, in the body frame
     * \param[in] f: the facet
     * \param[out] y: the closest point of the patch to `x`
     * \param[out] interior: true if `y` lies in the relative interior of the
     * patch, i.e. if it is not on one of its edges or corners
     * \return the squared distance from `x` to the patch
     * \note for a flat facet the algorithm is the closest point on a triangle
     * of section 5.1.5 of the real-time collision rendering literature for a
     * triangular facet and the projection onto the plane of the quadrilateral,
     * clamped onto the quadrilateral and onto its edges, for a quadrilateral
     * facet. For a second-order patch the closest point is the minimum over
     * the stationary points of the squared distance found by a damped Newton
     * issued from the flat-facet solution and from the center of the patch,
     * and the exact minima over the edges and the corners of the patch: the
     * global minimum is returned whenever it lies in the Newton basin of one
     * of the initializations, which holds for the query points arising in the
     * contact computation. The signed distance to the patch is not provided
     * here: the sign is given by the normal of the facet at the closest point,
     * see MeshRigidBody3D::distance
     */
    static real closestPoint(const Point<3>& x,
                             const MeshFacet3D& f,
                             Point<3>& y,
                             bool& interior) noexcept;
    /*!
     * \brief closest point of the facet to a point, with the local frame of
     * the facet at that point
     * \param[in] x: the point, in the body frame
     * \param[in] f: the facet
     * \return the result of the query
     * \note the normal and the principal curvatures and directions are those
     * of the patch at the closest point: the normal is the right-hand rule
     * over the tangent plane and the curvatures are the eigenvalues of the
     * Weingarten map, the second fundamental form being computed from the
     * second derivatives of the patch, which are exact for the supported
     * geometries. For a flat facet they reduce to the constant normal and the
     * vanishing curvatures of the facet
     */
    [[nodiscard]] static MeshFacetQuery3D query(const Point<3>& x,
                                                const MeshFacet3D& f) noexcept;
  };  // end of struct MeshFacetTraits<MeshFacet3D>

  /*!
   * \brief a bounding hierarchy over the facets of a mesh-based rigid body
   *
   * The structure is a KD-tree built over the centroids of the facets: each
   * internal node splits the facets along the axis of the largest spread of
   * the centroids at the median, and each leaf holds a few facets. Every node
   * stores the axis-aligned bounding box of the facets of its subtree. A
   * closest point query visits the child lying on the same side of the
   * splitting plane as the query point first, so that a good estimate of the
   * distance is available early, and a subtree is visited only if its
   * bounding box is closer than the best facet found so far; within a leaf,
   * the axis-aligned bounding box of each facet prunes the exact evaluation.
   * The pruning is exact: the bounding box of a subtree contains all the
   * facets of the subtree, the bounding box of a facet containing the facet,
   * which lies within the convex hull of its control points. The tree is
   * replicated on each process of a parallel computation: the facets are
   * extracted from a sequential mesh, as documented by MeshRigidBody2D and
   * MeshRigidBody3D.
   *
   * \tparam Facet: facet type, `MeshFacet2D` or `MeshFacet3D`
   */
  template <typename Facet>
  struct MeshFacetTree {
    /*!
     * \brief result of a closest point query
     */
    struct Result {
      //! \brief index of the closest facet, -1 if no facet was visited
      int facet = -1;
      //! \brief true if the closest point lies in the relative interior of the
      //! closest facet: the signed distance is then smooth in the neighborhood
      //! of the query point and its Hessian is available, else the surface is
      //! non-smooth and the Hessian is not available
      bool interior = false;
      //! \brief squared distance from the query point to the closest facet,
      //! the maximum representable value if no facet was visited
      real squared_distance = std::numeric_limits<real>::max();
    };
    /*!
     * \brief node of the tree
     * \note a leaf holds the facets whose indices lie in `[first, last)` of
     * the permutation `order`; an internal node holds the splitting axis and
     * coordinate and the indices of its two children. `lower` and `upper` are
     * the bounds of the axis-aligned bounding box of the subtree: they drive
     * the pruning of the search, which is exact because the bounding box of a
     * subtree contains all the facets of the subtree
     */
    struct Node {
      //! \brief first facet of a leaf, -1 for an internal node
      int first = -1;
      //! \brief one past the last facet of a leaf, -1 for an internal node
      int last = -1;
      //! \brief index of the left child, -1 for a leaf
      int left = -1;
      //! \brief index of the right child, -1 for a leaf
      int right = -1;
      //! \brief splitting axis of an internal node
      int axis = 0;
      //! \brief splitting coordinate of an internal node
      real split = 0.0;
      //! \brief lower bound of the bounding box of the subtree
      typename MeshFacetTraits<Facet>::point_type lower{};
      //! \brief upper bound of the bounding box of the subtree
      typename MeshFacetTraits<Facet>::point_type upper{};
    };
    /*!
     * \brief build the tree over the given facets
     * \param[in] facets: the facets
     * \param[in] leaf_size: maximum number of facets per leaf
     * \note the facets are not modified: only the indices are reordered,
     * through the `order` permutation
     */
    void build(const std::vector<Facet>& facets,
               const size_type leaf_size = 8);
    /*!
     * \brief closest facet to a point
     * \param[in] facets: the facets the tree was built over
     * \param[in] x: the query point, in the body frame
     * \return the result of the query
     * \note the query is exact: the pruning only discards facets whose
     * bounding box is at least as far as the best facet found so far. Ties are
     * broken in favour of the first facet visited, hence the result is
     * deterministic for a given tree
     */
    template <typename Point>
    [[nodiscard]] Result closest(const std::vector<Facet>& facets,
                                 const Point& x) const noexcept {
      Result best{};
      if (!this->nodes.empty()) {
        this->search(facets, 0, x, best);
      }
      return best;
    }
    //! \brief nodes of the tree, empty until the first build
    std::vector<Node> nodes;
    //! \brief permutation of the facet indices, grouped by leaf
    std::vector<int> order;

   private:
    /*!
     * \brief recursively build the subtree over `[first, last)` and return the
     * index of its root
     */
    size_type buildNode(const std::vector<Facet>& facets,
                        const size_type first,
                        const size_type last,
                        const size_type leaf_size);
    /*!
     * \brief recursively visit the subtree rooted at the given node, updating
     * the best facet found so far
     */
    template <typename Point>
    void search(const std::vector<Facet>& facets,
                const size_type node,
                const Point& x,
                Result& best) const noexcept;
  };  // end of struct MeshFacetTree

}  // end of namespace mfem_mgis

#include "MFEMMGIS/Constraints/RigidBody/MeshFacets.ixx"

#endif /* LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_HXX */