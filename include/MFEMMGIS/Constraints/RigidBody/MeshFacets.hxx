/*!
 * \file   include/MFEMMGIS/Constraints/RigidBody/MeshFacets.hxx
 * \brief  the oriented boundary facets of a mesh and the closest-point search
 * structure used by the mesh-based rigid bodies
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_HXX
#define LIB_MFEM_MGIS_CONSTRAINTS_RIGIDBODY_MESHFACETS_HXX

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
   * boundary element, or, if this element is of second order, the parabola
   * going through these nodes and the midside node `pm`. `normal` is the
   * outward unit normal, at the midside node for a parabola. It follows the
   * orientation of the boundary element of the mesh and can be reversed with
   * the `reverse_normals` flag of the extraction. `lower` and `upper` are the
   * bounds of an axis-aligned box containing the facet, which drives the
   * pruning of the closest-point search, see `MeshFacetTraits::computeBounds`.
   */
  struct MeshFacet2D {
    //! \brief first corner node of the boundary element
    Point<2> p0;
    //! \brief second corner node of the boundary element
    Point<2> p1;
    //! \brief midside node of the boundary element, only used if `curved` is
    //! true
    Point<2> pm;
    //! \brief outward unit normal of the segment
    Point<2> normal;
    //! \brief lower bound of the axis-aligned bounding box of the segment
    Point<2> lower;
    //! \brief upper bound of the axis-aligned bounding box of the segment
    Point<2> upper;
    //! \brief true if the boundary element is of second order
    bool curved = false;
  };  // end of struct MeshFacet2D

  /*!
   * \brief an oriented boundary facet of a three-dimensional mesh
   *
   * The facet is:
   *
   * - the triangle delimited by the corner nodes `p[0]`, `p[1]` and `p[2]` of a
   *   boundary element of first order. A quadrilateral element of first order
   *   is split into the two triangles (p0, p1, p2) and (p0, p2, p3), which keep
   *   the orientation of the element;
   * - the image of a boundary element of second order, which goes through all
   *   the nodes of the element: its corners `p[k]`, the midside nodes `m[k]` of
   *   the edges (p[k], p[k+1]), and the node `center` of a quadrilateral.
   *
   * `normal` is the outward unit normal, at the center of the element for a
   * curved facet. It follows the orientation of the boundary element of the
   * mesh and can be reversed with the `reverse_normals` flag of the extraction.
   * `lower` and `upper` are the bounds of an axis-aligned box containing the
   * facet, which drives the pruning of the closest-point search, see
   * `MeshFacetTraits::computeBounds`.
   */
  struct MeshFacet3D {
    //! \brief corner nodes of the facet. The last one is only used if `quad` is
    //! true
    std::array<Point<3>, 4> p{};
    //! \brief midside nodes of the boundary element, only used if `curved` is
    //! true: m[k] belongs to the edge (p[k], p[k+1]), the index being taken
    //! modulo the number of corners
    std::array<Point<3>, 4> m{};
    //! \brief interior node, only used if `quad` is true
    Point<3> center{};
    //! \brief outward unit normal of the facet
    Point<3> normal;
    //! \brief lower bound of the axis-aligned bounding box of the facet
    Point<3> lower;
    //! \brief upper bound of the axis-aligned bounding box of the facet
    Point<3> upper;
    //! \brief true if the boundary element is of second order
    bool curved = false;
    //! \brief true if the boundary element is a quadrilateral of second order
    bool quad = false;
  };  // end of struct MeshFacet3D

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
   * from two, if the mesh is a parallel mesh, if a boundary element is not a
   * segment of first or second order or if one of the extracted facets is
   * degenerate
   * \note the geometry is the one of the nodes of the mesh, if any
   * \note the boundary elements lying inside the mesh, such as the interface
   * between two materials, are not extracted if the list of identifiers is
   * empty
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
   * from three, if the mesh is a parallel mesh, if a boundary element is
   * neither a triangle nor a quadrilateral of first or second order or if one
   * of the extracted facets is degenerate
   * \note the geometry is the one of the nodes of the mesh, if any
   * \note the boundary elements lying inside the mesh, such as the interface
   * between two materials, are not extracted if the list of identifiers is
   * empty
   * \note a quadrilateral boundary element of first order is split into two
   * triangles which keep the orientation of the element. The normal of a facet
   * follows the orientation of the boundary element of the mesh: for a
   * consistently oriented mesh it points outward, else the `reverse_normals`
   * flag reverses it
   */
  MFEM_MGIS_EXPORT std::vector<MeshFacet3D> extractMeshFacets3D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals);

  /*!
   * \brief closest point of a facet to a point
   * \tparam N: spatial dimension
   */
  template <size_type N>
  struct MeshFacetProjection {
    //! \brief closest point
    Point<N> point{};
    //! \brief reference coordinates of the closest point, see `MeshFacetTraits`
    std::array<real, N - 1> coordinates{};
    //! \brief squared distance to the facet
    real squared_distance = std::numeric_limits<real>::max();
    //! \brief feature of the facet the closest point belongs to: 0 for the
    //! interior, 1 + k for the corner k, 1 + `max_corners` + k for the edge k,
    //! which joins the corners k and k + 1 (3D)
    int feature = 0;
    //! \brief true if the closest point lies in the relative interior of the
    //! facet, up to a small tolerance in favour of the edges and of the corners
    bool interior = false;
  };

  /*!
   * \brief geometry of a facet at a point given by its reference coordinates
   * \tparam N: spatial dimension
   */
  template <size_type N>
  struct MeshFacetGeometry {
    //! \brief position
    Point<N> point{};
    //! \brief derivatives of the position with respect to the reference
    //! coordinates
    std::array<Point<N>, N - 1> tangents{};
    //! \brief second derivatives of the position: (0, 0) in 2D, (0, 0), (0, 1)
    //! and (1, 1) in 3D
    std::array<Point<N>, (N * (N - 1)) / 2> second_derivatives{};
  };

  /*!
   * \brief interpolation functions of the nodes of a facet, and their gradients
   * with respect to the reference coordinates
   * \tparam N: spatial dimension
   */
  template <size_type N>
  struct MeshFacetShapeFunctions {
    //! \brief maximum number of nodes of a facet
    static constexpr size_type max_nodes = (N == 2) ? 3 : 9;
    //! \brief number of nodes of the facet
    int size = 0;
    //! \brief values of the functions
    std::array<real, max_nodes> values{};
    //! \brief derivatives with respect to the reference coordinates
    std::array<std::array<real, N - 1>, max_nodes> gradients{};
  };

  /*!
   * \brief geometric operations on a mesh facet, used by `MeshFacetTree`
   *
   * A point of a facet is given by its reference coordinates: the parameter in
   * [0, 1] of a segment, whose midside node is at 1/2, the coordinates (r, s)
   * in the triangle r >= 0, s >= 0, r + s <= 1, or in the unit square.
   *
   * \tparam Facet: facet type, `MeshFacet2D` or `MeshFacet3D`
   */
  template <typename Facet>
  struct MeshFacetTraits;

  //! \brief operations on a segment or on a parabola, see `MeshFacetTraits`
  template <>
  struct MFEM_MGIS_EXPORT MeshFacetTraits<MeshFacet2D> {
    //! \brief point type the facets are embedded in
    using point_type = Point<2>;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = 2;
    //! \brief maximum number of corners of a facet
    static constexpr size_type max_corners = 2;
    //! \brief maximum number of edges of a facet: a segment has none, two
    //! neighbouring segments being joined by a corner
    static constexpr size_type max_edges = 0;
    //! \brief number of corners of a facet
    static int getNumberOfCorners(const MeshFacet2D&) noexcept { return 2; }
    //! \brief corner of a facet
    static const Point<2>& getCorner(const MeshFacet2D& f,
                                     const int k) noexcept {
      return (k == 0) ? f.p0 : f.p1;
    }
    //! \brief mean of the corners of the facet
    static Point<2> centroid(const MeshFacet2D& f) noexcept {
      return (f.p0 + f.p1) / 2.0;
    }
    //! \brief compute the bounding box of the facet
    static void computeBounds(MeshFacet2D& f) noexcept;
    //! \brief closest point of the facet to the point `x`, in the body frame
    static MeshFacetProjection<2> project(const Point<2>& x,
                                          const MeshFacet2D& f) noexcept;
    //! \brief interpolation functions
    static MeshFacetShapeFunctions<2> computeShapeFunctions(
        const MeshFacet2D& f, const std::array<real, 1>& c) noexcept;
    //! \brief position and its derivatives
    static MeshFacetGeometry<2> computeGeometry(
        const MeshFacet2D& f, const std::array<real, 1>& c) noexcept;
    //! \brief outward unit normal, on the side of the normal at the center: a
    //! facet shall not turn by more than 90 degrees from its center
    static Point<2> computeNormal(const MeshFacet2D& f,
                                  const std::array<real, 1>& c) noexcept;
    //! \brief reference coordinates of a corner
    static std::array<real, 1> getCornerCoordinates(const MeshFacet2D&,
                                                    const int k) noexcept {
      return {static_cast<real>(k)};
    }
    //! \brief 1 if the outward normal is on the right of the segment (p0, p1),
    //! -1 otherwise
    static int getOrientation(const MeshFacet2D& f) noexcept;
  };  // end of struct MeshFacetTraits<MeshFacet2D>

  //! \brief operations on a triangle or on a curved facet, see
  //! `MeshFacetTraits`
  template <>
  struct MFEM_MGIS_EXPORT MeshFacetTraits<MeshFacet3D> {
    //! \brief point type the facets are embedded in
    using point_type = Point<3>;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = 3;
    //! \brief maximum number of corners of a facet
    static constexpr size_type max_corners = 4;
    //! \brief maximum number of edges of a facet
    static constexpr size_type max_edges = 4;
    //! \brief number of corners of a facet, which is also its number of edges
    static int getNumberOfCorners(const MeshFacet3D& f) noexcept {
      return f.quad ? 4 : 3;
    }
    //! \brief corner of a facet
    static const Point<3>& getCorner(const MeshFacet3D& f,
                                     const int k) noexcept {
      return f.p[k];
    }
    //! \brief mean of the corners of the facet
    static Point<3> centroid(const MeshFacet3D& f) noexcept {
      if (f.quad) {
        return (f.p[0] + f.p[1] + f.p[2] + f.p[3]) / 4.0;
      }
      return (f.p[0] + f.p[1] + f.p[2]) / 3.0;
    }
    //! \brief compute the bounding box of the facet
    static void computeBounds(MeshFacet3D& f) noexcept;
    /*!
     * \brief closest point of the facet to the point `x`, in the body frame
     * \note the closest point of a curved facet is the closest of:
     *
     * - the closest points of its edges, which are parabolas and are treated
     *   exactly;
     * - a local minimum of the distance in its interior, computed by a Newton
     *   algorithm initialized by the closest point of a grid.
     *
     * This minimum may not be the global one if the facet has several of them
     * at nearly the same distance, i.e. if the distance to the facet is greater
     * than its radius of curvature. It may also be missed, in favour of the
     * closest point of the edges, if the facet is strongly sheared, i.e. if two
     * edges make an angle lower than about 20 degrees.
     */
    static MeshFacetProjection<3> project(const Point<3>& x,
                                          const MeshFacet3D& f) noexcept;
    //! \brief interpolation functions
    static MeshFacetShapeFunctions<3> computeShapeFunctions(
        const MeshFacet3D& f, const std::array<real, 2>& c) noexcept;
    //! \brief position and its derivatives
    static MeshFacetGeometry<3> computeGeometry(
        const MeshFacet3D& f, const std::array<real, 2>& c) noexcept;
    //! \brief outward unit normal, on the side of the normal at the center: a
    //! facet shall not turn by more than 90 degrees from its center
    static Point<3> computeNormal(const MeshFacet3D& f,
                                  const std::array<real, 2>& c) noexcept;
    //! \brief reference coordinates of a corner
    static std::array<real, 2> getCornerCoordinates(const MeshFacet3D& f,
                                                    const int k) noexcept;
    //! \brief reference coordinates of the point of parameter `t` of an edge,
    //! which goes from 0 at the corner k to 1 at the corner k + 1
    static std::array<real, 2> getEdgeCoordinates(const MeshFacet3D& f,
                                                  const int k,
                                                  const real t) noexcept;
    //! \brief inverse of `getEdgeCoordinates`
    static real getEdgeParameter(const MeshFacet3D& f,
                                 const int k,
                                 const std::array<real, 2>& c) noexcept;
    //! \brief angle of the facet at a corner
    static real getCornerAngle(const MeshFacet3D& f, const int k) noexcept;
    //! \brief 1 if the corners turn counter-clockwise around the outward
    //! normal, -1 otherwise
    static int getOrientation(const MeshFacet3D& f) noexcept;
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
   * facets of the subtree. The tree is replicated on each process of a
   * parallel computation: the facets are extracted from a sequential mesh, as
   * documented by MeshRigidBody2D and MeshRigidBody3D.
   *
   * The sign of the distance can not be given by the normal of the closest
   * facet if the closest point is a corner or an edge: the facets sharing it
   * are all at the same distance and their normals may disagree on the side the
   * point lies on, e.g. if the angle between two of them is greater than 90
   * degrees. The sign is thus given by a pseudo-normal, the sum of the normals
   * at the closest point of the facets sharing the corner or the edge, weighted
   * at the corners in 3D by the angle of the facet, which always gives the sign
   * of the distance to a closed surface (J. A. Baerentzen and H. Aanaes, Signed
   * distance computation using the angle weighted pseudonormal, IEEE TVCG 11
   * (3), 2005).
   *
   * The surface may be open, e.g. if only the face of a tool which is in
   * contact is extracted. A point whose closest point lies on the free border
   * of the surface is beside the surface, and its distance is positive, unless
   * it is behind it along the normal, see `isBehindBorder`.
   *
   * \tparam Facet: facet type, `MeshFacet2D` or `MeshFacet3D`
   */
  template <typename Facet>
  struct MeshFacetTree {
    //! \brief point type the facets are embedded in
    using point_type = typename MeshFacetTraits<Facet>::point_type;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = MeshFacetTraits<Facet>::dimension;
    //! \brief maximum number of corners of a facet
    static constexpr size_type max_corners =
        MeshFacetTraits<Facet>::max_corners;
    //! \brief maximum number of edges of a facet
    static constexpr size_type max_edges = MeshFacetTraits<Facet>::max_edges;
    /*!
     * \brief result of a closest point query
     */
    struct Result {
      //! \brief index of the closest facet, -1 if no facet was visited
      int facet = -1;
      //! \brief closest point of this facet, in the body frame
      MeshFacetProjection<dimension> projection;
      //! \brief signed distance, positive outside the body
      real signed_distance = std::numeric_limits<real>::quiet_NaN();
      //! \brief unit normal, in the body frame: gradient of the signed
      //! distance, or interpolation of the averaged normals at the nodes of the
      //! facet if the surface is smoothed
      point_type normal{};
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
      point_type lower{};
      //! \brief upper bound of the bounding box of the subtree
      point_type upper{};
    };
    //! \brief edge of a facet
    struct Edge {
      //! \brief index of the facet
      int facet = -1;
      //! \brief index of the edge in the facet
      int edge = -1;
    };
    /*!
     * \brief build the tree over the given facets
     * \param[in] facets: the facets
     * \param[in] smoothing_angle: angle, in radians, between two neighbouring
     * facets under which their common edge is not an edge of the body, but an
     * artefact of the discretization of a smooth surface. The normal is then
     * continuous: it is interpolated between the averaged normals at the nodes
     * of the facet. The surface is not smoothed if this angle vanishes
     * \param[in] leaf_size: maximum number of facets per leaf
     * \throws std::runtime_error if two facets sharing a corner (2D) or an edge
     * (3D) do not have the same orientation
     * \note two facets are neighbours if their corners have exactly the same
     * coordinates, which is ensured by the extraction
     * \note the facets are not modified: only the indices are reordered,
     * through the `order` permutation
     */
    void build(const std::vector<Facet>& facets,
               const real smoothing_angle = 0,
               const size_type leaf_size = 8);
    /*!
     * \brief derivative of the normal with respect to the position, i.e. the
     * Hessian of the signed distance if the surface is not smoothed
     * \param[in] facets: the facets the tree was built over
     * \param[in] x: the query point, in the body frame
     * \param[in] r: result of the query
     * \param[out] h: symmetric part of the derivative, in the body frame. It
     * vanishes if the facet is flat and if the surface is not smoothed
     * \return false if the derivative is not defined: the closest point is on
     * an edge or on a corner, or `x` is beyond a center of curvature of the
     * facet
     */
    template <typename Point, typename Matrix>
    [[nodiscard]] bool computeNormalDerivative(const std::vector<Facet>& facets,
                                               const Point& x,
                                               const Result& r,
                                               Matrix& h) const noexcept;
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
      this->orient(facets, x, best);
      return best;
    }
    //! \brief nodes of the tree, empty until the first build
    std::vector<Node> nodes;
    //! \brief permutation of the facet indices, grouped by leaf
    std::vector<int> order;
    //! \brief next edge around each edge of each facet: the edges of the facets
    //! sharing an edge form a cycle. An edge which is its own neighbour belongs
    //! to the free border of the surface (3D)
    std::vector<std::array<Edge, max_edges>> neighbours;
    //! \brief pseudo-normals of the corners of each facet, null on the free
    //! border of the surface
    std::vector<std::array<point_type, max_corners>> pseudo_normals;
    //! \brief same as `pseudo_normals`, without exception for the free border
    std::vector<std::array<point_type, max_corners>> averaged_normals;
    //! \brief averaged normals at the nodes of each facet, empty if the surface
    //! is not smoothed
    std::vector<
        std::array<point_type, MeshFacetShapeFunctions<dimension>::max_nodes>>
        nodal_normals;
    //! \brief states if the features of each facet, see
    //! `MeshFacetProjection::feature`, are edges or corners of the body. Empty
    //! if the surface is not smoothed
    std::vector<std::array<bool, 1 + max_corners + max_edges>> sharp_features;

   private:
    //! \brief index of the corners of each facet
    using CornersIndices = std::vector<std::array<int, max_corners>>;
    //! \brief number the corners of the facets and find their neighbours
    CornersIndices computeAdjacency(const std::vector<Facet>& facets);
    //! \brief compute the pseudo-normals of the corners
    void computePseudoNormals(const std::vector<Facet>& facets,
                              const CornersIndices& corners);
    //! \brief compute the averaged normals at the nodes of the facets
    void computeNodalNormals(const std::vector<Facet>& facets,
                             const CornersIndices& corners,
                             const real smoothing_angle);
    /*!
     * \brief state if a point, whose closest point belongs to the free border
     * of the surface, is behind the surface rather than beside it
     *
     * The first case is the one of the points of a plane of symmetry which
     * limits the surface: they are behind the surface along the normal, which
     * is only known up to the angle between two neighbouring facets, or to its
     * variation over a curved facet. This angle is mostly required by a concave
     * surface. If the surface is convex, the closest point of these points
     * generally belongs to its interior, but the tangent of an interpolated
     * facet is not exact at its ends. The angle vanishes for a plane surface,
     * such as the lower face of a punch.
     * \note an edge of a first-order mesh whose angle is lower than about 60
     * degrees cannot be distinguished from the edges of a coarse mesh of a
     * smooth surface. If it is concave and belongs to a facet of the free
     * border, a point beside this border may be seen as being behind it: the
     * neighbouring faces of the body should also be selected.
     */
    bool isBehindBorder(const std::vector<Facet>& facets,
                        const point_type& x,
                        const Result& r) const noexcept;
    //! \brief pseudo-normal at the closest point, null if it belongs to the
    //! free border of the surface
    point_type computePseudoNormal(
        const std::vector<Facet>& facets,
        const int facet,
        const MeshFacetProjection<dimension>& p) const noexcept;
    /*!
     * \brief compute the signed distance and the normal of the result of a query
     */
    template <typename Point>
    void orient(const std::vector<Facet>& facets,
                const Point& x,
                Result& best) const noexcept;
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