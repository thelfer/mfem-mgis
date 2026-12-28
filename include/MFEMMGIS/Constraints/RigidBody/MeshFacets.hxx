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
   * The facet is the segment delimited by the two corner nodes `p0` and `p1`
   * of a boundary element; `normal` is the outward unit normal, which follows
   * the orientation of the boundary element of the mesh and can be reversed
   * with the `reverse_normals` flag of the extraction. `lower` and `upper`
   * are the bounds of the axis-aligned bounding box of the segment, which
   * drives the pruning of the closest-point search.
   */
  struct MeshFacet2D {
    //! \brief first corner node of the boundary element
    Point<2> p0;
    //! \brief second corner node of the boundary element
    Point<2> p1;
    //! \brief outward unit normal of the segment
    Point<2> normal;
    //! \brief lower bound of the axis-aligned bounding box of the segment
    Point<2> lower;
    //! \brief upper bound of the axis-aligned bounding box of the segment
    Point<2> upper;
  };  // end of struct MeshFacet2D

  /*!
   * \brief an oriented boundary facet of a three-dimensional mesh
   *
   * The facet is the triangle delimited by the three corner nodes `p0`, `p1`
   * and `p2` of a boundary element; a quadrilateral boundary element is
   * split into the two triangles (p0, p1, p2) and (p0, p2, p3), which keep
   * the orientation of the element. `normal` is the outward unit normal,
   * which follows the orientation of the boundary element of the mesh and can
   * be reversed with the `reverse_normals` flag of the extraction. `lower`
   * and `upper` are the bounds of the axis-aligned bounding box of the
   * triangle, which drives the pruning of the closest-point search.
   */
  struct MeshFacet3D {
    //! \brief first corner node of the boundary element
    Point<3> p0;
    //! \brief second corner node of the boundary element
    Point<3> p1;
    //! \brief third corner node of the boundary element
    Point<3> p2;
    //! \brief outward unit normal of the triangle
    Point<3> normal;
    //! \brief lower bound of the axis-aligned bounding box of the triangle
    Point<3> lower;
    //! \brief upper bound of the axis-aligned bounding box of the triangle
    Point<3> upper;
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
   * segment or if one of the extracted facets is degenerate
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
   * neither a triangle nor a quadrilateral or if one of the extracted facets is
   * degenerate
   * \note the boundary elements lying inside the mesh, such as the interface
   * between two materials, are not extracted if the list of identifiers is
   * empty
   * \note a quadrilateral boundary element is split into two triangles which
   * keep the orientation of the element. The normal of a facet follows the
   * orientation of the boundary element of the mesh: for a consistently
   * oriented mesh it points outward, else the `reverse_normals` flag reverses
   * it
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

  //! \brief geometric traits of a segment, see `MeshFacetTraits`
  template <>
  struct MeshFacetTraits<MeshFacet2D> {
    //! \brief point type the facets are embedded in
    using point_type = Point<2>;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = 2;
    //! \brief number of features of a facet: the interior (index 0), then the
    //! two endpoints `p0` and `p1`
    static constexpr size_type number_of_features = 3;
    /*!
     * \brief gradients of the interpolation functions of the corners, which are
     * linear on the facet
     */
    [[nodiscard]] static std::array<Point<2>, 2> gradients(
        const MeshFacet2D& f) noexcept {
      const Point<2> d = f.p1 - f.p0;
      const Point<2> g = d / (d | d);
      return {Point<2>(-g), g};
    }
    /*!
     * \brief centroid of the facet
     * \param[in] f: the facet
     * \return the centroid of the segment
     */
    [[nodiscard]] static Point<2> centroid(const MeshFacet2D& f) noexcept {
      return (f.p0 + f.p1) / 2.0;
    }
    /*!
     * \brief closest point of the facet to a point
     * \param[in] x: the point, in the body frame
     * \param[in] f: the facet
     * \param[out] y: the closest point of the segment to `x`
     * \param[out] interior: true if `y` lies in the relative interior of the
     * segment, i.e. if it is not one of its two endpoints
     * \param[out] feature: feature of the facet `y` belongs to, see
     * `number_of_features`
     * \return the squared distance from `x` to the segment
     * \note the signed distance to the segment is not provided here: the sign
     * is given by the pseudo-normal of the feature the closest point belongs
     * to, see MeshFacetTree::Result
     */
    static real closestPoint(const Point<2>& x,
                             const MeshFacet2D& f,
                             Point<2>& y,
                             bool& interior,
                             int& feature) noexcept {
      const Point<2> d = f.p1 - f.p0;
      const auto l2 = d | d;
      if (!(l2 > 0.0)) {
        // degenerate segment: ruled out at the extraction, defensive guard
        y = f.p0;
        interior = false;
        feature = 1;
        return (x - y) | (x - y);
      }
      // the extraction rejects degenerate facets, hence the projection
      // parameter is computed on a non-vanishing segment
      auto s = ((x - f.p0) | d) / l2;
      feature = (s <= 0.0) ? 1 : ((s >= 1.0) ? 2 : 0);
      s = std::clamp(s, 0.0, 1.0);
      y = f.p0 + s * d;
      // the closest point lies in the relative interior of the segment when
      // the projection parameter is neither 0 nor 1, up to a small relative
      // tolerance which biases the edge classification towards the quasi-Newton
      // fallback, the safe direction
      constexpr const auto tol = real(1e-10);
      interior = (s > tol) && (s < 1.0 - tol);
      return (x - y) | (x - y);
    }
  };  // end of struct MeshFacetTraits<MeshFacet2D>

  //! \brief geometric traits of a triangle, see `MeshFacetTraits`
  template <>
  struct MeshFacetTraits<MeshFacet3D> {
    //! \brief point type the facets are embedded in
    using point_type = Point<3>;
    //! \brief spatial dimension the facets are embedded in
    static constexpr size_type dimension = 3;
    //! \brief number of features of a facet: the interior (index 0), then the
    //! corners `p0`, `p1` and `p2`, then the edges `p0p1`, `p0p2` and `p1p2`
    static constexpr size_type number_of_features = 7;
    /*!
     * \brief gradients of the interpolation functions of the corners, which are
     * linear on the facet
     */
    [[nodiscard]] static std::array<Point<3>, 3> gradients(
        const MeshFacet3D& f) noexcept {
      const Point<3> e1 = f.p1 - f.p0;
      const Point<3> e2 = f.p2 - f.p0;
      const Point<3> n = cross_product(e1, e2);
      const auto n2 = n | n;
      const Point<3> g1 = cross_product(e2, n) / n2;
      const Point<3> g2 = cross_product(n, e1) / n2;
      return {Point<3>(-g1 - g2), g1, g2};
    }
    /*!
     * \brief centroid of the facet
     * \param[in] f: the facet
     * \return the centroid of the triangle
     */
    [[nodiscard]] static Point<3> centroid(const MeshFacet3D& f) noexcept {
      return (f.p0 + f.p1 + f.p2) / 3.0;
    }
    /*!
     * \brief closest point of the facet to a point
     * \param[in] x: the point, in the body frame
     * \param[in] f: the facet
     * \param[out] y: the closest point of the triangle to `x`
     * \param[out] interior: true if `y` lies in the relative interior of the
     * triangle, i.e. if it is not one of its three edges or corners
     * \param[out] feature: feature of the facet `y` belongs to, see
     * `number_of_features`
     * \return the squared distance from `x` to the triangle
     * \note the algorithm is the closest point on a triangle of section 5.1.5
     * of the real-time collision rendering literature: the point is projected
     * onto the plane of the triangle and the projection is clamped onto the
     * Voronoi regions of the corners and of the edges. The signed distance to
     * the triangle is not provided here: the sign is given by the
     * pseudo-normal of the feature the closest point belongs to, see
     * MeshFacetTree::Result
     */
    static real closestPoint(const Point<3>& x,
                             const MeshFacet3D& f,
                             Point<3>& y,
                             bool& interior,
                             int& feature) noexcept {
      const Point<3> ab = f.p1 - f.p0;
      const Point<3> ac = f.p2 - f.p0;
      const Point<3> ap = x - f.p0;
      const auto d1 = ab | ap;
      const auto d2 = ac | ap;
      // region of the corner p0: both projections onto the edges fall outside
      if ((d1 <= 0.0) && (d2 <= 0.0)) {
        y = f.p0;
        interior = false;
        feature = 1;
        return (x - y) | (x - y);
      }
      const Point<3> bp = x - f.p1;
      const auto d3 = ab | bp;
      const auto d4 = ac | bp;
      // region of the corner p1
      if ((d3 >= 0.0) && (d4 <= d3)) {
        y = f.p1;
        interior = false;
        feature = 2;
        return (x - y) | (x - y);
      }
      const Point<3> cp = x - f.p2;
      const auto d5 = ab | cp;
      const auto d6 = ac | cp;
      // region of the corner p2
      if ((d6 >= 0.0) && (d5 <= d6)) {
        y = f.p2;
        interior = false;
        feature = 3;
        return (x - y) | (x - y);
      }
      const auto vc = d1 * d4 - d3 * d2;
      // region of the edge p0p1
      if ((vc <= 0.0) && (d1 >= 0.0) && (d3 <= 0.0)) {
        const auto v = d1 / (d1 - d3);
        y = f.p0 + v * ab;
        interior = false;
        feature = 4;
        return (x - y) | (x - y);
      }
      const auto vb = d5 * d2 - d1 * d6;
      // region of the edge p0p2
      if ((vb <= 0.0) && (d2 >= 0.0) && (d6 <= 0.0)) {
        const auto w = d2 / (d2 - d6);
        y = f.p0 + w * ac;
        interior = false;
        feature = 5;
        return (x - y) | (x - y);
      }
      const auto va = d3 * d6 - d5 * d4;
      // region of the edge p1p2
      if ((va <= 0.0) && ((d4 - d3) >= 0.0) && ((d5 - d6) >= 0.0)) {
        const auto w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        y = f.p1 + w * (f.p2 - f.p1);
        interior = false;
        feature = 6;
        return (x - y) | (x - y);
      }
      // region of the interior of the triangle: the projection falls inside
      // the triangle, its barycentric coordinates read (1 - v - w, v, w)
      const auto denominator = va + vb + vc;
      if (!(denominator > 0.0)) {
        // degenerate triangle: ruled out at the extraction, defensive guard
        y = f.p0;
        interior = false;
        feature = 1;
        return (x - y) | (x - y);
      }
      const auto inv = 1.0 / denominator;
      const auto v = vb * inv;
      const auto w = vc * inv;
      y = f.p0 + v * ab + w * ac;
      feature = 0;
      // the closest point lies in the relative interior of the triangle when
      // the three barycentric coordinates are strictly positive, up to a small
      // relative tolerance which biases the edge classification towards the
      // quasi-Newton fallback, the safe direction
      constexpr const auto tol = real(1e-10);
      interior = (v > tol) && (w > tol) && (1.0 - v - w > tol);
      return (x - y) | (x - y);
    }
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
   * degrees. The tree associates a pseudo-normal with each corner and each
   * edge, the sum of the normals of the facets sharing it, weighted in 3D by
   * the angle of the facet at the corner, which always gives the sign of the
   * distance to a closed surface (J. A. Baerentzen and H. Aanaes, Signed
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
    /*!
     * \brief result of a closest point query
     */
    struct Result {
      //! \brief index of the closest facet, -1 if no facet was visited
      int facet = -1;
      //! \brief true if the closest point lies in the relative interior of the
      //! closest facet: the signed distance is then affine in the neighborhood
      //! of the query point and its Hessian vanishes, else the surface is
      //! non-smooth and the Hessian is not available
      bool interior = false;
      //! \brief squared distance from the query point to the closest facet,
      //! the maximum representable value if no facet was visited
      real squared_distance = std::numeric_limits<real>::max();
      //! \brief closest point, in the body frame
      typename MeshFacetTraits<Facet>::point_type closest_point{};
      //! \brief feature of the closest facet the closest point belongs to
      int feature = 0;
      //! \brief signed distance, positive outside the body
      real signed_distance = std::numeric_limits<real>::quiet_NaN();
      //! \brief unit normal, in the body frame: gradient of the signed distance,
      //! or interpolation of the normals at the corners of the facet if the
      //! surface is smoothed
      typename MeshFacetTraits<Facet>::point_type normal{};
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
     * \param[in] smoothing_angle: angle, in radians, between two neighbouring
     * facets under which their common edge is not an edge of the body, but an
     * artefact of the discretization of a smooth surface. The normal is then
     * continuous: it is interpolated between the averaged normals at the
     * corners of the facet. The surface is not smoothed if this angle vanishes
     * \param[in] leaf_size: maximum number of facets per leaf
     * \throws std::runtime_error if two facets sharing a corner (2D) or an edge
     * (3D) do not have the same orientation
     * \note the facets are not modified: only the indices are reordered,
     * through the `order` permutation
     */
    void build(const std::vector<Facet>& facets,
               const real smoothing_angle = 0,
               const size_type leaf_size = 8);
    /*!
     * \brief derivative of the interpolated normal with respect to the position
     * \param[in] facets: the facets the tree was built over
     * \param[in] r: result of a query, whose closest point is in the interior
     * of a facet
     * \param[out] h: symmetric part of the derivative, in the body frame. It
     * vanishes if the surface is not smoothed
     */
    template <typename Matrix>
    void computeNormalDerivative(const std::vector<Facet>& facets,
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
    //! \brief pseudo-normals of the features of each facet, null on the free
    //! border of the surface
    std::vector<std::array<typename MeshFacetTraits<Facet>::point_type,
                           MeshFacetTraits<Facet>::number_of_features>>
        pseudo_normals;
    //! \brief averages of the normals of the facets sharing each corner, which
    //! are also defined on the free border of the surface
    std::vector<std::array<typename MeshFacetTraits<Facet>::point_type,
                           MeshFacetTraits<Facet>::dimension>>
        averaged_normals;
    //! \brief averaged normals at the corners of each facet, empty if the
    //! surface is not smoothed
    std::vector<std::array<typename MeshFacetTraits<Facet>::point_type,
                           MeshFacetTraits<Facet>::dimension>>
        corner_normals;
    //! \brief states if the features of each facet are edges or corners of the
    //! body, empty if the surface is not smoothed
    std::vector<std::array<bool, MeshFacetTraits<Facet>::number_of_features>>
        sharp_features;

   private:
    /*!
     * \brief compute the averaged normals at the corners of the facets
     */
    void computeCornerNormals(const std::vector<Facet>& facets,
                              const real smoothing_angle);
    /*!
     * \brief compute the pseudo-normals of the corners and of the edges
     */
    void computePseudoNormals(const std::vector<Facet>& facets);
    /*!
     * \brief state if a point, whose closest point belongs to the free border
     * of the surface, is behind the surface rather than beside it
     *
     * The first case is the one of the points of a plane of symmetry which
     * limits the surface: they are behind the surface along the normal, which
     * is only known up to the angle between two neighbouring facets. This angle
     * is mostly required by a concave surface: the closest point of these
     * points generally belongs to the interior of the surface if it is convex.
     * It vanishes for a plane surface, such as the lower face of a punch.
     * \note an edge of a first-order mesh whose angle is lower than about 60
     * degrees cannot be distinguished from the edges of a coarse mesh of a
     * smooth surface. If it is concave and belongs to a facet of the free
     * border, a point beside this border may be seen as being behind it: the
     * neighbouring faces of the body should also be selected.
     */
    template <typename Point>
    bool isBehindBorder(const std::vector<Facet>& facets,
                        const Point& x,
                        const Result& r) const noexcept;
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