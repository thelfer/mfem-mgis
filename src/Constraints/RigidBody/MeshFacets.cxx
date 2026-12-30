/*!
 * \file   src/Constraints/RigidBody/MeshFacets.cxx
 * \brief  implementation of the extraction of the boundary facets of a mesh
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <numbers>
#include <string>
#include <vector>
#include "mfem/fem/gridfunc.hpp"
#include "mfem/mesh/mesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/pmesh.hpp"
#endif
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshFacets.hxx"

namespace mfem_mgis {

  void checkMeshFileAvailability(const std::string& file_name) {
    auto stream = std::ifstream(file_name.c_str());
    if (!stream.good()) {
      raise("the mesh file '" + file_name + "' cannot be read");
    }
  }  // end of checkMeshFileAvailability

  namespace {

    /*!
     * \brief check that a boundary element is selected by the attribute list
     * \param[in] attribute: attribute of the boundary element
     * \param[in] boundary_attributes: identifiers of the boundary elements to
     * extract; the whole boundary is selected if the list is empty
     * \return true if the boundary element must be extracted
     */
    bool isSelected(const int attribute,
                    const std::vector<size_type>& boundary_attributes) {
      return boundary_attributes.empty() ||
             (std::find(boundary_attributes.begin(), boundary_attributes.end(),
                        attribute) != boundary_attributes.end());
    }

    /*!
     * \brief check that the facets can be extracted from the mesh
     * \param[in] f: name of the calling function
     * \param[in] mesh: finite element mesh
     * \param[in] boundary_attributes: identifiers of the boundary elements
     */
    void checkMesh(const std::string& f,
                   const mfem::Mesh& mesh,
                   const std::vector<size_type>& boundary_attributes) {
#ifdef MFEM_USE_MPI
      if (dynamic_cast<const mfem::ParMesh*>(&mesh) != nullptr) {
        raise(f +
              ": the mesh is a parallel mesh, each process would only see its "
              "own part of the surface of the body. A sequential mesh is "
              "required");
      }
#endif
      for (const auto a : boundary_attributes) {
        auto found = false;
        for (int i = 0; (i != mesh.GetNBE()) && (!found); ++i) {
          found = mesh.GetBdrAttribute(i) == a;
        }
        if (!found) {
          raise(f + ": no boundary element has the identifier " +
                std::to_string(a));
        }
      }
    }  // end of checkMesh

    //! \brief nodes of a boundary element
    struct BoundaryElementNodes {
      //! \brief corners, then midside nodes of the edges, then interior node. A
      //! linear element only has corners
      std::array<std::array<real, 3>, 9> positions{};
      //! \brief true if the element is of second order
      bool curved = false;
    };

    /*!
     * \brief nodes of the boundary elements
     *
     * If the mesh has nodes (curved or moved mesh), they define the geometry
     * and the vertices are not up to date: `mfem::Mesh::MoveNodes` and
     * `mfem::Mesh::Transform` only modify the nodes.
     *
     * The nodal function of the mesh may be discontinuous (periodic mesh), use
     * the Bernstein basis, etc. The number of its degrees of freedom, their
     * order and their meaning depend on this choice: the positions are thus
     * given by the transformation of the element.
     */
    struct NodesExtractor {
      NodesExtractor(const std::string& f, const mfem::Mesh& m)
          : caller(f), mesh(m) {}
      /*!
       * \brief nodes of a boundary element
       * \param[in] i: index of the boundary element
       */
      BoundaryElementNodes operator()(const int i) {
        const auto dim = this->mesh.SpaceDimension();
        const auto geometry = this->mesh.GetBdrElementGeometry(i);
        auto r = BoundaryElementNodes{};
        this->mesh.GetBdrElementVertices(i, this->vertices);
        const auto* const nodes = this->mesh.GetNodes();
        if (nodes == nullptr) {
          for (int k = 0; k != this->vertices.Size(); ++k) {
            const auto* const v = this->mesh.GetVertex(this->vertices[k]);
            std::copy(v, v + dim, r.positions[k].begin());
          }
          return r;
        }
        this->mesh.GetBdrElementTransformation(i, &(this->transformation));
        const auto order = this->transformation.GetFE()->GetOrder();
        const auto is_nurbs = dynamic_cast<const mfem::NURBSFECollection*>(
                                  nodes->FESpace()->FEColl()) != nullptr;
        if ((order > 2) || (is_nurbs)) {
          raise(this->caller + ": the boundary element " + std::to_string(i) +
                " is " +
                (is_nurbs ? std::string{"a NURBS"}
                          : "of order " + std::to_string(order)) +
                ": only the elements of first and second order are supported");
        }
        r.curved = order == 2;
        this->transformation.Transform(getReferenceNodes(geometry, r.curved),
                                       this->points);
        for (int k = 0; k != this->points.Width(); ++k) {
          for (int d = 0; d != dim; ++d) {
            r.positions[k][d] = this->points(d, k);
          }
        }
        // two elements sharing a vertex may give slightly different positions:
        // the first one is used by both, so that the facets are exactly joined.
        // A vertex of a periodic mesh has several positions
        const auto distance = [dim](const auto& a, const auto& b) {
          auto d2 = real{};
          for (int d = 0; d != dim; ++d) {
            d2 += (a[d] - b[d]) * (a[d] - b[d]);
          }
          return std::sqrt(d2);
        };
        const auto size = distance(r.positions[0], r.positions[1]);
        for (int k = 0; k != this->vertices.Size(); ++k) {
          auto& x = r.positions[k];
          auto& known_positions = this->positions[this->vertices[k]];
          const auto p = std::find_if(
              known_positions.begin(), known_positions.end(),
              [&](const auto& y) { return distance(x, y) < 1e-8 * size; });
          if (p != known_positions.end()) {
            x = *p;
          } else {
            known_positions.push_back(x);
          }
        }
        return r;
      }

     private:
      /*!
       * \brief nodes of the reference elements, in the order of
       * `BoundaryElementNodes`
       */
      static const mfem::IntegrationRule& getReferenceNodes(
          const mfem::Geometry::Type geometry, const bool curved) {
        if (!curved) {
          return *(mfem::Geometries.GetVertices(geometry));
        }
        const auto build = [](const std::vector<std::array<real, 2>>& nodes) {
          auto rule = mfem::IntegrationRule(static_cast<int>(nodes.size()));
          for (int k = 0; k != rule.Size(); ++k) {
            rule.IntPoint(k).Set2(nodes[k][0], nodes[k][1]);
          }
          return rule;
        };
        static const auto segment = build({{0, 0}, {1, 0}, {0.5, 0}});
        static const auto triangle =
            build({{0, 0}, {1, 0}, {0, 1}, {0.5, 0}, {0.5, 0.5}, {0, 0.5}});
        static const auto square = build({{0, 0},
                                          {1, 0},
                                          {1, 1},
                                          {0, 1},
                                          {0.5, 0},
                                          {1, 0.5},
                                          {0.5, 1},
                                          {0, 0.5},
                                          {0.5, 0.5}});
        if (geometry == mfem::Geometry::SEGMENT) {
          return segment;
        }
        return geometry == mfem::Geometry::TRIANGLE ? triangle : square;
      }
      const std::string caller;
      const mfem::Mesh& mesh;
      mfem::Array<int> vertices;
      mfem::IsoparametricTransformation transformation;
      mfem::DenseMatrix points;
      std::map<int, std::vector<std::array<real, 3>>> positions;
    };

    /*!
     * \brief states if a boundary element is ignored because it lies inside the
     * mesh, such as the interface between two materials. It is only extracted if
     * its identifier is explicitly given
     */
    bool isIgnored(const mfem::Mesh& mesh,
                   const int i,
                   const std::vector<size_type>& boundary_attributes) {
      return boundary_attributes.empty() &&
             mesh.FaceIsInterior(mesh.GetBdrElementFaceIndex(i));
    }

    /*!
     * \brief real roots of A s^3 + B s^2 + C s + D
     * \param[out] roots: roots
     * \return the number of distinct real roots
     */
    int solveCubic(const real A,
                   const real B,
                   const real C,
                   const real D,
                   std::array<real, 3>& roots) noexcept {
      if (!(std::abs(A) > 0)) {
        if (std::abs(C) > 0) {
          // B is negligible if A is, see `projectOnParabola`
          roots[0] = -D / C;
          return 1;
        }
        return 0;
      }
      // t^3 + p t + q = 0, with s = t + shift
      const auto b = B / A;
      const auto c = C / A;
      const auto d = D / A;
      const auto p = c - b * b / 3;
      const auto q = d - b * c / 3 + 2 * b * b * b / 27;
      const auto delta = q * q / 4 + p * p * p / 27;
      const auto shift = -b / 3;
      if (delta >= 0) {
        // one real root, or a double one, which is an inflexion point of the
        // distance and not a minimum
        const auto e = std::sqrt(delta);
        roots[0] = shift + std::cbrt(-q / 2 + e) + std::cbrt(-q / 2 - e);
        return 1;
      }
      const auto m = 2 * std::sqrt(-p / 3);
      const auto phi =
          std::acos(std::clamp(3 * q / (p * m), real{-1}, real{1})) / 3;
      for (int k = 0; k != 3; ++k) {
        roots[k] =
            shift + m * std::cos(phi - 2 * std::numbers::pi_v<real> * k / 3);
      }
      return 3;
    }  // end of solveCubic

    //! \brief closest point of a curve
    template <size_type N>
    struct CurveProjection {
      Point<N> point{};
      real parameter = 0;
      real squared_distance = std::numeric_limits<real>::max();
    };

    //! \brief tolerance on the reference coordinates in favour of the edges and
    //! of the corners
    constexpr const auto border_tolerance = real{1e-10};

    /*!
     * \brief closest point of the parabola going through `p0`, `pm` and `p1`,
     * for the parameters 0, 1/2 and 1
     *
     * The parabola is s -> p0 + b s + a s^2. The derivative of the squared
     * distance is a cubic polynomial, whose roots are given by a closed form,
     * and then improved by Newton steps: this formula is not accurate if
     * the parabola is almost straight.
     */
    template <size_type N>
    CurveProjection<N> projectOnParabola(const Point<N>& x,
                                         const Point<N>& p0,
                                         const Point<N>& pm,
                                         const Point<N>& p1) noexcept {
      const Point<N> a = 2 * p0 + 2 * p1 - 4 * pm;
      const Point<N> b = 4 * pm - 3 * p0 - p1;
      const Point<N> d = p0 - x;
      auto r = CurveProjection<N>{};
      const auto consider = [&](const Point<N>& y, const real s) noexcept {
        const auto d2 = (x - y) | (x - y);
        if (d2 < r.squared_distance) {
          r = {.point = y, .parameter = s, .squared_distance = d2};
        }
      };
      consider(p0, 0);
      consider(p1, 1);
      const auto A = 2 * (a | a);
      const auto B = 3 * (a | b);
      const auto C = 2 * (a | d) + (b | b);
      const auto D = d | b;
      // the closed formulae overflow if the parabola is straight up to the
      // round-off errors
      const auto is_straight = (a | a) < 1e-30 * (b | b);
      auto roots = std::array<real, 3>{};
      const auto n = solveCubic(is_straight ? 0 : A, B, C, D, roots);
      for (int k = 0; k != n; ++k) {
        // the round-off errors of the closed formulae are removed by a few
        // iterations of Newton's method
        auto s = roots[k];
        for (int i = 0; i != 20; ++i) {
          const auto derivative = (3 * A * s + 2 * B) * s + C;
          if (!(std::abs(derivative) > 0)) {
            break;
          }
          const auto step = (((A * s + B) * s + C) * s + D) / derivative;
          s -= step;
          if (!(std::abs(step) > 1e-14)) {
            break;
          }
        }
        if ((s > border_tolerance) && (s < 1 - border_tolerance)) {
          consider(p0 + s * (b + s * a), s);
        }
      }
      return r;
    }  // end of projectOnParabola

    /*!
     * \brief middle control point, in the Bernstein basis, of the parabola
     * going through `a`, `m` and `b`
     */
    template <typename Point>
    Point getControlPoint(const Point& a, const Point& m, const Point& b) {
      return 2 * m - (a + b) / 2;
    }

    //! \brief compute the bounding box of a set of points
    template <typename Facet, typename Points>
    void computeBoundingBox(Facet& f, const Points& points) noexcept {
      f.lower = f.upper = *(points.begin());
      for (const auto& p : points) {
        for (size_type d = 0; d != static_cast<size_type>(p.size()); ++d) {
          f.lower[d] = std::min(f.lower[d], p[d]);
          f.upper[d] = std::max(f.upper[d], p[d]);
        }
      }
    }

    /*!
     * \brief quadratic interpolation functions on [0, 1], whose nodes are 0, 1
     * and 1/2, and their first and second derivatives
     */
    struct QuadraticFunctions {
      constexpr QuadraticFunctions(const real s) noexcept
          : values{(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)},
            derivatives{4 * s - 3, 4 * s - 1, 4 - 8 * s} {}
      static constexpr std::array<real, 3> second_derivatives{4, 4, -8};
      std::array<real, 3> values;
      std::array<real, 3> derivatives;
    };

    /*!
     * \brief indices, in `QuadraticFunctions`, of the functions whose product
     * is associated with each node of a biquadratic facet
     */
    constexpr auto biquadratic_nodes =
        std::array<std::array<int, 2>, 9>{std::array<int, 2>{0, 0},
                                          {1, 0},
                                          {1, 1},
                                          {0, 1},
                                          {2, 0},
                                          {1, 2},
                                          {2, 1},
                                          {0, 2},
                                          {2, 2}};

    //! \brief node of a curved facet: corners, then midside nodes, then
    //! interior node
    const Point<3>& getNode(const MeshFacet3D& f, const int i) noexcept {
      const auto n = f.quad ? 4 : 3;
      return i < n ? f.p[i] : (i < 2 * n ? f.m[i - n] : f.center);
    }

    //! \brief closest point on a triangle, see `MeshFacetTraits::project`
    MeshFacetProjection<3> projectOnTriangle(const Point<3>& x,
                                             const MeshFacet3D& f) noexcept {
      using traits = MeshFacetTraits<MeshFacet3D>;
      // the algorithm is the one of section 5.1.5 of Real-Time Collision
      // Detection (C. Ericson): x is projected onto the plane of the triangle
      // and the projection is clamped onto the Voronoi regions of the corners
      // and of the edges
      const auto on_corner = [&x, &f](const int k) noexcept {
        const Point<3> v = x - f.p[k];
        return MeshFacetProjection<3>{
            .point = f.p[k],
            .coordinates = traits::getCornerCoordinates(f, k),
            .squared_distance = v | v,
            .feature = 1 + k,
            .interior = false};
      };
      const auto on_edge = [&x, &f](const int k, const real t) noexcept {
        const auto& a = f.p[k];
        const Point<3> y = a + t * (f.p[(k + 1) % 3] - a);
        const Point<3> v = x - y;
        return MeshFacetProjection<3>{
            .point = y,
            .coordinates = traits::getEdgeCoordinates(f, k, t),
            .squared_distance = v | v,
            .feature = 1 + static_cast<int>(traits::max_corners) + k,
            .interior = false};
      };
      const Point<3> ab = f.p[1] - f.p[0];
      const Point<3> ac = f.p[2] - f.p[0];
      const Point<3> ap = x - f.p[0];
      const auto d1 = ab | ap;
      const auto d2 = ac | ap;
      if ((d1 <= 0) && (d2 <= 0)) {
        return on_corner(0);
      }
      const Point<3> bp = x - f.p[1];
      const auto d3 = ab | bp;
      const auto d4 = ac | bp;
      if ((d3 >= 0) && (d4 <= d3)) {
        return on_corner(1);
      }
      const Point<3> cp = x - f.p[2];
      const auto d5 = ab | cp;
      const auto d6 = ac | cp;
      if ((d6 >= 0) && (d5 <= d6)) {
        return on_corner(2);
      }
      const auto vc = d1 * d4 - d3 * d2;
      if ((vc <= 0) && (d1 >= 0) && (d3 <= 0)) {
        return on_edge(0, d1 / (d1 - d3));
      }
      const auto vb = d5 * d2 - d1 * d6;
      if ((vb <= 0) && (d2 >= 0) && (d6 <= 0)) {
        return on_edge(2, 1 - d2 / (d2 - d6));
      }
      const auto va = d3 * d6 - d5 * d4;
      if ((va <= 0) && ((d4 - d3) >= 0) && ((d5 - d6) >= 0)) {
        return on_edge(1, (d4 - d3) / ((d4 - d3) + (d5 - d6)));
      }
      const auto denominator = va + vb + vc;
      if (!(denominator > 0)) {
        // degenerate triangle: ruled out at the extraction, defensive guard
        return on_corner(0);
      }
      const auto v = vb / denominator;
      const auto w = vc / denominator;
      const Point<3> y = f.p[0] + v * ab + w * ac;
      return {.point = y,
              .coordinates = {v, w},
              .squared_distance = (x - y) | (x - y),
              .feature = 0,
              .interior = (v > border_tolerance) && (w > border_tolerance) &&
                          (1 - v - w > border_tolerance)};
    }  // end of projectOnTriangle

    /*!
     * \brief points of the interior of a curved facet, used to initialize the
     * search of the closest one
     */
    struct StartingPoints {
      StartingPoints(const bool quad) {
        constexpr const auto n = 4;
        auto f = MeshFacet3D{};
        f.curved = true;
        f.quad = quad;
        for (int i = 0; i != n; ++i) {
          for (int j = 0; j != (quad ? n : n - i); ++j) {
            const auto c =
                quad ? std::array<real, 2>{(i + 0.5) / n, (j + 0.5) / n}
                     : std::array<real, 2>{(i + 1. / 3) / n, (j + 1. / 3) / n};
            this->coordinates.push_back(c);
            this->functions.push_back(
                MeshFacetTraits<MeshFacet3D>::computeShapeFunctions(f, c)
                    .values);
          }
        }
      }
      std::vector<std::array<real, 2>> coordinates;
      std::vector<std::array<real, 9>> functions;
    };

    /*!
     * \brief local minimum of the distance to a curved facet
     * \param[in] x: point
     * \param[in] f: facet
     * \param[in, out] c: reference coordinates
     * \param[out] y: closest point
     * \return the squared distance
     *
     * The algorithm is a Newton one on the reference coordinates, or a
     * Gauss-Newton one if the matrix is not positive definite, with a line
     * search. All the criteria are relative to the size of the facet: they
     * apply to the reference coordinates.
     */
    real minimiseDistance(const Point<3>& x,
                          const MeshFacet3D& f,
                          std::array<real, 2>& c,
                          Point<3>& y) noexcept {
      using traits = MeshFacetTraits<MeshFacet3D>;
      constexpr const auto max_iterations = 50;
      constexpr const auto max_reductions = 30;
      // below this value, the quadratic convergence makes the next step
      // negligible, and the decrease of the distance is lost in its round-off
      // errors
      constexpr const auto small_step = real{1e-6};
      // projection on the reference element
      const auto clamp = [&f](std::array<real, 2> v) noexcept {
        if (f.quad) {
          return std::array<real, 2>{std::clamp(v[0], real{}, real{1}),
                                     std::clamp(v[1], real{}, real{1})};
        }
        if (const auto e = v[0] + v[1] - 1; e > 0) {
          v[0] -= e / 2;
          v[1] -= e / 2;
          if (v[0] < 0) {
            return std::array<real, 2>{0, 1};
          }
          if (v[1] < 0) {
            return std::array<real, 2>{1, 0};
          }
          return v;
        }
        return std::array<real, 2>{std::clamp(v[0], real{}, real{1}),
                                   std::clamp(v[1], real{}, real{1})};
      };
      auto g = traits::computeGeometry(f, c);
      Point<3> v = g.point - x;
      auto d2 = v | v;
      for (int i = 0; i != max_iterations; ++i) {
        const auto& t = g.tangents;
        const auto r0 = v | t[0];
        const auto r1 = v | t[1];
        const auto a00 = t[0] | t[0];
        const auto a01 = t[0] | t[1];
        const auto a11 = t[1] | t[1];
        auto m00 = a00 + (v | g.second_derivatives[0]);
        auto m01 = a01 + (v | g.second_derivatives[1]);
        auto m11 = a11 + (v | g.second_derivatives[2]);
        auto det = m00 * m11 - m01 * m01;
        constexpr const auto eps = real{1e-3};
        const auto da = a00 * a11 - a01 * a01;
        const auto newton = (m00 > eps * a00) && (det > eps * da);
        if (!newton) {
          m00 = a00;
          m01 = a01;
          m11 = a11;
          det = da;
        }
        if (!(det > 0)) {
          break;
        }
        const auto s0 = -(m11 * r0 - m01 * r1) / det;
        const auto s1 = -(m00 * r1 - m01 * r0) / det;
        const auto is_small =
            newton && (std::max(std::abs(s0), std::abs(s1)) < small_step);
        auto step = real{1};
        auto accepted = false;
        for (int j = 0; (j != max_reductions) && (!accepted); ++j) {
          const auto c2 = clamp({c[0] + step * s0, c[1] + step * s1});
          const auto g2 = traits::computeGeometry(f, c2);
          const Point<3> v2 = g2.point - x;
          const auto e2 = v2 | v2;
          accepted = is_small || (e2 < d2);
          if (accepted) {
            c = c2;
            g = g2;
            v = v2;
            d2 = e2;
          }
          step /= 2;
        }
        if ((!accepted) || (is_small)) {
          break;
        }
      }
      y = g.point;
      return d2;
    }  // end of minimiseDistance

    //! \brief closest point on a curved facet, see `MeshFacetTraits::project`
    MeshFacetProjection<3> projectOnCurvedFacet(const Point<3>& x,
                                                const MeshFacet3D& f) noexcept {
      using traits = MeshFacetTraits<MeshFacet3D>;
      const auto n = traits::getNumberOfCorners(f);
      auto r = MeshFacetProjection<3>{};
      for (int k = 0; k != n; ++k) {
        const auto e =
            projectOnParabola<3>(x, f.p[k], f.m[k], f.p[(k + 1) % n]);
        if (e.squared_distance < r.squared_distance) {
          const auto is_corner = !((e.parameter > 0) && (e.parameter < 1));
          const auto corner = (e.parameter > 0) ? (k + 1) % n : k;
          r = {.point = e.point,
               .coordinates = traits::getEdgeCoordinates(f, k, e.parameter),
               .squared_distance = e.squared_distance,
               .feature = is_corner
                              ? 1 + corner
                              : 1 + static_cast<int>(traits::max_corners) + k,
               .interior = false};
        }
      }
      static const auto triangle_points = StartingPoints(false);
      static const auto quadrilateral_points = StartingPoints(true);
      const auto& points = f.quad ? quadrilateral_points : triangle_points;
      auto best = std::size_t{};
      auto best_d2 = std::numeric_limits<real>::max();
      for (std::size_t i = 0; i != points.coordinates.size(); ++i) {
        Point<3> v = -x;
        for (int j = 0; j != 2 * n + (f.quad ? 1 : 0); ++j) {
          v += points.functions[i][j] * getNode(f, j);
        }
        if (const auto d2 = v | v; d2 < best_d2) {
          best = i;
          best_d2 = d2;
        }
      }
      auto c = points.coordinates[best];
      auto y = Point<3>{};
      const auto d2 = minimiseDistance(x, f, c, y);
      const auto interior =
          (c[0] > border_tolerance) && (c[1] > border_tolerance) &&
          (f.quad
               ? (c[0] < 1 - border_tolerance) && (c[1] < 1 - border_tolerance)
               : c[0] + c[1] < 1 - border_tolerance);
      if (interior && (d2 < r.squared_distance)) {
        r = {.point = y,
             .coordinates = c,
             .squared_distance = d2,
             .feature = 0,
             .interior = true};
      }
      return r;
    }  // end of projectOnCurvedFacet

  }  // namespace

  void MeshFacetTraits<MeshFacet2D>::computeBounds(MeshFacet2D& f) noexcept {
    // A parabola may go out of the box of its nodes. It is contained in the
    // convex hull of its control points in the Bernstein basis, whose functions
    // are positive
    computeBoundingBox(
        f,
        std::array<Point<2>, 3>{
            f.p0, f.p1, f.curved ? getControlPoint(f.p0, f.pm, f.p1) : f.p1});
  }

  int MeshFacetTraits<MeshFacet2D>::getOrientation(
      const MeshFacet2D& f) noexcept {
    const Point<2> d = f.p1 - f.p0;
    return f.normal[0] * d[1] - f.normal[1] * d[0] > 0 ? 1 : -1;
  }

  MeshFacetProjection<2> MeshFacetTraits<MeshFacet2D>::project(
      const Point<2>& x, const MeshFacet2D& f) noexcept {
    if (f.curved) {
      const auto r = projectOnParabola<2>(x, f.p0, f.pm, f.p1);
      const auto s = r.parameter;
      const auto interior = (s > 0) && (s < 1);
      return {.point = r.point,
              .coordinates = {s},
              .squared_distance = r.squared_distance,
              .feature = interior ? 0 : (s > 0 ? 2 : 1),
              .interior = interior};
    }
    const Point<2> d = f.p1 - f.p0;
    // the extraction rejects the degenerate segments
    const auto s = ((x - f.p0) | d) / (d | d);
    if (s >= 1) {
      return {.point = f.p1,
              .coordinates = {1},
              .squared_distance = (x - f.p1) | (x - f.p1),
              .feature = 2,
              .interior = false};
    }
    if (!(s > 0)) {
      return {.point = f.p0,
              .coordinates = {0},
              .squared_distance = (x - f.p0) | (x - f.p0),
              .feature = 1,
              .interior = false};
    }
    const Point<2> y = f.p0 + s * d;
    return {.point = y,
            .coordinates = {s},
            .squared_distance = (x - y) | (x - y),
            .feature = 0,
            .interior = (s > border_tolerance) && (s < 1 - border_tolerance)};
  }

  MeshFacetShapeFunctions<2>
  MeshFacetTraits<MeshFacet2D>::computeShapeFunctions(
      const MeshFacet2D& f, const std::array<real, 1>& c) noexcept {
    auto r = MeshFacetShapeFunctions<2>{};
    if (!f.curved) {
      r.size = 2;
      r.values = {1 - c[0], c[0], 0};
      r.gradients = {std::array<real, 1>{-1}, {1}, {0}};
      return r;
    }
    const auto q = QuadraticFunctions{c[0]};
    r.size = 3;
    r.values = q.values;
    for (int i = 0; i != 3; ++i) {
      r.gradients[i] = {q.derivatives[i]};
    }
    return r;
  }

  MeshFacetGeometry<2> MeshFacetTraits<MeshFacet2D>::computeGeometry(
      const MeshFacet2D& f, const std::array<real, 1>& c) noexcept {
    if (!f.curved) {
      const Point<2> d = f.p1 - f.p0;
      return {.point = f.p0 + c[0] * d, .tangents = {d}};
    }
    const Point<2> a = 2 * f.p0 + 2 * f.p1 - 4 * f.pm;
    const Point<2> b = 4 * f.pm - 3 * f.p0 - f.p1;
    return {.point = f.p0 + c[0] * (b + c[0] * a),
            .tangents = {b + 2 * c[0] * a},
            .second_derivatives = {2 * a}};
  }

  Point<2> MeshFacetTraits<MeshFacet2D>::computeNormal(
      const MeshFacet2D& f, const std::array<real, 1>& c) noexcept {
    if (!f.curved) {
      return f.normal;
    }
    const auto t = computeGeometry(f, c).tangents[0];
    const auto n = makeVector<2>(t[1], -t[0]);
    const auto l = norm(n);
    if (!(l > 0)) {
      return f.normal;
    }
    // the elements at the border of a disc may be slightly folded at their
    // corners: the side is given by the normal at the center
    return ((n | f.normal) >= 0 ? 1 : -1) * n / l;
  }

  void MeshFacetTraits<MeshFacet3D>::computeBounds(MeshFacet3D& f) noexcept {
    if (!f.curved) {
      computeBoundingBox(f, std::array<Point<3>, 3>{f.p[0], f.p[1], f.p[2]});
      return;
    }
    // A curved facet may go out of the box of its nodes. It is contained in the
    // convex hull of its control points in the Bernstein basis, whose functions
    // are positive
    const auto n = getNumberOfCorners(f);
    auto points = std::array<Point<3>, 9>{};
    points.fill(f.p[0]);
    for (int k = 0; k != n; ++k) {
      points[k] = f.p[k];
      points[n + k] = getControlPoint(f.p[k], f.m[k], f.p[(k + 1) % n]);
    }
    if (f.quad) {
      points[8] = 4 * f.center - (f.m[0] + f.m[1] + f.m[2] + f.m[3]) +
                  (f.p[0] + f.p[1] + f.p[2] + f.p[3]) / 4;
    }
    computeBoundingBox(f, points);
  }

  int MeshFacetTraits<MeshFacet3D>::getOrientation(
      const MeshFacet3D& f) noexcept {
    const auto t =
        computeGeometry(f, f.quad ? std::array<real, 2>{0.5, 0.5}
                                  : std::array<real, 2>{1. / 3, 1. / 3})
            .tangents;
    return (cross_product(t[0], t[1]) | f.normal) > 0 ? 1 : -1;
  }

  MeshFacetProjection<3> MeshFacetTraits<MeshFacet3D>::project(
      const Point<3>& x, const MeshFacet3D& f) noexcept {
    return f.curved ? projectOnCurvedFacet(x, f) : projectOnTriangle(x, f);
  }

  MeshFacetShapeFunctions<3>
  MeshFacetTraits<MeshFacet3D>::computeShapeFunctions(
      const MeshFacet3D& f, const std::array<real, 2>& c) noexcept {
    auto r = MeshFacetShapeFunctions<3>{};
    const auto l = std::array<real, 3>{1 - c[0] - c[1], c[0], c[1]};
    constexpr auto dl = std::array<std::array<real, 2>, 3>{
        std::array<real, 2>{-1, -1}, {1, 0}, {0, 1}};
    if (!f.curved) {
      r.size = 3;
      for (int i = 0; i != 3; ++i) {
        r.values[i] = l[i];
        r.gradients[i] = dl[i];
      }
      return r;
    }
    if (!f.quad) {
      r.size = 6;
      for (int i = 0; i != 3; ++i) {
        const auto j = (i + 1) % 3;
        r.values[i] = l[i] * (2 * l[i] - 1);
        r.values[3 + i] = 4 * l[i] * l[j];
        for (int a = 0; a != 2; ++a) {
          r.gradients[i][a] = (4 * l[i] - 1) * dl[i][a];
          r.gradients[3 + i][a] = 4 * (l[i] * dl[j][a] + l[j] * dl[i][a]);
        }
      }
      return r;
    }
    const auto q0 = QuadraticFunctions{c[0]};
    const auto q1 = QuadraticFunctions{c[1]};
    r.size = 9;
    for (int i = 0; i != 9; ++i) {
      const auto [a, b] = biquadratic_nodes[i];
      r.values[i] = q0.values[a] * q1.values[b];
      r.gradients[i] = {q0.derivatives[a] * q1.values[b],
                        q0.values[a] * q1.derivatives[b]};
    }
    return r;
  }

  MeshFacetGeometry<3> MeshFacetTraits<MeshFacet3D>::computeGeometry(
      const MeshFacet3D& f, const std::array<real, 2>& c) noexcept {
    auto r = MeshFacetGeometry<3>{};
    if (!f.curved) {
      r.tangents = {f.p[1] - f.p[0], f.p[2] - f.p[0]};
      r.point = f.p[0] + c[0] * r.tangents[0] + c[1] * r.tangents[1];
      return r;
    }
    const auto s = computeShapeFunctions(f, c);
    for (int i = 0; i != s.size; ++i) {
      const auto& p = getNode(f, i);
      r.point += s.values[i] * p;
      r.tangents[0] += s.gradients[i][0] * p;
      r.tangents[1] += s.gradients[i][1] * p;
    }
    if (!f.quad) {
      r.second_derivatives = {4 * (f.p[0] + f.p[1] - 2 * f.m[0]),
                              4 * (f.p[0] - f.m[0] + f.m[1] - f.m[2]),
                              4 * (f.p[0] + f.p[2] - 2 * f.m[2])};
      return r;
    }
    const auto q0 = QuadraticFunctions{c[0]};
    const auto q1 = QuadraticFunctions{c[1]};
    for (int i = 0; i != 9; ++i) {
      const auto [a, b] = biquadratic_nodes[i];
      const auto& p = getNode(f, i);
      r.second_derivatives[0] +=
          QuadraticFunctions::second_derivatives[a] * q1.values[b] * p;
      r.second_derivatives[1] += q0.derivatives[a] * q1.derivatives[b] * p;
      r.second_derivatives[2] +=
          q0.values[a] * QuadraticFunctions::second_derivatives[b] * p;
    }
    return r;
  }

  Point<3> MeshFacetTraits<MeshFacet3D>::computeNormal(
      const MeshFacet3D& f, const std::array<real, 2>& c) noexcept {
    if (!f.curved) {
      return f.normal;
    }
    const auto t = computeGeometry(f, c).tangents;
    const Point<3> n = cross_product(t[0], t[1]);
    const auto l = norm(n);
    if (!(l > 0)) {
      return f.normal;
    }
    // the elements at the border of a disc may be slightly folded at their
    // corners: the side is given by the normal at the center
    return ((n | f.normal) >= 0 ? 1 : -1) * n / l;
  }

  std::array<real, 2> MeshFacetTraits<MeshFacet3D>::getCornerCoordinates(
      const MeshFacet3D& f, const int k) noexcept {
    return getEdgeCoordinates(f, k, 0);
  }

  std::array<real, 2> MeshFacetTraits<MeshFacet3D>::getEdgeCoordinates(
      const MeshFacet3D& f, const int k, const real t) noexcept {
    if (f.quad) {
      switch (k) {
        case 0:
          return {t, 0};
        case 1:
          return {1, t};
        case 2:
          return {1 - t, 1};
        default:
          return {0, 1 - t};
      }
    }
    switch (k) {
      case 0:
        return {t, 0};
      case 1:
        return {1 - t, t};
      default:
        return {0, 1 - t};
    }
  }

  real MeshFacetTraits<MeshFacet3D>::getEdgeParameter(
      const MeshFacet3D& f,
      const int k,
      const std::array<real, 2>& c) noexcept {
    switch (k) {
      case 0:
        return c[0];
      case 1:
        return c[1];
      case 2:
        return f.quad ? 1 - c[0] : 1 - c[1];
      default:
        return 1 - c[1];
    }
  }

  real MeshFacetTraits<MeshFacet3D>::getCornerAngle(const MeshFacet3D& f,
                                                    const int k) noexcept {
    const auto n = getNumberOfCorners(f);
    const auto next = (k + 1) % n;
    const auto previous = (k + n - 1) % n;
    // tangents of the edges
    Point<3> a = f.p[next] - f.p[k];
    Point<3> b = f.p[previous] - f.p[k];
    if (f.curved) {
      a = 4 * f.m[k] - 3 * f.p[k] - f.p[next];
      b = 4 * f.m[previous] - 3 * f.p[k] - f.p[previous];
    }
    return std::atan2(norm(cross_product(a, b)), a | b);
  }

  std::vector<MeshFacet2D> extractMeshFacets2D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals) {
    if (mesh.SpaceDimension() != 2) {
      raise("extractMeshFacets2D: the spatial dimension of the mesh is " +
            std::to_string(mesh.SpaceDimension()) +
            ", whereas two is expected");
    }
    checkMesh("extractMeshFacets2D", mesh, boundary_attributes);
    std::vector<MeshFacet2D> facets;
    auto get_nodes = NodesExtractor{"extractMeshFacets2D", mesh};
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if ((!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) ||
          (isIgnored(mesh, i, boundary_attributes))) {
        continue;
      }
      const auto geometry = mesh.GetBdrElementGeometry(i);
      if (geometry != mfem::Geometry::SEGMENT) {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " is not a segment: the two-dimensional rigid bodies are built "
              "from segments");
      }
      MeshFacet2D facet{};
      const auto nodes = get_nodes(i);
      const auto& v = nodes.positions;
      facet.p0 = makePoint<2>(v[0][0], v[0][1]);
      facet.p1 = makePoint<2>(v[1][0], v[1][1]);
      facet.pm = makePoint<2>(v[2][0], v[2][1]);
      facet.curved = nodes.curved;
      // normal of the segment: the boundary elements of a consistently
      // oriented mesh are oriented so that the direction from p0 to p1 leaves
      // the domain on the left, hence the outward normal reads (dy, -dx). The
      // tangent of a parabola at its midside node is parallel to the chord
      const auto d = facet.p1 - facet.p0;
      auto n = makeVector<2>(d[1], -d[0]);
      const auto n_norm = norm(n);
      if (!(n_norm > 0.0)) {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " is degenerate");
      }
      n /= n_norm;
      if (reverse_normals) {
        n = -n;
      }
      facet.normal = n;
      MeshFacetTraits<MeshFacet2D>::computeBounds(facet);
      facets.push_back(facet);
    }
    if (facets.empty()) {
      raise(
          "extractMeshFacets2D: no boundary facet extracted: check the "
          "identifiers of the boundary elements");
    }
    return facets;
  }  // end of extractMeshFacets2D

  std::vector<MeshFacet3D> extractMeshFacets3D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals) {
    if (mesh.SpaceDimension() != 3) {
      raise("extractMeshFacets3D: the spatial dimension of the mesh is " +
            std::to_string(mesh.SpaceDimension()) +
            ", whereas three is expected");
    }
    checkMesh("extractMeshFacets3D", mesh, boundary_attributes);
    std::vector<MeshFacet3D> facets;
    auto get_nodes = NodesExtractor{"extractMeshFacets3D", mesh};
    const auto add = [&facets, reverse_normals](MeshFacet3D facet,
                                                const int i) {
      // the right-hand rule gives a normal which points outward for a
      // consistently oriented mesh
      const auto c = facet.quad ? std::array<real, 2>{0.5, 0.5}
                                : std::array<real, 2>{1. / 3, 1. / 3};
      const auto t =
          MeshFacetTraits<MeshFacet3D>::computeGeometry(facet, c).tangents;
      auto n = cross_product(t[0], t[1]);
      const auto n_norm = norm(n);
      // lengths of the edges: a quadrilateral may be collapsed on a triangle
      const auto nc = MeshFacetTraits<MeshFacet3D>::getNumberOfCorners(facet);
      auto shortest = std::numeric_limits<real>::max();
      auto longest = real{};
      for (int k = 0; k != nc; ++k) {
        const auto l = norm(Point<3>(facet.p[(k + 1) % nc] - facet.p[k]));
        shortest = std::min(shortest, l);
        longest = std::max(longest, l);
      }
      constexpr const auto eps = real{1e-10};
      if (!((n_norm > eps * longest * longest) && (shortest > eps * longest))) {
        raise("extractMeshFacets3D: the boundary element " + std::to_string(i) +
              " is degenerate");
      }
      n /= n_norm;
      if (reverse_normals) {
        n = -n;
      }
      facet.normal = n;
      MeshFacetTraits<MeshFacet3D>::computeBounds(facet);
      facets.push_back(facet);
    };
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if ((!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) ||
          (isIgnored(mesh, i, boundary_attributes))) {
        continue;
      }
      const auto geometry = mesh.GetBdrElementGeometry(i);
      if ((geometry != mfem::Geometry::TRIANGLE) &&
          (geometry != mfem::Geometry::SQUARE)) {
        raise("extractMeshFacets3D: the boundary element " + std::to_string(i) +
              " is neither a triangle nor a quadrilateral: the "
              "three-dimensional rigid bodies are built from triangles and "
              "quadrilaterals");
      }
      const auto nodes = get_nodes(i);
      const auto get_node = [&nodes](const int k) {
        const auto& v = nodes.positions[k];
        return makePoint<3>(v[0], v[1], v[2]);
      };
      const auto n = mfem::Geometry::NumVerts[geometry];
      if (nodes.curved) {
        auto facet = MeshFacet3D{};
        facet.curved = true;
        facet.quad = n == 4;
        for (int k = 0; k != n; ++k) {
          facet.p[k] = get_node(k);
          facet.m[k] = get_node(n + k);
        }
        if (facet.quad) {
          facet.center = get_node(8);
        }
        add(facet, i);
        continue;
      }
      // a quadrilateral is split into the two triangles (p0, p1, p2) and (p0,
      // p2, p3), which keep the orientation of the element
      for (int k = 1; k != n - 1; ++k) {
        auto facet = MeshFacet3D{};
        facet.p = {get_node(0), get_node(k), get_node(k + 1), Point<3>{}};
        add(facet, i);
      }
    }
    if (facets.empty()) {
      raise(
          "extractMeshFacets3D: no boundary facet extracted: check the "
          "identifiers of the boundary elements");
    }
    return facets;
  }  // end of extractMeshFacets3D

}  // end of namespace mfem_mgis