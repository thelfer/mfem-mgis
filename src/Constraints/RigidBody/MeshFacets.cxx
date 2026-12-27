/*!
 * \file   src/Constraints/RigidBody/MeshFacets.cxx
 * \brief  implementation of the extraction of the boundary facets of a mesh
 * and of the isoparametric closest-point search
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <string>
#include <utility>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include "MGIS/Raise.hxx"
#include "TFEL/Math/General/IEEE754.hxx"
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
     * \brief all the real roots of the cubic equation A s^3 + B s^2 + C s + D
     * = 0
     * \param[in] A: cubic coefficient, non vanishing
     * \param[in] B: quadratic coefficient
     * \param[in] C: linear coefficient
     * \param[in] D: constant coefficient
     * \param[out] roots: the roots, sorted neither
     * \return the number of distinct real roots written in \a roots, -1 if the
     * cubic coefficient vanishes (the equation is not a cubic)
     * \note the roots are computed in closed form: the cubic is depressed and
     * its discriminant rules on the trigonometric formula (three real roots)
     * or on the Cardano formula (one real root). A double root is reported
     * once: the stationary points of the squared distance which are missed
     * this way are inflexion points, not extrema, and the endpoints of the
     * segment are always candidates of the closest-point search
     */
    int solveCubic(const real A, const real B, const real C, const real D,
                   std::array<real, 3>& roots) noexcept {
      if (!(std::fabs(A) > 0.0)) {
        return -1;
      }
      const real b = B / A;
      const real c = C / A;
      const real d = D / A;
      // depressed cubic t^3 + p t + q = 0 with s = t - b/3
      const real p = c - b * b / 3.0;
      const real q = d - b * c / 3.0 + 2.0 * b * b * b / 27.0;
      const real disc = q * q / 4.0 + p * p * p / 27.0;
      const real shift = -b / 3.0;
      if (disc > 0.0) {
        // one real root: Cardano
        const auto cbrt = [](const real v) noexcept {
          return std::copysign(std::pow(std::fabs(v), 1.0 / 3.0), v);
        };
        const real sq = std::sqrt(disc);
        roots[0] = shift + cbrt(-q / 2.0 + sq) + cbrt(-q / 2.0 - sq);
        return 1;
      }
      if (disc < 0.0) {
        // three distinct real roots: p < 0 and the trigonometric formula
        const real m = 2.0 * std::sqrt(-p / 3.0);
        real arg = (3.0 * q) / (2.0 * p) * std::sqrt(-3.0 / p);
        arg = std::clamp(arg, -1.0, 1.0);
        const real phi = std::acos(arg) / 3.0;
        for (auto k = 0; k != 3; ++k) {
          roots[k] = shift + m * std::cos(phi - 2.0 * M_PI * k / 3.0);
        }
        return 3;
      }
      // disc == 0: repeated roots
      if (!(std::fabs(p) > 0.0)) {
        roots[0] = shift;
        return 1;
      }
      roots[0] = shift + 3.0 * q / p;
      roots[1] = shift - 3.0 * q / (2.0 * p);
      return 2;
    }  // end of solveCubic

    // ------------------------------------------------------------- 2D facets

    /*!
     * \brief quadratic coefficients of the parabolic segment
     *
     * The segment is the Lagrange parabola going through p0 at s = 0, p1 at
     * s = 1 and pm at s = 1/2: x(s) = p0 + b s + a s^2 with
     * b = 4 pm - 3 p0 - p1 and a = 2 p0 + 2 p1 - 4 pm. For a flat facet the
     * chord is used: a = 0 and b = p1 - p0.
     */
    struct Segment2D {
      //! \brief linear coefficient of x(s)
      Point<2> b{};
      //! \brief quadratic coefficient of x(s)
      Point<2> a{};
    };

    /*!
     * \brief quadratic coefficients of the segment of a facet
     * \param[in] f: the facet
     * \return the coefficients b and a of x(s) = p0 + b s + a s^2
     */
    Segment2D segment2DCoeffs(const MeshFacet2D& f) noexcept {
      if (!f.curved) {
        return Segment2D{.b = f.p1 - f.p0, .a = Point<2>{}};
      }
      return Segment2D{.b = f.pm * 4.0 - f.p0 * 3.0 - f.p1,
                       .a = f.p0 * 2.0 + f.p1 * 2.0 - f.pm * 4.0};
    }

    /*!
     * \brief point of the segment at the parameter s
     * \param[in] f: the facet
     * \param[in] s: the parameter, in [0, 1]
     * \return the point x(s)
     */
    Point<2> segment2DPoint(const MeshFacet2D& f, const real s) noexcept {
      const auto c = segment2DCoeffs(f);
      return f.p0 + c.b * s + c.a * s * s;
    }

    /*!
     * \brief derivative of the segment at the parameter s
     * \param[in] f: the facet
     * \param[in] s: the parameter
     * \return the derivative x'(s) = b + 2 a s
     */
    Point<2> segment2DDeriv(const MeshFacet2D& f, const real s) noexcept {
      const auto c = segment2DCoeffs(f);
      return c.b + c.a * s * 2.0;
    }

    /*!
     * \brief second derivative of the segment (constant)
     * \param[in] f: the facet
     * \return the derivative x''(s) = 2 a
     */
    Point<2> segment2DDeriv2(const MeshFacet2D& f) noexcept {
      return segment2DCoeffs(f).a * 2.0;
    }

    /*!
     * \brief result of the closest-point search on a segment
     */
    struct Segment2DResult {
      //! \brief parameter of the closest point
      real s = real{};
      //! \brief the closest point
      Point<2> y{};
      //! \brief squared distance from the query point to the segment
      real squared_distance = std::numeric_limits<real>::max();
      //! \brief true if the closest point lies in the relative interior
      bool interior = false;
    };

    /*!
     * \brief closest point of the segment of a facet to a point
     * \param[in] x: the query point, in the body frame
     * \param[in] f: the facet
     * \return the result of the search
     * \note the search is exact. For a flat segment the projection onto the
     * chord is clamped to the segment. For a parabolic segment the stationary
     * points of the squared distance are the roots of the cubic
     * g(s) = (x(s) - x) . x'(s) = 2 (a|a) s^3 + 3 (a|b) s^2 +
     * (2 (a|p0 - x) + (b|b)) s + ((p0 - x)|b), which are computed in closed
     * form and polished by Newton steps; the minimum is taken over the roots
     * lying in the open segment, the two endpoints and the projection onto
     * the chord, the last one being exact when the parabola degenerates to
     * the chord. The chord projection also protects the cubic solver against
     * the ill-conditioning of a nearly straight segment.
     */
    Segment2DResult closestPointSegment2D(const Point<2>& x,
                                          const MeshFacet2D& f) noexcept {
      const auto c = segment2DCoeffs(f);
      Segment2DResult best{};
      const auto consider = [&](const real s) noexcept {
        const Point<2> y = segment2DPoint(f, s);
        const Point<2> r = x - y;
        const auto e2 = r | r;
        // the first candidate is always accepted: the best squared distance
        // starts at the maximum representable value
        if (e2 < best.squared_distance) {
          best.s = s;
          best.y = y;
          best.squared_distance = e2;
        }
      };
      // the endpoints are always candidates: the minimum over the closed
      // segment lies either at an endpoint or at a stationary point
      consider(real{});
      consider(real{1.0});
      // the projection onto the chord
      const Point<2> chord = f.p1 - f.p0;
      const auto l2 = chord | chord;
      if (l2 > 0.0) {
        consider(std::clamp(((x - f.p0) | chord) / l2, real{}, real{1.0}));
      }
      if (f.curved) {
        // the stationary points of the squared distance: roots of the cubic
        const Point<2> d = f.p0 - x;
        const auto A = real{2.0} * (c.a | c.a);
        const auto B = real{3.0} * (c.a | c.b);
        const auto C = real{2.0} * (c.a | d) + (c.b | c.b);
        const auto D = (d | c.b);
        std::array<real, 3> roots{};
        const auto n = solveCubic(A, B, C, D, roots);
        if (n > 0) {
          for (auto k = 0; k != n; ++k) {
            // Newton polish: the closed-form root of a nearly straight segment
            // is affected by the cancellation of the depressed cubic
            real s = roots[k];
            for (auto it = 0; it != 3; ++it) {
              const auto gs = A * s * s * s + B * s * s + C * s + D;
              const auto dgs = real{3.0} * A * s * s + real{2.0} * B * s + C;
              if (!(std::fabs(dgs) > 0.0)) {
                break;
              }
              s -= gs / dgs;
            }
            if ((s > real{}) && (s < real{1.0})) {
              consider(s);
            }
          }
        } else if (std::fabs(C) > 0.0) {
          // degenerate parabola (a vanishing): the cubic rule is linear
          const auto s = -D / C;
          if ((s > real{}) && (s < real{1.0})) {
            consider(s);
          }
        }
      }
      // the closest point lies in the relative interior of the segment when
      // its parameter is neither 0 nor 1, up to a small relative tolerance
      // which biases the edge classification towards the quasi-Newton
      // fallback, the safe direction
      constexpr const auto tol = real(1e-10);
      best.interior = (best.s > tol) && (best.s < 1.0 - tol);
      return best;
    }  // end of closestPointSegment2D

    // ------------------------------------------------------------- 3D facets

    /*!
     * \brief evaluation of a patch and of its first and second derivatives
     *
     * The patch is the isoparametric map of a boundary element: x(xi, eta),
     * its tangent vectors x_xi and x_eta and its second derivatives
     * x_xixi, x_xieta and x_etaeta. The reference domain is the triangle
     * (xi >= 0, eta >= 0, xi + eta <= 1) for a triangular facet and the
     * square [-1, 1]^2 for a quadrilateral facet.
     */
    struct Patch3D {
      //! \brief the point x(xi, eta)
      Point<3> x{};
      //! \brief the tangent vector x_xi
      Point<3> dxi{};
      //! \brief the tangent vector x_eta
      Point<3> deta{};
      //! \brief the second derivative x_xixi
      Point<3> dxxi{};
      //! \brief the mixed second derivative x_xieta
      Point<3> dxyeta{};
      //! \brief the second derivative x_etaeta
      Point<3> detaeta{};
    };

    /*!
     * \brief column of the point matrix of a second-order quadrilateral face
     * \param[in] i: first grid index, xi = -1, 0 or 1
     * \param[in] j: second grid index, eta = -1, 0 or 1
     * \return the index of the column of the node at (xi, eta)
     * \note the ordering is the one of the tensor-product finite element space
     * of the mesh: the four corner nodes, then the four midside nodes of the
     * edges (p0, p1), (p1, p2), (p2, p3) and (p3, p0), then the interior node
     */
    constexpr int biquadraticColumn(const int i, const int j) noexcept {
      if ((i == 0) && (j == 0)) return 0;
      if ((i == 2) && (j == 0)) return 1;
      if ((i == 2) && (j == 2)) return 2;
      if ((i == 0) && (j == 2)) return 3;
      if ((i == 1) && (j == 0)) return 4;
      if ((i == 2) && (j == 1)) return 5;
      if ((i == 1) && (j == 2)) return 6;
      if ((i == 0) && (j == 1)) return 7;
      return 8;  // (1, 1): the interior node
    }

    /*!
     * \brief values and first and second derivatives of the quadratic
     * Lagrange basis over the reference segment [-1, 1] at the parameter t
     * \param[out] l: the basis values L(-1), L(0) and L(1)
     * \param[out] dl: the basis derivatives
     * \param[out] ddl: the basis second derivatives (constant)
     */
    void lagrange2Values(const real t, std::array<real, 3>& l,
                         std::array<real, 3>& dl,
                         std::array<real, 3>& ddl) noexcept {
      l[0] = t * (t - 1.0) / 2.0;
      l[1] = 1.0 - t * t;
      l[2] = t * (t + 1.0) / 2.0;
      dl[0] = (2.0 * t - 1.0) / 2.0;
      dl[1] = -2.0 * t;
      dl[2] = (2.0 * t + 1.0) / 2.0;
      ddl[0] = 1.0;
      ddl[1] = -2.0;
      ddl[2] = 1.0;
    }

    /*!
     * \brief evaluation of the patch of a facet and of its derivatives
     * \param[in] f: the facet
     * \param[in] xi: first reference coordinate
     * \param[in] eta: second reference coordinate
     * \return the evaluation
     * \note the second derivatives are exact: the shape functions of the
     * supported geometries are polynomials of degree <= 2, whose second
     * derivatives are constant (triangles) or linear (quadrilaterals) in the
     * reference coordinates
     */
    Patch3D evalPatch3D(const MeshFacet3D& f,
                        const real xi,
                        const real eta) noexcept {
      Patch3D p{};
      if (!f.quad) {
        // triangular facet: barycentric coordinates (1 - xi - eta, xi, eta)
        const auto& p0 = f.p[0];
        const auto& p1 = f.p[1];
        const auto& p2 = f.p[2];
        if (!f.curved) {
          p.x = p0 + (p1 - p0) * xi + (p2 - p0) * eta;
          p.dxi = p1 - p0;
          p.deta = p2 - p0;
          return p;
        }
        // second-order triangle: the Lagrange P2 map
        const auto l0 = 1.0 - xi - eta;
        const auto l1 = xi;
        const auto l2 = eta;
        const auto& m0 = f.m[0];
        const auto& m1 = f.m[1];
        const auto& m2 = f.m[2];
        p.x = p0 * (l0 * (2.0 * l0 - 1.0)) + p1 * (l1 * (2.0 * l1 - 1.0)) +
              p2 * (l2 * (2.0 * l2 - 1.0)) + m0 * (4.0 * l0 * l1) +
              m1 * (4.0 * l1 * l2) + m2 * (4.0 * l2 * l0);
        p.dxi = p0 * (1.0 - 4.0 * l0) + p1 * (4.0 * l1 - 1.0) +
                m0 * (4.0 * (l0 - l1)) + m1 * (4.0 * l2) +
                m2 * (-4.0 * l2);
        p.deta = p0 * (1.0 - 4.0 * l0) + p2 * (4.0 * l2 - 1.0) +
                 m0 * (-4.0 * l1) + m1 * (4.0 * l1) + m2 * (4.0 * (l0 - l2));
        // the second derivatives are constant
        p.dxxi = p0 * 4.0 + p1 * 4.0 + m0 * (-8.0);
        p.dxyeta = p0 * 4.0 + m0 * (-4.0) + m1 * 4.0 + m2 * (-4.0);
        p.detaeta = p0 * 4.0 + p2 * 4.0 + m2 * (-8.0);
        return p;
      }
      // quadrilateral facet: reference square [-1, 1]^2
      const auto& p0 = f.p[0];
      const auto& p1 = f.p[1];
      const auto& p2 = f.p[2];
      const auto& p3 = f.p[3];
      if (!f.curved) {
        // first-order quadrilateral: the bilinear map
        p.x = p0 * ((1.0 - xi) * (1.0 - eta) / 4.0) +
              p1 * ((1.0 + xi) * (1.0 - eta) / 4.0) +
              p2 * ((1.0 + xi) * (1.0 + eta) / 4.0) +
              p3 * ((1.0 - xi) * (1.0 + eta) / 4.0);
        p.dxi = p0 * (-(1.0 - eta) / 4.0) + p1 * ((1.0 - eta) / 4.0) +
                p2 * ((1.0 + eta) / 4.0) + p3 * (-(1.0 + eta) / 4.0);
        p.deta = p0 * (-(1.0 - xi) / 4.0) + p1 * (-(1.0 + xi) / 4.0) +
                 p2 * ((1.0 + xi) / 4.0) + p3 * ((1.0 - xi) / 4.0);
        // the pure second derivatives vanish; the mixed one is constant: a
        // non planar bilinear patch is curved in the mixed direction
        p.dxyeta = p0 * 0.25 - p1 * 0.25 + p2 * 0.25 - p3 * 0.25;
        return p;
      }
      // second-order quadrilateral: the biquadratic tensor map over the nine
      // nodes of the boundary face
      std::array<real, 3> lx{}, dlx{}, ddlx{};
      std::array<real, 3> ly{}, dly{}, ddly{};
      lagrange2Values(xi, lx, dlx, ddlx);
      lagrange2Values(eta, ly, dly, ddly);
      const auto node = [&](const int i, const int j) noexcept {
        const auto col = biquadraticColumn(i, j);
        if (col < 4) {
          return f.p[col];
        }
        if (col < 8) {
          return f.m[col - 4];
        }
        return f.center;
      };
      p.x = Point<3>{};
      p.dxi = Point<3>{};
      p.deta = Point<3>{};
      p.dxxi = Point<3>{};
      p.dxyeta = Point<3>{};
      p.detaeta = Point<3>{};
      for (auto i = 0; i != 3; ++i) {
        for (auto j = 0; j != 3; ++j) {
          const auto& xij = node(i, j);
          p.x = p.x + xij * (lx[i] * ly[j]);
          p.dxi = p.dxi + xij * (dlx[i] * ly[j]);
          p.deta = p.deta + xij * (lx[i] * dly[j]);
          p.dxxi = p.dxxi + xij * (ddlx[i] * ly[j]);
          p.dxyeta = p.dxyeta + xij * (dlx[i] * dly[j]);
          p.detaeta = p.detaeta + xij * (lx[i] * ddly[j]);
        }
      }
      return p;
    }  // end of evalPatch3D

    /*!
     * \brief clamp reference coordinates onto the triangle
     * \param[in, out] xi: first reference coordinate
     * \param[in, out] eta: second reference coordinate
     */
    void clampTriangle(real& xi, real& eta) noexcept {
      if (xi < real{}) xi = real{};
      if (eta < real{}) eta = real{};
      if (xi + eta > 1.0) {
        // shrink onto the edge xi + eta = 1
        const auto s = 0.5 * (xi + eta);
        if (s > 0.0) {
          xi /= 2.0 * s;
          eta /= 2.0 * s;
        }
      }
    }

    /*!
     * \brief clamp reference coordinates onto the square [-1, 1]^2
     * \param[in, out] xi: first reference coordinate
     * \param[in, out] eta: second reference coordinate
     */
    void clampSquare(real& xi, real& eta) noexcept {
      xi = std::clamp(xi, -1.0, 1.0);
      eta = std::clamp(eta, -1.0, 1.0);
    }

    /*!
     * \brief clamp reference coordinates onto the domain of a facet
     * \param[in] f: the facet
     * \param[in, out] xi: first reference coordinate
     * \param[in, out] eta: second reference coordinate
     */
    void clampDomain(const MeshFacet3D& f, real& xi, real& eta) noexcept {
      if (f.quad) {
        clampSquare(xi, eta);
      } else {
        clampTriangle(xi, eta);
      }
    }

    /*!
     * \brief true if the reference coordinates lie in the relative interior of
     * the domain of a facet
     * \param[in] f: the facet
     * \param[in] xi: first reference coordinate
     * \param[in] eta: second reference coordinate
     * \return true if the coordinates are strictly inside the domain, up to a
     * small tolerance which biases the edge classification towards the
     * quasi-Newton fallback, the safe direction
     */
    bool domainInterior(const MeshFacet3D& f,
                        const real xi,
                        const real eta) noexcept {
      constexpr const auto tol = real(1e-10);
      if (f.quad) {
        return (xi > -1.0 + tol) && (xi < 1.0 - tol) && (eta > -1.0 + tol) &&
               (eta < 1.0 - tol);
      }
      return (xi > tol) && (eta > tol) && (xi + eta < 1.0 - tol);
    }

    /*!
     * \brief closest point on a triangle to a point: the projection onto the
     * plane of the triangle, clamped onto the Voronoi regions of the corners
     * and of the edges (section 5.1.5 of the real-time collision rendering
     * literature)
     * \param[in] x: the query point, in the body frame
     * \param[in] a: first corner
     * \param[in] b: second corner
     * \param[in] c: third corner
     * \param[out] y: the closest point of the triangle
     * \param[out] interior: true if the closest point lies in the relative
     * interior of the triangle
     * \return the squared distance from the query point to the triangle
     */
    real closestPointTriangle(const Point<3>& x,
                              const Point<3>& a,
                              const Point<3>& b,
                              const Point<3>& c,
                              Point<3>& y,
                              bool& interior) noexcept {
      const Point<3> ab = b - a;
      const Point<3> ac = c - a;
      const Point<3> ap = x - a;
      const auto d1 = ab | ap;
      const auto d2 = ac | ap;
      // region of the corner a: both projections onto the edges fall outside
      if ((d1 <= 0.0) && (d2 <= 0.0)) {
        y = a;
        interior = false;
        return (x - y) | (x - y);
      }
      const Point<3> bp = x - b;
      const auto d3 = ab | bp;
      const auto d4 = ac | bp;
      // region of the corner b
      if ((d3 >= 0.0) && (d4 <= d3)) {
        y = b;
        interior = false;
        return (x - y) | (x - y);
      }
      const Point<3> cp = x - c;
      const auto d5 = ab | cp;
      const auto d6 = ac | cp;
      // region of the corner c
      if ((d6 >= 0.0) && (d5 <= d6)) {
        y = c;
        interior = false;
        return (x - y) | (x - y);
      }
      const auto vc = d1 * d4 - d3 * d2;
      // region of the edge ab
      if ((vc <= 0.0) && (d1 >= 0.0) && (d3 <= 0.0)) {
        const auto v = d1 / (d1 - d3);
        y = a + v * ab;
        interior = false;
        return (x - y) | (x - y);
      }
      const auto vb = d5 * d2 - d1 * d6;
      // region of the edge ac
      if ((vb <= 0.0) && (d2 >= 0.0) && (d6 <= 0.0)) {
        const auto w = d2 / (d2 - d6);
        y = a + w * ac;
        interior = false;
        return (x - y) | (x - y);
      }
      const auto va = d3 * d6 - d5 * d4;
      // region of the edge bc
      if ((va <= 0.0) && ((d4 - d3) >= 0.0) && ((d5 - d6) >= 0.0)) {
        const auto w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        y = b + w * (c - b);
        interior = false;
        return (x - y) | (x - y);
      }
      // region of the interior of the triangle: the projection falls inside
      // the triangle, its barycentric coordinates read (1 - v - w, v, w)
      const auto denominator = va + vb + vc;
      if (!(denominator > 0.0)) {
        // degenerate triangle: ruled out at the extraction, defensive guard
        y = a;
        interior = false;
        return (x - y) | (x - y);
      }
      const auto inv = 1.0 / denominator;
      const auto v = vb * inv;
      const auto w = vc * inv;
      y = a + v * ab + w * ac;
      // the closest point lies in the relative interior of the triangle when
      // the three barycentric coordinates are strictly positive, up to a small
      // relative tolerance which biases the edge classification towards the
      // quasi-Newton fallback, the safe direction
      constexpr const auto tol = real(1e-10);
      interior = (v > tol) && (w > tol) && (1.0 - v - w > tol);
      return (x - y) | (x - y);
    }  // end of closestPointTriangle

    /*!
     * \brief result of the closest-point search on a patch
     */
    struct Patch3DResult {
      //! \brief the closest point
      Point<3> y{};
      //! \brief squared distance from the query point to the patch
      real squared_distance = std::numeric_limits<real>::max();
      //! \brief true if the closest point lies in the relative interior
      bool interior = false;
      //! \brief first reference coordinate of the closest point
      real xi = real{};
      //! \brief second reference coordinate of the closest point
      real eta = real{};
    };

    /*!
     * \brief closest point on a flat patch to a point
     * \param[in] x: the query point, in the body frame
     * \param[in] f: the facet, flat (first-order boundary element)
     * \return the result of the search
     * \note a triangular facet is handled by the Voronoi algorithm; a
     * quadrilateral facet is split into the two triangles (p0, p1, p2) and
     * (p0, p2, p3), which keep the orientation of the element: for a planar
     * quadrilateral the split does not change the closest point, the two
     * triangles covering the quadrilateral
     */
    Patch3DResult closestPointFlatPatch(const Point<3>& x,
                                        const MeshFacet3D& f) noexcept {
      Patch3DResult best{};
      const auto consider = [&](const Point<3>& y, const bool interior,
                                const real xi, const real eta) noexcept {
        const Point<3> r = x - y;
        const auto e2 = r | r;
        // the first candidate is always accepted: the best squared distance
        // starts at the maximum representable value
        if (e2 < best.squared_distance) {
          best.y = y;
          best.squared_distance = e2;
          best.interior = interior;
          best.xi = xi;
          best.eta = eta;
        }
      };
      if (!f.quad) {
        Point<3> y{};
        auto interior = false;
        std::ignore = closestPointTriangle(x, f.p[0], f.p[1], f.p[2], y,
                                           interior);
        // the reference coordinates of the closest point: the projection onto
        // the plane of the corner triangle, recovered by the inverse map
        const Point<3> u1 = f.p[1] - f.p[0];
        const Point<3> u2 = f.p[2] - f.p[0];
        const Point<3> r = y - f.p[0];
        const auto h00 = u1 | u1;
        const auto h01 = u1 | u2;
        const auto h11 = u2 | u2;
        const auto det = h00 * h11 - h01 * h01;
        real xi{}, eta{};
        if (std::fabs(det) > 0.0) {
          xi = ((r | u1) * h11 - (r | u2) * h01) / det;
          eta = (-(r | u1) * h01 + (r | u2) * h00) / det;
        }
        consider(y, interior, xi, eta);
        return best;
      }
      // quadrilateral: the two triangles (p0, p1, p2) and (p0, p2, p3)
      for (const auto& t : {std::array<int, 3>{0, 1, 2},
                            std::array<int, 3>{0, 2, 3}}) {
        Point<3> y{};
        auto interior = false;
        std::ignore = closestPointTriangle(x, f.p[t[0]], f.p[t[1]], f.p[t[2]],
                                           y, interior);
        consider(y, interior, real{}, real{});
      }
      // recover the reference coordinates of the closest point over the
      // bilinear map of the corners: they initialize the Newton runs of the
      // second-order patch search
      if (best.squared_distance < std::numeric_limits<real>::max()) {
        real xi{}, eta{};
        for (auto it = 0; it != 8; ++it) {
          const auto p = evalPatch3D(f, xi, eta);
          const Point<3> r = p.x - best.y;
          const auto g0 = p.dxi | r;
          const auto g1 = p.deta | r;
          const auto h00 = p.dxi | p.dxi;
          const auto h01 = p.dxi | p.deta;
          const auto h11 = p.deta | p.deta;
          const auto det = h00 * h11 - h01 * h01;
          if (!(std::fabs(det) > 1e-14)) {
            break;
          }
          const auto dxi = -(h11 * g0 - h01 * g1) / det;
          const auto deta = -(-h01 * g0 + h00 * g1) / det;
          xi += dxi;
          eta += deta;
          clampSquare(xi, eta);
          if ((std::fabs(dxi) + std::fabs(deta)) < 1e-12) {
            break;
          }
        }
        best.xi = xi;
        best.eta = eta;
      }
      return best;
    }  // end of closestPointFlatPatch

    /*!
     * \brief closest point on a quadratic curve to a point
     * \param[in] q: the query point, in the body frame
     * \param[in] c0: first corner of the curve
     * \param[in] m: midside node of the curve
     * \param[in] c1: second corner of the curve
     * \return the parameter, the point and the squared distance of the closest
     * point
     * \note the curve is the Lagrange parabola going through c0 at t = 0, c1
     * at t = 1 and m at t = 1/2: x(t) = c0 + b t + a t^2 with
     * b = 4 m - 3 c0 - c1 and a = 2 c0 + 2 c1 - 4 m. The search is the one of
     * the two-dimensional segment, embedded in the ambient space: the
     * stationary points are the roots of a cubic, computed in closed form and
     * polished, and the minimum is taken over the roots lying in the open
     * segment, the two endpoints and the projection onto the chord
     */
    struct CurveResult {
      //! \brief parameter of the closest point
      real t = real{};
      //! \brief the closest point
      Point<3> y{};
      //! \brief squared distance from the query point to the curve
      real squared_distance = std::numeric_limits<real>::max();
    };

    CurveResult closestPointQuadraticCurve(const Point<3>& q,
                                           const Point<3>& c0,
                                           const Point<3>& m,
                                           const Point<3>& c1) noexcept {
      const Point<3> b = m * 4.0 - c0 * 3.0 - c1;
      const Point<3> a = c0 * 2.0 + c1 * 2.0 - m * 4.0;
      const Point<3> d = c0 - q;
      const auto A = real{2.0} * (a | a);
      const auto B = real{3.0} * (a | b);
      const auto C = real{2.0} * (a | d) + (b | b);
      const auto D = (d | b);
      CurveResult best{};
      const auto consider = [&](const real t) noexcept {
        const Point<3> y = c0 + b * t + a * t * t;
        const Point<3> r = q - y;
        const auto e2 = r | r;
        // the first candidate is always accepted: the best squared distance
        // starts at the maximum representable value
        if (e2 < best.squared_distance) {
          best.t = t;
          best.y = y;
          best.squared_distance = e2;
        }
      };
      consider(real{});
      consider(real{1.0});
      const Point<3> chord = c1 - c0;
      const auto l2 = chord | chord;
      if (l2 > 0.0) {
        consider(std::clamp(((q - c0) | chord) / l2, real{}, real{1.0}));
      }
      std::array<real, 3> roots{};
      const auto n = solveCubic(A, B, C, D, roots);
      if (n > 0) {
        for (auto k = 0; k != n; ++k) {
          real t = roots[k];
          for (auto it = 0; it != 3; ++it) {
            const auto gs = A * t * t * t + B * t * t + C * t + D;
            const auto dts = real{3.0} * A * t * t + real{2.0} * B * t + C;
            if (!(std::fabs(dts) > 0.0)) {
              break;
            }
            t -= gs / dts;
          }
          if ((t > real{}) && (t < real{1.0})) {
            consider(t);
          }
        }
      } else if (std::fabs(C) > 0.0) {
        const auto t = -D / C;
        if ((t > real{}) && (t < real{1.0})) {
          consider(t);
        }
      }
      return best;
    }  // end of closestPointQuadraticCurve

    /*!
     * \brief reference coordinates of a point of an edge of a facet
     * \param[in] f: the facet
     * \param[in] k: index of the edge, from the corner p[k] to the corner
     * p[k+1], the index being taken modulo the number of corners
     * \param[in] t: parameter of the point over the edge, in [0, 1]
     * \return the reference coordinates of the point
     */
    std::pair<real, real> edgeParams(const MeshFacet3D& f,
                                     const int k,
                                     const real t) noexcept {
      if (!f.quad) {
        switch (k) {
          case 0:
            return {t, real{}};
          case 1:
            return {1.0 - t, t};
          default:
            return {real{}, 1.0 - t};
        }
      }
      switch (k) {
        case 0:
          return {-1.0 + 2.0 * t, -1.0};
        case 1:
          return {1.0, -1.0 + 2.0 * t};
        case 2:
          return {1.0 - 2.0 * t, 1.0};
        default:
          return {-1.0, 1.0 - 2.0 * t};
      }
    }

    /*!
     * \brief reference coordinates of a corner of a facet
     * \param[in] f: the facet
     * \param[in] k: index of the corner
     * \return the reference coordinates of the corner
     */
    std::pair<real, real> cornerParams(const MeshFacet3D& f,
                                       const int k) noexcept {
      if (!f.quad) {
        switch (k) {
          case 0:
            return {real{}, real{}};
          case 1:
            return {1.0, real{}};
          default:
            return {real{}, 1.0};
        }
      }
      switch (k) {
        case 0:
          return {-1.0, -1.0};
        case 1:
          return {1.0, -1.0};
        case 2:
          return {1.0, 1.0};
        default:
          return {-1.0, 1.0};
      }
    }

    /*!
     * \brief result of a damped Newton run on a patch
     */
    struct NewtonResult {
      //! \brief first reference coordinate of the converged point
      real xi = real{};
      //! \brief second reference coordinate of the converged point
      real eta = real{};
      //! \brief squared distance at the converged point
      real squared_distance = std::numeric_limits<real>::max();
      //! \brief true if a stationary point of the squared distance was reached
      bool ok = false;
    };

    /*!
     * \brief damped Newton run on the squared distance over a patch
     * \param[in] f: the facet
     * \param[in] q: the query point, in the body frame
     * \param[in] xi0: first reference coordinate of the initial guess
     * \param[in] eta0: second reference coordinate of the initial guess
     * \return the result of the run
     * \note the iteration solves J^T (x - q) = 0, J being the Jacobian of the
     * patch, with the Hessian of the squared distance
     * J^T J + sum_k (x - q)_k x_,kk as the Newton matrix. The step is halved
     * until the squared distance decreases and the reference coordinates are
     * clamped onto the domain of the patch, so that the run cannot leave the
     * patch. The run stops at a stationary point (the gradient of the squared
     * distance vanishes), at a stuck iteration or after thirty iterations; a
     * curved patch may hold several stationary points, hence the closest-point
     * search runs the iteration from several initializations and keeps the
     * best stationary point lying in the relative interior of the patch
     */
    NewtonResult newtonPatch3D(const MeshFacet3D& f,
                               const Point<3>& q,
                               const real xi0,
                               const real eta0) noexcept {
      real xi = xi0;
      real eta = eta0;
      clampDomain(f, xi, eta);
      auto p = evalPatch3D(f, xi, eta);
      Point<3> r = p.x - q;
      auto g0 = p.dxi | r;
      auto g1 = p.deta | r;
      auto e2 = r | r;
      for (auto it = 0; it != 30; ++it) {
        const auto scale = std::max(real{1.0}, std::fabs(g0) + std::fabs(g1));
        if ((std::fabs(g0) < 1e-12 * scale) && (std::fabs(g1) < 1e-12 * scale)) {
          break;
        }
        // Newton matrix: J^T J + (x - q) . H_x
        const auto h00 = (p.dxi | p.dxi) + (r | p.dxxi);
        const auto h01 = (p.dxi | p.deta) + (r | p.dxyeta);
        const auto h11 = (p.deta | p.deta) + (r | p.detaeta);
        const auto det = h00 * h11 - h01 * h01;
        if (!(std::fabs(det) > 1e-14)) {
          break;  // singular Newton matrix: keep the best point found
        }
        const auto sxi = -(h11 * g0 - h01 * g1) / det;
        const auto seta = -(-h01 * g0 + h00 * g1) / det;
        // damped step: halved until the squared distance decreases
        auto step = real{1.0};
        auto accepted = false;
        for (auto k = 0; k != 30; ++k) {
          const real nx = xi + step * sxi;
          const real ne = eta + step * seta;
          real cx = nx;
          real ce = ne;
          clampDomain(f, cx, ce);
          auto pn = evalPatch3D(f, cx, ce);
          const Point<3> rn = pn.x - q;
          const auto e2n = rn | rn;
          if (e2n < e2) {
            xi = cx;
            eta = ce;
            p = pn;
            r = rn;
            g0 = p.dxi | r;
            g1 = p.deta | r;
            e2 = e2n;
            accepted = true;
            break;
          }
          step *= 0.5;
        }
        if (!accepted) {
          break;  // stuck: the current point is the best found
        }
      }
      NewtonResult res{};
      res.xi = xi;
      res.eta = eta;
      res.squared_distance = e2;
      const auto scale = std::max(real{1.0}, std::fabs(g0) + std::fabs(g1));
      res.ok = (std::fabs(g0) < 1e-10 * scale) && (std::fabs(g1) < 1e-10 * scale);
      return res;
    }  // end of newtonPatch3D

    /*!
     * \brief closest point on a second-order patch to a point
     * \param[in] x: the query point, in the body frame
     * \param[in] f: the facet, second-order (curved)
     * \return the result of the search
     * \note the closest point is the minimum over the candidate set made of
     * the exact minima over the edges of the patch (quadratic curves, see
     * closestPointQuadraticCurve) and over its corners, and the stationary
     * points of the squared distance found by damped Newton runs issued from
     * the flat-facet solution, from the center of the patch and from the
     * midpoints of its edges. The flat-facet solution lies within O(h^2) of
     * the curved solution, hence the Newton runs issued from it and from the
     * center of the patch cover the stationary point lying near the query
     * point; the global minimum is returned whenever it is reached by one of
     * the runs or lies on the boundary of the patch, the boundary minima
     * being computed exactly
     */
    Patch3DResult closestPointCurvedPatch(const Point<3>& x,
                                          const MeshFacet3D& f) noexcept {
      Patch3DResult best{};
      const auto consider = [&](const Point<3>& y, const bool interior,
                                const real xi, const real eta) noexcept {
        const Point<3> r = x - y;
        const auto e2 = r | r;
        // the first candidate is always accepted: the best squared distance
        // starts at the maximum representable value
        if (e2 < best.squared_distance) {
          best.y = y;
          best.squared_distance = e2;
          best.interior = interior;
          best.xi = xi;
          best.eta = eta;
        }
      };
      const auto nc = f.quad ? 4 : 3;
      // the flat-facet solution: its reference coordinates initialize the
      // Newton runs
      MeshFacet3D flat = f;
      flat.curved = false;
      const auto flatres = closestPointFlatPatch(x, flat);
      // boundary candidates: the edges and the corners, exactly
      for (auto k = 0; k != nc; ++k) {
        const auto e = closestPointQuadraticCurve(x, f.p[k], f.m[k],
                                                  f.p[(k + 1) % nc]);
        const auto [xi, eta] = edgeParams(f, k, e.t);
        consider(e.y, false, xi, eta);
      }
      for (auto k = 0; k != nc; ++k) {
        const auto [xi, eta] = cornerParams(f, k);
        consider(f.p[k], false, xi, eta);
      }
      // interior candidates: damped Newton runs
      std::vector<std::pair<real, real>> inits{};
      inits.push_back({flatres.xi, flatres.eta});
      if (f.quad) {
        inits.push_back({real{}, real{}});  // center of the patch
        inits.push_back({real{0.0}, -1.0});
        inits.push_back({1.0, real{}});
        inits.push_back({real{}, 1.0});
        inits.push_back({-1.0, real{}});  // midpoints of the edges
      } else {
        inits.push_back({1.0 / 3.0, 1.0 / 3.0});  // center of the patch
        inits.push_back({0.5, real{}});
        inits.push_back({0.5, 0.5});
        inits.push_back({real{}, 0.5});  // midpoints of the edges
      }
      for (const auto& [xi0, eta0] : inits) {
        const auto res = newtonPatch3D(f, x, xi0, eta0);
        if (res.ok && domainInterior(f, res.xi, res.eta)) {
          consider(evalPatch3D(f, res.xi, res.eta).x, true, res.xi, res.eta);
        }
      }
      return best;
    }  // end of closestPointCurvedPatch

    /*!
     * \brief closest point on a patch to a point, flat or second-order
     * \param[in] x: the query point, in the body frame
     * \param[in] f: the facet
     * \return the result of the search
     */
    Patch3DResult closestPointPatch3D(const Point<3>& x,
                                      const MeshFacet3D& f) noexcept {
      return f.curved ? closestPointCurvedPatch(x, f)
                      : closestPointFlatPatch(x, f);
    }

  }  // namespace

  std::vector<MeshFacet2D> extractMeshFacets2D(
      const mfem::Mesh& mesh,
      const std::vector<size_type>& boundary_attributes,
      const bool reverse_normals) {
    if (mesh.SpaceDimension() != 2) {
      raise("extractMeshFacets2D: the spatial dimension of the mesh is " +
            std::to_string(mesh.SpaceDimension()) +
            ", whereas two is expected");
    }
    std::vector<MeshFacet2D> facets;
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if (!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) {
        continue;
      }
      const auto geometry = mesh.GetBdrElementGeometry(i);
      if (geometry != mfem::Geometry::SEGMENT) {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " is not a segment: the two-dimensional rigid bodies are built "
              "from segments");
      }
      // the control points of the boundary element: all its nodes, in the
      // dof ordering of the mesh transformation, corner nodes first and
      // midside node last for a second-order segment. The second-order
      // geometry is read from the nodal grid function of the mesh, as in the
      // isoparametric machinery of the elastic side
      mfem::IsoparametricTransformation tr;
      mesh.GetBdrElementTransformation(i, &tr);
      const auto& pm = tr.GetPointMat();
      const auto nnodes = pm.Width();
      MeshFacet2D facet{};
      const auto column = [&pm](const int j) noexcept {
        return makePoint<2>(pm(0, j), pm(1, j));
      };
      if (nnodes == 2) {
        facet.p0 = column(0);
        facet.p1 = column(1);
      } else if (nnodes == 3) {
        facet.p0 = column(0);
        facet.p1 = column(1);
        facet.pm = column(2);
        facet.curved = true;
      } else {
        raise("extractMeshFacets2D: the boundary element " + std::to_string(i) +
              " holds " + std::to_string(nnodes) +
              " nodes: only first- and second-order segments are supported");
      }
      // normal of the segment: the boundary elements of a consistently
      // oriented mesh are oriented so that the direction from p0 to p1 leaves
      // the domain on the left, hence the outward normal reads (dy, -dx). For
      // a parabolic segment the tangent at the midside node is parallel to the
      // chord, so the normal of the chord is the normal at the midside node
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
      // the bounding box of the control points: the segment lies within the
      // convex hull of its control points, hence the bound is exact
      for (size_type k = 0; k != 2; ++k) {
        auto lo = std::min(facet.p0[k], facet.p1[k]);
        auto hi = std::max(facet.p0[k], facet.p1[k]);
        if (facet.curved) {
          lo = std::min(lo, facet.pm[k]);
          hi = std::max(hi, facet.pm[k]);
        }
        facet.lower[k] = lo;
        facet.upper[k] = hi;
      }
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
    std::vector<MeshFacet3D> facets;
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      if (!isSelected(mesh.GetBdrAttribute(i), boundary_attributes)) {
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
      // the control points of the boundary element: all its nodes, in the dof
      // ordering of the mesh transformation: corner nodes first, then the
      // midside nodes of the edges (p0, p1), (p1, p2), ... and, for a
      // second-order quadrilateral face, the interior node. A quadrilateral
      // face is kept as a single patch: splitting it into two triangles would
      // crease the surface along the diagonal
      mfem::IsoparametricTransformation tr;
      mesh.GetBdrElementTransformation(i, &tr);
      const auto& pm = tr.GetPointMat();
      const auto nnodes = pm.Width();
      MeshFacet3D facet{};
      facet.quad = (geometry == mfem::Geometry::SQUARE);
      const auto column = [&pm](const int j) noexcept {
        return makePoint<3>(pm(0, j), pm(1, j), pm(2, j));
      };
      if (!facet.quad) {
        if (nnodes == 3) {
          for (auto k = 0; k != 3; ++k) {
            facet.p[k] = column(k);
          }
        } else if (nnodes == 6) {
          for (auto k = 0; k != 3; ++k) {
            facet.p[k] = column(k);
            facet.m[k] = column(3 + k);
          }
          facet.curved = true;
        } else {
          raise("extractMeshFacets3D: the boundary element " +
                std::to_string(i) + " holds " + std::to_string(nnodes) +
                " nodes: only first- and second-order triangles are supported");
        }
      } else {
        if (nnodes == 4) {
          for (auto k = 0; k != 4; ++k) {
            facet.p[k] = column(k);
          }
        } else if (nnodes == 9) {
          for (auto k = 0; k != 4; ++k) {
            facet.p[k] = column(k);
            facet.m[k] = column(4 + k);
          }
          facet.center = column(8);
          facet.curved = true;
        } else {
          raise("extractMeshFacets3D: the boundary element " +
                std::to_string(i) + " holds " + std::to_string(nnodes) +
                " nodes: only first- and second-order quadrilaterals are "
                "supported");
        }
      }
      // normal of the patch: the right-hand rule over the tangent plane,
      // which points outward for a consistently oriented mesh. A first-order
      // quadrilateral is handled as the two triangles (p0, p1, p2) and
      // (p0, p2, p3) of issue #587, hence its normal reads the right-hand
      // rule over the first triangle: the bilinear map of the corners
      // degenerates at the center of the patch when the corners are not
      // stored in cyclic order, while the split does not
      Point<3> n{};
      if (!facet.curved && facet.quad) {
        const Point<3> e1 = facet.p[1] - facet.p[0];
        const Point<3> e2 = facet.p[2] - facet.p[0];
        n = cross_product(e1, e2);
      } else {
        const auto pc = evalPatch3D(facet,
                                    facet.quad ? real{0.0} : real{1.0 / 3.0},
                                    facet.quad ? real{0.0} : real{1.0 / 3.0});
        n = cross_product(pc.dxi, pc.deta);
      }
      const auto n_norm = norm(n);
      if (!(n_norm > 0.0)) {
        raise("extractMeshFacets3D: the boundary element " + std::to_string(i) +
              " is degenerate");
      }
      n /= n_norm;
      if (reverse_normals) {
        n = -n;
      }
      facet.normal = n;
      // the bounding box of the control points: the patch lies within the
      // convex hull of its control points, hence the bound is exact
      const auto nc = facet.quad ? 4 : 3;
      for (size_type k = 0; k != 3; ++k) {
        auto lo = facet.p[0][k];
        auto hi = facet.p[0][k];
        for (auto j = 1; j != nc; ++j) {
          lo = std::min(lo, facet.p[j][k]);
          hi = std::max(hi, facet.p[j][k]);
        }
        if (facet.curved) {
          const auto nm = facet.quad ? 4 : 3;
          for (auto j = 0; j != nm; ++j) {
            lo = std::min(lo, facet.m[j][k]);
            hi = std::max(hi, facet.m[j][k]);
          }
          if (facet.quad) {
            lo = std::min(lo, facet.center[k]);
            hi = std::max(hi, facet.center[k]);
          }
        }
        facet.lower[k] = lo;
        facet.upper[k] = hi;
      }
      facets.push_back(facet);
    }
    if (facets.empty()) {
      raise(
          "extractMeshFacets3D: no boundary facet extracted: check the "
          "identifiers of the boundary elements");
    }
    return facets;
  }  // end of extractMeshFacets3D

  real MeshFacetTraits<MeshFacet2D>::closestPoint(const Point<2>& x,
                                                  const MeshFacet2D& f,
                                                  Point<2>& y,
                                                  bool& interior) noexcept {
    const auto res = closestPointSegment2D(x, f);
    y = res.y;
    interior = res.interior;
    return res.squared_distance;
  }  // end of MeshFacetTraits<MeshFacet2D>::closestPoint

  MeshFacetQuery2D MeshFacetTraits<MeshFacet2D>::query(const Point<2>& x,
                                                       const MeshFacet2D& f)
      noexcept {
    MeshFacetQuery2D q{};
    const auto res = closestPointSegment2D(x, f);
    q.y = res.y;
    q.interior = res.interior;
    q.squared_distance = res.squared_distance;
    if (!f.curved) {
      // flat facet: the normal is the constant normal of the segment and the
      // curvature vanishes, as in the mesh-based rigid bodies of issue #587
      q.normal = f.normal;
      const Point<2> d = f.p1 - f.p0;
      const auto l = norm(d);
      q.tangent = (l > 0.0) ? d / l : Point<2>{};
      q.curvature = real{};
      return q;
    }
    // parabolic segment: the local frame at the closest point, which varies
    // along the segment
    const Point<2> xp = segment2DDeriv(f, res.s);
    const Point<2> xpp = segment2DDeriv2(f);
    const auto lp = norm(xp);
    if (!(lp > 0.0)) {
      // degenerate tangent: ruled out at the extraction, defensive guard
      q.normal = f.normal;
      return q;
    }
    const Point<2> tau = xp / lp;
    // the normal rotated by a right angle from the tangent follows the
    // orientation of the boundary element; the stored normal fixes the
    // orientation flag, reversed by the reverse_normals flag of the extraction
    const Point<2> n0 = makeVector<2>(tau[1], -tau[0]);
    const auto sigma = ((f.normal | n0) >= 0.0) ? 1.0 : -1.0;
    q.normal = n0 * sigma;
    q.tangent = tau;
    // the curvature reads (x' x x'') / |x'|^3, oriented as the normal: it is
    // positive for a convex body, as the principal curvatures of
    // EllipsoidRigidBody3D
    const auto cross = xp[0] * xpp[1] - xp[1] * xpp[0];
    q.curvature = sigma * cross / (lp * lp * lp);
    return q;
  }  // end of MeshFacetTraits<MeshFacet2D>::query

  real MeshFacetTraits<MeshFacet3D>::closestPoint(const Point<3>& x,
                                                  const MeshFacet3D& f,
                                                  Point<3>& y,
                                                  bool& interior) noexcept {
    const auto res = closestPointPatch3D(x, f);
    y = res.y;
    interior = res.interior;
    return res.squared_distance;
  }  // end of MeshFacetTraits<MeshFacet3D>::closestPoint

  MeshFacetQuery3D MeshFacetTraits<MeshFacet3D>::query(const Point<3>& x,
                                                       const MeshFacet3D& f)
      noexcept {
    MeshFacetQuery3D q{};
    const auto res = closestPointPatch3D(x, f);
    q.y = res.y;
    q.interior = res.interior;
    q.squared_distance = res.squared_distance;
    if (!f.curved) {
      // flat facet: the normal is the constant normal of the patch and the
      // curvatures vanish, as in the mesh-based rigid bodies of issue #587
      q.normal = f.normal;
      return q;
    }
    // second-order patch: the local frame at the closest point, from the
    // fundamental forms of the patch
    const auto p = evalPatch3D(f, res.xi, res.eta);
    auto n0 = cross_product(p.dxi, p.deta);
    const auto n_norm = norm(n0);
    const auto l1 = norm(p.dxi);
    if ((n_norm <= 0.0) || (l1 <= 0.0)) {
      // degenerate tangent plane: ruled out at the extraction, defensive guard
      q.normal = f.normal;
      return q;
    }
    n0 /= n_norm;
    // the stored normal fixes the orientation flag, reversed by the
    // reverse_normals flag of the extraction
    const auto sigma = ((f.normal | n0) >= 0.0) ? 1.0 : -1.0;
    const Point<3> n = n0 * sigma;
    q.normal = n;
    // orthonormal tangent basis: Gram-Schmidt over (x_xi, x_eta)
    const Point<3> e1 = p.dxi / l1;
    Point<3> e2p = p.deta - e1 * (p.deta | e1);
    const auto l2 = norm(e2p);
    if (!(l2 > 0.0)) {
      // degenerate tangent basis: defensive guard
      q.normal = f.normal;
      return q;
    }
    const Point<3> e2 = e2p / l2;
    // second fundamental form: II_ab = n . x_ab, in the reference basis and
    // then in the orthonormal basis, the tangent vectors reading
    // e1 = (1/l1, 0) and e2 = (-proj / (l1 l2), 1/l2) in the reference basis
    const auto II00 = n | p.dxxi;
    const auto II01 = n | p.dxyeta;
    const auto II11 = n | p.detaeta;
    const auto c10 = 1.0 / l1;
    const auto c20 = -(p.deta | e1) / (l1 * l2);
    const auto c21 = 1.0 / l2;
    const auto w00 = c10 * c10 * II00;
    const auto w01 = c10 * c20 * II00 + c10 * c21 * II01;
    const auto w11 = c20 * c20 * II00 + 2.0 * c20 * c21 * II01 + c21 * c21 * II11;
    // eigenvalues of the symmetric 2x2 Weingarten map, closed form: the
    // curvatures are the opposite of the eigenvalues of the second fundamental
    // form, so that they are positive for a convex body, as in
    // EllipsoidRigidBody3D
    const auto half_diff = (w00 - w11) / 2.0;
    const auto disc = std::sqrt(half_diff * half_diff + w01 * w01);
    const auto k1 = -((w00 + w11) / 2.0 + disc);
    const auto k2 = -((w00 + w11) / 2.0 - disc);
    q.curvature1 = k1;
    q.curvature2 = k2;
    // principal directions: eigenvectors of the 2x2 map, the one of the first
    // eigenvalue reading (w01, -k1 - w00)... the eigenvalue of the map
    // associated with k1 is -k1: the eigenvector reads (w01, -k1 - w00) up to
    // a scale. It vanishes when the map is diagonal and the eigenvalue
    // belongs to the largest diagonal entry
    auto f0 = w01;
    auto f1 = -k1 - w00;
    if ((tfel::math::ieee754::fpclassify(f0) == FP_ZERO) &&
        (tfel::math::ieee754::fpclassify(f1) == FP_ZERO)) {
      f0 = (w00 >= w11) ? 1.0 : 0.0;
      f1 = (w00 >= w11) ? 0.0 : 1.0;
    }
    const auto f_norm = std::hypot(f0, f1);
    f0 /= f_norm;
    f1 /= f_norm;
    // the second principal direction is orthogonal to the first
    const auto g0 = -f1;
    const auto g1 = f0;
    q.direction1 = e1 * f0 + e2 * f1;
    q.direction2 = e1 * g0 + e2 * g1;
    return q;
  }  // end of MeshFacetTraits<MeshFacet3D>::query

}  // end of namespace mfem_mgis