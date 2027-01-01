/*!
 * \file   tests/mechanics/RigidBodySignedDistanceTest.cxx
 * \brief  This file tests the signed distance, the normal and the Hessian of
 * the rigid bodies against exact values:
 *
 * 1. the ellipses and the ellipsoids, whatever their size: the points are built
 *    from a point of the surface and its normal;
 * 2. the Hessian of the distance to an ellipsoid at points which lie in a plane
 *    of symmetry, up to round-off errors;
 * 3. the bodies described by a mesh: sign of the distance when the closest
 *    point is a corner or an edge, partially selected boundary, surface limited
 *    by planes of symmetry, orientation;
 * 4. the extraction of the facets of a mesh which is moved, which contains an
 *    interface, and unknown boundary attributes;
 * 5. the smoothing of the normals of the bodies described by a mesh.
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/mesh/segment.hpp>
#include <mfem/mesh/triangle.hpp>
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipseRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/EllipsoidRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"

namespace mfem_mgis::unit_tests {

  constexpr auto pi = std::numbers::pi_v<real>;

  static void check(const bool b, const std::string_view msg, bool& success) {
    if (!b) {
      getErrorStream() << "RigidBodySignedDistanceTest: " << msg << "\n";
      success = false;
    }
  }  // end of check

  template <typename Function>
  static bool throws(const Function& f) {
    try {
      f();
    } catch (std::exception&) {
      return true;
    }
    return false;
  }  // end of throws

  /*!
   * \brief largest difference between the Hessian of the distance and the
   * symmetric part of the central differences of the normal
   */
  template <unsigned short N, typename Body>
  static real computeHessianError(const Body& b,
                                  const Point<N>& x,
                                  const real eps) {
    const auto h = b.distanceHessian(x, 0);
    if (!h.has_value()) {
      return std::numeric_limits<real>::infinity();
    }
    auto g = tfel::math::tmatrix<N, N, real>{};
    for (unsigned short j = 0; j != N; ++j) {
      auto xp = x;
      auto xm = x;
      xp[j] += eps;
      xm[j] -= eps;
      const Point<N> dn = b.normal(xp, 0) - b.normal(xm, 0);
      for (unsigned short i = 0; i != N; ++i) {
        g(i, j) = dn[i] / (2 * eps);
      }
    }
    auto e = real{};
    for (unsigned short i = 0; i != N; ++i) {
      for (unsigned short j = 0; j != N; ++j) {
        e = std::max(e, std::abs((*h)(i, j) - (g(i, j) + g(j, i)) / 2));
      }
    }
    return e;
  }  // end of computeHessianError

  /*!
   * \brief the distance and the normal at y + d n are d and n, y being a point
   * of the surface and n its normal, if d is greater than the opposite of the
   * smallest radius of curvature
   */
  static void checkEllipses(bool& success) {
    // the bodies may be described in millimeters, in meters, etc...
    for (const auto size : {1., 1e-3, 1e-6}) {
      const auto a = std::array<real, 2>{2 * size, size};
      const auto b2 = EllipseRigidBody2D(makePoint<2>(0., 0.), a,
                                         RigidBodyOrientation2D::Id(), {});
      const auto s = std::array<real, 3>{3 * size, 2 * size, size};
      const auto b3 = EllipsoidRigidBody3D(makePoint<3>(0., 0., 0.), s,
                                           RigidBodyOrientation3D::Id(), {});
      auto e = real{};
      auto en = real{};
      for (int i = 0; i != 24; ++i) {
        const auto t = 2 * pi * (i + 0.3) / 24;
        for (const auto r : {-0.2, 0., 1e-3, 2.}) {
          const auto d = r * size;
          auto n = makeVector<2>(std::cos(t) / a[0], std::sin(t) / a[1]);
          n /= norm(n);
          const Point<2> x =
              makePoint<2>(a[0] * std::cos(t), a[1] * std::sin(t)) + d * n;
          e = std::max(e, std::abs(b2.distance(x, 0) - d) / size);
          const Point<2> dn = b2.normal(x, 0) - n;
          en = std::max(en, static_cast<real>(norm(dn)));
          for (int j = 0; j != 6; ++j) {
            const auto p = pi * (j + 0.4) / 6;
            const auto y =
                std::array<real, 3>{std::sin(p) * std::cos(t),
                                    std::sin(p) * std::sin(t), std::cos(p)};
            auto n3 = makeVector<3>(y[0] / s[0], y[1] / s[1], y[2] / s[2]);
            n3 /= norm(n3);
            const Point<3> x3 =
                makePoint<3>(s[0] * y[0], s[1] * y[1], s[2] * y[2]) + d * n3;
            e = std::max(e, std::abs(b3.distance(x3, 0) - d) / size);
            const Point<3> dn3 = b3.normal(x3, 0) - n3;
            en = std::max(en, static_cast<real>(norm(dn3)));
          }
        }
      }
      check(e < 1e-12,
            "invalid distance to an ellipse of size " + std::to_string(size) +
                " (relative error " + std::to_string(e) + ")",
            success);
      check(en < 1e-12, "invalid normal of an ellipse", success);
    }
    // point of the largest axis, up to a round-off error, beyond the center of
    // curvature: the exact distance is -sqrt(1 - x^2 / 3)
    const auto b = EllipseRigidBody2D(makePoint<2>(0., 0.), {2., 1.},
                                      RigidBodyOrientation2D::Id(), {});
    check(std::abs(b.distance(makePoint<2>(-1.2, 1e-17), 0) +
                   std::sqrt(1 - 1.2 * 1.2 / 3)) < 1e-12,
          "invalid distance close to the largest axis of an ellipse", success);
  }  // end of checkEllipses

  static void checkEllipsoidHessian(bool& success) {
    for (const auto& a :
         {std::array<real, 3>{3, 2, 1}, std::array<real, 3>{2, 2, 1}}) {
      const auto b = EllipsoidRigidBody3D(makePoint<3>(0., 0., 0.), a,
                                          RigidBodyOrientation3D::Id(), {});
      auto e = real{};
      for (int i = 0; i != 60; ++i) {
        const auto t = 2 * pi * (i + 0.3) / 60;
        for (int k = 0; k != 3; ++k) {
          // the point is in the plane of symmetry x_k = 0, up to a round-off
          auto y = std::array<real, 3>{};
          y[k] = (i % 2 == 0) ? 1e-17 : -3e-17;
          y[(k + 1) % 3] = std::cos(t);
          y[(k + 2) % 3] = std::sin(t);
          for (const auto r : {1., 1.2}) {
            const auto x =
                makePoint<3>(r * a[0] * y[0], r * a[1] * y[1], r * a[2] * y[2]);
            e = std::max(e, computeHessianError<3>(b, x, 1e-5));
          }
        }
      }
      check(e < 1e-7,
            "invalid hessian in a plane of symmetry of an ellipsoid (error " +
                std::to_string(e) + ")",
            success);
    }
  }  // end of checkEllipsoidHessian

  /*!
   * \brief mesh of a polygon made of triangles sharing the point `c`. The
   * attribute of a side is its index, plus one
   * \param[in] p: vertices, in the counter-clockwise order
   */
  static mfem::Mesh buildPolygon(const std::vector<std::array<real, 2>>& p,
                                 const std::array<real, 2>& c) {
    const auto n = static_cast<int>(p.size());
    auto m = mfem::Mesh(2, n + 1, n, n, 2);
    for (const auto& v : p) {
      m.AddVertex(v[0], v[1]);
    }
    m.AddVertex(c[0], c[1]);
    for (int i = 0; i != n; ++i) {
      m.AddElement(new mfem::Triangle(i, (i + 1) % n, n, 1));
      m.AddBdrElement(new mfem::Segment(i, (i + 1) % n, i + 1));
    }
    m.FinalizeTopology();
    return m;
  }  // end of buildPolygon

  //! \brief brute force signed distance to a polygon
  static real computeDistance(const std::vector<std::array<real, 2>>& p,
                              const real x,
                              const real y) {
    auto d = std::numeric_limits<real>::max();
    auto is_inside = false;
    for (std::size_t i = 0; i != p.size(); ++i) {
      const auto& a = p[i];
      const auto& b = p[(i + 1) % p.size()];
      const auto u = std::array<real, 2>{b[0] - a[0], b[1] - a[1]};
      const auto s = std::clamp(
          ((x - a[0]) * u[0] + (y - a[1]) * u[1]) / (u[0] * u[0] + u[1] * u[1]),
          real{0}, real{1});
      d = std::min(d, std::hypot(x - a[0] - s * u[0], y - a[1] - s * u[1]));
      if ((a[1] > y) != (b[1] > y)) {
        is_inside ^= x < a[0] + (y - a[1]) / u[1] * u[0];
      }
    }
    return is_inside ? -d : d;
  }  // end of computeDistance

  /*!
   * \brief quarter of a concave surface limited by planes of symmetry: the
   * points of these planes which penetrate the body are not beside the surface
   */
  template <size_type N>
  static void checkPlanesOfSymmetry(bool& success) {
    // the face of attribute 1 of the grid becomes the surface of radius 1
    auto m = N == 2 ? mfem::Mesh::MakeCartesian2D(
                          4, 1, mfem::Element::QUADRILATERAL, false, 0.8, 1)
                    : mfem::Mesh::MakeCartesian3D(
                          4, 4, 1, mfem::Element::HEXAHEDRON, 0.8, 0.8, 1);
    for (int i = 0; i != m.GetNV(); ++i) {
      auto x = mfem::Vector(m.GetVertex(i), N);
      const auto r = 1 + x[N - 1];
      x[N - 1] = 1;
      x *= r / x.Norml2();
    }
    const auto b = [&m] {
      if constexpr (N == 2) {
        return MeshRigidBody2D(m, {1});
      } else {
        return MeshRigidBody3D(m, {1});
      }
    }();
    auto is_valid = true;
    for (const auto d : {0.005, 0.02, 0.05}) {
      for (int i = 0; i != (N == 2 ? 1 : 400); ++i) {
        auto x = Point<N>{};
        x[N - 1] = 1;
        if constexpr (N == 3) {
          x[i % 2] = 0.00175 * i;
        }
        x /= tfel::math::norm(x);
        const Point<N> x1 = (1 + d) * x;
        const Point<N> x2 = (0.98 - d) * x;
        is_valid =
            is_valid && (b.distance(x1, 0) < 0) && (b.distance(x2, 0) > 0);
      }
    }
    check(is_valid,
          "wrong sign of the distance near a plane of symmetry in dimension " +
              std::to_string(N),
          success);
    // a point which is really beside the surface
    auto x = Point<N>{};
    x[0] = -0.1;
    x[N - 1] = 1.05;
    check(b.distance(x, 0) > 0, "invalid distance beside a concave surface",
          success);
  }  // end of checkPlanesOfSymmetry

  /*!
   * \brief lower face and chamfer of a punch, without its sides: the points
   * beside the punch are outside the body
   */
  static void checkOpenPunch(bool& success) {
    const auto b = MeshRigidBody2D(
        buildPolygon({{-0.35, 0.35}, {0, 0}, {1, 0}, {1, 2}, {-0.35, 2}},
                     {0.4, 1}),
        {1, 2});
    for (const auto d : {0.01, 0.03, 0.05, 0.1}) {
      check(b.distance(makePoint<2>(1 + d, 0.1), 0) > 0,
            "a point beside a punch is inside the body", success);
      check(b.distance(makePoint<2>(1 - d, 0.1), 0) < 0,
            "a point above the lower face of a punch is outside the body",
            success);
    }
    // a node of a plane of symmetry x = 1, up to the round-off errors
    check(b.distance(makePoint<2>(1 + 1e-9, 0.1), 0) < 0,
          "a point above the border of a punch is outside the body", success);
  }  // end of checkOpenPunch

  static void checkMeshes(bool& success) {
    struct Polygon {
      std::string name;
      std::vector<std::array<real, 2>> p;
      std::array<real, 2> c;
    };
    for (const auto& [name, p, c] :
         {Polygon{"square", {{0, 0}, {1, 0}, {1, 1}, {0, 1}}, {0.5, 0.5}},
          Polygon{"wedge", {{0, 0}, {0.2, 1}, {-0.2, 1}}, {0, 0.7}},
          Polygon{
              "trapezoid", {{-0.4, 0}, {0.4, 0}, {1, 1}, {-1, 1}}, {0, 0.5}},
          Polygon{"notch",
                  {{-1, 0}, {-0.2, 0}, {0, 0.8}, {0.2, 0}, {1, 0}, {0, 2}},
                  {0, 1}}}) {
      const auto b = MeshRigidBody2D(buildPolygon(p, c));
      auto e = real{};
      for (int i = 0; i != 60; ++i) {
        for (int j = 0; j != 60; ++j) {
          const auto x = -2.03 + 4.1 * i / 60;
          const auto y = -1.52 + 5.1 * j / 60;
          e = std::max(e, std::abs(b.distance(makePoint<2>(x, y), 0) -
                                   computeDistance(p, x, y)));
        }
      }
      check(e < 1e-13,
            "invalid distance to the " + name + " (error " + std::to_string(e) +
                ")",
            success);
    }
    // points aligned with a side of a square, up to a round-off error, below
    // its lower side. The normal is the gradient of the distance
    const auto square =
        buildPolygon({{0, 0}, {1, 0}, {1, 1}, {0, 1}}, {.5, .5});
    const auto b = MeshRigidBody2D(square);
    for (const auto x : {std::nextafter(real{1}, real{0}), real{1},
                         std::nextafter(real{1}, real{2})}) {
      const auto p = makePoint<2>(x, -0.5);
      check(std::abs(b.distance(p, 0) - 0.5) < 1e-14,
            "invalid distance below a side", success);
      const auto n = b.normal(p, 0);
      check((std::abs(n[0]) < 1e-14) && (std::abs(n[1] + 1) < 1e-14),
            "invalid normal below a side", success);
    }
    const auto n = b.normal(makePoint<2>(1.3, -0.4), 0);
    check((std::abs(n[0] - 0.6) < 1e-14) && (std::abs(n[1] + 0.8) < 1e-14),
          "the normal is not the gradient of the distance", success);
    // only the lower side is selected: the points beside the square are outside
    const auto lower_side = MeshRigidBody2D(square, {1});
    for (const auto y : {-1e-3, 1e-3, 0.5}) {
      check(std::abs(lower_side.distance(makePoint<2>(3., y), 0) -
                     std::hypot(2., y)) < 1e-14,
            "invalid distance to an open surface", success);
    }
    check(std::abs(lower_side.distance(makePoint<2>(0.4, 1e-3), 0) + 1e-3) <
              1e-14,
          "invalid distance behind an open surface", success);
    // tetrahedron (0,0,0), (1,0,0), (0,1,0), (0,0,1): the angles between the
    // faces are lower than 90 degrees
    auto m = mfem::Mesh(3, 4, 1, 0, 3);
    m.AddVertex(0, 0, 0);
    m.AddVertex(1, 0, 0);
    m.AddVertex(0, 1, 0);
    m.AddVertex(0, 0, 1);
    m.AddTet(0, 1, 2, 3);
    m.FinalizeTopology();
    m.Finalize(false, true);
    const auto tetrahedron = MeshRigidBody3D(m);
    auto is_valid = true;
    for (int i = 0; i != 20 * 20 * 20; ++i) {
      const auto x = -1.03 + 3. * (i % 20) / 20;
      const auto y = -1.02 + 3. * ((i / 20) % 20) / 20;
      const auto z = -1.01 + 3. * (i / 400) / 20;
      const auto is_inside = (x > 0) && (y > 0) && (z > 0) && (x + y + z < 1);
      const auto d = tetrahedron.distance(makePoint<3>(x, y, z), 0);
      is_valid = is_valid && (is_inside == (d < 0));
    }
    check(is_valid, "invalid sign of the distance to a tetrahedron", success);
    // closest point on an edge, then on a corner
    const auto s = std::sqrt(0.5);
    const auto n1 = tetrahedron.normal(makePoint<3>(0.5, -1., -1.), 0);
    check((std::abs(n1[0]) < 1e-14) && (std::abs(n1[1] + s) < 1e-14) &&
              (std::abs(n1[2] + s) < 1e-14),
          "invalid normal at an edge of a tetrahedron", success);
    check(std::abs(tetrahedron.distance(makePoint<3>(4., 0., -4.), 0) - 5) <
              1e-14,
          "invalid distance to a corner of a tetrahedron", success);
  }  // end of checkMeshes

  static void checkExtraction(bool& success) {
    const auto p =
        std::vector<std::array<real, 2>>{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    // the nodes of the mesh are moved, not its vertices
    auto moved = buildPolygon(p, {0.5, 0.5});
    moved.SetCurvature(1);
    moved.Transform([](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y += 10;
    });
    check(
        std::abs(MeshRigidBody2D(moved).distance(makePoint<2>(10.5, 11.5), 0) -
                 0.5) < 1e-12,
        "invalid distance to a mesh which has been moved", success);
    // the diagonal is an interface between two materials
    auto m = mfem::Mesh(2, 4, 2, 5, 2);
    for (const auto& v : p) {
      m.AddVertex(v[0], v[1]);
    }
    m.AddElement(new mfem::Triangle(0, 1, 2, 1));
    m.AddElement(new mfem::Triangle(0, 2, 3, 2));
    for (int i = 0; i != 4; ++i) {
      m.AddBdrElement(new mfem::Segment(i, (i + 1) % 4, 1));
    }
    m.AddBdrElement(new mfem::Segment(0, 2, 9));
    m.FinalizeTopology();
    for (const auto x : {0.48, 0.52}) {
      check(std::abs(MeshRigidBody2D(m).distance(makePoint<2>(x, 1 - x), 0) +
                     0.48) < 1e-14,
            "an internal interface must be ignored", success);
    }
    check(throws([&m] { MeshRigidBody2D(m, {1, 77}); }),
          "an unknown boundary attribute must be refused", success);
    // the orientation of one side is reversed
    auto reversed = mfem::Mesh(2, 4, 2, 4, 2);
    for (const auto& v : p) {
      reversed.AddVertex(v[0], v[1]);
    }
    reversed.AddElement(new mfem::Triangle(0, 1, 2, 1));
    reversed.AddElement(new mfem::Triangle(0, 2, 3, 1));
    for (int i = 0; i != 3; ++i) {
      reversed.AddBdrElement(new mfem::Segment(i, i + 1, 1));
    }
    reversed.AddBdrElement(new mfem::Segment(0, 3, 1));
    reversed.FinalizeTopology();
    check(throws([&reversed] { MeshRigidBody2D{reversed}; }),
          "an inconsistent orientation must be refused", success);
  }  // end of checkExtraction

  static void checkSmoothing(bool& success) {
    // half of a regular polygon of 32 sides, closed by its diameter
    constexpr auto n = 16;
    auto p = std::vector<std::array<real, 2>>{};
    for (int i = 0; i != n + 1; ++i) {
      p.push_back({std::cos(pi * i / n), std::sin(pi * i / n)});
    }
    const auto file = std::string{"RigidBodySignedDistanceTest-polygon.mesh"};
    {
      auto f = std::ofstream(file);
      f.precision(17);
      buildPolygon(p, {0, 0.3}).Print(f);
    }
    const auto build = [&file](const real angle) {
      auto ctx = Context{};
      auto b = RigidBodyFactory::get().generate(
          ctx, "Mesh",
          Parameters{{"MeshFileName", file}, {"SmoothingAngle", angle}});
      if (!b) {
        mgis::raise(ctx.getErrorMessage());
      }
      return *b;
    };
    for (const auto angle : {-1., 120.}) {
      check(throws([&build, angle] { build(angle); }),
            "an invalid smoothing angle must be refused", success);
    }
    try {
      const auto facets = build(0);
      const auto smoothed = build(20);
      const auto r = std::cos(pi / (2 * n));
      auto e = real{};
      auto eh = real{};
      for (int i = 1; i != n; ++i) {
        // on both sides of a corner
        const auto t = pi * i / n;
        for (const auto dt : {-1e-7, 1e-7}) {
          const auto x = makePoint<2>(std::cos(t + dt), std::sin(t + dt));
          const Point<2> dn =
              smoothed.normal(x, 0) - makePoint<2>(std::cos(t), std::sin(t));
          e = std::max(e, static_cast<real>(norm(dn)));
          const Point<2> df =
              facets.normal(x, 0) - makePoint<2>(std::cos(t), std::sin(t));
          check(std::abs(norm(df) - 2 * std::sin(pi / (4 * n))) < 1e-6,
                "the normal must not be smoothed by default", success);
        }
        // within a facet
        const auto t2 = pi * (i + 0.3) / n;
        const auto x2 = makePoint<2>(r * std::cos(t2), r * std::sin(t2));
        eh = std::max(eh, computeHessianError<2>(smoothed, x2, 1e-6));
        check(
            std::abs(smoothed.distance(x2, 0) - facets.distance(x2, 0)) < 1e-15,
            "the smoothing must not modify the distance", success);
      }
      check(e < 1e-6, "the smoothed normal is discontinuous", success);
      check(eh < 1e-7, "invalid hessian of a smoothed surface", success);
      // the edge between the diameter and the arc is kept
      const auto nl = smoothed.normal(makePoint<2>(0.99, 1e-3), 0);
      check((std::abs(nl[0]) < 1e-14) && (std::abs(nl[1] + 1) < 1e-14),
            "the edges of the body must not be smoothed", success);
    } catch (std::exception& e) {
      check(false, e.what(), success);
    }
  }  // end of checkSmoothing

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  mfem_mgis::initialize(argc, argv);
  auto success = true;
  checkEllipses(success);
  checkEllipsoidHessian(success);
  checkMeshes(success);
  checkPlanesOfSymmetry<2>(success);
  checkPlanesOfSymmetry<3>(success);
  checkOpenPunch(success);
  checkExtraction(success);
  checkSmoothing(success);
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
