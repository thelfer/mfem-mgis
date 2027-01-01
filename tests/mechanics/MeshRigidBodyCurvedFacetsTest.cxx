/*!
 * \file   tests/mechanics/MeshRigidBodyCurvedFacetsTest.cxx
 * \brief  Checks of the rigid bodies described by a mesh of second order:
 *
 * 1. the distance to an ellipse and to an ellipsoid, against a dense sampling
 * of the boundary elements of the mesh, which does not use the facets;
 * 2. the independence of the results on the units;
 * 3. the independence of the results on the representation of the nodes:
 *    continuous or discontinuous nodal function, Lagrange or Bernstein basis;
 * 4. the normal and the Hessian, against finite differences of the distance and
 *    of the normal, with or without smoothing, and the reversed normals;
 * 5. the sign of the distance near sharp curved edges;
 * 6. the projection on strongly curved facets, and their bounding boxes, and on
 *    an almost straight one;
 * 7. two facets which have the same corners, and a periodic mesh;
 * 8. a body which has a plane face and a smoothed one;
 * 9. a surface which is not closed, and a convex or concave one which is
 * limited by planes of symmetry;
 * 10. the meshes which are not supported;
 * 11. the quadrilaterals of first order which are not plane.
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/gridfunc.hpp>
#include <mfem/mesh/mesh.hpp>
#include <mfem/mesh/tetrahedron.hpp>
#include <mfem/mesh/triangle.hpp>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string& msg, bool& success) {
    if (!b) {
      getErrorStream() << "MeshRigidBodyCurvedFacetsTest: " << msg << "\n";
      success = false;
    }
  }  // end of check

  template <size_type N>
  using RigidBody =
      std::conditional_t<N == 2, MeshRigidBody2D, MeshRigidBody3D>;

  //! \brief semi-axes of the ellipse and of the ellipsoid, for a unit size
  static constexpr auto axes = std::array<real, 3>{1, 0.8, 0.6};

  //! \brief rotate the first two coordinates, so that the facets are not
  //! aligned with the axes
  template <typename VectorType>
  static void rotate(VectorType& x) {
    const auto c = std::cos(0.3);
    const auto s = std::sin(0.3);
    const auto x0 = x[0];
    x[0] = c * x0 - s * x[1];
    x[1] = s * x0 + c * x[1];
  }  // end of rotate

  /*!
   * \brief mesh of an ellipse or of an ellipsoid
   * \param[in] type: type of the elements
   * \param[in] order: order of the mesh
   * \param[in] discontinuous: discontinuous nodal function
   * \param[in] size: scaling factor
   */
  static mfem::Mesh buildEllipsoid(const mfem::Element::Type type,
                                   const int order,
                                   const bool discontinuous,
                                   const real size) {
    const auto dim = (type == mfem::Element::QUADRILATERAL) ||
                             (type == mfem::Element::TRIANGLE)
                         ? 2
                         : 3;
    auto m = dim == 2 ? mfem::Mesh::MakeCartesian2D(3, 3, type, true, 2., 2.)
                      : mfem::Mesh::MakeCartesian3D(2, 2, 2, type, 2., 2., 2.);
    m.SetCurvature(order, discontinuous);
    m.Transform([dim, size](const mfem::Vector& x, mfem::Vector& y) {
      // the cube [-1, 1]^dim is mapped to the unit ball
      auto X = std::array<real, 3>{};
      auto n = real{};
      auto n2 = real{};
      for (int i = 0; i != dim; ++i) {
        X[i] = x[i] - 1;
        n = std::max(n, std::abs(X[i]));
        n2 += X[i] * X[i];
      }
      const auto w = n2 > 0 ? n / std::sqrt(n2) : 0;
      for (int i = 0; i != dim; ++i) {
        X[i] *= size * axes[i] * w;
      }
      rotate(X);
      y.SetSize(dim);
      for (int i = 0; i != dim; ++i) {
        y[i] = X[i];
      }
    });
    return m;
  }  // end of buildEllipsoid

  //! \brief points at a distance to the ellipsoid lower than 0.2 times its size
  template <size_type N>
  static std::vector<Point<N>> getPoints(const int n) {
    auto generator = std::mt19937{};
    auto normal = std::normal_distribution<real>{};
    auto shift = std::uniform_real_distribution<real>{-0.15, 0.2};
    auto points = std::vector<Point<N>>{};
    for (int i = 0; i != n; ++i) {
      auto u = Point<N>{};
      for (size_type d = 0; d != N; ++d) {
        u[d] = normal(generator);
      }
      u /= tfel::math::norm(u);
      const auto r = 1 + shift(generator);
      for (size_type d = 0; d != N; ++d) {
        u[d] *= r * axes[d];
      }
      rotate(u);
      points.push_back(u);
    }
    return points;
  }  // end of getPoints

  /*!
   * \brief strongly curved facets: the closest point is not further than any
   * point of a sampling of the facet, the tangent plane at this point is
   * orthogonal to the direction of the projection, and the bounding box
   * contains the facet
   */
  template <size_type N>
  static void checkRandomFacets(bool& success) {
    using Facet = std::conditional_t<N == 2, MeshFacet2D, MeshFacet3D>;
    using traits = MeshFacetTraits<Facet>;
    constexpr const auto np = N == 2 ? 200 : 30;
    auto generator = std::mt19937{};
    auto values = std::uniform_real_distribution<real>{-0.25, 0.25};
    auto errors = std::array<real, 3>{};
    for (int i = 0; i != 100; ++i) {
      const auto make = [&](const real x0, const real x1) {
        auto x = Point<N>{};
        x[0] = x0 + values(generator);
        x[1] = (N == 2 ? 0 : x1) + values(generator);
        if constexpr (N == 3) {
          x[2] = 2 * values(generator);
        }
        return x;
      };
      auto f = Facet{};
      f.curved = true;
      const auto quad = (N == 3) && (i % 2 == 0);
      if constexpr (N == 2) {
        f.p0 = make(-1, 0);
        f.p1 = make(1, 0);
        f.pm = make(0, 0);
      } else if (quad) {
        f.quad = true;
        f.p = {make(-1, -1), make(1, -1), make(1, 1), make(-1, 1)};
        f.m = {make(0, -1), make(1, 0), make(0, 1), make(-1, 0)};
        f.center = make(0, 0);
      } else {
        f.p = {make(-1, -1), make(1, -1), make(-1, 1), Point<N>{}};
        f.m = {make(0, -1), make(0, 0), make(-1, 0), Point<N>{}};
      }
      if (i % 5 == 0) {
        // edges which are straight
        if constexpr (N == 2) {
          f.pm = (f.p0 + f.p1) / 2;
        } else {
          const auto n = traits::getNumberOfCorners(f);
          f.center = Point<N>{};
          for (int k = 0; k != n; ++k) {
            f.m[k] = (f.p[k] + f.p[(k + 1) % n]) / 2;
            f.center += f.p[k] / n;
          }
        }
      }
      traits::computeBounds(f);
      auto samples = std::vector<Point<N>>{};
      for (int j = 0; j != np + 1; ++j) {
        for (int k = 0; k != (N == 2 ? 1 : (quad ? np + 1 : np + 1 - j)); ++k) {
          auto c = std::array<real, N - 1>{};
          c[0] = static_cast<real>(j) / np;
          if constexpr (N == 3) {
            c[1] = static_cast<real>(k) / np;
          }
          const auto g = traits::computeGeometry(f, c);
          samples.push_back(g.point);
          for (size_type d = 0; d != N; ++d) {
            errors[2] = std::max(
                {errors[2], f.lower[d] - g.point[d], g.point[d] - f.upper[d]});
          }
        }
      }
      for (int j = 0; j != 20; ++j) {
        const Point<N> x = 4 * make(0, 0);
        const auto r = traits::project(x, f);
        auto d = std::numeric_limits<real>::max();
        for (const auto& p : samples) {
          d = std::min(d, tfel::math::norm(Point<N>(p - x)));
        }
        errors[0] = std::max(errors[0], std::sqrt(r.squared_distance) - d);
        if (r.interior) {
          const auto g = traits::computeGeometry(f, r.coordinates);
          const Point<N> v = x - r.point;
          for (const auto& t : g.tangents) {
            errors[1] = std::max(errors[1], std::abs(v | t));
          }
        }
      }
    }
    check((errors[0] < 1e-12) && (errors[1] < (N == 2 ? 1e-12 : 1e-9)) &&
              (errors[2] < 1e-14),
          "invalid projection or invalid box of a curved facet in dimension " +
              std::to_string(N) + ": " + std::to_string(errors[0]) + " " +
              std::to_string(errors[1]) + " " + std::to_string(errors[2]),
          success);
  }  // end of checkRandomFacets

  /*!
   * \brief cylinder made of two facets, which have the same corners: their
   * curved edges are not shared
   */
  static void checkHalfCylinders(bool& success) {
    using traits = MeshFacetTraits<MeshFacet3D>;
    auto facets = std::vector<MeshFacet3D>{};
    for (const auto side : {1, -1}) {
      auto f = MeshFacet3D{};
      f.curved = true;
      f.quad = true;
      f.p = {makePoint<3>(side, 0, 0), makePoint<3>(-side, 0, 0),
             makePoint<3>(-side, 0, 1), makePoint<3>(side, 0, 1)};
      f.m = {makePoint<3>(0, side, 0), makePoint<3>(-side, 0, 0.5),
             makePoint<3>(0, side, 1), makePoint<3>(side, 0, 0.5)};
      f.center = makePoint<3>(0, side, 0.5);
      f.normal = makePoint<3>(0, side, 0);
      traits::computeBounds(f);
      facets.push_back(f);
    }
    auto tree = MeshFacetTree<MeshFacet3D>{};
    tree.build(facets);
    check((tree.closest(facets, makePoint<3>(0.1, 0.1, 0.5)).signed_distance <
           -0.7) &&
              (tree.closest(facets, makePoint<3>(1.3, 0, 0.5)).signed_distance >
               0.29) &&
              (tree.closest(facets, makePoint<3>(0.9, 0, 0.5)).signed_distance <
               -0.08),
          "invalid distance to a cylinder made of two facets", success);
    // the cylinder is open: its lower edges are not shared
    check(
        tree.closest(facets, makePoint<3>(0.6, 0.4, -0.2)).signed_distance > 0,
        "invalid distance beside a cylinder made of two facets", success);
  }  // end of checkHalfCylinders

  /*!
   * \brief periodic mesh, whose vertices have two positions, which are not
   * exactly the same for all the elements
   */
  static void checkPeriodicMesh(bool& success) {
    const auto grid = mfem::Mesh::MakeCartesian3D(
        6, 3, 3, mfem::Element::HEXAHEDRON, 0.7, 1, 1);
    auto m = mfem::Mesh::MakePeriodic(
        grid, grid.CreatePeriodicVertexMapping({mfem::Vector({0.7, 0., 0.})}));
    m.SetCurvature(2, true);
    m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y[2] += 0.05 * std::cos(15 * x[1]);
    });
    auto generator = std::mt19937{};
    auto noise = std::uniform_real_distribution<real>{-1e-15, 1e-15};
    auto& nodes = *(m.GetNodes());
    for (int i = 0; i != nodes.Size(); ++i) {
      nodes[i] += noise(generator);
    }
    const auto b = MeshRigidBody3D(m);
    auto n = int{};
    for (int i = 0; i != 2000; ++i) {
      const auto x = makePoint<3>(0.36 * (i % 2) + 0.33 * (i % 41) / 41 + 0.005,
                                  0.2 + 0.6 * i / 2000, 0.85);
      n += (b.distance(x, 0) > 0) ? 1 : 0;
    }
    check(n == 0,
          "wrong sign of the distance to a periodic mesh for " +
              std::to_string(n) + " points",
          success);
  }  // end of checkPeriodicMesh

  /*!
   * \brief half of a disc or of a ball, whose surface is smoothed: the normal
   * is not modified on the plane face, and is close to the one of the circle or
   * of the sphere on the curved one
   */
  template <size_type N>
  static void checkSmoothedHalfBall(bool& success) {
    const auto n = std::array<int, 3>{6, 3, 6};
    auto m = N == 2 ? mfem::Mesh::MakeCartesian2D(
                          n[0], n[1], mfem::Element::QUADRILATERAL, false, 2, 1)
                    : mfem::Mesh::MakeCartesian3D(
                          n[0], n[1], n[2], mfem::Element::HEXAHEDRON, 2, 1, 2);
    m.SetCurvature(2);
    m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y[0] -= 1;
      if constexpr (N == 3) {
        y[2] -= 1;
      }
      const auto l = y.Norml2();
      y *= l > 0 ? y.Normlinf() / l : 0;
    });
    const auto b =
        RigidBody<N>(m, std::vector<size_type>{}, false, std::nullopt, 0.6);
    auto generator = std::mt19937{};
    auto values = std::uniform_real_distribution<real>{-1, 1};
    auto errors = std::array<real, 3>{};
    for (int i = 0; i != 2000; ++i) {
      auto u = Point<N>{};
      for (size_type d = 0; d != N; ++d) {
        u[d] = values(generator);
      }
      auto x = u;
      x[1] = -0.05 * std::abs(u[1]);
      auto e = Point<N>{};
      e[1] = -1;
      if (tfel::math::norm(x) < 0.99) {
        const Point<N> dn = b.normal(x, 0) - e;
        errors[0] = std::max(errors[0], tfel::math::norm(dn));
      }
      u /= tfel::math::norm(u);
      if (u[1] > 0.02) {
        const Point<N> dn = b.normal(Point<N>(1.05 * u), 0) - u;
        errors[1] = std::max(errors[1], tfel::math::norm(dn));
      }
      // the closest point belongs to the edge between the two faces, which is
      // not smoothed
      auto p = u;
      p[1] = 0;
      p /= tfel::math::norm(p);
      auto a = Point<N>(0.8 * p);
      a[1] = -0.6;
      const Point<N> dn = b.normal(Point<N>(p + 0.1 * a), 0) - a;
      errors[2] = std::max(errors[2], tfel::math::norm(dn));
    }
    check((errors[0] < 1e-12) && (errors[1] < 0.03) && (errors[2] < 0.03),
          "invalid smoothed normal in dimension " + std::to_string(N) + ": " +
              std::to_string(errors[0]) + " " + std::to_string(errors[1]) +
              " " + std::to_string(errors[2]),
          success);
  }  // end of checkSmoothedHalfBall

  template <size_type N>
  static void checkEllipsoid(bool& success,
                             const mfem::Element::Type type,
                             const std::string& name) {
    const auto points = getPoints<N>(400);
    const auto mesh = buildEllipsoid(type, 2, false, 1);
    const auto reference = RigidBody<N>(mesh);
    // dense sampling of the boundary elements, and a few points of each of
    // them, including points of its edges
    auto samples = std::vector<Point<N>>{};
    auto surface_points = std::vector<Point<N>>{};
    {
      auto t = mfem::IsoparametricTransformation{};
      constexpr const auto n = 60;
      for (int i = 0; i != mesh.GetNBE(); ++i) {
        mesh.GetBdrElementTransformation(i, &t);
        const auto is_triangle =
            mesh.GetBdrElementGeometry(i) == mfem::Geometry::TRIANGLE;
        for (int j = 0; j != n + 1; ++j) {
          const auto nk = N == 2 ? 0 : (is_triangle ? n - j : n);
          for (int k = 0; k != nk + 1; ++k) {
            auto ip = mfem::IntegrationPoint{};
            ip.Set2(static_cast<real>(j) / n, static_cast<real>(k) / n);
            auto y = mfem::Vector{};
            t.Transform(ip, y);
            auto p = Point<N>{};
            for (size_type d = 0; d != N; ++d) {
              p[d] = y[d];
            }
            samples.push_back(p);
            if ((j % 20 == 0) && (k % 20 == 0)) {
              surface_points.push_back(p);
            }
          }
        }
      }
    }
    auto errors = std::array<real, 2>{};
    for (const auto& x : points) {
      auto d = std::numeric_limits<real>::max();
      for (const auto& p : samples) {
        d = std::min(d, tfel::math::norm(Point<N>(x - p)));
      }
      const auto e = d - std::abs(reference.distance(x, 0));
      // the samples belong to the facets, hence they can not be closer
      errors[0] = std::max(errors[0], -e);
      errors[1] = std::max(errors[1], e);
    }
    // the distance between two samples is lower than 0.02
    check((errors[0] < 1e-12) && (errors[1] < 1e-2),
          name + ": invalid distance: " + std::to_string(errors[0]) + " " +
              std::to_string(errors[1]),
          success);
    // the distance of the points of the facets is a round-off error: the error
    // on the closest point must have no effect on it, else the gap of a node in
    // contact would never settle
    {
      auto e = real{};
      for (const auto& p : samples) {
        e = std::max(e, std::abs(reference.distance(p, 0)));
      }
      check(e < 1e-14,
            name + ": invalid distance of the points of the facets (1e-14): " +
                std::to_string(1e14 * e),
            success);
    }
    // the distance to the curved facets is close to the one to the ellipsoid
    {
      auto e = real{};
      for (const auto& p : samples) {
        auto q = p;
        // inverse of the rotation
        q[0] = std::cos(0.3) * p[0] + std::sin(0.3) * p[1];
        q[1] = -std::sin(0.3) * p[0] + std::cos(0.3) * p[1];
        auto r = real{};
        for (size_type d = 0; d != N; ++d) {
          r += q[d] * q[d] / (axes[d] * axes[d]);
        }
        e = std::max(e, std::abs(std::sqrt(r) - 1));
      }
      check(e < 0.05, name + ": invalid mesh", success);
    }
    // same results, up to the round-off errors, for another unit and for
    // another representation of the nodes
    const auto compare = [&](const RigidBody<N>& b, const real size,
                             const std::string& what) {
      auto e = std::array<real, 3>{};
      for (const auto& x : points) {
        const Point<N> y = size * x;
        const auto d = reference.distance(x, 0);
        e[0] = std::max(e[0], std::abs(b.distance(y, 0) / size - d));
        const Point<N> dn = b.normal(y, 0) - reference.normal(x, 0);
        e[1] = std::max(e[1], tfel::math::norm(dn));
        const auto h = b.distanceHessian(y, 0);
        const auto h_ref = reference.distanceHessian(x, 0);
        if (h.has_value() != h_ref.has_value()) {
          e[2] = std::numeric_limits<real>::max();
          continue;
        }
        if (!h.has_value()) {
          continue;
        }
        for (size_type i = 0; i != N; ++i) {
          for (size_type j = 0; j != N; ++j) {
            e[2] = std::max(e[2], std::abs(size * (*h)(i, j) - (*h_ref)(i, j)));
          }
        }
      }
      check((e[0] < 1e-12) && (e[1] < 1e-7) && (e[2] < 1e-7),
            name + ", " + what +
                ": the distance, the normal or its derivative " +
                "is modified: " + std::to_string(e[0]) + " " +
                std::to_string(e[1]) + " " + std::to_string(e[2]),
            success);
    };
    for (const auto size : {1e-6, 1e-3, 1e3, 1e6}) {
      compare(RigidBody<N>(buildEllipsoid(type, 2, false, size)), size,
              "size " + std::to_string(size));
    }
    {
      // the elements sharing a node do not give exactly the same position
      auto m = buildEllipsoid(type, 2, true, 1);
      auto generator = std::mt19937{};
      auto noise = std::uniform_real_distribution<real>{-1e-14, 1e-14};
      auto& nodes = *(m.GetNodes());
      for (int i = 0; i != nodes.Size(); ++i) {
        nodes[i] += noise(generator);
      }
      compare(RigidBody<N>(m), 1, "discontinuous nodal function");
    }
    {
      auto m = buildEllipsoid(type, 2, false, 1);
      const auto fec =
          mfem::H1_FECollection(2, m.Dimension(), mfem::BasisType::Positive);
      auto fes = mfem::FiniteElementSpace(&m, &fec, m.SpaceDimension());
      auto nodes = mfem::GridFunction(&fes);
      nodes.ProjectGridFunction(*(m.GetNodes()));
      m.NewNodes(nodes, false);
      compare(RigidBody<N>(m), 1, "Bernstein basis");
    }
    // reversed normals: the points inside the surface become outside
    {
      const auto b = RigidBody<N>(mesh, std::vector<size_type>{}, true);
      auto e = real{};
      for (const auto& x : points) {
        const Point<N> dn = b.normal(x, 0) + reference.normal(x, 0);
        e = std::max({e, tfel::math::norm(dn),
                      std::abs(b.distance(x, 0) + reference.distance(x, 0))});
      }
      check(e < 1e-12, name + ": invalid reversed normals", success);
    }
    // finite differences
    for (const auto angle : {0., 0.8}) {
      const auto b = RigidBody<N>(mesh, std::vector<size_type>{}, false,
                                  std::nullopt, angle);
      auto e = std::array<real, 2>{};
      auto n = int{};
      for (const auto& x : points) {
        constexpr const auto eps = real{1e-6};
        const auto h = b.distanceHessian(x, 0);
        if (!h.has_value()) {
          continue;
        }
        auto gradient = Point<N>{};
        auto dn = tfel::math::tmatrix<N, N, real>{};
        auto is_valid = true;
        for (size_type j = 0; j != N; ++j) {
          auto dx = Point<N>{};
          dx[j] = eps;
          const Point<N> xp = x + dx;
          const Point<N> xm = x - dx;
          is_valid = is_valid && (b.distanceHessian(xp, 0).has_value()) &&
                     (b.distanceHessian(xm, 0).has_value());
          gradient[j] = (b.distance(xp, 0) - b.distance(xm, 0)) / (2 * eps);
          const Point<N> d = (b.normal(xp, 0) - b.normal(xm, 0)) / (2 * eps);
          // the closest facet is not the same one
          is_valid = is_valid && (tfel::math::norm(d) < 100);
          for (size_type i = 0; i != N; ++i) {
            dn(i, j) = d[i];
          }
        }
        if (!is_valid) {
          continue;
        }
        ++n;
        // the smoothed normal is not the gradient of the distance
        if (!(angle > 0)) {
          const Point<N> d = b.normal(x, 0) - gradient;
          e[0] = std::max(e[0], tfel::math::norm(d));
        }
        for (size_type i = 0; i != N; ++i) {
          for (size_type j = 0; j != N; ++j) {
            const auto v = (dn(i, j) + dn(j, i)) / 2;
            e[1] = std::max(e[1], std::abs((*h)(i, j) - v));
          }
        }
      }
      check(3 * n > 2 * static_cast<int>(points.size()),
            name + ": the derivative of the normal must be available", success);
      check((e[0] < 1e-7) && (e[1] < 1e-6),
            name + ": invalid normal or derivative of the normal: " +
                std::to_string(e[0]) + " " + std::to_string(e[1]),
            success);
    }
    // the smoothed normal is continuous across the edges of the facets
    {
      const auto b = RigidBody<N>(mesh, std::vector<size_type>{}, false,
                                  std::nullopt, 0.8);
      auto jumps = std::array<real, 2>{};
      auto generator = std::mt19937{};
      auto values = std::uniform_real_distribution<real>{-1e-7, 1e-7};
      for (const auto& p : surface_points) {
        for (int i = 0; i != 4; ++i) {
          auto dx = Point<N>{};
          for (size_type d = 0; d != N; ++d) {
            dx[d] = values(generator);
          }
          const Point<N> xp = p + dx;
          const Point<N> xm = p - dx;
          const Point<N> d = b.normal(xp, 0) - b.normal(xm, 0);
          const Point<N> d_ref =
              reference.normal(xp, 0) - reference.normal(xm, 0);
          jumps[0] = std::max(jumps[0], tfel::math::norm(d));
          jumps[1] = std::max(jumps[1], tfel::math::norm(d_ref));
        }
      }
      check((jumps[0] < 1e-5) && (jumps[1] > 1e-2),
            name + ": the smoothed normal must be continuous: " +
                std::to_string(jumps[0]) + " " + std::to_string(jumps[1]),
            success);
    }
  }  // end of checkEllipsoid

  /*!
   * \brief sign of the distance to a triangle or to a tetrahedron with sharp
   * edges, bent by a quadratic function, which is exactly described by a mesh
   * of second order
   */
  template <size_type N>
  static void checkSharpEdges(bool& success) {
    auto m = mfem::Mesh(N, N + 1, 1, 0, N);
    if constexpr (N == 2) {
      m.AddVertex(0., 0.);
      m.AddVertex(1., 0.);
      m.AddVertex(1., 0.3);
      m.AddElement(new mfem::Triangle(0, 1, 2, 1));
    } else {
      m.AddVertex(0., 0., 0.);
      m.AddVertex(1., 0., 0.);
      m.AddVertex(0.2, 1., 0.);
      m.AddVertex(0.5, 0.3, 0.25);
      m.AddElement(new mfem::Tetrahedron(0, 1, 2, 3, 1));
    }
    m.FinalizeTopology();
    m.Finalize();
    m.SetCurvature(2);
    constexpr const auto last = N - 1;
    // the last coordinate is moved, hence the transformation is easily inverted
    const auto shift = [](const auto& x) { return 0.4 * x[0] * (1 - x[0]); };
    m.Transform([&shift](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y[last] += shift(x);
    });
    const auto b = RigidBody<N>(m);
    auto generator = std::mt19937{};
    auto values = std::uniform_real_distribution<real>{-0.5, 1.5};
    auto n = int{};
    auto inside = int{};
    for (int i = 0; i != 5000; ++i) {
      auto x = Point<N>{};
      for (size_type d = 0; d != N; ++d) {
        x[d] = values(generator);
      }
      auto y = x;
      y[last] -= shift(x);
      auto is_inside = false;
      if constexpr (N == 2) {
        is_inside = (y[1] > 0) && (y[0] < 1) && (y[1] < 0.3 * y[0]);
      } else {
        // barycentric coordinates
        const auto c = y[2] / 0.25;
        const auto v = y[1] - 0.3 * c;
        const auto u = y[0] - 0.2 * v - 0.5 * c;
        is_inside = (c > 0) && (v > 0) && (u > 0) && (u + v + c < 1);
      }
      inside += is_inside ? 1 : 0;
      n += (b.distance(x, 0) < 0) != is_inside ? 1 : 0;
    }
    check(inside > 20, "invalid test of the sharp edges", success);
    check(n == 0,
          "wrong sign of the distance for " + std::to_string(n) +
              " points near sharp edges in dimension " + std::to_string(N),
          success);
  }  // end of checkSharpEdges

  /*!
   * \brief surface which is not closed: the lower face of a plate, bent by a
   * quadratic function. The points beside this surface are outside
   */
  static void checkOpenSurface(bool& success) {
    auto m = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::HEXAHEDRON);
    m.SetCurvature(2);
    m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
      y = x;
      y[2] -= x[0] * (1 - x[0]);
    });
    const auto b = MeshRigidBody3D(m, {1});
    // points above and below the middle of the surface, whose height is -0.25
    check(std::abs(b.distance(makePoint<3>(0.5, 0.4, -0.3), 0) - 0.05) < 1e-12,
          "invalid distance below an open surface", success);
    check(std::abs(b.distance(makePoint<3>(0.5, 0.4, -0.2), 0) + 0.05) < 1e-12,
          "invalid distance above an open surface", success);
    // the same on the border of the surface, such as a plane of symmetry
    check(std::abs(b.distance(makePoint<3>(0.5, 1, -0.2), 0) + 0.05) < 1e-12,
          "invalid distance above the border of an open surface", success);
    // point beside the surface, on the side of its inner face: the closest
    // point is (0.5, 1, -0.25)
    const auto x = makePoint<3>(0.5, 1.3, 0.15);
    check(std::abs(b.distance(x, 0) - 0.5) < 1e-12,
          "invalid distance beside an open surface", success);
    const Point<3> dn = b.normal(x, 0) - makePoint<3>(0, 0.6, 0.8);
    check(tfel::math::norm(dn) < 1e-10, "invalid normal beside an open surface",
          success);
    check(!b.distanceHessian(x, 0).has_value(),
          "the Hessian must not be available beside an open surface", success);
    // floor y = 0 and wall x = 0: the angle between these two faces does not
    // modify the side of the points beside the floor
    auto corner =
        mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL);
    for (int i = 0; i != corner.GetNV(); ++i) {
      constexpr const real positions[6][2] = {{-1, 1}, {-1, -1}, {1, -1},
                                              {0, 1},  {0, 0},   {1, 0}};
      std::copy(positions[i], positions[i] + 2, corner.GetVertex(i));
    }
    const auto b2 = MeshRigidBody2D(corner, {3});
    check((b2.distance(makePoint<2>(1.05, -0.1), 0) > 0) &&
              (b2.distance(makePoint<2>(0.9, -0.1), 0) < 0),
          "invalid distance beside the floor", success);
  }  // end of checkOpenSurface

  //! \brief a facet which is straight up to the round-off errors
  static void checkAlmostStraightFacet(bool& success) {
    for (const auto e : {0., 1e-20, 1e-60, 1e-120, 1e-170}) {
      auto m = mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL,
                                           false, 1, 1);
      m.SetCurvature(2);
      m.Transform([e](const mfem::Vector& x, mfem::Vector& y) {
        y = x;
        y[1] += e * x[0] * (1 - x[0]);
      });
      const auto b = MeshRigidBody2D(m);
      check(std::abs(b.distance(makePoint<2>(0.3, -0.1), 0) - 0.1) < 1e-14,
            "invalid distance to an almost straight facet", success);
    }
  }  // end of checkAlmostStraightFacet

  /*!
   * \brief quarter of a surface limited by planes of symmetry: the points of
   * these planes which penetrate the body are not beside the surface
   */
  template <size_type N>
  static void checkPlanesOfSymmetry(bool& success,
                                    const int order,
                                    const bool convex) {
    // a face of the grid becomes the surface of radius 1
    auto m = N == 2 ? mfem::Mesh::MakeCartesian2D(
                          4, 1, mfem::Element::QUADRILATERAL, false, 0.6, 1)
                    : mfem::Mesh::MakeCartesian3D(
                          4, 4, 1, mfem::Element::HEXAHEDRON, 0.6, 0.6, 1);
    m.SetCurvature(order);
    m.Transform([convex](const mfem::Vector& x, mfem::Vector& y) {
      // the nodes are not uniformly distributed along the surface: the tangent
      // of its border is not exactly orthogonal to the plane of symmetry
      y = x;
      y[N - 1] = 0;
      y[N - 1] = std::sqrt(1 - y * y) + (convex ? x[N - 1] - 1 : x[N - 1]);
    });
    const auto b = RigidBody<N>(m, {convex ? (N == 2 ? 3 : 6) : 1});
    // the distance increases with the radius for a convex body
    const auto s = convex ? -1 : 1;
    auto errors = std::array<int, 2>{};
    for (const auto d : {0.005, 0.02, 0.05}) {
      for (int i = 0; i != (N == 2 ? 1 : 400); ++i) {
        auto x = Point<N>{};
        x[N - 1] = 1;
        if constexpr (N == 3) {
          x[i % 2] = 0.00125 * i;
        }
        x /= tfel::math::norm(x);
        // the flat facets are at most at 0.02 of the surface
        const Point<N> xi = (1 + s * (d + (order == 1 ? 0.02 : 0))) * x;
        const Point<N> xe = (1 - s * (d + 0.02)) * x;
        errors[0] += (b.distance(xi, 0) > 0) ? 1 : 0;
        errors[1] += (b.distance(xe, 0) < 0) ? 1 : 0;
      }
    }
    // a point which is really beside the surface
    auto x = Point<N>{};
    x[0] = -0.1;
    x[N - 1] = 1 + 0.05 * s;
    errors[1] += b.distance(x, 0) < 0 ? 1 : 0;
    check((errors[0] == 0) && (errors[1] == 0),
          "wrong sign of the distance near a plane of symmetry in dimension " +
              std::to_string(N) + ", order " + std::to_string(order) +
              (convex ? ", convex: " : ", concave: ") +
              std::to_string(errors[0]) + " " + std::to_string(errors[1]),
          success);
  }  // end of checkPlanesOfSymmetry

  static void checkUnsupportedMeshes(bool& success) {
    const auto throws = [](const std::function<void()>& f) {
      try {
        f();
      } catch (std::exception&) {
        return true;
      }
      return false;
    };
    check(throws([] {
            MeshRigidBody2D{
                buildEllipsoid(mfem::Element::QUADRILATERAL, 3, false, 1)};
          }),
          "a mesh of order 3 must be refused in 2D", success);
    check(throws([] {
            MeshRigidBody3D{
                buildEllipsoid(mfem::Element::HEXAHEDRON, 3, true, 1)};
          }),
          "a mesh of order 3 must be refused in 3D", success);
    for (const auto order : {1, 2}) {
      // an edge of the lower face is reduced to a point
      auto m = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::HEXAHEDRON);
      m.SetCurvature(order);
      m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
        y = x;
        y[0] *= 1 - x[1];
      });
      check(throws([&m] { MeshRigidBody3D{m, {1}}; }),
            "a collapsed quadrilateral must be refused", success);
    }
    // NURBS mesh of a square, whose nodes are control points
    const auto nurbs = std::string{
        "MFEM NURBS mesh v1.0\ndimension\n2\n"
        "elements\n1\n1 3 0 1 2 3\n"
        "boundary\n4\n1 1 0 1\n1 1 1 2\n1 1 2 3\n1 1 3 0\n"
        "edges\n4\n0 0 1\n0 3 2\n1 0 3\n1 1 2\n"
        "vertices\n4\n"
        "knotvectors\n2\n2 3 0 0 0 1 1 1\n2 3 0 0 0 1 1 1\n"
        "weights\n1\n1\n1\n1\n1\n1\n1\n1\n1\n"
        "FiniteElementSpace\nFiniteElementCollection: NURBS2\n"
        "VDim: 2\nOrdering: 1\n"
        "0 0\n1 0\n1 1\n0 1\n0.5 0\n0.5 1\n0 0.5\n1 0.5\n0.5 0.5\n"};
    check(throws([&nurbs] {
            auto f = std::istringstream(nurbs);
            MeshRigidBody2D{mfem::Mesh(f)};
          }),
          "a NURBS mesh must be refused", success);
  }  // end of checkUnsupportedMeshes

  //! \brief the normal is the gradient of the distance, for a plate whose upper
  //! face is made of quadrilaterals which are not plane
  static void checkWarpedQuadrilaterals(bool& success) {
    for (const auto discontinuous : {false, true}) {
      auto m = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::HEXAHEDRON);
      m.SetCurvature(1, discontinuous);
      m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
        y = x;
        y[2] += 0.8 * (x[0] - 0.5) * (x[1] - 0.5) * x[2];
      });
      const auto b = MeshRigidBody3D(m);
      auto generator = std::mt19937{};
      auto values = std::uniform_real_distribution<real>{0.1, 0.9};
      auto n = int{};
      auto e = real{};
      for (int i = 0; i != 1000; ++i) {
        const auto x0 = values(generator);
        const auto x1 = values(generator);
        // distance to the surface, along the third direction: on each of the
        // two triangles of an element, the height is interpolated between the
        // corners
        const auto get_height = [](const real a, const real c) {
          const auto i0 = a < 0.5 ? 0. : 0.5;
          const auto i1 = c < 0.5 ? 0. : 0.5;
          const auto h = [](const real u, const real v) {
            return 1 + 0.8 * (u - 0.5) * (v - 0.5);
          };
          const auto u = 2 * (a - i0);
          const auto v = 2 * (c - i1);
          // both diagonals are valid, depending on the first corner of the face
          const auto h00 = h(i0, i1);
          const auto h10 = h(i0 + 0.5, i1);
          const auto h01 = h(i0, i1 + 0.5);
          const auto h11 = h(i0 + 0.5, i1 + 0.5);
          return std::array<real, 2>{
              u > v ? h00 + u * (h10 - h00) + v * (h11 - h10)
                    : h00 + v * (h01 - h00) + u * (h11 - h01),
              u + v < 1 ? h00 + u * (h10 - h00) + v * (h01 - h00)
                        : h11 + (1 - u) * (h01 - h11) + (1 - v) * (h10 - h11)};
        };
        const auto x = makePoint<3>(x0, x1, 1.3);
        const auto h = get_height(x0, x1);
        const auto d = b.distance(x, 0);
        // the slope of the surface is lower than 0.6
        const auto is_valid = [d](const real height) {
          return (d < 1.3 - height + 1e-12) && (d > 0.8 * (1.3 - height));
        };
        check(is_valid(h[0]) || is_valid(h[1]),
              "invalid distance to a warped quadrilateral", success);
        if (!b.distanceHessian(x, 0).has_value()) {
          continue;
        }
        auto gradient = Point<3>{};
        for (size_type j = 0; j != 3; ++j) {
          auto dx = Point<3>{};
          dx[j] = 1e-6;
          gradient[j] = (b.distance(Point<3>(x + dx), 0) -
                         b.distance(Point<3>(x - dx), 0)) /
                        2e-6;
        }
        // the closest facet is the same one at the neighbouring points
        if (std::abs(tfel::math::norm(gradient) - 1) < 1e-6) {
          ++n;
          const Point<3> dn = b.normal(x, 0) - gradient;
          e = std::max(e, tfel::math::norm(dn));
        }
      }
      check((n > 500) && (e < 1e-6),
            "invalid normal of a warped quadrilateral: " + std::to_string(e),
            success);
    }
  }  // end of checkWarpedQuadrilaterals

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  mfem_mgis::initialize(argc, argv);
  auto success = true;
  checkEllipsoid<2>(success, mfem::Element::QUADRILATERAL, "ellipse");
  checkEllipsoid<3>(success, mfem::Element::HEXAHEDRON,
                    "ellipsoid, quadrilaterals");
  checkEllipsoid<3>(success, mfem::Element::TETRAHEDRON,
                    "ellipsoid, triangles");
  checkSharpEdges<2>(success);
  checkSharpEdges<3>(success);
  checkRandomFacets<2>(success);
  checkRandomFacets<3>(success);
  checkHalfCylinders(success);
  checkPeriodicMesh(success);
  checkSmoothedHalfBall<2>(success);
  checkSmoothedHalfBall<3>(success);
  checkAlmostStraightFacet(success);
  checkOpenSurface(success);
  for (const auto order : {1, 2}) {
    for (const auto convex : {true, false}) {
      checkPlanesOfSymmetry<2>(success, order, convex);
      checkPlanesOfSymmetry<3>(success, order, convex);
    }
  }
  checkUnsupportedMeshes(success);
  checkWarpedQuadrilaterals(success);
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
