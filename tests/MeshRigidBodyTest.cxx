/*!
 * \file   tests/MeshRigidBodyTest.cxx
 * \brief  Test of the mesh-based rigid bodies (issue #587):
 *
 * 1. the two-dimensional body built from hand-made facets reproduces
 *    LineRigidBody2D: the signed distance and the normal are checked against
 *    the analytic values, above, below and beyond the floor; the Hessian of
 *    the signed distance vanishes within a facet and is not available at the
 *    edges and at the corners, where the surface is genuinely non-smooth;
 * 2. the rigid-body motion (translation + rotation) is composed with the
 *    facet queries as in the analytic bodies: the distance, the normal and
 *    the velocity of the moving body are checked against the analytic values;
 *    the motion can be added after the construction of the body, which
 *    increases the motion version;
 * 3. the facets extracted from the boundary of a mesh file follow the
 *    orientation of the mesh: the normals of the boundary segments of a unit
 *    square point outward; the quadrilateral faces of a unit cube are kept
 *    as quadrilateral facets and their normals point outward; the
 *    BoundaryAttributes parameter selects the boundary elements and the
 *    ReverseNormals parameter reverses the normals;
 * 4. the factory builds the bodies from the parameters: the name `Mesh`
 *    dispatches on the spatial dimension of the mesh file; the invalid
 *    parameters (missing MeshFileName, unknown key, missing file) are refused
 *    and a message is registered;
 * 5. the body built from a closed mesh reports a negative distance inside
 *    the body and a positive distance outside;
 * 6. the bodies are registered in the mesh discretization through the
 *    parameters grammar, as the analytic bodies, and a body whose dimension
 *    differs from the mesh dimension is refused.
 * \author Thomas Helfer
 * \date   27/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/mesh/segment.hpp>
#include <mfem/mesh/triangle.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/gridfunc.hpp>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshFacets.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion3D.hxx"

using mfem_mgis::makePoint;
using mfem_mgis::makeVector;
using mfem_mgis::Point;
using tfel::math::makeTVector2D;
using tfel::math::makeTVector3D;
using tfel::math::norm;

namespace {

  //! \brief tolerance of the analytical comparisons
  constexpr const auto tol = mfem_mgis::real(1e-12);

  /*!
   * \brief report a failed check
   */
  void fail(const bool b, const std::string_view msg, bool& success) {
    if (!b) {
      mfem_mgis::getErrorStream() << "MeshRigidBodyTest: " << msg << "\n";
      success = false;
    }
  }

  /*!
   * \brief check that the Hessian of the signed distance is available and
   * vanishes, as within a facet of a mesh-based rigid body
   * \param[in] h: the Hessian returned by the body
   * \param[in] what: name of the body, used in the error messages
   * \param[in, out] success: set to false if a check fails
   */
  template <unsigned short N>
  void checkZeroHessian(
      const std::optional<tfel::math::tmatrix<N, N, mfem_mgis::real>>& h,
      const std::string_view what,
      bool& success) {
    const auto present = h.has_value();
    fail(present,
         (std::string{"the Hessian of "} + std::string{what} +
          " shall be available within a facet")
             .c_str(),
         success);
    if (!present) {
      return;
    }
    auto is_zero = true;
    for (unsigned short i = 0; i != N; ++i) {
      for (unsigned short j = 0; j != N; ++j) {
        is_zero = is_zero && ((*h)(i, j) == mfem_mgis::real{});
      }
    }
    fail(is_zero,
         (std::string{"the Hessian of "} + std::string{what} +
          " shall vanish within a facet")
             .c_str(),
         success);
  }

  /*!
   * \brief build the two-dimensional floor: the segments (-1, 0)-(0, 0) and
   * (0, 0)-(1, 0), with the upward normal (0, 1)
   * \return the hand-made facets
   */
  std::vector<mfem_mgis::MeshFacet2D> floor2D() {
    auto facets = std::vector<mfem_mgis::MeshFacet2D>{};
    for (const auto x0 : {-1.0, 0.0}) {
      mfem_mgis::MeshFacet2D f{};
      f.p0 = makePoint<2>(x0, 0.0);
      f.p1 = makePoint<2>(x0 + 1.0, 0.0);
      f.normal = makeVector<2>(0.0, 1.0);
      f.lower = makePoint<2>(x0, 0.0);
      f.upper = makePoint<2>(x0 + 1.0, 0.0);
      facets.push_back(f);
    }
    return facets;
  }

  /*!
   * \brief build the three-dimensional floor: the two triangles
   * (0, 0, 0)-(1, 0, 0)-(1, 1, 0) and (0, 0, 0)-(1, 1, 0)-(0, 1, 0), with
   * the upward normal (0, 0, 1)
   * \return the hand-made facets
   */
  std::vector<mfem_mgis::MeshFacet3D> floor3D() {
    auto facets = std::vector<mfem_mgis::MeshFacet3D>{};
    const auto n = makeVector<3>(0.0, 0.0, 1.0);
    const std::array<std::array<Point<3>, 3>, 2> triangles{
        std::array<Point<3>, 3>{makePoint<3>(0.0, 0.0, 0.0),
                                makePoint<3>(1.0, 0.0, 0.0),
                                makePoint<3>(1.0, 1.0, 0.0)},
        std::array<Point<3>, 3>{makePoint<3>(0.0, 0.0, 0.0),
                                makePoint<3>(1.0, 1.0, 0.0),
                                makePoint<3>(0.0, 1.0, 0.0)}};
    for (const auto& t : triangles) {
      mfem_mgis::MeshFacet3D f{};
      f.p[0] = t[0];
      f.p[1] = t[1];
      f.p[2] = t[2];
      f.normal = n;
      auto lo = makePoint<3>(1e300, 1e300, 1e300);
      auto hi = makePoint<3>(-1e300, -1e300, -1e300);
      for (const auto& p : t) {
        for (auto d = 0; d != 3; ++d) {
          lo[d] = std::min(lo[d], p[d]);
          hi[d] = std::max(hi[d], p[d]);
        }
      }
      f.lower = lo;
      f.upper = hi;
      facets.push_back(f);
    }
    return facets;
  }

  /*!
   * \brief check that the Hessian vanishes
   */
  void checkZeroHessian(const bool b,
                        const bool is_zero,
                        const std::string_view what,
                        bool& success) {
    fail(b,
         (std::string{"the Hessian of "} + std::string{what} +
          " shall be available")
             .c_str(),
         success);
    if (b) {
      fail(
          is_zero,
          (std::string{"the Hessian of "} + std::string{what} + " shall vanish")
              .c_str(),
          success);
    }
  }

  /*!
   * \brief check the two-dimensional body built from hand-made facets
   * against LineRigidBody2D
   * \param[in, out] success: set to false if a check fails
   */
  void checkMeshRigidBody2D(mgis::Context& ctx, bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    // the floor: the line y = 0 with the upward normal (0, 1), as in
    // LineRigidBody2D
    mfem_mgis::LineRigidBody2D line(makePoint<2>(0.0, 0.0),
                                    makeVector<2>(0.0, 1.0), std::nullopt);
    const mfem_mgis::MeshRigidBody2D body(mfem_mgis::MeshRigidBody2D::Arguments{
        .facets = floor2D(), .motion = std::nullopt});
    check(!body.hasMotion(), "the fixed body shall carry no motion");
    // above the floor: the distance is the height and the normal is (0, 1)
    for (const auto& x : {makePoint<2>(0.5, 0.2), makePoint<2>(-0.3, 0.7),
                          makePoint<2>(0.25, 0.1)}) {
      check(std::abs(body.distance(x, 0.0) - line.distance(x, 0.0)) < tol,
            "invalid distance to the mesh floor");
      check(norm(body.normal(x, 0.0) - line.normal(x, 0.0)) < tol,
            "invalid normal of the mesh floor");
      checkZeroHessian(body.distanceHessian(x, 0.0), "the mesh floor", success);
    }
    // below the floor: the distance is negative (the body lies below the
    // floor, its outward normal being upward)
    {
      const auto x = makePoint<2>(0.5, -0.3);
      check(std::abs(body.distance(x, 0.0) - line.distance(x, 0.0)) < tol,
            "invalid distance below the mesh floor");
      check(norm(body.normal(x, 0.0) - line.normal(x, 0.0)) < tol,
            "invalid normal below the mesh floor");
    }
    // beyond the floor: the closest point is a corner or an edge of the
    // facets: the distance is the distance to the segment and the Hessian is
    // not available, the surface being genuinely non-smooth there
    {
      const auto x = makePoint<2>(1.5, 0.3);
      check(std::abs(body.distance(x, 0.0) - std::hypot(0.5, 0.3)) < tol,
            "invalid distance beyond the mesh floor");
      check(!body.distanceHessian(x, 0.0).has_value(),
            "the Hessian shall not be available beyond the mesh floor");
      // on the facet junction x = 0: the closest point is an endpoint of the
      // segments, hence the Hessian is not available either
      const auto xj = makePoint<2>(0.0, 0.4);
      check(!body.distanceHessian(xj, 0.0).has_value(),
            "the Hessian shall not be available at a facet junction");
    }
    // the motion: translation + rotation, composed with the facet queries as
    // in the analytic bodies
    {
      const mfem_mgis::RigidBodyMotion2D motion(
          makePoint<2>(0.1, 0.2), makePoint<2>(0.03, -0.01), 0.3, 0.5);
      mfem_mgis::LineRigidBody2D moving_line(makePoint<2>(0.0, 0.0),
                                             makeVector<2>(0.0, 1.0), motion);
      const mfem_mgis::MeshRigidBody2D moving_body(
          mfem_mgis::MeshRigidBody2D::Arguments{.facets = floor2D(),
                                                .motion = motion});
      check(moving_body.hasMotion(), "the moving body shall carry a motion");
      check(moving_body.motionVersion() == 0,
            "the motion version shall be zero before any call to addMotion");
      // the query points are the points of the body frame lifted to the
      // global frame: their body-frame coordinates are within the floor
      for (const auto& xl : {makePoint<2>(0.4, 0.15), makePoint<2>(-0.2, 0.6),
                             makePoint<2>(0.4, -0.25)}) {
        for (const auto t : {0.0, 0.7, 2.3}) {
          const auto x = motion.toGlobal(xl, t);
          check(std::abs(moving_body.distance(x, t) -
                         moving_line.distance(x, t)) < tol,
                "invalid distance to the moving mesh floor");
          check(norm(moving_body.normal(x, t) - moving_line.normal(x, t)) < tol,
                "invalid normal of the moving mesh floor");
          check(norm(moving_body.velocity(x, t) - moving_line.velocity(x, t)) <
                    tol,
                "invalid velocity of the moving mesh floor");
        }
      }
      // the Hessian vanishes within a facet, whatever the motion: the motion
      // maps the body frame to the global frame by a rotation
      {
        const auto t = 1.1;
        const auto x = motion.toGlobal(makePoint<2>(0.4, 0.15), t);
        checkZeroHessian(moving_body.distanceHessian(x, t),
                         "the moving mesh floor", success);
      }
    }
    // the motion can be added after the construction of the body, which
    // increases the motion version: the constraint detects that the motion
    // has changed and refreshes the frozen data, see motionVersion
    {
      auto movable =
          mfem_mgis::MeshRigidBody2D(mfem_mgis::MeshRigidBody2D::Arguments{
              .facets = floor2D(), .motion = std::nullopt});
      check(!movable.hasMotion(), "the body shall carry no motion initially");
      const mfem_mgis::RigidBodyMotion2D motion(
          makePoint<2>(0.0, 1.0), makePoint<2>(0.0, 0.0), 0.0, 0.0);
      ctx.clearErrorMessages();
      check(movable.addMotion(ctx, motion),
            "the body shall accept a motion added after its construction");
      check(movable.hasMotion(), "the body shall report the motion");
      check(movable.motionVersion() == 1,
            "the motion version shall be one after addMotion");
      // the floor has been lifted to y = 1: the distance of (0.5, 1.3) is
      // 0.3 and the distance of (0.5, 0.7) is -0.3
      check(std::abs(movable.distance(makePoint<2>(0.5, 1.3), 0.0) - 0.3) < tol,
            "invalid distance to the lifted mesh floor");
      check(std::abs(movable.distance(makePoint<2>(0.5, 0.7), 0.0) + 0.3) < tol,
            "invalid distance below the lifted mesh floor");
    }
    // an empty facet list is refused
    {
      auto caught = false;
      try {
        const mfem_mgis::MeshRigidBody2D body(
            mfem_mgis::MeshRigidBody2D::Arguments{.facets = {},
                                                  .motion = std::nullopt});
      } catch (const std::exception&) {
        caught = true;
      }
      check(caught, "a body built from no facet shall be refused");
    }
  }  // end of checkMeshRigidBody2D

  /*!
   * \brief check the three-dimensional body built from hand-made facets
   * against PlaneRigidBody3D
   * \param[in, out] success: set to false if a check fails
   */
  void checkMeshRigidBody3D(mgis::Context& ctx, bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    // the floor: the plane z = 0 with the upward normal (0, 0, 1), as in
    // PlaneRigidBody3D
    mfem_mgis::PlaneRigidBody3D plane(makePoint<3>(0.0, 0.0, 0.0),
                                      makeVector<3>(0.0, 0.0, 1.0),
                                      std::nullopt);
    const mfem_mgis::MeshRigidBody3D body(mfem_mgis::MeshRigidBody3D::Arguments{
        .facets = floor3D(), .motion = std::nullopt});
    check(!body.hasMotion(), "the fixed body shall carry no motion");
    // above the floor, within a facet: the distance and the normal match the
    // plane and the Hessian vanishes
    for (const auto& x :
         {makePoint<3>(0.3, 0.7, 0.2), makePoint<3>(0.7, 0.3, 0.4),
          makePoint<3>(0.2, 0.25, 0.05)}) {
      check(std::abs(body.distance(x, 0.0) - plane.distance(x, 0.0)) < tol,
            "invalid distance to the mesh floor");
      check(norm(body.normal(x, 0.0) - plane.normal(x, 0.0)) < tol,
            "invalid normal of the mesh floor");
      checkZeroHessian(body.distanceHessian(x, 0.0), "the mesh floor", success);
    }
    // below the floor: the distance is negative
    {
      const auto x = makePoint<3>(0.3, 0.7, -0.2);
      check(std::abs(body.distance(x, 0.0) - plane.distance(x, 0.0)) < tol,
            "invalid distance below the mesh floor");
      check(norm(body.normal(x, 0.0) - plane.normal(x, 0.0)) < tol,
            "invalid normal below the mesh floor");
    }
    // beyond the floor: the closest point lies on an edge or on a corner of
    // the facets: the Hessian is not available
    {
      const auto x = makePoint<3>(1.3, 0.5, 0.2);
      check(!body.distanceHessian(x, 0.0).has_value(),
            "the Hessian shall not be available beyond the mesh floor");
      // on the junction of the two triangles: the closest point lies on the
      // diagonal edge, hence the Hessian is not available either
      const auto xj = makePoint<3>(0.5, 0.5, 0.3);
      check(!body.distanceHessian(xj, 0.0).has_value(),
            "the Hessian shall not be available at a facet junction");
    }
    // the motion: translation + rotation, composed with the facet queries as
    // in the analytic bodies
    {
      const mfem_mgis::RigidBodyMotion3D motion(
          makePoint<3>(0.1, 0.2, 0.3), makePoint<3>(0.03, -0.01, 0.02),
          tfel::math::tmatrix<3, 3, real>::Id(), makePoint<3>(0.3, 0.2, 0.1));
      mfem_mgis::PlaneRigidBody3D moving_plane(
          makePoint<3>(0.0, 0.0, 0.0), makeVector<3>(0.0, 0.0, 1.0), motion);
      const mfem_mgis::MeshRigidBody3D moving_body(
          mfem_mgis::MeshRigidBody3D::Arguments{.facets = floor3D(),
                                                .motion = motion});
      check(moving_body.hasMotion(), "the moving body shall carry a motion");
      // the query points are the points of the body frame lifted to the
      // global frame: their body-frame coordinates are within the floor
      for (const auto& xl :
           {makePoint<3>(0.3, 0.7, 0.15), makePoint<3>(0.7, 0.3, 0.25)}) {
        for (const auto t : {0.0, 0.9, 2.7}) {
          const auto x = motion.toGlobal(xl, t);
          check(std::abs(moving_body.distance(x, t) -
                         moving_plane.distance(x, t)) < tol,
                "invalid distance to the moving mesh floor");
          check(
              norm(moving_body.normal(x, t) - moving_plane.normal(x, t)) < tol,
              "invalid normal of the moving mesh floor");
          check(norm(moving_body.velocity(x, t) - moving_plane.velocity(x, t)) <
                    tol,
                "invalid velocity of the moving mesh floor");
        }
      }
    }
    // the motion can be added after the construction of the body
    {
      auto movable =
          mfem_mgis::MeshRigidBody3D(mfem_mgis::MeshRigidBody3D::Arguments{
              .facets = floor3D(), .motion = std::nullopt});
      check(!movable.hasMotion(), "the body shall carry no motion initially");
      const mfem_mgis::RigidBodyMotion3D motion(
          makePoint<3>(0.0, 0.0, 1.0), makePoint<3>(0.0, 0.0, 0.0),
          tfel::math::tmatrix<3, 3, real>::Id(), makePoint<3>(0.0, 0.0, 0.0));
      ctx.clearErrorMessages();
      check(movable.addMotion(ctx, motion),
            "the body shall accept a motion added after its construction");
      check(movable.motionVersion() == 1,
            "the motion version shall be one after addMotion");
      // the floor has been lifted to z = 1: the distance of (0.3, 0.7, 1.3)
      // is 0.3 and the distance of (0.3, 0.7, 0.7) is -0.3
      check(std::abs(movable.distance(makePoint<3>(0.3, 0.7, 1.3), 0.0) - 0.3) <
                tol,
            "invalid distance to the lifted mesh floor");
      check(std::abs(movable.distance(makePoint<3>(0.3, 0.7, 0.7), 0.0) + 0.3) <
                tol,
            "invalid distance below the lifted mesh floor");
    }
    // an empty facet list is refused
    {
      auto caught = false;
      try {
        const mfem_mgis::MeshRigidBody3D body(
            mfem_mgis::MeshRigidBody3D::Arguments{.facets = {},
                                                  .motion = std::nullopt});
      } catch (const std::exception&) {
        caught = true;
      }
      check(caught, "a body built from no facet shall be refused");
    }
  }  // end of checkMeshRigidBody3D

  /*!
   * \brief check the extraction of the facets from the boundary of a mesh
   * file, in two and three dimensions
   * \param[in, out] success: set to false if a check fails
   * \param[in] mesh2d_file: unit square mesh file
   * \param[in] mesh3d_file: unit cube mesh file
   */
  void checkExtraction(bool& success,
                       const std::string& mesh2d_file,
                       const std::string& mesh3d_file) {
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    // two dimensions: the boundary of the unit square [0, 1]^2 is made of 30
    // segments per edge, with attributes 2, 3, 4 and 5. The normals of a
    // consistently oriented mesh point outward: for each facet, the midpoint
    // moved a step along the normal lies outside the square and the midpoint
    // moved a step against the normal lies within the square
    {
      mfem::Mesh mesh(mesh2d_file.c_str(), 0, 1);
      const auto facets = mfem_mgis::extractMeshFacets2D(mesh, {}, false);
      check(facets.size() == 120,
            "the whole boundary of the unit square shall hold 120 segments");
      auto n_outward = 0;
      for (const auto& f : facets) {
        const auto m = (f.p0 + f.p1) / 2.0;
        const auto eps = mfem_mgis::real(1e-6);
        const auto pm = m + eps * f.normal;
        const auto mm = m - eps * f.normal;
        const auto outside =
            (pm[0] < 0.0) || (pm[0] > 1.0) || (pm[1] < 0.0) || (pm[1] > 1.0);
        const auto inside = (mm[0] >= 0.0) && (mm[0] <= 1.0) &&
                            (mm[1] >= 0.0) && (mm[1] <= 1.0);
        n_outward += (outside && inside) ? 1 : 0;
        // the normals of the axis-aligned edges of the square are axis-aligned
        check((std::abs(std::abs(f.normal[0]) - 1.0) < 1e-12 &&
               std::abs(f.normal[1]) < 1e-12) ||
                  (std::abs(std::abs(f.normal[1]) - 1.0) < 1e-12 &&
                   std::abs(f.normal[0]) < 1e-12),
              "the normals of the unit square boundary shall be axis-aligned");
      }
      check(n_outward == 120,
            "the normals of the unit square boundary shall point outward");
      // the BoundaryAttributes parameter selects the boundary elements: each
      // edge of the square holds 30 segments
      for (const auto attribute : {2, 3, 4, 5}) {
        const auto selected =
            mfem_mgis::extractMeshFacets2D(mesh, {attribute}, false);
        check(selected.size() == 30,
              "each edge of the unit square shall hold 30 segments");
        // the selected facets are collinear: they lie on a single edge
        const auto& f0 = selected[0];
        const auto d = f0.p1 - f0.p0;
        auto collinear = true;
        for (const auto& f : selected) {
          const auto v = f.p0 - f0.p0;
          // the cross product of the direction with v vanishes
          collinear =
              collinear && (std::abs(d[0] * v[1] - d[1] * v[0]) < 1e-12);
        }
        check(collinear, "the selected facets shall be collinear");
      }
      // the ReverseNormals parameter reverses the normals
      const auto reversed = mfem_mgis::extractMeshFacets2D(mesh, {}, true);
      check(reversed.size() == facets.size(),
            "the reversed extraction shall hold the same facets");
      auto all_reversed = true;
      for (size_t k = 0; k != facets.size(); ++k) {
        all_reversed = all_reversed &&
                       (norm(reversed[k].normal + facets[k].normal) < 1e-12);
      }
      check(all_reversed,
            "the ReverseNormals parameter shall reverse the "
            "normals");
    }
    // three dimensions: the boundary of the unit cube [0, 1]^3 is made of 6
    // quadrilateral faces, kept as six quadrilateral facets: a quadrilateral
    // face is a single patch, splitting it into two triangles creasing the
    // surface along the diagonal for a second-order face. The normals point
    // outward: for each facet, the normal at the centroid points away from
    // the centre of the cube
    {
      mfem::Mesh mesh(mesh3d_file.c_str(), 0, 1);
      const auto facets = mfem_mgis::extractMeshFacets3D(mesh, {}, false);
      check(facets.size() == 6,
            "the six quadrilateral faces of the unit cube shall be six "
            "facets");
      const auto centre = makePoint<3>(0.5, 0.5, 0.5);
      auto n_outward = 0;
      for (const auto& f : facets) {
        const auto c = mfem_mgis::MeshFacetTraits<mfem_mgis::MeshFacet3D>::centroid(f);
        n_outward += ((c - centre) | f.normal) > 0.0 ? 1 : 0;
      }
      check(n_outward == 6,
            "the normals of the unit cube boundary shall point outward");
      // the BoundaryAttributes parameter selects one face: the selected facet
      // is the quadrilateral face
      const auto selected = mfem_mgis::extractMeshFacets3D(mesh, {2}, false);
      check(selected.size() == 1,
            "a quadrilateral face of the unit cube shall be a single facet");
      // the ReverseNormals parameter reverses the normals
      const auto reversed = mfem_mgis::extractMeshFacets3D(mesh, {}, true);
      check(reversed.size() == facets.size(),
            "the reversed extraction shall hold the same facets");
      auto all_reversed = true;
      for (size_t k = 0; k != facets.size(); ++k) {
        all_reversed = all_reversed &&
                       (norm(reversed[k].normal + facets[k].normal) < 1e-12);
      }
      check(all_reversed,
            "the ReverseNormals parameter shall reverse the "
            "normals");
    }
  }  // end of checkExtraction

  /*!
   * \brief check the closed-body sign convention and the factory
   * \param[in, out] success: set to false if a check fails
   * \param[in] mesh2d_file: unit square mesh file
   * \param[in] mesh3d_file: unit cube mesh file
   */
  void checkFactory(bool& success,
                    const std::string& mesh2d_file,
                    const std::string& mesh3d_file) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    auto ctx = mgis::Context{};
    auto& f = mfem_mgis::RigidBodyFactory::get();
    // the factory builds the two-dimensional body from the unit square: the
    // distance of (0.5, 1.3) to the top edge y = 1 is 0.3 and the normal is
    // (0, 1)
    {
      auto h = f.generate(ctx, "Mesh",
                          mfem_mgis::Parameters{{"MeshFileName", mesh2d_file}});
      check(static_cast<bool>(h), "the Mesh rigid body shall be built");
      if (h) {
        check(h->dimension() == 2, "the Mesh rigid body shall be 2D");
        check(!h->hasMotion(), "the Mesh rigid body shall carry no motion");
        check(std::abs(h->distance(makeTVector2D(0.5, 1.3), 0.0) - 0.3) < tol,
              "invalid distance to the Mesh rigid body");
        check(std::abs(h->distance(makeTVector2D(0.5, 0.7), 0.0) + 0.3) < tol,
              "invalid distance inside the Mesh rigid body");
        const auto n = h->normal(makeTVector2D(0.5, 1.3), 0.0);
        check(std::abs(n[0]) < 1e-12 && std::abs(n[1] - 1.0) < 1e-12,
              "invalid normal of the Mesh rigid body");
      }
    }
    // the Motion parameter of the factory grammar places the body frame in
    // the global frame: the body descending with the velocity (0, -1) has
    // its top edge at y = 1 - t, hence the distance of the fixed point
    // (0.5, 1.3) is 0.3 + t
    {
      auto h = f.generate(
          ctx, "Mesh",
          mfem_mgis::Parameters{
              {"MeshFileName", mesh2d_file},
              {"Motion",
               mfem_mgis::Parameters{{"Velocity", mfem_mgis::list{0.0, -1.0}}}}});
      check(static_cast<bool>(h), "the moving Mesh rigid body shall be built");
      if (h) {
        check(h->hasMotion(), "the Mesh rigid body shall carry a motion");
        check(std::abs(h->distance(makeTVector2D(0.5, 1.3), 0.0) - 0.3) < tol,
              "invalid distance to the moving Mesh rigid body at t = 0");
        check(std::abs(h->distance(makeTVector2D(0.5, 1.3), 0.5) - 0.8) < tol,
              "invalid distance to the moving Mesh rigid body at t = 0.5");
        const auto n = h->normal(makeTVector2D(0.5, 1.3), 0.5);
        check(std::abs(n[0]) < 1e-12 && std::abs(n[1] - 1.0) < 1e-12,
              "invalid normal of the moving Mesh rigid body");
      }
    }
    // the factory builds the three-dimensional body from the unit cube: the
    // distance of (0.5, 0.5, 1.5) to the top face z = 1 is 0.5, the distance
    // of the centre is -0.5 (inside the closed body) and the normal of the
    // top face is (0, 0, 1)
    {
      auto h = f.generate(ctx, "Mesh",
                          mfem_mgis::Parameters{{"MeshFileName", mesh3d_file}});
      check(static_cast<bool>(h), "the Mesh rigid body shall be built");
      if (h) {
        check(h->dimension() == 3, "the Mesh rigid body shall be 3D");
        check(std::abs(h->distance(makeTVector3D(0.5, 0.5, 1.5), 0.0) - 0.5) <
                  tol,
              "invalid distance to the Mesh rigid body");
        check(std::abs(h->distance(makeTVector3D(0.5, 0.5, 0.5), 0.0) + 0.5) <
                  tol,
              "invalid distance inside the closed Mesh rigid body");
        const auto n = h->normal(makeTVector3D(0.5, 0.5, 1.5), 0.0);
        check(std::abs(n[0]) < 1e-12 && std::abs(n[1]) < 1e-12 &&
                  std::abs(n[2] - 1.0) < 1e-12,
              "invalid normal of the Mesh rigid body");
      }
    }
    // the BoundaryAttributes parameter selects the boundary elements: the
    // body built from the left edge of the unit square (attribute 2) is the
    // set of its 30 segments, with the outward normal (-1, 0): the distance
    // of (-0.3, 0.5) is 0.3 and the distance of (0.5, 0.5) is -0.5, the
    // point lying on the inward side of the edge. The parameter is read as
    // a list of integers or as a single integer
    {
      const auto checkAttrs = [&](const mfem_mgis::Parameter& attrs) {
        auto h = f.generate(
            ctx, "Mesh",
            mfem_mgis::Parameters{{"MeshFileName", mesh2d_file},
                                  {"BoundaryAttributes", attrs}});
        check(static_cast<bool>(h),
              "the Mesh rigid body shall be built from the selected boundary "
              "elements");
        if (h) {
          check(h->dimension() == 2, "the Mesh rigid body shall be 2D");
          check(std::abs(h->distance(makeTVector2D(-0.3, 0.5), 0.0) - 0.3) <
                    tol,
                "invalid distance to the Mesh rigid body built from the left "
                "edge");
          check(std::abs(h->distance(makeTVector2D(0.5, 0.5), 0.0) + 0.5) <
                    tol,
                "invalid signed distance inside the Mesh rigid body built "
                "from the left edge");
          const auto n = h->normal(makeTVector2D(-0.3, 0.5), 0.0);
          check(std::abs(n[0] + 1.0) < 1e-12 && std::abs(n[1]) < 1e-12,
                "invalid normal of the Mesh rigid body built from the left "
                "edge");
        }
      };
      checkAttrs(mfem_mgis::list{2});
      checkAttrs(mfem_mgis::Parameter(mfem_mgis::size_type{2}));
    }
    // the invalid parameters are refused and a message is registered
    {
      // missing MeshFileName
      ctx.clearErrorMessages();
      check(!f.generate(ctx, "Mesh", mfem_mgis::Parameters{}),
            "the Mesh rigid body shall refuse a missing MeshFileName");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a missing MeshFileName");
      // unknown key
      ctx.clearErrorMessages();
      check(!f.generate(ctx, "Mesh",
                        mfem_mgis::Parameters{{"MeshFileName", mesh3d_file},
                                              {"UnknownKey", 1.0}}),
            "the Mesh rigid body shall refuse an unknown key");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for an unknown key");
      // missing file
      ctx.clearErrorMessages();
      check(!f.generate(ctx, "Mesh",
                        mfem_mgis::Parameters{
                            {"MeshFileName", "/no/such/mesh/file.msh"}}),
            "the Mesh rigid body shall refuse a missing mesh file");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a missing mesh file");
    }
  }  // end of checkFactory

  /*!
   * \brief check the registration of the mesh-based rigid bodies in the mesh
   * discretization
   * \param[in, out] success: set to false if a check fails
   * \param[in] mesh2d_file: unit square mesh file
   * \param[in] mesh3d_file: unit cube mesh file
   */
  void checkMeshDiscretization(bool& success,
                               const std::string& mesh2d_file,
                               const std::string& mesh3d_file) {
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    auto ctx = mgis::Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto md = mfem_mgis::construct<mfem_mgis::MeshDiscretization>(
                  ctx, mfem_mgis::Parameters{{"MeshFileName", mesh2d_file},
                                             {"Parallel", false}}) |
              or_die;
    // the body is added through the factory grammar and retrieved by its name
    {
      check(md.addRigidBody(
                ctx, "square",
                mfem_mgis::Parameters{
                    {"Mesh",
                     mfem_mgis::Parameters{{"MeshFileName", mesh2d_file}}}}),
            "a mesh-based rigid body shall be added through parameters");
      auto ob = md.getRigidBody(ctx, "square");
      check(static_cast<bool>(ob), "the rigid body square shall be found");
      if (ob) {
        check(ob->dimension() == 2, "the rigid body square shall be 2D");
        check(std::abs(ob->distance(makeTVector2D(0.5, 1.3), 0.0) - 0.3) < tol,
              "invalid distance to the registered Mesh rigid body");
      }
      // a body whose dimension differs from the mesh dimension is refused
      ctx.clearErrorMessages();
      check(!md.addRigidBody(
                ctx, "cube",
                mfem_mgis::Parameters{
                    {"Mesh",
                     mfem_mgis::Parameters{{"MeshFileName", mesh3d_file}}}}),
            "a three-dimensional rigid body shall be refused by a two-"
            "dimensional mesh discretization");
      check(!ctx.getErrorMessage().empty(),
            "an error message shall be registered for a dimension mismatch");
    }
  }  // end of checkMeshDiscretization

  /*!
   * \brief build the mesh of a circle tessellated by parabolic segments: the
   * regular n-gon inscribed in the circle, triangulated as a fan from the
   * centre, refined to second order and the midside nodes moved onto the
   * circle (issue #604): the boundary segments are parabolic arcs going
   * through three points of the circle
   * \param[in] nseg: number of segments
   * \param[in] R: radius of the circle
   * \param[in] cx: abscissa of the centre
   * \param[in] cy: ordinate of the centre
   * \return the second-order circle mesh
   */
  mfem::Mesh buildQuadraticCircleMesh(const int nseg, const double R,
                                      const double cx, const double cy) {
    // the first-order fan mesh, phase-shifted by half a segment as in the
    // Hertz test: a segment straddles the lowest point of the circle
    mfem::Mesh mesh(2, nseg + 1, nseg, nseg, 2);
    mesh.AddVertex(cx, cy);
    for (int k = 0; k != nseg; ++k) {
      const auto theta = 2.0 * M_PI * (k + 0.5) / nseg;
      mesh.AddVertex(cx + R * std::cos(theta), cy + R * std::sin(theta));
    }
    for (int k = 0; k != nseg; ++k) {
      mesh.AddElement(new mfem::Triangle(0, 1 + k, 1 + (k + 1) % nseg, 1));
    }
    for (int k = 0; k != nseg; ++k) {
      mesh.AddBdrElement(new mfem::Segment(1 + k, 1 + (k + 1) % nseg, 1));
    }
    mesh.FinalizeTopology();
    // second order: the midside nodes sit at the chord midpoints
    mesh.SetCurvature(2, false, 2, mfem::Ordering::byVDIM);
    auto* const nodes = mesh.GetNodes();
    auto* const fes = nodes->FESpace();
    for (int i = 0; i != mesh.GetNBE(); ++i) {
      mfem::Array<int> vdofs;
      fes->GetBdrElementVDofs(i, vdofs);
      // the dofs of the segment nodes, laid out by component as in the mesh
      // transformation: the x-dof of node j is vdofs[j], its y-dof is
      // vdofs[nnodes + j]
      const int nnodes = vdofs.Size() / 2;
      const auto pos = [&](const int j) noexcept {
        return std::pair<double, double>{(*nodes)(vdofs[j]),
                                         (*nodes)(vdofs[nnodes + j])};
      };
      // the midside node sits at the chord midpoint: it is the node closest
      // to the midpoint of the other two nodes, whatever their dof ordering
      int jm = -1;
      auto best = std::numeric_limits<double>::max();
      for (int j = 0; j != nnodes; ++j) {
        const auto [xj, yj] = pos(j);
        double sx = 0.0;
        double sy = 0.0;
        int no = 0;
        for (int k = 0; k != nnodes; ++k) {
          if (k == j) {
            continue;
          }
          const auto [xk, yk] = pos(k);
          sx += xk;
          sy += yk;
          ++no;
        }
        sx /= no;
        sy /= no;
        const double d = std::hypot(xj - sx, yj - sy);
        if (d < best) {
          best = d;
          jm = j;
        }
      }
      // move the midside node onto the circle
      const auto [xm, ym] = pos(jm);
      const double dx = xm - cx;
      const double dy = ym - cy;
      const double nn = std::hypot(dx, dy);
      (*nodes)(vdofs[jm]) = cx + R * dx / nn;
      (*nodes)(vdofs[nnodes + jm]) = cy + R * dy / nn;
    }
    return mesh;
  }  // end of buildQuadraticCircleMesh

  /*!
   * \brief check the parabolic segments of a second-order circle mesh against
   * the analytic circle (issue #604, work item 6c): the distance, the normal
   * and the Hessian of the signed distance converge to the analytic ones as
   * the mesh is refined, the parabolic segments going through three points of
   * the circle
   * \param[in, out] success: set to false if a check fails
   */
  void checkQuadraticCircle2D(bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    constexpr const auto R = 1.5;
    const auto cx = 0.3;
    const auto cy = -0.2;
    const auto centre = makePoint<2>(cx, cy);
    // the extraction: every facet is a parabolic segment and the normals point
    // outward
    {
      const auto mesh = buildQuadraticCircleMesh(64, R, cx, cy);
      const auto facets = mfem_mgis::extractMeshFacets2D(mesh, {}, false);
      check(facets.size() == 64, "the circle shall hold 64 segments");
      auto n_curved = 0;
      auto n_outward = 0;
      for (const auto& f : facets) {
        n_curved += f.curved ? 1 : 0;
        // the outward check: the facet midside node lies on the circle, the
        // normal at the midside node points away from the centre
        const auto m = (f.p0 + f.p1 + f.pm) / 3.0;
        const auto radial = m - centre;
        n_outward += ((m + real(1e-6) * f.normal - centre) | radial) >
                             ((m - centre) | radial)
                         ? 1
                         : 0;
      }
      check(n_curved == 64, "the segments of a second-order circle shall be "
                            "parabolic");
      check(n_outward == 64,
            "the normals of the second-order circle shall point outward");
    }
    // the queries: at several refinements, the distance, the normal and the
    // Hessian of the signed distance converge to the analytic ones
    for (const auto nseg : {64, 256}) {
      const auto mesh = buildQuadraticCircleMesh(nseg, R, cx, cy);
      const mfem_mgis::MeshRigidBody2D body(
          mfem_mgis::MeshRigidBody2D::Arguments{
              .facets = mfem_mgis::extractMeshFacets2D(mesh, {}, false),
              .motion = std::nullopt});
      // the tolerance scales with the segment length: the parabolic segment
      // goes through three points of the circle, hence the Hausdorff distance
      // to the circle is O(h^4) and the curvature at the midside node is O(h^2)
      // close
      const auto h = 2.0 * M_PI * R / nseg;
      // query points lying outside the circle, near the surface: the analytic
      // distance is rho - R, the normal is radial and the Hessian of the
      // signed distance reads (I - n ⊗ n) / rho, as in CircleRigidBody2D. The
      // angles are the midpoints of the segments, so that the closest point
      // lies in the interior of a segment
      for (const auto jseg : {1, 9, 33, 57, 81}) {
        const auto theta = 2.0 * M_PI * jseg / nseg;
        for (const auto delta : {real(0.05), real(0.2)}) {
          const auto ux = std::cos(theta);
          const auto uy = std::sin(theta);
          const auto x = makePoint<2>(cx + (R + delta) * ux,
                                      cy + (R + delta) * uy);
          const auto rho = R + delta;
          check(std::abs(body.distance(x, 0.0) - (rho - R)) < 10.0 * h * h,
                "invalid distance to the parabolic circle");
          const auto n = body.normal(x, 0.0);
          check(norm(n - makeVector<2>(ux, uy)) < 10.0 * h * h,
                "invalid normal of the parabolic circle");
          const auto hess = body.distanceHessian(x, 0.0);
          check(hess.has_value(),
                "the Hessian of the parabolic circle shall be available "
                "outside the circle");
          if (hess.has_value()) {
            // (I - n ⊗ n) / rho, n the radial direction
            auto expected = tfel::math::tmatrix<2, 2, real>{};
            for (auto i = 0; i != 2; ++i) {
              for (auto j = 0; j != 2; ++j) {
                expected(i, j) = ((i == j) ? 1.0 : 0.0) -
                                 ((i == 0) ? ux : uy) * ((j == 0) ? ux : uy);
                expected(i, j) /= rho;
              }
            }
            real worst = real{};
            for (auto i = 0; i != 2; ++i) {
              for (auto j = 0; j != 2; ++j) {
                worst = std::max(worst, std::abs((*hess)(i, j) - expected(i, j)));
              }
            }
            check(worst < 100.0 * h * h / R,
                  "invalid Hessian of the parabolic circle");
          }
        }
      }
      // inside the circle, near the surface: the distance is negative
      {
        const auto x = makePoint<2>(cx + (R - real(0.1)) * std::cos(0.4),
                                    cy + (R - real(0.1)) * std::sin(0.4));
        check(body.distance(x, 0.0) < real{},
              "the distance inside the parabolic circle shall be negative");
      }
    }
  }  // end of checkQuadraticCircle2D

  /*!
   * \brief check the second-order patches of a three-dimensional mesh against
   * the analytic sphere (issue #604): a triangular and a quadrilateral patch
   * whose nodes lie on the sphere reproduce the distance, the normal and the
   * Hessian of the signed distance of the sphere at fine refinements
   * \param[in, out] success: set to false if a check fails
   */
  void checkCurvedPatches3D(bool& success) {
    using mfem_mgis::real;
    const auto check = [&success](const bool b,
                                  const std::string_view msg) noexcept {
      fail(b, msg, success);
    };
    constexpr const auto R = 2.0;
    const auto onSphere = [](const double theta, const double phi) {
      return makePoint<3>(R * std::sin(theta) * std::cos(phi),
                          R * std::sin(theta) * std::sin(phi),
                          R * std::cos(theta));
    };
    // the geodesic midpoint of a chord, projected onto the sphere
    const auto mid = [&onSphere](const Point<3>& a, const Point<3>& b) {
      const auto m = (a + b) / 2.0;
      const auto nn = norm(m);
      return m * (R / nn);
    };
    // the outward normal of a patch: the right-hand rule over its tangent
    // plane, flipped so that it points away from the centre of the sphere
    const auto outward = [](const Point<3>& n,
                            const Point<3>& at) -> Point<3> {
      const auto nn = norm(n);
      auto o = n / nn;
      if ((at | o) >= 0.0) {
        return o;
      }
      return o * real(-1.0);
    };
    // a fine triangular patch: the spherical cap of opening 5 deg around
    // (theta, phi) = (0.6, 0.8), delimited by the triangle of its three
    // corners and refined by the three geodesic midside nodes
    {
      const double th0 = 0.6, ph0 = 0.8, d = 0.05;
      const Point<3> v0 = onSphere(th0, ph0);
      const Point<3> v1 = onSphere(th0 + d, ph0);
      const Point<3> v2 = onSphere(th0 + d, ph0 + d);
      mfem_mgis::MeshFacet3D f{};
      f.p[0] = v0;
      f.p[1] = v1;
      f.p[2] = v2;
      f.m[0] = mid(v0, v1);
      f.m[1] = mid(v1, v2);
      f.m[2] = mid(v2, v0);
      f.curved = true;
      const Point<3> e1 = v1 - v0;
      const Point<3> e2 = v2 - v0;
      const auto pc = (v0 + v1 + v2) / 3.0;
      f.normal = outward(cross_product(e1, e2), pc);
      for (auto k = 0; k != 3; ++k) {
        f.lower[k] = std::min({v0[k], v1[k], v2[k]});
        f.upper[k] = std::max({v0[k], v1[k], v2[k]});
      }
      const mfem_mgis::MeshRigidBody3D body(
          mfem_mgis::MeshRigidBody3D::Arguments{
              .facets = {f}, .motion = std::nullopt});
      // query points lying outside the sphere, above the patch: the analytic
      // distance is delta, the normal is radial and the Hessian of the signed
      // distance reads (I - n ⊗ n) / rho, as in SphereRigidBody3D
      const auto thc = th0 + d / 2.0;
      const auto phc = ph0 + d / 2.0;
      for (const auto delta : {real(0.05), real(0.2)}) {
        const auto u = onSphere(thc, phc);
        const auto un = u / R;
        const auto x = u + un * delta;
        check(std::abs(body.distance(x, 0.0) - delta) < 1e-3,
              "invalid distance to the curved triangular patch");
        check(norm(body.normal(x, 0.0) - un) < 1e-3,
              "invalid normal of the curved triangular patch");
        const auto hess = body.distanceHessian(x, 0.0);
        check(hess.has_value(),
              "the Hessian of the curved triangular patch shall be available "
              "outside the patch");
        if (hess.has_value()) {
          auto expected = tfel::math::tmatrix<3, 3, real>{};
          for (auto i = 0; i != 3; ++i) {
            for (auto j = 0; j != 3; ++j) {
              expected(i, j) =
                  ((i == j) ? 1.0 : 0.0) - un[i] * un[j];
              expected(i, j) /= (R + delta);
            }
          }
          real worst = real{};
          for (auto i = 0; i != 3; ++i) {
            for (auto j = 0; j != 3; ++j) {
              worst = std::max(worst, std::abs((*hess)(i, j) - expected(i, j)));
            }
          }
          check(worst < 1e-2, "invalid Hessian of the curved triangular patch");
        }
      }
      // inside the sphere, below the patch: the distance is negative
      {
        const auto u = onSphere(thc, phc);
        const auto x = u * ((R - real(0.1)) / R);
        check(body.distance(x, 0.0) < real{},
              "the distance inside the curved triangular patch shall be "
              "negative");
      }
    }
    // a fine quadrilateral patch: the spherical square of opening 5 deg
    // around (theta, phi) = (0.6, 0.8), a biquadratic patch whose nine nodes
    // lie on the sphere
    {
      const double th0 = 0.6, ph0 = 0.8, d = 0.05;
      const Point<3> c0 = onSphere(th0, ph0);
      const Point<3> c1 = onSphere(th0 + d, ph0);
      const Point<3> c2 = onSphere(th0 + d, ph0 + d);
      const Point<3> c3 = onSphere(th0, ph0 + d);
      mfem_mgis::MeshFacet3D f{};
      f.p[0] = c0;
      f.p[1] = c1;
      f.p[2] = c2;
      f.p[3] = c3;
      f.m[0] = mid(c0, c1);
      f.m[1] = mid(c1, c2);
      f.m[2] = mid(c2, c3);
      f.m[3] = mid(c3, c0);
      f.center = onSphere(th0 + d / 2.0, ph0 + d / 2.0);
      f.curved = true;
      f.quad = true;
      const Point<3> qe1 = c1 - c0;
      const Point<3> qe2 = c2 - c0;
      f.normal = outward(cross_product(qe1, qe2), f.center);
      for (auto k = 0; k != 3; ++k) {
        f.lower[k] = std::min({c0[k], c1[k], c2[k], c3[k]});
        f.upper[k] = std::max({c0[k], c1[k], c2[k], c3[k]});
      }
      const mfem_mgis::MeshRigidBody3D body(
          mfem_mgis::MeshRigidBody3D::Arguments{
              .facets = {f}, .motion = std::nullopt});
      const auto thc = th0 + d / 2.0;
      const auto phc = ph0 + d / 2.0;
      for (const auto delta : {real(0.05), real(0.2)}) {
        const auto u = onSphere(thc, phc);
        const auto un = u / R;
        const auto x = u + un * delta;
        check(std::abs(body.distance(x, 0.0) - delta) < 1e-3,
              "invalid distance to the curved quadrilateral patch");
        check(norm(body.normal(x, 0.0) - un) < 1e-3,
              "invalid normal of the curved quadrilateral patch");
        const auto hess = body.distanceHessian(x, 0.0);
        check(hess.has_value(),
              "the Hessian of the curved quadrilateral patch shall be "
              "available outside the patch");
        if (hess.has_value()) {
          auto expected = tfel::math::tmatrix<3, 3, real>{};
          for (auto i = 0; i != 3; ++i) {
            for (auto j = 0; j != 3; ++j) {
              expected(i, j) = ((i == j) ? 1.0 : 0.0) - un[i] * un[j];
              expected(i, j) /= (R + delta);
            }
          }
          real worst = real{};
          for (auto i = 0; i != 3; ++i) {
            for (auto j = 0; j != 3; ++j) {
              worst = std::max(worst, std::abs((*hess)(i, j) - expected(i, j)));
            }
          }
          check(worst < 1e-2,
                "invalid Hessian of the curved quadrilateral patch");
        }
      }
    }
  }  // end of checkCurvedPatches3D

}  // namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  auto mesh2d_file = std::string{};
  auto mesh3d_file = std::string{};
  {
    mfem::OptionsParser args(argc, argv);
    args.AddOption(&mesh2d_file, "-m2", "--mesh2d",
                   "Two-dimensional mesh file (unit square).");
    args.AddOption(&mesh3d_file, "-m3", "--mesh3d",
                   "Three-dimensional mesh file (unit cube).");
    args.Parse();
  }
  auto success = true;
  if (mesh2d_file.empty() || mesh3d_file.empty()) {
    mfem_mgis::getErrorStream()
        << "MeshRigidBodyTest: the two mesh files shall be given\n";
    return EXIT_FAILURE;
  }
  checkMeshRigidBody2D(ctx, success);
  checkMeshRigidBody3D(ctx, success);
  checkExtraction(success, mesh2d_file, mesh3d_file);
  checkFactory(success, mesh2d_file, mesh3d_file);
  checkMeshDiscretization(success, mesh2d_file, mesh3d_file);
  checkQuadraticCircle2D(success);
  checkCurvedPatches3D(success);
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}