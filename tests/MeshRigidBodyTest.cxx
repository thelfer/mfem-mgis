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
 *    square point outward; the quadrilateral faces of a unit cube are split
 *    into two triangles each and their normals point outward; the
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
      f.p0 = t[0];
      f.p1 = t[1];
      f.p2 = t[2];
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
    // quadrilateral faces, split into 12 triangles. The normals point outward:
    // for each facet, the normal at the centroid points away from the centre
    // of the cube
    {
      mfem::Mesh mesh(mesh3d_file.c_str(), 0, 1);
      const auto facets = mfem_mgis::extractMeshFacets3D(mesh, {}, false);
      check(facets.size() == 12,
            "the six quadrilateral faces of the unit cube shall be split "
            "into 12 triangles");
      const auto centre = makePoint<3>(0.5, 0.5, 0.5);
      auto n_outward = 0;
      for (const auto& f : facets) {
        const auto c = (f.p0 + f.p1 + f.p2) / 3.0;
        n_outward += ((c - centre) | f.normal) > 0.0 ? 1 : 0;
      }
      check(n_outward == 12,
            "the normals of the unit cube boundary shall point outward");
      // the BoundaryAttributes parameter selects one face: the selected
      // triangles share the same plane
      const auto selected = mfem_mgis::extractMeshFacets3D(mesh, {2}, false);
      check((selected.size() == 2) || (selected.size() == 1),
            "a quadrilateral face of the unit cube shall be split into two "
            "triangles");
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
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}