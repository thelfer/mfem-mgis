/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactHertzTest.cxx
 * \brief  Hertzian contact test: a rigid circular indenter presses on the top
 * boundary of an elastic block.
 *
 * The test reproduces the classical Hertz problem of a cylinder pressed
 * against a large elastic body under the plane strain hypothesis. The
 * indenter carries a prescribed downward translation, the elastic block
 * being clamped along its bottom boundary. The indentation is prescribed
 * through the motion of the rigid indenter, which descends with a constant
 * speed, so that the total indentation depth is
 * delta at the end of the time loop. The small strain hypothesis is used, so
 * that the gap is measured at the reference position of the nodes, which is
 * consistent with the linear elasticity assumptions of the Hertz theory.
 *
 * The indenter is defined in three ways and the checks are run for every
 * variant:
 *
 * - a `CircleRigidBody2D` built by the `RigidBodyFactory` from a dictionary
 *   of parameters, the descent being provided by the `Motion` parameter of
 *   the body;
 * - a `GeneralRigidBody2D` built by the implicit surface of the indenter,
 *   `f(x, y, t) = hypot(x - cx, y - cy(t)) - R`, defined with the
 *   `defineRigidBodyOuterSurface` method, the descent being encoded in the
 *   time dependence of the surface;
 * - a `MeshRigidBody2D` built from the boundary of a mesh (issue #587): the
 *   indenter is the regular n-gon inscribed in the circle, n = 16384,
 *   triangulated as a fan, carrying the same rigid-body motion. The
 *   tessellated indenter is a mesh "tool": the sagitta of the inscribed
 *   polygon, R (1 - cos(pi/n)) ~ 1.8e-7, is more than three orders of
 *   magnitude below the indentation depth, hence the checks are run with
 *   the same tolerances as for the analytic indenters, and the contact
 *   zone, about twice the target half-width, still spans about sixteen
 *   facets;
 * - a `MeshRigidBody2D` built from the boundary of a second-order mesh
 *   (issue #604): the indenter is the circle tessellated by parabolic
 *   segments, n = 1024, each segment going through three points of the
 *   circle. The geometric error is O(h^4), the contact nodes lie on curved
 *   facets and the Hessian of the signed distance is the shape operator of
 *   the parabolic arc: the checks are run with the same tolerances, and the
 *   contact zone spans about two facets per segment.
 *
 * The problem is symmetric about the indenter axis, so only the half-domain
 * on one side of this axis is modelled: the symmetry condition u_x = 0 is
 * imposed on the cut. The total contact force is recovered by doubling the
 * force summed over the modeled part of the domain.
 *
 * The results are compared with the analytical Hertz solution of a cylinder
 * pressed against a flat surface under the plane strain hypothesis. With
 * `E*` the effective modulus and `R` the reduced radius of the contact,
 *
 * ```
 * 1 / E* = (1 - nu_1^2) / E_1 + (1 - nu_2^2) / E_2
 * 1 / R  = 1 / R_1 + 1 / R_2
 * ```
 *
 * the indenter being rigid (`E_2` infinite) and the block being flat
 * (`R_2` infinite), `E* = E / (1 - nu^2)` and `R` is the radius of the
 * indenter. The indentation depth `delta` and the contact half-width `b`
 * are related by the implicit 2D Hertz relation
 *
 * ```
 * delta = (b^2 / (4 R)) (2 ln(2 R / b) - nu / (1 - nu))
 * ```
 *
 * the contact half-width being related to the line load `F'` (force per
 * unit length) by `b = sqrt(4 F' R / (pi E*))`, i.e.
 * `F' = pi E* b^2 / (4 R)`. The pressure distribution across the contact
 * strip reads
 *
 * ```
 * p(x) = p0 sqrt(1 - (x / b)^2),    |x| <= b
 * ```
 *
 * with the peak pressure `p0 = E* b / (2 R) = 2 F' / (pi b)` and the mean
 * pressure `p_m = F' / (2 b) = (pi / 4) p0`.
 *
 * The contact half-width `b` is fitted from the squared nodal contact
 * forces, which follow the elliptical profile above; the element size
 * cancels in this fit, so the nodes lying on the symmetry cut, whose
 * tributary width is reduced, are excluded from it. The following
 * quantities are checked against the analytical relations written in terms
 * of this fitted half-width, with a 5% relative tolerance:
 *
 * - the total contact force F' = 2 sum_i lambda_i h_i, recovered from the
 *   Lagrange multipliers of the active rows, against F' = pi E* b^2 / (4 R);
 * - the vertical displacement of the contacted nodes against the parabolic
 *   closure profile u_y(x) = x^2 / (2 R) - delta.
 *
 * The contact half-width given by the implicit Hertz relation above is also
 * reported for the prescribed indentation depth. The finite size of the
 * block makes the force-indentation relation of the discrete problem differ
 * from the half-space relation, which is why the force check is run against
 * the analytical relation written in terms of the fitted contact
 * half-width. The peak pressure is not checked: the half-space pressure
 * formulae and the subsurface stress field are asymptotic and the lateral
 * extent of the block truncates the lateral stress field (2D side
 * compliance), an effect that decays only slowly with the width-to-contact
 * ratio; checking them would require a mesh this large that is not
 * affordable for a unit test.
 *
 * The displacement check is run sequentially; in parallel computations, the
 * checks based on the contact forces are run on the sums reduced over the
 * processes.
 *
 * \author Thomas Helfer
 * \date   19/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include <mfem/fem/coefficient.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/fem/gridfunc.hpp>
#include <mfem/mesh/segment.hpp>
#include <mfem/mesh/triangle.hpp>
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  //! \brief radius of the circular indenter
  constexpr const auto R = mfem_mgis::real(10.0);
  //! \brief x coordinate of the axis of symmetry
  constexpr const auto cx = mfem_mgis::real(0.5);
  //! \brief y coordinate of the top boundary of the block (the contacted
  //! boundary)
  constexpr const auto top = mfem_mgis::real(1.0);
  //! \brief y coordinate of the indenter centre at t = 0; the indenter is
  //! tangent to the top boundary at t = 0
  constexpr const auto cy0 = top + R;
  //! \brief Poisson's ratio of the elastic block
  constexpr const auto nu = mfem_mgis::real(0.3);
  //! \brief first Lame coefficient of the elastic block
  constexpr const auto lambda0 = mfem_mgis::real(3.0);
  //! \brief shear modulus of the elastic block
  constexpr const auto mu = mfem_mgis::real(2.0);
  //! \brief Young's modulus of the elastic block
  constexpr const auto E = mu * (3.0 * lambda0 + 2.0 * mu) / (lambda0 + mu);
  //! \brief effective modulus: the indenter is rigid
  constexpr const auto Estar = E / (1.0 - nu * nu);
  //! \brief target contact half-width, used to prescribe the indentation
  constexpr const auto btarget = mfem_mgis::real(0.031);
  //! \brief number of time steps
  constexpr const auto nbsteps = mfem_mgis::size_type{4};
  //! \brief total duration of the time loop
  constexpr const auto T = mfem_mgis::real(1.0);

  /*!
   * \brief indentation depth associated with the target contact half-width,
   * from the 2D Hertz implicit relation
   * delta = (b^2 / (4 R)) (2 ln(2 R / b) - nu / (1 - nu))
   * \return the prescribed indentation depth
   */
  mfem_mgis::real prescribedIndentation() noexcept {
    return (btarget * btarget / (4.0 * R)) *
           (2.0 * std::log(2.0 * R / btarget) - nu / (1.0 - nu));
  }  // end of prescribedIndentation

  /*!
   * \brief contact half-width associated with a given indentation depth,
   * solution of the 2D Hertz implicit relation
   * delta = (b^2 / (4 R)) (2 ln(2 R / b) - nu / (1 - nu))
   * \param[in] delta: indentation depth
   * \return the contact half-width
   */
  mfem_mgis::real contactHalfWidth(const mfem_mgis::real delta) noexcept {
    // delta(b) is positive and increasing on the interval considered (b << R)
    auto lo = mfem_mgis::real(1e-10);
    auto hi = mfem_mgis::real(0.4);
    for (auto i = 0; i != 200; ++i) {
      const auto mid = 0.5 * (lo + hi);
      const auto d = (mid * mid / (4.0 * R)) *
                     (2.0 * std::log(2.0 * R / mid) - nu / (1.0 - nu));
      if (d < delta) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    return 0.5 * (lo + hi);
  }  // end of contactHalfWidth

  /*!
   * \brief build a non linear evolution problem solved with the constrained
   * Newton solver selected by the test parameters: a linear elastic material
   * with lambda = 3 and mu = 2 (nu = 0.3) in plane strain
   */
  mfem_mgis::NonLinearEvolutionProblem buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
                       ctx,
                       mfem_mgis::Parameters{
                           {"MeshFileName", parameters.mesh_file},
                           {"FiniteElementFamily", "H1"},
                           {"FiniteElementOrder", parameters.order},
                           {"UnknownsSize", dim},
                           {"NumberOfUniformRefinements", 0},
                           {"Hypothesis", "PlaneStrain"},
                           {"NonLinearSolver",
                            mfem_mgis::Parameters{{parameters.nonlinear_solver,
                                                   mfem_mgis::Parameters{}}}},
                           {"Parallel", bool(parameters.parallel)}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m1.s0, &m1.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           lambda0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", mu) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    return problem;
  }  // end of buildProblem

  //! \brief contact data extracted from the constraint and the solution
  struct ContactData {
    //! \brief number of active rows
    std::size_t n_active = 0;
    //! \brief total contact force over the modeled part of the domain
    //! (sum of the nodal contact forces lambda_i h_i)
    mfem_mgis::real force = 0.0;
    //! \brief sums used to fit the contact half-width from the squared nodal
    //! contact forces: (n, sum X, sum F, sum X^2, sum X F), with
    //! X = (x - cx)^2 and F = (lambda_i h_i)^2. The element size cancels in
    //! the fit, so these sums do not depend on any mesh length scale
    std::array<mfem_mgis::real, 5> sums{};
    //! \brief x coordinates of the active nodes, reduced to the axis
    std::vector<mfem_mgis::real> xs;
    //! \brief vertical displacements of the active nodes
    std::vector<mfem_mgis::real> uys;
  };

  /*!
   * \brief extract the contact data from the constraint and the solution.
   * Each candidate row is associated with a single node; the rows of the
   * exposed (active) constraint matrix are the active candidate rows, in
   * candidate order, hence the k-th multiplier belongs to the k-th active
   * candidate row. The row scale h_i is the norm of the row entries, so that
   * the product lambda_i h_i is the nodal contact force.
   * The position of the active nodes is obtained by projecting coefficient
   * functions onto the finite element space: for each dimension d,
   * projecting the vector coefficient whose components are all equal to
   * x[d] gives, for each true degree of freedom, the d-th coordinate of the
   * node owning that degree of freedom. This avoids any assumption on the
   * numbering of the local vertices in parallel computations.
   * \param[in] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] contact: the contact constraint
   * \param[in] u: the unknowns at the end of the time step
   * \param[in] fespace: the finite element space
   * \return the contact data
   */
  template <bool parallel>
  ContactData extractContactData(
      mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const mfem_mgis::RigidBodyUnilateralContact& contact,
      const mfem::Vector& u,
      const mfem_mgis::FiniteElementSpace<parallel>& fespace_c) {
    ContactData data;
    // the finite element space is not modified, hence the const_cast
    auto& fespace =
        const_cast<mfem_mgis::FiniteElementSpace<parallel>&>(fespace_c);
    constexpr const auto dim = 2;
    const auto true_vsize = fespace.GetTrueVSize();
    // the true degrees of freedom are numbered component by component, hence
    // the remainder modulo the number of degrees of freedom per component
    // identifies the node
    const auto n_per_comp = true_vsize / dim;
    // the coordinates of the nodes owning each true degree of freedom
    auto coords = std::vector<std::vector<mfem_mgis::real>>(
        dim, std::vector<mfem_mgis::real>(true_vsize));
    for (auto d = 0; d != dim; ++d) {
      mfem::VectorFunctionCoefficient coeff(
          dim, [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
      mfem_mgis::GridFunction<parallel> f(&fespace);
      f.ProjectCoefficient(coeff);
      mfem::Vector values;
      f.GetTrueDofs(values);
      for (int t = 0; t != values.Size(); ++t) {
        coords[d][t] = values[t];
      }
    }
    const auto* cand = contact.getCandidateConstraintMatrix().get();
    const auto& active = contact.getConstraintMatrix();
    data.n_active = static_cast<std::size_t>(active.Height());
    // each candidate row is associated with a single node: the node is
    // derived from any of the row columns, since the column order within a
    // row is not guaranteed
    auto row_of_node = std::map<int, int>{};
    for (int r = 0; r != cand->Height(); ++r) {
      if (cand->RowSize(r) != 0) {
        row_of_node[cand->GetRowColumns(r)[0] % n_per_comp] = r;
      }
    }
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      return data;
    }
    if (static_cast<std::size_t>(lambda.Size()) != data.n_active) {
      mfem_mgis::getErrorStream()
          << "the number of multipliers (" << lambda.Size()
          << ") does not match the number of active rows (" << data.n_active
          << ")\n";
      return data;
    }
    for (int k = 0; k != active.Height(); ++k) {
      const auto first_col = active.GetRowColumns(k)[0];
      const auto it = row_of_node.find(first_col % n_per_comp);
      if (it == row_of_node.end()) {
        mfem_mgis::getErrorStream()
            << "cannot match the active row " << k << " with a candidate row "
            << "(column = " << first_col
            << ", candidate rows = " << cand->Height() << ")\n";
        return data;
      }
      const auto r = it->second;
      // the row scale is the norm of the row entries
      auto scale = mfem_mgis::real{};
      for (int j = 0; j != cand->RowSize(r); ++j) {
        const auto e = cand->GetRowEntries(r)[j];
        scale += e * e;
      }
      scale = std::sqrt(scale);
      // any column of the row gives the same node
      const auto x = coords[0][first_col] - cx;
      // the vertical displacement: the true degrees of freedom are numbered
      // component by component (x < y), hence the vertical component is the
      // largest column of the row
      auto uy_col = first_col;
      for (int j = 1; j != active.RowSize(k); ++j) {
        uy_col = std::max(uy_col, active.GetRowColumns(k)[j]);
      }
      const auto force = lambda(k) * scale;
      data.force += force;
      // the node lying on the symmetry cut (x = 0) has a reduced tributary
      // width, so its nodal force does not follow the elliptical profile with
      // the full tributary width; it is therefore excluded from the fit,
      // which uses the squared nodal forces. The element size cancels in the
      // fit, hence no mesh length scale is involved
      if (std::abs(x) > 1e-9) {
        data.sums[0] += 1.0;
        data.sums[1] += x * x;
        data.sums[2] += force * force;
        data.sums[3] += x * x * x * x;
        data.sums[4] += x * x * force * force;
      }
      data.xs.push_back(x);
      data.uys.push_back(u(uy_col));
    }
    return data;
  }  // end of extractContactData

  /*!
   * \brief fit the contact half-width from the squared nodal contact forces.
   * The nodal contact force at the interior nodes is f_i = p(x_i) h, where
   * p is the elliptical Hertz profile p(x) = p0 sqrt(1 - x^2 / b^2) and h is
   * the tributary width, hence f_i^2 = p0^2 h^2 (1 - x_i^2 / b^2) = u + v x_i^2
   * with u = p0^2 h^2 and v = -p0^2 h^2 / b^2. The element size h cancels in
   * -u/v = b^2, so the fit does not depend on any mesh length scale.
   * \param[in] sums: (n, sum X, sum F, sum X^2, sum X F), with X = x^2 and
   * F = f^2
   * \return the fitted contact half-width
   */
  mfem_mgis::real fitContactHalfWidth(
      const std::array<mfem_mgis::real, 5>& sums) noexcept {
    const auto n = sums[0];
    const auto sx = sums[1];
    const auto sf = sums[2];
    const auto sxx = sums[3];
    const auto sxf = sums[4];
    const auto v = (n * sxf - sx * sf) / (n * sxx - sx * sx);
    const auto u = (sf - v * sx) / n;
    return std::sqrt(-u / v);
  }  // end of fitContactHalfWidth

  //! \brief the indenter variants exercised by the test
  enum class Indenter {
    //! \brief CircleRigidBody2D built by the RigidBodyFactory
    factory,
    //! \brief GeneralRigidBody2D built by an implicit surface
    general,
    //! \brief MeshRigidBody2D built from a tessellated circle
    mesh,
    //! \brief MeshRigidBody2D built from a circle tessellated by parabolic
    //! segments (issue #604)
    mesh2
  };

  //! \brief string representation of an indenter variant
  std::string toString(const Indenter indenter) {
    switch (indenter) {
      case Indenter::factory:
        return "CircleRigidBody2D from the factory";
      case Indenter::general:
        return "GeneralRigidBody2D from an implicit surface";
      case Indenter::mesh:
        return "MeshRigidBody2D from a tessellated circle";
      case Indenter::mesh2:
        return "MeshRigidBody2D from a parabolic tessellated circle";
    }
    return "unknown indenter";
  }

  /*!
   * \brief number of segments of the tessellated indenter: the regular
   * n-gon inscribed in the circle of radius R. The sagitta of the polygon,
   * R (1 - cos(pi/n)), is about 1.8e-7, more than three orders of magnitude
   * below the indentation depth, hence the tessellated indenter is checked
   * against the same analytical relations as the analytic ones.
   */
  constexpr const int indenter_segments = 16384;

  /*!
   * \brief build the mesh of the tessellated indenter: the regular
   * n-gon inscribed in the circle of radius R centred at (cx, cy0),
   * triangulated as a fan of triangles from the centre of the polygon. The
   * vertices are ordered counter-clockwise and phase-shifted by half a
   * segment, hence a facet straddles the lowest point of the circle
   * symmetrically about the axis of symmetry: its normal is vertical, as
   * the normal of the analytic circle at the node lying on the symmetry
   * cut, whose horizontal displacement is prescribed: the contact row of
   * this node is then purely vertical and does not act on the prescribed
   * degree of freedom, which the enforcement rejects. The boundary segments
   * are oriented so that the interior of the polygon lies on their left:
   * the normals of the extracted facets point outward.
   * \return the indenter mesh
   */
  mfem::Mesh buildIndenterMesh() {
    mfem::Mesh mesh(2, indenter_segments + 1, indenter_segments,
                    indenter_segments, 2);
    mesh.AddVertex(cx, cy0);
    for (int k = 0; k != indenter_segments; ++k) {
      const auto theta =
          2.0 * M_PI * (k + 0.5) / indenter_segments;
      mesh.AddVertex(cx + R * std::cos(theta), cy0 + R * std::sin(theta));
    }
    for (int k = 0; k != indenter_segments; ++k) {
      mesh.AddElement(new mfem::Triangle(
          0, 1 + k, 1 + (k + 1) % indenter_segments, 1));
    }
    for (int k = 0; k != indenter_segments; ++k) {
      mesh.AddBdrElement(new mfem::Segment(
          1 + k, 1 + (k + 1) % indenter_segments, 1));
    }
    mesh.FinalizeTopology();
    return mesh;
  }

  /*!
   * \brief number of segments of the parabolic tessellated indenter: the
   * regular n-gon inscribed in the circle, refined to second order and the
   * midside nodes moved onto the circle. Each boundary segment is the
   * parabolic arc going through three points of the circle, hence the
   * geometric error is O(h^4) and the tessellation can be much coarser than
   * the first-order one (issue #604)
   */
  constexpr const int quadratic_indenter_segments = 1024;

  /*!
   * \brief build the mesh of the parabolic tessellated indenter: the regular
   * n-gon inscribed in the circle of radius R centred at (cx, cy0),
   * triangulated as a fan of triangles from the centre of the polygon,
   * refined to second order and the midside nodes of the boundary segments
   * moved onto the circle (issue #604). The vertices are ordered
   * counter-clockwise and phase-shifted by half a segment, hence the segment
   * straddling the lowest point of the circle is symmetric about the axis of
   * symmetry: its parabolic arc has a vertical normal at the lowest point,
   * as the normal of the analytic circle, and the contact row of the node
   * lying on the symmetry cut is purely vertical. The boundary segments are
   * oriented so that the interior of the polygon lies on their left: the
   * normals of the extracted facets point outward.
   * \return the parabolic indenter mesh
   */
  mfem::Mesh buildQuadraticIndenterMesh() {
    mfem::Mesh mesh(2, quadratic_indenter_segments + 1,
                    quadratic_indenter_segments, quadratic_indenter_segments,
                    2);
    mesh.AddVertex(cx, cy0);
    for (int k = 0; k != quadratic_indenter_segments; ++k) {
      const auto theta = 2.0 * M_PI * (k + 0.5) / quadratic_indenter_segments;
      mesh.AddVertex(cx + R * std::cos(theta), cy0 + R * std::sin(theta));
    }
    for (int k = 0; k != quadratic_indenter_segments; ++k) {
      mesh.AddElement(new mfem::Triangle(
          0, 1 + k, 1 + (k + 1) % quadratic_indenter_segments, 1));
    }
    for (int k = 0; k != quadratic_indenter_segments; ++k) {
      mesh.AddBdrElement(new mfem::Segment(
          1 + k, 1 + (k + 1) % quadratic_indenter_segments, 1));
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
      // transformation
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
      const double dy = ym - cy0;
      const double nn = std::hypot(dx, dy);
      (*nodes)(vdofs[jm]) = cx + R * dx / nn;
      (*nodes)(vdofs[nnodes + jm]) = cy0 + R * dy / nn;
    }
    return mesh;
  }  // end of buildQuadraticIndenterMesh

  /*!
   * \brief run the Hertz verification for one indenter variant
   *
   * The problem, the time loop and the checks are the same for every
   * variant; only the definition of the indenter differs: it is either
   * built by the RigidBodyFactory (CircleRigidBody2D carrying the motion
   * provided by the Motion parameter) or by the implicit surface of the
   * indenter (GeneralRigidBody2D, the descent being encoded in the time
   * dependence of the surface).
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] indenter: the indenter variant
   * \param[in, out] success: set to false if a check fails
   * \return false on fatal error, true otherwise
   */
  bool runHertzTest(mgis::Context& ctx,
                    const mfem_mgis::unit_tests::TestParameters& parameters,
                    const Indenter indenter,
                    bool& success) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto check = [&success, indenter](
                           const bool b, const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream()
            << "RigidBodyUnilateralContactHertzTest [" << toString(indenter)
            << "]: " << msg << "\n";
        success = false;
      }
    };
    const bool sequential = parameters.parallel == 0;

    // the problem: the bottom boundary (attribute 2) is clamped and the
    // symmetry cut (attribute 1, x = cx) enforces u_x = 0, which reduces the
    // problem to the half-domain [cx, 1] x [0, top]
    auto problem = buildProblem(ctx, parameters);
    for (const auto i : {0, 1}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, mfem_mgis::Parameters{{"Boundary", 2}, {"Component", i}}) |
          or_die;
    }
    problem.addUniformDirichletBoundaryCondition(
        ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", 0}}) |
        or_die;
    // the contact constraint: the top boundary (attribute 4) is in unilateral
    // contact with the circular indenter, whose centre descends from (cx, cy0)
    // with the speed delta / T
    const auto delta = prescribedIndentation();
    const auto v = delta / T;
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{4}) |
        or_die;
    switch (indenter) {
      case Indenter::factory: {
        // the indenter is built by the RigidBodyFactory: the descent is
        // provided by the Motion parameter of the body
        auto body = mfem_mgis::RigidBodyFactory::get().generate(
            ctx, "Circle",
            mfem_mgis::Parameters{
                {"Center", mfem_mgis::list{cx, cy0}},
                {"Radius", R},
                {"Motion", mfem_mgis::Parameters{
                               {"Origin", mfem_mgis::list{0.0, 0.0}},
                               {"Velocity", mfem_mgis::list{0.0, -v}}}}});
        if (isInvalid(body)) {
          mfem_mgis::getErrorStream()
              << "cannot build the circular indenter with the "
                 "RigidBodyFactory\n"
              << ctx.getErrorMessage() << "\n";
          return false;
        }
        contact->defineRigidBody(ctx, *body) | or_die;
        break;
      }
      case Indenter::general: {
        // the indenter is the circle of radius R whose centre descends from
        // (cx, cy0) with the speed v: its outer surface reads
        // hypot(x - cx, y - cy(t)) = R, with cy(t) = cy0 - v t. The function
        // is positive outside the indenter and its gradient is the outward
        // unit normal of the surface
        const auto cy = [v](const mfem_mgis::real t) noexcept {
          return cy0 - v * t;
        };
        contact->defineRigidBodyOuterSurface(
            ctx,
            [cy](const mfem_mgis::real x, const mfem_mgis::real y,
                 const mfem_mgis::real t) noexcept {
              return std::hypot(x - cx, y - cy(t)) - R;
            },
            [cy](const mfem_mgis::real x, const mfem_mgis::real y,
                 const mfem_mgis::real t) noexcept {
              return (x - cx) / std::hypot(x - cx, y - cy(t));
            },
            [cy](const mfem_mgis::real x, const mfem_mgis::real y,
                 const mfem_mgis::real t) noexcept {
              return (y - cy(t)) / std::hypot(x - cx, y - cy(t));
            }) |
            or_die;
        break;
      }
      case Indenter::mesh: {
        // the indenter is the regular n-gon inscribed in the circle, built
        // from the boundary of a mesh (issue #587): the descent is provided
        // by the rigid-body motion of the mesh body, as for the
        // CircleRigidBody2D variant
        auto indenter_mesh = buildIndenterMesh();
        const mfem_mgis::RigidBodyMotion2D motion(
            mfem_mgis::makePoint<2>(0.0, 0.0),
            mfem_mgis::makePoint<2>(0.0, -v), 0.0, 0.0);
        auto body = mfem_mgis::make_unique<mfem_mgis::MeshRigidBody2D>(
            ctx, indenter_mesh, std::vector<mfem_mgis::size_type>{}, false,
            motion);
        if (isInvalid(body)) {
          mfem_mgis::getErrorStream()
              << "cannot build the tessellated indenter\n"
              << ctx.getErrorMessage() << "\n";
          return false;
        }
        contact->defineRigidBody(ctx, std::move(body)) | or_die;
        break;
      }
      case Indenter::mesh2: {
        // the indenter is the circle tessellated by parabolic segments (issue
        // #604): each boundary segment goes through three points of the
        // circle, hence the geometric error is O(h^4) and the tessellation
        // is much coarser than the first-order one. The contact nodes lie on
        // curved facets: the Hessian of the signed distance is the shape
        // operator of the parabolic arc, and the consistent linearization of
        // the contact constraint stays exact. The descent is provided by the
        // rigid-body motion of the mesh body, as for the CircleRigidBody2D
        // variant
        auto indenter_mesh = buildQuadraticIndenterMesh();
        const mfem_mgis::RigidBodyMotion2D motion(
            mfem_mgis::makePoint<2>(0.0, 0.0), mfem_mgis::makePoint<2>(0.0, -v),
            0.0, 0.0);
        auto body = mfem_mgis::make_unique<mfem_mgis::MeshRigidBody2D>(
            ctx, indenter_mesh, std::vector<mfem_mgis::size_type>{}, false,
            motion);
        if (isInvalid(body)) {
          mfem_mgis::getErrorStream()
              << "cannot build the parabolic tessellated indenter\n"
              << ctx.getErrorMessage() << "\n";
          return false;
        }
        contact->defineRigidBody(ctx, std::move(body)) | or_die;
        break;
      }
    }
    // the small strain hypothesis is consistent with the linear elasticity
    // assumptions of the Hertz theory
    contact->setSmallStrainHypothesis(true);
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // linear solver and solver parameters
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;

    // time loop
    auto t = 0.0;
    const auto dt = T / static_cast<mfem_mgis::real>(nbsteps);
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      if (!problem.solve(ctx, t, dt)) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm (step " << i + 1
            << ")\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }

    auto fed = problem.getFiniteElementDiscretization();
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    if (sequential) {
      if (u.Size() != 2 * fed.getMesh<false>().GetNV()) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return false;
      }
    } else {
#ifdef MFEM_USE_MPI
      if (u.Size() != fed.getFiniteElementSpace<true>().GetTrueVSize()) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return false;
      }
#endif /* MFEM_USE_MPI */
    }

    ContactData data;
    if (sequential) {
      data = extractContactData<false>(ctx, problem, *contact_ptr, u,
                                       fed.getFiniteElementSpace<false>());
    } else {
#ifdef MFEM_USE_MPI
      data = extractContactData<true>(ctx, problem, *contact_ptr, u,
                                      fed.getFiniteElementSpace<true>());
      // reduce the sums, the force and the number of active rows over the
      // processes
      std::array<mfem_mgis::real, 7> buf{};
      buf[0] = data.force;
      std::copy(data.sums.begin(), data.sums.end(), buf.begin() + 1);
      buf[6] = static_cast<mfem_mgis::real>(data.n_active);
      MPI_Allreduce(MPI_IN_PLACE, buf.data(), 7, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      data.force = buf[0];
      data.sums = {buf[1], buf[2], buf[3], buf[4], buf[5]};
      data.n_active = static_cast<std::size_t>(buf[6]);
      data.xs.clear();
      data.uys.clear();
#endif /* MFEM_USE_MPI */
    }

    check(data.n_active != 0, "the contact must be active");
    const auto b_fit = fitContactHalfWidth(data.sums);
    // the modeled part of the domain is half of the full domain by symmetry,
    // hence the total contact force is twice the recovered sum
    const auto force_total = 2.0 * data.force;
    mfem_mgis::getOutputStream()
        << "Hertz test [" << toString(indenter) << "]: delta = " << delta
        << ", b fitted = " << b_fit << ", F' = " << force_total
        << ", active rows = " << data.n_active << "\n";

    // the implicit contact half-width for the prescribed indentation depth
    const auto b_implicit = contactHalfWidth(delta);
    const auto force_implicit =
        Estar * b_implicit * b_implicit * M_PI / (4.0 * R);
    mfem_mgis::getOutputStream() << "implicit solution: b = " << b_implicit
                                 << ", F' = " << force_implicit << "\n";

    // the contact force is checked against the analytical Hertz relation
    // written in terms of the fitted contact half-width. The finite width of
    // the block shifts the force-indentation relation with respect to the
    // half-space relation, which is why the reference uses the fitted
    // half-width
    const auto force_hertz = Estar * b_fit * b_fit * M_PI / (4.0 * R);
    const auto force_err = std::abs(force_total - force_hertz) / force_hertz;
    mfem_mgis::getOutputStream() << "force: analytical = " << force_hertz
                                 << ", relative error = " << force_err << "\n";
    check(force_err < 5e-2,
          "the contact force does not match the Hertz "
          "solution (error: " +
              std::to_string(force_err) + ")");

    if (sequential) {
      // the vertical displacement of the contacted nodes must follow the
      // parabolic closure profile u_y(x) = x^2 / (2 R) - delta
      auto disp_err = mfem_mgis::real{};
      for (std::size_t k = 0; k != data.xs.size(); ++k) {
        const auto expected = data.xs[k] * data.xs[k] / (2.0 * R) - delta;
        disp_err = std::max(disp_err, std::abs(data.uys[k] - expected));
      }
      const auto disp_err_rel = disp_err / delta;
      mfem_mgis::getOutputStream()
          << "maximum relative error on the vertical displacement of the "
          << "contacted nodes: " << disp_err_rel << "\n";
      check(disp_err_rel < 5e-2,
            "the vertical displacement of the contacted "
            "nodes does not match the parabolic profile");
    }
    return true;
  }  // end of runHertzTest

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  // every indenter variant is exercised: the analytic body built by the
  // factory, the implicit surface, the tessellated mesh body and the
  // parabolic tessellated mesh body (issue #604)
  for (const auto indenter : {Indenter::factory, Indenter::general,
                              Indenter::mesh, Indenter::mesh2}) {
    if (!runHertzTest(ctx, parameters, indenter, success)) {
      return EXIT_FAILURE;
    }
  }
  if (!success) {
    return EXIT_FAILURE;
  }
  mfem_mgis::getOutputStream() << "OK\n";
  return EXIT_SUCCESS;
}  // end of main
