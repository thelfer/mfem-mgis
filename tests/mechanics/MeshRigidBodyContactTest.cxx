/*!
 * \file   tests/mechanics/MeshRigidBodyContactTest.cxx
 * \brief  Test of the unilateral contact of a boundary on a rigid body built
 * from the boundary of a mesh (issue #587): a flat rigid punch, whose outer
 * surface is the bottom face of a rectangular mesh, descends on the top
 * boundary of a unit square with a constant speed. The problem is the one of
 * RigidBodyUnilateralContactTest, with the flat punch of the implicit surface
 * `f(x, y, t) = h(t) - y` replaced by a mesh-based rigid body: the punch is
 * the rectangle [-2, 2] x [1.01, 1.11] of the body frame, translated by the
 * rigid-body motion `v = (0, -0.03)`, so that its bottom face reads
 * `y = 1.01 - 0.03 t` in the global frame, as the analytic punch.
 *
 * The analytical solutions are the ones of RigidBodyUnilateralContactTest:
 * before the contact the solution vanishes; once the contact is active, the
 * normal displacement on the top boundary is equal to the gap and the
 * Lagrange multipliers are the positive nodal contact forces. The contact
 * nodes lie within the bottom facets of the punch, away from its edges: the
 * consistent linearization is then exact (the Hessian of the signed distance
 * vanishes within a facet), as for the analytic flat punch.
 *
 * The body is provided to the constraint with the `defineRigidBody` overload
 * taking the mesh (fixed punch, first definition) and with the
 * `defineRigidBody` overload taking a unique pointer (moving punch, second
 * definition, which replaces the first one): both routes are checked.
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <utility>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/mesh/segment.hpp>
#include <mfem/mesh/quadrilateral.hpp>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief build the mesh of the flat punch: the rectangle [-2, 2] x [1.01,
   * 1.11] of the body frame, split into 4 quadrilaterals. The boundary
   * segments are oriented so that the interior of the punch lies on their
   * left, hence the normals of the extracted facets point outward: the normal
   * of the bottom face, which carries the contact, is (0, -1).
   * \return the punch mesh
   */
  mfem::Mesh buildPunchMesh() {
    mfem::Mesh mesh(2, 10, 4, 10, 2);
    // the nodes of the 4 x 1 grid of quadrilaterals
    for (int k = 0; k != 5; ++k) {
      mesh.AddVertex(-2.0 + k, 1.01);
    }
    for (int k = 0; k != 5; ++k) {
      mesh.AddVertex(-2.0 + k, 1.11);
    }
    for (int k = 0; k != 4; ++k) {
      mesh.AddElement(new mfem::Quadrilateral(k, k + 1, 5 + k + 1, 5 + k, 1));
    }
    // the boundary segments, oriented so that the interior lies on the left:
    // the bottom face runs from left to right, the top face from right to
    // left, the left face downward and the right face upward
    const std::vector<int> boundaries{0, 1, 1, 2, 2, 3, 3, 4, 4, 9,
                                      9, 8, 8, 7, 7, 6, 6, 5, 5, 0};
    for (size_t k = 0; k != boundaries.size(); k += 2) {
      mesh.AddBdrElement(
          new mfem::Segment(boundaries[k], boundaries[k + 1], 1));
    }
    mesh.FinalizeTopology();
    return mesh;
  }  // end of buildPunchMesh

}  // namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  // the case is treated with unit elastic moduli and with elastic moduli
  // given in Pa, for which the absolute tolerance, which is a force, is much
  // larger than the imposed displacements
  for (const auto& [modulus, abs_tol] :
       {std::pair<mfem_mgis::real, mfem_mgis::real>{1.0, 1e-14},
        std::pair<mfem_mgis::real, mfem_mgis::real>{1e11, 1.0}}) {
    // initial gap between the punch and the top boundary
    constexpr const auto g0 = mfem_mgis::real(0.01);
    // downward speed of the punch
    constexpr const auto v = mfem_mgis::real(0.03);
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {16, 16})},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    // materials: linear elasticity with lambda = mu
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", modulus) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the left boundary
    //   (attribute 4) and on the bottom boundary (attribute 1), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4, 1}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    // - the unilateral contact with the mesh-based rigid punch is prescribed
    //   on the top boundary (attribute 3). The constraint is instantiated by
    //   hand. The punch is the rectangle [-2, 2] x [1.01, 1.11] of the body
    //   frame, built by buildPunchMesh, carrying the downward rigid-body
    //   motion: its bottom face reads y = 1.01 - v t in the global frame, as
    //   the analytic punch of RigidBodyUnilateralContactTest
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{3}) |
        or_die;
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    // the body is first defined with the overload taking the mesh: the
    // fixed punch, which lies just above the top boundary and is then inactive
    auto punch_mesh = buildPunchMesh();
    contact->defineRigidBody(ctx, punch_mesh, {}, false) | or_die;
    // the moving punch replaces the fixed one: the body is built from the
    // same mesh with the rigid-body motion, and the constraint refreshes its
    // candidate rows with the new body
    const mfem_mgis::RigidBodyMotion2D motion(mfem_mgis::makePoint<2>(0.0, 0.0),
                                              mfem_mgis::makePoint<2>(0.0, -v),
                                              0.0, 0.0);
    contact->defineRigidBody(
        ctx, mfem_mgis::make_unique<mfem_mgis::MeshRigidBody2D>(
                 ctx, punch_mesh, std::vector<mfem_mgis::size_type>{}, false,
                 motion)) |
        or_die;
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", abs_tol},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // nodes owned by the process, used to evaluate the analytical solution.
    // The finite element order shall be 1, so that each node carries one
    // degree of freedom per component
    const auto nodes = mfem_mgis::unit_tests::getOwnedNodes(problem);
    const auto nvs = static_cast<mfem_mgis::size_type>(nodes.size());
    const auto n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // comparing the solution with the analytical solution
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "the test requires a finite element order of 1\n";
        return EXIT_FAILURE;
      }
      // height of the punch at the end of the time step
      const auto h = 1.0 + g0 - v * t;
      // the contact is active once the punch has reached the top boundary
      const auto is_active = h < 1.0;
      mfem_mgis::real err = 0.0;
      mfem_mgis::real ref_norm = 0.0;
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto& vertex = nodes[node];
        const auto x = vertex[0];
        const auto y = vertex[1];
        // analytical solution for lambda = mu: before the contact the
        // solution vanishes; once the contact is active, the normal
        // displacement on the top boundary is equal to the gap h - 1, the
        // horizontal stress vanishes on the right boundary, hence the
        // horizontal strain is -(h - 1) / 3 and the vertical strain is
        // h - 1
        const auto expected_x = is_active ? -(h - 1.0) * x / 3.0 : 0.0;
        const auto expected_y = is_active ? (h - 1.0) * y : 0.0;
        // NOTE: the true degrees of freedom are numbered component by
        // component, hence the degree of freedom associated with the x
        // component of node `node` is `node` and the one associated with
        // the y component is `nvs + node`
        const auto diff_x = u(node) - expected_x;
        const auto diff_y = u(nvs + node) - expected_y;
        err += diff_x * diff_x + diff_y * diff_y;
        ref_norm += expected_x * expected_x + expected_y * expected_y;
      }
      mfem_mgis::unit_tests::computeNorms(problem, err, ref_norm);
      // recovering the Lagrange multipliers associated with the multi-point
      // constraints. The contact constraint has been added last, hence its
      // multipliers are the last entries of the vector. They are the nodal
      // contact forces and must be positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto n_active = contact_ptr->getConstraintMatrix().Height();
      const auto expected_n_active = is_active ? n_candidates : 0;
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": h = " << h << ", L2 error on the "
          << "displacement: " << err << " (analytical norm: " << ref_norm
          << "), active rows: " << n_active
          << " (expected: " << expected_n_active << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      if (n_active != expected_n_active) {
        mfem_mgis::getErrorStream()
            << "the number of active rows does not match the expected value\n";
        success = false;
      }
      if (n_active != 0) {
        // NOTE: in parallel computations, a process may own no contacted
        // degree of freedom, hence no multiplier to check
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
        for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
          lam_min = std::min(lam_min, lambda(k));
          lam_max = std::max(lam_max, lambda(k));
        }
        mfem_mgis::getOutputStream() << ", nodal contact forces: [" << lam_min
                                     << ", " << lam_max << "]\n";
        if (lam_min < -1e-10 * modulus) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be non negative (lambda = "
              << lam_min << ")\n";
          success = false;
        }
        if (lam_max <= 1e-8 * modulus) {
          mfem_mgis::getErrorStream()
              << "the nodal contact force must be positive (lambda = "
              << lam_max << ")\n";
          success = false;
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}