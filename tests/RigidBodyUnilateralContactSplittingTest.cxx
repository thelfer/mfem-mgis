/*!
 * \file   tests/RigidBodyUnilateralContactSplittingTest.cxx
 * \brief  Test of the force-as-load splitting route of the frictionless
 * contact constraint (issue #594): a flat rigid punch described by the
 * implicit surface `f(x, y, t) = h(t) - y`, with `h(t) = 1 + g0 - v t`,
 * descends on the top boundary of a unit square in the hypothesis of plane
 * strain, with lambda = mu. The normal displacement is constrained on the
 * left and bottom boundaries, which removes the rigid body modes and makes
 * the problem well posed.
 *
 * The contact is enforced by the splitting route: no row is exposed to the
 * solver, the normal contact force is carried by a dual variable refreshed by
 * the projected and accelerated update `lambda <- Pi(lambda - rho g(u))`, and
 * the force enters the primal solve as an explicit load. The active-set loop
 * is replaced by the dual iteration {primal solve; dual update}. With the
 * `--frozen-tangent` option, the primal solve uses the constant-operator mode
 * (issue #594, step 1): the jacobian is assembled once per internal solve and
 * frozen, only the right-hand side moving.
 *
 * The fixed point of the splitting iteration is the Signorini solution, so
 * the solution must match the analytical solution of the associated linear
 * elasticity problems:
 *
 * ```
 * u(x, y) = ( 0, 0 )                                  (inactive)
 * u(x, y) = ( -(h - 1) x / 3, (h - 1) y )             (active)
 * ```
 *
 * The nodal contact forces carried by the dual variable must be non negative
 * and, once the contact is active, must be carried by all the candidate nodes.
 * \author Thomas Helfer
 * \date   29/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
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
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", dim},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver,
                      mfem_mgis::Parameters{}}}},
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
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         modulus) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus",
                                         modulus) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // multi-point constraints:
    // - the normal displacement is constrained on the left boundary
    //   (attribute 1) and on the bottom boundary (attribute 2), while the
    //   tangential displacement is free. These constraints remove the rigid
    //   body modes, which makes the problem well posed
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1, 2}},
                              {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    // - the unilateral contact with the rigid punch is prescribed on the
    //   top boundary (attribute 4) and enforced by the force-as-load
    //   splitting route of issue #594: no row is exposed and the normal
    //   contact force is carried by a dual variable
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{4}) |
        or_die;
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    contact->setSplittingEnforcement(true);
    contact->defineRigidBodyOuterSurface(
        ctx,
        [g0, v](const mfem_mgis::real, const mfem_mgis::real y,
                const mfem_mgis::real t) noexcept {
          return 1.0 + g0 - v * t - y;
        },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; }) |
        or_die;
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters: the constant-operator mode is selected by
    // the test options, the splitting route being enforced by the constraint
    problem.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", 1e-10},
              {"AbsoluteTolerance", abs_tol},
              {"MaximumNumberOfIterations", 10},
              {"FrozenTangent", bool(parameters.frozen_tangent)}}) |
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
      // the nodal contact forces carried by the dual variable of the
      // splitting route: they must be non negative and, once the contact is
      // active, carried by all the candidate nodes
      const auto& forces = contact_ptr->getContactForces();
      auto n_forces = 0;
      auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
      auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
      for (mfem_mgis::size_type k = 0; k != forces.Size(); ++k) {
        if (forces(k) > 1e-8 * modulus) {
          ++n_forces;
        }
        lam_min = std::min(lam_min, forces(k));
        lam_max = std::max(lam_max, forces(k));
      }
      mfem_mgis::getOutputStream()
          << "step " << i + 1 << ": h = " << h << ", L2 error on the "
          << "displacement: " << err << " (analytical norm: " << ref_norm
          << "), contact forces: [" << lam_min << ", " << lam_max << "], "
          << "nonzero: " << n_forces << " (expected: "
          << (is_active ? n_candidates : 0) << ")\n";
      if (err > 1e-8 * ref_norm + 1e-14) {
        success = false;
      }
      const auto expected_n_forces = is_active ? n_candidates : 0;
      if (n_forces != expected_n_forces) {
        mfem_mgis::getErrorStream()
            << "the number of nodes carrying a contact force does not match "
               "the expected value\n";
        success = false;
      }
      // NOTE: in parallel computations, a process may own no contacted node,
      // hence no contact force to check
      if ((n_candidates != 0) && (lam_min < -1e-10 * modulus)) {
        mfem_mgis::getErrorStream()
            << "the nodal contact force must be non negative (lambda = "
            << lam_min << ")\n";
        success = false;
      }
      if ((n_candidates != 0) && is_active &&
          (lam_max <= 1e-8 * modulus)) {
        mfem_mgis::getErrorStream()
            << "the nodal contact force must be positive (lambda = "
            << lam_max << ")\n";
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}