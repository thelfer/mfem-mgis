/*!
 * \file   tests/RigidBodyUnilateralContactTest.cxx
 * \brief  Test of the rigid body unilateral contact constraint: a flat rigid
 * punch described by the implicit surface `f(x, y, t) = h(t) - y`, with
 * `h(t) = 1 + g0 - v t`, descends on the top boundary of a unit square in
 * the hypothesis of plane strain, with lambda = mu. The normal
 * displacement is constrained on the left and bottom boundaries, which
 * removes the rigid body modes and makes the problem well posed.
 *
 * Before the contact, i.e. as long as `h(t) > 1`, the constraint is
 * inactive and the solution vanishes. Once the punch has reached the top
 * boundary, the contact is active and the normal displacement on the top
 * boundary is equal to the gap `h(t) - 1`. The analytical solutions of the
 * associated linear elasticity problems are:
 *
 * ```
 * u(x, y) = ( 0, 0 )                                  (inactive)
 * u(x, y) = ( -(h - 1) x / 3, (h - 1) y )             (active)
 * ```
 *
 * The Lagrange multipliers associated with the contact rows are the nodal
 * contact forces and must be positive. In parallel computations, the dof
 * numbering differs from the sequential one, hence the per-node comparison
 * is skipped and the test only checks that the resolution converges and that
 * the multipliers associated with the contact are positive.
 * \author Thomas Helfer
 * \date   11/12/2026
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
    //   top boundary (attribute 4). The constraint is instantiated by hand
    //   and the outer surface of the rigid body is defined by the equation
    //   f(x, y, t) = 1 + g0 - v t - y = 0, i.e. by the flat punch located
    //   at y = 1 + g0 - v t, descending with the speed v. The derivatives
    //   of f are df_dx = 0 and df_dy = -1
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{4}) |
        or_die;
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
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
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", abs_tol},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // mesh, used to evaluate the analytical solution in sequential
    // computations. The finite element order shall be 1, so that each node
    // carries one degree of freedom per component
    auto fed = problem.getFiniteElementDiscretization();
    const bool sequential = parameters.parallel == 0;
    const auto* mesh = sequential ? &fed.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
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
      if (sequential && u.Size() != 2 * nvs) {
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
      if (sequential) {
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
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
        err = std::sqrt(err);
        ref_norm = std::sqrt(ref_norm);
      }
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
      if (sequential && err > 1e-8 * ref_norm + 1e-14) {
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
