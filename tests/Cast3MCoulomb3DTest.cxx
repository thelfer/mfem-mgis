/*!
 * \file   tests/Cast3MCoulomb3DTest.cxx
 * \brief  Reproduction of the Cast3M test case Coulomb3D: a three
 * dimensional block in unilateral contact with Coulomb friction on a rigid
 * floor, pressed onto the floor and then sheared.
 *
 * The block occupies `[-5, 5] x [0, 10] x [0.1, 8.1]` and is discretized
 * with the uniform 17 $\times$ 17 $\times$ 17 grid of trilinear hexahedra
 * of `coulomb3d-block.msh`, as in the Cast3M test case (4913 CUB8
 * elements). The material is the linear elasticity of `Coulomb3D.dgibi`
 * (E = 1.0e1, nu = 0.32).
 *
 * The floor is the rigid body whose outer surface is the plane `z = 0`,
 * enforced by the `RigidBodyUnilateralContact` constraint with the Coulomb
 * friction model of coefficient `mu = 0.2`. The bottom face (attribute 1)
 * lies on this rigid surface; its initial gap is 0.1.
 *
 * The boundary conditions are those of the Cast3M test case: the three
 * components of the displacement are prescribed on the top face (attribute
 * 2): the vertical displacement is ramped to `-0.5` over the time interval
 * `[0, 1]` and held, which presses the block onto the floor, then the
 * horizontal displacement is ramped to `+0.6` over the time interval
 * `[1, 2]`, which shears the block into partial sliding. The time loop
 * covers `[0, 2]` with 32 steps, a refinement of the time steps of the
 * Cast3M test case, which PASAPAS sub-iterates.
 *
 * The Cast3M test case checks that the contact is not transverse and that
 * the Coulomb law `|T| <= mu N` is satisfied at the precision of the
 * resolution; the same checks are performed here:
 *
 * - the contact pressures, carried by the normal rows of the active set,
 *   are non negative;
 * - the tangential reactions, carried by the tangential rows exposed for
 *   the sticking nodes, do not exceed the Coulomb bound `mu N`;
 * - the deformed bottom face does not transverse the floor;
 * - sliding does occur, i.e. the horizontal displacement of the bottom face
 *   nodes is non zero, so that the resolution actually exercises the
 *   friction law.
 *
 * The friction resolution method and its parameters are selected through
 * the command line. The default is the `Regularized` method with the
 * regularization parameter `1e-3`, which is the stiffest value that
 * converges on this benchmark: the friction force of the `Regularized`
 * method depends on the normal multiplier, and the coupled system now
 * carries this dependence, so that the Newton iteration resolves the
 * friction force and the normal force simultaneously; without this
 * coupling the method oscillated at the marginal first-contact state and
 * only a soft regularization (`0.1`) converged. Below `1e-4` the tangent
 * of the smooth friction cone, which grows like `mu lambda_N / eps` at
 * vanishing slip, ill-conditiones the coupled system at the first-contact
 * step, where the normal force and the slip vanish together: this is the
 * semismooth singularity of the rigid Coulomb cone, and its rigorous
 * resolution — the direction-consistent tangent of the rigid law, or the
 * complementarity solver of issue #552 — remains open.
 *
 * The rigid Coulomb resolution methods do not converge on this three
 * dimensional benchmark at the time of writing: the lagged friction force
 * of `FrictionForce` settles into a period-2 oscillation and the active
 * set of `PrimalDualActiveSet` does not stabilize, both failing at the
 * first-contact step, where the stick/slip bound test is numerically
 * indeterminate because the normal force and the slip vanish together;
 * the frictionless resolution of the same problem converges cleanly. The
 * analysis is recorded on issues #549 and #552.
 *
 * The Cast3M reactions at the end of the loading, extracted with
 * `castem24`, are `FX = -10.5788`, `FY = -2.2881e-4` and `FZ = 53.0177` on
 * the contact surface, with normal reactions within `[0.0104, 0.2959]` and
 * a Coulomb criterion within `3.2e-6` of zero; the total tangential
 * reaction is within 0.2% of `mu` times the total normal reaction, so the
 * contact is almost fully sliding. At the first compression step the
 * total normal reaction is `3.387` and the interface is self balanced and
 * mostly sticking, with the most loaded nodes sitting at the Coulomb
 * bound.
 * The test is sequential-only, as the constraints enforced by Lagrange
 * multipliers are sequential-only.
 * \author Thomas Helfer
 * \date   14/12/2026
 */

#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{3};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  // profiling of the solver sections, on demand
  if (parameters.profile) {
    ctx.enableProfiling(true);
  }
  auto success = true;
  {
    // material: the linear elasticity of the Cast3M test case
    // (E = 1.0e1, nu = 0.32)
    constexpr const auto young = mfem_mgis::real(1.0e1);
    constexpr const auto poisson = mfem_mgis::real(0.32);
    const auto first_lame =
        young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    const auto shear = young / (2.0 * (1.0 + poisson));
    // friction coefficient of the Cast3M test case (MU = 0.2) and parameters
    // of the friction resolution methods: the default is the Regularized
    // method with the regularization parameter 1e-3, the stiffest value
    // that converges on this benchmark, see the documentation of the test
    constexpr const auto mu_f = mfem_mgis::real(0.2);
    constexpr const auto tangential_stiffness = mfem_mgis::real(1e3);
    constexpr const auto eps = mfem_mgis::real(1e-3);
    // loading of the Cast3M test case: the vertical displacement is ramped
    // to -0.5 over [0, 1] and held (EV1), the horizontal displacement is
    // ramped to +0.6 over [1, 2] (EV2)
    constexpr const auto u_z_final = mfem_mgis::real(-0.5);
    constexpr const auto u_x_final = mfem_mgis::real(0.6);
    const auto ramp_z = [](const mfem_mgis::real t) noexcept {
      return u_z_final *
             std::min(std::max(t, mfem_mgis::real{0.0}), mfem_mgis::real{1.0});
    };
    const auto ramp_x = [](const mfem_mgis::real t) noexcept {
      return u_x_final * std::min(std::max(t - 1.0, mfem_mgis::real{0.0}),
                                  mfem_mgis::real{1.0});
    };
    // time loop: [0, 2] is covered by 32 steps by default, a refinement of the
    // time steps of 0.25 of the Cast3M test case, which PASAPAS sub-iterates;
    // the number of steps can be overridden through the command line
    constexpr const auto total_time = mfem_mgis::real{2.0};
    const auto nbsteps = parameters.nbsteps > 0
                             ? static_cast<mfem_mgis::size_type>(parameters.nbsteps)
                             : mfem_mgis::size_type{32};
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
                {"Hypothesis", "Tridimensional"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    // material
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         first_lame) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", shear) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         first_lame) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", shear) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    // boundary conditions: the three components of the displacement are
    // prescribed on the top face (attribute 2), as the CL2, CL3 and CL4
    // blocks of the Cast3M test case completed by the DCL2 and DCL4
    // displacements
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 2, 0, ramp_x) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 2, 1) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 2, 2, ramp_z) |
                 or_die) |
        or_die;
    // the bottom face (attribute 1) lies on the rigid floor whose outer
    // surface is f(x, y, z, t) = -z. The derivatives of f are df_dx = 0,
    // df_dy = 0 and df_dz = -1. The friction resolution method and its
    // parameters are selected through the command line; the default is the
    // Regularized method, see the documentation of the test
    const std::string friction_method =
        (parameters.friction_method != nullptr && *parameters.friction_method)
            ? parameters.friction_method
            : "Regularized";
    const auto eps_val = parameters.friction_regularization > 0.0
                             ? parameters.friction_regularization
                             : eps;
    const auto stiffness_val = parameters.friction_tangential_stiffness > 0.0
                                   ? parameters.friction_tangential_stiffness
                                   : tangential_stiffness;
    mfem_mgis::dict coulomb{{"Method", friction_method},
                            {"FrictionCoefficient", mu_f}};
    if (friction_method == "Regularized" ||
        friction_method == "PrimalDualActiveSet") {
      coulomb.replaceOrInsert("Regularization", eps_val);
    }
    if (friction_method == "PrimalDualActiveSet") {
      coulomb.replaceOrInsert("TangentialStiffness", stiffness_val);
    }
    // the fixed-point acceleration of the outer Uzawa iteration is selected
    // through the command line for the augmented Lagrangian method, see
    // issue #558
    if (friction_method == "AugmentedLagrangian" &&
        parameters.friction_acceleration != nullptr &&
        *parameters.friction_acceleration != '\0') {
      coulomb.replaceOrInsert(
          "Acceleration", std::string{parameters.friction_acceleration});
    }
    // the Anderson parameters tune the UAnderson acceleration
    if (parameters.friction_anderson_method_order > 0) {
      coulomb.replaceOrInsert("AndersonMethodOrder",
                              parameters.friction_anderson_method_order);
    }
    if (parameters.friction_anderson_alternance > 0) {
      coulomb.replaceOrInsert("AndersonAlternance",
                              parameters.friction_anderson_alternance);
    }
    // the outer Uzawa iteration convergence criterion
    if (parameters.friction_uzawa_tolerance > 0.0) {
      coulomb.replaceOrInsert("UzawaTolerance",
                              parameters.friction_uzawa_tolerance);
    }
    // the tuning parameters of the selected acceleration algorithm
    if (parameters.friction_acceleration_trigger > 0) {
      coulomb.replaceOrInsert("AccelerationTrigger",
                              parameters.friction_acceleration_trigger);
    }
    if (parameters.friction_acceleration_period > 0) {
      coulomb.replaceOrInsert("AccelerationPeriod",
                              parameters.friction_acceleration_period);
    }
    if (parameters.friction_acceleration_epsilon > 0.0) {
      coulomb.replaceOrInsert("AccelerationEpsilon",
                              parameters.friction_acceleration_epsilon);
    }
    mfem_mgis::Parameters contact_parameters{
        {"Boundaries", mfem_mgis::list{1}},
        {"Strategy", "LagrangeMultipliers"},
        {"FrictionModel", mfem_mgis::dict{{"Coulomb", coulomb}}}};
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(), contact_parameters) |
        or_die;
    contact->defineRigidBodyOuterSurfaceWithFixedShape(
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real z,
           const mfem_mgis::real) noexcept { return -z; },
        [](const mfem_mgis::real, const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; });
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters: the augmented Lagrangian method resolves the
    // coupled contact/friction fixed point by an outer Uzawa iteration and is
    // tolerance-sensitive, it requires a tight Newton tolerance; the other
    // resolution methods are fine at the loose tolerance of the standard tier
    // (issue #556). The convergence criterion can be overridden through the
    // command line
    const auto rel_tol = parameters.relative_tolerance > 0
                             ? parameters.relative_tolerance
                             : (friction_method == "AugmentedLagrangian"
                                    ? mfem_mgis::real{1e-10}
                                    : mfem_mgis::real{1e-5});
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", rel_tol},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 100}}) |
        or_die;
    // mesh, used to locate the nodes in the sequential computations
    const bool sequential = parameters.parallel == 0;
    auto fed_copy = problem.getFiniteElementDiscretization();
    const auto* mesh = sequential ? &fed_copy.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    if (parameters.order != 1) {
      mfem_mgis::getErrorStream()
          << "the test requires a finite element order of 1\n";
      return EXIT_FAILURE;
    }
    // time loop
    auto t = mfem_mgis::real{0.0};
    const auto dt = total_time / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm at t = " << t << "\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    // the contact constraint has been added last, hence its multipliers are
    // the last entries of the vector. The normal rows carry the contact
    // pressures, which must be positive, and the tangential rows exposed
    // for the sticking nodes carry the tangential reactions, which must
    // not exceed the Coulomb bound
    const auto n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    auto lambda_min = mfem_mgis::real{0.0};
    auto lambda_max = mfem_mgis::real{0.0};
    auto bound_excess = mfem_mgis::real{0.0};
    auto n_active = 0;
    if (friction_method == "AugmentedLagrangian") {
      // the augmented Lagrangian method exposes no row: the contact reaction
      // is resolved by the Uzawa iteration of the method and carried by the
      // constraint state. The normal contact force is the normal component
      // of the residual-conjugate reaction and the tangential reaction its
      // tangential component: the pressure must be non negative and the
      // tangential reaction must lie within the Coulomb disk, which hold by
      // construction of the cone projection and are asserted as invariants
      const auto& reactions = contact_ptr->getAugmentedLagrangianReactions();
      const auto& normals = contact_ptr->getContactNormals();
      if (reactions.size() != normals.size() || reactions.empty()) {
        mfem_mgis::getErrorStream()
            << "invalid augmented Lagrangian reaction state\n";
        return EXIT_FAILURE;
      }
      // the largest normal reaction over the candidate rows: the bound
      // excess is normalised by it, as in the Cast3M test case
      lambda_max = mfem_mgis::real{0.0};
      for (std::size_t r = 0; r != reactions.size(); ++r) {
        auto r_n = mfem_mgis::real{0.0};
        for (int d = 0; d != dim; ++d) {
          r_n += reactions[r][d] * normals[r][d];
        }
        lambda_max = std::max(lambda_max, r_n);
      }
      lambda_min = lambda_max;
      for (std::size_t r = 0; r != reactions.size(); ++r) {
        auto r_n = mfem_mgis::real{0.0};
        for (int d = 0; d != dim; ++d) {
          r_n += reactions[r][d] * normals[r][d];
        }
        auto t2 = mfem_mgis::real{0.0};
        for (int d = 0; d != dim; ++d) {
          const auto r_t = reactions[r][d] - r_n * normals[r][d];
          t2 += r_t * r_t;
        }
        lambda_min = std::min(lambda_min, r_n);
        const auto excess = lambda_max > 0.0
                                ? (std::sqrt(t2) - mu_f * r_n) / lambda_max
                                : mfem_mgis::real{0.0};
        bound_excess = std::max(bound_excess, excess);
        if (r_n > 1e-10) {
          ++n_active;
        }
      }
      if (n_active == 0) {
        mfem_mgis::getErrorStream()
            << "no candidate row carries a positive normal reaction\n";
        success = false;
      }
    } else {
      const auto n_rows = contact_ptr->getConstraintMatrix().Height();
      if (n_rows == 0) {
        mfem_mgis::getErrorStream()
            << "the contact constraint has no active row\n";
        success = false;
      }
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      if (lambda.Size() < n_rows) {
        mfem_mgis::getErrorStream()
            << "invalid number of Lagrange multipliers: " << lambda.Size()
            << " instead of at least " << n_rows << "\n";
        return EXIT_FAILURE;
      }
      const auto& normal_rows = contact_ptr->getExposedNormalRows();
      const auto& tangent_rows = contact_ptr->getExposedTangentRows();
      const auto base = lambda.Size() - n_rows;
      lambda_min = lambda[base];
      lambda_max = lambda[base];
      for (std::size_t r = 0; r != normal_rows.size(); ++r) {
        if (normal_rows[r] < 0) {
          continue;
        }
        const auto k = base + normal_rows[r];
        lambda_min = std::min(lambda_min, lambda[k]);
        lambda_max = std::max(lambda_max, lambda[k]);
        // excess of the tangential reaction over the Coulomb bound mu*N on
        // the nodes carrying exposed tangential rows, normalised by the
        // maximum normal multiplier as in the Cast3M test case: a sticking
        // node exposes mesh_dimension - 1 tangential rows spanning the
        // friction plane, whose multipliers are the components of the
        // tangential reaction
        const int tr = tangent_rows[r];
        if (tr >= 0) {
          auto t2 = mfem_mgis::real{0.0};
          for (std::size_t j = 0; j != dim - 1; ++j) {
            const auto tv = lambda[base + tr + j];
            t2 += tv * tv;
          }
          const auto excess = (std::sqrt(t2) - mu_f * lambda[k]) / lambda_max;
          bound_excess = std::max(bound_excess, excess);
        }
      }
      n_active = n_rows;
    }
    mfem_mgis::getOutputStream()
        << "active rows: " << n_active << " (candidates: " << n_candidates
        << "), pressure range: [" << lambda_min << ", " << lambda_max
        << "], maximum relative Coulomb bound excess: " << bound_excess << "\n";
    if (lambda_min < -1e-10) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be non negative (lambda = "
          << lambda_min << ")\n";
      success = false;
    }
    if (lambda_max <= 1e-8) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be positive (lambda = " << lambda_max
          << ")\n";
      success = false;
    }
    // the Cast3M test case checks the Coulomb law at the precision of the
    // resolution (PRECISION = 2e-5); a larger tolerance is used here as the
    // tangential rows are exposed only for the sticking nodes and the
    // friction force of the slipping nodes is lagged
    constexpr const auto bound_tolerance = mfem_mgis::real(1.0e-2);
    if (bound_excess > bound_tolerance) {
      mfem_mgis::getErrorStream()
          << "the Coulomb bound is exceeded by " << bound_excess << " which "
          << "exceeds the tolerance " << bound_tolerance << "\n";
      success = false;
    }
    // comparison of the deformed bottom face with the floor and check that
    // sliding occurs. The true degrees of freedom are numbered component by
    // component, hence the degree of freedom associated with the c component
    // of node `node` is `c * nvs + node`
    if (sequential) {
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != dim * nvs) {
        mfem_mgis::getErrorStream()
            << "invalid number of unknowns: " << u.Size() << " instead of "
            << dim * nvs << "\n";
        return EXIT_FAILURE;
      }
      // minimum deformed z of the bottom face nodes: the Cast3M test case
      // checks that the floor is not transverse
      auto min_z = std::numeric_limits<mfem_mgis::real>::max();
      // maximum horizontal displacement of the bottom face nodes: sliding
      // must occur
      auto max_ux = mfem_mgis::real{0.0};
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto z = vertex[2];
        if (std::abs(z - 0.1) > 1e-9) {
          continue;
        }
        min_z = std::min(min_z, z + u[2 * nvs + node]);
        max_ux = std::max(max_ux, std::abs(u[node]));
      }
      mfem_mgis::getOutputStream()
          << "minimum deformed z of the bottom face: " << min_z
          << ", maximum horizontal displacement of the bottom face: " << max_ux
          << "\n";
      if (min_z < -1e-8) {
        mfem_mgis::getErrorStream()
            << "the bottom face transverses the floor (z = " << min_z << ")\n";
        success = false;
      }
      if (max_ux <= 1e-2) {
        mfem_mgis::getErrorStream()
            << "no sliding occurs at the bottom face (max ux = " << max_ux
            << ")\n";
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}