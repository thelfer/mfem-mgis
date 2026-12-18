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
 * resolution; the same checks are performed here, on the reactions carried
 * by the residual at the bottom face nodes:
 *
 * - the total normal reaction is positive, the contact pressures, carried
 *   by the residual components conjugate to the eliminated degrees of
 *   freedom, being non negative;
 * - the tangential reactions, carried by the residual at the free bottom
 *   face nodes, do not exceed the Coulomb bound `mu N`, up to the lag of
 *   the friction force across the internal Newton solves;
 * - the deformed bottom face does not transverse the floor;
 * - sliding does occur, i.e. the horizontal displacement of the bottom
 *   face nodes is non zero, so that the resolution actually exercises the
 *   friction law;
 * - the total reactions are compared with the Cast3M ones.
 *
 * The contact is enforced by elimination and the friction is resolved by
 * the `FrictionForce` method. The friction force of this method is lagged
 * across the internal Newton solves, but the fix of the issue #548 cures
 * the period-2 oscillation which prevented its convergence on this three
 * dimensional benchmark, and the reactions match the Cast3M ones within
 * one percent. The rigid Coulomb resolution methods do not meet the
 * tolerance of the reference test `RigidBodyCoulombFrictionTest` and are
 * not exercised here: see issues #549 and #550.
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
 * The quantitative checks are sequential-only, as they identify the
 * contact nodes on the sequential mesh; in parallel computations the test
 * only checks that the resolution converges.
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
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "UnitTestingUtilities.hxx"

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{3};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  {
    // material: the linear elasticity of the Cast3M test case
    // (E = 1.0e1, nu = 0.32)
    constexpr const auto young = mfem_mgis::real(1.0e1);
    constexpr const auto poisson = mfem_mgis::real(0.32);
    const auto first_lame =
        young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    const auto shear = young / (2.0 * (1.0 + poisson));
    // friction coefficient of the Cast3M test case (MU = 0.2)
    constexpr const auto mu_f = mfem_mgis::real(0.2);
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
    // time loop: [0, 2] is covered by 32 steps, a refinement of the time
    // steps of 0.25 of the Cast3M test case, which PASAPAS sub-iterates
    constexpr const auto total_time = mfem_mgis::real{2.0};
    constexpr const auto nbsteps = mfem_mgis::size_type{32};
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
    // df_dy = 0 and df_dz = -1. The contact is enforced by elimination and
    // the friction is resolved by the FrictionForce method: with the fix of
    // the issue #548, this combination converges on this three dimensional
    // benchmark and its reactions match the Cast3M ones, see the
    // documentation of the test
    mfem_mgis::Parameters contact_parameters{
        {"Boundaries", mfem_mgis::list{1}},
        {"Strategy", "Elimination"},
        {"FrictionModel",
         mfem_mgis::dict{{"Coulomb",
                          mfem_mgis::dict{{"Method", "FrictionForce"},
                                          {"FrictionCoefficient", mu_f}}}}}};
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
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-5},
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
    // quantitative checks: sequential computations only, the node based
    // identification of the contact boundary requires the sequential mesh
    if (sequential) {
      // the raw residual of the problem does not contain the forces exerted
      // by the constraint: at the solution of a problem enforced by
      // elimination, the residual components conjugate to the eliminated
      // degrees of freedom carry the normal contact reactions, and the
      // friction forces, applied to the residual by the non linear solver as
      // external loads, are balanced by the elastic forces at the free bottom
      // face nodes: the residual at the bottom face nodes carries the contact
      // reactions, whose sum gives the normal reaction FZ and the tangential
      // reaction FX of the contact surface
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != dim * nvs) {
        mfem_mgis::getErrorStream()
            << "invalid number of unknowns: " << u.Size() << " instead of "
            << dim * nvs << "\n";
        return EXIT_FAILURE;
      }
      auto& implementation = problem.template getImplementation<false>();
      auto nodal_forces = mfem::Vector(u.Size());
      implementation.Mult(u, nodal_forces);
      // the Cast3M reactions at the end of the loading, extracted with
      // `castem24`, on the contact surface
      constexpr const auto cast3m_fx = mfem_mgis::real(-10.5788);
      constexpr const auto cast3m_fz = mfem_mgis::real(53.0177);
      auto total_fx = mfem_mgis::real{0.0};
      auto total_fz = mfem_mgis::real{0.0};
      // minimum deformed z of the bottom face nodes: the Cast3M test case
      // checks that the floor is not transverse
      auto min_z = std::numeric_limits<mfem_mgis::real>::max();
      // maximum horizontal displacement of the bottom face nodes: sliding
      // must occur
      auto max_ux = mfem_mgis::real{0.0};
      // excess of the tangential reaction over the Coulomb bound mu*N at each
      // bottom face node, normalised by the largest normal reaction, as in
      // the Cast3M test case
      auto max_normal = mfem_mgis::real{0.0};
      auto bound_excess = mfem_mgis::real{0.0};
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto z = vertex[2];
        if (std::abs(z - 0.1) > 1e-9) {
          continue;
        }
        min_z = std::min(min_z, z + u[2 * nvs + node]);
        max_ux = std::max(max_ux, std::abs(u[node]));
        // the floor normal is oriented along the z axis. The true degrees of
        // freedom are numbered component by component, hence the degree of
        // freedom associated with the c component of node `node` is
        // `c * nvs + node`
        mfem::Vector force(dim);
        for (int d = 0; d != dim; ++d) {
          force[d] = nodal_forces[d * nvs + node];
        }
        const auto normal_force = force[2];
        max_normal = std::max(max_normal, normal_force);
        total_fx += force[0];
        total_fz += normal_force;
      }
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        if (std::abs(vertex[2] - 0.1) > 1e-9) {
          continue;
        }
        auto t2 = mfem_mgis::real{0.0};
        for (int d = 0; d != dim - 1; ++d) {
          t2 += nodal_forces[d * nvs + node] * nodal_forces[d * nvs + node];
        }
        bound_excess = std::max(
            bound_excess,
            max_normal > 0.0
                ? (std::sqrt(t2) - mu_f * nodal_forces[2 * nvs + node]) /
                      max_normal
                : mfem_mgis::real{0.0});
      }
      mfem_mgis::getOutputStream()
          << "contact reactions: FX = " << total_fx << ", FZ = " << total_fz
          << " (Cast3M: " << cast3m_fx << ", " << cast3m_fz << ")"
          << ", minimum deformed z of the bottom face: " << min_z
          << ", maximum horizontal displacement of the bottom face: " << max_ux
          << ", maximum relative Coulomb bound excess: " << bound_excess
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
      if (total_fz <= 1e-8) {
        mfem_mgis::getErrorStream()
            << "the total normal reaction must be positive (FZ = " << total_fz
            << ")\n";
        success = false;
      }
      // comparison with the Cast3M reactions: the FrictionForce method with
      // the Elimination strategy gives FX = -10.54 and FZ = 52.73, against
      // -10.58 and 53.02 for Cast3M
      if (std::abs(total_fx - cast3m_fx) > 0.01 * std::abs(cast3m_fx) ||
          std::abs(total_fz - cast3m_fz) > 0.01 * std::abs(cast3m_fz)) {
        mfem_mgis::getErrorStream()
            << "the contact reactions differ from the Cast3M ones: FX = "
            << total_fx << " (Cast3M: " << cast3m_fx << "), FZ = " << total_fz
            << " (Cast3M: " << cast3m_fz << ")\n";
        success = false;
      }
      // the Cast3M test case checks the Coulomb law at the precision of the
      // resolution (PRECISION = 2e-5); a larger tolerance is used here as the
      // friction force of the FrictionForce method is lagged across the
      // internal solves
      constexpr const auto bound_tolerance = mfem_mgis::real(1.0e-2);
      if (bound_excess > bound_tolerance) {
        mfem_mgis::getErrorStream()
            << "the Coulomb bound is exceeded by " << bound_excess << " which "
            << "exceeds the tolerance " << bound_tolerance << "\n";
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}