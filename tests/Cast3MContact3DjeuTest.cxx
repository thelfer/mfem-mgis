/*!
 * \file   tests/Cast3MContact3DjeuTest.cxx
 * \brief  Reproduction of the Cast3M test case Contact3Djeu: a three
 * dimensional cube in frictionless unilateral contact with a rigid floor,
 * with an initial gap.
 *
 * The cube occupies `[0, 10]^3`-like dimensions: it spans `[-5, 5]` along x,
 * `[0, 10]` along y and `[0.101, 10.101]` along z, and is discretized with
 * the uniform 7 $\times$ 7 $\times$ 7 grid of trilinear hexahedra of
 * `contact3djeu-cube.msh`, as in the Cast3M test case (343 CUB8 elements).
 * The material is the linear elasticity of `Contact3Djeu.dgibi`
 * (E = 1.0e3, nu = 0.3).
 *
 * The floor is the rigid body whose outer surface is the plane
 * `z = 1e-3`, i.e. `f(x, y, z, t) = 1e-3 - z`: the `JEU 1e-3` parameter of
 * the Cast3M contact model keeps the cube bottom face at least 1e-3 above
 * the nominal floor `z = 0`, so the rigid surface is offset by 1e-3. The
 * bottom face (attribute 1) lies on this rigid surface and is enforced by
 * the frictionless `RigidBodyUnilateralContact` constraint; the initial gap
 * of the bottom face nodes is 0.1.
 *
 * The boundary conditions are those of the Cast3M test case:
 *
 * - the vertical displacement is prescribed to `-0.101` on the top face
 *   (attribute 2), ramped linearly from zero over the time interval
 *   `[0, 1]`, which closes the 0.1 gap and compresses the cube by 0.001;
 * - the horizontal displacement is prescribed to zero on the face `x = -5`
 *   (attribute 3, component x) and on the face `y = 0` (attribute 4,
 *   component y).
 *
 * The solution is compared with the analytical solution of the Cast3M test
 * case, which is the uniform uniaxial compression state
 * `sigma_zz = -0.1`, `sigma_xx = sigma_yy = 0`, i.e. the displacements
 *
 * ```
 * u_x = (x + 5) * 3e-5,  u_y = y * 3e-5,
 * u_z = -0.1 + (z - 0.1) * (-1e-4),
 * ```
 *
 * which are the exact solution of the discrete problem since the linear
 * hexahedra represent the linear displacement field exactly. The Cast3M
 * test case checks that the maximum relative displacement error, defined
 * as the maximum absolute error divided by the maximum absolute analytical
 * displacement, is smaller than 1e-4; the same check is performed here. The
 * contact pressures are also checked to be non negative. In parallel
 * computations, the dof numbering differs from the sequential one, hence
 * the per-node comparison is skipped and the test only checks that the
 * resolution converges and that the contact pressures carried by the active
 * rows owned by the process are the positive contact pressures.
 * \author Thomas Helfer
 * \date   13/12/2026
 */

#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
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
  auto success = true;
  {
    // material: the linear elasticity of the Cast3M test case
    // (E = 1.0e3, nu = 0.3)
    constexpr const auto young = mfem_mgis::real(1.0e3);
    constexpr const auto poisson = mfem_mgis::real(0.3);
    const auto first_lame =
        young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    const auto shear = young / (2.0 * (1.0 + poisson));
    // geometry of the Cast3M test case: the cube spans [-5, 5] along x,
    // [0, 10] along y and [0.101, 10.101] along z; the top face is pushed
    // down by 0.101, which closes the 0.1 gap above the rigid floor and
    // compresses the cube by 0.001
    constexpr const auto u_top = mfem_mgis::real(-0.101);
    // the rigid floor is the plane z = 1e-3, which reproduces the
    // JEU 1e-3 parameter of the Cast3M contact model
    constexpr const auto jeu = mfem_mgis::real(1.0e-3);
    // analytical solution of the Cast3M test case: uniform uniaxial
    // compression sigma_zz = -0.1, hence eps_zz = -1e-4 and
    // eps_xx = eps_yy = -nu eps_zz = 3e-5
    constexpr const auto eps_xx = mfem_mgis::real(3.0e-5);
    constexpr const auto eps_zz = mfem_mgis::real(-1.0e-4);
    // number of time steps: the vertical displacement is ramped linearly
    // from zero to its full value over the time interval [0, 1]
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // tolerance of the Cast3M test case on the maximum relative error
    constexpr const auto tolerance = mfem_mgis::real(1.0e-4);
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
    // boundary conditions
    // - the horizontal displacements are prescribed to zero on the faces
    //   x = -5 (attribute 3, component x) and y = 0 (attribute 4, component
    //   y), as the CLSCX0 and CLSCY0 blocks of the Cast3M test case
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3, 0) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 4, 1) |
                 or_die) |
        or_die;
    // - the vertical displacement is prescribed on the top face (attribute
    //   2, component z), ramped linearly from zero to its full value over
    //   the time interval [0, 1], as the DCLC2 displacement of the Cast3M
    //   test case
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 2, 2,
                 [u_top](const mfem_mgis::real t) noexcept {
                   return u_top *
                          std::min(std::max(t, mfem_mgis::real{0.0}),
                                   mfem_mgis::real{1.0});
                 }) |
                 or_die) |
        or_die;
    // - the bottom face (attribute 1) lies on the rigid floor whose outer
    //   surface is f(x, y, z, t) = 1e-3 - z. The derivatives of f are
    //   df_dx = 0, df_dy = 0 and df_dz = -1
    mfem_mgis::Parameters contact_parameters{
        {"Boundaries", mfem_mgis::list{1}},
        {"Strategy", "LagrangeMultipliers"}};
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(), contact_parameters) |
        or_die;
    contact->defineRigidBodyOuterSurfaceWithFixedShape(
        [jeu](const mfem_mgis::real, const mfem_mgis::real,
              const mfem_mgis::real z,
              const mfem_mgis::real) noexcept { return jeu - z; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; });
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-5},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    // mesh, used to locate the nodes in the sequential comparison
    const bool sequential = parameters.parallel == 0;
    auto fed_copy = problem.getFiniteElementDiscretization();
    const auto* mesh = sequential ? &fed_copy.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    if (parameters.order != 1) {
      mfem_mgis::getErrorStream()
          << "the test requires a finite element order of 1\n";
      return EXIT_FAILURE;
    }
    // time loop: the vertical displacement is ramped from zero to its full
    // value over the time interval [0, 1]
    auto t = mfem_mgis::real{0.0};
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
    }
    // the contact constraint has been added last, hence its multipliers are
    // the last entries of the vector. The normal rows carry the contact
    // pressures, which must be positive
    const auto n_active = contact_ptr->getConstraintMatrix().Height();
    const auto n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    // NOTE: in parallel computations, a process may own no contact row, hence
    // the contact is only checked to be active in sequential computations
    if (sequential && n_active == 0) {
      mfem_mgis::getErrorStream()
          << "the contact constraint has no active row\n";
      success = false;
    }
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
    if (lambda.Size() < n_active) {
      mfem_mgis::getErrorStream()
          << "invalid number of Lagrange multipliers: " << lambda.Size()
          << " instead of at least " << n_active << "\n";
      return EXIT_FAILURE;
    }
    const auto& normal_rows = contact_ptr->getExposedNormalRows();
    const auto base = lambda.Size() - n_active;
    auto lambda_min = mfem_mgis::real{0.0};
    auto lambda_max = mfem_mgis::real{0.0};
    if (n_active > 0) {
      lambda_min = lambda[base];
      lambda_max = lambda[base];
      for (std::size_t r = 0; r != normal_rows.size(); ++r) {
        if (normal_rows[r] < 0) {
          continue;
        }
        const auto k = base + normal_rows[r];
        lambda_min = std::min(lambda_min, lambda[k]);
        lambda_max = std::max(lambda_max, lambda[k]);
      }
    }
    mfem_mgis::getOutputStream()
        << "active rows: " << n_active << " (candidates: " << n_candidates
        << "), pressure range: [" << lambda_min << ", " << lambda_max << "]\n";
    if (lambda_min < -1e-10) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be non negative (lambda = "
          << lambda_min << ")\n";
      success = false;
    }
    // NOTE: in parallel computations, a process may own no active row, hence
    // the positivity of the contact pressure is only checked where there are
    // active rows
    if (n_active > 0 && lambda_max <= 1e-8) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be positive (lambda = " << lambda_max
          << ")\n";
      success = false;
    }
    // comparison of the displacement field with the analytical solution of
    // the Cast3M test case. The true degrees of freedom are numbered
    // component by component, hence the degree of freedom associated with
    // the c component of node `node` is `c * nvs + node`
    if (sequential) {
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != dim * nvs) {
        mfem_mgis::getErrorStream()
            << "invalid number of unknowns: " << u.Size() << " instead of "
            << dim * nvs << "\n";
        return EXIT_FAILURE;
      }
      // maximum absolute analytical displacement, as the normalisation of
      // the Cast3M error metric: max |u| = max |uz| = 0.101...
      auto u_max = mfem_mgis::real{0.0};
      auto err_max = mfem_mgis::real{0.0};
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto x = vertex[0];
        const auto y = vertex[1];
        const auto z = vertex[2];
        const std::array<mfem_mgis::real, 3> u_analytic = {
            (x + 5.0) * eps_xx, y * eps_xx,
            -0.1 + (z - 0.1) * eps_zz};
        for (std::size_t c = 0; c != dim; ++c) {
          u_max = std::max(u_max, std::abs(u_analytic[c]));
          err_max = std::max(err_max,
                             std::abs(u_analytic[c] - u[c * nvs + node]));
        }
      }
      const auto relative_error = err_max / u_max;
      mfem_mgis::getOutputStream()
          << "maximum absolute displacement error: " << err_max
          << ", maximum relative displacement error: " << relative_error
          << "\n";
      if (relative_error > tolerance) {
        mfem_mgis::getErrorStream()
            << "the relative displacement error " << relative_error
            << " exceeds the tolerance " << tolerance << "\n";
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}