/*!
 * \file   tests/CodeAsterSSNV128Test.cxx
 * \brief  Reproduction of the code_aster test SSNV128A: a square plate in
 * unilateral contact with friction on a rigid foundation.
 *
 * The plate occupies the square `[0, 0.04]^2` and is discretized with the
 * uniform 32 $\times$ 10 grid of bilinear quadrangles of
 * `ssnv128-plate.msh`, as in the `.datg` of the code_aster test (32 equal
 * divisions of length 0.00125 along the bottom edge and 10 divisions along
 * the height). The material is the linear elasticity of steel (E = 1.3e11,
 * nu = 0.2) under the plane strain hypothesis.
 *
 * The boundary conditions are those of the code_aster test:
 *
 * - the bottom edge (attribute 1) lies on the rigid foundation whose outer
 *   surface is `f(x, y, t) = -y`, enforced by the `RigidBodyUnilateralContact`
 *   constraint with the Coulomb friction model of coefficient `mu = 1`,
 *   resolved by the `PrimalDualActiveSet` method; the last bottom segment
 *   carries the attribute 5, so that the corner node `PPS = (0.04, 0)` is
 *   excluded from the contact rows: a degree of freedom handled by an
 *   essential boundary condition cannot be slaved by a multi-point constraint;
 * - the top edge (attribute 3) is subjected to the pressure `5.0e7` and the
 *   left edge (attribute 2) to the pressure `1.5e8`, both ramped linearly
 *   from zero to their full value over the time interval `[0, 1]`;
 * - the normal displacement is prescribed to zero on the right edge
 *   (attribute 4, `LBLOCX`);
 * - the corner node `PPS` is blocked in the vertical direction by
 *   `ImposedDirichletBoundaryConditionAtClosestNode`; its horizontal
 *   displacement is already prescribed to zero by the right edge constraint,
 *   which reproduces the `DX = DY = 0` prescription of the code_aster test.
 *
 * The reference values are the external reference displacements `DX` of the
 * five bottom edge nodes `PPA`, `PPB`, `PPC`, `PPD` and `PPE` checked by the
 * `TEST_RESU` blocks of the code_aster test `SSNV128A` (the code_aster
 * penalty solution itself is within 0.2% to 4% of these values, and the
 * tolerance of the code_aster test is 5%, which is used here as well). In
 * parallel computations the dof numbering differs from the sequential one,
 * hence the per-node comparison is skipped and the test only checks that the
 * resolution converges; the Lagrange multiplier enforcement of the contact
 * constraint makes the test sequential-only anyway.
 * \author Thomas Helfer
 * \date   13/12/2026
 */

#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/ImposedDirichletBoundaryConditionAtClosestNode.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/RigidBodyUnilateralContact.hxx"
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
  {
    // material: the linear elasticity of steel (E = 1.3e11, nu = 0.2), as in
    // the code_aster test
    constexpr const auto young = mfem_mgis::real(1.3e11);
    constexpr const auto poisson = mfem_mgis::real(0.2);
    const auto first_lame =
        young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    const auto shear = young / (2.0 * (1.0 + poisson));
    // pressures of the code_aster test: 5.0e7 on the top edge (LPRESV) and
    // 1.5e8 on the left edge (LPRESH), ramped linearly from zero to their
    // full value over the time interval [0, 1]
    constexpr const auto p_top = mfem_mgis::real(5.0e7);
    constexpr const auto p_left = mfem_mgis::real(1.5e8);
    const auto ramp = [](const mfem_mgis::real p,
                         const mfem_mgis::real t) noexcept {
      return p *
             std::min(std::max(t, mfem_mgis::real{0.0}), mfem_mgis::real{1.0});
    };
    // friction coefficient of the code_aster test (COULOMB = 1.0) and
    // parameters of the PrimalDualActiveSet friction resolution method, the
    // one which reproduces the rigid Coulomb law: the tangential interface is
    // an elastic spring of the tangential stiffness yielding at the Coulomb
    // bound, the friction cone is smoothed by the regularization parameter
    constexpr const auto mu_f = mfem_mgis::real(1.0);
    constexpr const auto tangential_stiffness = mfem_mgis::real(1e11);
    constexpr const auto eps = mfem_mgis::real(1e-3);
    // number of time steps
    constexpr const auto nbsteps = mfem_mgis::size_type{10};
    // reference values of the code_aster test: the external reference
    // displacements DX of the bottom edge nodes PPA, PPB, PPC, PPD and PPE,
    // checked with the 5% tolerance of the code_aster test
    struct ReferenceValue {
      //! \brief abscissa of the node
      mfem_mgis::real x;
      //! \brief name of the node in the code_aster test
      const char* name;
      //! \brief external reference value of DX
      mfem_mgis::real value;
      //! \brief value computed by the code_aster penalty resolution
      mfem_mgis::real code_aster_computed;
    };
    constexpr const auto tolerance = mfem_mgis::real(0.05);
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
    // - the pressures on the top edge (attribute 3) and on the left edge
    //   (attribute 2): a positive pressure compresses the boundary, as in
    //   the PRES_REP keyword of the code_aster test
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 3,
                 [ramp, p_top](const mfem_mgis::real t) noexcept {
                   return ramp(p_top, t);
                 }) |
                 or_die) |
        or_die;
    problem.addBoundaryCondition(
        ctx, make_unique<mfem_mgis::UniformImposedPressureBoundaryCondition>(
                 ctx, problem.getFiniteElementDiscretization(), 2,
                 [ramp, p_left](const mfem_mgis::real t) noexcept {
                   return ramp(p_left, t);
                 }) |
                 or_die) |
        or_die;
    // - the normal displacement is prescribed to zero on the right edge
    //   (attribute 4), as the LBLOCX group of the code_aster test
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                              {"Strategy", "LagrangeMultipliers"}}) |
        or_die;
    // - the corner node PPS = (0.04, 0) is blocked in the vertical
    //   direction; its horizontal displacement is prescribed to zero by the
    //   right edge constraint, which reproduces DX = DY = 0
    problem.addBoundaryCondition(
        ctx,
        make_unique<mfem_mgis::ImposedDirichletBoundaryConditionAtClosestNode>(
            ctx, problem.getFiniteElementDiscretization(),
            std::array<mfem_mgis::real, 2>{{0.04, 0.0}}, 1) |
            or_die) |
        or_die;
    // - the bottom edge (attribute 1) lies on the rigid foundation whose
    //   outer surface is f(x, y, t) = -y. The derivatives of f are df_dx = 0
    //   and df_dy = -1
    // the friction resolution method and its parameters are selected through
    // the command line; when they are not provided, the defaults reproduce the
    // rigid Coulomb law with the PrimalDualActiveSet method
    const std::string friction_method =
        (parameters.friction_method != nullptr && *parameters.friction_method)
            ? parameters.friction_method
            : "PrimalDualActiveSet";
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
    mfem_mgis::Parameters contact_parameters{
        {"Boundaries", mfem_mgis::list{1}},
        {"Strategy", "LagrangeMultipliers"},
        {"FrictionModel", mfem_mgis::dict{{"Coulomb", coulomb}}}};
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(), contact_parameters) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        [](const mfem_mgis::real, const mfem_mgis::real y,
           const mfem_mgis::real) noexcept { return -y; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return -1.0; });
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 50}}) |
        or_die;
    // mesh, used to locate the reference nodes in sequential computations
    const bool sequential = parameters.parallel == 0;
    auto fed_copy = problem.getFiniteElementDiscretization();
    const auto* mesh = sequential ? &fed_copy.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    if (parameters.order != 1) {
      mfem_mgis::getErrorStream()
          << "the test requires a finite element order of 1\n";
      return EXIT_FAILURE;
    }
    // time loop: the pressures are ramped from zero to their full value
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
    if (n_active == 0) {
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
    auto lambda_min = lambda[base];
    auto lambda_max = lambda[base];
    for (std::size_t r = 0; r != normal_rows.size(); ++r) {
      if (normal_rows[r] < 0) {
        continue;
      }
      const auto k = base + normal_rows[r];
      lambda_min = std::min(lambda_min, lambda[k]);
      lambda_max = std::max(lambda_max, lambda[k]);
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
    if (lambda_max <= 1e-8) {
      mfem_mgis::getErrorStream()
          << "the contact pressure must be positive (lambda = " << lambda_max
          << ")\n";
      success = false;
    }
    // comparison of the horizontal displacement of the reference nodes with
    // the external reference values of the code_aster test. The true
    // degrees of freedom are numbered component by component, hence the
    // degree of freedom associated with the x component of node `node` is
    // `node`
    if (sequential) {
      constexpr const std::array<ReferenceValue, 5> references = {{
          {0.0, "PPA", 2.86e-05, 2.8648839013e-05},
          {0.00125, "PPB", 2.72e-05, 2.72686641895e-05},
          {0.005, "PPC", 2.28e-05, 2.29235577257e-05},
          {0.0075, "PPD", 1.98e-05, 1.99288812011e-05},
          {0.01125, "PPE", 1.5e-05, 1.56084651799e-05},
      }};
      const auto& u = problem.getUnknowns(mfem_mgis::ets);
      if (u.Size() != 2 * nvs) {
        mfem_mgis::getErrorStream()
            << "invalid number of unknowns: " << u.Size() << " instead of "
            << 2 * nvs << "\n";
        return EXIT_FAILURE;
      }
      for (const auto& reference : references) {
        auto found = false;
        for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
          const auto* vertex = mesh->GetVertex(node);
          const auto x = vertex[0];
          const auto y = vertex[1];
          if (std::abs(y) > 1e-12 || std::abs(x - reference.x) > 1e-9) {
            continue;
          }
          found = true;
          const auto value = u[node];
          const auto relative_error =
              std::abs(value - reference.value) / std::abs(reference.value);
          mfem_mgis::getOutputStream()
              << reference.name << ": DX = " << value
              << ", code_aster external "
              << "reference: " << reference.value
              << " (code_aster penalty: " << reference.code_aster_computed
              << "), relative error: " << relative_error << "\n";
          if (relative_error > tolerance) {
            mfem_mgis::getErrorStream()
                << reference.name << ": the relative error " << relative_error
                << " exceeds the tolerance " << tolerance << "\n";
            success = false;
          }
        }
        if (!found) {
          mfem_mgis::getErrorStream() << "the node " << reference.name
                                      << " was not found in the mesh\n";
          success = false;
        }
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}