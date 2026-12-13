/*!
 * \file   tests/RigidBodyFrictionTest.cxx
 * \brief  Test of the regularized Coulomb friction of the
 * RigidBodyUnilateralContact constraint
 *
 * The test checks the wiring of the friction contribution into the
 * ConstrainedNewtonSolver nonlinear solver for the Regularized and
 * FrictionForce friction resolution methods, see issue #547. The contact is
 * checked when it is enforced by Lagrange multipliers and when it is
 * enforced by elimination, for which the two estimates of the normal
 * contact multipliers selected by the MultiplierEstimate method parameter
 * of the Elimination strategy are checked. For the FrictionForce method,
 * the stick is enforced by the tangential rows locking the tangential
 * displacement of the contacted nodes and the slip is released with the
 * saturated friction force applied as a lagged external load. In the
 * FrictionForce cases, the tangential displacement is prescribed on the
 * left boundary: the contact nodes shared with this boundary are not
 * locked tangentially, as the tangential degree of freedom of such a node
 * is prescribed by another constraint, and the prescribed tangential
 * displacement keeps the lagged saturated friction force of these nodes
 * in equilibrium. The FixedMultiplier method is checked as well: in the
 * slip regime the saturated traction is prescribed through the multiplier
 * of the tangential rows, which enters the equilibrium through the term
 * M^T lambda of the coupled system.
 *
 * The problem is a unit square of linear elastic material (lambda = mu = 1)
 * resting on a rigid foundation and sheared by an imposed tangential
 * displacement:
 *
 * - the normal displacement is imposed on the top boundary (attribute 4):
 *   `n . u = -g0 t`, which compresses the block;
 * - the tangential drive is imposed on the right boundary (attribute 3):
 *   `n . u = delta t`, which shears the block;
 * - the bottom boundary (attribute 2) is in unilateral contact with a rigid
 *   foundation whose outer surface is `f(x, y, t) = v_f t - y`, i.e. a flat
 *   foundation rising with the speed `v_f`, which is over-closed from the
 *   start and squeezes the block between the two loaded boundaries.
 *
 * The friction is selected by the FrictionModel parameter of the
 * RigidBodyUnilateralContact constraint: Coulomb model, Regularized method,
 * friction coefficient `mu_f` and regularization parameter `eps`.
 *
 * In the stick regime, i.e. when the shear stress at the interface remains
 * below the Coulomb bound `mu_f p`, the regularized law behaves as a stiff
 * tangential spring of stiffness `mu_f p / eps` per unit of boundary length,
 * hence the interface slip is estimated as `s ~ (tau / (mu_f p)) eps`, where
 * `tau` is the interface shear stress: the slip is proportional to the
 * regularization parameter and inversely proportional to the friction
 * coefficient. The test checks:
 *
 * - the resolution converges and the contact is fully active, with positive
 *   contact pressures;
 * - the friction reduces the interface slip drastically with respect to a
 *   frictionless resolution, where the tangential displacement of the bottom
 *   boundary is free;
 * - the interface slip is inversely proportional to the friction
 *   coefficient: halving `mu_f` doubles the slip, which checks that the
 *   normal contact multipliers reaching the friction law set the bound
 *   correctly. In the slip regime the friction force saturates at the Coulomb
 *   bound and this ratio would vanish, so this check also witnesses that the
 *   contact sticks.
 * - for the contact constraints enforced by elimination, the same stick
 *   behaviour is obtained with both estimates of the normal contact
 *   multipliers selected by the MultiplierEstimate parameter: Lagged, where
 *   the multipliers recovered from the previous internal solve are used, and
 *   NewtonStep, where they are recovered from the residual at each Newton
 *   step. Both estimates converge to the same fixed point, hence to the
 *   same interface slip.
 *
 * \note A comparison with an analytical displacement field is not possible:
 * the uniform shear stress which would transmit the tangential drive to the
 * foundation entails a shear traction on the free lateral boundaries, hence
 * the exact solution of this boundary value problem is not a uniform stress
 * state. The checks above are therefore relational.
 *
 * The cases enforced by Lagrange multipliers are sequential-only, as
 * constraints enforced by Lagrange multipliers are sequential-only; the
 * cases enforced by elimination also run in parallel computations, where
 * the per-node comparison is skipped, as in FractureSurfaceTest.
 * \author Thomas Helfer
 * \date   12/12/2026
 */

#include <cmath>
#include <cstdlib>
#include <optional>
#include <string>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  // normal compression imposed on the top boundary
  constexpr const auto g0 = mfem_mgis::real(0.01);
  // rising speed of the rigid foundation
  constexpr const auto v_f = mfem_mgis::real(0.03);
  // tangential drive imposed on the right boundary in the stick regime: the
  // interface shear stress remains below the Coulomb bound
  constexpr const auto delta_stick = mfem_mgis::real(0.002);
  // tangential drive imposed on the right boundary in the stick regime of
  // the FrictionForce friction resolution method: the tangential reaction
  // must remain below the Coulomb bound, hence it is one order of magnitude
  // below the drive of the Regularized stick regime, for which the
  // regularized slip remains small although the exact bound is violated
  constexpr const auto delta_stick_force = mfem_mgis::real(0.0005);
  // tangential drives imposed on the right boundary in the slip regime, well
  // above the stick limit
  constexpr const auto delta_slip_1 = mfem_mgis::real(0.05);
  constexpr const auto delta_slip_2 = mfem_mgis::real(0.1);
  // regularization parameter of the Regularized friction resolution method
  constexpr const auto eps = mfem_mgis::real(1e-3);
  // tangential contact stiffness of the elastic-plastic predictor of the
  // PrimalDualActiveSet friction resolution method: the tangential interface
  // is an elastic spring of this stiffness yielding at the Coulomb bound. It
  // is taken large so that the elastic slip at yield is small compared to the
  // interface slip, close to the rigid Coulomb limit; the friction force is
  // saturated at the bound during slip hence independent of it
  constexpr const auto tangential_stiffness = mfem_mgis::real(30.0);
  // number of time steps
  constexpr const auto nbsteps = mfem_mgis::size_type{5};
  // tolerance on the Lagrange multipliers associated with the contact
  constexpr const auto lambda_tolerance = mfem_mgis::real{-1e-10};
  // maximum admissible ratio between the interface slip of a frictional
  // resolution and the interface slip of the frictionless resolution: the
  // friction must reduce the interface slip drastically
  constexpr const auto slip_reduction_max = mfem_mgis::real(0.5);
  // maximum and minimum admissible ratios between the interface slips of the
  // two friction coefficients: the slip is inversely proportional to the
  // friction coefficient in the stick regime, hence the ratio is 2, up to the
  // perturbation of the stress state induced by the friction
  constexpr const auto slip_ratio_max = mfem_mgis::real(4.0);
  constexpr const auto slip_ratio_min = mfem_mgis::real(1.2);
  // admissible range of the ratio between the slip increment and the drive
  // increment in the slip regime: the friction force saturates at the Coulomb
  // bound, hence any increment of the drive is converted into slip and the
  // ratio is 1
  constexpr const auto slip_slope_max = mfem_mgis::real(1.3);
  constexpr const auto slip_slope_min = mfem_mgis::real(0.7);
  // maximum admissible relative difference between the interface slips of two
  // resolutions in which the stick is enforced by the tangential rows locking
  // the tangential displacement of the contacted nodes: the slip is then the
  // tangential displacement of the nodes when they enter the active set,
  // independently of the friction coefficient, of the enforcement strategy
  // and of the estimate of the normal contact multipliers
  constexpr const auto tie_slip_tolerance = mfem_mgis::real(1e-8);

  /*!
   * \brief diagnostics of a single resolution
   */
  struct CaseResults {
    //! \brief maximum absolute tangential displacement of the bottom boundary
    //! nodes away from the lateral boundaries, i.e. the interface slip; zero
    //! in parallel computations, where the dof numbering differs from the
    //! sequential one and the per-node comparison is skipped
    mfem_mgis::real slip_max = 0.0;
    //! \brief norm of the solution at the end of the time loop
    mfem_mgis::real u_norm = 0.0;
    //! \brief excess of the tangential reaction over the Coulomb bound
    //! mu*lambda_N, over the nodes carrying an exposed tangential row: it is
    //! negative or zero when the bound is satisfied at the solution
    mfem_mgis::real bound_excess = 0.0;
    //! \brief smallest recovered contact pressure
    mfem_mgis::real lambda_min = 0.0;
    //! \brief largest recovered contact pressure
    mfem_mgis::real lambda_max = 0.0;
    //! \brief number of exposed contact rows
    int n_active = 0;
    //! \brief number of candidate contact rows
    int n_candidates = 0;
  };

  /*!
   * \brief add the linear elastic material (lambda = mu = 1) to the problem
   * \param[in, out] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool addMaterial(mgis::Context& ctx,
                   mfem_mgis::NonLinearEvolutionProblem& problem,
                   const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    return true;
  }  // end of addMaterial

  /*!
   * \brief solve the block resting on the rising rigid foundation and sheared
   * by the imposed tangential displacement of the right boundary
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] delta: tangential drive imposed on the right boundary
   * \param[in] mu_f: friction coefficient; no friction is prescribed when
   * empty
   * \param[in] strategy: enforcement strategy of the multi-point constraints
   * \param[in] estimate: estimate of the normal contact multipliers read by
   * the MultiplierEstimate parameter of the elimination strategy; ignored
   * when the strategy is not Elimination
   * \param[in] method: the Method parameter of the Coulomb friction model,
   * the Regularized method by default
   * \param[in] lateral_tie: prescribe the tangential displacement on the
   * left boundary: the contact nodes shared with this boundary have their
   * tangential degree of freedom prescribed, which keeps the lagged friction
   * force of the slipping nodes in equilibrium
   * \param[in] tangential_multiplier: the TangentialMultiplier parameter of
   * the Coulomb friction model, empty when it is absent
   * \param[in] trapezoidal: ramp the tangential drive up to `delta` during
   * the first half of the time loop and down to zero during the second half:
   * the unloading phase reverses the slip of the contacting nodes, which
   * exercises the friction direction following the slip increment
   * \param[in] staged: ramp the tangential drive up to `delta` during the
   * first third of the time loop, down to zero during the second third, and
   * hold it at zero during the last third: the hold phase exercises the
   * re-stick of the slipping nodes, which must settle into a static
   * equilibrium instead of being fed the kinetic friction force
   * \return the diagnostics of the resolution, empty on failure
   */
  std::optional<CaseResults> run_case(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const mfem_mgis::real delta,
      const std::optional<mfem_mgis::real> mu_f,
      const std::string& strategy = "LagrangeMultipliers",
      const std::string& estimate = std::string{},
      const std::string& method = "Regularized",
      const bool lateral_tie = false,
      const std::string& tangential_multiplier = std::string{},
      const bool trapezoidal = false,
      const bool staged = false) {
    auto or_die = ctx.getFatalFailureHandler();
    // building the non linear problem
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx,
            mfem_mgis::Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", parameters.order},
                {"UnknownsSize", 2},
                {"NumberOfUniformRefinements", 0},  // faster for testing
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 mfem_mgis::Parameters{
                     {parameters.nonlinear_solver, mfem_mgis::Parameters{}}}},
                {"Parallel", bool(parameters.parallel)}}) |
        or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    const auto& fed = problem.getFiniteElementDiscretization();
    // multi-point constraints, all enforced by Lagrange multipliers:
    // - the normal displacement is imposed on the top boundary (attribute 4),
    //   whose normal points upward: a negative normal displacement compresses
    //   the block;
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{4}},
                              {"Strategy", strategy},
                              {"NormalDisplacement",
                               [staged](const mfem_mgis::real t) noexcept {
                                 if (staged) {
                                   // ramp the compression over the first two
                                   // thirds of the time loop and hold it
                                   // constant over the last third: the hold
                                   // phase is then a true hold, with a constant
                                   // normal force and hence a constant friction
                                   // bound, so that the slipping nodes which
                                   // have come to rest can re-stick; with a
                                   // ramping compression the Poisson drift of
                                   // the contacting nodes keeps their
                                   // tangential slip increment away from zero
                                   // and no node is ever detected at rest
                                   return -g0 *
                                          (t <= 2.0 / 3.0 ? t : 2.0 / 3.0);
                                 }
                                 return -g0 * t;
                               }}}) |
        or_die;
    // - the tangential drive is imposed on the right boundary (attribute 3),
    //   whose normal points outward, i.e. in the positive x direction
    problem.addBoundaryCondition(
        ctx, "ImposedNormalDisplacement",
        mfem_mgis::Parameters{
            {"Boundaries", mfem_mgis::list{3}},
            {"Strategy", strategy},
            {"NormalDisplacement",
             [delta, trapezoidal, staged](const mfem_mgis::real t) noexcept {
               if (staged) {
                 // ramp up to delta over the first third, ramp down to zero
                 // over the second third, hold at zero over the last third
                 if (t <= 1.0 / 3.0) {
                   return delta * (3.0 * t);
                 }
                 if (t <= 2.0 / 3.0) {
                   return delta * (2.0 - 3.0 * t);
                 }
                 return 0.0;
               }
               if (!trapezoidal) {
                 return delta * t;
               }
               // ramp up to delta during the first half of
               // the time loop, ramp down to zero during
               // the second half
               const auto half = 0.5;
               return t <= half ? delta * t / half
                                : delta * (1.0 - (t - half) / half);
             }}}) |
        or_die;
    if (lateral_tie) {
      // tangential constraint on the left boundary (attribute 1), whose
      // normal points outward, i.e. in the negative x direction
      problem.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          mfem_mgis::Parameters{
              {"Boundaries", mfem_mgis::list{1}},
              {"Strategy", strategy},
              {"NormalDisplacement",
               [](const mfem_mgis::real) noexcept { return 0.0; }}}) |
          or_die;
    }
    // - the bottom boundary (attribute 2) is in unilateral contact with a
    //   rigid foundation whose outer surface is f(x, y, t) = v_f t - y, i.e.
    //   a flat foundation rising with the speed v_f. The derivatives of f are
    //   df_dx = 0 and df_dy = -1
    mfem_mgis::Parameters contact_parameters{
        {"Boundaries", mfem_mgis::list{2}}};
    if (strategy == "LagrangeMultipliers" || estimate.empty()) {
      contact_parameters.replaceOrInsert("Strategy", strategy);
    } else {
      contact_parameters.replaceOrInsert(
          "Strategy",
          mfem_mgis::dict{{"Elimination",
                           mfem_mgis::dict{{"MultiplierEstimate", estimate}}}});
    }
    if (mu_f) {
      auto model =
          mfem_mgis::dict{{"Method", method}, {"FrictionCoefficient", *mu_f}};
      if (method == "Regularized") {
        model.replaceOrInsert("Regularization", eps);
      }
      if (method == "SemiSmoothNewton" && !tangential_multiplier.empty()) {
        model.replaceOrInsert("TangentialMultiplier", tangential_multiplier);
      }
      if (method == "PrimalDualActiveSet") {
        model.replaceOrInsert("TangentialStiffness", tangential_stiffness);
        model.replaceOrInsert("Regularization", eps);
      }
      contact_parameters.replaceOrInsert(
          "FrictionModel", mfem_mgis::dict{{"Coulomb", std::move(model)}});
    }
    auto contact =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, fed, contact_parameters) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        [](const mfem_mgis::real, const mfem_mgis::real y,
           const mfem_mgis::real t) noexcept { return v_f * t - y; },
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
    // mesh, used to evaluate the interface slip in sequential computations.
    // The finite element order shall be 1, so that each node carries one
    // degree of freedom per component. In parallel computations, the dof
    // numbering differs from the sequential one, hence the per-node
    // comparison is skipped, as in FractureSurfaceTest
    const bool sequential = parameters.parallel == 0;
    auto fed_copy = problem.getFiniteElementDiscretization();
    const auto* mesh = sequential ? &fed_copy.getMesh<false>() : nullptr;
    const auto nvs = sequential ? mesh->GetNV() : 0;
    if (parameters.order != 1) {
      mfem_mgis::getErrorStream()
          << "the test requires a finite element order of 1\n";
      return std::nullopt;
    }
    // time loop
    auto t = 0.0;
    const auto dt = 1.0 / nbsteps;
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm\n"
            << ctx.getErrorMessage() << "\n";
        return std::nullopt;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    CaseResults results;
    // the contact constraint has been added last, hence its multipliers are
    // the last entries of the vector. They are the contact pressures and must
    // be positive
    const auto n_active = contact_ptr->getConstraintMatrix().Height();
    results.n_active = n_active;
    results.n_candidates =
        contact_ptr->getCandidateConstraintMatrix()->Height();
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      return std::nullopt;
    }
    if (lambda.Size() < n_active) {
      mfem_mgis::getErrorStream()
          << "invalid number of Lagrange multipliers: " << lambda.Size()
          << " instead of at least " << n_active << "\n";
      return std::nullopt;
    }
    // pressure range over the normal rows only: the tangential rows carry
    // the friction traction, whose sign follows the slip
    const auto& normal_rows = contact_ptr->getExposedNormalRows();
    const auto base = lambda.Size() - n_active;
    results.lambda_min = lambda[base];
    results.lambda_max = lambda[base];
    for (std::size_t r = 0; r != normal_rows.size(); ++r) {
      if (normal_rows[r] < 0) {
        continue;
      }
      const auto k = base + normal_rows[r];
      results.lambda_min = std::min(results.lambda_min, lambda[k]);
      results.lambda_max = std::max(results.lambda_max, lambda[k]);
    }
    if (mu_f) {
      // excess of the tangential reaction over the Coulomb bound mu*lambda_N
      // on the nodes carrying an exposed tangential row
      const auto& tangent_rows = contact_ptr->getExposedTangentRows();
      for (std::size_t r = 0; r != normal_rows.size(); ++r) {
        const int nr = normal_rows[r];
        const int tr = tangent_rows[r];
        if (nr < 0 || tr < 0) {
          continue;
        }
        const auto excess =
            std::abs(lambda[base + tr]) - mu_f.value() * lambda[base + nr];
        results.bound_excess = std::max(results.bound_excess, excess);
      }
    }
    // interface slip: tangential displacement of the bottom boundary nodes
    // away from the lateral boundaries, whose tangential displacement is
    // driven by the constraint imposed on the right boundary. The true
    // degrees of freedom are numbered component by component, hence the
    // degree of freedom associated with the x component of node `node` is
    // `node`
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    if (sequential && u.Size() != 2 * nvs) {
      mfem_mgis::getErrorStream() << "invalid number of unknowns: " << u.Size()
                                  << " instead of " << 2 * nvs << "\n";
      return std::nullopt;
    }
    if (sequential) {
      for (mfem_mgis::size_type node = 0; node != nvs; ++node) {
        const auto* vertex = mesh->GetVertex(node);
        const auto x = vertex[0];
        const auto y = vertex[1];
        if (std::abs(y) > 1e-12 || x < 1e-12 || x > 1.0 - 1e-12) {
          continue;
        }
        results.slip_max = std::max(results.slip_max, std::abs(u[node]));
      }
    }
    auto u_copy = u;
    results.u_norm = u_copy.Norml2();
    return results;
  }  // end of run_case

  /*!
   * \brief check the contact diagnostics of a single resolution: the contact
   * must be fully active and the contact pressures must be positive
   * \param[in] r: diagnostics of the resolution
   * \param[in] case_name: name of the resolution, used in the error messages
   * \return true on success
   */
  bool check_contact_diagnostics(const CaseResults& r,
                                 const std::string& case_name) {
    auto success = true;
    // the exposed rows are at least the candidate rows: the tangential rows
    // locking the sticking nodes of the FrictionForce friction resolution
    // method are exposed in addition to the normal rows
    if (r.n_active < r.n_candidates || r.n_candidates == 0) {
      mfem_mgis::getErrorStream()
          << case_name << ": the contact should be fully active\n";
      success = false;
    }
    if (r.lambda_min < lambda_tolerance) {
      mfem_mgis::getErrorStream()
          << case_name << ": the contact pressure must be non negative "
          << "(lambda = " << r.lambda_min << ")\n";
      success = false;
    }
    if (r.lambda_max <= 1e-8) {
      mfem_mgis::getErrorStream()
          << case_name << ": the contact pressure must be positive (lambda = "
          << r.lambda_max << ")\n";
      success = false;
    }
    return success;
  }  // end of check_contact_diagnostics

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  const bool sequential = parameters.parallel == 0;
  // friction coefficients of the Coulomb model
  const auto mu_f_1 = mfem_mgis::real(0.5);
  const auto mu_f_2 = mfem_mgis::real(0.25);
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  std::optional<CaseResults> frictionless;
  if (sequential) {
    // frictionless reference resolution: the tangential displacement of the
    // bottom boundary is free
    frictionless = run_case(ctx, parameters, delta_stick, std::nullopt);
    if (!frictionless) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "frictionless: slip = " << frictionless->slip_max
          << ", pressure range: [" << frictionless->lambda_min << ", "
          << frictionless->lambda_max
          << "], active rows: " << frictionless->n_active
          << " (candidates: " << frictionless->n_candidates << ")\n";
      success =
          check_contact_diagnostics(*frictionless, "frictionless") && success;
    }
    // stick regime: two friction coefficients, the slip being inversely
    // proportional to the friction coefficient
    auto stick_1 = run_case(ctx, parameters, delta_stick, mu_f_1);
    auto stick_2 = run_case(ctx, parameters, delta_stick, mu_f_2);
    if (!stick_1 || !stick_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "mu_f = " << mu_f_1 << ": slip = " << stick_1->slip_max
          << ", pressure range: [" << stick_1->lambda_min << ", "
          << stick_1->lambda_max << "], active rows: " << stick_1->n_active
          << " (candidates: " << stick_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "mu_f = " << mu_f_2 << ": slip = " << stick_2->slip_max
          << ", pressure range: [" << stick_2->lambda_min << ", "
          << stick_2->lambda_max << "], active rows: " << stick_2->n_active
          << " (candidates: " << stick_2->n_candidates << ")\n";
      for (const auto& [name, r] : {std::pair{"mu_f = 0.5", *stick_1},
                                    std::pair{"mu_f = 0.25", *stick_2}}) {
        success = check_contact_diagnostics(r, name) && success;
        // stick: the friction must reduce the interface slip drastically with
        // respect to the frictionless resolution
        if (frictionless &&
            r.slip_max > slip_reduction_max * frictionless->slip_max) {
          mfem_mgis::getErrorStream()
              << name << ": the friction should reduce the interface slip: "
              << "slip = " << r.slip_max << " vs " << frictionless->slip_max
              << " (frictionless)\n";
          success = false;
        }
      }
      // the slip is inversely proportional to the friction coefficient
      if (stick_1->slip_max > 0.0) {
        const auto ratio = stick_2->slip_max / stick_1->slip_max;
        if (ratio < slip_ratio_min || ratio > slip_ratio_max) {
          mfem_mgis::getErrorStream()
              << "the interface slip should be inversely proportional to the "
              << "friction coefficient: ratio = " << ratio
              << " instead of ~2\n";
          success = false;
        }
      } else {
        mfem_mgis::getErrorStream()
            << "the interface slip vanishes, the ratio cannot be checked\n";
        success = false;
      }
    }
  }
  // elimination regime: the friction bound of the contact constraints
  // enforced by elimination is estimated from the multipliers recovered from
  // the residual: with the Lagged estimate, the multipliers recovered from
  // the previous internal solve are used and the active-set loop iterates
  // while they move; with the NewtonStep estimate, they are recovered at
  // each Newton step. Both estimates converge to the same fixed point, hence
  // the same interface slip, which is checked against a frictionless
  // reference resolution
  const auto estimate_lagged =
      std::string(mfem_mgis::multiplier_estimate_lagged);
  const auto estimate_newton_step =
      std::string(mfem_mgis::multiplier_estimate_newton_step);
  auto elim_frictionless =
      run_case(ctx, parameters, delta_stick, std::nullopt, "Elimination");
  auto elim_lagged = run_case(ctx, parameters, delta_stick, mu_f_1,
                              "Elimination", estimate_lagged);
  auto elim_newton_step = run_case(ctx, parameters, delta_stick, mu_f_1,
                                   "Elimination", estimate_newton_step);
  if (!elim_frictionless || !elim_lagged || !elim_newton_step) {
    success = false;
  } else {
    mfem_mgis::getOutputStream()
        << "Elimination, frictionless: slip = " << elim_frictionless->slip_max
        << ", pressure range: [" << elim_frictionless->lambda_min << ", "
        << elim_frictionless->lambda_max
        << "], active rows: " << elim_frictionless->n_active
        << " (candidates: " << elim_frictionless->n_candidates
        << "), ||u|| = " << elim_frictionless->u_norm << "\n";
    mfem_mgis::getOutputStream()
        << "Elimination, Lagged: slip = " << elim_lagged->slip_max
        << ", pressure range: [" << elim_lagged->lambda_min << ", "
        << elim_lagged->lambda_max
        << "], active rows: " << elim_lagged->n_active
        << " (candidates: " << elim_lagged->n_candidates
        << "), ||u|| = " << elim_lagged->u_norm << "\n";
    mfem_mgis::getOutputStream()
        << "Elimination, NewtonStep: slip = " << elim_newton_step->slip_max
        << ", pressure range: [" << elim_newton_step->lambda_min << ", "
        << elim_newton_step->lambda_max
        << "], active rows: " << elim_newton_step->n_active
        << " (candidates: " << elim_newton_step->n_candidates
        << "), ||u|| = " << elim_newton_step->u_norm << "\n";
    success = check_contact_diagnostics(*elim_frictionless,
                                        "Elimination, frictionless") &&
              success;
    success = check_contact_diagnostics(*elim_lagged, "Elimination, Lagged") &&
              success;
    success = check_contact_diagnostics(*elim_newton_step,
                                        "Elimination, NewtonStep") &&
              success;
    // stick: the friction must reduce the interface slip drastically with
    // respect to the frictionless resolution
    for (const auto& r : {*elim_lagged, *elim_newton_step}) {
      if (r.slip_max > slip_reduction_max * elim_frictionless->slip_max) {
        mfem_mgis::getErrorStream()
            << "Elimination: the friction should reduce the interface slip: "
            << "slip = " << r.slip_max << " vs " << elim_frictionless->slip_max
            << " (frictionless)\n";
        success = false;
      }
    }
    // both estimates converge to the same fixed point, hence to the same
    // interface slip
    const auto slip_diff =
        std::abs(elim_lagged->slip_max - elim_newton_step->slip_max);
    const auto slip_max =
        std::max(elim_lagged->slip_max, elim_newton_step->slip_max);
    if (slip_diff > 0.5 * slip_max) {
      mfem_mgis::getErrorStream()
          << "Elimination: the two estimates of the normal contact "
          << "multipliers should converge to the same interface slip: "
          << elim_lagged->slip_max << " (Lagged) vs "
          << elim_newton_step->slip_max << " (NewtonStep)\n";
      success = false;
    }
    // the agreement of the two estimates is also checked through the norm of
    // the solution, which does not rely on the dof numbering and is hence
    // available in parallel computations, where the per-node comparison is
    // skipped
    const auto norm_diff =
        std::abs(elim_lagged->u_norm - elim_newton_step->u_norm);
    const auto norm_ref =
        std::max(elim_lagged->u_norm, elim_newton_step->u_norm);
    if (norm_diff > 1e-6 * norm_ref) {
      mfem_mgis::getErrorStream()
          << "Elimination: the two estimates of the normal contact "
          << "multipliers should converge to the same solution: ||u|| = "
          << elim_lagged->u_norm << " (Lagged) vs " << elim_newton_step->u_norm
          << " (NewtonStep)\n";
      success = false;
    }
  }
  // FrictionForce regime: the stick is enforced by the tangential rows
  // locking the tangential displacement of the contacted nodes, hence the
  // interface slip is the tangential displacement of the nodes when they
  // enter the active set, independently of the friction coefficient, of the
  // enforcement strategy and of the estimate of the normal contact
  // multipliers; the slip is released when the Coulomb bound is violated and
  // the saturated friction force is applied as a lagged external load
  std::optional<CaseResults> ff_stick_1;
  std::optional<CaseResults> ff_stick_2;
  if (sequential) {
    ff_stick_1 =
        run_case(ctx, parameters, delta_stick_force, mu_f_1,
                 "LagrangeMultipliers", std::string{}, "FrictionForce", true);
    ff_stick_2 =
        run_case(ctx, parameters, delta_stick_force, mu_f_2,
                 "LagrangeMultipliers", std::string{}, "FrictionForce", true);
    if (!ff_stick_1 || !ff_stick_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "FrictionForce, mu_f = " << mu_f_1
          << ": slip = " << ff_stick_1->slip_max << ", pressure range: ["
          << ff_stick_1->lambda_min << ", " << ff_stick_1->lambda_max
          << "], active rows: " << ff_stick_1->n_active
          << " (candidates: " << ff_stick_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "FrictionForce, mu_f = " << mu_f_2
          << ": slip = " << ff_stick_2->slip_max << ", pressure range: ["
          << ff_stick_2->lambda_min << ", " << ff_stick_2->lambda_max
          << "], active rows: " << ff_stick_2->n_active
          << " (candidates: " << ff_stick_2->n_candidates << ")\n";
      for (const auto& [name, r] :
           {std::pair{"FrictionForce, mu_f = 0.5", *ff_stick_1},
            std::pair{"FrictionForce, mu_f = 0.25", *ff_stick_2}}) {
        success = check_contact_diagnostics(r, name) && success;
        if (r.bound_excess > 1e-10) {
          mfem_mgis::getErrorStream()
              << name << ": the Coulomb bound should be satisfied exactly at "
              << "the solution: excess = " << r.bound_excess << "\n";
          success = false;
        }
      }
      // the tangential rows lock the tangential displacement independently
      // of the friction coefficient: the interface slip is identical
      const auto tie_diff =
          std::abs(ff_stick_1->slip_max - ff_stick_2->slip_max);
      const auto tie_ref = std::max(ff_stick_1->slip_max, ff_stick_2->slip_max);
      if (tie_diff > tie_slip_tolerance * tie_ref) {
        mfem_mgis::getErrorStream()
            << "FrictionForce: the tangential rows should lock the "
            << "tangential displacement independently of the friction "
            << "coefficient: slip = " << ff_stick_1->slip_max
            << " (mu_f = 0.5) vs " << ff_stick_2->slip_max
            << " (mu_f = 0.25)\n";
        success = false;
      }
      // stick: the friction must reduce the interface slip drastically with
      // respect to the frictionless resolution
      if (frictionless) {
        for (const auto& r : {*ff_stick_1, *ff_stick_2}) {
          if (r.slip_max > slip_reduction_max * frictionless->slip_max) {
            mfem_mgis::getErrorStream()
                << "FrictionForce: the friction should reduce the interface "
                << "slip: slip = " << r.slip_max << " vs "
                << frictionless->slip_max << " (frictionless)\n";
            success = false;
          }
        }
      }
    }
  }
  auto ff_elim_lagged =
      run_case(ctx, parameters, delta_stick_force, mu_f_1, "Elimination",
               estimate_lagged, "FrictionForce", true);
  auto ff_elim_newton_step =
      run_case(ctx, parameters, delta_stick_force, mu_f_1, "Elimination",
               estimate_newton_step, "FrictionForce", true);
  if (!ff_elim_lagged || !ff_elim_newton_step) {
    success = false;
  } else {
    mfem_mgis::getOutputStream()
        << "FrictionForce, Elimination, Lagged: slip = "
        << ff_elim_lagged->slip_max << ", pressure range: ["
        << ff_elim_lagged->lambda_min << ", " << ff_elim_lagged->lambda_max
        << "], active rows: " << ff_elim_lagged->n_active
        << " (candidates: " << ff_elim_lagged->n_candidates
        << "), ||u|| = " << ff_elim_lagged->u_norm << "\n";
    mfem_mgis::getOutputStream()
        << "FrictionForce, Elimination, NewtonStep: slip = "
        << ff_elim_newton_step->slip_max << ", pressure range: ["
        << ff_elim_newton_step->lambda_min << ", "
        << ff_elim_newton_step->lambda_max
        << "], active rows: " << ff_elim_newton_step->n_active
        << " (candidates: " << ff_elim_newton_step->n_candidates
        << "), ||u|| = " << ff_elim_newton_step->u_norm << "\n";
    success = check_contact_diagnostics(*ff_elim_lagged,
                                        "FrictionForce, Elimination, Lagged") &&
              success;
    success =
        check_contact_diagnostics(*ff_elim_newton_step,
                                  "FrictionForce, Elimination, NewtonStep") &&
        success;
    // stick: the friction must reduce the interface slip drastically with
    // respect to the frictionless resolution
    if (elim_frictionless) {
      for (const auto& r : {*ff_elim_lagged, *ff_elim_newton_step}) {
        if (r.slip_max > slip_reduction_max * elim_frictionless->slip_max) {
          mfem_mgis::getErrorStream()
              << "FrictionForce, Elimination: the friction should reduce the "
              << "interface slip: slip = " << r.slip_max << " vs "
              << elim_frictionless->slip_max << " (frictionless)\n";
          success = false;
        }
      }
    }
    // both estimates converge to the same fixed point, hence to the same
    // interface slip
    const auto slip_diff =
        std::abs(ff_elim_lagged->slip_max - ff_elim_newton_step->slip_max);
    const auto slip_max =
        std::max(ff_elim_lagged->slip_max, ff_elim_newton_step->slip_max);
    if (slip_diff > tie_slip_tolerance * slip_max) {
      mfem_mgis::getErrorStream()
          << "FrictionForce, Elimination: the two estimates of the normal "
          << "contact multipliers should converge to the same interface slip: "
          << ff_elim_lagged->slip_max << " (Lagged) vs "
          << ff_elim_newton_step->slip_max << " (NewtonStep)\n";
      success = false;
    }
    // the agreement of the two estimates is also checked through the norm of
    // the solution, which does not rely on the dof numbering and is hence
    // available in parallel computations, where the per-node comparison is
    // skipped
    const auto norm_diff =
        std::abs(ff_elim_lagged->u_norm - ff_elim_newton_step->u_norm);
    const auto norm_ref =
        std::max(ff_elim_lagged->u_norm, ff_elim_newton_step->u_norm);
    if (norm_diff > 1e-6 * norm_ref) {
      mfem_mgis::getErrorStream()
          << "FrictionForce, Elimination: the two estimates of the normal "
          << "contact multipliers should converge to the same solution: "
          << "||u|| = " << ff_elim_lagged->u_norm << " (Lagged) vs "
          << ff_elim_newton_step->u_norm << " (NewtonStep)\n";
      success = false;
    }
    if (sequential && ff_stick_1) {
      // the tie is enforced identically by both strategies: the interface
      // slip is the same
      const auto tie_diff =
          std::abs(ff_elim_lagged->slip_max - ff_stick_1->slip_max);
      const auto tie_ref =
          std::max(ff_elim_lagged->slip_max, ff_stick_1->slip_max);
      if (tie_diff > tie_slip_tolerance * tie_ref) {
        mfem_mgis::getErrorStream()
            << "FrictionForce: the tie should be enforced identically by both "
            << "strategies: slip = " << ff_elim_lagged->slip_max
            << " (Elimination) vs " << ff_stick_1->slip_max
            << " (LagrangeMultipliers)\n";
        success = false;
      }
    }
  }
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  if (sequential) {
    // slip regime, FrictionForce: two tangential drives well above the stick
    // limit, for which the saturated friction force is applied as a lagged
    // external load: any increment of the drive is converted into slip
    auto ff_slip_1 =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "FrictionForce", true);
    auto ff_slip_2 =
        run_case(ctx, parameters, delta_slip_2, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "FrictionForce", true);
    if (!ff_slip_1 || !ff_slip_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "FrictionForce, slip regime, delta = " << delta_slip_1
          << ": slip = " << ff_slip_1->slip_max << ", pressure range: ["
          << ff_slip_1->lambda_min << ", " << ff_slip_1->lambda_max
          << "], active rows: " << ff_slip_1->n_active
          << " (candidates: " << ff_slip_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "FrictionForce, slip regime, delta = " << delta_slip_2
          << ": slip = " << ff_slip_2->slip_max << ", pressure range: ["
          << ff_slip_2->lambda_min << ", " << ff_slip_2->lambda_max
          << "], active rows: " << ff_slip_2->n_active
          << " (candidates: " << ff_slip_2->n_candidates << ")\n";
      success = check_contact_diagnostics(
                    *ff_slip_1, "FrictionForce, slip regime, delta = 0.05") &&
                success;
      success = check_contact_diagnostics(
                    *ff_slip_2, "FrictionForce, slip regime, delta = 0.1") &&
                success;
      // the block slides in the direction of the drive and lags behind it
      for (const auto& [delta, r] : {std::pair{delta_slip_1, *ff_slip_1},
                                     std::pair{delta_slip_2, *ff_slip_2}}) {
        if (!(r.slip_max > 0.0) || r.slip_max >= delta) {
          mfem_mgis::getErrorStream()
              << "FrictionForce: the block should slide in the direction of "
              << "the drive and lag behind it: slip = " << r.slip_max
              << " for delta = " << delta << "\n";
          success = false;
        }
      }
      // saturation signature: the friction force being saturated at the
      // Coulomb bound, any increment of the drive is converted into slip
      const auto slope = (ff_slip_2->slip_max - ff_slip_1->slip_max) /
                         (delta_slip_2 - delta_slip_1);
      if (slope < slip_slope_min || slope > slip_slope_max) {
        mfem_mgis::getErrorStream()
            << "FrictionForce: the friction force should saturate at the "
            << "Coulomb bound: the slip increment to drive increment ratio = "
            << slope << " instead of ~1\n";
        success = false;
      }
    }
  }
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  if (sequential) {
    // FixedMultiplier regime: the stick is enforced by the tangential rows
    // locking the tangential displacement, as for the FrictionForce method,
    // and the slip prescribes the saturated traction through the multiplier
    // of the tangential rows, which is added to the equilibrium through the
    // term M^T lambda of the coupled system
    auto fm_stick_1 =
        run_case(ctx, parameters, delta_stick_force, mu_f_1,
                 "LagrangeMultipliers", std::string{}, "FixedMultiplier", true);
    auto fm_stick_2 =
        run_case(ctx, parameters, delta_stick_force, mu_f_2,
                 "LagrangeMultipliers", std::string{}, "FixedMultiplier", true);
    if (!fm_stick_1 || !fm_stick_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "FixedMultiplier, mu_f = " << mu_f_1
          << ": slip = " << fm_stick_1->slip_max << ", pressure range: ["
          << fm_stick_1->lambda_min << ", " << fm_stick_1->lambda_max
          << "], active rows: " << fm_stick_1->n_active
          << " (candidates: " << fm_stick_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "FixedMultiplier, mu_f = " << mu_f_2
          << ": slip = " << fm_stick_2->slip_max << ", pressure range: ["
          << fm_stick_2->lambda_min << ", " << fm_stick_2->lambda_max
          << "], active rows: " << fm_stick_2->n_active
          << " (candidates: " << fm_stick_2->n_candidates << ")\n";
      for (const auto& [name, r] :
           {std::pair{"FixedMultiplier, mu_f = 0.5", *fm_stick_1},
            std::pair{"FixedMultiplier, mu_f = 0.25", *fm_stick_2}}) {
        success = check_contact_diagnostics(r, name) && success;
        if (r.bound_excess > 1e-10) {
          mfem_mgis::getErrorStream()
              << name << ": the Coulomb bound should be satisfied exactly at "
              << "the solution: excess = " << r.bound_excess << "\n";
          success = false;
        }
      }
      // the tangential rows lock the tangential displacement independently
      // of the friction coefficient: the interface slip is identical
      const auto tie_diff =
          std::abs(fm_stick_1->slip_max - fm_stick_2->slip_max);
      const auto tie_ref = std::max(fm_stick_1->slip_max, fm_stick_2->slip_max);
      if (tie_diff > tie_slip_tolerance * tie_ref) {
        mfem_mgis::getErrorStream()
            << "FixedMultiplier: the tangential rows should lock the "
            << "tangential displacement independently of the friction "
            << "coefficient: slip = " << fm_stick_1->slip_max
            << " (mu_f = 0.5) vs " << fm_stick_2->slip_max
            << " (mu_f = 0.25)\n";
        success = false;
      }
      // stick: the friction must reduce the interface slip drastically with
      // respect to the frictionless resolution
      if (frictionless) {
        for (const auto& r : {*fm_stick_1, *fm_stick_2}) {
          if (r.slip_max > slip_reduction_max * frictionless->slip_max) {
            mfem_mgis::getErrorStream()
                << "FixedMultiplier: the friction should reduce the "
                << "interface slip: slip = " << r.slip_max << " vs "
                << frictionless->slip_max << " (frictionless)\n";
            success = false;
          }
        }
      }
    }
    auto fm_slip_1 =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "FixedMultiplier", true);
    auto fm_slip_2 =
        run_case(ctx, parameters, delta_slip_2, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "FixedMultiplier", true);
    if (!fm_slip_1 || !fm_slip_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "FixedMultiplier, slip regime, delta = " << delta_slip_1
          << ": slip = " << fm_slip_1->slip_max << ", pressure range: ["
          << fm_slip_1->lambda_min << ", " << fm_slip_1->lambda_max
          << "], active rows: " << fm_slip_1->n_active
          << " (candidates: " << fm_slip_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "FixedMultiplier, slip regime, delta = " << delta_slip_2
          << ": slip = " << fm_slip_2->slip_max << ", pressure range: ["
          << fm_slip_2->lambda_min << ", " << fm_slip_2->lambda_max
          << "], active rows: " << fm_slip_2->n_active
          << " (candidates: " << fm_slip_2->n_candidates << ")\n";
      success = check_contact_diagnostics(*fm_slip_1,
                                          "FixedMultiplier, slip regime, "
                                          "delta = 0.05") &&
                success;
      success = check_contact_diagnostics(*fm_slip_2,
                                          "FixedMultiplier, slip regime, "
                                          "delta = 0.1") &&
                success;
      // the block slides in the direction of the drive and lags behind it
      for (const auto& [delta, r] : {std::pair{delta_slip_1, *fm_slip_1},
                                     std::pair{delta_slip_2, *fm_slip_2}}) {
        if (!(r.slip_max > 0.0) || r.slip_max >= delta) {
          mfem_mgis::getErrorStream()
              << "FixedMultiplier: the block should slide in the direction "
              << "of the drive and lag behind it: slip = " << r.slip_max
              << " for delta = " << delta << "\n";
          success = false;
        }
      }
      // saturation signature: the friction force being saturated at the
      // Coulomb bound, any increment of the drive is converted into slip
      const auto slope = (fm_slip_2->slip_max - fm_slip_1->slip_max) /
                         (delta_slip_2 - delta_slip_1);
      if (slope < slip_slope_min || slope > slip_slope_max) {
        mfem_mgis::getErrorStream()
            << "FixedMultiplier: the friction force should saturate at the "
            << "Coulomb bound: the slip increment to drive increment ratio = "
            << slope << " instead of ~1\n";
        success = false;
      }
    }
  }
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  if (sequential) {
    // SemiSmoothNewton regime: the friction law is resolved exactly by
    // eliminating the tangential multipliers of the slipping nodes from the
    // equilibrium: the saturated friction load, the friction bound times the
    // slip direction, is applied as an external load coupled with the normal
    // multiplier in the coupled system, while the sticking nodes keep their
    // tangential rows locking their tangential displacement. In the stick
    // regime the Coulomb bound is satisfied exactly at the solution and the
    // interface slip vanishes; in the slip regime the saturated traction is
    // carried by the normal multiplier and any increment of the drive is
    // converted into slip
    auto ssn_stick_1 = run_case(ctx, parameters, delta_stick_force, mu_f_1,
                                "LagrangeMultipliers", std::string{},
                                "SemiSmoothNewton", true);
    auto ssn_stick_2 = run_case(ctx, parameters, delta_stick_force, mu_f_2,
                                "LagrangeMultipliers", std::string{},
                                "SemiSmoothNewton", true);
    if (!ssn_stick_1 || !ssn_stick_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, mu_f = " << mu_f_1
          << ": slip = " << ssn_stick_1->slip_max << ", pressure range: ["
          << ssn_stick_1->lambda_min << ", " << ssn_stick_1->lambda_max
          << "], active rows: " << ssn_stick_1->n_active
          << " (candidates: " << ssn_stick_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, mu_f = " << mu_f_2
          << ": slip = " << ssn_stick_2->slip_max << ", pressure range: ["
          << ssn_stick_2->lambda_min << ", " << ssn_stick_2->lambda_max
          << "], active rows: " << ssn_stick_2->n_active
          << " (candidates: " << ssn_stick_2->n_candidates << ")\n";
      for (const auto& [name, r] :
           {std::pair{"SemiSmoothNewton, mu_f = 0.5", *ssn_stick_1},
            std::pair{"SemiSmoothNewton, mu_f = 0.25", *ssn_stick_2}}) {
        success = check_contact_diagnostics(r, name) && success;
        if (r.bound_excess > 1e-10) {
          mfem_mgis::getErrorStream()
              << name << ": the Coulomb bound should be satisfied exactly at "
              << "the solution: excess = " << r.bound_excess << "\n";
          success = false;
        }
        // the interface slip should remain at the stick-lock level: the
        // nodes lock their tangential displacement, hence the measured slip
        // is the lock offset captured when the nodes enter the active set,
        // far below the slip of the slip regime
        if (r.slip_max > delta_slip_1 * 0.1) {
          mfem_mgis::getErrorStream()
              << name << ": the interface should stick: slip = " << r.slip_max
              << "\n";
          success = false;
        }
      }
    }
    auto ssn_slip_1 =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "SemiSmoothNewton", true);
    auto ssn_slip_2 =
        run_case(ctx, parameters, delta_slip_2, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "SemiSmoothNewton", true);
    if (!ssn_slip_1 || !ssn_slip_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, slip regime, delta = " << delta_slip_1
          << ": slip = " << ssn_slip_1->slip_max << ", pressure range: ["
          << ssn_slip_1->lambda_min << ", " << ssn_slip_1->lambda_max
          << "], active rows: " << ssn_slip_1->n_active
          << " (candidates: " << ssn_slip_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, slip regime, delta = " << delta_slip_2
          << ": slip = " << ssn_slip_2->slip_max << ", pressure range: ["
          << ssn_slip_2->lambda_min << ", " << ssn_slip_2->lambda_max
          << "], active rows: " << ssn_slip_2->n_active
          << " (candidates: " << ssn_slip_2->n_candidates << ")\n";
      success = check_contact_diagnostics(*ssn_slip_1,
                                          "SemiSmoothNewton, slip regime, "
                                          "delta = 0.05") &&
                success;
      success = check_contact_diagnostics(*ssn_slip_2,
                                          "SemiSmoothNewton, slip regime, "
                                          "delta = 0.1") &&
                success;
      for (const auto& [delta, r] : {std::pair{delta_slip_1, *ssn_slip_1},
                                     std::pair{delta_slip_2, *ssn_slip_2}}) {
        if (!(r.slip_max > 0.0) || r.slip_max >= delta) {
          mfem_mgis::getErrorStream()
              << "SemiSmoothNewton: the block should slide in the direction "
              << "of the drive and lag behind it: slip = " << r.slip_max
              << " for delta = " << delta << "\n";
          success = false;
        }
      }
      const auto slope = (ssn_slip_2->slip_max - ssn_slip_1->slip_max) /
                         (delta_slip_2 - delta_slip_1);
      if (slope < slip_slope_min || slope > slip_slope_max) {
        mfem_mgis::getErrorStream()
            << "SemiSmoothNewton: the friction force should saturate at the "
            << "Coulomb bound: the slip increment to drive increment ratio = "
            << slope << " instead of ~1\n";
        success = false;
      }
    }
    // PrimalDualActiveSet method: the friction state is resolved in two
    // phases. The elastic-plastic predictor runs first, the tangential
    // interface being an elastic spring of the tangential stiffness yielding
    // at the Coulomb bound, the friction force being the smooth cone of the
    // elastic slip scaled by the bound; once the predictor has converged,
    // the primal-dual active-set refinement takes over: the sticking nodes
    // lock their tangential displacement through their tangential rows and
    // the slipping nodes carry the saturated friction load eliminated from
    // the equilibrium, as for the SemiSmoothNewton method with the
    // Eliminated treatment. In the slip regime the friction force is
    // saturated at the bound, so the slip matches the saturated-Coulomb
    // behaviour
    auto pdas_slip_1 =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "PrimalDualActiveSet", true);
    if (!pdas_slip_1) {
      mfem_mgis::getErrorStream()
          << "PrimalDualActiveSet: the resolution should converge\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "PrimalDualActiveSet, slip regime, delta = " << delta_slip_1
          << ": slip = " << pdas_slip_1->slip_max << ", pressure range: ["
          << pdas_slip_1->lambda_min << ", " << pdas_slip_1->lambda_max
          << "], active rows: " << pdas_slip_1->n_active
          << " (candidates: " << pdas_slip_1->n_candidates << ")\n";
      if (!(pdas_slip_1->slip_max > 0.0) ||
          pdas_slip_1->slip_max >= delta_slip_1) {
        mfem_mgis::getErrorStream()
            << "PrimalDualActiveSet: the block should slide in the direction "
            << "of the drive and lag behind it: slip = "
            << pdas_slip_1->slip_max << "\n";
        success = false;
      }
    }
    // PrimalDualActiveSet method in the stick regime: the elastic slip of
    // the predictor stays within the Coulomb bound, no plastic flow occurs,
    // and the refinement locks the contacted nodes through their tangential
    // rows: the Coulomb bound is satisfied exactly at the solution and the
    // interface slip remains at the stick-lock level, as for the
    // SemiSmoothNewton method
    auto pdas_stick = run_case(ctx, parameters, delta_stick_force, mu_f_1,
                               "LagrangeMultipliers", std::string{},
                               "PrimalDualActiveSet", true);
    if (!pdas_stick) {
      mfem_mgis::getErrorStream()
          << "PrimalDualActiveSet, stick regime: the resolution should "
          << "converge\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "PrimalDualActiveSet, mu_f = " << mu_f_1
          << ": slip = " << pdas_stick->slip_max << ", pressure range: ["
          << pdas_stick->lambda_min << ", " << pdas_stick->lambda_max
          << "], active rows: " << pdas_stick->n_active
          << " (candidates: " << pdas_stick->n_candidates << ")\n";
      success = check_contact_diagnostics(*pdas_stick, "PrimalDualActiveSet") &&
                success;
      if (pdas_stick->bound_excess > 1e-10) {
        mfem_mgis::getErrorStream()
            << "PrimalDualActiveSet: the Coulomb bound should be satisfied "
            << "exactly at the solution: excess = " << pdas_stick->bound_excess
            << "\n";
        success = false;
      }
      // the interface slip should remain at the stick-lock level: the nodes
      // lock their tangential displacement, hence the measured slip is the
      // lock offset captured when the nodes enter the stick state, far below
      // the slip of the slip regime
      if (pdas_stick->slip_max > delta_slip_1 * 0.1) {
        mfem_mgis::getErrorStream()
            << "PrimalDualActiveSet: the interface should stick: slip = "
            << pdas_stick->slip_max << "\n";
        success = false;
      }
    }
  }
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  if (sequential) {
    // SemiSmoothNewton regime with the Prescribed treatment of the
    // tangential multipliers: the slipping nodes keep their tangential rows,
    // whose multipliers are prescribed through Dirichlet rows on the
    // multiplier increments, and the prescribed values are refreshed from
    // the current normal multipliers at each Newton iteration, so that the
    // lag on the friction bound vanishes at convergence. The checks are the
    // ones of the Eliminated treatment
    auto ssn2_stick_1 = run_case(ctx, parameters, delta_stick_force, mu_f_1,
                                 "LagrangeMultipliers", std::string{},
                                 "SemiSmoothNewton", true, "Prescribed");
    auto ssn2_stick_2 = run_case(ctx, parameters, delta_stick_force, mu_f_2,
                                 "LagrangeMultipliers", std::string{},
                                 "SemiSmoothNewton", true, "Prescribed");
    if (!ssn2_stick_1 || !ssn2_stick_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, Prescribed, mu_f = " << mu_f_1
          << ": slip = " << ssn2_stick_1->slip_max << ", pressure range: ["
          << ssn2_stick_1->lambda_min << ", " << ssn2_stick_1->lambda_max
          << "], active rows: " << ssn2_stick_1->n_active
          << " (candidates: " << ssn2_stick_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, Prescribed, mu_f = " << mu_f_2
          << ": slip = " << ssn2_stick_2->slip_max << ", pressure range: ["
          << ssn2_stick_2->lambda_min << ", " << ssn2_stick_2->lambda_max
          << "], active rows: " << ssn2_stick_2->n_active
          << " (candidates: " << ssn2_stick_2->n_candidates << ")\n";
      for (const auto& [name, r] :
           {std::pair{"SemiSmoothNewton, Prescribed, mu_f = 0.5",
                      *ssn2_stick_1},
            std::pair{"SemiSmoothNewton, Prescribed, mu_f = 0.25",
                      *ssn2_stick_2}}) {
        success = check_contact_diagnostics(r, name) && success;
        if (r.bound_excess > 1e-10) {
          mfem_mgis::getErrorStream()
              << name << ": the Coulomb bound should be satisfied exactly at "
              << "the solution: excess = " << r.bound_excess << "\n";
          success = false;
        }
        if (r.slip_max > delta_slip_1 * 0.1) {
          mfem_mgis::getErrorStream()
              << name << ": the interface should stick: slip = " << r.slip_max
              << "\n";
          success = false;
        }
      }
    }
    auto ssn2_slip_1 =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "SemiSmoothNewton", true, "Prescribed");
    auto ssn2_slip_2 =
        run_case(ctx, parameters, delta_slip_2, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "SemiSmoothNewton", true, "Prescribed");
    if (!ssn2_slip_1 || !ssn2_slip_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, Prescribed, slip regime, delta = "
          << delta_slip_1 << ": slip = " << ssn2_slip_1->slip_max
          << ", pressure range: [" << ssn2_slip_1->lambda_min << ", "
          << ssn2_slip_1->lambda_max
          << "], active rows: " << ssn2_slip_1->n_active
          << " (candidates: " << ssn2_slip_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, Prescribed, slip regime, delta = "
          << delta_slip_2 << ": slip = " << ssn2_slip_2->slip_max
          << ", pressure range: [" << ssn2_slip_2->lambda_min << ", "
          << ssn2_slip_2->lambda_max
          << "], active rows: " << ssn2_slip_2->n_active
          << " (candidates: " << ssn2_slip_2->n_candidates << ")\n";
      success = check_contact_diagnostics(*ssn2_slip_1,
                                          "SemiSmoothNewton, Prescribed, slip "
                                          "regime, delta = 0.05") &&
                success;
      success = check_contact_diagnostics(*ssn2_slip_2,
                                          "SemiSmoothNewton, Prescribed, slip "
                                          "regime, delta = 0.1") &&
                success;
      for (const auto& [delta, r] : {std::pair{delta_slip_1, *ssn2_slip_1},
                                     std::pair{delta_slip_2, *ssn2_slip_2}}) {
        if (!(r.slip_max > 0.0) || r.slip_max >= delta) {
          mfem_mgis::getErrorStream()
              << "SemiSmoothNewton, Prescribed: the block should slide in the "
              << "direction of the drive and lag behind it: slip = "
              << r.slip_max << " for delta = " << delta << "\n";
          success = false;
        }
      }
      const auto slope = (ssn2_slip_2->slip_max - ssn2_slip_1->slip_max) /
                         (delta_slip_2 - delta_slip_1);
      if (slope < slip_slope_min || slope > slip_slope_max) {
        mfem_mgis::getErrorStream()
            << "SemiSmoothNewton, Prescribed: the friction force should "
            << "saturate at the Coulomb bound: the slip increment to drive "
            << "increment ratio = " << slope << " instead of ~1\n";
        success = false;
      }
    }
  }
  // sequential-only: the per-node slip comparison is sequential-only
  if (sequential) {
    // SemiSmoothNewton with the Eliminated treatment and the Elimination
    // strategy: the saturated friction load is applied as an external load
    // and the normal force supporting it is recovered from the Lagged
    // multiplier estimate, as for all the friction resolution methods
    // enforced by elimination: the Coulomb bound is then estimated across
    // the internal solves, hence the exact bound satisfaction of the
    // LagrangeMultipliers route does not apply here
    auto ssn_elim_stick =
        run_case(ctx, parameters, delta_stick_force, mu_f_1, "Elimination",
                 estimate_lagged, "SemiSmoothNewton", true);
    auto ssn_elim_slip =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "Elimination",
                 estimate_lagged, "SemiSmoothNewton", true);
    if (!ssn_elim_stick || !ssn_elim_slip) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, Elimination, stick: slip = "
          << ssn_elim_stick->slip_max << ", pressure range: ["
          << ssn_elim_stick->lambda_min << ", " << ssn_elim_stick->lambda_max
          << "], active rows: " << ssn_elim_stick->n_active
          << " (candidates: " << ssn_elim_stick->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "SemiSmoothNewton, Elimination, slip, delta = " << delta_slip_1
          << ": slip = " << ssn_elim_slip->slip_max << ", pressure range: ["
          << ssn_elim_slip->lambda_min << ", " << ssn_elim_slip->lambda_max
          << "], active rows: " << ssn_elim_slip->n_active
          << " (candidates: " << ssn_elim_slip->n_candidates << ")\n";
      success = check_contact_diagnostics(*ssn_elim_stick,
                                          "SemiSmoothNewton, Elimination, "
                                          "stick") &&
                success;
      success = check_contact_diagnostics(*ssn_elim_slip,
                                          "SemiSmoothNewton, Elimination, "
                                          "slip") &&
                success;
      if (ssn_elim_stick->slip_max > delta_slip_1 * 0.1) {
        mfem_mgis::getErrorStream()
            << "SemiSmoothNewton, Elimination: the interface should stick: "
            << "slip = " << ssn_elim_stick->slip_max << "\n";
        success = false;
      }
      const auto& r = *ssn_elim_slip;
      if (!(r.slip_max > 0.0) || r.slip_max >= delta_slip_1) {
        mfem_mgis::getErrorStream()
            << "SemiSmoothNewton, Elimination: the block should slide in the "
            << "direction of the drive and lag behind it: slip = " << r.slip_max
            << " for delta = " << delta_slip_1 << "\n";
        success = false;
      }
    }
  }
  // sequential-only: the per-node slip comparison is sequential-only
  if (sequential) {
    // unloading: the tangential drive is ramped up to the slip-regime drive
    // and then ramped down to zero, which reverses the slip of the contacting
    // nodes. The friction direction follows the slip increment, so the
    // saturated kinetic friction keeps opposing the current motion of the
    // nodes instead of pushing them along it, as the accumulated slip
    // direction would: the resolution must converge through the unloading
    // phase, where it failed with the accumulated slip direction
    auto unloading =
        run_case(ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
                 std::string{}, "SemiSmoothNewton", true, std::string{}, true);
    if (!unloading) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "unloading: slip = " << unloading->slip_max << ", pressure "
          << "range: [" << unloading->lambda_min << ", "
          << unloading->lambda_max << "], active rows: " << unloading->n_active
          << " (candidates: " << unloading->n_candidates << ")\n";
      success = check_contact_diagnostics(*unloading, "unloading") && success;
      const auto& r = *unloading;
      if (!(r.slip_max >= 0.0) || r.slip_max >= delta_slip_1) {
        mfem_mgis::getErrorStream()
            << "unloading: the interface slip should remain bounded by the "
            << "peak drive: slip = " << r.slip_max << "\n";
        success = false;
      }
    }
  }
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  if (sequential) {
    // staged hold scenario: load past yield, unload to zero, hold at zero.
    // The hold phase is where a slipping node that has come to rest must
    // stick again: under pure ratcheting it keeps being fed the kinetic
    // friction force, which makes the answer depend on the number of time
    // steps — a rate-independence violation, since Coulomb friction is
    // rate-independent. The compression is staged as well (constant over the
    // hold third), so that the hold is a true hold with a constant normal
    // force: with a ramping compression the Poisson drift of the contacting
    // nodes keeps their tangential slip increment away from zero and no node
    // is ever detected at rest. The elastic predictor trial resolving the
    // re-stick (issue #551) probes only the slipping nodes which have come to
    // rest and re-sticks those whose tie reaction remains within the friction
    // bound: the step dependence drops from ~2% (pure ratcheting) to ~1.5%,
    // concentrated in the re-stick of the nodes whose tie reaction sits at
    // the friction bound. An increment-based rest criterion is inherently
    // step-scale-dependent, since the slip increments scale with the inverse
    // of the number of time steps: resolving the marginal re-stick decisions
    // consistently, by a primal-dual active-set iteration on the friction
    // active set, is the remaining work of issue #551. This case documents
    // the scenario and checks that it resolves with a bounded slip
    auto staged_ssn = run_case(
        ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
        std::string{}, "SemiSmoothNewton", true, std::string{}, false, true);
    if (!staged_ssn) {
      mfem_mgis::getErrorStream()
          << "staged hold: the resolution should converge\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "staged hold, SemiSmoothNewton: slip = " << staged_ssn->slip_max
          << ", pressure range: [" << staged_ssn->lambda_min << ", "
          << staged_ssn->lambda_max
          << "], active rows: " << staged_ssn->n_active
          << " (candidates: " << staged_ssn->n_candidates
          << "), ||u|| = " << staged_ssn->u_norm << "\n";
      if (!(staged_ssn->slip_max >= 0.0) ||
          staged_ssn->slip_max >= delta_slip_1) {
        mfem_mgis::getErrorStream()
            << "staged hold: the interface slip should remain bounded by the "
            << "peak drive: slip = " << staged_ssn->slip_max << "\n";
        success = false;
      }
    }
    // PrimalDualActiveSet method on the staged hold scenario: the
    // elastic-plastic predictor runs at the first time step only, then the
    // primal-dual active-set refinement resolves the friction active set
    // (the resolution phase persists across the time steps, so the predictor
    // does not run during the hold). During the hold the at-rest slipping
    // nodes are probed within the active-set loop: a node whose tie reaction
    // falls within the Coulomb bound sticks again, locked at its settled
    // position, which repairs the nodes which slipped during the coarse
    // transients. The answer is rate-consistent in the refinement sense: it
    // converges to the rate-independent static limit, the interface slip
    // being stable within 0.15% between 40 and 80 time steps (slip ~ 0.0097,
    // against the predictor's drift toward zero and the kinetic state of the
    // other methods). The residual coarse-step error (about 12% at 5 time
    // steps) lives in the creep and settle dynamics of the contacting nodes
    // and is invariant with respect to the re-stick criterion: strict
    // agreement across the time step counts would require resolving the
    // friction state by a full complementarity solver, see requests.md and
    // issue #551. The single-run check is necessarily loose: the slip must
    // remain bounded by the peak drive
    auto staged_pdas = run_case(
        ctx, parameters, delta_slip_1, mu_f_1, "LagrangeMultipliers",
        std::string{}, "PrimalDualActiveSet", true, std::string{}, false, true);
    if (!staged_pdas) {
      mfem_mgis::getErrorStream()
          << "staged hold, PrimalDualActiveSet: the resolution should "
          << "converge\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "staged hold, PrimalDualActiveSet: slip = "
          << staged_pdas->slip_max << ", pressure range: ["
          << staged_pdas->lambda_min << ", " << staged_pdas->lambda_max
          << "], active rows: " << staged_pdas->n_active
          << " (candidates: " << staged_pdas->n_candidates
          << "), ||u|| = " << staged_pdas->u_norm << "\n";
      if (!(staged_pdas->slip_max >= 0.0) ||
          staged_pdas->slip_max >= delta_slip_1) {
        mfem_mgis::getErrorStream()
            << "staged hold, PrimalDualActiveSet: the interface slip should "
            << "remain bounded by the peak drive: slip = "
            << staged_pdas->slip_max << "\n";
        success = false;
      }
    }
  }
  // sequential-only: constraints enforced by Lagrange
  // multipliers are sequential-only
  if (sequential) {
    // slip regime: two tangential drives well above the stick limit, for which
    // the friction force saturates at the Coulomb bound: any increment of the
    // drive is converted into slip
    auto slip_1 = run_case(ctx, parameters, delta_slip_1, mu_f_1);
    auto slip_2 = run_case(ctx, parameters, delta_slip_2, mu_f_1);
    if (!slip_1 || !slip_2) {
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "slip regime, delta = " << delta_slip_1
          << ": slip = " << slip_1->slip_max << ", pressure range: ["
          << slip_1->lambda_min << ", " << slip_1->lambda_max
          << "], active rows: " << slip_1->n_active
          << " (candidates: " << slip_1->n_candidates << ")\n";
      mfem_mgis::getOutputStream()
          << "slip regime, delta = " << delta_slip_2
          << ": slip = " << slip_2->slip_max << ", pressure range: ["
          << slip_2->lambda_min << ", " << slip_2->lambda_max
          << "], active rows: " << slip_2->n_active
          << " (candidates: " << slip_2->n_candidates << ")\n";
      success =
          check_contact_diagnostics(*slip_1, "slip regime, delta = 0.05") &&
          success;
      success =
          check_contact_diagnostics(*slip_2, "slip regime, delta = 0.1") &&
          success;
      // the block slides in the direction of the drive and lags behind it
      for (const auto& [delta, r] : {std::pair{delta_slip_1, *slip_1},
                                     std::pair{delta_slip_2, *slip_2}}) {
        if (!(r.slip_max > 0.0) || r.slip_max >= delta) {
          mfem_mgis::getErrorStream()
              << "the block should slide in the direction of the drive and lag "
              << "behind it: slip = " << r.slip_max << " for delta = " << delta
              << "\n";
          success = false;
        }
      }
      // saturation signature: the friction force being saturated at the Coulomb
      // bound, any increment of the drive is converted into slip
      const auto slope =
          (slip_2->slip_max - slip_1->slip_max) / (delta_slip_2 - delta_slip_1);
      if (slope < slip_slope_min || slope > slip_slope_max) {
        mfem_mgis::getErrorStream()
            << "the friction force should saturate at the Coulomb bound: the "
            << "slip increment to drive increment ratio = " << slope
            << " instead of ~1\n";
        success = false;
      }
    }
  }
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main
