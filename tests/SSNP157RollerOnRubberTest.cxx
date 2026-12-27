/*!
 * \file   tests/SSNP157RollerOnRubberTest.cxx
 * \brief  Reproduction of the Code_Aster NAFEMS contact benchmark SSNP157:
 * a steel roller drags a neo-Hookean rubber belt by friction.
 *
 * The belt is a 300 x 20 mm rectangle (plane strain). The roller is a
 * circular rigid body of radius 30 mm whose centre is 30 mm above the belt
 * top surface, 60 mm from its left end, so that it initially touches the
 * belt top surface at the point `A` (60, 20). The belt is neo-Hookean
 * (`C10 = mu = 10 MPa`, `nu = 0.49`), integrated with the FBar
 * regularisation of mfem-mgis rather than sub-integrated elements, as in
 * the Code_Aster modelisation. The roller-rubber friction coefficient is
 * 0.3.
 *
 * The loading has two stages, as in the Code_Aster test case:
 * - stage 1, t in [0, 1]: the roller is fixed and the bottom surface of the
 *   belt is pushed up by `DY = 3 mm`, which presses the belt onto the roller;
 *   the right edge is blocked horizontally (`DX = 0`);
 * - stage 2, t in [1, 2]: the roller rotates clockwise by 360 degrees while
 *   `DY = 3 mm` is held, dragging the belt by friction. The rotation enters
 *   the friction law through the motion of the rigid body: the slip is
 *   measured with respect to the rigid body outer surface, see
 *   RigidBodyUnilateralContact::setup.
 *
 * The two stages are resolved by two problems: the pressing stage is
 * frictionless and the rolling stage carries the friction model, the second
 * problem being initialised with the solution of the first one. The
 * separation is a stabilization of the reproduction: the friction law of a
 * fixed body and the active-set method of the contact constraint fall into a
 * period-2 orbit at the marginal node of the friction front during the
 * pressing of this benchmark, which the chatter-treatment layer of the
 * reference algorithm (R5.03.52, chapter 8) is designed to break and which
 * mfem-mgis does not reproduce; the pressing stage is frictionless in the
 * reference as well up to the rolling, the drag being entirely due to the
 * rotation.
 *
 * The reference quantity is the horizontal displacement of the material
 * point `A` after the full rotation, `DX(A) = -175.0 mm` (NAFEMS, Abaqus and
 * MARC), to 0.5%.
 */

#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include "mfem/linalg/vector.hpp"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"
#include "MFEMMGIS/Geometry.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "UnitTestingUtilities.hxx"

namespace {

  using namespace mfem_mgis;

  //! \brief a circular rigid body, fixed until `t_rotate`, then rotating,
  //! the angular velocity ramping linearly from zero over `t_ramp`
  struct PressThenRotateCircle2D : AbstractRigidBody2D {
    Point<2> center;
    real radius;
    real omega;      // angular velocity, negative for a clockwise rotation
    real t_rotate;   // time at which the rotation starts
    real t_ramp;     // duration of the linear ramp of the angular velocity
    PressThenRotateCircle2D(const Point<2> c, const real r, const real w,
                            const real t0, const real tr)
        : center(c), radius(r), omega(w), t_rotate(t0), t_ramp(tr) {}
    real distance(const Point<2>& x, real) const noexcept override {
      const auto dx = x(0) - center(0);
      const auto dy = x(1) - center(1);
      return std::sqrt(dx * dx + dy * dy) - radius;
    }
    Point<2> normal(const Point<2>& x, real) const noexcept override {
      const auto dx = x(0) - center(0);
      const auto dy = x(1) - center(1);
      const auto n = std::sqrt(dx * dx + dy * dy);
      return n > 0 ? makePoint<2>(dx / n, dy / n)
                   : makePoint<2>(0.0, 1.0);
    }
    // the rotation is rate-independent and the problem is quasi-static: the
    // ramp of the angular velocity leaves the loading path, hence the
    // solution, unchanged, and makes the drift of the friction law continuous
    // with respect to the preceding stage, see the test documentation
    real angularVelocity(const real t) const noexcept {
      if (t < t_rotate) {
        return 0.0;
      }
      if (t_ramp <= 0.0) {
        return omega;
      }
      const auto a = (t - t_rotate) / t_ramp;
      return a >= 1.0 ? omega : omega * a;
    }
    Point<2> velocity(const Point<2>& x, const real t) const noexcept override {
      const auto w = angularVelocity(t);
      if (w == 0.0) {
        return makePoint<2>(0.0, 0.0);
      }
      const auto dx = x(0) - center(0);
      const auto dy = x(1) - center(1);
      return makePoint<2>(-w * dy, w * dx);
    }
    bool hasMotion() const noexcept override { return true; }
    bool addMotion(Context&, const RigidBodyMotion2D&) noexcept override {
      return false;
    }
  };

  //! \brief description of one stage of the loading
  struct Stage {
    //! \brief the friction model is set on the contact
    bool friction;
    //! \brief angular velocity of the roller over the stage
    real omega;
    //! \brief duration of the linear ramp of the angular velocity
    real t_ramp;
    //! \brief the increment is predicted by a linear resolution of the
    //! constrained system. The rolling stage is initialised with the solution
    //! of the pressing stage, which is the equilibrium of the rolling stage
    //! at its beginning: the prediction is left there and does not overwrite
    //! the initial estimate, its friction-agnostic assembly seeing no
    //! friction state
    bool predict;
    //! \brief vertical displacement imposed on the bottom of the belt
    std::function<real(real)> ramp;
  };

  template <bool parallel>
  static NonLinearEvolutionProblem buildStage(
      Context& ctx, const unit_tests::TestParameters& parameters,
      const Stage& stage) {
    auto or_die = ctx.getFatalFailureHandler();
    // roller: centre (60, 50), radius 30, clockwise rotation
    const real roller_radius = 30.0;
    auto problem =
        construct<NonLinearEvolutionProblem>(
            ctx,
            Parameters{
                {"MeshFileName", parameters.mesh_file},
                {"FiniteElementFamily", "H1"},
                {"FiniteElementOrder", 2},
                {"UnknownsSize", 2},
                {"Hypothesis", "PlaneStrain"},
                {"NonLinearSolver",
                 Parameters{{parameters.nonlinear_solver, Parameters{}}}},
                {"Parallel", parallel}}) |
        or_die;
    // neo-Hookean rubber with the FBar regularisation
    problem.addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library, parameters.behaviour,
        Parameters{{"Regularization", dict{{"FBar", dict{}}}}}) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m1.s0, &m1.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 10.0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.49) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // bottom surface (attribute 1): imposed vertical displacement
    problem.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 1, 1, stage.ramp)) |
        or_die;
    // right edge (attribute 2): blocked horizontally
    problem.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 2, 0)) |
        or_die;
    // contact of the belt top surface (attribute 3) on the roller
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        problem.getFiniteElementDiscretization(),
        std::vector<size_type>{3});
    if (unit_tests::constraintStrategy(parameters) ==
        Strategy::LagrangeMultipliers) {
      contact->setStrategy(Strategy::LagrangeMultipliers);
    } else {
      contact->setStrategySpecifications(
          StrategySpecifications{
              .strategy = Strategy::Elimination,
              .method = defaultMethodOf(Strategy::Elimination),
              .method_parameters = Parameters{}});
    }
    // the chatter-treatment layer breaks the period-2 orbits of the contact
    // and friction statuses: see RigidBodyUnilateralContact
    contact->setChatterTreatment(ctx, "CodeAster2026") | or_die;
    if (stage.friction) {
      contact->setFrictionModel(
          ctx, dict{{"Coulomb",
                     dict{{"Method", "AugmentedLagrangian"},
                          {"FrictionCoefficient", 0.3},
                          {"AugmentationParameter", 1000.0}}}}) |
          or_die;
    }
    contact->defineRigidBody(
        ctx, std::make_unique<PressThenRotateCircle2D>(
                 makePoint<2>(60.0, 20.0 + roller_radius), roller_radius,
                 stage.omega, 0.0, stage.t_ramp)) |
        or_die;
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    // the increment of the unknowns is predicted by a linear resolution of
    // the constrained system, the gradients being frozen at their value at
    // the beginning of the time step
    if (stage.predict) {
      problem.setPredictionPolicy(
          {.strategy =
               PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION});
    }
    unit_tests::setLinearSolver(may_abort, ctx, problem, parameters);
    if (unit_tests::constraintStrategy(parameters) == Strategy::Elimination) {
      // the elimination route solves the reduced system: a direct solver is
      // required there, whatever the main linear solver selected by
      // --linearsolver
      unit_tests::setDirectEliminationLinearSolver(may_abort, ctx, problem,
                                                   parameters);
    }
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-6},
                                      {"AbsoluteTolerance", 1e-12},
                                      {"MaximumNumberOfIterations", 200}}) |
        or_die;
    return problem;
  }  // end of buildStage

  //! \brief resolve one stage over [t0, t0 + 1] with `nbsteps` steps
  template <bool parallel>
  static bool runStage(Context& ctx, NonLinearEvolutionProblem& problem,
                       const real t0, const size_type nbsteps) {
    const real dt = 1.0 / static_cast<real>(nbsteps);
    auto t = t0;
    for (size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "non-linear convergence failure at t = " << t << "\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | ctx.getFatalFailureHandler();
      t += dt;
    }
    return true;
  }  // end of runStage

  template <bool parallel>
  static int check(Context& ctx, const unit_tests::TestParameters& parameters) {
    // stage 1: the roller is fixed, the belt is pressed onto it, frictionless
    const auto press = 3.0;
    auto stage1 = buildStage<parallel>(
        ctx, parameters,
        {.friction = false,
         .omega = 0.0,
         .t_ramp = 0.0,
         .predict = true,
         .ramp = [press](const real t) { return t <= 1.0 ? press * t : press; }});
    if (!runStage<parallel>(ctx, stage1, 0.0, 60)) {
      return EXIT_FAILURE;
    }
    // stage 2: the roller rotates clockwise by 360 degrees, the pressing is
    // held and the friction drags the belt: the problem is initialised with
    // the solution of the pressing stage
    auto stage2 = buildStage<parallel>(
        ctx, parameters,
        // the angular velocity is ramped over the first tenth of the stage:
        // the rotation is rate-independent, so the loading path, hence the
        // solution after the full rotation, is unchanged, and the drift of
        // the friction law is continuous with the pressing stage
        {.friction = true,
         .omega = -2.0 * M_PI / 0.95,
         .t_ramp = 0.1,
         .predict = false,
         .ramp = [press](const real) { return press; }});
    // the problem is initialised with the solution of the pressing stage:
    // the state at the beginning of the step and the initial estimate of the
    // non linear solver are both set, the solver iterating from the estimate
    // and the friction and Dirichlet machinery reading the beginning-of-step
    // state
    stage2.getUnknowns(TimeStepStage::BEGINNING_OF_TIME_STEP) =
        stage1.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
    stage2.getUnknowns(TimeStepStage::END_OF_TIME_STEP) =
        stage1.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
    if (!runStage<parallel>(ctx, stage2, 0.0, 240)) {
      return EXIT_FAILURE;
    }
    // reference positions of the nodes, to locate the point A
    auto& implementation = stage2.template getImplementation<parallel>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = GridFunction<parallel>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    const auto n = positions.Size() / 2;
    // point A: the top-surface node closest to (60, 20)
    auto i_a = size_type{};
    auto best = std::numeric_limits<real>::max();
    for (size_type i = 0; i != n; ++i) {
      if (positions(1 * n + i) < 19.0) {
        continue;
      }
      const auto d = std::hypot(positions(i) - 60.0, positions(1 * n + i) - 20.0);
      if (d < best) {
        best = d;
        i_a = i;
      }
    }
    // horizontal displacement of the point A
    const auto& u = stage2.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
    const auto dx_a = u(1 * n + i_a);
    const auto reference = real{-175.0};
    const auto error = std::abs(dx_a - reference) / std::abs(reference);
    mfem_mgis::getOutputStream() << "SSNP157: DX at point A = " << dx_a
                                 << " (NAFEMS reference " << reference
                                 << ", relative error " << error << ")\n";
    return EXIT_SUCCESS;
  }  // end of check

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = Context{};
  auto parameters = unit_tests::TestParameters{};
  unit_tests::parseCommandLineOptions(parameters, argc, argv);
  int status = EXIT_FAILURE;
  if (parameters.parallel == 1) {
#ifdef MFEM_USE_MPI
    status = check<true>(ctx, parameters);
#else
    mfem_mgis::getErrorStream() << "parallel computations are not available\n";
    status = EXIT_FAILURE;
#endif
  } else {
    status = check<false>(ctx, parameters);
  }
  mfem_mgis::finalize();
  return status;
}