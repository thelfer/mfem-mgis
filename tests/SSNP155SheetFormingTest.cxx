/*!
 * \file   tests/SSNP155SheetFormingTest.cxx
 * \brief  Reproduction of the Code_Aster NAFEMS contact benchmark SSNP155:
 * a rigid punch presses a plastic sheet into a rigid die, then is removed.
 *
 * The sheet is a 120 x 1 mm rectangle (plane strain, half model): the
 * symmetry plane is the left edge, where `DX = 0` is imposed. The punch is a
 * circular rigid body of radius 23.5 mm whose centre is 23.5 mm above the
 * sheet top surface at the symmetry plane, so that it initially touches the
 * sheet at the point `A` (0, 1), the midpoint of the sheet top surface. The
 * punch is displaced vertically by `DY = -28.5 mm` during the loading stage,
 * then removed (its displacement is brought back to zero) during the
 * unloading stage. The die is a rigid U-groove: its outer surface is the
 * flat land at the sheet bottom level and the semicircular groove of radius
 * 25 mm centred on the symmetry plane, the shoulder being the sharp corner
 * where the land meets the groove, as in the schematic figure of the manual.
 *
 * The sheet is J2 plasticity with the Hollomon hardening of the benchmark:
 * `sigma = K eps^n`, `K = 550.4 MPa`, `n = 0.223`, the yield strength at the
 * onset of plasticity being 194 MPa, with `E = 70500 MPa` and `nu = 0.342`.
 * The contact is frictionless, as in the Modeling A of the benchmark.
 *
 * The reference quantities are the vertical displacement of the point `A`:
 * `DY(A) = -28.5 mm` after the full descent of the punch and
 * `DY(A) = -25.65 mm` after the removal of the punch, to 0.1%.
 *
 * \warning the die profile is a reconstruction of the schematic figure of
 * the manual: the groove depth of 25 mm and the flat land are exact, the
 * 4 mm shoulder of the figure is modelled as the sharp corner where the land
 * meets the groove. The geometry of the die governs the springback, hence
 * the value reached after the unloading.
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

  //! \brief the punch: a circle descending by the prescribed displacement
  struct DescendingCircle2D : AbstractRigidBody2D {
    real radius;
    real centre_y;   // centre height at the initial time
    std::function<real(real)> descent; // vertical displacement of the punch
    DescendingCircle2D(const real r, const real y0,
                       std::function<real(real)> d)
        : radius(r), centre_y(y0), descent(std::move(d)) {}
    real centre(const real t) const noexcept {
      return centre_y + descent(t);
    }
    real distance(const Point<2>& x, const real t) const noexcept override {
      const auto dx = x(0);
      const auto dy = x(1) - centre(t);
      return std::sqrt(dx * dx + dy * dy) - radius;
    }
    Point<2> normal(const Point<2>& x, const real t) const noexcept override {
      const auto dx = x(0);
      const auto dy = x(1) - centre(t);
      const auto n = std::sqrt(dx * dx + dy * dy);
      return n > 0 ? makePoint<2>(dx / n, dy / n)
                   : makePoint<2>(0.0, 1.0);
    }
    Point<2> velocity(const Point<2>&, const real) const noexcept override {
      return makePoint<2>(0.0, 0.0);
    }
    bool hasMotion() const noexcept override { return false; }
    bool addMotion(Context&, const RigidBodyMotion2D&) noexcept override {
      return false;
    }
  };

  template <bool parallel>
  static int check(Context& ctx, const unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    const real punch_radius = 23.5;
    // the punch descends by 28.5 mm during [0, 1] and is removed during
    // [1, 2]: the descent is the vertical displacement of the punch
    const real descent_depth = 28.5;
    auto descent = [descent_depth](const real t) {
      return t <= 1.0 ? -descent_depth * t
                      : -descent_depth * (2.0 - t);
    };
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
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    const auto p0 = std::pow(194.0 / 550.4, 1.0 / 0.223);
    for (auto* const s : {&m1.s0, &m1.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "YoungModulus",
                                           70500.0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.342) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "R0", 550.4) | or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "exponent", 0.223) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "p0", p0) | or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // symmetry plane: the left edge is blocked horizontally. The boundary
    // attributes of the mesh are: 1 bottom, 2 right, 3 top, 4 left
    problem.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                 problem.getFiniteElementDiscretization(), 4, 0)) |
        or_die;
    // contact of the sheet top surface (attribute 3) on the punch
    auto punch = std::make_unique<RigidBodyUnilateralContact>(
        problem.getFiniteElementDiscretization(),
        std::vector<size_type>{3});
    if (unit_tests::constraintStrategy(parameters) ==
        Strategy::LagrangeMultipliers) {
      punch->setStrategy(Strategy::LagrangeMultipliers);
    } else {
      punch->setStrategySpecifications(
          StrategySpecifications{
              .strategy = Strategy::Elimination,
              .method = defaultMethodOf(Strategy::Elimination),
              .method_parameters = Parameters{}});
    }
    punch->defineRigidBody(
        ctx, std::make_unique<DescendingCircle2D>(
                 punch_radius, 1.0 + punch_radius, descent)) |
        or_die;
    problem.addBoundaryCondition(ctx, std::move(punch)) | or_die;
    // contact of the sheet bottom surface (attribute 1) on the die: the outer
    // surface of the die is the flat land y = 0 and the semicircular groove
    // of radius 25 mm centred on the origin, f = max(y, 25 - r) being zero
    // on it and positive outside the die
    auto die = std::make_unique<RigidBodyUnilateralContact>(
        problem.getFiniteElementDiscretization(),
        std::vector<size_type>{1});
    if (unit_tests::constraintStrategy(parameters) ==
        Strategy::LagrangeMultipliers) {
      die->setStrategy(Strategy::LagrangeMultipliers);
    } else {
      die->setStrategySpecifications(
          StrategySpecifications{
              .strategy = Strategy::Elimination,
              .method = defaultMethodOf(Strategy::Elimination),
              .method_parameters = Parameters{}});
    }
    const auto groove_radius = 25.0;
    // the outer surface of the die is the union of the flat land (y = 0,
    // r >= groove_radius) and the semicircular groove (r = groove_radius,
    // y <= 0): the distance is max(y, groove_radius - r). The normal branch
    // selects the closest piece: the groove normal when the groove circle is
    // closer than the land plane (|r - groove_radius| <= -y below the land),
    // the land normal otherwise: a node penetrating the land keeps the land
    // normal (0, 1), a node penetrating the groove wall keeps the groove
    // normal. Selecting the branch on the sign of y alone gives a horizontal
    // normal to the nodes penetrating the land, which flips the contact
    // force sideways and releases the row
    die->defineRigidBodyOuterSurface(
        ctx,
        [groove_radius](const real x, const real y, const real) {
          const auto r = std::sqrt(x * x + y * y);
          const auto land = y;
          const auto groove = groove_radius - r;
          return std::max(land, groove);
        },
        [groove_radius](const real x, const real y, const real) {
          const auto r = std::sqrt(x * x + y * y);
          const auto groove = (y < 0.0) &&
                              (std::abs(r - groove_radius) <= -y);
          return groove ? -x / r : 0.0;
        },
        [groove_radius](const real x, const real y, const real) {
          const auto r = std::sqrt(x * x + y * y);
          const auto groove = (y < 0.0) &&
                              (std::abs(r - groove_radius) <= -y);
          return groove ? -y / r : 1.0;
        }) |
        or_die;
    problem.addBoundaryCondition(ctx, std::move(die)) | or_die;
    // the increment of the unknowns is predicted by a linear resolution of
    // the constrained system, the gradients being frozen at their value at
    // the beginning of the time step
    problem.setPredictionPolicy(
        {.strategy =
             PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION});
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
    // reference positions of the nodes, to locate the point A
    auto& implementation = problem.template getImplementation<parallel>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = GridFunction<parallel>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    const auto n = positions.Size() / 2;
    // point A: the top-surface node on the symmetry plane
    auto i_a = size_type{};
    auto best = std::numeric_limits<real>::max();
    for (size_type i = 0; i != n; ++i) {
      if (positions(1 * n + i) < 0.9) {
        continue;
      }
      const auto d = std::hypot(positions(i), positions(1 * n + i) - 1.0);
      if (d < best) {
        best = d;
        i_a = i;
      }
    }
    // time loop: the loading stage, then the unloading stage
    const auto check_dy =
        [&](const std::string_view stage, const real reference) -> bool {
          const auto& u = problem.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
          const auto dy_a = u(1 * n + i_a);
          const auto error = std::abs(dy_a - reference) / std::abs(reference);
          mfem_mgis::getOutputStream()
              << "SSNP155: " << stage << ": DY at point A = " << dy_a
              << " (reference " << reference << ", relative error " << error
              << ")\n";
          return error <= 1e-3;
        };
    auto t = real{0.0};
    const auto nbsteps = 240;
    const auto dt = 1.0 / static_cast<real>(nbsteps);
    for (size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "non-linear convergence failure at t = " << t << "\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    const auto loading_ok = check_dy("after loading", -descent_depth);
    for (size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "non-linear convergence failure at t = " << t << "\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    const auto unloading_ok = check_dy("after unloading", -25.65);
    return (loading_ok && unloading_ok) ? EXIT_SUCCESS : EXIT_FAILURE;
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