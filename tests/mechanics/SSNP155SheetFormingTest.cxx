/*!
 * \file   tests/mechanics/SSNP155SheetFormingTest.cxx
 * \brief  Code_Aster test SSNP155 (V6.03.155), NAFEMS contact benchmark 3: a
 * rigid punch bends a plastic sheet into a rigid die, then is removed.
 *
 * Usage: SSNP155SheetFormingTest <library> [complete]. By default, only the
 * first 15 mm of the stroke are computed. With `complete`, the whole stroke and
 * the removal of the punch are computed.
 *
 * Half model in plane strain, without friction. Units: mm, N, MPa.
 * - The sheet is 1 mm thick, its half length is 60 mm. The point `A` is the
 *   middle of its upper face.
 * - The punch is a circle of radius 23.5 mm which touches the sheet at `A`. It
 *   goes down by 28.5 mm during [0:1], then goes up during [1:2].
 * - The die is the half plane y <= 0 with a groove of radius 25 mm centred 4 mm
 *   below its upper face, and a fillet of radius 4 mm between them.
 * - The sheet turns by about 80 degrees: the behaviour is written with the
 *   Hencky strain measure. The hardening is the table of the manual.
 *
 * The manual states that a stabilisation is indispensable and uses a slow
 * dynamic computation. The stabilisation is here a linear viscosity, larger for
 * the complete case.
 *
 * References, for the full model of width 30 mm:
 * - the force on the punch is read on the curve of Code_Aster in the manual, to
 *   about 2 N. It is only checked up to 15 mm: later, it jumps when a node
 *   leaves or enters the contact;
 * - the angle between the two wings of the sheet is defined by the points of
 *   the lower face at 40 mm and 60 mm from the symmetry plane. NAFEMS gives
 *   20.50 degrees at the end of the stroke. The angles at 15 mm and after the
 *   removal are the ones of an independent computation with beam elements.
 *   After the removal, NAFEMS gives 45.53 degrees, which is not reproduced.
 *
 * The values -28.5 mm and -25.65 mm which the manual gives for `A` are the
 * displacements of the punch at the end of the stroke and at 90 % of it: they
 * do not check the sheet, which leaves the punch at `A` during the bending.
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <array>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include <utility>
#include <iostream>
#include <iterator>
#include <optional>
#include <algorithm>
#include <mfem/fem/gridfunc.hpp>
#include <mfem/fem/coefficient.hpp>
#include <mfem/general/optparser.hpp>
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/AbstractRigidBody2D.hxx"

namespace {

  using namespace mfem_mgis;

  constexpr auto stroke = real{28.5};
  constexpr auto punch_radius = real{23.5};
  constexpr auto groove_radius = real{25};
  constexpr auto fillet_radius = real{4};

  struct ForceReference {
    real stroke, force;
  };
  constexpr auto force_references = std::array<ForceReference, 5u>{
      {{5, 130.5}, {8, 143}, {10, 151.5}, {12.5, 162}, {15, 171.5}}};

  //! \brief angle between the wings at a given time, in degrees
  struct AngleReference {
    real time, angle, tolerance;
  };

  struct TestCase {
    //! \brief viscosity of the sheet, in MPa.s, the stroke lasting 1 s
    real viscosity;
    //! \brief relative tolerance on the forces
    real force_tolerance;
    //! \brief the computation stops at the last time
    std::vector<AngleReference> angles;
  };

  //! \brief vertical displacement of the punch
  real descent(const real t) noexcept {
    return t <= 1 ? -stroke * t : -stroke * (2 - t);
  }

  //! \brief a tool whose distance, normal and curvature are given explicitly
  struct Tool : AbstractRigidBody2D {
    using Hessian = tfel::math::tmatrix<2, 2, real>;
    //! \brief distance, normal and curvature at the closest point
    struct Projection {
      real d, nx, ny, k;
    };
    virtual Projection project(const Point<2>&, const real) const noexcept = 0;
    real distance(const Point<2>& x, const real t) const noexcept override {
      return this->project(x, t).d;
    }
    Point<2> normal(const Point<2>& x, const real t) const noexcept override {
      const auto p = this->project(x, t);
      return makePoint<2>(p.nx, p.ny);
    }
    std::optional<Hessian> distanceHessian(
        const Point<2>& x, const real t) const noexcept override {
      const auto p = this->project(x, t);
      auto h = Hessian{};
      h(0, 0) = p.k * (1 - p.nx * p.nx);
      h(1, 1) = p.k * (1 - p.ny * p.ny);
      h(0, 1) = h(1, 0) = -p.k * p.nx * p.ny;
      return h;
    }
    Point<2> velocity(const Point<2>&, const real) const noexcept override {
      return makePoint<2>(real{}, real{});
    }
    bool hasMotion() const noexcept override { return false; }
    bool addMotion(Context&, const RigidBodyMotion2D&) noexcept override {
      return false;
    }
  };

  struct Punch final : Tool {
    Projection project(const Point<2>& x,
                       const real t) const noexcept override {
      const auto y = x(1) - (1 + punch_radius + descent(t));
      const auto r = std::hypot(x(0), y);
      return {r - punch_radius, x(0) / r, y / r, 1 / r};
    }
  };

  struct Die final : Tool {
    Projection project(const Point<2>& x, const real) const noexcept override {
      const auto xf = groove_radius + fillet_radius;
      const auto y = x(1) + fillet_radius;
      if (x(0) >= xf) {
        return {x(1), 0, 1, 0};
      }
      if (y <= 0) {
        const auto r = std::hypot(x(0), y);
        return {groove_radius - r, -x(0) / r, -y / r, -1 / r};
      }
      const auto r = std::hypot(x(0) - xf, y);
      return {r - fillet_radius, (x(0) - xf) / r, y / r, 1 / r};
    }
  };

  struct Checks {
    bool success = true;
    void check(const std::string& name,
               const real v,
               const real reference,
               const real tolerance) {
      const auto ok = std::abs(v - reference) <= tolerance;
      std::cout << name << " = " << v << " (reference " << reference
                << ", tolerance " << tolerance << (ok ? ")\n" : ") FAILED\n");
      this->success = this->success && ok;
    }
  };

  bool solve(const std::string& library, const TestCase& test_case,
             std::string_view discretization) {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    // boundary attributes: 1 lower face, 2 end, 3 upper face, 4 symmetry
    auto rectangle = mfem::Mesh::MakeCartesian2D(
        120, 4, mfem::Element::QUADRILATERAL, false, 60, 1);
    auto mesh = std::make_shared<Mesh<false>>(rectangle);
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", 2},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto problem = construct<NonLinearEvolutionProblem>(
                       ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, library,
                                   "SSNP155SheetPlasticity") |
        or_die;
    auto& m = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      using namespace mgis::behaviour;
      setMaterialProperty(ctx, *s, "YoungModulus", 70500) | or_die;
      setMaterialProperty(ctx, *s, "PoissonRatio", 0.342) | or_die;
      setMaterialProperty(ctx, *s, "Viscosity", test_case.viscosity) | or_die;
      setExternalStateVariable(ctx, *s, "Temperature", 293.15) | or_die;
    }
    problem.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 4, 0)) |
        or_die;
    auto contacts = std::array<RigidBodyUnilateralContact*, 2u>{};
    const auto add_contact = [&](const std::size_t i, const size_type boundary,
                                 std::unique_ptr<AbstractRigidBody2D> tool) {
      auto c = std::make_unique<RigidBodyUnilateralContact>(
          fed, std::vector<size_type>{boundary});
      c->setStrategy(Strategy::LagrangeMultipliers);
      // the mortar discretization is selected by the
      // --contact-discretization option (issue #639): the node-to-segment
      // discretization is the default
      if (discretization == "Mortar") {
        c->setDiscretization("Mortar");
      }
      c->defineRigidBody(ctx, std::move(tool)) | or_die;
      contacts[i] = c.get();
      problem.addBoundaryCondition(ctx, std::move(c)) | or_die;
    };
    add_contact(0, 3, std::make_unique<Punch>());
    add_contact(1, 1, std::make_unique<Die>());
    problem.setPredictionPolicy(
        {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    problem.setLinearSolver(ctx, "UMFPackSolver", Parameters{}) | or_die;
    problem.setSolverParameters(ctx, {{"VerbosityLevel", -1},
                                      {"RelativeTolerance", 1e-6},
                                      {"AbsoluteTolerance", 1e-12},
                                      {"MaximumNumberOfIterations", 15}}) |
        or_die;
    // reference positions of the nodes
    auto& implementation = problem.getImplementation<false>();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& p, mfem::Vector& v) { v = p; });
    auto x = mfem::GridFunction(&(implementation.getFiniteElementSpace()));
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    const auto n = positions.Size() / 2;
    const auto get_node = [&](const real px, const real py) {
      auto node = 0;
      auto best = std::numeric_limits<real>::max();
      for (auto i = 0; i != n; ++i) {
        const auto d = std::hypot(positions[i] - px, positions[n + i] - py);
        if (d < best) {
          best = d;
          node = i;
        }
      }
      return node;
    };
    const auto b = get_node(40, 0);
    const auto c = get_node(60, 0);
    // vertical forces of the tools on the full model
    const auto get_forces = [&]() {
      auto forces = std::array<real, 2u>{};
      auto multipliers = mfem::Vector{};
      const auto& u = problem.getUnknowns(ets);
      problem.getConstraintMultipliers(ctx, multipliers) | or_die;
      auto offset = 0;
      for (std::size_t i = 0; i != 2; ++i) {
        const auto rows = contacts[i]->getConstraintMatrix().Height();
        const auto l = mfem::Vector(multipliers.GetData() + offset, rows);
        forces[i] = 60 * contacts[i]->computeContactReaction(l, u)[1];
        offset += rows;
      }
      return forces;
    };
    // angle between the two wings of the sheet, in degrees
    const auto get_angle = [&]() {
      const auto& u = problem.getUnknowns(ets);
      const auto dx = positions[c] + u[c] - positions[b] - u[b];
      const auto dy = positions[n + c] + u[n + c] - positions[n + b] - u[n + b];
      return 2 * std::atan2(dx, dy) * 180 / std::acos(real{-1});
    };
    // the time step is divided when the resolution fails
    auto results = Checks{};
    auto unbalance = real{};
    auto previous = std::array<real, 2u>{0, 0};
    auto next_force = force_references.begin();
    const auto dt_max = real{1} / 240;
    auto dt = dt_max;
    auto t = real{};
    for (const auto& a : test_case.angles) {
      while (t < a.time - 1e-10) {
        const auto h = std::min(dt, a.time - t);
        if (!problem.solve(ctx, t, h)) {
          const auto msg = ctx.getErrorMessage();
          if (h < dt_max / 256) {
            std::cerr << "no convergence at t = " << t << " (stroke "
                      << -descent(t) << " mm): " << msg << '\n';
            return false;
          }
          problem.revert(ctx) | or_die;
          dt = h / 2;
          continue;
        }
        const auto forces = get_forces();
        const auto current = std::array<real, 2u>{-descent(t + h), -forces[0]};
        unbalance = std::max(unbalance, std::abs(forces[0] + forces[1]));
        for (; (next_force != force_references.end()) &&
               (current[0] > next_force->stroke - 1e-8);
             ++next_force) {
          // interpolation in the time step
          const auto w =
              (next_force->stroke - previous[0]) / (current[0] - previous[0]);
          results.check(
              "force at " + std::to_string(next_force->stroke) + " mm",
              previous[1] + w * (current[1] - previous[1]), next_force->force,
              test_case.force_tolerance * next_force->force);
        }
        previous = current;
        if (t + h > a.time - 1e-10) {
          results.check("angle at t = " + std::to_string(a.time), get_angle(),
                        a.angle, a.tolerance);
        }
        problem.update(ctx) | or_die;
        t += h;
        dt = std::min(dt_max, 1.5 * h);
      }
    }
    results.check("number of forces checked",
                  std::distance(force_references.begin(), next_force),
                  force_references.size(), 0);
    results.check("largest unbalance of the tools", unbalance, 0, 1.5);
    return results.success;
  }  // end of solve

}  // end of anonymous namespace

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  std::string library;
  std::string discretization = "NodeToSegment";
  bool complete = false;
  mfem::OptionsParser args(argc, argv);
  args.AddOption(&library, "-l", "--library", "Material library.");
  args.AddOption(&discretization, "-d", "--contact-discretization",
                 "contact discretization of the contact constraints: "
                 "NodeToSegment or Mortar.");
  args.AddOption(&complete, "", "--complete", "", "--no-complete",
                 "complete case: end of the stroke and removal of the punch.");
  args.Parse();
  if ((!args.Good()) || library.empty()) {
    args.PrintUsage(std::cerr);
    std::cerr << "usage: " << argv[0] << " --library <library>"
              << " [--contact-discretization NodeToSegment|Mortar]"
              << " [--complete]\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  const auto success = solve(
      library,
      complete ? TestCase{.viscosity = 50,
                          .force_tolerance = 0.04,
                          .angles = {{1, 20.50, 0.5}, {2, 48.20, 1}}}
               : TestCase{.viscosity = 10,
                          .force_tolerance = 0.03,
                          .angles = {{15 / stroke, 101.46, 0.5}}},
      discretization);
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
