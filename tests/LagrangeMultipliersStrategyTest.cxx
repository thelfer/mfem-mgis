/*!
 * \file   tests/LagrangeMultipliersStrategyTest.cxx
 * \brief  This file tests the multi-point constraints enforced by Lagrange
 * multipliers with an iterative linear solver and with a loose tolerance.
 * \date   20/12/2026
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("LagrangeMultipliersStrategyTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief build a problem on a unit square, with unit elastic moduli
  static NonLinearEvolutionProblem buildProblem(
      Context& ctx, const TestParameters& parameters, const int n) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed =
        construct<FiniteElementDiscretization>(
            ctx,
            std::make_shared<Mesh<false>>(mfem::Mesh::MakeCartesian2D(
                n, n, mfem::Element::QUADRILATERAL)),
            Parameters{{"FiniteElementFamily", "H1"},
                       {"FiniteElementOrder", 1},
                       {"UnknownsSize", 2}}) |
        or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
        or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const mp : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, mp, 1.) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    return p;
  }  // end of buildProblem

  /*!
   * \brief a uniform pressure, the normal displacement being null on the bottom
   * and on the left. The linear solver is iterative and not more precise than
   * the non linear solver. No elimination linear solver is given.
   */
  static void checkIterativeLinearSolver(Context& ctx,
                                         const TestParameters& parameters) {
    constexpr auto pressure = real{1e-2};
    auto or_die = ctx.getFatalFailureHandler();
    auto p = buildProblem(ctx, parameters, 8);
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement",
                           Parameters{{"Boundaries", list{1, 4}},
                                      {"Strategy", "LagrangeMultipliers"}}) |
        or_die;
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                 p.getFiniteElementDiscretization(), 3,
                 [](const real t) noexcept { return pressure * t; })) |
        or_die;
    p.setLinearSolver(ctx, "GMRESSolver",
                      {{"RelativeTolerance", 1e-6},
                       {"AbsoluteTolerance", 0.},
                       {"MaximumNumberOfIterations", 10000}}) |
        or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-6},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    check(static_cast<bool>(p.solve(ctx, 0, 1)),
          "the resolution with an iterative linear solver failed");
    auto u = GridFunction<false>(
        &(p.getImplementation<false>().getFiniteElementSpace()));
    u.SetFromTrueDofs(p.getUnknowns(ets));
    auto expected = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& x, mfem::Vector& v) {
          v.SetSize(2);
          v[0] = pressure * x[0] / 8;
          v[1] = -3 * pressure * x[1] / 8;
        });
    check(u.ComputeMaxError(expected) < 1e-4 * pressure,
          "invalid displacement with an iterative linear solver");
  }  // end of checkIterativeLinearSolver

  /*!
   * \brief a disc in contact with the top of the square, which is clamped at
   * its bottom, slides slightly. The violation of the contact is then smaller
   * than the tolerance of the non linear solver.
   */
  static void checkSlightSliding(Context& ctx,
                                 const TestParameters& parameters) {
    constexpr auto radius = real{2};
    auto or_die = ctx.getFatalFailureHandler();
    auto p = buildProblem(ctx, parameters, 64);
    for (const size_type i : {0, 1}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    // position of the centre of the disc at each time step
    const auto centre = [](const real t) noexcept -> std::array<real, 2> {
      const auto n = std::lround(t);
      return {0.3 + 1e-3 * n, n == 0 ? 3.1 : 2.85 - 1e-4 * n};
    };
    const auto distance = [centre](const real x, const real y,
                                   const real t) noexcept {
      const auto c = centre(t);
      return std::hypot(x - c[0], y - c[1]) - radius;
    };
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        p.getFiniteElementDiscretization(), std::vector<size_type>{3});
    contact->setStrategy(Strategy::LagrangeMultipliers);
    contact->defineRigidBodyOuterSurface(
        distance,
        [centre](const real x, const real y, const real t) noexcept {
          const auto c = centre(t);
          return (x - c[0]) / std::hypot(x - c[0], y - c[1]);
        },
        [centre](const real x, const real y, const real t) noexcept {
          const auto c = centre(t);
          return (y - c[1]) / std::hypot(x - c[0], y - c[1]);
        });
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-2},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto fed = p.getFiniteElementDiscretization();
    const auto& mesh = fed.getMesh<false>();
    for (int i = 0; i != 5; ++i) {
      check(static_cast<bool>(p.solve(ctx, i, 1)),
            "the resolution with a slight sliding failed");
      p.update(ctx) | or_die;
      const auto& u = p.getUnknowns(ets);
      const auto nv = mesh.GetNV();
      for (int n = 0; n != nv; ++n) {
        const auto* const x = mesh.GetVertex(n);
        check((x[1] < 1 - 1e-10) ||
                  (distance(x[0] + u[n], x[1] + u[nv + n], i + 1) > -1e-9),
              "a node penetrates the disc");
      }
    }
  }  // end of checkSlightSliding

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the meshes are built by the test
  parseCommandLineOptions(parameters, argc, argv);
  checkIterativeLinearSolver(ctx, parameters);
#ifdef MFEM_USE_SUITESPARSE
  checkSlightSliding(ctx, parameters);
#endif /* MFEM_USE_SUITESPARSE */
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}
