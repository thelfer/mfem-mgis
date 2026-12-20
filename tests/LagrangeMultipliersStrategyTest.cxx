/*!
 * \file   tests/LagrangeMultipliersStrategyTest.cxx
 * \brief  This file tests the multi-point constraints enforced by Lagrange
 * multipliers with an iterative linear solver, with a loose tolerance and with
 * two materials whose stiffnesses are very different.
 * \date   20/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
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

  /*!
   * \brief build a problem on a unit square
   * \param[in] n: number of elements along each side
   * \param[in] moduli: elastic moduli
   * \param[in] bottom_moduli: elastic moduli of the lower quarter of the square
   */
  static NonLinearEvolutionProblem buildProblem(
      Context& ctx,
      const TestParameters& parameters,
      const int n,
      const real moduli,
      const real bottom_moduli) {
    auto or_die = ctx.getFatalFailureHandler();
    auto mesh = std::make_shared<Mesh<false>>(
        mfem::Mesh::MakeCartesian2D(n, n, mfem::Element::QUADRILATERAL));
    for (int i = 0; i != mesh->GetNE(); ++i) {
      auto x = mfem::Vector{};
      mesh->GetElementCenter(i, x);
      mesh->SetAttribute(i, x[1] < 0.25 ? 2 : 1);
    }
    mesh->SetAttributes();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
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
    for (const size_type id : {1, 2}) {
      p.addBehaviourIntegrator(ctx, "Mechanics", id, parameters.library,
                               parameters.behaviour) |
          or_die;
      auto& m = p.getMaterial(ctx, id, 0) | or_die;
      for (auto* const s : {&m.s0, &m.s1}) {
        for (const auto* const mp : {"FirstLameCoefficient", "ShearModulus"}) {
          mgis::behaviour::setMaterialProperty(
              ctx, *s, mp, id == 1 ? moduli : bottom_moduli) |
              or_die;
        }
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_die;
      }
    }
    return p;
  }  // end of buildProblem

  /*!
   * \brief a uniform pressure, the normal displacement being null on the bottom
   * and on the left. The linear solver is iterative and not more precise than
   * the non linear solver. No elimination linear solver is given.
   */
  static void checkIterativeLinearSolver(Context& ctx,
                                         const TestParameters& parameters,
                                         const real moduli) {
    // pressure divided by the elastic moduli
    constexpr auto pressure = real{1e-2};
    auto or_die = ctx.getFatalFailureHandler();
    auto p = buildProblem(ctx, parameters, 8, moduli, moduli);
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement",
                           Parameters{{"Boundaries", list{1, 4}},
                                      {"Strategy", "LagrangeMultipliers"}}) |
        or_die;
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                 p.getFiniteElementDiscretization(), 3,
                 [moduli](const real t) noexcept {
                   return moduli * pressure * t;
                 })) |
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
   * its bottom. The nodes must not penetrate the disc.
   * \param[in] centres: positions of the centre of the disc at each time step
   */
  static void checkContact(Context& ctx,
                           NonLinearEvolutionProblem& p,
                           const std::vector<std::array<real, 2>>& centres,
                           const real relative_tolerance,
                           const std::string_view description) {
    constexpr auto radius = real{2};
    auto or_die = ctx.getFatalFailureHandler();
    const auto raise_if_failed = [description](const bool b,
                                               const std::string_view msg) {
      check(b, std::string{description} + ": " + std::string{msg});
    };
    for (const size_type i : {0, 1}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    const auto centre = [&centres](const real t) noexcept {
      return centres[std::max(std::lround(t), 1l) - 1];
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
    const auto& active_rows = *contact;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", relative_tolerance},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto fed = p.getFiniteElementDiscretization();
    const auto& mesh = fed.getMesh<false>();
    const auto nv = mesh.GetNV();
    for (std::size_t i = 0; i != centres.size(); ++i) {
      const auto t = static_cast<real>(i);
      raise_if_failed(static_cast<bool>(p.solve(ctx, t, 1)),
                      "the resolution failed");
      p.update(ctx) | or_die;
      const auto& u = p.getUnknowns(ets);
      auto is_separated = true;
      for (int n = 0; n != nv; ++n) {
        const auto* const x = mesh.GetVertex(n);
        if (x[1] < 1 - 1e-10) {
          continue;
        }
        raise_if_failed(distance(x[0] + u[n], x[1] + u[nv + n], t + 1) > -1e-9,
                        "a node penetrates the disc");
        is_separated = is_separated && (distance(x[0], x[1], t + 1) > 0);
      }
      raise_if_failed(
          (active_rows.getConstraintMatrix().Height() == 0) == is_separated,
          "invalid number of nodes in contact");
    }
  }  // end of checkContact

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the meshes are built by the test
  parseCommandLineOptions(parameters, argc, argv);
  for (const auto moduli : {1., 1e11}) {
    checkIterativeLinearSolver(ctx, parameters, moduli);
  }
#ifdef MFEM_USE_SUITESPARSE
  // the violation of the contact is smaller than the tolerance of the non
  // linear solver
  auto sliding = buildProblem(ctx, parameters, 64, 1, 1);
  checkContact(ctx, sliding,
               {{0.3, 2.85},
                {0.301, 2.8499},
                {0.302, 2.8498},
                {0.303, 2.8497},
                {0.304, 2.8496}},
               1e-2, "slight sliding");
  // the stiffness of the lower part of the square must not have any influence
  // on the precision
  auto stiff_support = buildProblem(ctx, parameters, 16, 1, 1e5);
  checkContact(ctx, stiff_support, {{0.3, 2.95}, {0.3, 3.05}, {0.6, 2.9}}, 1e-6,
               "stiff support");
#endif /* MFEM_USE_SUITESPARSE */
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}
