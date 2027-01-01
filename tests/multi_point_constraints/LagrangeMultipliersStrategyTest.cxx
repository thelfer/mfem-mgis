/*!
 * \file   tests/multi_point_constraints/LagrangeMultipliersStrategyTest.cxx
 * \brief  This file tests the multi-point constraints enforced by Lagrange
 * multipliers with an iterative linear solver, with a loose tolerance, with two
 * materials whose stiffnesses are very different, with a material whose
 * stiffness changes between two time steps and with a constraint enforced by
 * elimination which acts on the same node.
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/ImposedNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("LagrangeMultipliersStrategyTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief set the elastic moduli of a material
  static void setElasticModuli(Context& ctx,
                               NonLinearEvolutionProblem& p,
                               const size_type id,
                               const real moduli) {
    auto or_die = ctx.getFatalFailureHandler();
    auto& m = p.getMaterial(ctx, id, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const mp : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, mp, moduli) | or_die;
      }
    }
  }  // end of setElasticModuli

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
      setElasticModuli(ctx, p, id, id == 1 ? moduli : bottom_moduli);
      auto& m = p.getMaterial(ctx, id, 0) | or_die;
      for (auto* const s : {&m.s0, &m.s1}) {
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
                 }, true)) |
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
   * \param[in] linear_solver: name of the linear solver
   * \param[in] linear_solver_parameters: parameters of the linear solver
   * \param[in] final_moduli: elastic moduli after the first time step, if any
   */
  static void checkContact(Context& ctx,
                           NonLinearEvolutionProblem& p,
                           const std::vector<std::array<real, 2>>& centres,
                           const real relative_tolerance,
                           const std::string_view description,
                           const std::string& linear_solver,
                           const Parameters& linear_solver_parameters,
                           const std::optional<real> final_moduli = {}) {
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
        ctx, distance,
        [centre](const real x, const real y, const real t) noexcept {
          const auto c = centre(t);
          return (x - c[0]) / std::hypot(x - c[0], y - c[1]);
        },
        [centre](const real x, const real y, const real t) noexcept {
          const auto c = centre(t);
          return (y - c[1]) / std::hypot(x - c[0], y - c[1]);
        }) |
        or_die;
    const auto& active_rows = *contact;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    p.setLinearSolver(ctx, linear_solver, linear_solver_parameters) | or_die;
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
      if ((i == 1) && (final_moduli.has_value())) {
        setElasticModuli(ctx, p, 1, *final_moduli);
        setElasticModuli(ctx, p, 2, *final_moduli);
      }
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

  /*!
   * \brief a disc in contact with the upper left corner of the square, which
   * also belongs to a symmetry plane. The multipliers must not depend on the
   * strategies used to enforce both constraints.
   */
  static void checkSharedNode(Context& ctx, const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto compute_multipliers = [&](const Strategy symmetry_strategy,
                                         const Strategy contact_strategy) {
      // the disc only reaches the corner, with a normal closer to the x axis
      // than to the y axis
      constexpr auto xc = real{-1.5};
      constexpr auto yc = real{2.292};
      auto p = buildProblem(ctx, parameters, 8, 1, 1);
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", 1}}) |
          or_die;
      const auto fed = p.getFiniteElementDiscretization();
      auto symmetry = std::make_unique<ImposedNormalDisplacementConstraint>(
          fed, std::vector<size_type>{4},
          [](const real) noexcept { return real{}; });
      symmetry->setStrategy(symmetry_strategy);
      p.addBoundaryCondition(ctx, std::move(symmetry)) | or_die;
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          fed, std::vector<size_type>{3});
      contact->setStrategy(contact_strategy);
      auto& c = *contact;
      p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
      // the shared node is not known when the contact is added
      c.defineRigidBodyOuterSurface(
          ctx,
          [](const real x, const real y, const real) noexcept {
            return std::hypot(x - xc, y - yc) - 2;
          },
          [](const real x, const real y, const real) noexcept {
            return (x - xc) / std::hypot(x - xc, y - yc);
          },
          [](const real x, const real y, const real) noexcept {
            return (y - yc) / std::hypot(x - xc, y - yc);
          }) |
          or_die;
      p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
      p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                  {"RelativeTolerance", 1e-12},
                                  {"AbsoluteTolerance", 1e-14},
                                  {"MaximumNumberOfIterations", 10}}) |
          or_die;
      check(static_cast<bool>(p.solve(ctx, 0, 1)),
            "shared node: the resolution failed");
      check(c.getConstraintMatrix().Height() == 1,
            "shared node: invalid number of nodes in contact");
      auto lambda = mfem::Vector{};
      p.getConstraintMultipliers(ctx, lambda) | or_die;
      return lambda;
    };
    const auto reference = compute_multipliers(Strategy::LagrangeMultipliers,
                                               Strategy::LagrangeMultipliers);
    for (const auto& [symmetry_strategy, contact_strategy] :
         {std::pair{Strategy::Elimination, Strategy::LagrangeMultipliers},
          std::pair{Strategy::LagrangeMultipliers, Strategy::Elimination}}) {
      auto lambda = compute_multipliers(symmetry_strategy, contact_strategy);
      lambda -= reference;
      check(lambda.Normlinf() < 1e-8 * reference.Normlinf(),
            "shared node: invalid multipliers");
    }
  }  // end of checkSharedNode

  /*!
   * \brief the same contact is described twice, with different strategies. An
   * error must be reported, as the constraints are not independent.
   */
  static void checkRedundantConstraints(Context& ctx,
                                        const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto p = buildProblem(ctx, parameters, 4, 1, 1);
    for (const size_type i : {0, 1}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    auto contacts = std::vector<RigidBodyUnilateralContact*>{};
    for (const auto strategy :
         {Strategy::Elimination, Strategy::LagrangeMultipliers}) {
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          p.getFiniteElementDiscretization(), std::vector<size_type>{3});
      contact->setStrategy(strategy);
      contacts.push_back(contact.get());
      p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    }
    // the shared nodes are not known when the contacts are added
    for (auto* const contact : contacts) {
      contact->defineRigidBodyOuterSurface(
          ctx,
          [](const real, const real y, const real) noexcept {
            return 0.99 - y;
          },
          [](const real, const real, const real) noexcept { return 0; },
          [](const real, const real, const real) noexcept { return -1; }) |
          or_die;
    }
    p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", -1},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    check(!p.solve(ctx, 0, 1), "redundant constraints must be rejected");
    ctx.clearErrorMessages();
  }  // end of checkRedundantConstraints

  //! \brief compression of a cube whose size is one micrometre
  static void checkSmallElements(Context& ctx,
                                 const TestParameters& parameters) {
    constexpr auto length = real{1e-6};
    constexpr auto displacement = 1e-3 * length;
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed =
        construct<FiniteElementDiscretization>(
            ctx,
            std::make_shared<Mesh<false>>(mfem::Mesh::MakeCartesian3D(
                2, 2, 2, mfem::Element::HEXAHEDRON, length, length, length)),
            Parameters{{"FiniteElementFamily", "H1"},
                       {"FiniteElementOrder", 1},
                       {"UnknownsSize", 3}}) |
        or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "Tridimensional"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
        or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    setElasticModuli(ctx, p, 1, 1e11);
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const size_type i : {0, 1, 2}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    // the boundary 6 is the top of the cube
    auto constraint = std::make_unique<ImposedNormalDisplacementConstraint>(
        fed, std::vector<size_type>{6},
        [](const real) noexcept { return -displacement; });
    constraint->setStrategy(Strategy::LagrangeMultipliers);
    p.addBoundaryCondition(ctx, std::move(constraint)) | or_die;
    p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    check(static_cast<bool>(p.solve(ctx, 0, 1)),
          "small elements: the resolution failed");
    const auto& u = p.getUnknowns(ets);
    const auto& mesh = fed.getMesh<false>();
    const auto nv = mesh.GetNV();
    for (int n = 0; n != nv; ++n) {
      if (mesh.GetVertex(n)[2] > 0.99 * length) {
        check(std::abs(u[2 * nv + n] + displacement) < 1e-8 * displacement,
              "small elements: invalid displacement");
      }
    }
  }  // end of checkSmallElements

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
  // the linear solver is less precise than the non linear solver
  auto iterative = buildProblem(ctx, parameters, 8, 1e11, 1e11);
  checkContact(ctx, iterative, {{0.3, 2.95}, {0.3, 3.05}, {0.6, 2.9}}, 1e-6,
               "iterative linear solver", "GMRESSolver",
               {{"RelativeTolerance", 1e-4},
                {"AbsoluteTolerance", 0.},
                {"MaximumNumberOfIterations", 2000}});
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
               1e-2, "slight sliding", "UMFPackSolver", {});
  // the stiffness of the lower part of the square must not have any influence
  // on the precision
  auto stiff_support = buildProblem(ctx, parameters, 16, 1, 1e5);
  checkContact(ctx, stiff_support, {{0.3, 2.95}, {0.3, 3.05}, {0.6, 2.9}}, 1e-6,
               "stiff support", "UMFPackSolver", {});
  // same check if the stiffness decreases after the first time step
  auto softening = buildProblem(ctx, parameters, 16, 1e5, 1e5);
  checkContact(ctx, softening,
               {{0.3, 2.95}, {0.3, 2.9}, {0.3, 3.05}, {0.6, 2.9}}, 1e-6,
               "softening material", "UMFPackSolver", {}, 1);
  checkSharedNode(ctx, parameters);
  checkRedundantConstraints(ctx, parameters);
  checkSmallElements(ctx, parameters);
#endif /* MFEM_USE_SUITESPARSE */
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}
