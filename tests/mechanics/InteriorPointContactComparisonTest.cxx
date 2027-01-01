/*!
 * \file   tests/mechanics/InteriorPointContactComparisonTest.cxx
 * \brief  This file compares the interior point resolutions of the contact
 * with friction to the augmented Lagrangian method, on small problems which
 * differ by the units, the orientation of the function which describes the
 * body, its shape, its motion and the boundary conditions of the nodes in
 * contact
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <memory>
#include <tuple>
#include <string>
#include <vector>
#include <cstdlib>
#include <iostream>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief description of the body
  struct Body {
    //! \brief radius of the body, or zero for a half-plane
    real radius = 0;
    //! \brief true if the structure is inside the circle
    bool hollow = false;
    //! \brief center of the circle, or point of the boundary of the half-plane
    std::array<real, 2> center = {0.5, 0};
  };

  //! \brief description of a problem. The displacements and the dimensions of
  //! the body are relative to the size of the block, meshed by 8 by 8 elements
  struct Problem {
    //! \brief name of the problem
    std::string name;
    //! \brief displacements of the top of the block, for each time step
    std::vector<std::array<real, 2>> displacements;
    //! \brief description of the body
    Body body = {};
    //! \brief vertical displacement of the body at the end of the first step
    real body_displacement = 0;
    //! \brief if not null, angular velocity of a half-plane which turns about
    //! the point `body.center`
    real angular_velocity = 0;
    //! \brief Lame coefficients
    real modulus = 1;
    //! \brief size of the block
    real size = 1;
    //! \brief factor on the function which describes the body
    real factor = 1;
    //! \brief if true, the horizontal displacement is imposed on the left
    //! boundary, and not on the top
    bool symmetry = false;
    //! \brief if true, the displacements are predicted
    bool prediction = false;
    //! \brief length of the structure, relative to its height. A structure
    //! which is longer than high is held by its left boundary, and not by its
    //! top
    int length = 1;
    //! \brief if true, the material is hyperelastic: the Newton iterations do
    //! not give the exact balance of the forces
    bool finite_strain = false;
    //! \brief relative tolerance of the Newton iterations
    real relative_tolerance = 1e-9;
    //! \brief largest difference with the reference solution
    real tolerance = 1e-7;
    /*! \brief friction coefficient: zero is the frictionless limit, where
     * the interior point contact resolution resolves the d = 1 cone of the
     * normal complementarity and the reference is the frictionless augmented
     * Lagrangian contact, left without friction model */
    real friction_coefficient = 0.3;
  };

  /*!
   * \return the displacements at the end of each time step, relative to the
   * size of the block, followed by the reaction of the contact, relative to the
   * modulus and to the size. A failure of the resolution stops the computation
   * \param[in] ctx: execution context
   * \param[in] parameters: parameters of the test
   * \param[in] problem: description of the problem
   * \param[in] method: resolution method of the contact
   */
  template <bool parallel>
  static std::vector<mfem::Vector> resolve(Context& ctx,
                                           const TestParameters& parameters,
                                           const Problem& problem,
                                           const std::string& method) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto is_slender = problem.length != 1;
    auto smesh = mfem::Mesh::MakeCartesian2D(
        is_slender ? problem.length : 8, is_slender ? 2 : 8,
        mfem::Element::QUADRILATERAL, false, problem.length * problem.size,
        problem.size);
    auto mesh = [&smesh] {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, smesh);
      }
#endif /* MFEM_USE_MPI */
      if constexpr (!parallel) {
        return std::make_shared<Mesh<false>>(smesh);
      }
    }();
    auto fed = construct<FiniteElementDiscretization>(
                   ctx, mesh,
                   Parameters{{"FiniteElementFamily", "H1"},
                              {"FiniteElementOrder", 1},
                              {"UnknownsSize", 2}}) |
               or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
             or_die;
    p.addBehaviourIntegrator(
        ctx, "Mechanics", 1, parameters.library,
        problem.finite_strain ? "NeoHookeanElasticity" : parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus",
                                           problem.modulus) |
          or_die;
      if (problem.finite_strain) {
        mgis::behaviour::setMaterialProperty(ctx, *s, "PoissonRatio", 0.3) |
            or_die;
      } else {
        mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                             problem.modulus) |
            or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    const auto l = problem.size;
    for (int i = 0; i != 2; ++i) {
      if ((i == 0) && (problem.symmetry)) {
        p.addBoundaryCondition(
            ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                     fed, 4, 0, [](const real) { return real{}; })) |
            or_die;
        continue;
      }
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   fed, is_slender ? 4 : 3, i,
                   [&problem, i, l](const real t) {
                     const auto n = std::max(std::lround(t), 1l);
                     return l * problem.displacements[n - 1][i];
                   })) |
          or_die;
    }
    // vector from the center of the body
    const auto position = [&problem, l](const real x, const real y,
                                        const real t) {
      const auto& c = problem.body.center;
      return std::array{
          x - l * c[0],
          y - l * (c[1] + std::min(t, real{1}) * problem.body_displacement)};
    };
    const auto gradient = [&problem, position](const int i, const real x,
                                               const real y, const real t) {
      if (problem.body.radius == real{}) {
        return i == 0 ? real{} : problem.factor;
      }
      const auto r = position(x, y, t);
      const auto s = problem.body.hollow ? -problem.factor : problem.factor;
      return s * r[i] / std::hypot(r[0], r[1]);
    };
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    contact->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    // the frictionless reference: the augmented Lagrangian resolution of a
    // contact left without friction model. A zero coefficient with the
    // InteriorPointContact resolution is the frictionless limit of the
    // interior point machinery: the d = 1 cone of the normal complementarity
    const auto frictionless = (problem.friction_coefficient == 0.0) &&
                              (method == "AugmentedLagrangian");
    if (!frictionless) {
      contact->setFrictionModel(
          ctx, dict{{"Coulomb", dict{{"Method", method},
                                     {"FrictionCoefficient",
                                      problem.friction_coefficient}}}}) |
          or_die;
    }
    if (problem.angular_velocity != real{}) {
      const auto center = tfel::math::makeTVector2D(l * problem.body.center[0],
                                                    l * problem.body.center[1]);
      contact->defineRigidBody(
          ctx, std::make_unique<LineRigidBody2D>(
                   center, tfel::math::makeTVector2D(0, 1),
                   RigidBodyMotion2D(center, tfel::math::makeTVector2D(0, 0), 0,
                                     problem.angular_velocity))) |
          or_die;
    } else {
      contact->defineRigidBodyOuterSurface(
          ctx,
          [&problem, position, l](const real x, const real y, const real t) {
            const auto r = position(x, y, t);
            if (problem.body.radius == real{}) {
              return problem.factor * r[1];
            }
            const auto distance =
                std::hypot(r[0], r[1]) - l * problem.body.radius;
            return problem.body.hollow ? -problem.factor * distance
                                       : problem.factor * distance;
          },
          [gradient](const real x, const real y, const real t) {
            return gradient(0, x, y, t);
          },
          [gradient](const real x, const real y, const real t) {
            return gradient(1, x, y, t);
          }) |
          or_die;
    }
    const auto& c = *contact;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(
        ctx, {{"VerbosityLevel", 0},
              {"RelativeTolerance", problem.relative_tolerance},
              {"AbsoluteTolerance", 1e-14 * problem.modulus * problem.size},
              {"MaximumNumberOfIterations", 20}}) |
        or_die;
    if (problem.prediction) {
      p.setPredictionPolicy(
          {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    }
    auto states = std::vector<mfem::Vector>{};
    for (std::size_t i = 0; i != problem.displacements.size(); ++i) {
      if (!p.solve(ctx, static_cast<real>(i), 1)) {
        std::cerr << problem.name << ", " << method << ", time step " << i + 1
                  << ": the resolution failed\n";
        break;
      }
      const auto& u = p.getUnknowns(ets);
      auto multipliers = mfem::Vector{};
      // there is no multiplier with the InteriorPointContact method
      std::ignore = p.getConstraintMultipliers(ctx, multipliers);
      auto reaction = c.computeContactReaction(multipliers, u);
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, reaction.GetData(), reaction.Size(),
                      mfem::MPITypeMap<real>::mpi_type, MPI_SUM,
                      MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      auto& state = states.emplace_back(u.Size() + reaction.Size());
      for (int j = 0; j != u.Size(); ++j) {
        state[j] = u[j] / problem.size;
      }
      for (int j = 0; j != reaction.Size(); ++j) {
        state[u.Size() + j] = reaction[j] / (problem.modulus * problem.size);
      }
      p.update(ctx) | or_die;
    }
    return states;
  }  // end of resolve

  /*!
   * \return true if the interior point method and the augmented Lagrangian
   * method give the same solution
   * \param[in] ctx: execution context
   * \param[in] parameters: parameters of the test
   * \param[in] problem: description of the problem
   * \param[in] method: name of the interior point method
   */
  template <bool parallel>
  static bool compare(Context& ctx,
                      const TestParameters& parameters,
                      const Problem& problem,
                      const std::string& method) {
    const auto reference =
        resolve<parallel>(ctx, parameters, problem, "AugmentedLagrangian");
    const auto solution = resolve<parallel>(ctx, parameters, problem, method);
    auto error = real{};
    for (std::size_t i = 0; i != solution.size(); ++i) {
      auto difference = solution[i];
      difference -= reference.at(i);
      error = std::max(error, static_cast<real>(difference.Normlinf()));
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &error, 1, mfem::MPITypeMap<real>::mpi_type,
                    MPI_MAX, MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    const auto success = (solution.size() == problem.displacements.size()) &&
                         (error < problem.tolerance);
    std::cout << problem.name << ", " << method << ": difference " << error
              << (success ? "" : " (failure)") << '\n';
    return success;
  }  // end of compare

  template <bool parallel>
  static bool execute(Context& ctx, const TestParameters& parameters) {
    using Displacements = std::vector<std::array<real, 2>>;
    // the block is pressed, sheared until it slips, and sheared backward
    const auto shear =
        Displacements{{0, -0.01}, {0.002, -0.01}, {0.02, -0.01}, {0, -0.01}};
    const auto units = std::vector<Problem>{
        {.name = "steel, metre", .displacements = shear, .modulus = 2e11},
        {.name = "steel, small block",
         .displacements = shear,
         .modulus = 2e11,
         .size = 1e-3},
        {.name = "large block",
         .displacements = shear,
         .modulus = 1e-3,
         .size = 1e3}};
    const auto problems = std::vector<Problem>{
        {.name = "body moved into a structure at rest",
         .displacements = {{0, 0}},
         .body_displacement = 0.01},
        // the velocity of the body depends on the position of the nodes
        {.name = "turning body",
         .displacements = {{0, -0.02}, {0.02, -0.02}, {0.04, -0.02}},
         .angular_velocity = 0.02},
        // the gap of the nodes, which is not a linear function, is less precise
        // than the balance of the forces
        {.name = "loose tolerance",
         .displacements = {{0, -0.05}, {0.1, -0.05}, {0.1, -0.1}},
         .body = {.radius = 0.3, .center = {0.45, -0.3}},
         .relative_tolerance = 1e-3},
        {.name = "prediction", .displacements = shear, .prediction = true},
        // a prediction which ignores the contact would release the whole
        // compression of the block
        {.name = "prediction, finite strain",
         .displacements = {{0, -0.05}, {0, -0.1}, {0.02, -0.15}, {0.04, -0.2}},
         .body = {.radius = 1, .center = {0.5, -1}},
         .prediction = true,
         .finite_strain = true},
        {.name = "taking off", .displacements = {{0, -0.01}, {0, 0.01}}},
        // the displacements are much larger than the deformations
        {.name = "sliding over a long distance",
         .displacements = {{0, -1e-7}, {0.1, -1e-7}, {0, -1e-7}},
         .tolerance = 1e-12},
        // the forces are not in balance when the first criterion is satisfied,
        // as the imposed displacement is much larger than the deformations
        {.name = "sliding over a long distance, finite strain",
         .displacements = {{0, -1e-4}, {0.2, -1e-4}},
         .finite_strain = true,
         .relative_tolerance = 1e-4,
         .tolerance = 1e-8},
        // the deformations are much smaller than the displacements and than the
        // gaps
        {.name = "slender structure",
         .displacements = {{0, -0.1}, {0.02, -0.1}},
         .body = {.radius = 1, .center = {45, -1}},
         .length = 50,
         .tolerance = 1e-9},
        // the precision of the contact laws is relative to the deformations
        {.name = "sliding much larger than the deformations",
         .displacements = {{0, -1e-4}, {0.2, -1e-4}},
         .tolerance = 1e-11},
        // the slips are not linear functions of the displacements
        {.name = "sliding on a convex body, finite strain",
         .displacements = {{0, -0.05}, {0.1, -0.05}, {0.2, -0.06}},
         .body = {.radius = 0.6, .center = {0.5, -0.6}},
         .finite_strain = true,
         .relative_tolerance = 1e-4,
         .tolerance = 1e-7},
        {.name = "symmetry",
         .displacements = {{0, -0.01}, {0, -0.02}},
         .symmetry = true},
        {.name = "distant body",
         .displacements = {{0, -2.01}},
         .body = {.center = {0.5, -2}}},
        {.name = "negative outside the body",
         .displacements = {{0, -0.01}, {0.01, -0.01}},
         .body = {.center = {0.5, -0.005}},
         .factor = -1},
        {.name = "convex body",
         .displacements = {{0, -0.02}, {0.01, -0.02}},
         .body = {.radius = 1, .center = {0.5, -1}},
         .factor = -1},
        {.name = "concave body",
         .displacements = {{0.3, 0}},
         .body = {.radius = 1.2, .hollow = true, .center = {0.5, 1.15}}},
        // the frictionless limit (mu = 0): the d = 1 cone of the interior
        // point contact resolution, compared to the frictionless augmented
        // Lagrangian contact, left without friction model
        {.name = "frictionless contact",
         .displacements = {{0, 0}},
         .body_displacement = 0.01,
         .friction_coefficient = 0},
        {.name = "frictionless sliding",
         .displacements = {{0, -0.01}, {0.02, -0.01}},
         .friction_coefficient = 0}};
    auto success = true;
    for (const auto& p : units) {
      success =
          compare<parallel>(ctx, parameters, p, "InteriorPoint") && success;
      success = compare<parallel>(ctx, parameters, p, "InteriorPointContact") &&
                success;
    }
    for (const auto& p : problems) {
      success = compare<parallel>(ctx, parameters, p, "InteriorPointContact") &&
                success;
    }
    return success;
  }  // end of execute

}  // namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  const auto success = [&ctx, &parameters] {
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      return execute<true>(ctx, parameters);
    }
#endif /* MFEM_USE_MPI */
    return execute<false>(ctx, parameters);
  }();
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main
