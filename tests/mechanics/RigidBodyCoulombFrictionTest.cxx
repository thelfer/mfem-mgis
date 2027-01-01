/*!
 * \file   tests/mechanics/RigidBodyCoulombFrictionTest.cxx
 * \brief  This file tests the Coulomb friction between a block and a rigid
 * plane, resolved by the augmented Lagrangian law of the RigidBodyUnilateralContact
 * constraint. The contact and friction laws are checked at each node in contact and
 * at each time step. In 2D, the forces are also compared to the ones given by an
 * independent solver, a non linear Gauss-Seidel algorithm on the condensed problem,
 * whose results are hard coded in the test cases.
 *
 * Each case is run twice: once with the default prediction, and once with the
 * prediction policy enabled. The prediction is friction-aware (issue #593): the
 * saturated loads of the slipping nodes and the consistent friction tangent enter
 * the prediction system, with the friction state carried over from the previous
 * resolution. The final resolution is unaffected by the prediction, which only
 * provides the initial guess and the reference norm of the time step error
 * estimate: the two runs must agree on the unknowns at every time step, and the
 * contact and friction laws must be satisfied in both runs.
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <iostream>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("RigidBodyCoulombFrictionTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief in parallel, the elements are distributed in a cyclic way
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh(const int dimension) {
    auto m =
        dimension == 2
            ? mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL)
            : mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::HEXAHEDRON);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        partition[i] = i % mfem::Mpi::WorldSize();
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
#else  /* MFEM_USE_MPI */
    return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
  }  // end of buildMesh

  //! \brief description of a time step
  struct TimeStep {
    //! \brief displacement of the top of the block
    std::array<real, 3> displacement;
    //! \brief angle of the rigid plane, in 2D
    real angle = 0;
    //! \brief expected normal and tangential forces, if known
    std::array<real, 2> forces = {0, 0};
  };

  //! \brief description of a test case
  struct TestCase {
    int dimension;
    //! \brief elastic moduli
    real moduli;
    //! \brief friction coefficient, null if the contact is frictionless
    real friction_coefficient;
    std::string strategy;
    std::string method;
    std::vector<TimeStep> steps;
    //! \brief in 2D, the horizontal displacement of the right side follows
    //! the one of the top: the contact node at the bottom right corner has
    //! an essential degree of freedom
    bool lateral_boundary_condition = false;
  };

  template <bool parallel>
  static std::vector<std::vector<real>> checkFriction(
      Context& ctx,
      const TestParameters& parameters,
      const TestCase& c,
      const bool prediction) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto d = c.dimension;
    const auto getStep = [&c](const real t) -> const TimeStep& {
      return c.steps[std::max(std::lround(t), 1l) - 1];
    };
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, buildMesh<parallel>(d),
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", 1},
                                    {"UnknownsSize", d}}) |
                     or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed,
                 Parameters{{"Hypothesis",
                             d == 2 ? "PlaneStrain" : "Tridimensional"}}) |
             or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, c.moduli) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (int i = 0; i != d; ++i) {
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   fed, d == 2 ? 3 : 6, i,
                   [getStep, i](const real t) {
                     return getStep(t).displacement[i];
                   })) |
          or_die;
    }
    if (c.lateral_boundary_condition) {
      p.addBoundaryCondition(
          ctx,
          std::make_unique<UniformDirichletBoundaryCondition>(
              fed, 2, 0,
              [getStep](const real t) { return getStep(t).displacement[0]; })) |
          or_die;
    }
    // the rigid plane turns around the centre of the bottom of the block.
    // The constraint is built by the constructor taking the boundary
    // identifiers, the rigid body is provided with defineRigidBodyOuterSurface
    // and the friction model with setFrictionModel, the same parameters as
    // the constructor taking the parameters of the constraint, see issue #547
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    if (c.strategy == "LagrangeMultipliers") {
      contact->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    } else {
      // Elimination route: the friction bound reads the normal force from
      // the back-computed multiplier estimate, refreshed at each Newton step
      // from the residual of the current iterate, which makes the bound
      // self-consistent with the load it generates. The lagged estimate,
      // refreshed at the active-set iterations only, locked the held+slipping
      // state of the marginal corner node of the deep shear case into a
      // period-2 orbit. The parameter is
      // gone: the Newton-step refresh is the only behavior
      contact->setStrategySpecifications(
          mfem_mgis::StrategySpecifications{
              .strategy = mfem_mgis::Strategy::Elimination,
              .method =
                  mfem_mgis::defaultMethodOf(mfem_mgis::Strategy::Elimination),
              .method_parameters = mfem_mgis::Parameters{}});
    }
    if (c.friction_coefficient > 0) {
      contact->setFrictionModel(
          ctx,
          dict{{"Coulomb",
                dict{{"Method", c.method},
                     {"FrictionCoefficient", c.friction_coefficient}}}}) |
          or_die;
    }
    if (d == 2) {
      contact->defineRigidBodyOuterSurface(
          ctx,
          [getStep](const real x, const real y, const real t) {
            const auto a = getStep(t).angle;
            return std::cos(a) * y - std::sin(a) * (x - 0.5);
          },
          [getStep](const real, const real, const real t) {
            return -std::sin(getStep(t).angle);
          },
          [getStep](const real, const real, const real t) {
            return std::cos(getStep(t).angle);
          }) |
          or_die;
    } else {
      const auto zero = [](const real, const real, const real, const real) {
        return real{};
      };
      contact->defineRigidBodyOuterSurface(
          ctx,
          [](const real, const real, const real z, const real) { return z; },
          zero, zero,
          [](const real, const real, const real, const real) {
            return real{1};
          }) |
          or_die;
    }
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    if (c.strategy == "Elimination") {
      // the elimination of the multi-point constraints requires its own
      // linear solver when the main one is iterative: the symmetric
      // multiplier-free route of the friction (issue #588) uses it, the
      // LagrangeMultipliers route ignores it
      setEliminationLinearSolver(may_abort, ctx, p, parameters);
    }
    // the relative tolerance can be overridden through the command line.
    // The default is 1e-5 for the monolithic Karush-Kuhn-Tucker system: it
    // converges quadratically and the tolerance study (§15.9) has shown
    // that 1e-5 is the practical floor of the physical checks (forces at
    // 1e-6, laws at 1e-7), with ~1.6x fewer internal solves than 1e-10.
    // The Elimination route requires a tighter tolerance (§15.11): its
    // friction bound reads the back-computed multiplier estimates, whose
    // error is proportional to the Newton tolerance, and the Coulomb bound
    // check at the slipping nodes fails by the amount of that error
    const auto rel_tol = parameters.relative_tolerance > 0
                             ? parameters.relative_tolerance
                             : (c.strategy == "Elimination" ? real{1e-8}
                                                            : real{1e-5});
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", rel_tol},
                                {"AbsoluteTolerance", 1e-14 * c.moduli},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    // the prediction policy: the friction-aware prediction of issue #593 is
    // checked against the default prediction, the final resolution being
    // unaffected by the prediction
    if (prediction) {
      p.setPredictionPolicy(
          {.strategy =
               mfem_mgis::PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    }
    // degrees of freedom and positions of the nodes of the contact boundary
    auto& implementation = p.template getImplementation<parallel>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        d, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = GridFunction<parallel>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    auto nodes = std::vector<std::array<int, 3>>{};
    auto is_prescribed = std::vector<bool>(positions.Size(), false);
    for (int n = 0; n != fespace.GetNDofs(); ++n) {
      auto dofs = std::array<int, 3>{};
      for (int i = 0; i != d; ++i) {
        dofs[i] = fespace.DofToVDof(n, i);
        if constexpr (parallel) {
          dofs[i] = fespace.GetLocalTDofNumber(dofs[i]);
        }
      }
      // the node whose horizontal displacement is prescribed is not checked
      const auto prescribed = c.lateral_boundary_condition && (dofs[0] >= 0) &&
                              (std::abs(positions[dofs[0]] - 1) < 1e-12);
      if (prescribed) {
        is_prescribed[dofs[0]] = true;
      }
      if ((dofs[0] >= 0) && (std::abs(positions[dofs[d - 1]]) < 1e-12) &&
          (!prescribed)) {
        nodes.push_back(dofs);
      }
    }
    auto u0 = mfem::Vector(positions.Size());
    u0 = 0.0;
    // history of the unknowns, one snapshot per time step, compared between
    // the default prediction and the friction-aware prediction
    auto history = std::vector<std::vector<real>>{};
    for (std::size_t i = 0; i != c.steps.size(); ++i) {
      const auto& step = c.steps[i];
      const auto solved = p.solve(ctx, static_cast<real>(i), 1);
      if (!solved) {
        std::cerr << "RigidBodyCoulombFrictionTest: the resolution failed"
                  << " (dimension " << d << ", moduli " << c.moduli << ", mu "
                  << c.friction_coefficient << ", strategy " << c.strategy
                  << ", method " << c.method << ", prediction " << prediction
                  << ", step " << i << ": " << ctx.getErrorMessage() << ")"
                  << std::endl;
      }
      check(static_cast<bool>(solved), "the resolution failed");
      const auto& u = p.getUnknowns(ets);
      auto nodal_forces = mfem::Vector(u.Size());
      implementation.Mult(u, nodal_forces);
      // normal of the rigid plane
      auto normal = mfem::Vector(d);
      normal = 0.0;
      normal[0] = -std::sin(step.angle);
      normal[d - 1] = std::cos(step.angle);
      const auto eps = real{1e-7};
      auto success = true;
      // the friction does not modify an imposed displacement
      for (int j = 0; c.lateral_boundary_condition && (j != u.Size()); ++j) {
        if (is_prescribed[j]) {
          success = success && (std::abs(u[j] - step.displacement[0]) < eps);
        }
      }
      real total_forces[2] = {0, 0};
      for (const auto& dofs : nodes) {
        auto position = mfem::Vector(d);
        auto slip = mfem::Vector(d);
        auto force = mfem::Vector(d);
        for (int j = 0; j != d; ++j) {
          position[j] = positions[dofs[j]] + u[dofs[j]];
          slip[j] = u[dofs[j]] - u0[dofs[j]];
          force[j] = nodal_forces[dofs[j]] / c.moduli;
        }
        if (d == 2) {
          position[0] -= 0.5;
        }
        const auto gap = position * normal;
        const auto normal_force = force * normal;
        slip.Add(-(slip * normal), normal);
        force.Add(-normal_force, normal);
        total_forces[0] += normal_force;
        total_forces[1] += force[0];
        // contact
        success = success && (gap > -eps) && (normal_force > -eps) &&
                  ((gap < eps) || (normal_force < eps));
        // friction
        const auto bound = c.friction_coefficient * normal_force;
        success = success && (force.Norml2() < bound + eps);
        if (const auto s = slip.Norml2(); s > eps) {
          force.Add(bound / s, slip);
          success = success && (force.Norml2() < 10 * eps);
        }
      }
      check(isTrueOnAllProcesses(fed, success),
            "the contact and friction laws are not satisfied");
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, total_forces, 2,
                      mfem::MPITypeMap<real>::mpi_type, MPI_SUM,
                      MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      for (int j = 0; (step.forces[0] > 0) && (j != 2); ++j) {
        check(std::abs(total_forces[j] - step.forces[j]) < 1e-6,
              "invalid force");
      }
      u0 = u;
      p.update(ctx) | or_die;
      history.emplace_back(u.Size());
      for (mfem_mgis::size_type j = 0; j != u.Size(); ++j) {
        history.back()[j] = u[j];
      }
    }
    return history;
  }  // end of checkFriction

  //! \brief run a case with the default prediction and with the friction-aware
  //! prediction, and check that the two runs agree on the unknowns at every
  //! time step: the prediction is friction-aware (issue #593), but the final
  //! resolution is unaffected by it, since it initializes the friction state
  //! from the beginning-of-step state and overwrites the prediction
  template <bool parallel>
  static void checkFrictionPair(Context& ctx,
                                const TestParameters& parameters,
                                const TestCase& c) {
    const auto u_default = checkFriction<parallel>(ctx, parameters, c, false);
    const auto u_predicted = checkFriction<parallel>(ctx, parameters, c, true);
    auto success = true;
    for (std::size_t i = 0; i != u_default.size(); ++i) {
      auto d = real{};
      for (std::size_t j = 0; j != u_default[i].size(); ++j) {
        d = std::max(d, std::abs(u_default[i][j] - u_predicted[i][j]));
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // the meshes are built on MPI_COMM_WORLD, see buildMesh
        MPI_Allreduce(MPI_IN_PLACE, &d, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_MAX, MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      // the two runs converge along different Newton paths: their solutions
      // differ at the level of the Newton tolerance, see the relative
      // tolerance of the route
      success = success && (d < 1e-6);
    }
    check(success, "the friction-aware prediction changes the solution");
  }  // end of checkFrictionPair

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    // strategies and methods. The acceptance route of the friction
    // reproduction is LagrangeMultipliers: the monolithic multipliers of the
    // coupled system are the faithful reproduction of the Code_Aster R5.03.52
    // algorithm, and they are what resolves the
    // exact-saturation front. The Elimination strategy is the symmetric
    // multiplier-free route (issue #588): the reduced system has no
    // multiplier unknown and is symmetric positive definite, hence solvable
    // by CG and BoomerAMG, at the price of the back-computed normal-force
    // estimates which drive the release criterion and the friction bound at
    // the marginal nodes. The route is selected through
    // --constraint-strategy; the lagged estimate locked the marginal nodes
    // of the shear front into a period-2 orbit, the Newton-step refresh is
    // the only behavior
    auto methods = std::vector<std::array<std::string, 2>>{};
    if (std::string_view{parameters.constraint_strategy} == "Elimination") {
      methods.push_back({"Elimination", "AugmentedLagrangian"});
    } else {
      methods.push_back({"LagrangeMultipliers", "AugmentedLagrangian"});
    }
    // the block is pressed, sheared until it slips, and sheared in the
    // opposite direction. The expected forces are given by a non linear
    // Gauss-Seidel algorithm on the condensed problem
    const auto steps_2d = std::vector<TimeStep>{
        {.displacement = {0, -0.01}, .forces = {0.0275886, 0}},
        {.displacement = {0.002, -0.01}, .forces = {0.0275864, -0.00135722}},
        {.displacement = {0.02, -0.01}, .forces = {0.0275466, -0.00826398}},
        {.displacement = {0, -0.01}, .forces = {0.0275294, 0.00531239}}};
    for (const auto& [strategy, method] : methods) {
      checkFrictionPair<parallel>(ctx, parameters,
                                  {.dimension = 2,
                                   .moduli = 1,
                                   .friction_coefficient = 0.3,
                                   .strategy = strategy,
                                   .method = method,
                                   .steps = steps_2d});
      // some nodes slip and then stick again during the same time step
      checkFrictionPair<parallel>(ctx, parameters,
                                  {.dimension = 2,
                                   .moduli = 1,
                                   .friction_coefficient = 0.05,
                                   .strategy = strategy,
                                   .method = method,
                                   .steps = {{.displacement = {0.005, -0.01},
                                              .forces = {0.027128, -0.0013564}},
                                             {.displacement = {0.005, -0.02},
                                              .forces = {0.0544408, -0.00109605}},
                                             {.displacement = {0.005, -0.005},
                                              .forces = {0.0135233, -0.000410395}},
                                             {.displacement = {-0.02, -0.01},
                                              .forces = {0.027128, 0.0013564}}}});
      // the rigid plane turns, so the normals change at each time step
      for (const auto mu : {real{0}, real{0.3}}) {
        checkFrictionPair<parallel>(
            ctx, parameters,
            {.dimension = 2,
             .moduli = 1,
             .friction_coefficient = mu,
             .strategy = strategy,
             .method = method,
             .steps = {{.displacement = {0, -0.1}},
                       {.displacement = {0, -0.1}, .angle = 0.08},
                       {.displacement = {0, -0.1}, .angle = 0.16}}});
      }
      // the direction of the slip changes
      checkFrictionPair<parallel>(
          ctx, parameters,
          {.dimension = 3,
           .moduli = 1,
           .friction_coefficient = 0.3,
           .strategy = strategy,
           .method = method,
           .steps = {{.displacement = {0, 0, -0.01}},
                     {.displacement = {0.004, 0.002, -0.01}},
                     {.displacement = {0.002, 0.01, -0.01}},
                     {.displacement = {0, 0, -0.01}}}});
      if (strategy == "Elimination") {
        checkFrictionPair<parallel>(ctx, parameters,
                                    {.dimension = 2,
                                     .moduli = 1e11,
                                     .friction_coefficient = 0.3,
                                     .strategy = strategy,
                                     .method = method,
                                     .steps = steps_2d});
      }
      // a Dirichlet boundary touches the contact: the contact node at the
      // bottom right corner has an essential degree of freedom, which must
      // not receive the friction force. The case is two dimensional by
      // construction
      checkFrictionPair<parallel>(
          ctx, parameters,
          {.dimension = 2,
           .moduli = 1,
           .friction_coefficient = 0.3,
           .strategy = strategy,
           .method = method,
           .steps = {{.displacement = {0, -0.01}},
                     {.displacement = {0.005, -0.01}},
                     {.displacement = {0.02, -0.01}}},
           .lateral_boundary_condition = true});
    }
    // the interior point resolution of the Coulomb friction law (issue
    // #599): the friction forces are the
    // unknowns of the extended coupled system, resolved by the log-barrier
    // homotopy of the ball section of the cone. The physics is the same as
    // the augmented Lagrangian route: the same reference forces and the
    // same per-node checks. The coupled system requires a direct solver, which
    // is not the case of the runs dedicated to the elimination
    if (std::string_view{parameters.constraint_strategy} == "Elimination") {
      return;
    }
    checkFrictionPair<parallel>(ctx, parameters,
                                {.dimension = 2,
                                 .moduli = 1,
                                 .friction_coefficient = 0.3,
                                 .strategy = "LagrangeMultipliers",
                                 .method = "InteriorPoint",
                                 .steps = steps_2d});
    // some nodes slip and then stick again during the same time step
    checkFrictionPair<parallel>(
        ctx, parameters,
        {.dimension = 2,
         .moduli = 1,
         .friction_coefficient = 0.05,
         .strategy = "LagrangeMultipliers",
         .method = "InteriorPoint",
         .steps = {
             {.displacement = {0.005, -0.01}, .forces = {0.027128, -0.0013564}},
             {.displacement = {0.005, -0.02},
              .forces = {0.0544408, -0.00109605}},
             {.displacement = {0.005, -0.005},
              .forces = {0.0135233, -0.000410395}},
             {.displacement = {-0.02, -0.01},
              .forces = {0.027128, 0.0013564}}}});
    // the convergence shall not depend on the units
    checkFrictionPair<parallel>(ctx, parameters,
                                {.dimension = 2,
                                 .moduli = 1e11,
                                 .friction_coefficient = 0.3,
                                 .strategy = "LagrangeMultipliers",
                                 .method = "InteriorPoint",
                                 .steps = steps_2d});
    // a contact node has an essential degree of freedom
    checkFrictionPair<parallel>(ctx, parameters,
                                {.dimension = 2,
                                 .moduli = 1,
                                 .friction_coefficient = 0.3,
                                 .strategy = "LagrangeMultipliers",
                                 .method = "InteriorPoint",
                                 .steps = {{.displacement = {0, -0.01}},
                                           {.displacement = {0.005, -0.01}},
                                           {.displacement = {0.02, -0.01}}},
                                 .lateral_boundary_condition = true});
    // the direction of the slip changes
    checkFrictionPair<parallel>(
        ctx, parameters,
        {.dimension = 3,
         .moduli = 1,
         .friction_coefficient = 0.3,
         .strategy = "LagrangeMultipliers",
         .method = "InteriorPoint",
         .steps = {{.displacement = {0, 0, -0.01}},
                   {.displacement = {0.004, 0.002, -0.01}},
                   {.displacement = {0.002, 0.01, -0.01}},
                   {.displacement = {0, 0, -0.01}}}});
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    execute<true>(ctx, parameters);
#endif /* MFEM_USE_MPI */
  } else {
    execute<false>(ctx, parameters);
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}
