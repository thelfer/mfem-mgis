/*!
 * \file   tests/mechanics/PredictionFrictionTest.cxx
 * \brief  Checks that the friction-aware prediction of a Coulomb friction
 * problem finds the correct solution: the Newton algorithm converges
 * immediately at a time step at constant load following a slipping step.
 *
 * The problem is a block in unilateral contact with Coulomb friction on a
 * rigid foundation: it is pressed onto the foundation during the first time
 * step, sheared during the second one until some nodes slip, and held at
 * constant load during the third one. The prediction policy is enabled: the
 * prediction is friction-aware (issue #593), the saturated loads of the
 * slipping nodes and the consistent friction tangent entering the prediction
 * system with the friction state carried over from the previous resolution.
 *
 * At the constant-load step the state at the beginning of the step is in
 * equilibrium: the friction-aware prediction finds it and the Newton
 * algorithm converges at the first iteration. Before the fix of issue #593
 * the residual of the prediction was cancelled down to round-off by the
 * friction loads, the reference norm was set to that round-off-level value
 * and the convergence goal became unreachable: the step was declared
 * non-converged although the solution had been reached. This test is the
 * regression check of that failure.
 *
 * The contact and friction laws are checked at each contacted node at each
 * time step, and the state at the constant-load step is checked to be the
 * state at the end of the slipping step: a constant load does not move the
 * equilibrium.
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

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
      mgis::raise("PredictionFrictionTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief in parallel, the elements are distributed in a cyclic way
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh() {
    auto m = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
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

  //! \brief displacement of the top of the block: press ramps during [0, 1],
  //! the shear ramps during [1, 2] until some nodes slip, and both are held
  //! during [2, 3]
  struct PrescribedMotion {
    //! \brief vertical displacement: the block is pressed onto the foundation
    real press;
    //! \brief horizontal displacement: the top of the block is sheared
    real shear;
  };  // end of struct PrescribedMotion

  static PrescribedMotion motionAt(const real t) {
    if (t <= 1) {
      return {.press = -0.05 * t, .shear = 0};
    }
    if (t <= 2) {
      return {.press = -0.05, .shear = 0.2 * (t - 1)};
    }
    return {.press = -0.05, .shear = 0.2};
  }  // end of motionAt

  template <bool parallel>
  static void checkPredictionFriction(Context& ctx,
                                      const TestParameters& parameters) {
    using namespace mfem_mgis;
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                          ctx, buildMesh<parallel>(),
                          Parameters{{"FiniteElementFamily", "H1"},
                                     {"FiniteElementOrder", 1},
                                     {"UnknownsSize", 2}}) |
                      or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
             or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, real{1}) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the top of the block is prescribed: pressed down during the first time
    // step, sheared during the second one and held during the third one. The
    // block is held by the contact and by the friction of the foundation: no
    // other boundary condition is required
    for (int i = 0; i != 2; ++i) {
      p.addBoundaryCondition(
          ctx,
          std::make_unique<UniformDirichletBoundaryCondition>(
              fed, 3, i,
              [i](const real t) {
                const auto mo = motionAt(t);
                return i == 0 ? mo.shear : mo.press;
              })) |
          or_die;
    }
    // the contact is prescribed on the bottom boundary of the block, which
    // lies on the rigid plane y = 0, with Coulomb friction, enforced by
    // Lagrange multipliers: the multipliers of the coupled system are the
    // exact contact forces
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    contact->setStrategy(Strategy::LagrangeMultipliers);
    contact->setFrictionModel(
        ctx,
        dict{{"Coulomb",
              dict{{"FrictionCoefficient", 0.3}}}}) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        ctx, [](const real, const real y, const real) { return y; },
        [](const real, const real, const real) { return real{0}; },
        [](const real, const real, const real) { return real{1}; }) |
        or_die;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    // the friction-aware prediction of issue #593 is enabled
    p.setPredictionPolicy(
        {.strategy = PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION});
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-8},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 30}}) |
        or_die;
    // degrees of freedom and positions of the nodes of the contact boundary
    auto& implementation = p.template getImplementation<parallel>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = GridFunction<parallel>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    auto nodes = std::vector<std::array<int, 2>>{};
    for (int n = 0; n != fespace.GetNDofs(); ++n) {
      auto dofs = std::array<int, 2>{};
      for (int i = 0; i != 2; ++i) {
        dofs[i] = fespace.DofToVDof(n, i);
        if constexpr (parallel) {
          dofs[i] = fespace.GetLocalTDofNumber(dofs[i]);
        }
      }
      if ((dofs[0] >= 0) && (std::abs(positions[dofs[1]]) < 1e-12)) {
        nodes.push_back(dofs);
      }
    }
    // the state at the end of the slipping step, compared to the state at the
    // end of the constant-load step
    auto u_slip = mfem::Vector{};
    constexpr const auto nbsteps = size_type{3};
    for (size_type i = 0; i != nbsteps; ++i) {
      const auto t = static_cast<real>(i);
      const auto dt = real{1};
      const auto r = p.solve(ctx, t, dt);
      if (!r.status) {
        std::cerr << "PredictionFrictionTest: the resolution failed at step "
                  << i << ": " << ctx.getErrorMessage() << std::endl;
      }
      check(static_cast<bool>(r.status), "the resolution failed");
      // the contact and the friction laws at each contacted node
      const auto& u = p.getUnknowns(ets);
      auto nodal_forces = mfem::Vector(u.Size());
      implementation.Mult(u, nodal_forces);
      auto normal = mfem::Vector(2);
      normal = 0.0;
      normal[1] = 1.0;
      const auto eps = real{1e-7};
      auto success = true;
      for (const auto& dofs : nodes) {
        auto position = mfem::Vector(2);
        auto force = mfem::Vector(2);
        for (int j = 0; j != 2; ++j) {
          position[j] = positions[dofs[j]] + u[dofs[j]];
          force[j] = nodal_forces[dofs[j]];
        }
        const auto gap = position * normal;
        const auto normal_force = force * normal;
        // contact: no penetration, non-negative normal force, complementarity
        success = success && (gap > -eps) && (normal_force > -eps) &&
                  ((gap < eps) || (normal_force < eps));
        // friction: the tangential force is bounded by the Coulomb bound
        auto tangential = force;
        tangential.Add(-(tangential * normal), normal);
        const auto bound = real{0.3} * normal_force;
        success = success && (tangential.Norml2() < bound + eps);
      }
      check(isTrueOnAllProcesses(fed, success),
            "the contact and friction laws are not satisfied");
      if (i + 1 == 2) {
        u_slip = u;
      }
      // at the constant-load step the state at the beginning of the step is
      // in equilibrium: the friction-aware prediction finds it and the Newton
      // algorithm converges immediately. This is the regression check of the
      // round-off-level reference norm of issue #593: before the fix the step
      // was declared non-converged
      if (i + 1 == 3) {
        check(r.iterations == 0,
              "the prediction does not find the equilibrium at the "
              "constant-load step (Newton iterations: " +
                  std::to_string(r.iterations) + ")");
      }
      p.update(ctx) | or_die;
    }
    // a constant load does not move the equilibrium: the state at the end of
    // the constant-load step is the state at the end of the slipping step
    const auto& u = p.getUnknowns(ets);
    auto d = real{};
    for (int j = 0; j != u.Size(); ++j) {
      d = std::max(d, std::abs(u[j] - u_slip[j]));
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &d, 1, mfem::MPITypeMap<real>::mpi_type,
                    MPI_MAX, MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    check(d < 1e-8, "the constant-load step moved the equilibrium");
  }  // end of checkPredictionFriction

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkPredictionFriction<parallel>(ctx, parameters);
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