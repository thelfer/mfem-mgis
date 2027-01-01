/*!
 * \file   tests/mechanics/RepeatedResolutionFrictionTest.cxx
 * \brief  Checks that a frictional contact problem can be solved twice within
 * the same time step and that update and revert take the friction state into
 * account
 *
 * The problem is a block in unilateral contact with Coulomb friction on a
 * rigid foundation: it is pressed onto the foundation during the first time
 * step, then sheared while the press is held, so that the contact and the
 * friction laws are both engaged. This is the re-entrancy counterpart of
 * RepeatedResolutionTest for the friction path, which the friction state
 * makes step-scoped: the augmented tangential semi-multipliers, the stick
 * states and the slip directions are saved by update and restored by revert,
 * so that a retry following a discarded resolution does not warm-start the
 * friction from the unconverged iterate of the discarded resolution, see
 * RigidBodyUnilateralContact::update and ::revert.
 *
 * Each time step is solved twice: both resolutions must agree on the
 * unknowns, on the Lagrange multipliers and on the contact reaction. The
 * update and revert operations are finally checked on the last time step:
 * revert discards the state at the end of the time step and restores the
 * friction state saved by the last update, and solving the time step again
 * reproduces the state and the reaction of the discarded resolution.
 *
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief displacement prescribed on the top of the block
  struct PrescribedMotion {
    //! \brief vertical displacement: the block is pressed onto the foundation
    real press;
    //! \brief horizontal displacement: the top of the block is sheared
    real shear;
  };

  //! \brief the motion of the top of the block: the press ramps during the
  //! first time step, the shear ramps during the second one while the press
  //! is held
  static PrescribedMotion motionAt(const real t) {
    if (t <= 1) {
      return {.press = -0.05 * t, .shear = 0};
    }
    return {.press = -0.05, .shear = 0.2 * (t - 1)};
  }  // end of motionAt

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

  //! \brief copy the unknowns into a plain vector
  static std::vector<real> snapshot(const mfem::Vector& v) {
    std::vector<real> s(v.Size());
    for (mfem_mgis::size_type i = 0; i != v.Size(); ++i) {
      s[i] = v[i];
    }
    return s;
  }  // end of snapshot

  //! \brief maximum absolute difference between two vectors
  static real maxDiff(const std::vector<real>& a,
                      const std::vector<real>& b) {
    auto d = real{};
    for (std::size_t i = 0; i != a.size(); ++i) {
      d = std::max(d, std::abs(a[i] - b[i]));
    }
    return d;
  }  // end of maxDiff

  template <bool parallel>
  static void checkRepeatedResolutionFriction(
      Context& ctx, const TestParameters& parameters, bool& success) {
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
    // the top of the block is prescribed: pressed down during the first
    // time step, then sheared while the press is held. The block is held by
    // the contact and by the friction of the foundation: no other boundary
    // condition is required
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
    // lies on the rigid plane y = 0, with Coulomb friction. The acceptance
    // route of the reproduction is used: the monolithic Karush-Kuhn-Tucker
    // system whose multipliers are the exact contact forces, see the theory
    // manual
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
    auto* const contact_ptr = contact.get();
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    // the tolerance of the monolithic route: the physical checks of
    // RigidBodyCoulombFrictionTest run at 1e-7, the equivalence checks of
    // this test run at the same scale
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-8},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 30}}) |
        or_die;
    // the reaction of the rigid body on the structure, summed over the
    // processes in parallel computations. The number of exposed rows is
    // read at each call: it changes with the active set and with the
    // stick/slip states, a slipping node exposing no tangential row
    auto reactionOf = [&ctx, &p, contact_ptr](const mfem::Vector& u) {
      auto lambda = mfem::Vector{};
      if (!p.getConstraintMultipliers(ctx, lambda)) {
        return std::optional<mfem::Vector>{};
      }
      const auto n_rows = contact_ptr->getConstraintMatrix().Height();
      if (n_rows == 0) {
        return std::optional<mfem::Vector>{};
      }
      auto reaction = contact_ptr->computeContactReaction(
          mfem::Vector(lambda, lambda.Size() - n_rows, n_rows), u);
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, reaction.GetData(), 2,
                      mfem::MPITypeMap<real>::mpi_type, MPI_SUM,
                      MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      return std::optional<mfem::Vector>{std::move(reaction)};
    };
    constexpr const auto nbsteps = size_type{2};
    // the state and the reaction at the end of the last time step, before it
    // is reverted
    std::vector<real> u1_last;
    std::vector<real> reaction_last;
    for (size_type i = 0; i != nbsteps; ++i) {
      const auto t = real(i);
      const auto dt = real{1};
      // the first resolution of the time step
      const auto r1 = p.solve(ctx, t, dt);
      if (!r1.status) {
        getErrorStream() << "non convergence of the first resolution at step "
                         << i + 1 << "\n"
                         << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      const auto u1 = snapshot(p.getUnknowns(ets));
      auto oreaction1 = reactionOf(p.getUnknowns(ets));
      if (!oreaction1) {
        getErrorStream() << "the contact multipliers are unavailable at step "
                         << i + 1 << "\n";
        success = false;
        return;
      }
      // sanity checks: the contact is engaged and the friction force is
      // non-vanishing after the shear
      if ((i + 1 == 1) && (oreaction1->operator[](1) <= 0)) {
        getErrorStream()
            << "the normal reaction vanishes at the end of the press step\n";
        success = false;
        return;
      }
      if ((i + 1 == 2) && (oreaction1->operator[](0) >= 0)) {
        getErrorStream()
            << "the friction reaction does not oppose the shear at the end "
               "of the shear step\n";
        success = false;
        return;
      }
      // the second resolution of the same time step: it starts from the
      // state at the end of the first one, the friction state being
      // re-initialized from the beginning-of-step state, and must reproduce
      // it
      const auto r2 = p.solve(ctx, t, dt);
      if (!r2.status) {
        getErrorStream() << "non convergence of the second resolution at "
                            "step "
                         << i + 1 << "\n"
                         << ctx.getErrorMessage() << "\n";
        success = false;
        return;
      }
      const auto u2 = snapshot(p.getUnknowns(ets));
      auto oreaction2 = reactionOf(p.getUnknowns(ets));
      if (!oreaction2) {
        getErrorStream() << "the contact multipliers are unavailable at step "
                         << i + 1 << "\n";
        success = false;
        return;
      }
      const auto du = maxDiff(u1, u2);
      if (du > 1e-7) {
        getErrorStream() << "the second resolution at step " << i + 1
                         << " does not match the first one (max diff: " << du
                         << ")\n";
        success = false;
        return;
      }
      const auto dr = maxDiff(snapshot(*oreaction1), snapshot(*oreaction2));
      if (dr > 1e-7) {
        getErrorStream() << "the contact reaction of the second resolution at "
                            "step "
                         << i + 1 << " does not match the first one (max "
                         << "diff: " << dr << ")\n";
        success = false;
        return;
      }
      if (i + 1 == nbsteps) {
        // the state and the reaction of the last time step are kept for the
        // revert check: the time step is not committed yet
        u1_last = u2;
        reaction_last = snapshot(*oreaction2);
        continue;
      }
      // update commits the state at the end of the time step, saving the
      // friction state
      p.update(ctx) | or_die;
    }
    // revert discards the state at the end of the last time step and
    // restores the active set and the friction state saved by the last
    // update: solving the time step again must reproduce the state and the
    // reaction of the discarded resolutions
    const auto u0_snapshot = snapshot(p.getUnknowns(bts));
    if (maxDiff(u0_snapshot, u1_last) < 1e-12) {
      getErrorStream()
          << "the state at the end of the last time step should differ from "
             "the state at its beginning\n";
      success = false;
      return;
    }
    p.revert(ctx) | or_die;
    const auto u1_after_revert = snapshot(p.getUnknowns(ets));
    if (maxDiff(u0_snapshot, u1_after_revert) > 1e-14) {
      getErrorStream()
          << "revert did not discard the state at the end of the last time "
             "step\n";
      success = false;
      return;
    }
    const auto r3 = p.solve(ctx, real(nbsteps - 1), real{1});
    if (!r3.status) {
      getErrorStream()
          << "non convergence of the resolution after revert\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
      return;
    }
    const auto u3 = snapshot(p.getUnknowns(ets));
    if (maxDiff(u1_last, u3) > 1e-7) {
      getErrorStream()
          << "the state at the end of the last time step after revert and a "
             "new resolution differs from the original one\n";
      success = false;
      return;
    }
    auto oreaction3 = reactionOf(p.getUnknowns(ets));
    if (!oreaction3) {
      getErrorStream() << "the contact multipliers are unavailable after "
                          "revert\n";
      success = false;
      return;
    }
    const auto dr3 = maxDiff(reaction_last, snapshot(*oreaction3));
    if (dr3 > 1e-7) {
      getErrorStream() << "the contact reaction after revert and a new "
                          "resolution differs from the original one (max "
                          "diff: "
                       << dr3 << ")\n";
      success = false;
      return;
    }
    // update commits the state at the end of the time step: the beginning
    // of the next time step must be the committed state
    p.update(ctx) | or_die;
    const auto u0_after_update = snapshot(p.getUnknowns(bts));
    if (maxDiff(u3, u0_after_update) > 1e-14) {
      getErrorStream()
          << "update did not commit the state at the end of the last time "
             "step\n";
      success = false;
      return;
    }
  }  // end of checkRepeatedResolutionFriction

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    auto success = true;
    checkRepeatedResolutionFriction<parallel>(ctx, parameters, success);
    if (!success) {
      getErrorStream() << "test failed\n";
      std::abort();
    }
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
}  // end of main