/*!
 * \file   tests/mechanics/RigidBodyFrictionReferenceTest.cxx
 * \brief  Coulomb friction of an elastic block pressed and sheared on a rigid
 * plane, compared with the forces of an independent resolution of the same
 * discrete problem (static condensation on the contact nodes, then Newton on
 * the projection equations of Alart and Curnier, the laws being satisfied at
 * each node to 1e-14).
 *
 * The unit cube and the unit square, meshed with linear elements, are elastic
 * with a Lame coefficient and a shear modulus equal to one. The displacement of
 * the top is prescribed, the friction coefficient is 0.3. The checks are:
 *
 * - in 3D: partial slip, then full slip in another direction;
 * - in 3D: each acceleration of the friction gives the reference forces, when
 *   the direction of the slip changes;
 * - in 3D: the load is held after a slip, then the block slides by steps whose
 *   sizes differ by orders of magnitude, with a loose and a tight tolerance;
 * - in 2D: moving the plane by -d gives the same forces as moving the top by
 *   +d;
 *
 * and, in each case, the reaction given by the contact is the sum of the nodal
 * forces. In parallel, a single acceleration is used and the top does not move
 * horizontally in 2D.
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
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

  //! \brief displacement of the top at the end of a step, reference forces
  struct Step {
    std::array<real, 3> top;
    std::array<real, 3> forces;
  };

  template <bool parallel>
  static bool run(const TestParameters& parameters,
                  const std::string& name,
                  const std::vector<Step>& steps,
                  const Parameters& options,
                  const int d,
                  const int ne,
                  const bool moving_plane = false,
                  const real rtol = 1e-9) {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    const auto lm = std::string_view{parameters.constraint_strategy} ==
                    "LagrangeMultipliers";
    auto mesh =
        d == 3
            ? mfem::Mesh::MakeCartesian3D(ne, ne, ne, mfem::Element::HEXAHEDRON)
            : mfem::Mesh::MakeCartesian2D(ne, ne, mfem::Element::QUADRILATERAL);
    const auto args = Parameters{{"FiniteElementFamily", "H1"},
                                 {"FiniteElementOrder", 1},
                                 {"UnknownsSize", d}};
    auto fed = [&] {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // the elements are distributed in a cyclic way
        auto partition = mfem::Array<int>(mesh.GetNE());
        for (int i = 0; i != partition.Size(); ++i) {
          partition[i] = i % mfem::Mpi::WorldSize();
        }
        return construct<FiniteElementDiscretization>(
                   ctx,
                   std::make_shared<Mesh<true>>(MPI_COMM_WORLD, mesh,
                                                partition.GetData()),
                   args) |
               or_die;
      }
#endif /* MFEM_USE_MPI */
      return construct<FiniteElementDiscretization>(
                 ctx, std::make_shared<Mesh<false>>(mesh), args) |
             or_die;
    }();
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed,
                 Parameters{{"Hypothesis",
                             d == 3 ? "Tridimensional" : "PlaneStrain"}}) |
             or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // when the plane moves, the top only has the vertical displacement
    for (int c = 0; c != d; ++c) {
      const auto still = moving_plane && c != d - 1;
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   fed, d == 3 ? 6 : 3, c,
                   [&steps, c, still](const real t) noexcept {
                     // the times of interest are the ends of the time steps
                     const auto i = static_cast<int>(std::lround(t));
                     return (i == 0) || still ? real{} : steps[i - 1].top[c];
                   })) |
          or_die;
    }
    auto body =
        d == 3 ? Parameters{{"Origin", list{0., 0., 0.}},
                            {"Normal", list{0., 0., 1.}}}
               : Parameters{{"Origin", list{0., 0.}}, {"Normal", list{0., 1.}}};
    if (moving_plane) {
      body.insert(throwing, "Motion",
                  Parameters{{"Origin", list{0., 0.}},
                             {"Velocity", list{-steps.front().top[0], 0.}}});
    }
    auto friction = Parameters{{"FrictionCoefficient", 0.3}};
    friction.insert(throwing, options);
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        ctx, fed,
        Parameters{{"Body", Parameters{{d == 3 ? "Plane" : "Line", body}}},
                   {"Boundaries", list{1}},
                   {"Strategy", std::string{parameters.constraint_strategy}},
                   {"FrictionModel", Parameters{{"Coulomb", friction}}}});
    const auto& c = *contact;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    if (!lm) {
      setEliminationLinearSolver(may_abort, ctx, p, parameters);
    }
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", rtol},
                                {"AbsoluteTolerance", 1e-15},
                                {"MaximumNumberOfIterations", 20}}) |
        or_die;
    const auto nodes = getOwnedNodes(p);
    const auto n = static_cast<int>(nodes.size());
    auto success = true;
    for (int i = 0; i != static_cast<int>(steps.size()); ++i) {
      if (!p.solve(ctx, i, 1)) {
        getOutputStream() << "RESULT " << name << ", step " << i + 1
                          << " failed: " << ctx.getErrorMessage() << "\n";
        return false;
      }
      const auto& u = p.getUnknowns(ets);
      auto f = mfem::Vector(u.Size());
      p.template getImplementation<parallel>().Mult(u, f);
      // sum of the nodal forces, then reaction given by the contact
      auto forces = std::array<real, 6>{};
      for (int k = 0; k != n; ++k) {
        if (std::abs(nodes[k][d - 1]) < 1e-12) {
          for (int j = 0; j != d; ++j) {
            forces[j] += f[j * n + k];
          }
        }
      }
      if (lm) {
        auto lambda = mfem::Vector{};
        p.getConstraintMultipliers(ctx, lambda) | or_die;
        const auto r = c.computeContactReaction(lambda, u);
        for (int j = 0; j != d; ++j) {
          forces[3 + j] = r[j];
        }
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, forces.data(), 6, MPI_DOUBLE, MPI_SUM,
                      MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      auto errors = std::array<real, 2>{};
      for (int j = 0; j != d; ++j) {
        errors[0] =
            std::max(errors[0], std::abs(forces[j] - steps[i].forces[j]));
        errors[1] = std::max(errors[1],
                             lm ? std::abs(forces[j] - forces[3 + j]) : real{});
      }
      const auto ok = (errors[0] < 5e-7) && (errors[1] < 5e-7);
      getOutputStream() << "RESULT " << name << ", step " << i + 1 << ": "
                        << forces[0] << " " << forces[1] << " " << forces[2]
                        << (ok ? ", ok, " : ", WRONG, ") << errors[0] << " "
                        << errors[1] << "\n";
      success = success && ok;
      p.update(ctx) | or_die;
    }
    return success;
  }  // end of run

  template <bool parallel>
  static bool runAll(const TestParameters& parameters) {
    // partial slip, then full slip in another direction
    auto success = run<parallel>(
        parameters, "3D",
        {{{0, 0, -0.01}, {0, 0, 0.0263641113}},
         {{0.002, 0.001, -0.01},
          {-0.00140948701, -0.000704321436, 0.0263499059}},
         {{0.01, -0.02, -0.01}, {-0.00347771481, 0.00696755657, 0.0260275461}}},
        {}, 3, 4);
    // the direction of the slip changes: it is iterated upon, and extrapolated
    // by the acceleration
    const auto turn = std::vector<Step>{
        {{0, 0, -0.01}, {0, 0, 0.0268643206}},
        {{0.01, 0, -0.01}, {-0.00741225391, 0, 0.0264826014}},
        {{0.012, -0.02, -0.01}, {-0.00383892293, 0.00687333591, 0.0262777519}}};
    auto accelerations = std::vector<std::string>{"CrossSecant"};
    if constexpr (!parallel) {
      for (const auto* const a :
           {"None", "UAnderson", "Secant", "AlternateSecant", "Alternate2Delta",
            "AlternateDelta2", "CrossedDelta2", "Crossed2Delta", "IronsTuck",
            "Steffensen", "Castem"}) {
        accelerations.push_back(a);
      }
    }
    for (const auto& a : accelerations) {
      success =
          run<parallel>(parameters, a, turn, {{"Acceleration", a}}, 3, 2) &&
          success;
    }
    // the load is held after a slip, then changes a little: the slips due to
    // the error on the equilibrium at the beginning of the step are not
    // significant, and the friction must not be stiffer than the block when the
    // slips are small
    const auto small_steps = std::vector<Step>{
        {{0, 0, -0.01}, {0, 0, 0.026523587}},
        {{0.01, 0.004, -0.01}, {-0.00683718849, -0.00273619796, 0.0262742981}},
        {{0.01, 0.004, -0.01}, {-0.00683718849, -0.00273619796, 0.0262742981}},
        {{0.0101, 0.0038, -0.01},
         {-0.00690357139, -0.00258460296, 0.026272555}},
        {{0.01011, 0.00378, -0.01},
         {-0.00691011859, -0.00256940055, 0.0262723573}},
        {{0.010112, 0.003781, -0.01},
         {-0.00691092728, -0.00256986353, 0.0262721862}},
        {{0.010112, 0.003781, -0.01},
         {-0.00691092728, -0.00256986353, 0.0262721862}}};
    for (const auto rtol : {1e-5, 1e-9}) {
      success = run<parallel>(parameters, "small steps", small_steps, {}, 3, 3,
                              false, rtol) &&
                success;
    }
    // the block is pressed and sheared at the same time, by the plane, which
    // moves at a constant velocity, or by the top
    const auto slide = std::vector<Step>{
        {{0.004, -0.01, 0}, {-0.00271069794, 0.0275886093, 0}},
        {{0.008, -0.01, 0}, {-0.00542513807, 0.0275841716, 0}}};
    success =
        run<parallel>(parameters, "moving plane", slide, {}, 2, 8, true) &&
        success;
    if constexpr (!parallel) {
      success =
          run<parallel>(parameters, "moving top", slide, {}, 2, 8) && success;
    }
    return success;
  }  // end of runAll

}  // namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
#ifdef MFEM_USE_MPI
  if (bool(parameters.parallel)) {
    return mfem_mgis::unit_tests::runAll<true>(parameters) ? EXIT_SUCCESS
                                                           : EXIT_FAILURE;
  }
#endif /* MFEM_USE_MPI */
  return mfem_mgis::unit_tests::runAll<false>(parameters) ? EXIT_SUCCESS
                                                          : EXIT_FAILURE;
}
