/*!
 * \file   tests/RigidBodyUnilateralContactSphereTest.cxx
 * \brief  Frictionless contact of an elastic cube on a sphere, at an
 * indentation which is not small, in one time step.
 *
 * The solution of the contact problem is checked with formulae written here,
 * without calling the rigid body: at the deformed position of each node of the
 * contacted face,
 *
 * - the node does not penetrate the sphere and a node which carries a force
 *   lies on the sphere;
 * - the force is directed by the normal of the sphere: there is no friction.
 *   This is only true if the normal is the one of the deformed position.
 *
 * With the Lagrange multipliers, the number of Newton iterations is limited to
 * the number required by a quadratic convergence: the resolution fails if the
 * curvature of the sphere is missing in the tangent operator, or has the wrong
 * sign.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <string_view>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("RigidBodyUnilateralContactSphereTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief radius of the sphere, position of its centre at the end of the step
  constexpr auto radius = real{1};
  constexpr auto indentation = real{0.15};
  constexpr std::array<real, 3> centre = {0.42, 0.55, 2 - indentation};

  template <bool parallel>
  static void run(Context& ctx, const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto mesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON);
    auto fed = [&] {
      const auto args = Parameters{{"FiniteElementFamily", "H1"},
                                   {"FiniteElementOrder", 1},
                                   {"UnknownsSize", 3}};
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
                 ctx, fed, Parameters{{"Hypothesis", "Tridimensional"}}) |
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
    // the bottom is clamped, the sphere comes from above
    for (int i = 0; i != 3; ++i) {
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 1, i)) |
          or_die;
    }
    const auto lm = std::string_view{parameters.constraint_strategy} ==
                    "LagrangeMultipliers";
    p.addBoundaryCondition(
        ctx, "RigidBodyUnilateralContact",
        Parameters{{"Body",
                    Parameters{{"Sphere",
                                Parameters{{"Center", list{centre[0], centre[1],
                                                           centre[2]}},
                                           {"Radius", radius}}}}},
                   {"Boundaries", list{6}},
                   {"Strategy", std::string{parameters.constraint_strategy}}}) |
        or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    if (!lm) {
      setEliminationLinearSolver(may_abort, ctx, p, parameters);
    }
    // the residual is reduced by ten orders of magnitude
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", lm ? 6 : 30}}) |
        or_die;
    const auto r = p.solve(ctx, 0, 1);
    if (!r.status) {
      std::cerr << ctx.getErrorMessage() << std::endl;
    }
    check(static_cast<bool>(r.status), "the resolution failed");
    const auto& u = p.getUnknowns(ets);
    auto f = mfem::Vector(u.Size());
    p.template getImplementation<parallel>().Mult(u, f);
    const auto nodes = getOwnedNodes(p);
    const auto n = static_cast<int>(nodes.size());
    auto resultant = real{};
    auto errors = std::array<real, 3>{};
    auto contacts = int{};
    for (int i = 0; i != n; ++i) {
      if (std::abs(nodes[i][2] - 1) > 1e-12) {
        continue;
      }
      auto normal = std::array<real, 3>{};
      auto force = std::array<real, 3>{};
      auto distance = real{};
      for (int c = 0; c != 3; ++c) {
        normal[c] = nodes[i][c] + u[c * n + i] - centre[c];
        distance += normal[c] * normal[c];
        force[c] = f[c * n + i];
      }
      distance = std::sqrt(distance);
      auto normal_force = real{};
      for (int c = 0; c != 3; ++c) {
        normal[c] /= distance;
        normal_force += force[c] * normal[c];
      }
      auto tangential = real{};
      for (int c = 0; c != 3; ++c) {
        tangential += std::pow(force[c] - normal_force * normal[c], 2);
      }
      const auto gap = distance - radius;
      resultant += force[2];
      contacts += normal_force > 1e-8 ? 1 : 0;
      errors[0] = std::max({errors[0], -gap, std::min(gap, normal_force)});
      errors[1] = std::max(errors[1], -normal_force);
      errors[2] = std::max(errors[2], std::sqrt(tangential));
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, errors.data(), 3, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &resultant, 1, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &contacts, 1, MPI_INT, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    getOutputStream() << "nodes in contact: " << contacts
                      << ", resultant: " << resultant
                      << ", errors (contact, traction, direction): "
                      << errors[0] << " " << errors[1] << " " << errors[2]
                      << "\n";
    check(contacts > 3, "the contact must be active");
    check(errors[0] < 1e-9, "the contact conditions are not satisfied");
    check(errors[1] < 1e-9, "a node is in traction");
    check(errors[2] < 1e-8,
          "the forces are not directed by the normal of the sphere at the "
          "deformed position");
  }  // end of run

}  // namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
#ifdef MFEM_USE_MPI
  if (bool(parameters.parallel)) {
    mfem_mgis::unit_tests::run<true>(ctx, parameters);
    return EXIT_SUCCESS;
  }
#endif /* MFEM_USE_MPI */
  mfem_mgis::unit_tests::run<false>(ctx, parameters);
  return EXIT_SUCCESS;
}
