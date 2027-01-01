/*!
 * \file   tests/mechanics/RigidBodyFrictionNonRegressionTest.cxx
 * \brief  non regression tests of the Coulomb friction with a rigid body:
 *
 * - slipping nodes on a curved surface: the reaction of the rigid body is the
 *   sum of the internal forces of the nodes in contact, whatever the
 *   enforcement strategy and the distribution of the mesh. The multipliers of
 *   the eliminated contacts shall take the friction forces into account;
 * - nodes of a plane of symmetry, in 3D: one tangential direction is imposed by
 *   the boundary conditions. The nodes shall still stick in the other one;
 * - nodes which stick to a plane which turns: they shall follow it;
 * - directions of the friction forces: they shall be opposite to the slips when
 *   the tolerance is loose and the directions are accelerated;
 * - flat plane and low friction coefficients: the changes of all the stick/slip
 *   statuses at once cycle around the node where the slip reverses. The
 *   resolution shall still converge;
 * - friction parameters which are negative or not numbers: they shall be
 *   refused; the zero coefficient, the frictionless limit, is accepted.
 *
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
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
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/PlaneRigidBody3D.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  using tfel::math::makeTVector2D;
  using tfel::math::makeTVector3D;

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("RigidBodyFrictionNonRegressionTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief in parallel, the elements are distributed in a cyclic way
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh(mfem::Mesh& m) {
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        partition[i] = i % mfem::Mpi::WorldSize();
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
    }
#endif /* MFEM_USE_MPI */
    if constexpr (!parallel) {
      return std::make_shared<Mesh<false>>(m);
    }
  }  // end of buildMesh

  /*!
   * \brief a unit block, made of a linear elastic material, which lies on a
   * rigid body. The displacement of its upper side is imposed: the block is
   * pressed on the body between 0 and 1 and sheared between 1 and 2.
   */
  template <bool parallel>
  struct Block {
    Block(Context& ctx,
          const TestParameters& parameters,
          mfem::Mesh m,
          const std::vector<real>& shear,
          const real tolerance = 1e-10)
        : dimension(m.Dimension()),
          fed(construct<FiniteElementDiscretization>(
                  ctx,
                  buildMesh<parallel>(m),
                  Parameters{{"FiniteElementFamily", "H1"},
                             {"FiniteElementOrder", parameters.order},
                             {"UnknownsSize", size_type{m.Dimension()}}}) |
              ctx.getFatalFailureHandler()),
          problem(
              construct<NonLinearEvolutionProblem>(
                  ctx,
                  this->fed,
                  Parameters{
                      {"Hypothesis",
                       this->dimension == 2 ? "PlaneStrain" : "Tridimensional"},
                      {"NonLinearSolver",
                       Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
              ctx.getFatalFailureHandler()) {
      auto or_die = ctx.getFatalFailureHandler();
      this->problem.addBehaviourIntegrator(
          ctx, "Mechanics", 1, parameters.library, parameters.behaviour) |
          or_die;
      auto& material = this->problem.getMaterial(ctx, 1, 0) | or_die;
      for (auto* const s : {&material.s0, &material.s1}) {
        for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
          mgis::behaviour::setMaterialProperty(ctx, *s, n, 1) | or_die;
        }
        mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                  293.15) |
            or_die;
      }
      const auto top = size_type{this->dimension == 2 ? 3 : 6};
      for (size_type i = 0; i != this->dimension; ++i) {
        const auto s = (i == this->dimension - 1) ? real{} : shear[i];
        const auto p = (i == this->dimension - 1) ? real{-0.05} : real{};
        this->problem.addBoundaryCondition(
            ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                     this->fed, top, i,
                     [s, p](const real t) {
                       return p * std::min(t, real{1}) +
                              s * std::max(t - 1, real{0});
                     })) |
            or_die;
      }
      setLinearSolver(may_abort, ctx, this->problem, parameters);
      this->problem.setSolverParameters(ctx,
                                        {{"VerbosityLevel", 0},
                                         {"RelativeTolerance", tolerance},
                                         {"AbsoluteTolerance", 1e-13},
                                         {"MaximumNumberOfIterations", 30}}) |
          or_die;
      // true degrees of freedom of the nodes of the lower side
      auto& fespace = this->getImplementation().getFiniteElementSpace();
      auto identity = mfem::VectorFunctionCoefficient(
          this->dimension,
          [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
      auto x = GridFunction<parallel>(&fespace);
      x.ProjectCoefficient(identity);
      auto positions = mfem::Vector{};
      x.GetTrueDofs(positions);
      for (int n = 0; n != fespace.GetNDofs(); ++n) {
        auto dofs = std::vector<int>(this->dimension);
        for (size_type i = 0; i != this->dimension; ++i) {
          dofs[i] = fespace.DofToVDof(n, i);
          if constexpr (parallel) {
            dofs[i] = fespace.GetLocalTDofNumber(dofs[i]);
          }
        }
        if ((dofs[0] >= 0) && (std::abs(positions[dofs.back()]) < 1e-12)) {
          this->nodes.push_back(dofs);
          this->positions.push_back({positions[dofs[0]], positions[dofs[1]]});
        }
      }
    }

    auto& getImplementation() {
      return this->problem.template getImplementation<parallel>();
    }

    //! \brief add the contact with friction on the lower side and return it
    template <typename RigidBodyType>
    RigidBodyUnilateralContact& addContact(
        Context& ctx,
        const TestParameters& parameters,
        const real friction_coefficient,
        std::unique_ptr<RigidBodyType> body) {
      auto or_die = ctx.getFatalFailureHandler();
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          this->fed, std::vector<size_type>{1});
      contact->setStrategy(constraintStrategy(parameters));
      contact->setFrictionModel(
          ctx,
          dict{{"Coulomb", dict{{"FrictionCoefficient", friction_coefficient}}}}) |
          or_die;
      contact->defineRigidBody(ctx, std::move(body)) | or_die;
      auto& r = *contact;
      this->problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
      return r;
    }

    //! \brief perform a time step
    void solve(Context& ctx,
               const real t,
               const real dt,
               const std::string_view name) {
      if (!this->problem.solve(ctx, t, dt)) {
        check(false, std::string{name} + ": the resolution failed at time " +
                         std::to_string(t + dt) + ": " + ctx.getErrorMessage());
      }
    }

    //! \brief sum of the values on all the processes
    real sum(real v) const {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, &v, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_SUM, MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      return v;
    }

    const size_type dimension;
    FiniteElementDiscretization fed;
    NonLinearEvolutionProblem problem;
    //! \brief true degrees of freedom of the nodes of the lower side
    std::vector<std::vector<int>> nodes;
    //! \brief first two coordinates of the nodes of the lower side
    std::vector<std::array<real, 2>> positions;
  };  // end of struct Block

  template <bool parallel>
  static void checkSlippingNodesReaction(Context& ctx,
                                         const TestParameters& parameters) {
    constexpr auto mu = real{0.3};
    constexpr auto radius = real{2};
    auto block = Block<parallel>(
        ctx, parameters,
        mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL),
        {0.05});
    auto& contact = block.addContact(
        ctx, parameters, mu,
        std::make_unique<CircleRigidBody2D>(makeTVector2D(0.47, -radius),
                                            radius, std::nullopt));
    auto slip = real{};
    for (int i = 0; i != 4; ++i) {
      block.solve(ctx, 0.5 * i, 0.5, "slipping nodes");
      const auto& u = block.problem.getUnknowns(ets);
      auto lambda = mfem::Vector{};
      block.problem.getConstraintMultipliers(ctx, lambda) |
          ctx.getFatalFailureHandler();
      const auto reaction = contact.computeContactReaction(lambda, u);
      auto forces = mfem::Vector(u.Size());
      block.getImplementation().Mult(u, forces);
      auto expected = std::array<real, 2>{};
      for (const auto& n : block.nodes) {
        expected[0] += forces[n[0]];
        expected[1] += forces[n[1]];
      }
      for (int d = 0; d != 2; ++d) {
        check(std::abs(block.sum(reaction[d]) - block.sum(expected[d])) < 1e-8,
              "slipping nodes: invalid contact reaction");
      }
      slip = std::abs(block.sum(expected[0])) / block.sum(expected[1]);
      block.problem.update(ctx) | ctx.getFatalFailureHandler();
    }
    check(slip > 0.7 * mu, "slipping nodes: the block must slip");
  }  // end of checkSlippingNodesReaction

  template <bool parallel>
  static void checkSymmetryPlane(Context& ctx,
                                 const TestParameters& parameters) {
    auto block = Block<parallel>(
        ctx, parameters,
        mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::HEXAHEDRON),
        {0, 0.01});
    // plane of symmetry x = 0
    block.problem.addUniformDirichletBoundaryCondition(
        ctx, Parameters{{"Boundary", 5}, {"Component", 0}}) |
        ctx.getFatalFailureHandler();
    block.addContact(ctx, parameters, 0.5,
                     std::make_unique<PlaneRigidBody3D>(
                         makeTVector3D(0.0, 0.0, 0.0),
                         makeTVector3D(0.0, 0.0, 1.0), std::nullopt));
    for (int i = 0; i != 2; ++i) {
      block.solve(ctx, i, 1, "plane of symmetry");
      const auto& u = block.problem.getUnknowns(ets);
      auto success = true;
      for (const auto& n : block.nodes) {
        // the friction coefficient is high enough for all the nodes to stick
        success = success && (std::abs(u[n[0]]) < 1e-10) &&
                  (std::abs(u[n[1]]) < 1e-10);
      }
      check(isTrueOnAllProcesses(block.fed, success),
            "plane of symmetry: a node slips below the Coulomb bound");
      block.problem.update(ctx) | ctx.getFatalFailureHandler();
    }
  }  // end of checkSymmetryPlane

  template <bool parallel>
  static void checkTurningPlane(Context& ctx,
                                const TestParameters& parameters) {
    constexpr auto angular_velocity = real{0.05};
    auto block = Block<parallel>(
        ctx, parameters,
        mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::HEXAHEDRON),
        {0, 0});
    // the friction coefficient is high enough for all the nodes to stick
    block.addContact(
        ctx, parameters, 1,
        std::make_unique<PlaneRigidBody3D>(
            makeTVector3D(0.0, 0.0, 0.0), makeTVector3D(0.0, 0.0, 1.0),
            RigidBodyMotion3D{makeTVector3D(0.5, 0.5, 0.0),
                              makeTVector3D(0.0, 0.0, 0.0),
                              RigidBodyOrientation3D::Id(),
                              makeTVector3D(0.0, 0.0, angular_velocity)}));
    for (int i = 0; i != 2; ++i) {
      block.solve(ctx, i, 1, "turning plane");
      const auto& u = block.problem.getUnknowns(ets);
      const auto c = std::cos(angular_velocity * (i + 1));
      const auto s = std::sin(angular_velocity * (i + 1));
      auto success = true;
      for (std::size_t n = 0; n != block.nodes.size(); ++n) {
        const auto x = block.positions[n][0] - 0.5;
        const auto y = block.positions[n][1] - 0.5;
        const auto& dofs = block.nodes[n];
        success = success &&
                  (std::abs(u[dofs[0]] - ((c - 1) * x - s * y)) < 1e-6) &&
                  (std::abs(u[dofs[1]] - (s * x + (c - 1) * y)) < 1e-6);
      }
      check(isTrueOnAllProcesses(block.fed, success),
            "turning plane: a node which sticks does not follow the plane");
      block.problem.update(ctx) | ctx.getFatalFailureHandler();
    }
  }  // end of checkTurningPlane

  template <bool parallel>
  static void checkFrictionDirections(Context& ctx,
                                      const TestParameters& parameters) {
    constexpr auto mu = real{0.3};
    auto block = Block<parallel>(
        ctx, parameters,
        mfem::Mesh::MakeCartesian3D(4, 4, 2, mfem::Element::HEXAHEDRON),
        {0.05 * std::cos(1.0), 0.05 * std::sin(1.0)}, 1e-4);
    block.addContact(ctx, parameters, mu,
                     std::make_unique<PlaneRigidBody3D>(
                         makeTVector3D(0.0, 0.0, 0.0),
                         makeTVector3D(0.0, 0.0, 1.0), std::nullopt));
    for (int i = 0; i != 4; ++i) {
      block.solve(ctx, 0.5 * i, 0.5, "friction directions");
      const auto& u0 = block.problem.getUnknowns(bts);
      const auto& u = block.problem.getUnknowns(ets);
      auto forces = mfem::Vector(u.Size());
      block.getImplementation().Mult(u, forces);
      auto error = real{};
      auto largest_force = real{};
      for (const auto& n : block.nodes) {
        const auto slip =
            std::array<real, 2>{u[n[0]] - u0[n[0]], u[n[1]] - u0[n[1]]};
        const auto norm = std::hypot(slip[0], slip[1]);
        largest_force = std::max(largest_force, forces[n[2]]);
        // the direction of a tiny slip is not significant
        if (norm > 1e-4) {
          const auto f = mu * forces[n[2]] / norm;
          error = std::max(error, std::hypot(forces[n[0]] + f * slip[0],
                                             forces[n[1]] + f * slip[1]));
        }
      }
      check(isTrueOnAllProcesses(block.fed, error <= 5e-3 * largest_force),
            "friction directions: a friction force is not opposite to the slip");
      block.problem.update(ctx) | ctx.getFatalFailureHandler();
    }
  }  // end of checkFrictionDirections

  template <bool parallel>
  static void checkStatusCycles(Context& ctx,
                                const TestParameters& parameters) {
    constexpr auto pressing = real{0.05};
    struct Case {
      int n;
      real mu, sliding;
    };
    for (const auto& c : {Case{5, 0.08, 0.1}, Case{5, 0.1, 0.35},
                          Case{12, 0.1, 0.3}, Case{20, 0.1, 0}}) {
      auto block = Block<parallel>(
          ctx, parameters,
          mfem::Mesh::MakeCartesian2D(c.n, 6, mfem::Element::TRIANGLE), {0});
      // the plane slides while the block is pressed
      const auto velocity = pressing * c.sliding;
      block.addContact(
          ctx, parameters, c.mu,
          std::make_unique<LineRigidBody2D>(
              makeTVector2D(0.0, 0.0), makeTVector2D(0.0, 1.0),
              RigidBodyMotion2D{makeTVector2D(0.0, 0.0),
                                makeTVector2D(velocity, 0.0), 0, 0}));
      block.solve(ctx, 0, 1, "status cycles");
      const auto& u = block.problem.getUnknowns(ets);
      auto forces = mfem::Vector(u.Size());
      block.getImplementation().Mult(u, forces);
      auto success = true;
      for (const auto& n : block.nodes) {
        const auto slip = u[n[0]] - velocity;
        const auto bound = c.mu * forces[n[1]];
        success =
            success && (std::abs(forces[n[0]]) < bound + 1e-9) &&
            ((std::abs(slip) < 1e-9) ||
             (std::abs(forces[n[0]] + std::copysign(bound, slip)) < 1e-9));
      }
      check(isTrueOnAllProcesses(block.fed, success),
            "status cycles: the Coulomb law is not satisfied");
    }
  }  // end of checkStatusCycles

  //! \brief the parameters which are not non-negative numbers are refused
  template <bool parallel>
  static void checkInvalidParameters(const TestParameters& parameters) {
    auto ctx = Context{};
    auto block = Block<parallel>(
        ctx, parameters,
        mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL), {0});
    const auto isAccepted = [&block](const Parameters& model) {
      auto local_ctx = Context{};
      auto contact =
          RigidBodyUnilateralContact{block.fed, std::vector<size_type>{3}};
      return contact.setFrictionModel(local_ctx,
                                      Parameters{{"Coulomb", model}});
    };
    check(isAccepted({{"FrictionCoefficient", 0.1}}),
          "invalid parameters: a valid coefficient is refused");
    // the frictionless limit: the zero coefficient is accepted
    check(isAccepted({{"FrictionCoefficient", 0.0}}),
          "invalid parameters: the frictionless limit is refused");
    for (const auto v :
         {real{-1}, std::numeric_limits<real>::infinity(),
          std::numeric_limits<real>::quiet_NaN()}) {
      check(!isAccepted({{"FrictionCoefficient", v}}),
            "invalid parameters: an invalid friction coefficient is accepted");
      check(
          !isAccepted({{"FrictionCoefficient", 0.1},
                       {"Acceleration", "UAnderson"},
                       {"AccelerationEpsilon", v}}),
          "invalid parameters: an invalid acceleration threshold is accepted");
    }
  }  // end of checkInvalidParameters

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkSlippingNodesReaction<parallel>(ctx, parameters);
    checkSymmetryPlane<parallel>(ctx, parameters);
    checkTurningPlane<parallel>(ctx, parameters);
    checkFrictionDirections<parallel>(ctx, parameters);
    checkStatusCycles<parallel>(ctx, parameters);
    checkInvalidParameters<parallel>(parameters);
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the meshes are built by the test
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    mfem_mgis::unit_tests::execute<true>(ctx, parameters);
#else  /* MFEM_USE_MPI */
    mfem_mgis::getErrorStream() << "parallel computations are not supported\n";
    return EXIT_FAILURE;
#endif /* MFEM_USE_MPI */
  } else {
    mfem_mgis::unit_tests::execute<false>(ctx, parameters);
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}
