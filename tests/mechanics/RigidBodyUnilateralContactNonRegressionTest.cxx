/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactNonRegressionTest.cxx
 * \brief  non regression tests of the unilateral contact with a rigid body:
 *
 * - deep indentation: the centre of the indenter goes below the initial level
 *   of the contacted boundary. The rows of a time step must be linearized at
 *   the beginning of this time step: linearized at the reference position,
 *   they let the indenter pass through the structure;
 * - held nodes: nodes whose displacement is entirely imposed are overlapped by
 *   the rigid body. No iteration can change their gap, which must not prevent
 *   the active set from stabilizing;
 * - concave die, described by an implicit surface: the curvature of the surface
 *   is required for the convergence;
 * - contact reaction, in 3D: it must not depend on the previous content of
 *   the memory.
 *
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/SphereRigidBody3D.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  using tfel::math::makeTVector2D;
  using tfel::math::makeTVector3D;

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("RigidBodyUnilateralContactNonRegressionTest: " +
                  std::string{msg});
    }
  }  // end of check

  //! \brief the contacted side is shared by all the processes
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh(mfem::Mesh& m) {
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto n = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        partition[i] = std::min(n - 1, static_cast<int>(n * x[0]));
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
    }
#endif /* MFEM_USE_MPI */
    if constexpr (!parallel) {
      return std::make_shared<Mesh<false>>(m);
    }
  }  // end of buildMesh

  //! \brief a unit block, made of a linear elastic material
  template <bool parallel>
  struct Block {
    Block(Context& ctx,
          const TestParameters& parameters,
          mfem::Mesh m,
          const std::vector<size_type>& clamped_boundaries)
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
      for (const auto b : clamped_boundaries) {
        for (size_type i = 0; i != this->dimension; ++i) {
          this->problem.addUniformDirichletBoundaryCondition(
              ctx, Parameters{{"Boundary", b}, {"Component", i}}) |
              or_die;
        }
      }
      setLinearSolver(may_abort, ctx, this->problem, parameters);
      this->problem.setSolverParameters(ctx,
                                        {{"VerbosityLevel", 0},
                                         {"RelativeTolerance", 1e-10},
                                         {"AbsoluteTolerance", 1e-13},
                                         {"MaximumNumberOfIterations", 20}}) |
          or_die;
    }

    //! \brief add the contact on a boundary and return it
    RigidBodyUnilateralContact& addContact(
        Context& ctx,
        const TestParameters& parameters,
        const size_type b,
        std::unique_ptr<AbstractRigidBody2D> body) {
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          this->fed, std::vector<size_type>{b});
      contact->setStrategy(constraintStrategy(parameters));
      contact->defineRigidBody(ctx, std::move(body)) |
          ctx.getFatalFailureHandler();
      auto& r = *contact;
      this->problem.addBoundaryCondition(ctx, std::move(contact)) |
          ctx.getFatalFailureHandler();
      return r;
    }

    //! \brief perform the time steps between 0 and 1
    void solve(Context& ctx, const int n_steps, const std::string_view name) {
      for (int i = 0; i != n_steps; ++i) {
        const auto dt = real{1} / n_steps;
        if (!this->problem.solve(ctx, i * dt, dt)) {
          check(false, std::string{name} + ": the resolution failed at step " +
                           std::to_string(i) + ": " + ctx.getErrorMessage());
        }
        this->problem.update(ctx) | ctx.getFatalFailureHandler();
      }
    }

    //! \brief values at the true degrees of freedom of a vector field
    mfem::Vector project(
        const std::function<void(const mfem::Vector&, mfem::Vector&)>& f) {
      auto& fespace = const_cast<FiniteElementSpace<parallel>&>(
          this->fed.template getFiniteElementSpace<parallel>());
      auto c = mfem::VectorFunctionCoefficient(this->dimension, f);
      auto g = GridFunction<parallel>(&fespace);
      g.ProjectCoefficient(c);
      auto values = mfem::Vector{};
      g.GetTrueDofs(values);
      return values;
    }

    /*!
     * \brief smallest value of a function of the deformed position of the
     * candidate nodes, in 2D
     */
    real minimum(const RigidBodyUnilateralContact& contact,
                 const std::function<real(real, real)>& f) {
      auto position =
          this->project([](const mfem::Vector& x, mfem::Vector& v) { v = x; });
      position += this->problem.getUnknowns(ets);
      // the true degrees of freedom are numbered component by component
      const auto n = position.Size() / 2;
      auto r = std::numeric_limits<real>::max();
      const auto& C = *(contact.getCandidateConstraintMatrix());
      for (int i = 0; i != C.Height(); ++i) {
        if (C.RowSize(i) != 0) {
          const auto node = C.GetRowColumns(i)[0] % n;
          r = std::min(r, f(position[node], position[node + n]));
        }
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, &r, 1, mfem::MPITypeMap<real>::mpi_type,
                      MPI_MIN, MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      return r;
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
  };  // end of struct Block

  static mfem::Mesh square(const int nx, const int ny) {
    return mfem::Mesh::MakeCartesian2D(nx, ny, mfem::Element::QUADRILATERAL);
  }  // end of square

  static std::unique_ptr<AbstractRigidBody2D> fallingCircle(const real radius,
                                                            const real depth) {
    return std::make_unique<CircleRigidBody2D>(
        makeTVector2D(0.5, 1 + radius), radius,
        RigidBodyMotion2D(makeTVector2D(0.0, 0.0), makeTVector2D(0.0, -depth),
                          0.0, 0.0));
  }  // end of fallingCircle

  template <bool parallel>
  static void checkDeepIndentation(Context& ctx,
                                   const TestParameters& parameters,
                                   const PredictionStrategy strategy) {
    constexpr auto radius = real{0.15};
    constexpr auto depth = real{0.4};
    auto block = Block<parallel>(ctx, parameters, square(16, 8), {1});
    auto& contact =
        block.addContact(ctx, parameters, 3, fallingCircle(radius, depth));
    block.problem.setPredictionPolicy({.strategy = strategy});
    block.solve(ctx, 30, "deep indentation");
    const auto gap = block.minimum(contact, [](const real x, const real y) {
      return std::hypot(x - 0.5, y - (1 + radius - depth)) - radius;
    });
    // the gap is positive if the indenter has passed through the block
    check(std::abs(gap) < 1e-8, "deep indentation: invalid gap");
  }  // end of checkDeepIndentation

  template <bool parallel>
  static void checkHeldNodes(Context& ctx, const TestParameters& parameters) {
    // the upper corners, which are clamped, are overlapped by the body
    auto block = Block<parallel>(ctx, parameters, square(8, 6), {1, 2, 4});
    auto& contact = block.addContact(ctx, parameters, 3, fallingCircle(2, 0.1));
    block.solve(ctx, 2, "held nodes");
    check(block.sum(contact.getConstraintMatrix().Height()) == 7,
          "held nodes: invalid number of nodes in contact");
    const auto gap = block.minimum(contact, [](const real x, const real y) {
      return ((x < 1e-8) || (x > 1 - 1e-8)) ? real{0}
                                            : std::hypot(x - 0.5, y - 2.9) - 2;
    });
    check(std::abs(gap) < 1e-8, "held nodes: a free node is in the indenter");
  }  // end of checkHeldNodes

  template <bool parallel>
  static void checkConcaveDie(Context& ctx, const TestParameters& parameters) {
    // the die is the outside of a disk of unit radius
    const auto height = [](const real t) { return -0.05 * t; };
    auto block = Block<parallel>(ctx, parameters, square(8, 6), {1});
    auto& contact = block.addContact(
        ctx, parameters, 3,
        std::make_unique<GeneralRigidBody2D>(
            [height](const Point<2>& x, const real t) {
              return 1 - std::hypot(x[0] - 0.45, x[1] - height(t));
            },
            [height](const Point<2>& x, const real t) {
              const auto r = std::hypot(x[0] - 0.45, x[1] - height(t));
              return makePoint<2>((0.45 - x[0]) / r, (height(t) - x[1]) / r);
            }));
    block.solve(ctx, 1, "concave die");
    const auto gap =
        block.minimum(contact, [height](const real x, const real y) {
          return 1 - std::hypot(x - 0.45, y - height(1));
        });
    check(std::abs(gap) < 1e-8, "concave die: a node is in the die");
  }  // end of checkConcaveDie

  template <bool parallel>
  static void checkReaction(Context& ctx, const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto block = Block<parallel>(
        ctx, parameters,
        mfem::Mesh::MakeCartesian3D(4, 4, 3, mfem::Element::HEXAHEDRON), {1});
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        block.fed, std::vector<size_type>{6});
    contact->setStrategy(constraintStrategy(parameters));
    contact->defineRigidBody(
        ctx, std::make_unique<SphereRigidBody3D>(makeTVector3D(0.45, 0.55, 1.9),
                                                 1, std::nullopt)) |
        or_die;
    const auto& c = *contact;
    block.problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    block.solve(ctx, 1, "reaction");
    auto lambda = mfem::Vector{};
    block.problem.getConstraintMultipliers(ctx, lambda) | or_die;
    const auto& u = block.problem.getUnknowns(ets);
    auto forces = mfem::Vector(u.Size());
    forces = 0.0;
    c.getConstraintMatrix().AddMultTranspose(lambda, forces, -1);
    {
      // the memory of this vector is likely to be used by the next one
      auto v = mfem::Vector(3);
      v = 7;
    }
    const auto reaction = c.computeContactReaction(lambda, u);
    for (int d = 0; d != 3; ++d) {
      const auto e = block.project([d](const mfem::Vector&, mfem::Vector& v) {
        v = 0.0;
        v[d] = 1;
      });
      const auto expected = block.sum(e * forces);
      check(std::abs(block.sum(reaction[d]) - expected) < 1e-8,
            "invalid contact reaction");
      check((d != 2) || (expected < -1e-3), "the body must press the block");
    }
  }  // end of checkReaction

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkDeepIndentation<parallel>(ctx, parameters,
                                   PredictionStrategy::DEFAULT_PREDICTION);
    checkDeepIndentation<parallel>(
        ctx, parameters, PredictionStrategy::BEGINNING_OF_TIME_STEP_PREDICTION);
    checkHeldNodes<parallel>(ctx, parameters);
    checkConcaveDie<parallel>(ctx, parameters);
    checkReaction<parallel>(ctx, parameters);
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
