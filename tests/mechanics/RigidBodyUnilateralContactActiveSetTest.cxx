/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactActiveSetTest.cxx
 * \brief  This file tests the active set of the unilateral contact on a rigid
 * body, which comes closer to a unit square and then moves away. The results
 * must not depend on the previous time steps.
 * \date   17/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <memory>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/GeneralRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/LineRigidBody2D.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("RigidBodyUnilateralContactActiveSetTest: " +
                  std::string{msg});
    }
  }  // end of check

  //! \brief in parallel, the first process has no node on the right side
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh(
      const int number_of_elements = 8,
      const mfem::Element::Type type = mfem::Element::QUADRILATERAL) {
    auto m = mfem::Mesh::MakeCartesian2D(number_of_elements, number_of_elements,
                                         type);
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto n = mfem::Mpi::WorldSize();
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        partition[i] =
            (n == 1) || (x[0] < 0.5) ? 0 : 1 + static_cast<int>((n - 1) * x[1]);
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

  //! \brief description of a test case
  struct TestCase {
    //! \brief elastic moduli
    real moduli;
    //! \brief the side on which the square is clamped
    size_type clamped_boundary;
    std::vector<size_type> contact_boundaries;
    //! \brief the outer surface of the rigid body and its derivatives
    std::function<real(real, real, real)> f;
    std::function<real(real, real, real)> df_dx;
    std::function<real(real, real, real)> df_dy;
    //! \brief expected number of nodes in contact at each time step. A negative
    //! value means that the resolution must fail
    std::vector<int> number_of_contacts;
    //! \brief if true, `f` is positive outside the rigid body, which is given
    //! by the `defineRigidBody` method. Otherwise, the sign of `f` is free
    bool is_outward = false;
    //! \brief if true, the rigid body is defined again before each time step
    bool is_redefined = false;
  };

  /*!
   * \brief the first and last time steps are the same: the solutions must be
   * the same.
   */
  template <bool parallel>
  static void checkContact(Context& ctx,
                           const TestParameters& parameters,
                           const TestCase& c) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, buildMesh<parallel>(),
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", parameters.order},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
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
    for (const size_type i : {0, 1}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", c.clamped_boundary}, {"Component", i}}) |
          or_die;
    }
    auto contact =
        std::make_unique<RigidBodyUnilateralContact>(fed, c.contact_boundaries);
    contact->setStrategy(constraintStrategy(parameters));
    auto& active_rows = *contact;
    const auto define_body = [&ctx, &or_die, &c, &active_rows] {
      if (c.is_outward) {
        active_rows.defineRigidBody(
            ctx, std::make_unique<GeneralRigidBody2D>(
                    [&c](const Point<2>& x, const real t) {
                      return c.f(x[0], x[1], t);
                    },
                    [&c](const Point<2>& x, const real t) {
                      return makePoint<2>(c.df_dx(x[0], x[1], t),
                                          c.df_dy(x[0], x[1], t));
                    })) |
            or_die;
      } else {
        active_rows.defineRigidBodyOuterSurface(ctx, c.f, c.df_dx, c.df_dy) |
            or_die;
      }
    };
    define_body();
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    // the absolute tolerance does not depend on the elastic moduli
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto first_solution = mfem::Vector{};
    const auto n_steps = c.number_of_contacts.size();
    for (std::size_t i = 0; i != n_steps; ++i) {
      if (c.is_redefined) {
        define_body();
        // the multipliers of the previous rigid body are not valid any more
        if ((i != 0) && (c.number_of_contacts[i - 1] != 0)) {
          auto lambda = mfem::Vector{};
          check(!p.getConstraintMultipliers(ctx, lambda),
                "the multipliers must not be available");
          ctx.clearErrorMessages();
        }
      }
      const auto solved = p.solve(ctx, static_cast<real>(i), 1);
      if (c.number_of_contacts[i] < 0) {
        check(!solved, "the resolution must fail");
        return;
      }
      if (!solved) {
        mfem_mgis::getErrorStream()
            << "RigidBodyUnilateralContactActiveSetTest: step " << i
            << " of the test case with the moduli " << c.moduli << ": "
            << ctx.getErrorMessage() << "\n";
      }
      check(solved, "the resolution failed");
      p.update(ctx) | or_die;
      const auto& u = p.getUnknowns(ets);
      // the nodal contact forces must be positive
      auto lambda = mfem::Vector{};
      p.getConstraintMultipliers(ctx, lambda) | or_die;
      auto success = true;
      for (int r = 0; r != lambda.Size(); ++r) {
        success = success && (lambda[r] > -1e-8 * c.moduli);
      }
      check(isTrueOnAllProcesses(fed, success), "a node is in traction");
      // the active constraints must be satisfied
      const auto& C = active_rows.getConstraintMatrix();
      auto Cu = mfem::Vector(C.Height());
      C.Mult(u, Cu);
      Cu -= active_rows.getConstraintRHS();
      for (int r = 0; r != C.Height(); ++r) {
        success = success && (std::abs(Cu[r]) < 1e-12);
      }
      check(isTrueOnAllProcesses(fed, success), "invalid displacement");
      auto n_contacts = C.Height();
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Allreduce(MPI_IN_PLACE, &n_contacts, 1, MPI_INT, MPI_SUM,
                      MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      check(n_contacts == c.number_of_contacts[i],
            "invalid number of nodes in contact");
      if (i == 0) {
        first_solution = u;
      } else if (i + 1 == n_steps) {
        first_solution -= u;
        check(
            isTrueOnAllProcesses(fed, (first_solution.Size() == 0) ||
                                          (first_solution.Normlinf() < 1e-10)),
            "the solution depends on the previous time steps");
      }
    }
  }  // end of checkContact

  /*!
   * \brief a square is stretched along x. Its lower left corner touches an
   * inclined line, without any force. The normal of the line acts on the
   * displacement of the corner along x, which is imposed: this node must not be
   * activated at the beginning of a time step.
   */
  template <bool parallel>
  static void checkTouchingNode(Context& ctx,
                                const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, buildMesh<parallel>(),
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", parameters.order},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
        or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      // there is no lateral contraction, so the corner does not move
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient", 0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 1) | or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 4, 0)) |
        or_die;
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 3, 1)) |
        or_die;
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                 fed, 2, 0, [](const real t) noexcept { return 0.05 * t; })) |
        or_die;
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    contact->setStrategy(constraintStrategy(parameters));
    auto& active_rows = *contact;
    contact->defineRigidBody(
        ctx, std::make_unique<LineRigidBody2D>(
                 makePoint<2>(0, 0), makePoint<2>(0.5, std::sqrt(0.75)),
                 std::nullopt)) |
        or_die;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    for (int i = 0; i != 3; ++i) {
      const auto solved = p.solve(ctx, static_cast<real>(i), 1);
      if (!solved) {
        mfem_mgis::getErrorStream()
            << "RigidBodyUnilateralContactActiveSetTest: step " << i
            << " of the stretched square: " << ctx.getErrorMessage() << "\n";
      }
      check(solved, "the resolution of the stretched square failed");
      p.update(ctx) | or_die;
      check(isTrueOnAllProcesses(
                fed, active_rows.getConstraintMatrix().Height() == 0),
            "a node which carries no force must not be in contact");
    }
  }  // end of checkTouchingNode

  /*!
   * \brief build an elastic problem on a square, whose Young modulus is 2.5 and
   * whose Poisson ratio is 0.25
   */
  template <bool parallel>
  static NonLinearEvolutionProblem buildElasticProblem(
      Context& ctx,
      const TestParameters& parameters,
      const std::shared_ptr<Mesh<parallel>>& mesh) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", parameters.order},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "PlaneStrain"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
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
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-8},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 20}}) |
        or_die;
    return p;
  }  // end of buildElasticProblem

  /*!
   * \brief a square which lies on a line is loaded by a pressure, applied on
   * the initial boundary (small strain hypothesis). It is held vertically by
   * the contact only: the matrix would be singular if the nodes which touch the
   * line were not in contact from the first resolution on.
   */
  template <bool parallel>
  static void checkImposedPressure(Context& ctx,
                                   const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto p =
        buildElasticProblem<parallel>(ctx, parameters, buildMesh<parallel>());
    const auto fed = p.getFiniteElementDiscretization();
    constexpr auto pressure = real{0.01};
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformDirichletBoundaryCondition>(fed, 4, 0)) |
        or_die;
    p.addBoundaryCondition(
        ctx,
        std::make_unique<UniformImposedPressureBoundaryCondition>(
            fed, 3, [](const real t) noexcept { return pressure * t; }, true)) |
        or_die;
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    contact->setStrategy(constraintStrategy(parameters));
    contact->defineRigidBody(
        ctx, std::make_unique<LineRigidBody2D>(
                 makePoint<2>(0, 0), makePoint<2>(0, 1), std::nullopt)) |
        or_die;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    for (int i = 0; i != 2; ++i) {
      check(static_cast<bool>(p.solve(ctx, static_cast<real>(i), 1)),
            "the resolution of the square loaded by a pressure failed");
      // the largest displacement is the one of the top: p (1 - nu^2) / E
      const auto& u = p.getUnknowns(TimeStepStage::END_OF_TIME_STEP);
      const auto expected = real{0.375} * pressure * (i + 1);
      const auto umax = static_cast<real>(u.Normlinf());
      const auto is_exceeded =
          !isTrueOnAllProcesses(fed, umax < expected * (1 + real{1e-6}));
      const auto is_reached =
          !isTrueOnAllProcesses(fed, umax < expected * (1 - real{1e-6}));
      check((!is_exceeded) && is_reached,
            "wrong displacement of the square loaded by a pressure");
      p.update(ctx) | or_die;
    }
  }  // end of checkImposedPressure

  /*!
   * \brief a square is pressed and sheared on a line with friction, in a single
   * time step. The updates of all the stick/slip statuses at once cycle,
   * although the nodes in contact do not change.
   */
  template <bool parallel>
  static void checkFrictionStatuses(Context& ctx,
                                    const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    for (const auto n : {10, 11, 17}) {
      auto p = buildElasticProblem<parallel>(
          ctx, parameters, buildMesh<parallel>(n, mfem::Element::TRIANGLE));
      const auto fed = p.getFiniteElementDiscretization();
      p.addBoundaryCondition(
          ctx,
          std::make_unique<UniformDirichletBoundaryCondition>(
              fed, 1, 0, [](const real t) noexcept { return 0.005 * t; })) |
          or_die;
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   fed, 1, 1, [](const real t) noexcept { return 0.01 * t; })) |
          or_die;
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          fed, std::vector<size_type>{3});
      contact->setStrategy(constraintStrategy(parameters));
      contact->setFrictionModel(
          ctx,
          Parameters{{"Coulomb", Parameters{{"FrictionCoefficient", 0.1}}}}) |
          or_die;
      contact->defineRigidBody(
          ctx, std::make_unique<LineRigidBody2D>(
                   makePoint<2>(0, 1), makePoint<2>(0, -1), std::nullopt)) |
          or_die;
      p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
      check(static_cast<bool>(p.solve(ctx, 0, 1)),
            "the resolution of the sheared square failed");
    }
  }  // end of checkFrictionStatuses

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkTouchingNode<parallel>(ctx, parameters);
    checkImposedPressure<parallel>(ctx, parameters);
    checkFrictionStatuses<parallel>(ctx, parameters);
    // displacement of the rigid body along its normal
    const auto h = [](const real t, const std::vector<real>& values) {
      return values[std::max(std::lround(t), 1l) - 1];
    };
    // a flat punch, which is the only loading of the square
    checkContact<parallel>(
        ctx, parameters,
        {.moduli = 1e11,
         .clamped_boundary = 1,
         .contact_boundaries = {3},
         .f =
             [h](const real, const real y, const real t) noexcept {
               return 1 + h(t, {0.01, -0.02, 0.01}) - y;
             },
         .df_dx = [](const real, const real, const real) noexcept { return 0; },
         .df_dy = [](const real, const real,
                     const real) noexcept { return -1; },
         .number_of_contacts = {0, 9, 0}});
    // a flat punch defined again before each time step
    checkContact<parallel>(
        ctx, parameters,
        {.moduli = 1,
         .clamped_boundary = 1,
         .contact_boundaries = {3},
         .f =
             [h](const real, const real y, const real t) noexcept {
               return 1 + h(t, {-0.02, 0.01, -0.02}) - y;
             },
         .df_dx = [](const real, const real, const real) noexcept { return 0; },
         .df_dy = [](const real, const real,
                     const real) noexcept { return -1; },
         .number_of_contacts = {9, 0, 9},
         .is_redefined = true});
    // a cylinder of radius 2, with a partial contact
    const auto yc = [h](const real t) {
      return 3 + h(t, {-0.02, -0.1, -0.02});
    };
    checkContact<parallel>(
        ctx, parameters,
        {.moduli = 1,
         .clamped_boundary = 1,
         .contact_boundaries = {3},
         .f =
             [yc](const real x, const real y, const real t) noexcept {
               return std::hypot(x - 0.5, y - yc(t)) - 2;
             },
         .df_dx =
             [yc](const real x, const real y, const real t) noexcept {
               return (x - 0.5) / std::hypot(x - 0.5, y - yc(t));
             },
         .df_dy =
             [yc](const real x, const real y, const real t) noexcept {
               return (y - yc(t)) / std::hypot(x - 0.5, y - yc(t));
             },
         .number_of_contacts = {3, 7, 3}});
    // a plane in contact with a corner, which belongs to two boundaries. The
    // clamped boundary shares a corner node with a contacted boundary
    checkContact<parallel>(
        ctx, parameters,
        {.moduli = 1,
         .clamped_boundary = 4,
         .contact_boundaries = {2, 3},
         .f =
             [h](const real x, const real y, const real t) noexcept {
               return x + y - 2 - h(t, {-0.02, 0.1, -0.02});
             },
         .df_dx = [](const real, const real, const real) noexcept { return 1; },
         .df_dy = [](const real, const real, const real) noexcept { return 1; },
         .number_of_contacts = {1, 0, 1}});
    // a cylinder above the right side of the square. This side does not face
    // the cylinder, which only reaches the upper corner
    const auto yc2 = [h](const real t) {
      return 3 + h(t, {0.02, -0.02, 0.02});
    };
    checkContact<parallel>(
        ctx, parameters,
        {.moduli = 1,
         .clamped_boundary = 4,
         .contact_boundaries = {2},
         .f =
             [yc2](const real x, const real y, const real t) noexcept {
               return std::hypot(x - 0.9, y - yc2(t)) - 2;
             },
         .df_dx =
             [yc2](const real x, const real y, const real t) noexcept {
               return (x - 0.9) / std::hypot(x - 0.9, y - yc2(t));
             },
         .df_dy =
             [yc2](const real x, const real y, const real t) noexcept {
               return (y - yc2(t)) / std::hypot(x - 0.9, y - yc2(t));
             },
         .number_of_contacts = {0, 1, 0},
         .is_outward = true});
    // the surface of the punch is not defined at the deformed position of the
    // nodes at the third time step
    checkContact<parallel>(
        ctx, parameters,
        {.moduli = 1,
         .clamped_boundary = 1,
         .contact_boundaries = {3},
         .f =
             [h](const real, const real y, const real t) noexcept {
               return y < 0.95 ? std::nan("")
                               : 1 + h(t, {0.01, -0.02, -0.1}) - y;
             },
         .df_dx = [](const real, const real, const real) noexcept { return 0; },
         .df_dy = [](const real, const real,
                     const real) noexcept { return -1; },
         .number_of_contacts = {0, 9, -1}});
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
