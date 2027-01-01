/*!
 * \file   tests/multi_point_constraints/FractureSurfaceActiveSetTest.cxx
 * \brief  This file tests the active set of the fracture surface constraint on
 * a unit square, when the fracture surface (right side) is alternatively
 * closed, by a pressure on the top, and opened, by a pressure on the fracture
 * surface itself. The results must not depend on the previous time steps.
 * \date   17/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <memory>
#include <string_view>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/FractureSurfaceConstraint.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("FractureSurfaceActiveSetTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief in parallel, the first process has no node on the right side
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildMesh() {
    auto m = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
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
  }    // end of buildMesh

  //! \brief pressures applied on the top and on the right side at a time step
  struct Loading {
    real top;
    real right;
  };

  /*!
   * \brief build the problem. The left side is clamped or slides vertically. In
   * the latter case, the bottom slides horizontally.
   */
  template <bool parallel>
  static NonLinearEvolutionProblem buildProblem(
      Context& ctx,
      const TestParameters& parameters,
      const std::vector<Loading>& loadings,
      const bool clamped) {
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
                        Parameters{{"ConstrainedNewton",
                                    Parameters{{"MaximumActiveSetIterations",
                                                10}}}}}}) |
        or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    if (clamped) {
      for (const size_type i : {0, 1}) {
        p.addUniformDirichletBoundaryCondition(
            ctx, Parameters{{"Boundary", 4}, {"Component", i}}) |
            or_die;
      }
    } else {
      p.addBoundaryCondition(
          ctx, "ImposedNormalDisplacement",
          Parameters{{"Boundaries", list{1, 4}},
                     {"Strategy", parameters.constraint_strategy}}) |
          or_die;
    }
    const auto add_pressure = [&ctx, &p, &or_die](const size_type b,
                                                  std::vector<real> values) {
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                   p.getFiniteElementDiscretization(), b,
                   [values = std::move(values)](const real t) noexcept {
                     const auto i = std::lround(t) - 1;
                     return i < 0 ? real{} : values[i];
                   }, true)) |
          or_die;
    };
    auto top = std::vector<real>{};
    auto right = std::vector<real>{};
    for (const auto& l : loadings) {
      top.push_back(l.top);
      right.push_back(l.right);
    }
    add_pressure(3, top);
    add_pressure(2, right);
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-22},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return p;
  }  // end of buildProblem

  template <bool parallel>
  static GridFunction<parallel> getDisplacement(NonLinearEvolutionProblem& p) {
    auto u = GridFunction<parallel>(
        &(p.template getImplementation<parallel>().getFiniteElementSpace()));
    u.SetFromTrueDofs(p.getUnknowns(ets));
    return u;
  }  // end of getDisplacement

  /*!
   * \brief the displacement is linear: the analytical solution is known for
   * each loading.
   * \param[in] p: value of the pressures
   */
  template <bool parallel>
  static void checkUniformLoadings(Context& ctx,
                                   const TestParameters& parameters,
                                   const real p) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto loadings =
        std::vector<Loading>{{0, 0}, {0, p}, {p, 0}, {0, p}, {p, 0}};
    auto problem = buildProblem<parallel>(ctx, parameters, loadings, false);
    problem.addBoundaryCondition(
        ctx, "FractureSurface",
        Parameters{{"Boundary", 2},
                   {"Strategy", parameters.constraint_strategy}}) |
        or_die;
    for (std::size_t i = 0; i != loadings.size(); ++i) {
      check(static_cast<bool>(problem.solve(ctx, static_cast<real>(i), 1)),
            "the resolution failed");
      problem.update(ctx) | or_die;
      auto expected = mfem::VectorFunctionCoefficient(
          2, [&l = loadings[i]](const mfem::Vector& x, mfem::Vector& u) {
            u.SetSize(2);
            u[0] = -3 * l.right * x[0] / 8;
            u[1] = l.right * x[1] / 8 - l.top * x[1] / 3;
          });
      check(getDisplacement<parallel>(problem).ComputeMaxError(expected) <=
                1e-8 * p,
            "invalid displacement");
    }
  }  // end of checkUniformLoadings

  /*!
   * \brief only a part of the fracture surface is in contact. The admissible
   * maximal normal displacement depends on the position.
   */
  template <bool parallel>
  static void checkPartialContact(Context& ctx,
                                  const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto gap = [](const real, const real y, const real) noexcept -> real {
      return 2e-3 * y;
    };
    auto p = buildProblem<parallel>(ctx, parameters,
                                    {{0.1, 0}, {0, 0.1}, {0.1, 0}}, true);
    auto c = std::make_unique<FractureSurfaceConstraint>(
        p.getFiniteElementDiscretization(), std::vector<size_type>{2});
    c->setStrategy(constraintStrategy(parameters));
    c->addGap(ctx, gap) | or_die;
    p.addBoundaryCondition(ctx, std::move(c)) | or_die;
    auto first_solution = mfem::Vector{};
    for (const auto step : {0, 1, 2}) {
      check(static_cast<bool>(p.solve(ctx, step, 1)), "the resolution failed");
      p.update(ctx) | or_die;
      // number of nodes in contact, number of opened nodes
      auto contact = false;
      auto opened = false;
      auto success = true;
      const auto u = getDisplacement<parallel>(p);
      const auto& fespace = *(u.FESpace());
      for (int i = 0; i != fespace.GetNBE(); ++i) {
        if (fespace.GetBdrAttribute(i) != 2) {
          continue;
        }
        auto vertices = mfem::Array<int>{};
        fespace.GetMesh()->GetBdrElementVertices(i, vertices);
        for (const auto v : vertices) {
          const auto* const x = fespace.GetMesh()->GetVertex(v);
          const auto d = u[fespace.DofToVDof(v, 0)] - gap(x[0], x[1], 0);
          success = success && (d < 1e-10);
          contact = contact || (d > -1e-10);
          opened = opened || (d < -1e-5);
        }
      }
      // the active rows must not be in traction
      auto lambda = mfem::Vector{};
      p.getConstraintMultipliers(ctx, lambda) | or_die;
      for (int i = 0; i != lambda.Size(); ++i) {
        success = success && (lambda[i] > -1e-8);
      }
      const auto fed = p.getFiniteElementDiscretization();
      // isTrueOnAllProcesses(!b) is false if b is true on a process
      check(isTrueOnAllProcesses(fed, success), "invalid contact conditions");
      check(isTrueOnAllProcesses(fed, !contact) == (step == 1),
            "invalid number of nodes in contact");
      check(!isTrueOnAllProcesses(fed, !opened),
            "a part of the surface must be opened");
      if (step == 0) {
        first_solution = p.getUnknowns(ets);
      } else if (step == 2) {
        first_solution -= p.getUnknowns(ets);
        check(
            isTrueOnAllProcesses(fed, (first_solution.Size() == 0) ||
                                          (first_solution.Normlinf() < 1e-10)),
            "the solution depends on the previous time steps");
      }
    }
  }  // end of checkPartialContact

  /*!
   * \brief the resolution must fail if the active set does not stabilize
   * within the allowed number of iterations, whose value is given by the
   * strategy of the constraint: a single iteration is not enough, since the
   * contact is closed by the first resolution
   */
  template <bool parallel>
  static void checkIterationLimit(Context& ctx,
                                  const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    for (const size_type n : {1, 10}) {
      auto p = buildProblem<parallel>(ctx, parameters, {{0.1, 0}}, true);
      p.addBoundaryCondition(
          ctx, "FractureSurface",
          Parameters{
              {"Boundary", 2},
              {"Strategy",
               Parameters{{parameters.constraint_strategy,
                           Parameters{{"MaximumActiveSetIterations", n}}}}}}) |
          or_die;
      check(static_cast<bool>(p.solve(ctx, 0, 1)) == (n != 1),
            "the maximum number of active-set iterations is not honoured");
    }
  }  // end of checkIterationLimit

  /*!
   * \brief the resolution must fail if a node whose displacement is imposed by
   * a Dirichlet boundary condition comes into contact
   */
  template <bool parallel>
  static void checkImposedDisplacementInContact(
      Context& ctx, const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto p = buildProblem<parallel>(ctx, parameters, {{0.1, 0}}, true);
    // the top boundary shares a node with the clamped one
    auto c = std::make_unique<FractureSurfaceConstraint>(
        p.getFiniteElementDiscretization(), std::vector<size_type>{3});
    c->setStrategy(constraintStrategy(parameters));
    c->addGap(ctx, [](const real, const real, const real) noexcept -> real {
      return -1e-3;
    }) | or_die;
    p.addBoundaryCondition(ctx, std::move(c)) | or_die;
    check(!p.solve(ctx, 0, 1) && !isTrueOnAllProcesses(
              p.getFiniteElementDiscretization(),
              ctx.getErrorMessage().find("Dirichlet") == std::string::npos),
          "a contact on a node whose displacement is imposed must be rejected");
  }  // end of checkImposedDisplacementInContact

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkIterationLimit<parallel>(ctx, parameters);
    checkImposedDisplacementInContact<parallel>(ctx, parameters);
    checkUniformLoadings<parallel>(ctx, parameters, 0.1);
    checkUniformLoadings<parallel>(ctx, parameters, 1e-10);
    checkPartialContact<parallel>(ctx, parameters);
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
