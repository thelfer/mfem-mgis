/*!
 * \file   tests/multi_point_constraints/UniformNormalDisplacementConstraintTest.cxx
 * \brief  This file tests the uniform normal displacement constraint when the
 * constraint carries non uniform forces: two constrained faces of a cube,
 * where some processes have no node on these faces, and a spherical cavity.
 * The results must not depend on the partition of the mesh.
 * \date   17/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <map>
#include <memory>
#include <string_view>
#include <type_traits>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief number of elements along each side of the meshes
  static constexpr int ne = 4;

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("UniformNormalDisplacementConstraintTest: " +
                  std::string{msg});
    }
  }  // end of check

  /*!
   * \brief distribute the elements of a mesh of the unit cube according to the
   * components i and j of their centers. By default, with three processes, the
   * first one has no node on the face z=1 and the second one has no node on the
   * face x=1.
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> distribute(
      mfem::Mesh& m,
      [[maybe_unused]] const int i = 2,
      [[maybe_unused]] const int j = 0) {
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto last = mfem::Mpi::WorldSize() - 1;
      auto partition = mfem::Array<int>(m.GetNE());
      for (int e = 0; e != m.GetNE(); ++e) {
        auto x = mfem::Vector{};
        m.GetElementCenter(e, x);
        partition[e] = std::min(x[i] < 0.5 ? 0 : (x[j] < 0.5 ? 1 : 2), last);
      }
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m,
                                          partition.GetData());
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
#else  /* MFEM_USE_MPI */
    return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
  }  // end of distribute

  //! \brief a pressure equal to 0.1 is applied on the given boundary
  template <bool parallel>
  static NonLinearEvolutionProblem buildProblem(
      Context& ctx,
      const TestParameters& parameters,
      std::shared_ptr<Mesh<parallel>> mesh,
      const size_type boundary,
      const char* const solver = "ConstrainedNewton") {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", parameters.order},
                                    {"UnknownsSize", 3}}) |
                     or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed,
                 Parameters{
                     {"Hypothesis", "Tridimensional"},
                     {"NonLinearSolver", Parameters{{solver, Parameters{}}}}}) |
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
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                 p.getFiniteElementDiscretization(), boundary,
                 [](const real t) noexcept { return 0.1 * t; }, true)) |
        or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return p;
  }  // end of buildProblem

  static const UniformNormalDisplacementConstraint* addConstraint(
      Context& ctx,
      NonLinearEvolutionProblem& p,
      const size_type boundary,
      const Strategy strategy) {
    auto or_die = ctx.getFatalFailureHandler();
    auto c = std::make_unique<UniformNormalDisplacementConstraint>(
        p.getFiniteElementDiscretization(), std::vector<size_type>{boundary});
    c->setStrategy(strategy);
    const auto* const ptr = c.get();
    p.addBoundaryCondition(ctx, std::move(c)) | or_die;
    return ptr;
  }  // end of addConstraint

  static void imposeDisplacement(Context& ctx,
                                 NonLinearEvolutionProblem& p,
                                 const size_type boundary,
                                 const size_type component,
                                 const real value) {
    auto or_die = ctx.getFatalFailureHandler();
    p.addUniformDirichletBoundaryCondition(
        ctx,
        Parameters{{"Boundary", boundary},
                   {"Component", component},
                   {"LoadingEvolution",
                    [value](const real t) noexcept { return value * t; }}}) |
        or_die;
  }  // end of imposeDisplacement

  static real getMaximumDifference(const mfem::Vector& a,
                                   const mfem::Vector& b) {
    auto e = real{};
    for (int i = 0; i != a.Size(); ++i) {
      e = std::max(e, std::abs(a[i] - b[i]));
    }
    return e;
  }  // end of getMaximumDifference

  //! \return a key describing a component of the unknowns at a node
  static std::array<long, 4> getKey(const std::array<real, 3>& x,
                                    const int component) {
    return {std::lround(x[0] * 1e6), std::lround(x[1] * 1e6),
            std::lround(x[2] * 1e6), component};
  }  // end of getKey

  /*!
   * \brief get the forces that the constraints apply on the nodes owned by the
   * process, except on the reference nodes, which depend on the partition of
   * the mesh. The keys are the position of the node and the component.
   */
  static std::map<std::array<long, 4>, real> getNodalForces(
      Context& ctx,
      NonLinearEvolutionProblem& p,
      const std::vector<const UniformNormalDisplacementConstraint*>&
          constraints) {
    auto or_die = ctx.getFatalFailureHandler();
    auto lambda = mfem::Vector{};
    p.getConstraintMultipliers(ctx, lambda) | or_die;
    const auto nodes = getOwnedNodes(p);
    const auto n = static_cast<int>(nodes.size());
    auto forces = std::map<std::array<long, 4>, real>{};
    auto offset = 0;
    for (const auto* const c : constraints) {
      const auto& C = c->getConstraintMatrix();
      check(lambda.Size() >= offset + C.Height(), "missing multipliers");
      auto f = mfem::Vector(C.Width());
      C.MultTranspose(mfem::Vector(lambda.GetData() + offset, C.Height()), f);
      offset += C.Height();
      const auto& r = *(c->getCoarseRow());
      for (int i = 0; i != f.Size(); ++i) {
        const auto* const cols = r.GetRowColumns(0);
        if ((f[i] == 0) || (std::find(cols, cols + r.RowSize(0), i) !=
                            cols + r.RowSize(0))) {
          continue;
        }
        forces[getKey(nodes[i % n], i / n)] = f[i];
      }
    }
    check(lambda.Size() == offset, "invalid number of multipliers");
    return forces;
  }  // end of getNodalForces

  /*!
   * \brief check that the displacements and the forces applied by the
   * constraints are the ones given by a sequential resolution, made by each
   * process
   */
  static void compareToSequentialResolution(
      Context& ctx,
      NonLinearEvolutionProblem& p,
      const std::vector<const UniformNormalDisplacementConstraint*>& c,
      NonLinearEvolutionProblem& sequential,
      const std::vector<const UniformNormalDisplacementConstraint*>& c2) {
    check(static_cast<bool>(sequential.solve(ctx, 0, 1)),
          "the sequential resolution failed");
    const auto get_displacements = [](NonLinearEvolutionProblem& problem) {
      const auto nodes = getOwnedNodes(problem);
      const auto n = static_cast<int>(nodes.size());
      const auto& u = problem.getUnknowns(ets);
      auto r = std::map<std::array<long, 4>, real>{};
      for (int i = 0; i != u.Size(); ++i) {
        r[getKey(nodes[i % n], i / n)] = u[i];
      }
      return r;
    };
    // the values which are not described by `b` are not compared: a node may be
    // a reference one in the sequential resolution
    const auto compare = [](const auto& a, const auto& b) {
      return std::all_of(a.begin(), a.end(), [&b](const auto& v) {
        const auto i = b.find(v.first);
        return (i == b.end()) || (std::abs(i->second - v.second) < 1e-9);
      });
    };
    const auto fed = p.getFiniteElementDiscretization();
    check(isTrueOnAllProcesses(
              fed, compare(get_displacements(p), get_displacements(sequential))),
          "invalid displacements");
    check(isTrueOnAllProcesses(fed, compare(getNodalForces(ctx, p, c),
                                            getNodalForces(ctx, sequential, c2))),
          "invalid forces");
  }  // end of compareToSequentialResolution

  //! \return the parameters of the sequential resolutions
  static TestParameters getSequentialParameters(TestParameters parameters) {
    parameters.parallel = 0;
    parameters.linearsolver = 2;
    return parameters;
  }  // end of getSequentialParameters

  /*!
   * \brief the normal displacements of the faces z=1 and x=1 of a cube are
   * uniform. Imposing the computed values with Dirichlet boundary conditions
   * must give the same displacements. The forces applied by the constraints
   * must be the ones given by a sequential resolution.
   */
  template <bool parallel>
  static void checkCube(Context& ctx,
                        const TestParameters& parameters,
                        const Strategy strategy) {
    // values computed by a sequential resolution
    constexpr auto expected =
        std::array<real, 2>{-0.0395493518505, 0.0104506481495};
    const auto build = [&ctx]<bool is_parallel>(
                           std::bool_constant<is_parallel>,
                           const TestParameters& params,
                           const char* const solver) {
      auto m =
          mfem::Mesh::MakeCartesian3D(ne, ne, ne, mfem::Element::HEXAHEDRON);
      auto p = buildProblem<is_parallel>(ctx, params,
                                         distribute<is_parallel>(m), 6, solver);
      imposeDisplacement(ctx, p, 1, 1, 0);
      imposeDisplacement(ctx, p, 1, 2, 0);
      imposeDisplacement(ctx, p, 5, 0, 0);
      return p;
    };
    constexpr auto is_parallel = std::bool_constant<parallel>{};
    auto p = build(is_parallel, parameters, "ConstrainedNewton");
    const auto* const cz = addConstraint(ctx, p, 6, strategy);
    const auto* const cx = addConstraint(ctx, p, 3, strategy);
    check(static_cast<bool>(p.solve(ctx, 0, 1)), "the resolution failed");
    const auto& u = p.getUnknowns(ets);
    const auto values = std::array{cz->getUniformNormalDisplacement(u),
                                   cx->getUniformNormalDisplacement(u)};
    auto p2 = build(is_parallel, parameters, "Newton");
    imposeDisplacement(ctx, p2, 6, 2, values[0]);
    imposeDisplacement(ctx, p2, 3, 0, values[1]);
    check(static_cast<bool>(p2.solve(ctx, 0, 1)),
          "the resolution with imposed displacements failed");
    const auto success = (std::abs(values[0] - expected[0]) < 1e-9) &&
                         (std::abs(values[1] - expected[1]) < 1e-9) &&
                         (getMaximumDifference(u, p2.getUnknowns(ets)) < 1e-10);
    check(isTrueOnAllProcesses(p.getFiniteElementDiscretization(), success),
          "invalid solution for the cube");
    auto p3 = build(std::false_type{}, getSequentialParameters(parameters),
                    "ConstrainedNewton");
    const auto* const cz3 = addConstraint(ctx, p3, 6, Strategy::Elimination);
    const auto* const cx3 = addConstraint(ctx, p3, 3, Strategy::Elimination);
    compareToSequentialResolution(ctx, p, {cz, cx}, p3, {cz3, cx3});
  }  // end of checkCube

  /*!
   * \brief pressure in a spherical cavity whose radial displacement is uniform.
   * Some normals are parallel to the axes.
   */
  template <bool parallel>
  static void checkSphericalCavity(Context& ctx,
                                   const TestParameters& parameters,
                                   const Strategy strategy) {
    const auto build = [&ctx]<bool is_parallel>(
                           std::bool_constant<is_parallel>,
                           const TestParameters& params) {
      auto m =
          mfem::Mesh::MakeCartesian3D(ne, ne, 2, mfem::Element::HEXAHEDRON);
      // each process has nodes in the cavity
      auto mesh = distribute<is_parallel>(m, 0, 1);
      mesh->Transform([](const mfem::Vector& x, mfem::Vector& y) {
        // the normal of the first node is parallel to an axis
        const auto a = x[0] * M_PI / 2;
        const auto b = x[1] * M_PI / 4;
        const auto r = 1 + x[2];
        y.SetSize(3);
        y[0] = r * std::cos(b) * std::cos(a);
        y[1] = r * std::cos(b) * std::sin(a);
        y[2] = r * std::sin(b);
      });
      auto problem = buildProblem<is_parallel>(ctx, params, mesh, 1);
      for (size_type i = 0; i != 3; ++i) {
        imposeDisplacement(ctx, problem, 6, i, 0);
      }
      return problem;
    };
    auto p = build(std::bool_constant<parallel>{}, parameters);
    const auto* const c = addConstraint(ctx, p, 1, strategy);
    check(static_cast<bool>(p.solve(ctx, 0, 1)), "the resolution failed");
    const auto& B = c->getConstraintMatrix();
    auto gap = mfem::Vector(B.Height());
    B.Mult(p.getUnknowns(ets), gap);
    auto success =
        std::abs(c->getUniformNormalDisplacement(p.getUnknowns(ets))) > 1e-3;
    for (int i = 0; i != gap.Size(); ++i) {
      success = success && (std::abs(gap[i]) < 1e-12);
    }
    check(isTrueOnAllProcesses(p.getFiniteElementDiscretization(), success),
          "invalid solution for the spherical cavity");
    auto p2 = build(std::false_type{}, getSequentialParameters(parameters));
    const auto* const c2 = addConstraint(ctx, p2, 1, Strategy::Elimination);
    compareToSequentialResolution(ctx, p, {c}, p2, {c2});
  }  // end of checkSphericalCavity

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    for (const auto s :
         {Strategy::Elimination, Strategy::LagrangeMultipliers}) {
      checkCube<parallel>(ctx, parameters, s);
      checkSphericalCavity<parallel>(ctx, parameters, s);
    }
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the meshes are built by the test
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
