/*!
 * \file   tests/UniformNormalDisplacementConstraintTest.cxx
 * \brief  This file tests the uniform normal displacement constraint when the
 * constraint carries non uniform forces: two constrained faces of a cube,
 * where some processes have no node on these faces, and a spherical cavity.
 * The results must not depend on the partition of the mesh.
 * \date   17/12/2026
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <memory>
#include <string_view>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/UniformNormalDisplacementConstraint.hxx"
#include "UnitTestingUtilities.hxx"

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
   * \brief distribute the elements of a mesh of the unit cube. With three
   * processes, the first one has no node on the face z=1 and the second one has
   * no node on the face x=1.
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> distribute(mfem::Mesh& m) {
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      const auto last = mfem::Mpi::WorldSize() - 1;
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        auto x = mfem::Vector{};
        m.GetElementCenter(i, x);
        partition[i] = std::min(x[2] < 0.5 ? 0 : (x[0] < 0.5 ? 1 : 2), last);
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
                 [](const real t) noexcept { return 0.1 * t; })) |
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
      Context& ctx, NonLinearEvolutionProblem& p, const size_type boundary) {
    auto or_die = ctx.getFatalFailureHandler();
    auto c = std::make_unique<UniformNormalDisplacementConstraint>(
        p.getFiniteElementDiscretization(), std::vector<size_type>{boundary});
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

  /*!
   * \brief the normal displacements of the faces z=1 and x=1 of a cube are
   * uniform. Imposing the computed values with Dirichlet boundary conditions
   * must give the same displacements.
   */
  template <bool parallel>
  static void checkCube(Context& ctx, const TestParameters& parameters) {
    // values computed by a sequential resolution
    constexpr auto expected =
        std::array<real, 2>{-0.0395493518505, 0.0104506481495};
    const auto build = [&ctx, &parameters](const char* const solver) {
      auto m =
          mfem::Mesh::MakeCartesian3D(ne, ne, ne, mfem::Element::HEXAHEDRON);
      auto p = buildProblem<parallel>(ctx, parameters, distribute<parallel>(m),
                                      6, solver);
      imposeDisplacement(ctx, p, 1, 1, 0);
      imposeDisplacement(ctx, p, 1, 2, 0);
      imposeDisplacement(ctx, p, 5, 0, 0);
      return p;
    };
    auto p = build("ConstrainedNewton");
    const auto* const cz = addConstraint(ctx, p, 6);
    const auto* const cx = addConstraint(ctx, p, 3);
    check(static_cast<bool>(p.solve(ctx, 0, 1)), "the resolution failed");
    const auto& u = p.getUnknowns(ets);
    const auto values = std::array{cz->getUniformNormalDisplacement(u),
                                   cx->getUniformNormalDisplacement(u)};
    auto p2 = build("Newton");
    imposeDisplacement(ctx, p2, 6, 2, values[0]);
    imposeDisplacement(ctx, p2, 3, 0, values[1]);
    check(static_cast<bool>(p2.solve(ctx, 0, 1)),
          "the resolution with imposed displacements failed");
    const auto success = (std::abs(values[0] - expected[0]) < 1e-9) &&
                         (std::abs(values[1] - expected[1]) < 1e-9) &&
                         (getMaximumDifference(u, p2.getUnknowns(ets)) < 1e-10);
    check(isTrueOnAllProcesses(p.getFiniteElementDiscretization(), success),
          "invalid solution for the cube");
  }  // end of checkCube

  /*!
   * \brief pressure in a spherical cavity whose radial displacement is uniform.
   * Some normals are parallel to the axes.
   */
  template <bool parallel>
  static void checkSphericalCavity(Context& ctx,
                                   const TestParameters& parameters) {
    auto m = mfem::Mesh::MakeCartesian3D(ne, ne, 2, mfem::Element::HEXAHEDRON);
    auto mesh = distribute<parallel>(m);
    mesh->Transform([](const mfem::Vector& x, mfem::Vector& y) {
      const auto a = (2 * x[0] - 1) * M_PI / 4;
      const auto b = (2 * x[1] - 1) * M_PI / 4;
      const auto r = 1 + x[2];
      y.SetSize(3);
      y[0] = r * std::cos(b) * std::cos(a);
      y[1] = r * std::cos(b) * std::sin(a);
      y[2] = r * std::sin(b);
    });
    auto p = buildProblem<parallel>(ctx, parameters, mesh, 1);
    for (size_type i = 0; i != 3; ++i) {
      imposeDisplacement(ctx, p, 6, i, 0);
    }
    const auto* const c = addConstraint(ctx, p, 1);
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
  }  // end of checkSphericalCavity

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    checkCube<parallel>(ctx, parameters);
    checkSphericalCavity<parallel>(ctx, parameters);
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
