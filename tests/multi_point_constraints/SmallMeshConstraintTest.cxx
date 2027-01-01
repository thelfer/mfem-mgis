/*!
 * \file   tests/multi_point_constraints/SmallMeshConstraintTest.cxx
 * \brief  Regression test for the degeneracy check of the constraint rows,
 * see the review of PR 546: the entries of the rows are proportional to the
 * area of the faces, hence they are compared to the norm of the row and not
 * to an absolute threshold. A cube whose side is one micrometre, discretized
 * with four elements per side, is accepted by both strategies, and a unit
 * cube whose corner elements are a million times smaller than the others is
 * accepted by the Lagrange multipliers strategy, although the areas of the
 * faces of the constrained boundary span more than twelve orders of
 * magnitude.
 * \date   25/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Constraints/ImposedNormalDisplacementConstraint.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("SmallMeshConstraintTest: " + std::string{msg});
    }
  }  // end of check

  //! \brief set the elastic moduli of a material
  static void setElasticModuli(Context& ctx,
                               NonLinearEvolutionProblem& p,
                               const size_type id,
                               const real moduli) {
    auto or_die = ctx.getFatalFailureHandler();
    auto& m = p.getMaterial(ctx, id, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const mp : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, mp, moduli) | or_die;
      }
    }
  }  // end of setElasticModuli

  /*!
   * \brief compress a cube whose side is `length`, discretized with `n`
   * elements per side, the cube being clamped on the bottom boundary and the
   * normal displacement being imposed on the top boundary. The entries of the
   * constraint rows are proportional to the area of the faces: when the cube
   * is described in metres and its side is one micrometre, they are smaller
   * than an absolute threshold of 1e-12, hence the degeneracy check of the
   * rows must be relative to the norm of the rows, see the review of PR 546
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] length: side of the cube
   * \param[in] n: number of elements per side
   * \param[in] strategy: strategy of the constraint
   */
  static void checkCompression(Context& ctx,
                               const TestParameters& parameters,
                               const real length,
                               const int n,
                               const Strategy strategy) {
    const auto displacement = real{1e-3} * length;
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed =
        construct<FiniteElementDiscretization>(
            ctx,
            std::make_shared<Mesh<false>>(mfem::Mesh::MakeCartesian3D(
                n, n, n, mfem::Element::HEXAHEDRON, length, length, length)),
            Parameters{{"FiniteElementFamily", "H1"},
                       {"FiniteElementOrder", 1},
                       {"UnknownsSize", 3}}) |
        or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "Tridimensional"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
        or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    setElasticModuli(ctx, p, 1, 1e11);
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const size_type i : {0, 1, 2}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    // the boundary 6 is the top of the cube
    auto constraint = std::make_unique<ImposedNormalDisplacementConstraint>(
        fed, std::vector<size_type>{6},
        [displacement](const real) noexcept { return -displacement; });
    constraint->setStrategy(strategy);
    p.addBoundaryCondition(ctx, std::move(constraint)) | or_die;
    p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto solved = static_cast<bool>(p.solve(ctx, 0, 1));
    const auto msg = solved ? std::string{} : ctx.getErrorMessage();
    check(solved, "the resolution failed: the small elements were rejected" +
                      (msg.empty() ? std::string{} : ": " + msg));
    const auto& u = p.getUnknowns(ets);
    const auto& mesh = fed.getMesh<false>();
    const auto nv = mesh.GetNV();
    for (int i = 0; i != nv; ++i) {
      if (mesh.GetVertex(i)[2] > 0.99 * length) {
        check(std::abs(u[2 * nv + i] + displacement) < 1e-8 * displacement,
              "invalid displacement on the top boundary");
      }
    }
  }  // end of checkCompression

  /*!
   * \brief build a unit cube discretized with 27 hexahedra, whose corner
   * elements are `a` times smaller than the others. The areas of the faces of
   * the top boundary span more than twelve orders of magnitude, hence the
   * entries of the constraint rows span the same range: a row must be tested
   * against its own norm and not against the largest entry of the constraint
   * matrix, which is ruled by the largest faces
   * \param[in] a: side of the corner elements
   * \return the mesh
   */
  static Mesh<false> buildGradedCube(const real a) {
    // coordinates of the nodes along each axis
    const auto coords = std::array<real, 4>{0.0, a, 0.5, 1.0};
    // index of the node (x, y, z) of the structured grid
    constexpr auto npx = 4;
    const auto VTX = [npx](const int x, const int y, const int z) noexcept {
      return x + y * npx + z * npx * npx;
    };
    auto mesh = Mesh<false>(3, npx * npx * npx, 27, 54, 3);
    for (int z = 0; z != npx; ++z) {
      for (int y = 0; y != npx; ++y) {
        for (int x = 0; x != npx; ++x) {
          mesh.AddVertex(coords[x], coords[y], coords[z]);
        }
      }
    }
    // the elements are numbered as MFEM numbers them: the bottom face first
    auto ind = std::array<int, 8>{};
    for (int z = 0; z != 3; ++z) {
      for (int y = 0; y != 3; ++y) {
        for (int x = 0; x != 3; ++x) {
          ind = {VTX(x, y, z),
                 VTX(x + 1, y, z),
                 VTX(x + 1, y + 1, z),
                 VTX(x, y + 1, z),
                 VTX(x, y, z + 1),
                 VTX(x + 1, y, z + 1),
                 VTX(x + 1, y + 1, z + 1),
                 VTX(x, y + 1, z + 1)};
          mesh.AddHex(ind.data(), 1);
        }
      }
    }
    // the boundary elements are oriented as MFEM orients them, hence their
    // normals are outward. The attributes are the ones of MakeCartesian3D:
    // 1 bottom, 2 front, 3 right, 4 back, 5 left and 6 top
    auto bdr = std::array<int, 4>{};
    for (int y = 0; y != 3; ++y) {
      for (int x = 0; x != 3; ++x) {
        bdr = {VTX(x, y, 0), VTX(x, y + 1, 0), VTX(x + 1, y + 1, 0),
               VTX(x + 1, y, 0)};
        mesh.AddBdrQuad(bdr.data(), 1);
        bdr = {VTX(x, y, 3), VTX(x + 1, y, 3), VTX(x + 1, y + 1, 3),
               VTX(x, y + 1, 3)};
        mesh.AddBdrQuad(bdr.data(), 6);
      }
    }
    for (int z = 0; z != 3; ++z) {
      for (int y = 0; y != 3; ++y) {
        bdr = {VTX(0, y, z), VTX(0, y, z + 1), VTX(0, y + 1, z + 1),
               VTX(0, y + 1, z)};
        mesh.AddBdrQuad(bdr.data(), 5);
        bdr = {VTX(3, y, z), VTX(3, y + 1, z), VTX(3, y + 1, z + 1),
               VTX(3, y, z + 1)};
        mesh.AddBdrQuad(bdr.data(), 3);
      }
    }
    for (int z = 0; z != 3; ++z) {
      for (int x = 0; x != 3; ++x) {
        bdr = {VTX(x, 0, z), VTX(x + 1, 0, z), VTX(x + 1, 0, z + 1),
               VTX(x, 0, z + 1)};
        mesh.AddBdrQuad(bdr.data(), 2);
        bdr = {VTX(x, 3, z), VTX(x, 3, z + 1), VTX(x + 1, 3, z + 1),
               VTX(x + 1, 3, z)};
        mesh.AddBdrQuad(bdr.data(), 4);
      }
    }
    mesh.FinalizeTopology();
    mesh.Finalize(false, true);
    return mesh;
  }  // end of buildGradedCube

  /*!
   * \brief compress a unit cube whose corner elements are a million times
   * smaller than the others, the cube being clamped on the bottom boundary
   * and the normal displacement being imposed on the top boundary. The
   * entries of the constraint rows span more than twelve orders of magnitude:
   * the row associated with the corner of the cube has entries which are
   * smaller than 1e-12 times the largest entry of the constraint matrix, so a
   * matrix-wide threshold would reject it, whereas the entries of the row are
   * ruled by the norm of the row, see the review of PR 546
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   */
  static void checkGradedMesh(Context& ctx, const TestParameters& parameters) {
    constexpr auto a = real{1e-7};  // side of the corner elements
    const auto displacement = real{1e-3};
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, std::make_shared<Mesh<false>>(buildGradedCube(a)),
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", 1},
                                    {"UnknownsSize", 3}}) |
                     or_die;
    auto p =
        construct<NonLinearEvolutionProblem>(
            ctx, fed,
            Parameters{{"Hypothesis", "Tridimensional"},
                       {"NonLinearSolver",
                        Parameters{{"ConstrainedNewton", Parameters{}}}}}) |
        or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    setElasticModuli(ctx, p, 1, 1e11);
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const size_type i : {0, 1, 2}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    // the boundary 6 is the top of the cube
    auto constraint = std::make_unique<ImposedNormalDisplacementConstraint>(
        fed, std::vector<size_type>{6},
        [displacement](const real) noexcept { return -displacement; });
    constraint->setStrategy(Strategy::LagrangeMultipliers);
    p.addBoundaryCondition(ctx, std::move(constraint)) | or_die;
    p.setLinearSolver(ctx, "UMFPackSolver", {}) | or_die;
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    const auto solved = static_cast<bool>(p.solve(ctx, 0, 1));
    const auto msg = solved ? std::string{} : ctx.getErrorMessage();
    check(solved, "the resolution failed: the graded mesh was rejected" +
                      (msg.empty() ? std::string{} : ": " + msg));
    const auto& u = p.getUnknowns(ets);
    const auto& mesh = fed.getMesh<false>();
    const auto nv = mesh.GetNV();
    for (int i = 0; i != nv; ++i) {
      if (mesh.GetVertex(i)[2] > 0.99) {
        // the conditioning of the coupled system is poorer than in the
        // uniform cases: the tolerance is looser
        check(std::abs(u[2 * nv + i] + displacement) < 1e-6 * displacement,
              "invalid displacement on the top boundary");
      }
    }
  }  // end of checkGradedMesh

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the meshes are built by the test
  parseCommandLineOptions(parameters, argc, argv);
#ifdef MFEM_USE_SUITESPARSE
  // the cube whose side is one micrometre, with four elements per side: the
  // reviewer of PR 546 reported that both strategies rejected it
  for (const auto strategy : {mfem_mgis::Strategy::Elimination,
                              mfem_mgis::Strategy::LagrangeMultipliers}) {
    checkCompression(ctx, parameters, 1e-6, 4, strategy);
  }
  // the unit cube whose corner elements are a million times smaller: the
  // entries of the constraint rows span more than twelve orders of magnitude
  checkGradedMesh(ctx, parameters);
#endif /* MFEM_USE_SUITESPARSE */
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}