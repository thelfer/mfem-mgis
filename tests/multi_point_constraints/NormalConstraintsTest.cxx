/*!
 * \file   tests/multi_point_constraints/NormalConstraintsTest.cxx
 * \brief  This file tests the multi-point constraints built from the normals
 * of the boundaries of a rotated cube: boundaries sharing edges, boundaries
 * given in any order, flat face split into two boundaries, small and large
 * meshes. The results must not depend on the partition of the mesh.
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
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformImposedPressureBoundaryCondition.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief number of elements along each side of the cube
  static constexpr int ne = 4;

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("NormalConstraintsTest: " + std::string{msg});
    }
  }  // end of check

  //! \return the matrix of the rotation applied to the cube
  static mfem::DenseMatrix getRotation() {
    const auto a = std::cos(0.4);
    const auto b = std::sin(0.4);
    auto r1 = mfem::DenseMatrix(3);
    auto r2 = mfem::DenseMatrix(3);
    auto r = mfem::DenseMatrix(3);
    r1 = 0.;
    r2 = 0.;
    r1(0, 0) = r1(1, 1) = r2(1, 1) = r2(2, 2) = a;
    r1(1, 0) = r2(2, 1) = b;
    r1(0, 1) = r2(1, 2) = -b;
    r1(2, 2) = r2(0, 0) = 1.;
    mfem::Mult(r2, r1, r);
    return r;
  }  // end of getRotation

  /*!
   * \brief build a rotated cube. In the frame of the cube, the boundaries are:
   * 1 and 7 (z=0), 2 (y=0), 3 (x=L), 4 (y=L), 5 (x=0), 6 (z=L) and 8 (elements
   * of the face x=L which do not touch the other faces).
   */
  static mfem::Mesh buildMesh(const mfem::Element::Type type, const real L) {
    auto m = mfem::Mesh::MakeCartesian3D(ne, ne, ne, type, L, L, L);
    for (int i = 0; i != m.GetNBE(); ++i) {
      auto vertices = mfem::Array<int>{};
      m.GetBdrElementVertices(i, vertices);
      auto xmax = real{};
      auto interior = true;
      for (const auto v : vertices) {
        const auto* const x = m.GetVertex(v);
        xmax = std::max(xmax, x[0]);
        for (const auto c : {x[1], x[2]}) {
          interior = interior && (c > 0.1 * L) && (c < 0.9 * L);
        }
      }
      if ((m.GetBdrAttribute(i) == 1) && (xmax > 0.6 * L)) {
        m.SetBdrAttribute(i, 7);
      }
      if ((m.GetBdrAttribute(i) == 3) && (interior)) {
        m.SetBdrAttribute(i, 8);
      }
    }
    m.SetAttributes();
    m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
      y.SetSize(3);
      getRotation().Mult(x, y);
    });
    return m;
  }  // end of buildMesh

  template <bool parallel>
  static NonLinearEvolutionProblem buildProblem(
      Context& ctx,
      const TestParameters& parameters,
      const mfem::Element::Type type,
      const real L) {
    auto or_die = ctx.getFatalFailureHandler();
    auto mesh = [&] {
      auto m = buildMesh(type, L);
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m);
      } else {
        return std::make_shared<Mesh<false>>(m);
      }
#else  /* MFEM_USE_MPI */
      return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
    }();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", parameters.order},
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
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    setLinearSolver(may_abort, ctx, p, parameters);
    setEliminationLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 0.},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return p;
  }  // end of buildProblem

  static Parameters getConstraint(const list& boundaries, const real g) {
    return {{"Boundaries", boundaries},
            {"NormalDisplacement",
             [g](const real t) noexcept -> real { return g * t; }}};
  }  // end of getConstraint

  /*!
   * \brief three faces of the cube are moved by `g` along their outward
   * normals and a pressure `p` is applied on the opposite face to one of them.
   * The solution is the sum of a translation and of a uniform strain.
   */
  template <bool parallel>
  static void checkSolution(Context& ctx,
                            const TestParameters& parameters,
                            const mfem::Element::Type type,
                            const real L) {
    const auto g = 1e-3 * L;
    const auto pressure = 1e-2;
    auto or_die = ctx.getFatalFailureHandler();
    auto p = buildProblem<parallel>(ctx, parameters, type, L);
    p.addBoundaryCondition(
        ctx, std::make_unique<UniformImposedPressureBoundaryCondition>(
                 p.getFiniteElementDiscretization(), 6,
                 [pressure](const real t) noexcept { return pressure * t; }, true)) |
        or_die;
    // the boundaries are not sorted
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement",
                    getConstraint({7, 5, 2, 1}, g)) |
        or_die;
    const auto r = p.solve(ctx, 0, 1);
    check(static_cast<bool>(r), "the resolution failed");
    // expected solution, for a Young modulus of 2.5 and a Poisson ratio of 0.25
    auto expected = mfem::VectorFunctionCoefficient(
        3, [g, pressure](const mfem::Vector& x, mfem::Vector& u) {
          const auto rotation = getRotation();
          auto xl = mfem::Vector(3);
          rotation.MultTranspose(x, xl);
          xl[0] = -g + 0.25 * pressure / 2.5 * xl[0];
          xl[1] = -g + 0.25 * pressure / 2.5 * xl[1];
          xl[2] = -g - pressure / 2.5 * xl[2];
          u.SetSize(3);
          rotation.Mult(xl, u);
        });
    auto& fespace =
        p.template getImplementation<parallel>().getFiniteElementSpace();
    auto u = GridFunction<parallel>(&fespace);
    u.SetFromTrueDofs(p.getUnknowns(ets));
    check(u.ComputeMaxError(expected) < 1e-8 * L, "invalid solution");
  }  // end of checkSolution

  //! \brief a constraint added after the first time step is enforced
  template <bool parallel>
  static void checkConstraintAddedLater(Context& ctx,
                                        const TestParameters& parameters) {
    const auto g = 1e-3;
    auto or_die = ctx.getFatalFailureHandler();
    auto p =
        buildProblem<parallel>(ctx, parameters, mfem::Element::HEXAHEDRON, 1.);
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement",
                    getConstraint({1, 2, 5, 7}, 0)) |
        or_die;
    check(static_cast<bool>(p.solve(ctx, 0, 1)), "the first step failed");
    p.update(ctx) | or_die;
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement", getConstraint({8}, g)) |
        or_die;
    check(static_cast<bool>(p.solve(ctx, 1, 1)), "the second step failed");
    // normal displacement of the boundary 8
    const auto rotation = getRotation();
    auto normal = mfem::Vector(3);
    rotation.GetColumn(0, normal);
    auto& fespace =
        p.template getImplementation<parallel>().getFiniteElementSpace();
    auto u = GridFunction<parallel>(&fespace);
    u.SetFromTrueDofs(p.getUnknowns(ets));
    auto error = real{};
    for (int i = 0; i != fespace.GetNBE(); ++i) {
      if (fespace.GetBdrAttribute(i) != 8) {
        continue;
      }
      auto vdofs = mfem::Array<int>{};
      auto values = mfem::Vector{};
      fespace.GetBdrElementVDofs(i, vdofs);
      u.GetSubVector(vdofs, values);
      const auto n = vdofs.Size() / 3;
      for (int j = 0; j != n; ++j) {
        auto un = real{};
        for (int d = 0; d != 3; ++d) {
          un += values[d * n + j] * normal[d];
        }
        error = std::max(error, std::abs(un - 2 * g));
      }
    }
    check(
        isTrueOnAllProcesses(p.getFiniteElementDiscretization(), error < 1e-10),
        "the constraint added after the first step is not enforced");
  }  // end of checkConstraintAddedLater

  /*!
   * \brief a degree of freedom handled by an essential boundary condition
   * cannot be slaved by a multi-point constraint. The conflict is reported
   * when the conflicting boundary condition is added; repeated failures must
   * not desynchronize the processes.
   */
  template <bool parallel>
  static void checkRepeatedFailure(Context& ctx,
                                   const TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    auto p =
        buildProblem<parallel>(ctx, parameters, mfem::Element::HEXAHEDRON, 1.);
    p.addBoundaryCondition(ctx, "ImposedNormalDisplacement",
                    getConstraint({1, 7}, 0)) |
        or_die;
    for (int i = 0; i != 2; ++i) {
      check(!p.addUniformDirichletBoundaryCondition(
                ctx, Parameters{{"Boundary", 2}, {"Component", 1}}),
            "a failure was expected");
      ctx.clearErrorMessages();
    }
  }  // end of checkRepeatedFailure

  template <bool parallel>
  static void execute(Context& ctx, const TestParameters& parameters) {
    for (const auto type :
         {mfem::Element::HEXAHEDRON, mfem::Element::TETRAHEDRON}) {
      for (const auto L : {1., 1e-7, 1e4}) {
        checkSolution<parallel>(ctx, parameters, type, L);
      }
    }
    checkConstraintAddedLater<parallel>(ctx, parameters);
    checkRepeatedFailure<parallel>(ctx, parameters);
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
