/*!
 * \file   tests/mechanics/MeshRigidBodyActiveSetTest.cxx
 * \brief  This file tests the convergence of the unilateral contact on rigid
 * bodies described by a mesh whose corners and edges matter:
 *
 * 1. a wedge above a block, which does not touch it: the displacement vanishes;
 * 2. a rectangular punch, whose sides are aligned with nodes of the block: the
 *    solution must not depend on the numbering of its sides. If the sides are
 *    between two nodes, the solution must be the same if only the lower side is
 *    described;
 * 3. a cylindrical die, made of facets, on a block with a rounded top: the
 *    nodes are attracted by the inner corners of the die, the normals must be
 *    smoothed. The reaction is compared to the one of the exact cylinder.
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/mesh/quadrilateral.hpp>
#include <mfem/mesh/segment.hpp>
#include <mfem/mesh/triangle.hpp>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/MeshRigidBody2D.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("MeshRigidBodyActiveSetTest: " + std::string{msg});
    }
  }  // end of check

  /*!
   * \brief block [-1/2, 1/2] x [0, 1], whose top is at the height given by a
   * function of the horizontal coordinate
   */
  template <bool parallel>
  static std::shared_ptr<Mesh<parallel>> buildBlock(
      const std::function<real(real)>& height) {
    auto m = mfem::Mesh::MakeCartesian2D(10, 10, mfem::Element::QUADRILATERAL);
    for (int i = 0; i != m.GetNV(); ++i) {
      auto* const v = m.GetVertex(i);
      v[0] -= 0.5;
      v[1] *= height(v[0]);
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, m);
    } else {
      return std::make_shared<Mesh<false>>(m);
    }
#else  /* MFEM_USE_MPI */
    return std::make_shared<Mesh<false>>(m);
#endif /* MFEM_USE_MPI */
  }  // end of buildBlock

  /*!
   * \brief mesh of a polygon made of triangles sharing the point `c`. The
   * attribute of a side is its index, plus one
   * \param[in] p: vertices, in the counter-clockwise order
   */
  static mfem::Mesh buildPolygon(const std::vector<std::array<real, 2>>& p,
                                 const std::array<real, 2>& c) {
    const auto n = static_cast<int>(p.size());
    auto m = mfem::Mesh(2, n + 1, n, n, 2);
    for (const auto& v : p) {
      m.AddVertex(v[0], v[1]);
    }
    m.AddVertex(c[0], c[1]);
    for (int i = 0; i != n; ++i) {
      m.AddElement(new mfem::Triangle(i, (i + 1) % n, n, 1));
      m.AddBdrElement(new mfem::Segment(i, (i + 1) % n, i + 1));
    }
    m.FinalizeTopology();
    return m;
  }  // end of buildPolygon

  /*!
   * \brief mesh of the half ring 1 < r < 2, y > 0, whose inner surface is a
   * concave cylindrical die
   * \param[in] n: number of elements along the circumference
   */
  static mfem::Mesh buildDie(const int n) {
    auto m = mfem::Mesh(2, 2 * (n + 1), n, 2 * n + 2, 2);
    for (int i = 0; i != n + 1; ++i) {
      const auto t = std::numbers::pi_v<real> * i / n;
      m.AddVertex(std::cos(t), std::sin(t));
      m.AddVertex(2 * std::cos(t), 2 * std::sin(t));
    }
    for (int i = 0; i != n; ++i) {
      m.AddElement(
          new mfem::Quadrilateral(2 * i, 2 * i + 1, 2 * i + 3, 2 * i + 2, 1));
      m.AddBdrElement(new mfem::Segment(2 * i + 2, 2 * i, 1));
      m.AddBdrElement(new mfem::Segment(2 * i + 1, 2 * i + 3, 1));
    }
    m.AddBdrElement(new mfem::Segment(0, 1, 1));
    m.AddBdrElement(new mfem::Segment(2 * n + 1, 2 * n, 1));
    m.FinalizeTopology();
    return m;
  }  // end of buildDie

  /*!
   * \brief same die, described by elements of second order: the midside nodes
   * of the inner and outer surfaces belong to the circles
   */
  static mfem::Mesh buildCurvedDie(const int n) {
    auto m = buildDie(n);
    m.SetCurvature(2);
    m.Transform([n](const mfem::Vector& x, mfem::Vector& y) {
      // middle of a chord
      const auto a = std::atan2(x[1], x[0]) * n / std::numbers::pi_v<real>;
      const auto is_middle = std::abs(a - std::floor(a) - 0.5) < 0.25;
      const auto c = std::cos(std::numbers::pi_v<real> / (2 * n));
      y = x;
      y /= is_middle ? c : 1;
    });
    return m;
  }  // end of buildCurvedDie

  //! \brief outside of a circle
  struct CylindricalDie final : CircleRigidBody2D {
    using CircleRigidBody2D::CircleRigidBody2D;
    real distance(const Point<2>& x, const real t) const noexcept override {
      return -CircleRigidBody2D::distance(x, t);
    }
    Point<2> normal(const Point<2>& x, const real t) const noexcept override {
      return -CircleRigidBody2D::normal(x, t);
    }
    std::optional<tfel::math::tmatrix<2, 2, real>> distanceHessian(
        const Point<2>& x, const real t) const noexcept override {
      const auto h = CircleRigidBody2D::distanceHessian(x, t);
      if (!h.has_value()) {
        return std::nullopt;
      }
      return -(*h);
    }
  };  // end of struct CylindricalDie

  //! \brief results of a computation
  struct Results {
    //! \brief largest displacement
    real displacement;
    //! \brief reaction of the block
    std::array<real, 2> reaction;
  };

  /*!
   * \brief compute the contact between the block and a rigid body, which moves
   * down by 0.05 in 5 time steps
   */
  template <bool parallel>
  static Results compute(
      Context& ctx,
      const TestParameters& parameters,
      const std::function<real(real)>& height,
      const std::function<std::unique_ptr<AbstractRigidBody2D>(
          const RigidBodyMotion2D&)>& build) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, buildBlock<parallel>(height),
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
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the lower side is clamped
    for (const size_type i : {0, 1}) {
      p.addUniformDirichletBoundaryCondition(
          ctx, Parameters{{"Boundary", 1}, {"Component", i}}) |
          or_die;
    }
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{3});
    contact->setStrategy(constraintStrategy(parameters));
    contact->defineRigidBody(
        ctx, build(RigidBodyMotion2D(makePoint<2>(0., 0.),
                                     makeVector<2>(0., -0.01), 0., 0.))) |
        or_die;
    const auto& c = *contact;
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-13},
                                {"MaximumNumberOfIterations", 20}}) |
        or_die;
    for (int i = 0; i != 5; ++i) {
      if (!p.solve(ctx, static_cast<real>(i), 1)) {
        mgis::raise("the resolution failed: " + ctx.getErrorMessage());
      }
      p.update(ctx) | or_die;
    }
    const auto& u = p.getUnknowns(ets);
    // the contact is the only constraint
    auto lambda = mfem::Vector{};
    p.getConstraintMultipliers(ctx, lambda) | or_die;
    const auto f = c.computeContactReaction(lambda, u);
    auto r = Results{.displacement = (u.Size() == 0) ? 0 : u.Normlinf(),
                     .reaction = {f[0], f[1]}};
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &(r.displacement), 1, MPI_DOUBLE, MPI_MAX,
                    MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, r.reaction.data(), 2, MPI_DOUBLE, MPI_SUM,
                    MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    return r;
  }  // end of compute

  //! \brief run a test case, and report its failure
  static void run(bool& success,
                  const std::string_view name,
                  const std::function<void()>& f) {
    try {
      f();
    } catch (std::exception& e) {
      getErrorStream() << "MeshRigidBodyActiveSetTest: " << name << ": "
                       << e.what() << "\n";
      success = false;
    }
  }  // end of run

  template <bool parallel>
  static bool execute(Context& ctx, const TestParameters& parameters) {
    using Points = std::vector<std::array<real, 2>>;
    auto success = true;
    const auto flat = [](const real) noexcept { return real{1}; };
    run(success, "wedge above the block", [&] {
      const auto r = compute<parallel>(
          ctx, parameters, flat, [](const RigidBodyMotion2D& motion) {
            return std::make_unique<MeshRigidBody2D>(
                buildPolygon({{0.03, 1.06}, {0.3, 2.06}, {-0.24, 2.06}},
                             {0.03, 1.8}),
                std::vector<size_type>{}, false, motion);
          });
      check(r.displacement < 1e-14, "the displacement must vanish");
    });
    // rectangular punch of half-width `w`, which touches the block during the
    // third time step
    const auto compute_punch = [&](const real w, const int first_side,
                                   const std::vector<size_type>& sides) {
      const auto r = compute<parallel>(
          ctx, parameters, flat, [&](const RigidBodyMotion2D& motion) {
            auto p = Points{{-w, 1.025}, {w, 1.025}, {w, 2}, {-w, 2}};
            std::rotate(p.begin(), p.begin() + first_side, p.end());
            return std::make_unique<MeshRigidBody2D>(buildPolygon(p, {0., 1.5}),
                                                     sides, false, motion);
          });
      check(std::abs(r.reaction[1]) > 1e-3, "the block must be loaded");
      return r;
    };
    const auto compare = [](const Results& a, const Results& b,
                            const std::string_view msg) {
      check((std::abs(a.reaction[0] - b.reaction[0]) < 1e-9) &&
                (std::abs(a.reaction[1] - b.reaction[1]) < 1e-9),
            msg);
    };
    // the nodes at x = -0.3 and x = 0.3 are inside the vertical strip defined
    // by the punch, up to a round-off error
    run(success, "numbering of the sides of the punch", [&] {
      const auto w = std::nextafter(std::nextafter(real{0.3}, 1), 1);
      const auto reference = compute_punch(w, 0, {});
      for (const auto i : {1, 2, 3}) {
        compare(compute_punch(w, i, {}), reference,
                "the solution depends on the numbering of the sides");
      }
    });
    // the edges of the punch are between two nodes
    run(success, "lower side of the punch", [&] {
      compare(compute_punch(0.35, 0, {1}), compute_punch(0.35, 0, {}),
              "the solution depends on the sides which are not in contact");
    });
    // die of radius 1, on a block whose top has a radius of 0.9
    run(success, "cylindrical die", [&] {
      const auto rounded = [](const real x) noexcept {
        return 0.1 + std::sqrt(0.81 - x * x);
      };
      const auto expected = compute<parallel>(
          ctx, parameters, rounded, [](const RigidBodyMotion2D& motion) {
            return std::make_unique<CylindricalDie>(makePoint<2>(0., 0.), 1.,
                                                    motion);
          });
      // the vertex at the bottom of the die is above the middle of the block
      const auto file = std::string{"MeshRigidBodyActiveSetTest-"} +
                        parameters.constraint_strategy +
                        (parallel ? "-parallel" : "") + ".mesh";
      auto is_main_process = true;
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        is_main_process = mfem::Mpi::WorldRank() == 0;
      }
#endif /* MFEM_USE_MPI */
      if (is_main_process) {
        auto f = std::ofstream(file);
        f.precision(17);
        buildDie(64).Print(f);
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        MPI_Barrier(MPI_COMM_WORLD);
      }
#endif /* MFEM_USE_MPI */
      const auto r = compute<parallel>(
          ctx, parameters, rounded, [&](const RigidBodyMotion2D&) {
            return std::make_unique<MeshRigidBody2D>(
                ctx, Parameters{{"MeshFileName", file},
                                {"SmoothingAngle", 30.},
                                {"Motion",
                                 Parameters{{"Velocity", list{0., -0.01}}}}});
          });
      check(std::abs(r.reaction[0]) < 1e-9, "the reaction must be vertical");
      check(std::abs(r.reaction[1] - expected.reaction[1]) <
                0.005 * std::abs(expected.reaction[1]),
            "invalid reaction: " + std::to_string(r.reaction[1]) +
                " (expected: " + std::to_string(expected.reaction[1]) + ")");
    });
    // the same die, described by a few facets of second order, is much more
    // accurate and does not require any smoothing
    run(success, "curved cylindrical die", [&] {
      const auto rounded = [](const real x) noexcept {
        return 0.1 + std::sqrt(0.81 - x * x);
      };
      const auto expected = compute<parallel>(
          ctx, parameters, rounded, [](const RigidBodyMotion2D& motion) {
            return std::make_unique<CylindricalDie>(makePoint<2>(0., 0.), 1.,
                                                    motion);
          });
      const auto r = compute<parallel>(
          ctx, parameters, rounded, [&](const RigidBodyMotion2D& motion) {
            return std::make_unique<MeshRigidBody2D>(
                buildCurvedDie(16), std::vector<size_type>{}, false, motion);
          });
      check(std::abs(r.reaction[1] - expected.reaction[1]) <
                1e-4 * std::abs(expected.reaction[1]),
            "invalid reaction: " + std::to_string(r.reaction[1]) +
                " (expected: " + std::to_string(expected.reaction[1]) + ")");
    });
    return success;
  }  // end of execute

}  // end of namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  auto success = false;
  if (parameters.parallel != 0) {
#ifdef MFEM_USE_MPI
    success = execute<true>(ctx, parameters);
#endif /* MFEM_USE_MPI */
  } else {
    success = execute<false>(ctx, parameters);
  }
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
