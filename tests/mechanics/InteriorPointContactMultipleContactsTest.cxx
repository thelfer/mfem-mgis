/*!
 * \file   tests/InteriorPointContactMultipleContactsTest.cxx
 * \brief  Test of the interior point contact resolution with several contact
 * constraints (issue #627): the candidate nodes of all the constraints
 * resolved by the interior point method are merged into one second-order
 * cone complementarity problem, coupled only through the structural
 * tangent. A block rests on two rigid bodies and is pressed and sheared.
 * The merged resolution is checked against:
 *
 * - the convergence of the problem with different friction coefficients on
 *   the two contacts: the tangential rows of each constraint are scaled by
 *   its own coefficient;
 * - a single contact constraint whose body is the union of the two circles
 *   (the two circles being disjoint, a node touches at most one of them: the
 *   two formulations are equivalent), with equal friction coefficients;
 * - the same problem with the two constraints and the friction coefficients
 *   swapped together (the physical problem and its solution are the same,
 *   the merge order and the binding of the coefficients to the constraints
 *   are not);
 * - the same problem with the second body moved far away, against the single
 *   contact problem with the first body: the far body carries no candidate
 *   node, and the merged problem must reduce to the single contact problem.
 * \date   31/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <cstdlib>
#include <iostream>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  //! \brief description of a rigid body: a circle under the block
  struct CircleBody {
    //! \brief center of the circle
    std::array<real, 2> center;
    //! \brief radius of the circle
    real radius;
  };

  //! \brief geometry of the contact problem
  enum class ContactGeometry {
    //! two contact constraints, one per circle
    two_contacts,
    //! one contact constraint: the union of the two circles
    union_body,
    //! one contact constraint: the first circle alone
    circle_only
  };

  /*!
   * \return the displacements at the end of each time step, followed by the
   * sum of the reactions of the contacts, relative to the size of the
   * block. A failure of the resolution stops the computation
   * \param[in] ctx: execution context
   * \param[in] parameters: parameters of the test
   * \param[in] method: friction resolution method of the contacts
   * \param[in] mus: friction coefficients of the two circles
   * \param[in] geometry: geometry of the contact problem
   * \param[in] circles: the two circles
   */
  template <bool parallel>
  static std::vector<mfem::Vector> resolve(
      Context& ctx,
      const TestParameters& parameters,
      const std::string& method,
      const std::array<real, 2>& mus,
      ContactGeometry geometry,
      const std::array<CircleBody, 2>& circles) {
    auto or_die = ctx.getFatalFailureHandler();
    // the block: 8 by 8 elements, unit size, resting on the bodies below
    const auto l = real{1};
    auto smesh = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL,
                                             false, l, l);
    auto mesh = [&smesh] {
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        return std::make_shared<Mesh<true>>(MPI_COMM_WORLD, smesh);
      }
#endif /* MFEM_USE_MPI */
      if constexpr (!parallel) {
        return std::make_shared<Mesh<false>>(smesh);
      }
    }();
    auto fed = construct<FiniteElementDiscretization>(
                   ctx, mesh,
                   Parameters{{"FiniteElementFamily", "H1"},
                              {"FiniteElementOrder", 1},
                              {"UnknownsSize", 2}}) |
               or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
             or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m.s0, &m.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 1.0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           1.0) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the top of the block is pressed, sheared and sheared back
    const auto displacements =
        std::vector<std::array<real, 2>>{{0, -0.02}, {0.03, -0.02}, {0, -0.02}};
    for (int i = 0; i != 2; ++i) {
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   fed, 3, i,
                   [&displacements, l, i](const real t) {
                     const auto n = std::max(std::lround(t), 1l);
                     return l * displacements[n - 1][i];
                   })) |
          or_die;
    }
    // the signed distance to a circle and its gradient
    const auto circle_distance = [&l](const CircleBody& c, const real x,
                                      const real y) {
      return std::hypot(x - l * c.center[0], y - l * c.center[1]) -
             l * c.radius;
    };
    const auto circle_gradient = [&l](const CircleBody& c, const real x,
                                      const real y) {
      const auto h = std::hypot(x - l * c.center[0], y - l * c.center[1]);
      return h > 0 ? std::array<real, 2>{(x - l * c.center[0]) / h,
                                         (y - l * c.center[1]) / h}
                   : std::array<real, 2>{0.0, 0.0};
    };
    // the circle whose signed distance defines the body of the constraint
    // number k at (x, y): the constraint's own circle for the merged
    // problem, the nearest circle for the union body, the first circle
    // alone for the single contact problem. It outlives the constraints:
    // the surface functions hold a reference to it
    const auto selected = [&geometry, &circles, &circle_distance](
                              const std::size_t k, const real x, const real y) {
      if (geometry == ContactGeometry::two_contacts) {
        return k;
      }
      if (geometry == ContactGeometry::circle_only) {
        return std::size_t{0};
      }
      return (circle_distance(circles[0], x, y) <=
              circle_distance(circles[1], x, y))
                 ? std::size_t{0}
                 : std::size_t{1};
    };
    // the contact constraints: one per circle for the merged problem, one
    // for the union body or for the first circle alone. The friction method
    // and the coefficient are set before the constraint is added to the
    // problem: the guard on the shared degrees of freedom reads them
    std::vector<const RigidBodyUnilateralContact*> contacts;
    const auto n_contacts = (geometry == ContactGeometry::two_contacts) ? 2 : 1;
    for (std::size_t k = 0; k != n_contacts; ++k) {
      auto contact = std::make_unique<RigidBodyUnilateralContact>(
          fed, std::vector<size_type>{1});
      contact->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
      contact->setFrictionModel(
          ctx,
          dict{{"Coulomb", dict{{"Method", method},
                                {"FrictionCoefficient",
                                 (geometry == ContactGeometry::two_contacts)
                                     ? mus[k]
                                     : mus[0]}}}}) |
          or_die;
      contact->defineRigidBodyOuterSurface(
          ctx,
          [&selected, &circles, &circle_distance, k](const real x, const real y,
                                                     const real) {
            return circle_distance(circles[selected(k, x, y)], x, y);
          },
          [&selected, &circles, &circle_gradient, k](const real x, const real y,
                                                     const real) {
            return circle_gradient(circles[selected(k, x, y)], x, y)[0];
          },
          [&selected, &circles, &circle_gradient, k](const real x, const real y,
                                                     const real) {
            return circle_gradient(circles[selected(k, x, y)], x, y)[1];
          }) |
          or_die;
      contacts.push_back(contact.get());
      p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    }
    unit_tests::setLinearSolver(may_abort, ctx, p, parameters);
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-9},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 20}}) |
        or_die;
    auto states = std::vector<mfem::Vector>{};
    for (std::size_t i = 0; i != displacements.size(); ++i) {
      if (!p.solve(ctx, static_cast<real>(i), 1)) {
        std::cerr << method << ", " << static_cast<int>(geometry)
                  << ", time step " << i + 1 << ": the resolution failed\n";
        break;
      }
      const auto& u = p.getUnknowns(ets);
      auto multipliers = mfem::Vector{};
      // there are no multipliers with the InteriorPointContact method: the
      // reactions are assembled from the resolved contact forces
      std::ignore = p.getConstraintMultipliers(ctx, multipliers);
      // the multipliers of the contacts: the constraint matrices are the
      // only ones, laid out in the order of the constraints
      auto offset = 0;
      auto total = mfem::Vector(2);
      total = 0.0;
      for (std::size_t k = 0; k != contacts.size(); ++k) {
        const auto h = contacts[k]->getConstraintMatrix().Height();
        auto lambda = mfem::Vector(h);
        for (int r = 0; r != h; ++r) {
          lambda[r] = multipliers[offset + r];
        }
        offset += h;
        auto rk = contacts[k]->computeContactReaction(lambda, u);
#ifdef MFEM_USE_MPI
        if constexpr (parallel) {
          MPI_Allreduce(MPI_IN_PLACE, rk.GetData(), rk.Size(),
                        mfem::MPITypeMap<real>::mpi_type, MPI_SUM,
                        MPI_COMM_WORLD);
        }
#endif /* MFEM_USE_MPI */
        for (int j = 0; j != rk.Size(); ++j) {
          total[j] += rk[j];
        }
      }
      auto& state = states.emplace_back(u.Size() + total.Size());
      for (int j = 0; j != u.Size(); ++j) {
        state[j] = u[j] / l;
      }
      for (int j = 0; j != total.Size(); ++j) {
        state[u.Size() + j] = total[j] / l;
      }
      p.update(ctx) | or_die;
    }
    return states;
  }  // end of resolve

  /*!
   * \return true if the two resolutions give the same solution
   * \param[in] name: name of the check
   * \param[in] tolerance: largest difference with the reference solution
   * \param[in] a: first resolution
   * \param[in] b: second resolution
   */
  template <bool parallel>
  static bool agree(const std::string& name,
                    const std::vector<mfem::Vector>& a,
                    const std::vector<mfem::Vector>& b,
                    real tolerance) {
    auto error = real{};
    for (std::size_t i = 0; i != std::min(a.size(), b.size()); ++i) {
      auto difference = a[i];
      difference -= b[i];
      error = std::max(error, static_cast<real>(difference.Normlinf()));
    }
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      MPI_Allreduce(MPI_IN_PLACE, &error, 1, mfem::MPITypeMap<real>::mpi_type,
                    MPI_MAX, MPI_COMM_WORLD);
    }
#endif /* MFEM_USE_MPI */
    const auto success = (a.size() == b.size()) && (error <= tolerance);
    std::cout << name << ": difference " << error
              << (success ? "" : " (failure)") << '\n';
    return success;
  }  // end of agree

  template <bool parallel>
  static bool execute(Context& ctx, const TestParameters& parameters) {
    // the two circles: disjoint, their tops touching the bottom of the block
    const auto near = std::array<CircleBody, 2>{CircleBody{{0.25, -0.2}, 0.2},
                                                CircleBody{{0.75, -0.2}, 0.2}};
    // the second circle moved far away: no candidate node of the block is
    // within its clearance cutoff
    const auto far = std::array<CircleBody, 2>{CircleBody{{0.25, -0.2}, 0.2},
                                               CircleBody{{0.75, -10.0}, 0.2}};
    const auto n_steps = 3;
    auto success = true;
    // the merged problem with different friction coefficients converges: the
    // contact laws are enforced by the path following
    const auto different = resolve<parallel>(
        ctx, parameters, "InteriorPointContact", std::array<real, 2>{0.3, 0.5},
        ContactGeometry::two_contacts, near);
    const auto converged = (different.size() == n_steps);
    std::cout << "InteriorPointContact, mu = 0.3 / 0.5: "
              << (converged ? "converged" : "failure") << '\n';
    success = success && converged;
    // the merged problem with equal friction coefficients agrees with the
    // single contact problem whose body is the union of the two circles
    const auto merged = resolve<parallel>(
        ctx, parameters, "InteriorPointContact", std::array<real, 2>{0.3, 0.3},
        ContactGeometry::two_contacts, near);
    const auto union_body = resolve<parallel>(
        ctx, parameters, "InteriorPointContact", std::array<real, 2>{0.3, 0.0},
        ContactGeometry::union_body, near);
    success =
        agree<parallel>("union body", merged, union_body, 1e-7) && success;
    // the same problem with the constraints and the friction coefficients
    // swapped together: the physical problem is the same
    const auto swapped = resolve<parallel>(
        ctx, parameters, "InteriorPointContact", std::array<real, 2>{0.5, 0.3},
        ContactGeometry::two_contacts,
        std::array<CircleBody, 2>{near[1], near[0]});
    success =
        agree<parallel>("swapped constraints", different, swapped, 1e-6) &&
        success;
    // the second body far away: the merged problem reduces to the single
    // contact problem with the first body
    const auto inert = resolve<parallel>(
        ctx, parameters, "InteriorPointContact", std::array<real, 2>{0.3, 0.5},
        ContactGeometry::two_contacts, far);
    const auto single = resolve<parallel>(
        ctx, parameters, "InteriorPointContact", std::array<real, 2>{0.3, 0.0},
        ContactGeometry::circle_only, near);
    success = agree<parallel>("far body", inert, single, 1e-12) && success;
    // scope 1: the friction-only interior point resolution of the Coulomb
    // law with two contacts: the friction unknowns are carried per
    // constraint record in the coupled system, and the two merged
    // resolutions must agree with the single contact problem whose body is
    // the union of the two circles
    const auto scope1 = resolve<parallel>(ctx, parameters, "InteriorPoint",
                                          std::array<real, 2>{0.3, 0.3},
                                          ContactGeometry::two_contacts, near);
    const auto scope1_union = resolve<parallel>(
        ctx, parameters, "InteriorPoint", std::array<real, 2>{0.3, 0.0},
        ContactGeometry::union_body, near);
    const auto scope1_converged = (scope1.size() == n_steps);
    std::cout << "InteriorPoint, mu = 0.3 / 0.3: "
              << (scope1_converged ? "converged" : "failure") << '\n';
    success = success && scope1_converged;
    success = agree<parallel>("InteriorPoint union body", scope1, scope1_union,
                              1e-6) &&
              success;
    return success;
  }  // end of execute

}  // namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  const auto success = [&ctx, &parameters] {
#ifdef MFEM_USE_MPI
    if (parameters.parallel) {
      return execute<true>(ctx, parameters);
    }
#endif /* MFEM_USE_MPI */
    return execute<false>(ctx, parameters);
  }();
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}  // end of main