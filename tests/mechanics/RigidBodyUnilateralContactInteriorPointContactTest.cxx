/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactInteriorPointContactTest.cxx
 * \brief  Validation of the interior point resolution of the contact-friction
 * SOCCP (scope 2, issue #599): a block pressed and sheared on a rigid plane,
 * resolved by the reduced SOCCP path following and by the augmented
 * Lagrangian law of the same problem, the two runs agreeing on the unknowns
 * and on the contact forces
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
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
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace mfem_mgis::unit_tests {

  static void check(const bool b, const std::string_view msg) {
    if (!b) {
      mgis::raise("RigidBodyUnilateralContactInteriorPointContactTest: " +
                  std::string{msg});
    }
  }  // end of check

  // the block: an 8 x 8 square mesh
  static std::shared_ptr<Mesh<false>> buildMesh() {
    return std::make_shared<Mesh<false>>(
        mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL));
  }  // end of buildMesh

  //! \brief description of a time step
  struct TimeStep {
    //! \brief displacement of the top of the block
    std::array<real, 2> displacement;
    //! \brief angle of the rigid plane
    real angle = 0;
  };

  //! \brief the result of a run
  struct CaseResult {
    //! \brief history of the unknowns, one snapshot per time step
    std::vector<std::vector<real>> history;
    //! \brief sum of the equilibrium normal contact forces, per step
    std::vector<real> sum_P_equil;
    //! \brief sum of the equilibrium tangential contact forces, per step
    std::vector<real> sum_T_equil;
    //! \brief sum of the resolved normal contact forces, per step (the
    //! interior point resolution only, else zero)
    std::vector<real> sum_P_ipm;
    //! \brief sum of the resolved tangential contact forces, per step
    std::vector<real> sum_T_ipm;
  };  // end of struct CaseResult

  // run a case with the given friction method: the contact and friction laws
  // are checked at each node in contact and at each time step, from the
  // equilibrium state (route independent). The resolved contact forces of
  // the interior point resolution are compared with the equilibrium ones
  static CaseResult runCase(Context& ctx,
                            const TestParameters& parameters,
                            const std::string& method,
                            const std::vector<TimeStep>& steps) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto d = 2;
    const auto getStep = [&steps](const real t) -> const TimeStep& {
      return steps[std::max(std::lround(t), 1l) - 1];
    };
    auto fed = construct<FiniteElementDiscretization>(
                   ctx, buildMesh(),
                   Parameters{{"FiniteElementFamily", "H1"},
                              {"FiniteElementOrder", 1},
                              {"UnknownsSize", d}}) |
               or_die;
    auto p = construct<NonLinearEvolutionProblem>(
                 ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
             or_die;
    p.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                             parameters.behaviour) |
        or_die;
    auto& m = p.getMaterial(ctx, 1, 0) | or_die;
    const auto moduli = real{1};
    for (auto* const s : {&m.s0, &m.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, moduli) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (int i = 0; i != d; ++i) {
      p.addBoundaryCondition(
          ctx, std::make_unique<UniformDirichletBoundaryCondition>(
                   fed, 3, i,
                   [getStep, i](const real t) {
                     return getStep(t).displacement[i];
                   })) |
          or_die;
    }
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{1});
    contact->setStrategy(mfem_mgis::Strategy::LagrangeMultipliers);
    // the contact discretization is selected by the --contact-discretization
    // option (issue #637): the mortar discretization resolves the reduced
    // SOCCP on the mortar rows, see resolveInteriorPointContactMortar. The
    // contact patch is flat here: the biorthogonality condition collapses the
    // mortar rows to the nodal rows of the node-to-segment discretization
    if (std::string_view{parameters.discretization} == "Mortar") {
      contact->setDiscretization("Mortar");
    }
    // the friction model carries no augmentation parameter: the augmentation
    // of the augmented Lagrangian law is deduced from the stiffness of the
    // contacted nodes, and the augmented Lagrangian machinery is rejected
    // under the interior point methods
    contact->setFrictionModel(
        ctx, dict{{"Coulomb",
                   dict{{"Method", method}, {"FrictionCoefficient", 0.3}}}}) |
        or_die;
    contact->defineRigidBodyOuterSurface(
        ctx,
        [getStep](const real x, const real y, const real t) {
          const auto a = getStep(t).angle;
          return std::cos(a) * y - std::sin(a) * (x - 0.5);
        },
        [getStep](const real, const real, const real t) {
          return -std::sin(getStep(t).angle);
        },
        [getStep](const real, const real, const real t) {
          return std::cos(getStep(t).angle);
        }) |
        or_die;
    auto* const contact_ptr = contact.get();
    p.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    setLinearSolver(may_abort, ctx, p, parameters);
    // tight tolerance: the interior point resolution enforces the contact
    // laws only through the path following at each Newton iterate, so the
    // laws are sharp only at the root of the Newton iteration, which the
    // convergence criterion of the structural residual must pin down
    p.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                {"RelativeTolerance", 1e-10},
                                {"AbsoluteTolerance", 1e-14},
                                {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto& implementation = p.template getImplementation<false>();
    auto& fespace = implementation.getFiniteElementSpace();
    auto positions = mfem::Vector{};
    auto identity = mfem::VectorFunctionCoefficient(
        d, [](const mfem::Vector& x, mfem::Vector& v) { v = x; });
    auto x = GridFunction<false>(&fespace);
    x.ProjectCoefficient(identity);
    x.GetTrueDofs(positions);
    // the nodes of the contact boundary
    auto nodes = std::vector<std::array<int, 2>>{};
    for (int n = 0; n != fespace.GetNDofs(); ++n) {
      auto dofs = std::array<int, 2>{};
      for (int i = 0; i != d; ++i) {
        dofs[i] = fespace.DofToVDof(n, i);
      }
      if ((dofs[0] >= 0) && (std::abs(positions[dofs[1]]) < 1e-12)) {
        nodes.push_back(dofs);
      }
    }
    auto u0 = mfem::Vector(positions.Size());
    u0 = 0.0;
    CaseResult result;
    const auto mu = real{0.3};
    for (std::size_t i = 0; i != steps.size(); ++i) {
      const auto& step = steps[i];
      const auto solved = p.solve(ctx, static_cast<real>(i), 1);
      if (!solved) {
        std::cerr << "the resolution failed (method " << method << ", step "
                  << i << ": " << ctx.getErrorMessage() << ")" << std::endl;
      }
      check(static_cast<bool>(solved), "the resolution failed");
      const auto& u = p.getUnknowns(ets);
      auto nodal_forces = mfem::Vector(u.Size());
      implementation.Mult(u, nodal_forces);
      // the normal and the tangent of the rigid plane
      auto normal = mfem::Vector(d);
      auto tangent = mfem::Vector(d);
      normal[0] = -std::sin(step.angle);
      normal[1] = std::cos(step.angle);
      tangent[0] = std::cos(step.angle);
      tangent[1] = std::sin(step.angle);
      const auto eps = real{1e-7};
      auto sum_P = real{};
      auto sum_T = real{};
      auto success = true;
      for (const auto& dofs : nodes) {
        auto position = mfem::Vector(d);
        auto slip = mfem::Vector(d);
        auto force = mfem::Vector(d);
        for (int j = 0; j != d; ++j) {
          position[j] = positions[dofs[j]] + u[dofs[j]];
          slip[j] = u[dofs[j]] - u0[dofs[j]];
          force[j] = nodal_forces[dofs[j]] / moduli;
        }
        position[0] -= 0.5;
        const auto gap = position * normal;
        const auto normal_force = force * normal;
        slip.Add(-(slip * normal), normal);
        force.Add(-normal_force, normal);
        sum_P += normal_force * moduli;
        sum_T += (force * tangent) * moduli;
        // contact: no penetration, no tension, complementarity. The
        // complementarity is checked in product form: the barrier path
        // settles the product (the invariant the path follows), while the
        // split into an exactly zero gap or an exactly zero force is the
        // combinatorial form of the augmented Lagrangian route, where the
        // membership is decided by the active set
        const auto contact_ok = (gap > -eps) && (normal_force > -eps) &&
                                ((gap < eps) || (normal_force < eps) ||
                                 (gap * normal_force < 1e-8));
        // friction: the Coulomb bound, and the friction force opposite to
        // the slip at the bound
        const auto bound = mu * normal_force;
        const auto bound_ok = (force.Norml2() < bound + eps);
        // the opposition check applies to the sliding nodes only: a sticking
        // node carries a residual slip at the noise floor of the path
        // following (the tangential complementarity is settled by the barrier
        // parameter, not enforced exactly as by an exposed stick row): the
        // slip of the sliding nodes is orders of magnitude above this floor
        auto opposite_ok = true;
        if (const auto s = slip.Norml2(); s > 1e-5) {
          force.Add(bound / s, slip);
          opposite_ok = (force.Norml2() < 10 * eps);
        }
        success = success && contact_ok && bound_ok && opposite_ok;
      }
      check(success, "the contact and friction laws are not satisfied");
      result.sum_P_equil.push_back(sum_P);
      result.sum_T_equil.push_back(sum_T);
      // the resolved contact forces of the reduced SOCCP, compared with the
      // equilibrium ones: the same physical quantity, assembled by the path
      // following or by the equilibrium
      result.sum_P_ipm.push_back(0.0);
      result.sum_T_ipm.push_back(0.0);
      if (method == "InteriorPointContact") {
        auto P = mfem::Vector{};
        auto T = mfem::Vector{};
        const auto has = contact_ptr->getInteriorPointContactForces(P, T);
        check(has, "the interior point resolution did not run");
        for (std::size_t k = 0; k != P.Size(); ++k) {
          result.sum_P_ipm.back() += P[k];
        }
        for (std::size_t k = 0; k != T.Size(); ++k) {
          result.sum_T_ipm.back() += T[k];
        }
      }
      u0 = u;
      p.update(ctx) | or_die;
      result.history.emplace_back(u.Size());
      for (mfem_mgis::size_type j = 0; j != u.Size(); ++j) {
        result.history.back()[j] = u[j];
      }
    }
    if (method == "InteriorPointContact") {
      // the displacement of the last but one time step is imposed again, then
      // this resolution is discarded: its forces must be discarded too
      mfem::Vector P, T, P2, T2;
      const auto n = static_cast<real>(steps.size());
      check(contact_ptr->getInteriorPointContactForces(P, T), "no force");
      check(p.solve(ctx, n - 1, 0.4), "no convergence");
      check(contact_ptr->getInteriorPointContactForces(P2, T2), "no force");
      T2 -= T;
      check(T2.Normlinf() > 1e-6, "the forces do not change");
      p.revert(ctx) | or_die;
      check(contact_ptr->getInteriorPointContactForces(P2, T2), "no force");
      P2 -= P;
      T2 -= T;
      check((P2.Normlinf() == 0) && (T2.Normlinf() == 0),
            "the forces of a discarded time step are not discarded");
    }
    return result;
  }  // end of runCase

  // run the case with the augmented Lagrangian law and with the interior
  // point resolution of the contact-friction SOCCP: the two resolutions
  // converge to the same root, the unknowns agree and the resolved contact
  // forces agree with the equilibrium ones
  static void execute(Context& ctx, const TestParameters& parameters) {
    // the block is pressed, sheared until it slips, sheared more, and
    // sheared in the opposite direction
    const std::vector<TimeStep> steps = {{.displacement = {0, -0.01}},
                                         {.displacement = {0.002, -0.01}},
                                         {.displacement = {0.02, -0.01}},
                                         {.displacement = {0, -0.01}}};
    const auto al = runCase(ctx, parameters, "AugmentedLagrangian", steps);
    const auto ipm = runCase(ctx, parameters, "InteriorPointContact", steps);
    for (std::size_t i = 0; i != al.history.size(); ++i) {
      auto d = real{};
      for (std::size_t j = 0; j != al.history[i].size(); ++j) {
        d = std::max(d, std::abs(al.history[i][j] - ipm.history[i][j]));
      }
      check(d < 1e-6, "the interior point resolution changes the solution");
      // the resolved contact forces agree with the equilibrium ones
      check(std::abs(ipm.sum_P_ipm[i] - al.sum_P_equil[i]) < 1e-6,
            "invalid resolved normal force");
      check(std::abs(ipm.sum_T_ipm[i] - al.sum_T_equil[i]) < 1e-6,
            "invalid resolved tangential force");
      check(std::abs(ipm.sum_P_ipm[i] - ipm.sum_P_equil[i]) < 1e-6,
            "invalid normal force");
      check(std::abs(ipm.sum_T_ipm[i] - ipm.sum_T_equil[i]) < 1e-6,
            "invalid tangential force");
    }
  }  // end of execute

}  // namespace mfem_mgis::unit_tests

int main(int argc, char** argv) {
  using namespace mfem_mgis::unit_tests;
  auto ctx = mgis::Context{};
  auto parameters = TestParameters{};
  mfem_mgis::initialize(argc, argv);
  parameters.mesh_file = "";  // the mesh is built by the test
  parseCommandLineOptions(parameters, argc, argv);
  execute(ctx, parameters);
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main