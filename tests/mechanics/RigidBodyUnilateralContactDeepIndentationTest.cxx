/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactDeepIndentationTest.cxx
 * \brief  indentation of a clamped block by a circle, the penetration being
 * larger than the radius of the circle, issue #595
 *
 * The centre of the indenter goes through the reference position of the
 * central node: the rows of the contact and their curvature must be evaluated
 * at the deformed position of the nodes from the beginning of each time step,
 * in the resolution and in the prediction. The test checks, for both
 * enforcement strategies, with and without the prediction of the unknowns,
 * that the computation reaches the end of the loading, that no node penetrates
 * the indenter, and that the force is the one of an independent resolution (a
 * minimisation of the energy, on the same mesh). With the Lagrange
 * multipliers, the prediction shall also save one iteration of the Newton
 * algorithm per time step, which requires the curvature of the contact at the
 * deformed position of the nodes.
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <mfem/fem/coefficient.hpp>
#include <mfem/fem/gridfunc.hpp>
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyHandle.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"

using mfem_mgis::real;

namespace {

  constexpr auto width = real{30};
  constexpr auto height = real{40};
  constexpr auto radius = real{10};
  constexpr auto depth = real{12};
  constexpr auto nsteps = 48;
  //! \brief force on the indenter given by the independent resolution
  constexpr auto expected_force = real{29.589809};

  struct Solution {
    mfem::Vector unknowns;
    //! \brief number of iterations of the Newton algorithm, for all the steps
    mfem_mgis::size_type iterations;
  };

  std::optional<Solution> solve(const std::string& library,
                                const mfem_mgis::Strategy strategy,
                                const bool prediction) {
    using namespace mfem_mgis;
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
    auto m = mfem::Mesh::MakeCartesian2D(10, 20, mfem::Element::QUADRILATERAL,
                                         false, width, height);
    auto mesh = std::make_shared<Mesh<false>>(m);
    const auto fed = construct<FiniteElementDiscretization>(
                         ctx, mesh,
                         Parameters{{"FiniteElementFamily", "H1"},
                                    {"FiniteElementOrder", 1},
                                    {"UnknownsSize", 2}}) |
                     or_die;
    auto problem = construct<NonLinearEvolutionProblem>(
                       ctx, fed, Parameters{{"Hypothesis", "PlaneStrain"}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, library,
                                   "IsotropicLinearElasticity") |
        or_die;
    auto& material = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* s : {&material.s0, &material.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           1.) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 1.) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // bottom, right and left boundaries
    for (const auto b : {1, 2, 4}) {
      for (const auto c : {0, 1}) {
        problem.addBoundaryCondition(
            ctx,
            std::make_unique<UniformDirichletBoundaryCondition>(fed, b, c)) |
            or_die;
      }
    }
    auto contact = std::make_unique<RigidBodyUnilateralContact>(
        fed, std::vector<size_type>{3});
    contact->setStrategy(strategy);
    const auto body =
        RigidBodyFactory::get().generate(
            ctx, "Circle",
            Parameters{
                {"Center", list{width / 2, height + radius}},
                {"Radius", radius},
                {"Motion", Parameters{{"Origin", list{0., 0.}},
                                      {"Velocity", list{0., -depth}}}}}) |
        or_die;
    contact->defineRigidBody(ctx, body) | or_die;
    const auto* const contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    problem.setLinearSolver(ctx, "UMFPackSolver", Parameters{}) | or_die;
    problem.setSolverParameters(ctx, {{"VerbosityLevel", -1},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-10},
                                      {"MaximumNumberOfIterations", 20}}) |
        or_die;
    if (prediction) {
      problem.setPredictionPolicy(
          {.strategy =
               PredictionStrategy::CONSTANT_GRADIENTS_INTEGRATION_PREDICTION});
    }
    auto iterations = size_type{};
    for (auto i = 0; i != nsteps; ++i) {
      const auto r = problem.solve(ctx, real(i) / nsteps, real{1} / nsteps);
      if (!r) {
        std::cerr << "no convergence at the penetration "
                  << depth * (i + 1) / nsteps << ": " << ctx.getErrorMessage()
                  << '\n';
        return {};
      }
      iterations += r.iterations;
      problem.update(ctx) | or_die;
    }
    const auto u = mfem::Vector(problem.getUnknowns(ets));
    auto multipliers = mfem::Vector{};
    problem.getConstraintMultipliers(ctx, multipliers) | or_die;
    auto forces = mfem::Vector(u.Size());
    contact_ptr->getConstraintMatrix().MultTranspose(multipliers, forces);
    // the nodes of the top boundary are outside of the indenter, and some of
    // them are in contact
    auto& fespace = problem.getImplementation<false>().getFiniteElementSpace();
    auto x = mfem::GridFunction(&fespace);
    auto identity = mfem::VectorFunctionCoefficient(
        2, [](const mfem::Vector& p, mfem::Vector& v) { v = p; });
    x.ProjectCoefficient(identity);
    const auto n = fespace.GetNDofs();
    auto contacted = 0;
    for (auto i = 0; i != n; ++i) {
      if (std::abs(x[n + i] - height) > 1e-8) {
        continue;
      }
      const auto d = std::hypot(x[i] + u[i] - width / 2,
                                x[n + i] + u[n + i] - height - radius + depth) -
                     radius;
      if (d < -1e-8) {
        std::cerr << "penetration of the node " << i << ": " << d << '\n';
        return {};
      }
      contacted += (d < 1e-8) ? 1 : 0;
    }
    auto force = real{};
    for (auto i = 0; i != n; ++i) {
      force += forces[n + i];
    }
    if ((contacted != 7) ||
        (std::abs(std::abs(force) - expected_force) > 1e-6 * expected_force)) {
      std::cerr << contacted << " nodes in contact (7 expected), force "
                << std::abs(force) << " (" << expected_force << " expected)\n";
      return {};
    }
    return Solution{.unknowns = u, .iterations = iterations};
  }  // end of solve

}  // end of anonymous namespace

int main(int argc, char** argv) {
  mfem_mgis::initialize(argc, argv);
  if (argc != 2) {
    std::cerr << "usage: " << argv[0] << " <library>\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  using mfem_mgis::Strategy;
  auto success = true;
  auto reference = std::optional<Solution>{};
  for (const auto s : {Strategy::LagrangeMultipliers, Strategy::Elimination}) {
    for (const auto prediction : {false, true}) {
      const auto name =
          std::string{s == Strategy::Elimination ? "elimination"
                                                 : "Lagrange multipliers"} +
          (prediction ? ", with" : ", without") + " prediction: ";
      const auto r = solve(argv[1], s, prediction);
      if (!r) {
        std::cerr << name << "failure\n";
        success = false;
        continue;
      }
      if (!reference) {
        reference = r;
        continue;
      }
      auto du = r->unknowns;
      du -= reference->unknowns;
      if (du.Normlinf() > 1e-7) {
        std::cerr << name << "the solution differs by " << du.Normlinf()
                  << '\n';
        success = false;
      }
      // one iteration less for most of the time steps
      if ((s == Strategy::LagrangeMultipliers) &&
          (r->iterations + (3 * nsteps) / 4 > reference->iterations)) {
        std::cerr << name << r->iterations << " iterations, "
                  << reference->iterations << " without prediction\n";
        success = false;
      }
    }
  }
  mfem_mgis::finalize();
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
