/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactMortarHertzTest.cxx
 * \brief  Test of the mortar discretization of the rigid body unilateral
 * contact constraint (issue #553) on a curved rigid body: the circular
 * indenter of the Hertz test presses on the top boundary of an elastic
 * block. Unlike the flat punch of RigidBodyUnilateralContactMortarTest, the
 * contact normal varies across the contact patch: the mortar rows, which are
 * the integrals of the dual shape functions against the contact normal, are
 * genuinely coupled, the row of a node acting on the degrees of freedom of
 * the nodes of the contact elements containing it. The test checks that the
 * constrained resolution converges, that the contact patch emerges around
 * the indenter axis, and that the contact multipliers are non negative: the
 * normal force carried by a contact node is `lambda_i w_i`, `w_i` being the
 * positive nodal weight of the dual basis.
 *
 * The problem is the half-domain of the Hertz test: the bottom boundary
 * (attribute 2) is clamped, which removes the rigid body modes, and the
 * symmetry cut (attribute 1, x = cx) enforces u_x = 0. The cut lies in the
 * contact patch, the indenter being tangent to the top boundary on the cut:
 * the mortar row of the node at the cut acts on the essential degree of
 * freedom of that node, because the contact normal varies across the contact
 * element containing it. The row is folded into its right-hand side, see the
 * class documentation and issue #553: this test checks the folding of the
 * rows acting partially on essential degrees of freedom. The indentation is
 * prescribed through the motion of the indenter, as in the Hertz test. The
 * analytical Hertz solutions are checked by RigidBodyUnilateralContactHertzTest
 * for the node-to-segment discretization; this test checks the mechanics of
 * the mortar discretization itself.
 * \author Thomas Helfer
 * \date   01/01/2027
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyFactory.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  //! \brief radius of the circular indenter
  constexpr const auto R = mfem_mgis::real(10.0);
  //! \brief x coordinate of the axis of symmetry
  constexpr const auto cx = mfem_mgis::real(0.5);
  //! \brief y coordinate of the top boundary of the block (the contacted
  //! boundary)
  constexpr const auto top = mfem_mgis::real(1.0);
  //! \brief y coordinate of the indenter centre at t = 0; the indenter is
  //! tangent to the top boundary at t = 0
  constexpr const auto cy0 = top + R;
  //! \brief Poisson's ratio of the elastic block
  constexpr const auto nu = mfem_mgis::real(0.3);
  //! \brief first Lame coefficient of the elastic block
  constexpr const auto lambda0 = mfem_mgis::real(3.0);
  //! \brief shear modulus of the elastic block
  constexpr const auto mu = mfem_mgis::real(2.0);
  //! \brief target contact half-width, used to prescribe the indentation
  constexpr const auto btarget = mfem_mgis::real(0.031);
  //! \brief number of time steps
  constexpr const auto nbsteps = mfem_mgis::size_type{4};
  //! \brief total duration of the time loop
  constexpr const auto T = mfem_mgis::real(1.0);

  /*!
   * \brief indentation depth associated with the target contact half-width,
   * solution of the 2D Hertz implicit relation
   * delta = (b^2 / (4 R)) (2 ln(2 R / b) - nu / (1 - nu))
   * \param[in] b: contact half-width
   * \return the indentation depth
   */
  mfem_mgis::real prescribedIndentation(const mfem_mgis::real b) noexcept {
    return (b * b / (4.0 * R)) *
           (2.0 * std::log(2.0 * R / b) - nu / (1.0 - nu));
  }  // end of prescribedIndentation

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  constexpr const auto dim = mfem_mgis::size_type{2};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto success = true;
  // building the non linear problem: a linear elastic material with
  // lambda = 3 and mu = 2 (nu = 0.3) in plane strain
  auto problem = mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
                     ctx,
                     mfem_mgis::Parameters{
                         {"MeshFileName", parameters.mesh_file},
                         {"FiniteElementFamily", "H1"},
                         {"FiniteElementOrder", parameters.order},
                         {"UnknownsSize", dim},
                         {"NumberOfUniformRefinements", 0},
                         {"Hypothesis", "PlaneStrain"},
                         {"NonLinearSolver",
                          mfem_mgis::Parameters{{parameters.nonlinear_solver,
                                                 mfem_mgis::Parameters{}}}},
                         {"Parallel", bool(parameters.parallel)}}) |
                 or_die;
  problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                 parameters.behaviour) |
      or_die;
  auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
  for (auto* const s : {&m1.s0, &m1.s1}) {
    mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                         lambda0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", mu) | or_die;
    mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature", 293.15) |
        or_die;
  }
  // the bottom boundary is clamped, which removes the rigid body modes, and
  // the symmetry cut (attribute 1, x = cx) enforces u_x = 0: the cut lies in
  // the contact patch, the indenter being tangent to the top boundary on the
  // cut: the mortar row of the node at the cut has a non vanishing component
  // on the essential degree of freedom of that node, because the contact
  // normal varies across the contact element containing it. The row is then
  // folded into its right-hand side, see the class documentation and issue
  // #553: without the folding, the enforcement rejects the row
  for (const auto i : {0, 1}) {
    problem.addUniformDirichletBoundaryCondition(
        ctx, mfem_mgis::Parameters{{"Boundary", 2}, {"Component", i}}) |
        or_die;
  }
  problem.addUniformDirichletBoundaryCondition(
      ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", 0}}) | or_die;
  // the contact constraint: the top boundary is in unilateral contact with
  // the circular indenter, whose centre descends with the speed delta / T,
  // with the mortar discretization
  const auto delta = prescribedIndentation(btarget);
  const auto v = delta / T;
  auto contact = mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
                     ctx, problem.getFiniteElementDiscretization(),
                     std::vector<mfem_mgis::size_type>{4}) |
                 or_die;
  contact->setDiscretization("Mortar");
  if (contact->getDiscretization() != "Mortar") {
    mfem_mgis::getErrorStream() << "the mortar discretization was not set\n";
    return EXIT_FAILURE;
  }
  contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
  auto body = mfem_mgis::RigidBodyFactory::get().generate(
      ctx, "Circle",
      mfem_mgis::Parameters{
          {"Center", mfem_mgis::list{cx, cy0}},
          {"Radius", R},
          {"Motion",
           mfem_mgis::Parameters{{"Origin", mfem_mgis::list{0.0, 0.0}},
                                 {"Velocity", mfem_mgis::list{0.0, -v}}}}});
  if (!body) {
    mfem_mgis::getErrorStream()
        << "cannot build the circular indenter with the RigidBodyFactory\n"
        << ctx.getErrorMessage() << "\n";
    return EXIT_FAILURE;
  }
  if (auto r = contact->defineRigidBody(ctx, *body); !r) {
    mfem_mgis::getErrorStream() << "cannot define the circular indenter\n"
                                << ctx.getErrorMessage() << "\n";
    return EXIT_FAILURE;
  }
  auto* contact_ptr = contact.get();
  problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
  // set the linear solver
  mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                         parameters);
  // set the solver parameters
  problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                    {"RelativeTolerance", 1e-10},
                                    {"AbsoluteTolerance", 1e-14},
                                    {"MaximumNumberOfIterations", 10}}) |
      or_die;
  const auto n_candidates =
      contact_ptr->getCandidateConstraintMatrix()->Height();
  // time loop
  auto t = 0.0;
  const auto dt = T / static_cast<mfem_mgis::real>(nbsteps);
  for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
    auto r = problem.solve(ctx, t, dt);
    if (!r) {
      mfem_mgis::getErrorStream()
          << "Non convergence of the nonlinear algorithm\n"
          << ctx.getErrorMessage() << "\n";
      return EXIT_FAILURE;
    }
    problem.update(ctx) | or_die;
    t += dt;
    // the contact is active once the indenter has reached the top boundary
    const auto indentation = v * t;
    const auto is_active = indentation > 0.0;
    const auto n_active = contact_ptr->getConstraintMatrix().Height();
    mfem_mgis::getOutputStream() << "step " << i + 1 << ": indentation "
                                 << indentation << ", active rows: " << n_active
                                 << " (candidates: " << n_candidates << ")\n";
    if (is_active) {
      // the contact patch emerges around the indenter axis: it is not empty
      // and it does not cover the whole contacted boundary
      if ((n_active == 0) || (n_active == n_candidates)) {
        mfem_mgis::getErrorStream()
            << "the contact patch does not emerge around the indenter axis\n";
        success = false;
      }
      // the multipliers are non negative: the normal force carried by a
      // contact node is lambda_i w_i, w_i being positive
      mfem::Vector lambda;
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
      for (auto k = lambda.Size() - n_active; k != lambda.Size(); ++k) {
        lam_min = std::min(lam_min, lambda(k));
      }
      mfem_mgis::getOutputStream()
          << ", smallest contact multiplier: " << lam_min << "\n";
      if (lam_min < -1e-10) {
        mfem_mgis::getErrorStream()
            << "the contact multipliers must be non negative (lambda = "
            << lam_min << ")\n";
        success = false;
      }
    }
  }
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}