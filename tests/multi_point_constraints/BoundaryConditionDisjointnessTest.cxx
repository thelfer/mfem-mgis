/*!
 * \file   tests/multi_point_constraints/BoundaryConditionDisjointnessTest.cxx
 * \brief  Test of the guard ensuring that a degree of freedom involved in a
 * multi-point constraint is not handled by another multi-point constraint or
 * by an essential boundary condition.
 *
 * A degree of freedom handled by an essential boundary condition cannot be
 * slaved by a multi-point constraint, the elimination strategy used by the
 * ConstrainedNewtonSolver nonlinear solver requiring that the blocks of
 * constraints do not share degrees of freedom. The guard is checked when a
 * boundary condition or a constraint is added to the problem:
 *
 * - a multi-point constraint is rejected when it handles degrees of freedom
 *   already handled by an essential boundary condition or by another
 *   multi-point constraint;
 * - an essential boundary condition is rejected when it handles degrees of
 *   freedom already handled by a multi-point constraint.
 *
 * Two essential boundary conditions may share degrees of freedom. The check
 * being done degree of freedom by degree of freedom, two multi-point
 * constraints on adjacent boundaries sharing a corner node are accepted, these
 * constraints handling different degrees of freedom at this node. A unilateral
 * constraint may share nodes with an essential boundary condition.
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <vector>
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/BoundaryConditions/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  /*!
   * \brief add the linear elastic material (lambda = mu = 1) to the problem
   * \param[in, out] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] parameters: test parameters
   * \return true on success
   */
  bool addMaterial(mgis::Context& ctx,
                   mfem_mgis::NonLinearEvolutionProblem& problem,
                   const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s0, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "FirstLameCoefficient",
                                         1.0) |
        or_die;
    mgis::behaviour::setMaterialProperty(ctx, m1.s1, "ShearModulus", 1.0) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s0, "Temperature",
                                              293.15) |
        or_die;
    mgis::behaviour::setExternalStateVariable(ctx, m1.s1, "Temperature",
                                              293.15) |
        or_die;
    return true;
  }  // end of addMaterial

  /*!
   * \brief build a nonlinear evolution problem on the mesh selected by the
   * test parameters
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \return the problem, invalid on failure
   */
  std::optional<mfem_mgis::NonLinearEvolutionProblem> buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    return mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
               ctx,
               mfem_mgis::Parameters{
                   {"MeshGenerator", mfem_mgis::unit_tests::cartesian_mesh_generator(2, {1.0, 1.0}, {0.5, 0.5}, {16, 16})},
                   {"FiniteElementFamily", "H1"},
                   {"FiniteElementOrder", parameters.order},
                   {"UnknownsSize", dim},
                   {"NumberOfUniformRefinements", 0},  // faster for testing
                   {"Hypothesis", "PlaneStrain"},
                   {"NonLinearSolver",
                    mfem_mgis::Parameters{{parameters.nonlinear_solver,
                                           mfem_mgis::Parameters{}}}},
                   {"Parallel", bool(parameters.parallel)}}) |
           or_die;
  }  // end of buildProblem

  /*!
   * \brief add an essential boundary condition prescribing the component `c`
   * of the unknowns on the boundary `bid`
   * \param[in, out] ctx: execution context
   * \param[in, out] problem: non linear evolution problem
   * \param[in] fed: finite element discretization
   * \param[in] bid: identifier of the boundary
   * \param[in] c: component of the unknowns
   * \return true on success
   */
  bool addEssentialBoundaryCondition(
      mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const mfem_mgis::size_type bid,
      const mfem_mgis::size_type c) {
    return problem.addBoundaryCondition(
        ctx,
        mfem_mgis::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
            ctx, problem.getFiniteElementDiscretization(), bid, c));
  }  // end of addEssentialBoundaryCondition

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto or_die = ctx.getFatalFailureHandler();
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv, false);
  auto success = true;
  // the normal displacement is constrained on the bottom boundary (attribute
  // 1) by a multi-point constraint, hence the y-component of the unknowns on
  // this boundary is handled: an essential boundary condition prescribing the
  // same component is rejected
  {
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (addEssentialBoundaryCondition(ctx, problem, 1, 1)) {
      mfem_mgis::getErrorStream()
          << "the essential boundary condition should be rejected\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "the essential boundary condition sharing degrees of freedom "
             "with a multi-point constraint is rejected: "
          << ctx.getErrorMessage() << "\n";
    }
  }
  // the essential boundary condition is added first, and the multi-point
  // constraint sharing degrees of freedom with it is rejected
  {
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!addEssentialBoundaryCondition(ctx, problem, 1, 1)) {
      mfem_mgis::getErrorStream()
          << "the essential boundary condition should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint should be rejected\n";
      success = false;
    } else {
      mfem_mgis::getOutputStream()
          << "the multi-point constraint sharing degrees of freedom with an "
             "essential boundary condition is rejected: "
          << ctx.getErrorMessage() << "\n";
    }
  }
  // two essential boundary conditions may share degrees of freedom, here at
  // the corner of the bottom (attribute 1) and right (attribute 2) boundaries
  {
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!addEssentialBoundaryCondition(ctx, problem, 1, 0)) {
      mfem_mgis::getErrorStream()
          << "the first essential boundary condition should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (!addEssentialBoundaryCondition(ctx, problem, 2, 0)) {
      mfem_mgis::getErrorStream()
          << "the essential boundary condition on an adjacent boundary should "
             "be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (!addEssentialBoundaryCondition(ctx, problem, 1, 1)) {
      mfem_mgis::getErrorStream()
          << "the essential boundary condition prescribing another component "
             "should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  // two multi-point constraints on adjacent boundaries sharing a corner node
  // are accepted, these constraints handling different degrees of freedom at
  // this node, and the problem is well posed
  {
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    if (!problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint on the bottom boundary should be "
             "accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    if (!problem.addBoundaryCondition(
            ctx, "ImposedNormalDisplacement",
            mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{2}}})) {
      mfem_mgis::getErrorStream()
          << "the multi-point constraint on the right boundary should be "
             "accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
    // the problem is solved to check that the accepted set of constraints is
    // well posed
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto r = problem.solve(ctx, 0.0, 1.0);
    if (!r) {
      mfem_mgis::getErrorStream()
          << "Non convergence of the nonlinear algorithm\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  // a unilateral constraint on the bottom boundary (attribute 1) shares a
  // corner node with the clamped right boundary (attribute 2), whatever the
  // order in which the conditions are added
  for (const auto constraint_first : {true, false}) {
    auto problem = buildProblem(ctx, parameters) | or_die;
    addMaterial(ctx, problem, parameters) | or_die;
    auto add_constraint = [&ctx, &problem] {
      return problem.addBoundaryCondition(
          ctx, "FractureSurface",
          mfem_mgis::Parameters{{"Boundaries", mfem_mgis::list{1}}});
    };
    auto add_clamping = [&ctx, &problem] {
      return addEssentialBoundaryCondition(ctx, problem, 2, 0) &&
             addEssentialBoundaryCondition(ctx, problem, 2, 1);
    };
    const auto ok = constraint_first ? add_constraint() && add_clamping()
                                     : add_clamping() && add_constraint();
    if (!ok) {
      mfem_mgis::getErrorStream()
          << "a unilateral constraint sharing a corner node with a clamped "
             "boundary should be accepted\n"
          << ctx.getErrorMessage() << "\n";
      success = false;
    }
  }
  // a disc in contact with the bottom boundary, far from the right boundary
  // which is clamped or whose normal displacement is null. The normal of the
  // disc involves both components at the corner node
  for (const auto number_of_components : {1, 2}) {
    for (const auto constraint_first : {true, false}) {
      auto problem = buildProblem(ctx, parameters) | or_die;
      addMaterial(ctx, problem, parameters) | or_die;
      auto add_contact = [&ctx, &problem] {
        // the disc is at a distance -1e-2 of the point (0.3, 0)
        constexpr auto yc = mfem_mgis::real{-0.99};
        auto contact = std::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{1});
        if (!contact->defineRigidBodyOuterSurface(
                ctx,
                [](const auto x, const auto y, const auto) noexcept {
                  return std::hypot(x - 0.3, y - yc) - 1;
                },
                [](const auto x, const auto y, const auto) noexcept {
                  return (x - 0.3) / std::hypot(x - 0.3, y - yc);
                },
                [](const auto x, const auto y, const auto) noexcept {
                  return (y - yc) / std::hypot(x - 0.3, y - yc);
                })) {
          return false;
        }
        return problem.addBoundaryCondition(ctx, std::move(contact));
      };
      auto add_essential_boundary_conditions = [&] {
        auto r = addEssentialBoundaryCondition(ctx, problem, 3, 0) &&
                 addEssentialBoundaryCondition(ctx, problem, 3, 1);
        for (mfem_mgis::size_type c = 0; c != number_of_components; ++c) {
          r = r && addEssentialBoundaryCondition(ctx, problem, 2, c);
        }
        return r;
      };
      auto ok = constraint_first
                    ? add_contact() && add_essential_boundary_conditions()
                    : add_essential_boundary_conditions() && add_contact();
      if (ok) {
        mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx,
                                               problem, parameters);
        problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                          {"RelativeTolerance", 1e-10},
                                          {"AbsoluteTolerance", 1e-14},
                                          {"MaximumNumberOfIterations", 10}}) |
            or_die;
        ok = static_cast<bool>(problem.solve(ctx, 0.0, 1.0));
      }
      if (!ok) {
        mfem_mgis::getErrorStream()
            << "a contact far from a clamped boundary should be accepted\n"
            << ctx.getErrorMessage() << "\n";
        success = false;
      }
    }
  }
#ifdef MFEM_USE_MPI
  // the only node of the second process on the top boundary (attribute 3),
  // whose normal displacement is uniform, also belongs to the right boundary
  // (attribute 2)
  if (parameters.parallel != 0) {
    auto mesh = mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::QUADRILATERAL);
    auto partition = mfem::Array<int>(mesh.GetNE());
    for (int i = 0; i != mesh.GetNE(); ++i) {
      auto x = mfem::Vector{};
      mesh.GetElementCenter(i, x);
      partition[i] =
          (mfem::Mpi::WorldSize() > 1) && (x[0] > 0.75) && (x[1] > 0.75);
    }
    const auto fed =
        mfem_mgis::construct<mfem_mgis::FiniteElementDiscretization>(
            ctx,
            std::make_shared<mfem_mgis::Mesh<true>>(MPI_COMM_WORLD, mesh,
                                                    partition.GetData()),
            mfem_mgis::Parameters{{"FiniteElementFamily", "H1"},
                                  {"FiniteElementOrder", 1},
                                  {"UnknownsSize", 2}}) |
        or_die;
    for (const auto constraint_first : {true, false}) {
      auto problem =
          mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
              ctx, fed,
              mfem_mgis::Parameters{
                  {"Hypothesis", "PlaneStrain"},
                  {"NonLinearSolver",
                   mfem_mgis::Parameters{
                       {"ConstrainedNewton", mfem_mgis::Parameters{}}}}}) |
          or_die;
      auto add_constraint = [&ctx, &problem] {
        return problem.addBoundaryCondition(
            ctx, "UniformNormalDisplacement",
            mfem_mgis::Parameters{{"Boundary", 3}});
      };
      auto add_essential_boundary_condition = [&ctx, &problem] {
        return addEssentialBoundaryCondition(ctx, problem, 2, 1);
      };
      const auto ok =
          constraint_first
              ? add_constraint() && add_essential_boundary_condition()
              : add_essential_boundary_condition() && add_constraint();
      if (ok) {
        mfem_mgis::getErrorStream()
            << "a uniform normal displacement sharing a degree of freedom with "
               "an essential boundary condition should be rejected\n";
        success = false;
      }
      ctx.clearErrorMessages();
    }
  }
#endif /* MFEM_USE_MPI */
  if (!success) {
    mfem_mgis::getErrorStream() << "test failed\n";
    mfem_mgis::finalize();
    return EXIT_FAILURE;
  }
  mfem_mgis::finalize();
  return EXIT_SUCCESS;
}  // end of main
