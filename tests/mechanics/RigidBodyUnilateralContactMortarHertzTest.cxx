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
 * prescribed through the motion of the indenter, as in the Hertz test.
 *
 * Two aspects of the mortar discretization are checked on this curved
 * patch: the rows are genuinely coupled (the contact normal varies across
 * the contact elements), and the row of the node at the symmetry cut acts
 * partially on an essential degree of freedom and is folded into its
 * right-hand side. The Coulomb friction law is run on this curved patch in
 * sequential computations: the tangential direction of the node at the
 * symmetry cut acts (nearly) wholly on the essential degrees of freedom,
 * the cut enforcing u_x = 0 and the tangent at the indenter axis lying
 * along the cut: it is withheld and the friction force of the direction is
 * the reaction of the boundary condition, exactly as for the withheld
 * node-to-segment tangential rows. Exposing the folded remnant of that row
 * would introduce a numerically degenerate constraint row in the block of
 * the exposed rows: its pivot in the elimination would be tiny and the
 * elimination map ill-conditioned, see rebuildExposedData and issue #553.
 * The friction law is not run on this curved patch in parallel computations:
 * the friction state reads the multipliers of the processor-local rows, and
 * the normal rows with remote columns on a curved patch are global rows. It
 * is run on the flat punch of RigidBodyUnilateralContactMortarFrictionTest,
 * for which the contact normal is constant over the contact elements and the
 * mortar rows collapse to the node-based rows. The analytical Hertz
 * solutions are checked by RigidBodyUnilateralContactHertzTest for the
 * node-to-segment discretization; this test checks the mechanics of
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
#include <utility>
#include <vector>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/MPI.hxx"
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
  //! \brief friction coefficient of the friction phase
  constexpr const auto mu_friction = mfem_mgis::real(0.3);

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

  /*!
   * \brief build the problem of the Hertz test with the mortar discretization
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] with_friction: if true, the Coulomb friction law of
   * coefficient mu_friction is prescribed on the contact
   * \param[out] contact: the contact constraint added to the problem: it is
   * owned by the problem and stays valid
   * \return the non linear evolution problem
   */
  mfem_mgis::NonLinearEvolutionProblem buildHertzProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const bool with_friction,
      const mfem_mgis::RigidBodyUnilateralContact*& contact) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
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
                            mfem_mgis::Parameters{
                                {parameters.nonlinear_solver,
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
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", mu) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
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
        ctx, mfem_mgis::Parameters{{"Boundary", 1}, {"Component", 0}}) |
        or_die;
    // the contact constraint: the top boundary is in unilateral contact with
    // the circular indenter, whose centre descends with the speed delta / T,
    // with the mortar discretization
    const auto delta = prescribedIndentation(btarget);
    const auto v = delta / T;
    auto constraint =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{4}) |
        or_die;
    constraint->setDiscretization("Mortar");
    if (constraint->getDiscretization() != "Mortar") {
      mfem_mgis::getErrorStream() << "the mortar discretization was not set\n";
      std::abort();
    }
    constraint->setStrategy(
        mfem_mgis::unit_tests::constraintStrategy(parameters));
    if (with_friction) {
      constraint->setFrictionModel(
          ctx,
          mfem_mgis::dict{{"Coulomb",
                           mfem_mgis::Parameters{{"FrictionCoefficient",
                                                  mu_friction}}}}) |
          or_die;
    }
    auto body = mfem_mgis::RigidBodyFactory::get().generate(
        ctx, "Circle",
        mfem_mgis::Parameters{{"Center", mfem_mgis::list{cx, cy0}},
                              {"Radius", R},
                              {"Motion",
                               mfem_mgis::Parameters{
                                   {"Origin", mfem_mgis::list{0.0, 0.0}},
                                   {"Velocity", mfem_mgis::list{0.0, -v}}}}});
    if (!body) {
      mfem_mgis::getErrorStream()
          << "cannot build the circular indenter with the RigidBodyFactory\n"
          << ctx.getErrorMessage() << "\n";
      std::abort();
    }
    if (auto r = constraint->defineRigidBody(ctx, *body); !r) {
      mfem_mgis::getErrorStream() << "cannot define the circular indenter\n"
                             << ctx.getErrorMessage() << "\n";
      std::abort();
    }
    contact = constraint.get();
    problem.addBoundaryCondition(ctx, std::move(constraint)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    // set the solver parameters
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return problem;
  }  // end of buildHertzProblem

  /*!
   * \brief run the time loop of the Hertz test and check the contact laws
   * \param[in] ctx: execution context
   * \param[in] label: label of the phase, printed in the error messages
   * \param[in] problem: non linear evolution problem
   * \param[in] contact: the contact constraint of the problem
   * \return true on success
   */
  bool runHertzPhase(mgis::Context& ctx, const std::string& label,
                     mfem_mgis::NonLinearEvolutionProblem& problem,
                     const mfem_mgis::RigidBodyUnilateralContact& contact) {
    auto or_die = ctx.getFatalFailureHandler();
    const auto delta = prescribedIndentation(btarget);
    const auto v = delta / T;
    const auto n_candidates =
        contact.getCandidateConstraintMatrix()->Height();
    // in parallel computations, the contact boundary may be entirely owned by
    // one process: the patch check below applies to the processes owning
    // contact candidates, and a global check ensures that contact candidates
    // exist at least on one process, see below
#ifdef MFEM_USE_MPI
    auto fed = problem.getFiniteElementDiscretization();
    const auto is_parallel = fed.describesAParallelComputation();
    MPI_Comm comm = MPI_COMM_NULL;
    if (is_parallel) {
      comm = fed.getFiniteElementSpace<true>().GetComm();
    }
#endif /* MFEM_USE_MPI */
    auto success = true;
    // time loop
    auto t = 0.0;
    const auto dt = T / static_cast<mfem_mgis::real>(nbsteps);
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      auto r = problem.solve(ctx, t, dt);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm (" << label << ")\n"
            << ctx.getErrorMessage() << "\n";
        return false;
      }
      problem.update(ctx) | or_die;
      t += dt;
      // the contact is active once the indenter has reached the top boundary
      const auto indentation = v * t;
      const auto is_active = indentation > 0.0;
      // the number of exposed normal rows: the exposed rows mix the normal
      // rows and the tangential rows of the friction path
      auto n_exposed = 0;
      for (const auto e : contact.getExposedNormalRows()) {
        n_exposed += e >= 0 ? 1 : 0;
      }
      mfem_mgis::getOutputStream() << label << ", step " << i + 1
                              << ": indentation " << indentation
                              << ", exposed normal rows: " << n_exposed
                              << " (candidates: " << n_candidates << ")\n";
      if (is_active) {
        // the contact patch emerges around the indenter axis: it is not empty
        // and it does not cover the whole contacted boundary. In parallel
        // computations, a process may own no contacted node, e.g. when the
        // partition leaves the whole contact patch to the other process: the
        // check applies to the processes owning contact candidates only, a
        // process without contact having nothing to check, and the verdict is
        // propagated by MPI, a process failing the check failing the test
        if (n_candidates != 0) {
          if ((n_exposed == 0) || (n_exposed == n_candidates)) {
            mfem_mgis::getErrorStream()
                << "the contact patch does not emerge around the indenter axis "
                   "("
                << label << ")\n";
            success = false;
          }
        }
#ifdef MFEM_USE_MPI
        if (is_parallel) {
          // global check: the contact is active, hence contact candidates must
          // be owned by at least one process. A process owning none skips the
          // patch check above, so without this check a partition leaving the
          // whole contact to one process would not be tested at all
          auto all_candidates = n_candidates;
          MPI_Allreduce(&n_candidates, &all_candidates, 1, MPI_INT, MPI_SUM,
                        comm);
          if (all_candidates == 0) {
            mfem_mgis::getErrorStream()
                << "the contact is active, but no process owns a contact "
                   "candidate ("
                << label << ")\n";
            success = false;
          }
        }
#endif /* MFEM_USE_MPI */
        // the normal contact multipliers are non negative: the normal force
        // carried by a contact node is lambda_i w_i, w_i being positive. The
        // multipliers are read through the exposed-row mapping: the exposed
        // rows mix the normal rows and the tangential rows of the friction
        // path. Recovering the multipliers is a collective operation in
        // parallel computations, the rows with remote columns being carried
        // by the parallel multiplier matrix: it is called on all the
        // processes, a process without contact having no exposed row to check
        mfem::Vector lambda;
        if (!problem.getConstraintMultipliers(ctx, lambda)) {
          mfem_mgis::getErrorStream()
              << "cannot recover the Lagrange multipliers\n"
              << ctx.getErrorMessage() << "\n";
          return false;
        }
        auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
        for (const auto e : contact.getExposedNormalRows()) {
          if ((e >= 0) && (e < lambda.Size())) {
            lam_min = std::min(lam_min, lambda(e));
          }
        }
        mfem_mgis::getOutputStream() << ", smallest contact multiplier: " << lam_min
                                << "\n";
        if ((lam_min < std::numeric_limits<mfem_mgis::real>::max()) &&
            (lam_min < -1e-10)) {
          mfem_mgis::getErrorStream()
              << "the contact multipliers must be non negative (lambda = "
              << lam_min << ", " << label << ")\n";
          success = false;
        }
      }
    }
    return success;
  }  // end of runHertzPhase

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  if (parameters.parallel != 0) {
    // the mortar discretization is restricted to the Lagrange multiplier
    // strategy in parallel computations: the rows whose columns span several
    // processes are global rows, which are supported only with this strategy,
    // see AbstractConstraint::getGlobalRows and issue #553. The Coulomb
    // friction law is not run on this curved patch in parallel computations:
    // the friction state reads the multipliers of the processor-local rows,
    // and the normal rows with remote columns on a curved patch are global
    // rows, see the file documentation
    const auto& strategy = parameters.constraint_strategy;
    if (std::string_view{strategy} != "LagrangeMultipliers") {
      mfem_mgis::getErrorStream()
          << "the mortar Hertz test in parallel computations requires the "
             "Lagrange multiplier strategy: the rows whose columns span "
             "several processes are global rows, see issue #553\n";
      return EXIT_FAILURE;
    }
  }
  // the frictionless phase: the contact patch emerges around the indenter
  // axis, the rows are genuinely coupled on this curved patch, and the row
  // acting partially on the symmetry cut is folded into its right-hand side
  const mfem_mgis::RigidBodyUnilateralContact* contact = nullptr;
  auto frictionless = buildHertzProblem(ctx, parameters, false, contact);
  auto success = runHertzPhase(ctx, "frictionless", frictionless, *contact);
  if (parameters.parallel == 0) {
    // the friction phase on the curved patch, in sequential computations:
    // the tangential direction of the node at the symmetry cut acts (nearly)
    // wholly on the essential degrees of freedom, the cut enforcing u_x = 0
    // and the tangent at the indenter axis lying along the cut: it is
    // withheld and the friction force of the direction is the reaction of
    // the boundary condition, see rebuildExposedData and issue #553
    auto frictional = buildHertzProblem(ctx, parameters, true, contact);
    success = runHertzPhase(ctx, "frictional", frictional, *contact) && success;
  }
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
