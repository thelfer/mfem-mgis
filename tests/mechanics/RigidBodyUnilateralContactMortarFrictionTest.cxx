/*!
 * \file   tests/mechanics/RigidBodyUnilateralContactMortarFrictionTest.cxx
 * \brief  Test of the friction of the mortar discretization of the rigid
 * body unilateral contact constraint (issue #553): the case of the
 * RigidBodyCoulombFrictionTest in two dimensions, run with the mortar
 * discretization: an elastic block is pressed on a flat rigid plane and
 * sheared until it slips, then sheared in the opposite direction. The block
 * is an 8 x 8 mesh of quadrilaterals in plane strain, with lambda = mu: its
 * top boundary is driven by the prescribed displacements of the case, and
 * its bottom boundary is in unilateral contact with the flat rigid plane
 * f(x, y) = y, with the Coulomb friction law of coefficient 0.3.
 *
 * The mortar discretization enforces the normal contact weakly: the gap is
 * integrated over the contact elements against the dual Lagrange multiplier
 * shape functions. For the flat plane and the linear elements of this test,
 * the contact normal is constant over each contact element, hence the
 * biorthogonality condition collapses the mortar rows to the nodal rows of
 * the node-to-segment discretization, scaled by the positive nodal weights
 * of the dual basis: the two discretizations solve the same problem, up to a
 * rescaling of the multipliers conjugate to the rows. The test runs the case
 * with the node-to-segment discretization (the reference), with the mortar
 * discretization and the augmented Lagrangian friction, with the mortar
 * discretization and the interior point friction, with the mortar
 * discretization and the elimination strategy, and with the frictionless
 * contact: the displacements and the contact reactions of the mortar runs
 * must agree with the reference, the friction must change the solution with
 * respect to the frictionless contact, and the contact multipliers must be
 * non negative.
 *
 * The stick/slip states, the slip and the tangential rows are the node-based
 * ones of the node-to-segment discretization: they are exact when the
 * contact normal is locally constant, i.e. identical to the weak tangential
 * rows for the linear elements. The contact laws themselves are checked by
 * RigidBodyCoulombFrictionTest against an independent solver; this test
 * checks the wiring of the mortar discretization.
 *
 * The test runs in parallel computations as well: the elements of the mesh
 * are distributed in a cyclic way over the processes, as in
 * RigidBodyCoulombFrictionTest, so that the contact boundary is split over
 * the processes. The reference state of the nodes of the contact elements
 * owned by the other processes is gathered, and for the flat plane the
 * biorthogonality condition collapses the tangential rows to the degrees of
 * freedom of their own node, which remain processor-local, see issue #640.
 * The interior point run is left out of the parallel variant: the parallel
 * friction is the augmented Lagrangian one, see issue #640. The elimination
 * run is executed in parallel computations as well: the biorthogonality
 * condition collapses the mortar rows to the degrees of freedom of their
 * own node, so that they remain processor-local, see issue #641.
 * \author Thomas Helfer
 * \date   01/01/2027
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/UniformDirichletBoundaryCondition.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/UnitTesting/UnitTestingUtilities.hxx"

namespace {

  //! \brief description of a time step of the case
  struct TimeStep {
    //! \brief displacement of the top of the block
    std::array<mfem_mgis::real, 2> displacement;
  };

  //! \brief description of a run of the friction test
  struct RunDescription {
    //! \brief contact discretization: `NodeToSegment` or `Mortar`
    std::string discretization;
    //! \brief friction coefficient, zero if the contact is frictionless
    mfem_mgis::real friction_coefficient;
    //! \brief friction resolution method, empty if the contact is
    //! frictionless: `AugmentedLagrangian` or `InteriorPoint`
    std::string friction_method;
    //! \brief enforcement strategy: `Elimination` or `LagrangeMultipliers`
    std::string strategy;
  };

  /*!
   * \brief build the problem of the friction test and add the contact
   * constraint described by `run`
   * \tparam parallel: flag stating if a parallel computation is considered
   * \param[in] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] run: description of the run
   * \param[in] steps: the time steps of the case
   * \param[out] contact: the contact constraint added to the problem: it is
   * owned by the problem and stays valid
   * \return the non linear evolution problem
   */
  template <bool parallel>
  mfem_mgis::NonLinearEvolutionProblem buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const RunDescription& run,
      const std::vector<TimeStep>& steps,
      const mfem_mgis::RigidBodyUnilateralContact*& contact) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
    // the mesh of the RigidBodyCoulombFrictionTest in two dimensions: in
    // parallel computations, the elements are distributed in a cyclic way,
    // as in RigidBodyCoulombFrictionTest, so that the contact boundary is
    // split over the processes, see issue #640
    std::shared_ptr<mfem_mgis::Mesh<parallel>> mesh;
#ifdef MFEM_USE_MPI
    if constexpr (parallel) {
      auto m = mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL);
      auto partition = mfem::Array<int>(m.GetNE());
      for (int i = 0; i != m.GetNE(); ++i) {
        partition[i] = i % mfem::Mpi::WorldSize();
      }
      mesh = std::make_shared<mfem_mgis::Mesh<parallel>>(MPI_COMM_WORLD, m,
                                                         partition.GetData());
    } else {
      mesh = std::make_shared<mfem_mgis::Mesh<parallel>>(
          mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL));
    }
#else  /* MFEM_USE_MPI */
    mesh = std::make_shared<mfem_mgis::Mesh<parallel>>(
        mfem::Mesh::MakeCartesian2D(8, 8, mfem::Element::QUADRILATERAL));
#endif /* MFEM_USE_MPI */
    auto fed = mfem_mgis::construct<mfem_mgis::FiniteElementDiscretization>(
                   ctx, mesh,
                   mfem_mgis::Parameters{{"FiniteElementFamily", "H1"},
                                         {"FiniteElementOrder", 1},
                                         {"UnknownsSize", dim}}) |
               or_die;
    auto problem =
        mfem_mgis::construct<mfem_mgis::NonLinearEvolutionProblem>(
            ctx, fed, mfem_mgis::Parameters{{"Hypothesis", "PlaneStrain"}}) |
        or_die;
    // material: linear elasticity with lambda = mu
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m1.s0, &m1.s1}) {
      mgis::behaviour::setMaterialProperty(ctx, *s, "FirstLameCoefficient",
                                           1.0) |
          or_die;
      mgis::behaviour::setMaterialProperty(ctx, *s, "ShearModulus", 1.0) |
          or_die;
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    // the top boundary (attribute 3) is driven by the prescribed
    // displacements of the case: the block is pressed and sheared
    const auto getStep = [&steps](const mfem_mgis::real t) -> const TimeStep& {
      return steps[std::max(std::lround(t), 1l) - 1];
    };
    for (int i = 0; i != dim; ++i) {
      problem.addBoundaryCondition(
          ctx, std::make_unique<mfem_mgis::UniformDirichletBoundaryCondition>(
                   fed, 3, i,
                   [getStep, i](const mfem_mgis::real t) {
                     return getStep(t).displacement[i];
                   })) |
          or_die;
    }
    // the unilateral contact with the flat rigid plane f(x, y) = y is
    // prescribed on the bottom boundary (attribute 1), with the requested
    // discretization and friction model
    auto constraint =
        mfem_mgis::make_unique<mfem_mgis::RigidBodyUnilateralContact>(
            ctx, problem.getFiniteElementDiscretization(),
            std::vector<mfem_mgis::size_type>{1}) |
        or_die;
    constraint->setDiscretization(run.discretization);
    constraint->setStrategy(run.strategy == "LagrangeMultipliers"
                                ? mfem_mgis::Strategy::LagrangeMultipliers
                                : mfem_mgis::Strategy::Elimination);
    if (run.friction_coefficient > 0.0) {
      auto fm = run.friction_method.empty()
                    ? mfem_mgis::Parameters{{"FrictionCoefficient",
                                             run.friction_coefficient}}
                    : mfem_mgis::Parameters{
                          {"FrictionCoefficient", run.friction_coefficient},
                          {"Method", run.friction_method}};
      constraint->setFrictionModel(ctx, mfem_mgis::dict{{"Coulomb", fm}}) |
          or_die;
    }
    constraint->defineRigidBodyOuterSurface(
        ctx,
        [](const mfem_mgis::real, const mfem_mgis::real y,
           const mfem_mgis::real) noexcept { return y; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 0.0; },
        [](const mfem_mgis::real, const mfem_mgis::real,
           const mfem_mgis::real) noexcept { return 1.0; }) |
        or_die;
    contact = constraint.get();
    problem.addBoundaryCondition(ctx, std::move(constraint)) | or_die;
    // set the linear solver
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    if (run.strategy == "Elimination") {
      // the elimination of the multi-point constraints requires its own
      // linear solver when the main one is iterative
      mfem_mgis::unit_tests::setEliminationLinearSolver(
          mfem_mgis::may_abort, ctx, problem, parameters);
    }
    // set the solver parameters: the tolerances of the
    // RigidBodyCoulombFrictionTest
    const auto rel_tol = parameters.relative_tolerance > 0
                             ? parameters.relative_tolerance
                             : (run.strategy == "Elimination" ? 1e-8 : 1e-5);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", rel_tol},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    return problem;
  }  // end of buildProblem

  /*!
   * \brief recover the contact reaction of a resolved problem
   * \param[in] ctx: execution context
   * \param[in] problem: non linear evolution problem
   * \param[in] contact: the contact constraint of the problem
   * \return the contact reaction, in physical units
   */
  mfem::Vector contactReaction(
      mgis::Context& ctx,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      const mfem_mgis::RigidBodyUnilateralContact& contact) {
    auto reaction = mfem::Vector(2);
    reaction = 0.0;
    // the multipliers are laid out per constraint, in the order of the
    // constraints: the multipliers of the contact constraint are the entries
    // of its block, which is the last one as the contact constraint has been
    // added last
    const auto n_rows = contact.getConstraintMatrix().Height();
    mfem::Vector lambda;
    if (!problem.getConstraintMultipliers(ctx, lambda)) {
      mfem_mgis::getErrorStream() << "cannot recover the Lagrange multipliers\n"
                                  << ctx.getErrorMessage() << "\n";
      std::abort();
    }
    if (static_cast<int>(lambda.Size()) < n_rows) {
      mfem_mgis::getErrorStream()
          << "the multipliers do not cover the contact constraint\n";
      std::abort();
    }
    auto contact_lambda = mfem::Vector(n_rows > 0 ? n_rows : 1);
    for (int j = 0; j != n_rows; ++j) {
      contact_lambda(j) = lambda[lambda.Size() - n_rows + j];
    }
    const auto& u = problem.getUnknowns(mfem_mgis::ets);
    reaction += contact.computeContactReaction(contact_lambda, u);
    return reaction;
  }  // end of contactReaction

  /*!
   * \brief squared difference of two unknown vectors and reference norm
   */
  struct DiffNorms {
    mfem_mgis::real diff = 0.0;
    mfem_mgis::real ref = 0.0;
  };

  DiffNorms compareUnknowns(const mfem::Vector& a, const mfem::Vector& b) {
    DiffNorms r;
    if (a.Size() != b.Size()) {
      std::abort();
    }
    for (std::size_t k = 0; k != a.Size(); ++k) {
      const auto d = a(k) - b(k);
      r.diff += d * d;
      r.ref += b(k) * b(k);
    }
    return r;
  }  // end of compareUnknowns

}  // end of anonymous namespace

template <bool parallel>
int run(mgis::Context& ctx,
        const mfem_mgis::unit_tests::TestParameters& parameters) {
  auto or_die = ctx.getFatalFailureHandler();
  auto success = true;
  // the case of the RigidBodyCoulombFrictionTest in two dimensions with
  // mu = 0.3: the block is pressed, sheared until it slips, and sheared in
  // the opposite direction
  const std::vector<TimeStep> steps{{.displacement = {0.0, -0.01}},
                                    {.displacement = {0.002, -0.01}},
                                    {.displacement = {0.02, -0.01}},
                                    {.displacement = {0.0, -0.01}}};
  // the runs: the node-to-segment reference, the mortar discretization
  // with the augmented Lagrangian friction, with the interior point
  // friction and with the elimination strategy, and the frictionless
  // node-to-segment contact: the friction must change the solution. In
  // parallel computations, the interior point run is left out of the
  // parallel scope: the parallel friction is the augmented Lagrangian
  // one, whose tangential rows are exposed and folded, see issue #640.
  // The elimination run is supported in parallel computations on contact
  // patches whose normal is locally constant, see issue #641
  std::vector<RunDescription> runs{{.discretization = "NodeToSegment",
                                    .friction_coefficient = 0.3,
                                    .friction_method = "AugmentedLagrangian",
                                    .strategy = "LagrangeMultipliers"},
                                   {.discretization = "Mortar",
                                    .friction_coefficient = 0.3,
                                    .friction_method = "AugmentedLagrangian",
                                    .strategy = "LagrangeMultipliers"}};
  if (!parallel) {
    runs.push_back({.discretization = "Mortar",
                    .friction_coefficient = 0.3,
                    .friction_method = "InteriorPoint",
                    .strategy = "LagrangeMultipliers"});
  }
  runs.push_back({.discretization = "Mortar",
                  .friction_coefficient = 0.3,
                  .friction_method = "AugmentedLagrangian",
                  .strategy = "Elimination"});
  runs.push_back({.discretization = "NodeToSegment",
                  .friction_coefficient = 0.0,
                  .friction_method = {},
                  .strategy = "LagrangeMultipliers"});
  std::vector<mfem_mgis::NonLinearEvolutionProblem> problems;
  std::vector<const mfem_mgis::RigidBodyUnilateralContact*> contacts;
  problems.reserve(runs.size());
  contacts.reserve(runs.size());
  for (const auto& run : runs) {
    const mfem_mgis::RigidBodyUnilateralContact* contact = nullptr;
    problems.push_back(
        buildProblem<parallel>(ctx, parameters, run, steps, contact));
    contacts.push_back(contact);
  }
  // time loop: the time steps of the RigidBodyCoulombFrictionTest
  for (std::size_t i = 0; i != steps.size(); ++i) {
    for (std::size_t k = 0; k != problems.size(); ++k) {
      auto r = problems[k].solve(ctx, static_cast<mfem_mgis::real>(i), 1);
      if (!r) {
        mfem_mgis::getErrorStream()
            << "Non convergence of the nonlinear algorithm, run " << k
            << ", step " << i + 1 << "\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      problems[k].update(ctx) | or_die;
    }
    // the reference is the node-to-segment run with friction
    const auto& u_ref = problems[0].getUnknowns(mfem_mgis::ets);
    // the mortar runs must agree with the reference: for the flat plane and
    // the linear elements, the mortar rows are the nodal rows scaled by the
    // positive nodal weights of the dual basis, and the two discretizations
    // solve the same problem. The augmented Lagrangian and the elimination
    // runs agree to the round-off errors; the interior point run agrees
    // within the barrier tolerance, which is looser
    const auto alm =
        compareUnknowns(problems[1].getUnknowns(mfem_mgis::ets), u_ref);
    // the interior point run is sequential only, see above. The elimination
    // run is the third one in parallel computations and the fourth one in
    // sequential computations
    const auto elim_run = parallel ? 2 : 3;
    auto ipm = DiffNorms{};
    if (!parallel) {
      ipm = compareUnknowns(problems[2].getUnknowns(mfem_mgis::ets), u_ref);
    }
    const auto elim =
        compareUnknowns(problems[elim_run].getUnknowns(mfem_mgis::ets), u_ref);
    // the friction changes the solution with respect to the frictionless
    // contact: the friction is engaged. The frictionless run is the last one
    const auto fric = compareUnknowns(
        u_ref, problems[parallel ? 3 : 4].getUnknowns(mfem_mgis::ets));
    // the contact reactions must agree between the discretizations
    const auto r_ref = contactReaction(ctx, problems[0], *contacts[0]);
    const auto r_alm = contactReaction(ctx, problems[1], *contacts[1]);
    const auto r_elim =
        contactReaction(ctx, problems[elim_run], *contacts[elim_run]);
    auto r_ipm = mfem::Vector(2);
    if (!parallel) {
      r_ipm = contactReaction(ctx, problems[2], *contacts[2]);
    }
    std::vector<const mfem::Vector*> reactions{&r_alm, &r_elim};
    if (!parallel) {
      reactions.push_back(&r_ipm);
    }
    DiffNorms rr;
    for (int d = 0; d != r_ref.Size(); ++d) {
      for (const auto* r : reactions) {
        const auto v = (*r)(d)-r_ref(d);
        rr.diff += v * v;
        rr.ref += r_ref(d) * r_ref(d);
      }
    }
    mfem_mgis::getOutputStream()
        << "step " << i + 1 << ": mortar (AL) vs reference: " << alm.diff
        << " (norm: " << alm.ref << ")";
    if (!parallel) {
      mfem_mgis::getOutputStream() << ", mortar (IPM): " << ipm.diff;
    }
    mfem_mgis::getOutputStream()
        << ", mortar (Elimination): " << elim.diff << ", friction vs "
        << "frictionless: " << fric.diff << " (norm: " << fric.ref
        << "), reaction error: " << rr.diff << " (norm: " << rr.ref << ")\n";
    if ((alm.diff > 1e-14 * alm.ref + 1e-18) ||
        (rr.diff > 1e-10 * rr.ref + 1e-16) ||
        (elim.diff > 1e-14 * elim.ref + 1e-18) ||
        (!parallel && (ipm.diff > 1e-10 * ipm.ref + 1e-14))) {
      mfem_mgis::getErrorStream()
          << "the mortar discretization does not agree with the "
             "node-to-segment discretization\n";
      success = false;
    }
    if (fric.diff < 1e-8 * fric.ref) {
      mfem_mgis::getErrorStream()
          << "the friction does not change the solution: the friction is "
             "not engaged\n";
      success = false;
    }
    // the normal contact multipliers are non negative: the normal force
    // carried by a contact node is its multiplier times the norm of its
    // exposed normal row, which is positive. The exposed rows mix the normal
    // rows and the tangential rows of the friction path, so the normal
    // multipliers are read through the exposed-row mapping: the tangential
    // multipliers are signed and are not checked here
    for (std::size_t k = 0; k != problems.size(); ++k) {
      mfem::Vector lambda;
      if (!problems[k].getConstraintMultipliers(ctx, lambda)) {
        mfem_mgis::getErrorStream()
            << "cannot recover the Lagrange multipliers\n"
            << ctx.getErrorMessage() << "\n";
        return EXIT_FAILURE;
      }
      const auto& exposed = contacts[k]->getExposedNormalRows();
      auto lam_max = std::numeric_limits<mfem_mgis::real>::lowest();
      for (auto j = 0; j != lambda.Size(); ++j) {
        lam_max = std::max(lam_max, std::abs(lambda(j)));
      }
      auto lam_min = std::numeric_limits<mfem_mgis::real>::max();
      for (std::size_t r = 0; r != exposed.size(); ++r) {
        if (exposed[r] >= 0) {
          lam_min = std::min(lam_min, lambda(exposed[r]));
        }
      }
      // the check is relative to the largest multiplier: the multipliers are
      // conjugate to the raw rows, whose norms span the boundary element
      // scales and the nodal weights of the dual basis
      if ((lam_min < std::numeric_limits<mfem_mgis::real>::max()) &&
          (lam_min < -1e-8 * std::max(lam_max, mfem_mgis::real{1}))) {
        mfem_mgis::getErrorStream()
            << "the normal contact multipliers must be non negative "
               "(lambda = "
            << lam_min << ", run " << k << ", step " << i + 1 << ")\n";
        success = false;
      }
    }
  }
  mfem_mgis::Profiler::OutputManager::printTimeTable(ctx);
  return success ? EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  // options treatment
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
#ifdef MFEM_USE_MPI
  if (parameters.parallel != 0) {
    return run<true>(ctx, parameters);
  }
#endif /* MFEM_USE_MPI */
  return run<false>(ctx, parameters);
}
