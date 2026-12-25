/*!
 * \file   tests/RigidBodyUnilateralContactCurvatureTest.cxx
 * \brief  verification of the curvature term of the KKT tangent of the
 * unilateral contact constraint with an analytic rigid body, issue #582
 *
 * A circular indenter presses the top boundary of an elastic block under the
 * finite strain hypothesis, as in
 * RigidBodyUnilateralContactConsistentLinearizationTest. The contact rows are
 * refreshed at the deformed position of the nodes at each active-set
 * iteration (contribution 1), so the rows of the constraint depend on the
 * unknowns: the residual of an active row reads
 *
 * ```
 * c_i(u) = h_i sigma_i d(x_i + u_i, t)
 * ```
 *
 * where `d(x, t)` is the signed distance to the rigid body outer surface,
 * `h_i` the boundary element scale of the node and `sigma_i` the orientation
 * factor of the row. The consistent linearization of the coupled KKT system
 * adds the curvature term `sum_i lambda_i grad^2 c_i(u)` to its (1, 1) block
 * (contribution 2), the surface curvature weighted by the multiplier.
 *
 * The test checks the term at three levels:
 *
 * 1. the hook itself: `accumulateCurvatureHessian` is called with unit
 *    weights on the active rows and the accumulated matrix is compared with
 *    `sum_i h_i sigma_i grad^2 d(x_i + u_i, t)`, the Hessian of the signed
 *    distance being recovered by central differences of the normal of the
 *    indenter, independently of the body implementation. This checks the
 *    degrees of freedom of each block, the row scale, the orientation factor,
 *    the deformed position of the nodes, the global frame and the symmetry;
 * 2. the small strain hypothesis: the gap being measured at the reference
 *    position of the nodes, the rows are constant with respect to the
 *    unknowns and the hook contributes nothing;
 * 3. the enforcement: under the Lagrange multipliers strategy, the weights
 *    passed to the hook by the coupled KKT assembly are the physical
 *    multipliers of the rows, as returned by
 *    `NonLinearEvolutionProblem::getConstraintMultipliers`.
 *
 * The indentation is finally computed with the Lagrange multipliers strategy,
 * with a fine and a coarse time discretization: the assembled curvature term
 * must leave the solution untouched, the fixed point of the active-set
 * iteration being independent of the linearization.
 *
 * The bodies without curvature (flat bodies, general bodies defined by an
 * implicit surface) contribute nothing to the term: the linearization is then
 * incomplete (quasi-Newton), the contact normal still following the deformed
 * position of the nodes. This fallback is checked end to end by
 * RigidBodyUnilateralContactActiveSetTestLM, which runs on a general body.
 *
 * \author Thomas Helfer
 * \date   25/12/2026
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <string_view>
#include <vector>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include <mfem/fem/coefficient.hpp>
#include <mfem/fem/gridfunc.hpp>
#include "MFEMMGIS/Constraints/RigidBody/CircleRigidBody2D.hxx"
#include "MFEMMGIS/Constraints/RigidBody/RigidBodyMotion2D.hxx"
#include "MFEMMGIS/Constraints/RigidBodyUnilateralContact.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "UnitTestingUtilities.hxx"

using tfel::math::makeTVector2D;

namespace {

  //! \brief radius of the circular indenter
  constexpr const auto R = mfem_mgis::real(2.0);
  //! \brief y coordinate of the centre of the indenter at t = 0: its lowest
  //! point, at y = 1.1, lies just above the top boundary of the block
  constexpr const auto cy0 = mfem_mgis::real(3.1);
  //! \brief total duration of the time loop
  constexpr const auto T = mfem_mgis::real(4.0);
  //! \brief total descent of the indenter: its lowest point goes from 1.1 to
  //! 1.1 - descent, hence the indentation of the top boundary (y = 1) is
  //! descent - 0.1
  constexpr const auto descent = mfem_mgis::real(0.24);

  /*!
   * \brief build a non linear evolution problem solved with the
   * ConstrainedNewtonSolver: a linear elastic material with lambda = mu = 1
   * in plane strain. The bottom boundary (attribute 2) is clamped, which
   * removes the rigid body modes and makes the problem well posed. It shares
   * no node with the contacted top boundary (attribute 4)
   */
  mfem_mgis::NonLinearEvolutionProblem buildProblem(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters) {
    auto or_die = ctx.getFatalFailureHandler();
    constexpr const auto dim = mfem_mgis::size_type{2};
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
                            mfem_mgis::Parameters{{"ConstrainedNewton",
                                                   mfem_mgis::Parameters{}}}},
                           {"Parallel", bool(parameters.parallel)}}) |
                   or_die;
    problem.addBehaviourIntegrator(ctx, "Mechanics", 1, parameters.library,
                                   parameters.behaviour) |
        or_die;
    auto& m1 = problem.getMaterial(ctx, 1, 0) | or_die;
    for (auto* const s : {&m1.s0, &m1.s1}) {
      for (const auto* const n : {"FirstLameCoefficient", "ShearModulus"}) {
        mgis::behaviour::setMaterialProperty(ctx, *s, n, 1.0) | or_die;
      }
      mgis::behaviour::setExternalStateVariable(ctx, *s, "Temperature",
                                                293.15) |
          or_die;
    }
    for (const auto i : {0, 1}) {
      problem.addUniformDirichletBoundaryCondition(
          ctx, mfem_mgis::Parameters{{"Boundary", 2}, {"Component", i}}) |
          or_die;
    }
    return problem;
  }  // end of buildProblem

  /*!
   * \brief a contact constraint recording the row weights passed to the
   * curvature hook by the enforcement
   */
  struct RecordingContact : mfem_mgis::RigidBodyUnilateralContact {
    //! \brief inherited constructors
    using mfem_mgis::RigidBodyUnilateralContact::RigidBodyUnilateralContact;
    //! \brief row weights recorded at each call to the curvature hook, in
    //! call order
    mutable std::vector<std::vector<mfem_mgis::real>> recorded_weights;
    void accumulateCurvatureHessian(
        mfem::SparseMatrix& hessian,
        const mfem::Vector& row_multipliers,
        const mfem::Vector& u) const noexcept override {
      auto weights = std::vector<mfem_mgis::real>{};
      weights.reserve(row_multipliers.Size());
      for (int i = 0; i != row_multipliers.Size(); ++i) {
        weights.push_back(row_multipliers[i]);
      }
      this->recorded_weights.push_back(std::move(weights));
      mfem_mgis::RigidBodyUnilateralContact::accumulateCurvatureHessian(
          hessian, row_multipliers, u);
    }
  };  // end of struct RecordingContact

  /*!
   * \brief report the result of a check
   */
  struct Checker {
    //! \brief false as soon as a check fails
    bool ok = true;
    void operator()(const bool b, const std::string_view msg) noexcept {
      if (!b) {
        mfem_mgis::getErrorStream() << msg << "\n";
        this->ok = false;
      }
    }
  };  // end of struct Checker

  template <bool parallel>
  struct RunResult {
    //! \brief final unknowns, local true degrees of freedom
    mfem::Vector u;
    //! \brief number of active rows
    int n_active = 0;
  };  // end of struct RunResult

  /*!
   * \brief run the indentation and return the final unknowns. The indenter is
   * a circle of radius R whose centre descends from cy0 with the speed
   * descent / T, so that the total descent over the time loop is `descent`,
   * whatever the number of steps
   * \param[in, out] ctx: execution context
   * \param[in] parameters: test parameters
   * \param[in] nbsteps: number of time steps
   * \param[in] small_strain: small strain hypothesis
   * \param[in] post: check run on the problem, the constraint and the final
   * unknowns, while they are alive
   * \return the final unknowns and the number of active rows
   */
  template <bool parallel>
  RunResult<parallel> runIndentation(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      const mfem_mgis::size_type nbsteps,
      const bool small_strain,
      const std::function<void(mfem_mgis::NonLinearEvolutionProblem&,
                               RecordingContact&,
                               const mfem::Vector&)>& post) {
    auto or_die = ctx.getFatalFailureHandler();
    auto problem = buildProblem(ctx, parameters);
    const auto speed = descent / T;
    auto contact = mfem_mgis::make_unique<RecordingContact>(
                       ctx, problem.getFiniteElementDiscretization(),
                       std::vector<mfem_mgis::size_type>{4}) |
                   or_die;
    contact->defineRigidBody(
        ctx, std::make_unique<mfem_mgis::CircleRigidBody2D>(
                 makeTVector2D(0.5, cy0), R,
                 mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 0.0),
                                              makeTVector2D(0.0, -speed), 0.0,
                                              0.0))) |
        or_die;
    contact->setSmallStrainHypothesis(small_strain);
    contact->setStrategy(mfem_mgis::unit_tests::constraintStrategy(parameters));
    auto* contact_ptr = contact.get();
    problem.addBoundaryCondition(ctx, std::move(contact)) | or_die;
    mfem_mgis::unit_tests::setLinearSolver(mfem_mgis::may_abort, ctx, problem,
                                           parameters);
    problem.setSolverParameters(ctx, {{"VerbosityLevel", 0},
                                      {"RelativeTolerance", 1e-10},
                                      {"AbsoluteTolerance", 1e-14},
                                      {"MaximumNumberOfIterations", 10}}) |
        or_die;
    auto t = mfem_mgis::real{};
    const auto dt = T / static_cast<mfem_mgis::real>(nbsteps);
    for (mfem_mgis::size_type i = 0; i != nbsteps; ++i) {
      if (!problem.solve(ctx, t, dt)) {
        mfem_mgis::getErrorStream()
            << "non convergence of the nonlinear algorithm (" << nbsteps
            << " steps)\n"
            << ctx.getErrorMessage() << "\n";
        std::exit(EXIT_FAILURE);
      }
      problem.update(ctx) | or_die;
      t += dt;
    }
    RunResult<parallel> result;
    result.u = problem.getUnknowns(mfem_mgis::ets);
    result.n_active = contact_ptr->getConstraintMatrix().Height();
    if (post) {
      post(problem, *contact_ptr, result.u);
    }
    return result;
  }  // end of runIndentation

  /*!
   * \brief coordinates of the nodes owning each true degree of freedom,
   * obtained by projecting the coordinate functions onto the finite element
   * space, as in RigidBodyUnilateralContactHertzTest: this avoids any
   * assumption on the numbering of the local degrees of freedom
   */
  template <bool parallel>
  std::vector<std::vector<mfem_mgis::real>> nodeCoordinates(
      mfem_mgis::NonLinearEvolutionProblem& problem) {
    auto fed = problem.getFiniteElementDiscretization();
    const auto n_per_comp =
        parallel ? fed.getFiniteElementSpace<true>().GetTrueVSize() / 2
                 : fed.getMesh<false>().GetNV();
    auto coords = std::vector<std::vector<mfem_mgis::real>>(
        2, std::vector<mfem_mgis::real>(n_per_comp));
#ifdef MFEM_USE_MPI
    if (parallel) {
      // the finite element space is not modified, hence the const_cast
      auto& fespace = const_cast<mfem_mgis::FiniteElementSpace<true>&>(
          fed.getFiniteElementSpace<true>());
      for (auto d = 0; d != 2; ++d) {
        mfem::VectorFunctionCoefficient coeff(
            2, [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
        mfem_mgis::GridFunction<true> f(&fespace);
        f.ProjectCoefficient(coeff);
        mfem::Vector values;
        f.GetTrueDofs(values);
        for (auto t = 0; t != n_per_comp; ++t) {
          coords[d][t] = values[t];
        }
      }
      return coords;
    }
#endif /* MFEM_USE_MPI */
    auto& fespace = const_cast<mfem_mgis::FiniteElementSpace<false>&>(
        fed.getFiniteElementSpace<false>());
    for (auto d = 0; d != 2; ++d) {
      mfem::VectorFunctionCoefficient coeff(
          2, [d](const mfem::Vector& x, mfem::Vector& v) { v = x[d]; });
      mfem_mgis::GridFunction<false> f(&fespace);
      f.ProjectCoefficient(coeff);
      mfem::Vector values;
      f.GetTrueDofs(values);
      for (auto t = 0; t != n_per_comp; ++t) {
        coords[d][t] = values[t];
      }
    }
    return coords;
  }  // end of nodeCoordinates

  /*!
   * \brief finite difference check of the curvature hook: the hook is called
   * with unit weights on the active rows and the accumulated matrix is
   * compared with `sum_i h_i sigma_i grad^2 d(x_i + u_i, t)`, the Hessian of
   * the signed distance being recovered by central differences of the normal
   * of the indenter, independently of the body implementation. The weights
   * passed by the enforcement are checked against the converged Lagrange
   * multipliers under the Lagrange multipliers strategy
   */
  template <bool parallel>
  void checkCurvatureHook(
      mgis::Context& ctx,
      const mfem_mgis::unit_tests::TestParameters& parameters,
      mfem_mgis::NonLinearEvolutionProblem& problem,
      RecordingContact& contact,
      const mfem::Vector& u,
      Checker& check) {
    auto fed = problem.getFiniteElementDiscretization();
    const auto n_per_comp =
        parallel ? fed.getFiniteElementSpace<true>().GetTrueVSize() / 2
                 : fed.getMesh<false>().GetNV();
    const auto coords = nodeCoordinates<parallel>(problem);
    const auto& exposed = contact.getConstraintMatrix();
    const auto* const candidates = contact.getCandidateConstraintMatrix();
    check(exposed.Height() > 0,
          "RigidBodyUnilateralContactCurvatureTest: no active row: the hook "
          "check would be vacuous");
    // the weights passed by the enforcement must be the physical multipliers
    // of the rows: the last call of the coupled KKT assembly of the last
    // resolution uses the multipliers of the last Newton iteration, which
    // agree with the converged multipliers at the tolerance of the solver
    if (mfem_mgis::unit_tests::constraintStrategy(parameters) ==
        mfem_mgis::Strategy::LagrangeMultipliers) {
      auto lambda = mfem::Vector{};
      if (!problem.getConstraintMultipliers(ctx, lambda)) {
        check(false,
              "RigidBodyUnilateralContactCurvatureTest: cannot recover the "
              "Lagrange multipliers");
      } else {
        check(lambda.Size() == exposed.Height(),
              "RigidBodyUnilateralContactCurvatureTest: the number of "
              "multipliers does not match the number of active rows");
        check(!contact.recorded_weights.empty(),
              "RigidBodyUnilateralContactCurvatureTest: the enforcement did "
              "not call the curvature hook");
        if ((!contact.recorded_weights.empty()) &&
            (lambda.Size() == exposed.Height())) {
          const auto& w = contact.recorded_weights.back();
          check(w.size() == exposed.Height(),
                "RigidBodyUnilateralContactCurvatureTest: the weights passed "
                "to the hook do not match the number of active rows");
          if (w.size() == exposed.Height()) {
            auto scale = mfem_mgis::real{1.0};
            auto diff = mfem_mgis::real{};
            for (int k = 0; k != exposed.Height(); ++k) {
              scale = std::max(scale, std::abs(lambda[k]));
              diff = std::max(diff, std::abs(w[k] - lambda[k]));
            }
            mfem_mgis::getOutputStream()
                << "enforcement weights: max |lambda| = " << scale
                << ", max difference with the last hook call = " << diff
                << "\n";
            check(diff < 1e-4 * scale,
                  "RigidBodyUnilateralContactCurvatureTest: the weights "
                  "passed to the curvature hook are not the physical "
                  "multipliers of the rows");
          }
        }
      }
    }
    // the indenter, rebuilt with the same geometry and motion: at the final
    // time T its centre is at cy0 - descent, as during the resolution
    const mfem_mgis::CircleRigidBody2D circle(
        makeTVector2D(0.5, cy0), R,
        mfem_mgis::RigidBodyMotion2D(makeTVector2D(0.0, 0.0),
                                     makeTVector2D(0.0, -descent / T), 0.0,
                                     0.0));
    // each candidate row is associated with a single node: the node is
    // derived from any of the row columns, since the column order within a
    // row is not guaranteed
    auto row_of_node = std::map<int, int>{};
    for (int r = 0; r != candidates->Height(); ++r) {
      if (candidates->RowSize(r) != 0) {
        row_of_node[candidates->GetRowColumns(r)[0] % n_per_comp] = r;
      }
    }
    // the hook is called with unit weights: the accumulated matrix reads
    // sum_i h_i sigma_i grad^2 d(x_i + u_i, t)
    auto weights = mfem::Vector(exposed.Height());
    weights = 1.0;
    auto hessian = mfem::SparseMatrix{u.Size(), u.Size()};
    contact.accumulateCurvatureHessian(hessian, weights, u);
    hessian.Finalize();
    // the Hessian of the signed distance is the linearization of the normal
    // with respect to x: it is recovered by central differences, which is
    // independent of the body implementation
    const auto eps = mfem_mgis::real(1e-5);
    auto fd_hessian = [&](const std::array<mfem_mgis::real, 2>& x) noexcept {
      auto h = std::array<std::array<mfem_mgis::real, 2>, 2>{};
      for (auto l = 0; l != 2; ++l) {
        auto xp = x;
        auto xm = x;
        xp[l] += eps;
        xm[l] -= eps;
        const auto np = circle.normal(makeTVector2D(xp[0], xp[1]), T);
        const auto nm = circle.normal(makeTVector2D(xm[0], xm[1]), T);
        for (auto k = 0; k != 2; ++k) {
          h[k][l] = (np[k] - nm[k]) / (2.0 * eps);
        }
      }
      return h;
    };
    auto max_expected = mfem_mgis::real{};
    auto max_error = mfem_mgis::real{};
    auto max_asymmetry = mfem_mgis::real{};
    auto active_nodes = std::map<int, int>{};
    // the hook skips the entries which vanish exactly: the lookup below
    // reports them as zero, as in the expected matrix
    auto entries = std::map<std::pair<int, int>, mfem_mgis::real>{};
    for (int i = 0; i != hessian.Height(); ++i) {
      for (int j = 0; j != hessian.RowSize(i); ++j) {
        entries[{i, hessian.GetRowColumns(i)[j]}] = hessian.GetRowEntries(i)[j];
      }
    }
    const auto at = [&entries](const int i, const int j) noexcept {
      const auto it = entries.find({i, j});
      return it == entries.end() ? mfem_mgis::real{} : it->second;
    };
    for (int k = 0; k != exposed.Height(); ++k) {
      if (exposed.RowSize(k) == 0) {
        continue;  // a row with no entry cannot be checked
      }
      const auto first_col = exposed.GetRowColumns(k)[0];
      const auto node = first_col % n_per_comp;
      active_nodes[node] = k;
      const auto it = row_of_node.find(node);
      if (it == row_of_node.end()) {
        check(false,
              "RigidBodyUnilateralContactCurvatureTest: an active row acts on "
              "a node which has no candidate row");
        continue;
      }
      // the row entries are the row scale times the components of the unit
      // contact normal: the norm of the row is the scale h_i and the row
      // direction is the contact normal n_r,i = sigma_i n
      auto row_norm_sq = mfem_mgis::real{};
      auto n_r = std::array<mfem_mgis::real, 2>{0.0, 0.0};
      for (int j = 0; j != exposed.RowSize(k); ++j) {
        const auto comp = exposed.GetRowColumns(k)[j] / n_per_comp;
        const auto e = exposed.GetRowEntries(k)[j];
        n_r[comp] += e;
        row_norm_sq += e * e;
      }
      const auto h = std::sqrt(row_norm_sq);
      for (auto c = 0; c != 2; ++c) {
        n_r[c] /= h;
      }
      const auto x_ref =
          std::array<mfem_mgis::real, 2>{coords[0][node], coords[1][node]};
      const auto x_def = std::array<mfem_mgis::real, 2>{
          x_ref[0] + u[node], x_ref[1] + u[node + n_per_comp]};
      const auto n = circle.normal(makeTVector2D(x_def[0], x_def[1]), T);
      // the orientation factor: n_r,i = sigma_i n, both being unit vectors
      const auto sigma = n_r[0] * n[0] + n_r[1] * n[1];
      const auto hd = fd_hessian(x_def);
      for (auto ck = 0; ck != 2; ++ck) {
        for (auto cl = 0; cl != 2; ++cl) {
          const auto expected = h * sigma * hd[ck][cl];
          const auto di = node + ck * n_per_comp;
          const auto dj = node + cl * n_per_comp;
          const auto actual = at(di, dj);
          max_expected = std::max(max_expected, std::abs(expected));
          max_error = std::max(max_error, std::abs(actual - expected));
          max_asymmetry =
              std::max(max_asymmetry, std::abs(at(dj, di) - actual));
        }
      }
    }
    check(max_expected > 0.0,
          "RigidBodyUnilateralContactCurvatureTest: the curvature term "
          "vanishes: the hook check would be vacuous");
    // every entry of the accumulated matrix must belong to an active node
    // block: the rows of the constraint act on disjoint degrees of freedom
    auto outside = 0;
    for (int i = 0; i != hessian.Height(); ++i) {
      for (int j = 0; j != hessian.RowSize(i); ++j) {
        if (hessian.GetRowEntries(i)[j] == 0.0) {
          continue;
        }
        const auto node_i = i % n_per_comp;
        const auto col_j = hessian.GetRowColumns(i)[j];
        const auto node_j = col_j % n_per_comp;
        // the entry must belong to the 2x2 block of an active node: both
        // degrees of freedom belong to the same node, whose components are
        // numbered node and node + n_per_comp
        outside += (active_nodes.count(node_i) == 0) ||
                   (active_nodes.count(node_j) == 0) || (node_i != node_j);
      }
    }
    check(outside == 0,
          "RigidBodyUnilateralContactCurvatureTest: the curvature matrix has "
          "entries outside the active node blocks");
    const auto eps_machine = std::numeric_limits<mfem_mgis::real>::epsilon();
    const auto rel_error = max_error / std::max(max_expected, eps_machine);
    mfem_mgis::getOutputStream()
        << "curvature hook: " << active_nodes.size()
        << " active rows, max |h sigma grad^2 d| = " << max_expected
        << ", max error = " << max_error << " (relative " << rel_error
        << "), max asymmetry = " << max_asymmetry << "\n";
    check(rel_error < 1e-7,
          "RigidBodyUnilateralContactCurvatureTest: the curvature matrix does "
          "not match the finite difference Hessian of the normal");
    check(max_asymmetry < 1e-12 * std::max(max_expected, mfem_mgis::real{1.0}),
          "RigidBodyUnilateralContactCurvatureTest: the curvature matrix is "
          "not symmetric");
  }  // end of checkCurvatureHook

  /*!
   * \brief check that the curvature hook contributes nothing under the small
   * strain hypothesis: the gap being measured at the reference position of
   * the nodes, the rows of the constraint are constant with respect to the
   * unknowns
   */
  template <bool parallel>
  void checkNoCurvatureUnderSmallStrain(mfem_mgis::NonLinearEvolutionProblem&,
                                        RecordingContact& contact,
                                        const mfem::Vector& u,
                                        Checker& check) {
    const auto& exposed = contact.getConstraintMatrix();
    check(exposed.Height() > 0,
          "RigidBodyUnilateralContactCurvatureTest: no active row under the "
          "small strain hypothesis: the check would be vacuous");
    auto weights = mfem::Vector(exposed.Height());
    weights = 1.0;
    auto hessian = mfem::SparseMatrix{u.Size(), u.Size()};
    contact.accumulateCurvatureHessian(hessian, weights, u);
    hessian.Finalize();
    check(hessian.NumNonZeroElems() == 0,
          "RigidBodyUnilateralContactCurvatureTest: the curvature term does "
          "not vanish under the small strain hypothesis");
  }  // end of checkNoCurvatureUnderSmallStrain

  /*!
   * \brief run all the checks of the test
   */
  template <bool parallel>
  void runChecks(mgis::Context& ctx,
                 const mfem_mgis::unit_tests::TestParameters& parameters,
                 Checker& check) {
    // 1. the hook itself: unit weights on the active rows of a finite strain
    // resolution. The check also compares the weights passed by the
    // enforcement with the converged multipliers under the Lagrange
    // multipliers strategy
    const auto hook_result = runIndentation<parallel>(
        ctx, parameters, 4, false,
        [&check, &ctx, &parameters](
            mfem_mgis::NonLinearEvolutionProblem& problem,
            RecordingContact& contact, const mfem::Vector& u) {
          checkCurvatureHook<parallel>(ctx, parameters, problem, contact, u,
                                       check);
        });
    check(hook_result.n_active > 0,
          "RigidBodyUnilateralContactCurvatureTest: the contact must be "
          "active in the hook check");
    // 2. the small strain hypothesis: the hook contributes nothing
    runIndentation<parallel>(
        ctx, parameters, 4, true,
        [&check](mfem_mgis::NonLinearEvolutionProblem& problem,
                 RecordingContact& contact, const mfem::Vector& u) {
          checkNoCurvatureUnderSmallStrain<parallel>(problem, contact, u,
                                                     check);
        });
    // 3. the assembled term must leave the solution untouched: the coarse and
    // the fine discretizations must agree, the fixed point of the active-set
    // iteration being independent of the linearization
    const auto fine = runIndentation<parallel>(ctx, parameters, 16, false, {});
    const auto coarse = runIndentation<parallel>(ctx, parameters, 1, false, {});
    check(fine.n_active > 0 && coarse.n_active > 0,
          "RigidBodyUnilateralContactCurvatureTest: the contact must be "
          "active at the end of the indentation");
    if (fine.u.Size() != coarse.u.Size()) {
      check(false,
            "RigidBodyUnilateralContactCurvatureTest: the two solutions "
            "have different sizes");
    } else {
      auto diff_max = mfem_mgis::real{};
      auto ref_max = mfem_mgis::real{};
      for (int k = 0; k != fine.u.Size(); ++k) {
        diff_max = std::max(diff_max, std::abs(coarse.u[k] - fine.u[k]));
        ref_max = std::max(ref_max, std::abs(fine.u[k]));
      }
      const auto eps = std::numeric_limits<mfem_mgis::real>::epsilon();
      const auto diff_rel = diff_max / std::max(ref_max, eps);
      mfem_mgis::getOutputStream()
          << "coarse (1 step) vs fine (16 steps): Linf difference = "
          << diff_max << ", relative = " << diff_rel << "\n";
      check(diff_rel < 1e-6,
            "RigidBodyUnilateralContactCurvatureTest: the coarse-step "
            "solution does not match the fine-step reference: the assembled "
            "curvature term spoils the solution");
    }
  }  // end of runChecks

}  // end of anonymous namespace

int main(int argc, char** argv) {
  auto ctx = mgis::Context{};
  auto parameters = mfem_mgis::unit_tests::TestParameters{};
  mfem_mgis::initialize(argc, argv);
  mfem_mgis::unit_tests::parseCommandLineOptions(parameters, argc, argv);
  auto check = Checker{};
#ifdef MFEM_USE_MPI
  if (parameters.parallel) {
    runChecks<true>(ctx, parameters, check);
    // the checks are the same on all the processes: a failure reported by one
    // process fails the test
    auto success = mfem_mgis::isTrueOnAllProcesses(MPI_COMM_WORLD, check.ok);
    if (mfem_mgis::isMPIMainProcess(MPI_COMM_WORLD)) {
      mfem_mgis::getOutputStream() << (success ? "OK\n" : "FAILED\n");
    }
    mfem_mgis::finalize();
    return success ? EXIT_SUCCESS : EXIT_FAILURE;
  }
#endif /* MFEM_USE_MPI */
  runChecks<false>(ctx, parameters, check);
  mfem_mgis::getOutputStream() << (check.ok ? "OK\n" : "FAILED\n");
  mfem_mgis::finalize();
  return check.ok ? EXIT_SUCCESS : EXIT_FAILURE;
}