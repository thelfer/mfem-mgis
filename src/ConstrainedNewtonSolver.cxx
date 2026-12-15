/*!
 * \file   src/ConstrainedNewtonSolver.cxx
 * \brief  This file implements the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem/linalg/constraints.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/linalg/hypre.hpp>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/AbstractConstraint.hxx"
#include "MFEMMGIS/ContactConstraintBase.hxx"
#include "MFEMMGIS/ConstraintEnforcement.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : UnconstrainedNewtonSolver(p),
        problem_ptr(&p),
        is_parallel_computation(true),
        enforcement(p.getConstraintEnforcement()) {}  // end of
                                                      // ConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : UnconstrainedNewtonSolver(p),
        problem_ptr(&p),
        is_parallel_computation(false),
        enforcement(p.getConstraintEnforcement()) {}  // end of
                                                      // ConstrainedNewtonSolver

  bool ConstrainedNewtonSolver::buildConstraintData() const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::buildConstraintData",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    // the enforcement registers its errors in an execution context; `Mult`
    // may be called without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    const auto& constraints = this->problem_ptr->getConstraints();
    const auto essential_dofs =
        this->problem_ptr->getEssentialDegreesOfFreedom();
    // a mutable copy is needed to generate the linear solver from the
    // finite element space of the method parameter
    auto fed = this->problem_ptr->getFiniteElementDiscretization();
    auto built = this->enforcement.build(ctx, constraints, fed, essential_dofs,
                                         this->is_parallel_computation);
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the status of the building phase must be the same on all the
      // processes, else the Newton iterations would not be synchronized
      built = isTrueOnAllProcesses(fed, built);
    }
#endif /* MFEM_USE_MPI */
    if (!built) {
      return false;
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      this->enforcement.prepareProjector(*this->oper);
      this->work_primary.SetSize(this->Height());
      this->work_correction.SetSize(this->Height());
    } else
#endif /* MFEM_USE_MPI */
    {
      this->work_primary.SetSize(this->enforcement.primaryDofs().Size());
      this->work_correction.SetSize(this->enforcement.primaryDofs().Size());
    }
    this->work_multiplier_rows.SetSize(
        this->enforcement.multiplier_matrix.Height());
    // the LinearSolver method parameter of the constraints, when present,
    // overrides the linear solver of the problem for the constrained
    // resolution
    this->method_linear_solver.reset();
    if (!constraints.empty()) {
      const auto name = getMethodLinearSolver(ctx, *constraints.front());
      if (!name.empty()) {
        auto handler = LinearSolverHandler{};
#ifdef MFEM_USE_MPI
        if (this->is_parallel_computation) {
          handler = LinearSolverFactory<true>::getFactory().generate(
              ctx, name, fed.getFiniteElementSpace<true>(), Parameters{});
        } else
#endif /* MFEM_USE_MPI */
        {
          handler = LinearSolverFactory<false>::getFactory().generate(
              ctx, name, fed.getFiniteElementSpace<false>(), Parameters{});
        }
        if (isInvalid(handler)) {
          return ctx.registerErrorMessage(
              "ConstrainedNewtonSolver::buildConstraintData: the linear "
              "solver '" +
              name + "' is not registered in the linear solver factory");
        }
        if (handler.preconditioner) {
          if (auto* it = dynamic_cast<mfem::IterativeSolver*>(
                  handler.linear_solver.get())) {
            it->SetPreconditioner(*(handler.preconditioner));
          }
        }
        this->method_linear_solver = std::move(handler);
      }
    }
    // the layout of the constraint rows may have changed: invalidate the
    // estimate of the multipliers, which feeds the friction bound of the
    // contact constraints enforced by elimination
    this->multiplier_estimate.SetSize(0);
    this->constraint_data_is_built = true;
    return true;
  }  // end of buildConstraintData

  void ConstrainedNewtonSolver::computeParticularSolution() const noexcept {
    // the right-hand side of the constraints may have been updated since the
    // last time step
    const auto& constraints = this->problem_ptr->getConstraints();
    std::vector<const mfem::Vector*> rhs;
    rhs.reserve(constraints.size());
    for (const auto& c : constraints) {
      rhs.push_back(&c->getConstraintRHS());
    }
    auto g = mfem::Vector(this->Height());
    this->enforcement.particularSolution(rhs, g);
  }  // end of computeParticularSolution

  void ConstrainedNewtonSolver::project(mfem::Vector& u) const noexcept {
    this->enforcement.project(u);
  }  // end of project

  bool ConstrainedNewtonSolver::checkMultiplierResidual(
      Context& ctx, const mfem::Vector& u) const noexcept {
    // guarding against a premature convergence: the residual of the
    // constraints enforced by Lagrange multipliers must be small enough
    const auto& M = this->enforcement.multiplier_matrix;
    if (M.Height() == 0) {
      return true;
    }
    M.Mult(u, this->work_multiplier_rows);
    auto violation = real{};
    auto d_max = real{};
    for (int row = 0; row != M.Height(); ++row) {
      if (row < this->prescribed_multiplier_mask.size() &&
          this->prescribed_multiplier_mask[row]) {
        continue;
      }
      violation =
          std::max(violation, std::abs(this->work_multiplier_rows[row] -
                                       this->enforcement.multiplier_rhs[row]));
      d_max = std::max(d_max, std::abs(this->enforcement.multiplier_rhs[row]));
    }
    const auto& cs = this->problem_ptr->getConstraints();
    const auto mrt =
        cs.empty() ? -1.0
                   : getMethodMultiplierResidualTolerance(ctx, *cs.front());
    const real abs_tol = mrt >= 0.0 ? mrt : this->abs_tol;
    if (violation >
        std::max(abs_tol, this->rel_tol * std::max(real{1.0}, d_max))) {
      std::ignore = ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::Mult: the residual of the constraints "
          "enforced by Lagrange multipliers did not converge (violation = " +
          std::to_string(violation) + ")");
      return false;
    }
    return true;
  }  // end of checkMultiplierResidual

  void ConstrainedNewtonSolver::Mult(const mfem::Vector& b,
                                     mfem::Vector& x) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::Mult", this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    // the predictor state at the beginning of the time step is the reference
    // state of the slip increments: it is stored for the friction
    // contributions of the internal solves, whose base class signatures do
    // not carry it
    this->friction_reference = b;
    if (!this->constraint_data_is_built) {
      if (!this->buildConstraintData()) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    // the error messages require an execution context; `Mult` may be called
    // without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    const auto& constraints = this->problem_ptr->getConstraints();
    // the re-stick ratchet is reset at the beginning of the time step: every
    // slipping node which has come to rest can be probed again, the trial
    // being run at most once per node per time step
    if (this->hasFrictionContacts()) {
      for (const auto& c : constraints) {
        if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
          if (!contact->resetFrictionReStickProbes(ctx)) {
            this->converged = false;
            this->final_iter = 0;
            this->final_norm = std::numeric_limits<real>::max();
            return;
          }
        }
      }
    }
    // maximum number of active-set iterations, set by the
    // MaximumActiveSetIterations method parameter of the first constraint
    const size_type maximum_active_set_iterations =
        constraints.empty()
            ? 100
            : getMethodMaximumActiveSetIterations(ctx, *constraints.front());
    // unilateral constraints are handled by an active-set method: the non
    // linear problem is solved repeatedly, the active set of each unilateral
    // constraint being updated from the solution provided by the previous
    // solve, until the active sets stabilize
    auto has_unilateral = false;
    for (const auto& c : constraints) {
      has_unilateral |= c->isUnilateral();
    }
    if (!has_unilateral) {
      this->computeParticularSolution();
      this->project(x);
      UnconstrainedNewtonSolver::Mult(b, x);
      this->last_solution = x;
      if (this->converged && !checkMultiplierResidual(ctx, x)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
      }
      return;
    }
    // the re-stick of the slipping nodes is resolved by an elastic predictor
    // trial: the slipping nodes which have come to rest are tied at the
    // reference state, the increment is solved once with the trial row
    // structure, and a tied node whose tie reaction falls within the friction
    // bound sticks again. The trial is a dedicated solve: the stick to slip
    // bound test and the re-stick decision never see the same solve, which
    // prevents the period-2 oscillation of the re-stick rules evaluating both
    // decisions on the same state, since an over-bound node tied down is
    // stationary yet demands to slide. The trial is run before the active-set
    // loop for the per-step trial methods; the refinement phase of the
    // PrimalDualActiveSet method runs it within the active-set loop, tied at
    // the current state of the iteration, see below
    if (this->hasFrictionContacts()) {
      auto trial_changed = false;
      if (!this->runElasticPredictorTrial(ctx, b, x, b, trial_changed)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    // the refinement phase of the PrimalDualActiveSet method probes the
    // re-stick of the slipping nodes within the active-set loop: the trial
    // is run at each iteration, tied at the current state of the iteration
    // (the predictor phase exposes no tangential row and probes nothing)
    auto probes_re_stick_in_loop = false;
    if (this->hasFrictionContacts()) {
      for (const auto& c : constraints) {
        if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
          probes_re_stick_in_loop |=
              contact->getFrictionMethod() == "PrimalDualActiveSet";
        }
      }
    }
    // when the Lagged estimate is selected for at least one contact
    // constraint enforced by elimination, the estimate of the multipliers is
    // refreshed after each internal solve and the loop iterates while it
    // moves, so that the friction bound converges to a fixed point
    const auto uses_lagged_estimate =
        this->usesMultiplierEstimate(multiplier_estimate_lagged);
    auto is_active_set_stable = false;
    for (auto outer_iteration = 0;
         !is_active_set_stable &&
         outer_iteration < maximum_active_set_iterations;
         ++outer_iteration) {
      this->computeParticularSolution();
      this->project(x);
      UnconstrainedNewtonSolver::Mult(b, x);
      this->last_solution = x;
      if (!this->converged) {
        // the non linear solve failed; the failure is propagated
        return;
      }
      if (!checkMultiplierResidual(ctx, x)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
      }
      // refreshing the estimate of the multipliers when the Lagged estimate
      // is selected: the estimate is recovered from the solution provided by
      // this internal solve and feeds the friction bound of the next internal
      // solve. The constraint data is not rebuilt when only the estimate
      // moved, so that the estimate is preserved
      auto estimate_moved = false;
      if (uses_lagged_estimate) {
        estimate_moved = this->updateMultiplierEstimate();
      }
      // updating the active sets of the unilateral constraints
      auto changed = false;
      for (const auto& c : constraints) {
        if (c->isUnilateral()) {
          changed |= c->updateActiveSet(ctx, x);
        }
      }
      // updating the friction state of the contacts involving friction with
      // the FrictionForce resolution method: the stick to slip transitions
      // and the lagged saturated friction force are refreshed from the
      // solution and the multipliers provided by this internal solve, so
      // that the active-set loop iterates until the friction state stabilizes
      auto friction_changed = false;
      auto friction_moved = false;
      if (this->hasFrictionContacts()) {
        // b is the predictor state at the beginning of the time step: it is
        // the reference state of the slip increments which set the friction
        // directions
        std::ignore =
            this->updateFrictionStates(b, x, friction_changed, friction_moved);
      }
      // probing the re-stick of the slipping nodes within the active-set
      // loop: the refinement phase of the PrimalDualActiveSet method ties
      // the at-rest slipping nodes at the current state of the iteration,
      // solves the increment once with the trial row structure, and lets a
      // tied node whose tie reaction falls within the friction bound stick
      // again: a node which slipped during a transient of the iteration and
      // settled since is repaired to the static state its demand corresponds
      // to, independently of the time step count
      auto friction_probe_changed = false;
      if (probes_re_stick_in_loop) {
        if (!this->runElasticPredictorTrial(ctx, b, x, x,
                                            friction_probe_changed)) {
          this->converged = false;
          this->final_iter = 0;
          this->final_norm = std::numeric_limits<real>::max();
          return;
        }
      }
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the stability of the active-set iteration must be the same on all
        // the processes, else the non linear solves would not be synchronized
        changed = isTrueOnAnyProcess(this->comm, changed);
        estimate_moved = isTrueOnAnyProcess(this->comm, estimate_moved);
        friction_changed = isTrueOnAnyProcess(this->comm, friction_changed);
        friction_moved = isTrueOnAnyProcess(this->comm, friction_moved);
      }
#endif /* MFEM_USE_MPI */
      // releasing the tensile nodes of the unilateral constraints: a contacted
      // node whose normal multiplier is tensile must lift off, but the active
      // set of `updateActiveSet` grows monotonically, so such a node would
      // never be removed and would be held down by an unphysical tensile
      // reaction. The release is run only once the rest of the active-set
      // iteration has stabilized: the tension which arises during the
      // iterations is transient and resolves as the active set and the
      // friction state evolve, whereas the tension which persists once they
      // have settled is the lift-off which the monotonic active set cannot
      // resolve. Releasing only the persistent tension keeps the released
      // nodes from being added back, which would make the iteration
      // oscillate, and leaves the convergence of the active set untouched
      auto released = false;
      if (!changed && !estimate_moved && !friction_moved &&
          !friction_probe_changed) {
        auto row_offset = 0;
        auto multiplier_row_offset = 0;
        for (const auto& c : constraints) {
          if (c->isUnilateral()) {
            auto row_multipliers = mfem::Vector{};
            this->fillConstraintFrictionMultipliers(
                *c, row_offset, multiplier_row_offset, row_multipliers);
            released |= c->releaseTensileRows(ctx, row_multipliers);
          }
          row_offset += c->getConstraintMatrix().Height();
          if (c->getStrategy() == Strategy::LagrangeMultipliers) {
            multiplier_row_offset += c->getConstraintMatrix().Height();
          }
        }
      }
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        released = isTrueOnAnyProcess(this->comm, released);
      }
#endif /* MFEM_USE_MPI */
      if (!changed && !released && !estimate_moved && !friction_moved &&
          !friction_probe_changed) {
        is_active_set_stable = true;
        break;
      }
      if (outer_iteration + 1 == maximum_active_set_iterations) {
        break;
      }
      if ((changed || released || friction_changed) &&
          !this->buildConstraintData()) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    // the active-set loop has stabilized: commit the plastic slip computed by
    // the last update of the friction state, so that the elastic-plastic
    // predictor of the PrimalDualActiveSet method starts the next time step
    // from a plastic state consistent with the solution of this time step
    if (this->hasFrictionContacts()) {
      for (const auto& c : constraints) {
        if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
          if (!contact->commitFrictionPlasticState(ctx)) {
            this->converged = false;
            this->final_iter = 0;
            this->final_norm = std::numeric_limits<real>::max();
            return;
          }
        }
      }
    }
    if (!is_active_set_stable) {
      std::ignore = ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::Mult: the active sets of the unilateral "
          "constraints or the estimate of the Lagrange multipliers did not "
          "stabilize");
      this->converged = false;
      this->final_iter = 0;
      this->final_norm = std::numeric_limits<real>::max();
    }
  }  // end of Mult

  bool ConstrainedNewtonSolver::addFrictionContributions(
      const mfem::Vector& u,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian) const noexcept {
    // the error messages require an execution context; this method may be
    // called without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    const auto& constraints = this->problem_ptr->getConstraints();
    // row offset of each constraint in the layout of the multiplier estimate
    // and row offset in the multiplier matrix of the constraints enforced by
    // Lagrange multipliers, whose rows are stacked in the order in which the
    // constraints were added to the problem
    auto row_offset = 0;
    auto multiplier_row_offset = 0;
    for (const auto& c : constraints) {
      const auto n_rows = c->getConstraintMatrix().Height();
      if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          auto normal_multipliers = mfem::Vector{};
          this->fillConstraintFrictionMultipliers(
              *c, row_offset, multiplier_row_offset, normal_multipliers);
          if (!contact->addFrictionContribution(
                  ctx, u, this->friction_reference, normal_multipliers,
                  residual, jacobian)) {
            return false;
          }
        }
      }
      row_offset += n_rows;
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        multiplier_row_offset += n_rows;
      }
    }
    return true;
  }  // end of addFrictionContributions

  bool ConstrainedNewtonSolver::runElasticPredictorTrial(
      Context& ctx,
      const mfem::Vector& b,
      const mfem::Vector& x,
      const mfem::Vector& tie_state,
      bool& changed) const noexcept {
    // the re-stick of the slipping nodes: the at-rest slipping nodes are
    // tied at the tie state, the increment is solved once with the trial row
    // structure, and a tied node whose tie reaction falls within the friction
    // bound sticks again. The trial is a dedicated solve: the stick to slip
    // bound test and the re-stick decision never see the same solve, which
    // prevents the period-2 oscillation of the re-stick rules evaluating both
    // decisions on the same state
    changed = false;
    const auto& constraints = this->problem_ptr->getConstraints();
    auto trial_probed = false;
    for (const auto& c : constraints) {
      if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        auto probed = false;
        if (!contact->prepareFrictionTrial(ctx, tie_state, probed)) {
          return false;
        }
        trial_probed |= probed;
      }
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the trial solve is a collective operation: it must be run on all
      // the processes when at least one process probes a node
      trial_probed = isTrueOnAnyProcess(this->comm, trial_probed);
    }
#endif /* MFEM_USE_MPI */
    if (!trial_probed) {
      return true;
    }
    if (!this->buildConstraintData()) {
      return false;
    }
    auto x_trial = mfem::Vector(x);
    // the trial changes the layout of the exposed rows: the tangential
    // rows of the probed nodes are inserted, hence the multipliers
    // cannot be warm started by row index, which would pair them with
    // the wrong rows: the trial starts from zero multipliers
    this->enforcement.multipliers = 0.0;
    // the trial must not set the reference residual norm of the real
    // solve: it is reset when it was not yet set, so that the real solve
    // sets it from its own residual
    const auto reference_norm_was_set =
        this->global_residual_reference_norm.has_value();
    this->computeParticularSolution();
    this->project(x_trial);
    UnconstrainedNewtonSolver::Mult(b, x_trial);
    const auto trial_converged =
        this->converged && checkMultiplierResidual(ctx, x_trial);
    if (!reference_norm_was_set) {
      this->global_residual_reference_norm.reset();
    }
    // resolving the trial: the multipliers of the trial solve decide the
    // stick/slip state of the probed nodes, which are restored when the
    // trial failed
    auto row_offset = 0;
    auto multiplier_row_offset = 0;
    auto trial_ok = trial_converged;
    for (const auto& c : constraints) {
      const auto n_rows = c->getConstraintMatrix().Height();
      if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (trial_converged) {
          auto multipliers = mfem::Vector{};
          this->fillConstraintFrictionMultipliers(
              *c, row_offset, multiplier_row_offset, multipliers);
          auto c_changed = false;
          trial_ok = trial_ok &&
                     contact->resolveFrictionTrial(ctx, multipliers, c_changed);
          changed |= c_changed;
        } else {
          trial_ok = trial_ok && contact->abortFrictionTrial(ctx);
        }
      }
      row_offset += n_rows;
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        multiplier_row_offset += n_rows;
      }
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the re-stick decisions must be the same on all the processes, else
      // the active-set loop would not be synchronized
      changed = isTrueOnAnyProcess(this->comm, changed);
    }
#endif /* MFEM_USE_MPI */
    if (!trial_converged) {
      std::ignore = ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::Mult: the elastic predictor trial "
          "resolving the re-stick of the slipping nodes did not "
          "converge");
      return false;
    }
    if (!trial_ok) {
      return false;
    }
    // rebuilding the constraint data with the resolved state, so that the
    // active-set loop starts from the re-sticked configuration
    if (!this->buildConstraintData()) {
      return false;
    }
    return true;
  }  // end of runElasticPredictorTrial

  void ConstrainedNewtonSolver::fillConstraintFrictionMultipliers(
      const AbstractConstraint& c,
      int row_offset,
      int multiplier_row_offset,
      mfem::Vector& multipliers) const noexcept {
    const auto n_rows = c.getConstraintMatrix().Height();
    multipliers.SetSize(n_rows);
    if (c.getStrategy() == Strategy::LagrangeMultipliers) {
      // the multipliers conjugate to the exposed rows are the multipliers
      // stored in the enforcement: they are conjugate to the rows of the
      // multiplier matrix, which are the contact rows equilibrated by their
      // norm, hence they are equal to the normal forces supported by the
      // contacted nodes. The contact pressures recovered by
      // ConstrainedNewtonSolver::getLagrangeMultipliers are obtained by
      // dividing these multipliers by the row norms, see
      // ConstraintEnforcement::multiplier_row_scales
      for (int j = 0; j != n_rows; ++j) {
        // the multipliers of the exposed rows are unavailable when the rows
        // were not yet exposed at the last build of the enforcement, e.g.
        // right after the active set of the contact constraint became active:
        // they are then zero, which keeps the friction bound at zero and the
        // friction force inactive for one internal solve
        multipliers[j] =
            multiplier_row_offset + j < this->enforcement.multipliers.Size()
                ? this->enforcement.multipliers[multiplier_row_offset + j]
                : real{0.0};
      }
    } else {
      // the multipliers recovered for the constraints enforced by elimination
      // are conjugate to the exposed rows, hence the normal forces supported
      // by the contacted nodes are obtained by multiplying them by the norms
      // of the exposed rows. The estimate may be unavailable, e.g. right
      // after the constraint data has been rebuilt: the bound is then zero
      const auto& B = c.getConstraintMatrix();
      for (int j = 0; j != n_rows; ++j) {
        auto row_norm = real{0.0};
        for (int k = 0; k != B.RowSize(j); ++k) {
          const auto v = B.GetRowEntries(j)[k];
          row_norm += v * v;
        }
        row_norm = std::sqrt(row_norm);
        multipliers[j] =
            row_offset + j < this->multiplier_estimate.Size()
                ? this->multiplier_estimate[row_offset + j] * row_norm
                : real{0.0};
      }
    }
  }  // end of fillConstraintFrictionMultipliers

  bool ConstrainedNewtonSolver::updateFrictionStates(
      const mfem::Vector& u_ref,
      const mfem::Vector& u,
      bool& changed,
      bool& moved) const noexcept {
    // the error messages require an execution context; this method may be
    // called without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    changed = false;
    moved = false;
    // the prescribed multipliers are collected at each call: the rows and
    // the mask are built from the same collection, hence consistent
    prescribed_multiplier_rows.DeleteAll();
    // the prescribed values are stored scattered by row index, as they are
    // read by row index when the coupled system is assembled
    prescribed_multiplier_targets.SetSize(this->enforcement.multipliers.Size());
    prescribed_multiplier_targets = 0.0;
    // row offset of each constraint in the layout of the multiplier estimate
    // and row offset in the multiplier matrix of the constraints enforced by
    // Lagrange multipliers
    auto row_offset = 0;
    auto multiplier_row_offset = 0;
    for (const auto& c : this->problem_ptr->getConstraints()) {
      const auto n_rows = c->getConstraintMatrix().Height();
      if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction() &&
            (contact->getFrictionMethod() == "FrictionForce" ||
             contact->getFrictionMethod() == "FixedMultiplier" ||
             contact->getFrictionMethod() == "SemiSmoothNewton" ||
             contact->getFrictionMethod() == "PrimalDualActiveSet" ||
             contact->getFrictionMethod() == "AugmentedLagrangian")) {
          if (contact->getFrictionMethod() == "AugmentedLagrangian") {
            // the augmented Lagrangian method requires estimates of the
            // normal and tangential contact stiffnesses for its Uzawa
            // iteration: they are estimated from the diagonal of the
            // jacobian of the problem at the contact degrees of freedom. The
            // diagonal is extracted from the sequential jacobian (a sparse
            // matrix) or from the parallel jacobian (a hypre parallel
            // matrix), whose local diagonal is scattered into the global
            // degree of freedom indexing with the owned row range
            if (this->oper == nullptr) {
              return ctx.registerErrorMessage(
                  "ConstrainedNewtonSolver::updateFrictionStates: the "
                  "operator is not set (use SetOperator)");
            }
            auto& gradient = this->oper->GetGradient(u);
            mfem::Vector diag;
            if (auto* jacobian = dynamic_cast<mfem::SparseMatrix*>(&gradient)) {
              diag.SetSize(jacobian->Height());
              jacobian->GetDiag(diag);
            }
#ifdef MFEM_USE_MPI
            else if (auto* jacobian =
                         dynamic_cast<mfem::HypreParMatrix*>(&gradient)) {
              const HYPRE_BigInt* row_part = jacobian->RowPart();
              const auto n_local = row_part[1] - row_part[0];
              mfem::Vector local_diag(static_cast<int>(n_local));
              jacobian->GetDiag(local_diag);
              diag.SetSize(static_cast<mfem_mgis::size_type>(jacobian->M()));
              diag = 0.0;
              for (auto i = 0; i != n_local; ++i) {
                diag[static_cast<mfem_mgis::size_type>(row_part[0] + i)] =
                    local_diag[i];
              }
            }
#endif /* MFEM_USE_MPI */
            else {
              return ctx.registerErrorMessage(
                  "ConstrainedNewtonSolver::updateFrictionStates: the "
                  "jacobian of the problem must be a sparse or a hypre "
                  "parallel matrix for the AugmentedLagrangian friction "
                  "resolution method");
            }
            if (!contact->updateContactStiffnessEstimates(ctx, u, diag)) {
              return false;
            }
          }
          auto multipliers = mfem::Vector{};
          this->fillConstraintFrictionMultipliers(
              *c, row_offset, multiplier_row_offset, multipliers);
          auto c_changed = false;
          auto c_moved = false;
          if (!contact->updateFrictionState(ctx, u, u_ref, multipliers,
                                            c_changed, c_moved)) {
            return false;
          }
          changed |= c_changed;
          moved |= c_moved;
          if (contact->prescribesSlipMultipliers()) {
            // the multipliers prescribed by the slipping nodes replace their
            // equality rows in the coupled system
            auto rows = mfem::Array<int>{};
            auto targets = mfem::Vector{};
            if (!contact->getPrescribedMultipliers(ctx, multipliers, rows,
                                                   targets)) {
              return false;
            }
            for (int i = 0; i != rows.Size(); ++i) {
              const auto global_row = multiplier_row_offset + rows[i];
              prescribed_multiplier_rows.Append(global_row);
              if (global_row >= 0 &&
                  global_row < prescribed_multiplier_targets.Size()) {
                prescribed_multiplier_targets[global_row] = targets[i];
              }
            }
          }
        }
      }
      row_offset += n_rows;
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        multiplier_row_offset += n_rows;
      }
    }
    prescribed_multiplier_mask.assign(this->enforcement.multipliers.Size(), 0);
    for (int i = 0; i != prescribed_multiplier_rows.Size(); ++i) {
      const auto row = prescribed_multiplier_rows[i];
      if (row >= 0 && row < prescribed_multiplier_mask.size()) {
        prescribed_multiplier_mask[row] = 1;
      }
    }
    return true;
  }  // end of updateFrictionStates

  bool ConstrainedNewtonSolver::hasFrictionContacts() const noexcept {
    for (const auto& c : this->problem_ptr->getConstraints()) {
      if (const auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          return true;
        }
      }
    }
    return false;
  }  // end of hasFrictionContacts

  bool ConstrainedNewtonSolver::usesMultiplierEstimate(
      const std::string& estimate) const noexcept {
    // the value of the MultiplierEstimate parameter is validated by the
    // strategy parameter parsing, but reading it through the accessor requires
    // an execution context; this method may be called without one, so a
    // fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    for (const auto& c : this->problem_ptr->getConstraints()) {
      if (c->getStrategy() != Strategy::Elimination) {
        continue;
      }
      if (const auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction() &&
            getMethodMultiplierEstimate(ctx, *c) == estimate) {
          return true;
        }
      }
    }
    return false;
  }  // end of usesMultiplierEstimate

  void ConstrainedNewtonSolver::backComputeMultipliers(
      const mfem::Vector& residual, mfem::Vector& lambda) const noexcept {
    const auto& constraints = this->problem_ptr->getConstraints();
    // global row offset of each constraint
    auto off = 0;
    std::vector<int> offsets(constraints.size());
    for (std::size_t k = 0; k != constraints.size(); ++k) {
      offsets[k] = off;
      off += constraints[k]->getConstraintMatrix().Height();
    }
    lambda.SetSize(off);
    lambda = 0.0;
    // constraints enforced by elimination: the multipliers are recovered from
    // the components of the residual associated with the slaved degrees of
    // freedom of each block. At the solution of the constrained problem, the
    // residual belongs to the range of `C^T`, i.e. `r = -C^T lambda`, hence,
    // block per block, `lambda_k = -B_s^{-T} r_s`; at any other estimate of
    // the solution, this recovery is an estimate of the multipliers
    for (std::size_t k = 0; k != this->enforcement.blocks.size(); ++k) {
      const auto& block = this->enforcement.blocks[k];
      const auto& eliminator = this->enforcement.eliminators[k];
      // index of the constraint owning the block
      std::size_t ci = 0;
      for (; ci != this->enforcement.constraints_order.size(); ++ci) {
        if (this->enforcement.constraints_order[ci] == block.constraint) {
          break;
        }
      }
      const auto n_rows_k = block.last_row - block.first_row;
      auto subrhs = mfem::Vector(n_rows_k);
      for (int r = 0; r != n_rows_k; ++r) {
        subrhs[r] = residual[eliminator->SecondaryDofs()[r]];
      }
      auto sublambda = mfem::Vector(n_rows_k);
      eliminator->LagrangeSecondaryTranspose(subrhs, sublambda);
      for (int r = 0; r != n_rows_k; ++r) {
        lambda[offsets[ci] + block.first_row + r] = -sublambda[r];
      }
    }
    // constraints enforced by Lagrange multipliers: the multipliers are the
    // unknowns of the coupled system, they are returned as stored in the
    // enforcement
    {
      auto moff = 0;
      for (std::size_t ci = 0; ci != constraints.size(); ++ci) {
        if (constraints[ci]->getStrategy() != Strategy::LagrangeMultipliers) {
          continue;
        }
        const auto h = constraints[ci]->getConstraintMatrix().Height();
        for (int r = 0; r != h; ++r) {
          // the multipliers are conjugate to the equilibrated rows: divide
          // them by the stored norms so that they keep their physical units
          lambda[offsets[ci] + r] =
              this->enforcement.multipliers[moff + r] /
              this->enforcement.multiplier_row_scales[moff + r];
        }
        moff += h;
      }
    }
  }  // end of backComputeMultipliers

  bool ConstrainedNewtonSolver::updateMultiplierEstimate() const noexcept {
    // relative tolerance on the variation of the estimate: the active-set
    // loop iterates while the estimate moves, so that the friction bound
    // converges to a fixed point
    constexpr const auto moved_tolerance = real{1e-6};
    auto residual = mfem::Vector(this->Height());
    this->oper->Mult(this->last_solution, residual);
    auto new_estimate = mfem::Vector{};
    backComputeMultipliers(residual, new_estimate);
    auto moved = true;
    if (new_estimate.Size() == this->multiplier_estimate.Size()) {
      auto max_diff = real{};
      auto max_abs = real{1.0};
      for (int r = 0; r != new_estimate.Size(); ++r) {
        max_diff = std::max(
            max_diff, std::abs(new_estimate[r] - this->multiplier_estimate[r]));
        max_abs = std::max(max_abs, std::abs(new_estimate[r]));
      }
      moved = max_diff > moved_tolerance * max_abs;
    }
    this->multiplier_estimate = std::move(new_estimate);
    return moved;
  }  // end of updateMultiplierEstimate

  void ConstrainedNewtonSolver::computeResidual(mfem::Vector& r,
                                                const mfem::Vector& u) const {
    NonLinearSolverBase::computeResidual(r, u);
    // the friction machinery is skipped entirely when no contact involves
    // friction: the friction force is an external load acting on the
    // constrained system, hence it is added to the residual before the
    // projection onto the null space of the constraints enforced by
    // elimination, and the multiplier estimate of the NewtonStep method is
    // refreshed from the raw residual
    if (this->hasFrictionContacts()) {
      if (this->usesMultiplierEstimate(multiplier_estimate_newton_step)) {
        // the residual computed above is the raw residual of the problem,
        // i.e. the residual from which the multipliers are recovered by
        // getLagrangeMultipliers, hence the friction bound of the contact
        // constraints enforced by elimination is refreshed at each Newton
        // step
        backComputeMultipliers(r, this->multiplier_estimate);
      }
      // the consistent friction tangent is collected in a work matrix and
      // discarded here: it is added to the jacobian by getJacobian. A
      // failure is registered in the execution context and surfaced by the
      // non linear solver convergence failure
      this->work_friction_jacobian.reset(
          new mfem::SparseMatrix{this->Height(), this->Height()});
      std::ignore =
          this->addFrictionContributions(u, r, *this->work_friction_jacobian);
    }
    // r <- r + M^T (lambda + (M u - d_M)), the augmented multiplier part of
    // the KKT residual: it prevents the residual monitored by the Newton
    // iterations from vanishing at an estimate of the solution which
    // satisfies the equilibrium equations without satisfying the multiplier
    // constraints, see the documentation of the class
    const auto& M = this->enforcement.multiplier_matrix;
    if (M.Height() != 0) {
      M.Mult(u, this->work_multiplier_rows);
      for (int row = 0; row != M.Height(); ++row) {
        // the equality of the rows whose multiplier is prescribed is not
        // enforced, hence their violation does not contribute
        const auto violation = row < this->prescribed_multiplier_mask.size() &&
                                       this->prescribed_multiplier_mask[row]
                                   ? real{0.0}
                                   : (this->work_multiplier_rows[row] -
                                      this->enforcement.multiplier_rhs[row]);
        const auto v = this->enforcement.multipliers[row] + violation;
        if (v == 0.0) {
          continue;
        }
        for (int j = 0; j != M.RowSize(row); ++j) {
          r[M.GetRowColumns(row)[j]] += v * M.GetRowEntries(row)[j];
        }
      }
    }
    // projecting the residual onto the null space of the constraints enforced
    // by elimination
    if (this->is_parallel_computation) {
      this->enforcement.projectTranspose(r, this->work_correction);
      r = this->work_correction;
    } else {
      this->enforcement.projectTranspose(r, this->work_primary);
      r = 0.0;
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        r[this->enforcement.primaryDofs()[i]] = this->work_primary[i];
      }
    }
  }  // end of computeResidual

  mfem::Operator& ConstrainedNewtonSolver::getJacobian(
      const mfem::Vector& u) const {
    auto& J = this->oper->GetGradient(u);
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      auto* Jh = dynamic_cast<mfem::HypreParMatrix*>(&J);
      MFEM_VERIFY(Jh != nullptr,
                  "ConstrainedNewtonSolver::getJacobian: the jacobian of the "
                  "problem must be a hypre parallel matrix");
      // collecting the consistent friction tangents: they are not part of
      // the problem jacobian, so they are collected in a separate local
      // sparse matrix, reduced and added to the reduced jacobian by
      // ConstraintEnforcement::reducedJacobianParallel. The friction force
      // is collected in a work residual and discarded here: it is added to
      // the residual by computeResidual. The friction machinery is skipped
      // entirely when no contact involves friction
      mfem::SparseMatrix* friction_jacobian = nullptr;
      auto friction_jacobian_storage = std::unique_ptr<mfem::SparseMatrix>{};
      if (this->hasFrictionContacts()) {
        this->work_friction_residual.SetSize(this->Height());
        this->work_friction_residual = 0.0;
        friction_jacobian_storage = std::make_unique<mfem::SparseMatrix>(
            this->Height(), this->Height());
        const auto has_friction = this->addFrictionContributions(
            u, this->work_friction_residual, *friction_jacobian_storage);
        if (has_friction) {
          // the friction tangent has been added to the friction jacobian
          // without finalizing it, see ContactConstraintBase::
          // addFrictionContribution
          friction_jacobian_storage->Finalize();
          friction_jacobian = friction_jacobian_storage.get();
        }
      }
      return *this->enforcement.reducedJacobianParallel(*Jh, friction_jacobian);
    }
#endif /* MFEM_USE_MPI */
    auto* Jsp = dynamic_cast<mfem::SparseMatrix*>(&J);
    MFEM_VERIFY(Jsp != nullptr,
                "ConstrainedNewtonSolver::getJacobian: the jacobian of the "
                "problem must be a sparse matrix");
    auto& Jred = *this->enforcement.reducedJacobian(*Jsp);
    // adding the consistent tangents of the friction laws to the reduced
    // jacobian: the friction tangent is not part of the problem jacobian, so
    // it is collected in a separate matrix, reduced and added in place, see
    // ConstraintEnforcement::addToReducedJacobian. The friction force is
    // collected in a work residual and discarded here: it is added to the
    // residual by computeResidual. The friction machinery is skipped
    // entirely when no contact involves friction
    if (this->hasFrictionContacts()) {
      this->work_friction_residual.SetSize(this->Height());
      this->work_friction_residual = 0.0;
      auto friction_jacobian =
          mfem::SparseMatrix{this->Height(), this->Height()};
      if (this->addFrictionContributions(u, this->work_friction_residual,
                                         friction_jacobian)) {
        // the friction tangent has been added to friction_jacobian without
        // finalizing it, see ContactConstraintBase::addFrictionContribution
        friction_jacobian.Finalize();
        this->enforcement.addToReducedJacobian(friction_jacobian);
      }
    }
    return Jred;
  }  // end of getJacobian

  bool ConstrainedNewtonSolver::computeNewtonCorrection(
      mfem::Vector& c,
      const mfem::Vector& r,
      const mfem::Vector& u) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::computeNewtonCorrection",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr || this->method_linear_solver,
                "the Solver is not set (use setLinearSolver).");
    // the linear solver used for the constrained resolution: the one
    // selected by the LinearSolver method parameter when present, the
    // linear solver of the problem otherwise
    LinearSolver& ls = this->method_linear_solver.has_value()
                           ? *(this->method_linear_solver->linear_solver)
                           : *(this->prec);
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      ls.SetOperator(this->getJacobian(u));
      ls.Mult(r, this->work_correction);
      // lifting the correction back to the full space: c = P c_c
      this->applyCoarseCorrection(this->work_correction, u, c);
    } else
#endif /* MFEM_USE_MPI */
    {
      // extracting the primary part of the residual
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] = r[this->enforcement.primaryDofs()[i]];
      }
      const auto R = this->enforcement.multiplier_matrix.Height();
      if (R == 0) {
        ls.SetOperator(this->getJacobian(u));
        ls.Mult(this->work_primary, this->work_correction);
        // lifting the correction back to the full space: c = T c_p
        this->enforcement.lift(this->work_correction, c);
      } else {
        // solving the coupled KKT system
        auto& J_ref = this->getJacobian(u);
        auto* J_red = dynamic_cast<mfem::SparseMatrix*>(&J_ref);
        MFEM_VERIFY(J_red != nullptr,
                    "ConstrainedNewtonSolver::computeNewtonCorrection: the "
                    "reduced jacobian must be a sparse matrix");
        this->coupled_operator = std::make_unique<mfem::SparseMatrix>();
        // collecting the couplings between the equilibrium equations and the
        // normal multipliers of the friction forces applied as external
        // loads: the saturated friction load of the SemiSmoothNewton method
        // and the smooth cone friction force of the PrimalDualActiveSet
        // method depend on the normal multiplier, hence the coupled system
        // carries the derivative of this load with respect to the normal
        // multiplier in the transpose of the lifted multiplier matrix
        auto fallback_ctx = std::unique_ptr<Context>{};
        auto& ctx = this->ctx_ptr != nullptr
                        ? *(this->ctx_ptr)
                        : *(fallback_ctx = std::make_unique<Context>());
        auto equilibrium_couplings =
            mfem::SparseMatrix{this->work_primary.Size(),
                               this->enforcement.multiplier_matrix.Height()};
        {
          auto row_offset = 0;
          auto multiplier_row_offset = 0;
          const auto& primary = this->enforcement.primaryDofs();
          std::vector<int> primary_index(this->Height(), -1);
          for (int i = 0; i != primary.Size(); ++i) {
            primary_index[primary[i]] = i;
          }
          for (const auto& c : this->problem_ptr->getConstraints()) {
            const auto n_rows = c->getConstraintMatrix().Height();
            if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
              if (contact->hasFriction() &&
                  (contact->getFrictionMethod() == "SemiSmoothNewton" ||
                   contact->getFrictionMethod() == "PrimalDualActiveSet")) {
                auto normal_multipliers = mfem::Vector{};
                this->fillConstraintFrictionMultipliers(
                    *c, row_offset, multiplier_row_offset, normal_multipliers);
                if (contact->prescribesSlipMultipliers() &&
                    c->getStrategy() == Strategy::LagrangeMultipliers) {
                  // the targets prescribed by the slipping nodes are
                  // refreshed from the current normal multipliers at each
                  // Newton iteration: the lag on the friction bound vanishes
                  // at convergence, hence the Coulomb law is satisfied
                  // exactly at the solution
                  auto rows = mfem::Array<int>{};
                  auto targets = mfem::Vector{};
                  if (!contact->getPrescribedMultipliers(
                          ctx, normal_multipliers, rows, targets)) {
                    this->converged = false;
                    return false;
                  }
                  for (int i = 0; i != rows.Size(); ++i) {
                    const auto global_row = multiplier_row_offset + rows[i];
                    if (global_row >= 0 &&
                        global_row < prescribed_multiplier_targets.Size()) {
                      prescribed_multiplier_targets[global_row] = targets[i];
                    }
                  }
                } else if (c->getStrategy() == Strategy::LagrangeMultipliers) {
                  // the couplings with the normal multipliers of the coupled
                  // system: for the Elimination strategy the saturated
                  // friction load enters the residual alone, the normal force
                  // being recovered from the multiplier estimate
                  auto normal_rows = mfem::Array<int>{};
                  auto cols = mfem::Array<int>{};
                  auto coeffs = mfem::Array<real>{};
                  if (!contact->addFrictionEquilibriumCouplings(
                          ctx, u, normal_multipliers, normal_rows, cols,
                          coeffs)) {
                    this->converged = false;
                    return false;
                  }
                  for (int i = 0; i != normal_rows.Size(); ++i) {
                    const auto col = primary_index[cols[i]];
                    const auto gn = multiplier_row_offset + normal_rows[i];
                    if (col < 0 || gn < 0 ||
                        gn >= equilibrium_couplings.NumCols()) {
                      continue;
                    }
                    equilibrium_couplings.Add(col, gn, coeffs[i]);
                  }
                }
              }
            }
            row_offset += n_rows;
            if (c->getStrategy() == Strategy::LagrangeMultipliers) {
              multiplier_row_offset += n_rows;
            }
          }
          equilibrium_couplings.Finalize();
        }
        this->enforcement.assembleCoupledSystem(
            *J_red, this->work_primary, u, *this->coupled_operator,
            this->coupled_rhs, &this->prescribed_multiplier_rows,
            &this->prescribed_multiplier_targets, &equilibrium_couplings);
        ls.SetOperator(*this->coupled_operator);
        this->coupled_solution.SetSize(this->work_primary.Size() + R);
        ls.Mult(this->coupled_rhs, this->coupled_solution);
        // updating the Lagrange multipliers and extracting the correction:
        // the caller computes x <- x − c, hence c = −T du_p
        for (int row = 0; row != R; ++row) {
          this->enforcement.multipliers[row] +=
              this->coupled_solution[this->work_primary.Size() + row];
        }
        for (int i = 0; i != this->work_primary.Size(); ++i) {
          this->work_correction[i] = -this->coupled_solution[i];
        }
        this->enforcement.lift(this->work_correction, c);
      }
    }
    clearHypreErrors();
    if (this->discardLinearSolverFailure) {
      return true;
    }
    return hasConverged(*(this->prec));
  }  // end of computeNewtonCorrection

  bool ConstrainedNewtonSolver::getLagrangeMultipliers(
      Context& ctx, mfem::Vector& lambda) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::getLagrangeMultipliers",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    if (!this->constraint_data_is_built) {
      return ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::getLagrangeMultipliers: the constraint "
          "data has not been built yet, please call `Mult` first");
    }
    if (this->last_solution.Size() == 0) {
      return ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::getLagrangeMultipliers: no solution has "
          "been computed yet");
    }
    // the multipliers are recovered from the solution provided by the last
    // call to `Mult`, see backComputeMultipliers
    auto residual = mfem::Vector(this->Height());
    this->oper->Mult(this->last_solution, residual);
    backComputeMultipliers(residual, lambda);
    return true;
  }  // end of getLagrangeMultipliers

#ifdef MFEM_USE_MPI

  void ConstrainedNewtonSolver::applyCoarseCorrection(
      mfem::Vector& z_f,
      const mfem::Vector& u,
      mfem::Vector& c) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::applyCoarseCorrection",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    // the error messages require an execution context; `Mult` may be called
    // without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    const auto comm = this->comm;
    const auto rank = getMPIRank(comm);
    const auto size = getMPISize(comm);
    const auto N = this->Height();
    // collecting the coarse rows of the constraints whose coarse couplings
    // are enforced (CoarseCoupling method parameter)
    std::vector<const mfem::SparseMatrix*> coarse_rows;
    for (const auto& constraint : this->problem_ptr->getConstraints()) {
      if (!getMethodCoarseCoupling(ctx, *constraint)) {
        continue;
      }
      if (const auto* row = constraint->getCoarseRow()) {
        coarse_rows.push_back(row);
      }
    }
    if (coarse_rows.empty() || size == 1) {
      this->enforcement.projector->Mult(z_f, c);
      return;
    }
    // the reference process is rank 0; the tie rows are b_p - b_0 for
    // p = 1 .. size - 1. phi_p(x) denotes b_p . x
    auto phi = [](const mfem::SparseMatrix* b, const mfem::Vector& x) {
      mfem::Vector t(1);
      b->Mult(x, t);
      return t[0];
    };
    // adding the entries of a coarse row to a vector, with a sign
    auto add_row = [](mfem::Vector& w, const mfem::SparseMatrix* b,
                      const real sign) {
      for (int j = 0; j != b->RowSize(0); ++j) {
        w[b->GetRowColumns(0)[j]] += sign * b->GetRowEntries(0)[j];
      }
    };
    const auto nb_ties = size - 1;
    // res_tie_p = phi_0(u) - phi_p(u); (B_r z_f)_p = phi_p(L_zf) -
    // phi_0(L_zf) where L_zf = P z_f. The phi_p quantities are gathered to
    // all the processes
    mfem::Vector L_zf(N);
    this->enforcement.projector->Mult(z_f, L_zf);
    std::vector<real> phi_u(size), phi_Lzf(size);
    {
      const real lu = phi(coarse_rows[0], u);
      const real ll = phi(coarse_rows[0], L_zf);
      MPI_Allgather(&lu, 1, MPI_DOUBLE, phi_u.data(), 1, MPI_DOUBLE, comm);
      MPI_Allgather(&ll, 1, MPI_DOUBLE, phi_Lzf.data(), 1, MPI_DOUBLE, comm);
    }
    std::vector<real> rhs(nb_ties), res_tie(nb_ties);
    for (int p = 1; p != size; ++p) {
      res_tie[p - 1] = phi_u[0] - phi_u[p];
      rhs[p - 1] = (phi_Lzf[p] - phi_Lzf[0]) - res_tie[p - 1];
    }
    // Z_p = J_c^{-1} P^T (b_p - b_0); L_p = P Z_p; S_{pq} = phi_p(L_q) -
    // phi_0(L_q)
    std::vector<mfem::Vector> Zs;
    std::vector<mfem::Vector> Ls;
    Zs.reserve(nb_ties);
    Ls.reserve(nb_ties);
    for (int p = 1; p != size; ++p) {
      mfem::Vector w(N);
      w = 0.0;
      if (rank == p) {
        add_row(w, coarse_rows[0], 1.0);
      }
      if (rank == 0) {
        add_row(w, coarse_rows[0], -1.0);
      }
      mfem::Vector wt(N);
      this->enforcement.projector->MultTranspose(w, wt);
      mfem::Vector Z(N);
      this->prec->Mult(wt, Z);
      mfem::Vector L(N);
      this->enforcement.projector->Mult(Z, L);
      Zs.push_back(std::move(Z));
      Ls.push_back(std::move(L));
    }
    // S assembly: row_p[s] = phi_p(Ls[s]) is computed on process p and the
    // rows are gathered; C_s = phi_0(Ls[s]) is row 0;
    // S[(p-1)*nb + (q-1)] = phi_p(L_q) - phi_0(L_q)
    std::vector<real> row(nb_ties);
    for (int s = 0; s != nb_ties; ++s) {
      row[s] = phi(coarse_rows[0], Ls[s]);
    }
    std::vector<real> A_all(size * nb_ties);
    MPI_Allgather(row.data(), nb_ties, MPI_DOUBLE, A_all.data(), nb_ties,
                  MPI_DOUBLE, comm);
    std::vector<real> S(nb_ties * nb_ties);
    for (int p = 0; p != nb_ties; ++p) {
      for (int q = 0; q != nb_ties; ++q) {
        S[p * nb_ties + q] = A_all[(p + 1) * nb_ties + q] - A_all[q];
      }
    }
    // solving S mu = rhs with a dense Gaussian elimination with partial
    // pivoting
    std::vector<real> mu = rhs;
    {
      std::vector<real> Aug(nb_ties * (nb_ties + 1));
      for (int p = 0; p != nb_ties; ++p) {
        for (int q = 0; q != nb_ties; ++q) {
          Aug[p * (nb_ties + 1) + q] = S[p * nb_ties + q];
        }
        Aug[p * (nb_ties + 1) + nb_ties] = rhs[p];
      }
      for (int k = 0; k != nb_ties; ++k) {
        // partial pivoting
        int piv = k;
        for (int i = k + 1; i != nb_ties; ++i) {
          if (std::abs(Aug[i * (nb_ties + 1) + k]) >
              std::abs(Aug[piv * (nb_ties + 1) + k])) {
            piv = i;
          }
        }
        if (piv != k) {
          for (int j = 0; j != nb_ties + 1; ++j) {
            std::swap(Aug[k * (nb_ties + 1) + j], Aug[piv * (nb_ties + 1) + j]);
          }
        }
        const real d = Aug[k * (nb_ties + 1) + k];
        if (d == 0.0) {
          // the coarse system is singular; leave mu = rhs and let the
          // linear solver failure handler take care of it
          break;
        }
        for (int i = k + 1; i != nb_ties; ++i) {
          const real f = Aug[i * (nb_ties + 1) + k] / d;
          for (int j = k; j != nb_ties + 1; ++j) {
            Aug[i * (nb_ties + 1) + j] -= f * Aug[k * (nb_ties + 1) + j];
          }
        }
      }
      // back substitution
      for (int k = nb_ties - 1; k >= 0; --k) {
        real acc = Aug[k * (nb_ties + 1) + nb_ties];
        for (int j = k + 1; j != nb_ties; ++j) {
          acc -= Aug[k * (nb_ties + 1) + j] * mu[j];
        }
        mu[k] = Aug[k * (nb_ties + 1) + k] == 0.0
                    ? 0.0
                    : acc / Aug[k * (nb_ties + 1) + k];
      }
    }
    // dy_c = z_f - sum_p mu_p Z_p; c = P dy_c
    for (int p = 0; p != nb_ties; ++p) {
      for (int i = 0; i != N; ++i) {
        z_f[i] -= mu[p] * Zs[p][i];
      }
    }
    this->enforcement.projector->Mult(z_f, c);
  }    // end of ConstrainedNewtonSolver::applyCoarseCorrection
#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
