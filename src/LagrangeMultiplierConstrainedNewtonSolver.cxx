/*!
 * \file   src/LagrangeMultiplierConstrainedNewtonSolver.cxx
 * \brief  This file implements the
 * `LagrangeMultiplierConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/LagrangeMultiplierConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  LagrangeMultiplierConstrainedNewtonSolver::
  LagrangeMultiplierConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : NewtonSolver(p), problem_ptr(&p) {
    raise("LagrangeMultiplierConstrainedNewtonSolver: parallel computations "
          "are not supported");
  }  // end of
     // LagrangeMultiplierConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  LagrangeMultiplierConstrainedNewtonSolver::
  LagrangeMultiplierConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : NewtonSolver(p), problem_ptr(&p) {}

  bool LagrangeMultiplierConstrainedNewtonSolver::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
    if (!contains(params, "MaximumActiveSetIterations")) {
      return NonLinearSolverBase::setSolverParameters(ctx, params);
    }
    // the parameter specific to this solver must be a strictly positive
    // integer; the other parameters are validated and consumed by the base
    // solver
    auto validator = ParametersValidator{}.addStrictlyPositiveIntegerCheck(
        "MaximumActiveSetIterations",
        "maximum number of active-set iterations performed for unilateral "
        "constraints");
    auto osubparams = extract(ctx, params, {"MaximumActiveSetIterations"});
    if (isInvalid(osubparams)) {
      return false;
    }
    if (!validator.validate(ctx, *osubparams)) {
      return false;
    }
    const auto o = get<int>(ctx, *osubparams, "MaximumActiveSetIterations");
    if (isInvalid(o)) {
      return false;
    }
    this->max_active_set_iterations = *o;
    return NonLinearSolverBase::setSolverParameters(
        ctx, remove(params, {"MaximumActiveSetIterations"}));
  }  // end of
      // LagrangeMultiplierConstrainedNewtonSolver::setSolverParameters

  bool LagrangeMultiplierConstrainedNewtonSolver::buildConstraintData()
      const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "LMCNS::buildConstraintData",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    auto error = [this](const std::string& msg) noexcept -> bool {
      if (this->ctx_ptr != nullptr) {
        std::ignore = this->ctx_ptr->registerErrorMessage(msg);
      } else {
        getDefaultLogStream() << msg << std::endl;
      }
      return false;
    };
    const auto& constraints = this->problem_ptr->getConstraints();
    if (constraints.empty()) {
      return error(
          "LagrangeMultiplierConstrainedNewtonSolver::buildConstraintData: "
          "no multi-point constraint has been added to the problem");
    }
    const auto N = this->Height();
    //
    // essential degrees of freedom, which must not be involved in the
    // constraints
    const auto ess_dofs = this->problem_ptr->getEssentialDegreesOfFreedom();
    const std::set<size_type> essential_dofs{ess_dofs.begin(), ess_dofs.end()};
    //
    // checking the constraint matrices and right-hand sides and counting the
    // constraint rows
    this->constraint_data_is_built = false;
    auto total_rows = 0;
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      if (B.Height() == 0) {
        // the active set of a unilateral constraint may be empty
        if (!c->isUnilateral()) {
          return error(
              "LagrangeMultiplierConstrainedNewtonSolver::"
              "buildConstraintData: empty constraint matrix");
        }
        continue;
      }
      if (d.Size() != B.Height()) {
        return error(
            "LagrangeMultiplierConstrainedNewtonSolver::"
            "buildConstraintData: the size of the constraint "
            "right-hand side does not match the number of constraint rows");
      }
      for (int r = 0; r != B.Height(); ++r) {
        auto has_nonzero = false;
        for (int j = 0; j != B.RowSize(r); ++j) {
          const auto col = B.GetRowColumns(r)[j];
          if (essential_dofs.find(col) != essential_dofs.end()) {
            return error(
                "LagrangeMultiplierConstrainedNewtonSolver::"
                "buildConstraintData: constrained degrees of freedom "
                "cannot be handled by Dirichlet boundary conditions");
          }
          has_nonzero |= std::abs(B.GetRowEntries(r)[j]) > 1.0e-12;
        }
        if (!has_nonzero) {
          return error(
              "LagrangeMultiplierConstrainedNewtonSolver::"
              "buildConstraintData: degenerate constraint row");
        }
      }
      total_rows += B.Height();
    }
    //
    // assembling the constraint matrix `C` and the right-hand side `d`
    this->constraint_matrix = mfem::SparseMatrix(total_rows, N);
    this->constraint_rhs.SetSize(total_rows);
    auto row = 0;
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      for (int r = 0; r != B.Height(); ++r) {
        for (int j = 0; j != B.RowSize(r); ++j) {
          this->constraint_matrix.Add(row + r, B.GetRowColumns(r)[j],
                                      B.GetRowEntries(r)[j]);
        }
        this->constraint_rhs[row + r] = d[r];
      }
      row += B.Height();
    }
    this->constraint_matrix.Finalize();
    //
    // norms of the rows of `C`
    this->row_norms.SetSize(total_rows);
    for (int r = 0; r != total_rows; ++r) {
      auto n = real{};
      for (int j = 0; j != this->constraint_matrix.RowSize(r); ++j) {
        const auto v = this->constraint_matrix.GetRowEntries(r)[j];
        n += v * v;
      }
      this->row_norms[r] = std::sqrt(n);
    }
    //
    // the Lagrange multipliers of the last converged resolution are kept, so
    // that the initial residual, used as a reference by the convergence
    // criteria, does not contain the reactions of the constraints. They are
    // reset if the active sets have changed
    if (this->last_multipliers.Size() == total_rows) {
      this->multipliers = this->last_multipliers;
    } else {
      this->multipliers.SetSize(total_rows);
      this->multipliers = 0.0;
    }
    this->constraint_data_is_built = true;
    return true;
  }  // end of buildConstraintData

  void LagrangeMultiplierConstrainedNewtonSolver::computeStiffnessScale(
      const mfem::Vector& u) const {
    if (this->stiffness_scale > 0) {
      return;
    }
    const auto* const J =
        dynamic_cast<const mfem::SparseMatrix*>(&(this->oper->GetGradient(u)));
    MFEM_VERIFY(J != nullptr,
                "LagrangeMultiplierConstrainedNewtonSolver::"
                "computeStiffnessScale: the jacobian of the problem "
                "must be a sparse matrix");
    auto diagonal = mfem::Vector{};
    J->GetDiag(diagonal);
    const auto k = diagonal.Normlinf();
    this->stiffness_scale = k > 0 ? k : real{1};
  }  // end of computeStiffnessScale

  real LagrangeMultiplierConstrainedNewtonSolver::getRowWeight(
      const int row) const noexcept {
    const auto n = this->row_norms[row];
    return this->stiffness_scale / (n * n);
  }  // end of getRowWeight

  void LagrangeMultiplierConstrainedNewtonSolver::computeResidual(
      mfem::Vector& r, const mfem::Vector& u) const {
    // the residual of the problem, R(u)
    NonLinearSolverBase::computeResidual(r, u);
    // r <- r + C^T lambda, the displacement part of the KKT residual
    for (int row = 0; row != this->constraint_matrix.Height(); ++row) {
      const auto lam = this->multipliers[row];
      if (lam == 0.0) {
        continue;
      }
      for (int j = 0; j != this->constraint_matrix.RowSize(row); ++j) {
        r[this->constraint_matrix.GetRowColumns(row)[j]] +=
            lam * this->constraint_matrix.GetRowEntries(row)[j];
      }
    }
    // r <- r + C^T W (C u - d): the residual monitored by the Newton
    // iterations is augmented with the transposed constraint residual, so that
    // it does not vanish at an estimate of the solution that satisfies the
    // equilibrium equations without satisfying the constraints, which would
    // prevent the Newton iterations from enforcing them. The diagonal matrix W
    // converts the constraint residual to a force, so that it can be compared
    // to the residual of the problem, whatever the units. The associated
    // jacobian of the augmented residual, J + C^T W C, is assembled in
    // `computeNewtonCorrection`.
    this->computeStiffnessScale(u);
    this->work_rows.SetSize(this->constraint_matrix.Height());
    this->constraint_matrix.Mult(u, this->work_rows);
    for (int row = 0; row != this->constraint_matrix.Height(); ++row) {
      const auto v = this->getRowWeight(row) *
                     (this->work_rows[row] - this->constraint_rhs[row]);
      if (v == 0.0) {
        continue;
      }
      for (int j = 0; j != this->constraint_matrix.RowSize(row); ++j) {
        r[this->constraint_matrix.GetRowColumns(row)[j]] +=
            v * this->constraint_matrix.GetRowEntries(row)[j];
      }
    }
  }  // end of computeResidual

  bool LagrangeMultiplierConstrainedNewtonSolver::computeNewtonCorrection(
      mfem::Vector& c, const mfem::Vector& r,
      const mfem::Vector& u) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "LMCNS::computeNewtonCorrection",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    MFEM_ASSERT(this->oper != nullptr,
                "the Operator is not set (use SetOperator).");
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    const auto N = this->Height();
    const auto R = this->constraint_matrix.Height();
    // jacobian of the problem
    auto& J_ref = this->oper->GetGradient(u);
    auto* J = dynamic_cast<mfem::SparseMatrix*>(&J_ref);
    MFEM_VERIFY(J != nullptr,
                "LagrangeMultiplierConstrainedNewtonSolver::"
                "computeNewtonCorrection: the jacobian of the problem "
                "must be a sparse matrix");
    //
    // assembling the coupled KKT operator [[J + C^T W C, C^T], [C, 0]], where
    // the (1, 1) block is the jacobian of the augmented residual monitored by
    // `computeResidual`, see there
    this->coupled_operator =
        std::make_unique<mfem::SparseMatrix>(N + R, N + R);
    for (int i = 0; i != N; ++i) {
      for (int j = 0; j != J->RowSize(i); ++j) {
        this->coupled_operator->Add(
            i, J->GetRowColumns(i)[j], J->GetRowEntries(i)[j]);
      }
    }
    for (int row = 0; row != R; ++row) {
      const auto row_size = this->constraint_matrix.RowSize(row);
      const auto w = this->getRowWeight(row);
      for (int j = 0; j != row_size; ++j) {
        const auto col = this->constraint_matrix.GetRowColumns(row)[j];
        const auto v = this->constraint_matrix.GetRowEntries(row)[j];
        this->coupled_operator->Add(N + row, col, v);  // C block
        this->coupled_operator->Add(col, N + row, v);  // C^T block
        // (1, 1) block: J <- J + C^T W C
        for (int k = 0; k != row_size; ++k) {
          this->coupled_operator->Add(
              col, this->constraint_matrix.GetRowColumns(row)[k],
              w * v * this->constraint_matrix.GetRowEntries(row)[k]);
        }
      }
    }
    this->coupled_operator->Finalize();
    //
    // right-hand side of the coupled system, [−r; d − C u], where r is the
    // augmented residual monitored by `computeResidual`
    this->coupled_rhs.SetSize(N + R);
    for (int i = 0; i != N; ++i) {
      this->coupled_rhs[i] = -r[i];
    }
    this->work_rows.SetSize(R);
    this->constraint_matrix.Mult(u, this->work_rows);
    for (int row = 0; row != R; ++row) {
      this->coupled_rhs[N + row] =
          this->constraint_rhs[row] - this->work_rows[row];
    }
    //
    // solving the coupled system: coupled_solution = [du; dlambda]
    this->prec->SetOperator(*this->coupled_operator);
    this->coupled_solution.SetSize(N + R);
    this->prec->Mult(this->coupled_rhs, this->coupled_solution);
    clearHypreErrors();
    const auto linear_solver_converged =
        this->discardLinearSolverFailure || hasConverged(*(this->prec));
    //
    // updating the Lagrange multipliers and extracting the correction: the
    // caller computes x <- x − c, hence c = −du
    for (int row = 0; row != R; ++row) {
      this->multipliers[row] += this->coupled_solution[N + row];
    }
    for (int i = 0; i != N; ++i) {
      c[i] = -this->coupled_solution[i];
    }
    return linear_solver_converged;
  }  // end of computeNewtonCorrection

  void LagrangeMultiplierConstrainedNewtonSolver::Mult(
      const mfem::Vector& b, mfem::Vector& x) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "LMCNS::Mult",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    // the constraint data are rebuilt at the beginning of each call, as the
    // right-hand side of the constraints may have been updated since the
    // last time step and the active sets of the unilateral constraints may
    // have changed
    auto built = this->buildConstraintData();
    if (!built) {
      this->converged = false;
      this->final_iter = 0;
      this->final_norm = std::numeric_limits<real>::max();
      return;
    }
    // the error messages require an execution context; `Mult` may be called
    // without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    // guarding against a premature convergence: the constraint residual
    // must be small enough. It is converted to a force, so that it can be
    // compared to the tolerances of the solver
    auto check_constraint_residual = [&](Context&) noexcept -> bool {
      // relative precision on the displacements below which a violation is
      // considered as a round-off error
      constexpr auto eps = real{1e-10};
      const auto k = this->stiffness_scale;
      const auto tolerance =
          std::max(this->abs_tol, this->rel_tol * this->GetInitialNorm());
      const auto u_max = x.Normlinf();
      this->work_rows.SetSize(this->constraint_matrix.Height());
      this->constraint_matrix.Mult(x, this->work_rows);
      for (int row = 0; row != this->work_rows.Size(); ++row) {
        const auto n = this->row_norms[row];
        const auto d = this->constraint_rhs[row];
        const auto violation = std::abs(this->work_rows[row] - d) / n;
        const auto round_off = eps * (u_max + std::abs(d) / n);
        if (k * violation > std::max(tolerance, k * round_off)) {
          auto msg = std::ostringstream{};
          msg << "LagrangeMultiplierConstrainedNewtonSolver::Mult: the "
                 "constraint residual did not converge (violation = "
              << violation << ")";
          std::ignore = ctx.registerErrorMessage(msg.str());
          return false;
        }
      }
      return true;
    };
    const auto& constraints = this->problem_ptr->getConstraints();
    // unilateral constraints are handled by an active-set method: the non
    // linear problem is solved repeatedly, the active set of each unilateral
    // constraint being updated from the solution provided by the previous
    // solve, until the active sets stabilize
    auto has_unilateral = false;
    for (const auto& c : constraints) {
      has_unilateral |= c->isUnilateral();
    }
    if (!has_unilateral) {
      NewtonSolver::Mult(b, x);
      this->last_solution = x;
      if (this->converged && !check_constraint_residual(ctx)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
      }
      if (this->converged) {
        this->last_multipliers = this->multipliers;
      }
      return;
    }
    auto is_active_set_stable = false;
    for (auto outer_iteration = 0;
         !is_active_set_stable &&
         outer_iteration < this->max_active_set_iterations;
         ++outer_iteration) {
      NewtonSolver::Mult(b, x);
      this->last_solution = x;
      if (!this->converged) {
        // the non linear solve failed; the failure is propagated
        return;
      }
      if (!check_constraint_residual(ctx)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
      // updating the active sets of the unilateral constraints
      auto changed = false;
      auto failed = false;
      for (const auto& c : constraints) {
        if (c->isUnilateral()) {
          const auto updated = c->updateActiveSet(ctx, x);
          failed |= !updated.has_value();
          changed |= updated.value_or(false);
        }
      }
      if (!(changed || failed)) {
        is_active_set_stable = true;
        this->last_multipliers = this->multipliers;
        break;
      }
      if (outer_iteration + 1 == this->max_active_set_iterations) {
        break;
      }
      // the constraint data are rebuilt even if an update failed, so that a
      // retry of the resolution starts from data consistent with the last
      // active sets
      built = this->buildConstraintData();
      if ((!built) || failed) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    if (!is_active_set_stable) {
      std::ignore = ctx.registerErrorMessage(
          "LagrangeMultiplierConstrainedNewtonSolver::Mult: the active sets "
          "of the unilateral constraints did not stabilize");
      this->converged = false;
      this->final_iter = 0;
      this->final_norm = std::numeric_limits<real>::max();
    }
  }  // end of Mult

  bool LagrangeMultiplierConstrainedNewtonSolver::getLagrangeMultipliers(
      Context& ctx, mfem::Vector& lambda) const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "LMCNS::getLagrangeMultipliers",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    if (!this->constraint_data_is_built) {
      return ctx.registerErrorMessage(
          "LagrangeMultiplierConstrainedNewtonSolver::"
          "getLagrangeMultipliers: the constraint data has not been built "
          "yet, please call `Mult` first");
    }
    if (this->last_solution.Size() == 0) {
      return ctx.registerErrorMessage(
          "LagrangeMultiplierConstrainedNewtonSolver::"
          "getLagrangeMultipliers: no solution has been computed yet");
    }
    lambda = this->multipliers;
    return true;
  }  // end of getLagrangeMultipliers

  LagrangeMultiplierConstrainedNewtonSolver::
  ~LagrangeMultiplierConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
