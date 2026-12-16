/*!
 * \file   src/LagrangeMultiplierConstrainedNewtonSolver.cxx
 * \brief  This file implements the
 * `LagrangeMultiplierConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <algorithm>
#include <limits>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include <mfem/linalg/sparsemat.hpp>
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/LagrangeMultiplierConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief maximum number of active-set iterations performed by
     * `LagrangeMultiplierConstrainedNewtonSolver::Mult` for unilateral
     * constraints
     */
    constexpr const auto max_active_set_iterations = 100;

  }  // end of anonymous namespace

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
    // the Lagrange multipliers are reset, as the constraint data may have
    // changed since the last resolution
    this->multipliers.SetSize(total_rows);
    this->multipliers = 0.0;
    this->constraint_data_is_built = true;
    return true;
  }  // end of buildConstraintData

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
    // r <- r + C^T (C u - d): the residual monitored by the Newton iterations
    // is augmented with the transposed constraint residual, so that it does
    // not vanish at an estimate of the solution that satisfies the equilibrium
    // equations without satisfying the constraints, which would prevent the
    // Newton iterations from enforcing them. The associated jacobian of the
    // augmented residual, J + C^T C, is assembled in
    // `computeNewtonCorrection`.
    this->work_rows.SetSize(this->constraint_matrix.Height());
    this->constraint_matrix.Mult(u, this->work_rows);
    for (int row = 0; row != this->constraint_matrix.Height(); ++row) {
      const auto v = this->work_rows[row] - this->constraint_rhs[row];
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
    // assembling the coupled KKT operator [[J + C^T C, C^T], [C, 0]], where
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
      for (int j = 0; j != row_size; ++j) {
        const auto col = this->constraint_matrix.GetRowColumns(row)[j];
        const auto v = this->constraint_matrix.GetRowEntries(row)[j];
        this->coupled_operator->Add(N + row, col, v);  // C block
        this->coupled_operator->Add(col, N + row, v);  // C^T block
        // (1, 1) block: J <- J + C^T C
        for (int k = 0; k != row_size; ++k) {
          this->coupled_operator->Add(
              col, this->constraint_matrix.GetRowColumns(row)[k],
              v * this->constraint_matrix.GetRowEntries(row)[k]);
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
    // must be small enough
    auto check_constraint_residual = [&](Context&) noexcept -> bool {
      this->work_rows.SetSize(this->constraint_matrix.Height());
      this->constraint_matrix.Mult(x, this->work_rows);
      auto violation = real{};
      auto d_max = real{};
      for (int row = 0; row != this->work_rows.Size(); ++row) {
        violation =
            std::max(violation, std::abs(this->work_rows[row] -
                                         this->constraint_rhs[row]));
        d_max = std::max(d_max, std::abs(this->constraint_rhs[row]));
      }
      if (violation >
          std::max(this->abs_tol, this->rel_tol * std::max(real{1.0}, d_max))) {
        std::ignore = ctx.registerErrorMessage(
            "LagrangeMultiplierConstrainedNewtonSolver::Mult: the constraint "
            "residual did not converge (violation = " +
            std::to_string(violation) + ")");
        return false;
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
      return;
    }
    auto is_active_set_stable = false;
    for (auto outer_iteration = 0;
         !is_active_set_stable && outer_iteration < max_active_set_iterations;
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
      for (const auto& c : constraints) {
        if (c->isUnilateral()) {
          changed |= c->updateActiveSet(ctx, x);
        }
      }
      if (!changed) {
        is_active_set_stable = true;
        break;
      }
      if (outer_iteration + 1 == max_active_set_iterations) {
        break;
      }
      built = this->buildConstraintData();
      if (!built) {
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
