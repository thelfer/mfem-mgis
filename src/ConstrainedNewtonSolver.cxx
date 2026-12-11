/*!
 * \file   src/ConstrainedNewtonSolver.cxx
 * \brief  This file implements the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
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
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ConstraintEnforcement.hxx"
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

  /*!
   * \brief select the slaved degrees of freedom of a block of constraints
   *
   * The degrees of freedom are selected by a Gaussian elimination of the rows
   * of the block. Selecting the largest entry of each row keeps the
   * elimination map well conditioned.
   * \return the slaved degrees of freedom, one per row. The returned array is
   * empty if the rows of the block are linearly dependent.
   * \param[in] B: constraint matrix
   * \param[in] rows: rows of the block
   * \param[in] columns: degrees of freedom involved in the block
   */
  static mfem::Array<int> selectSecondaryDegreesOfFreedom(
      const mfem::SparseMatrix& B,
      const mfem::Array<int>& rows,
      const mfem::Array<int>& columns) {
    const auto n = rows.Size();
    const auto m = columns.Size();
    if (n > m) {
      return {};
    }
    auto secondary = mfem::Array<int>{};
    mfem::DenseMatrix A(n, m);
    B.GetSubMatrix(rows, columns, A);
    const auto get_largest_entry = [&A, m](const int r) {
      int c = 0;
      for (int j = 1; j < m; ++j) {
        if (std::abs(A(r, j)) > std::abs(A(r, c))) {
          c = j;
        }
      }
      return c;
    };
    // magnitude of the rows, before the elimination
    auto scales = mfem::Vector(n);
    for (int r = 0; r != n; ++r) {
      scales[r] = std::abs(A(r, get_largest_entry(r)));
    }
    for (int r = 0; r != n; ++r) {
      const auto c = get_largest_entry(r);
      if (!(std::abs(A(r, c)) > 1e-10 * scales[r])) {
        return {};
      }
      secondary.Append(columns[c]);
      for (int i = r + 1; i != n; ++i) {
        const auto factor = A(i, c) / A(r, c);
        for (int j = 0; j != m; ++j) {
          A(i, j) -= factor * A(r, j);
        }
        A(i, c) = 0.;
      }
    }
    return secondary;
  }  // end of selectSecondaryDegreesOfFreedom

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
    this->constraint_data_is_built = true;
    this->number_of_constraints = this->problem_ptr->getConstraints().size();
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

  void ConstrainedNewtonSolver::Mult(const mfem::Vector& b,
                                     mfem::Vector& x) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::Mult", this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    // the constraint data must be built again if a constraint has been added
    // since the last call
    const auto n_constraints = this->problem_ptr->getConstraints().size();
    if ((!this->constraint_data_is_built) ||
        (this->number_of_constraints != n_constraints)) {
      // the building phase synchronizes its status across the processes and
      // updates the built flag and the constraint counter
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
    // guarding against a premature convergence: the residual of the
    // constraints enforced by Lagrange multipliers must be small enough
    auto check_multiplier_residual = [&](Context&) noexcept -> bool {
      const auto& M = this->enforcement.multiplier_matrix;
      if (M.Height() == 0) {
        return true;
      }
      M.Mult(x, this->work_multiplier_rows);
      auto violation = real{};
      auto d_max = real{};
      for (int row = 0; row != M.Height(); ++row) {
        violation = std::max(violation,
                             std::abs(this->work_multiplier_rows[row] -
                                      this->enforcement.multiplier_rhs[row]));
        d_max =
            std::max(d_max, std::abs(this->enforcement.multiplier_rhs[row]));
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
    };
    const auto& constraints = this->problem_ptr->getConstraints();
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
      if (this->converged && !check_multiplier_residual(ctx)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
      }
      return;
    }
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
      if (!check_multiplier_residual(ctx)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
      }
      // updating the active sets of the unilateral constraints
      auto changed = false;
      for (const auto& c : constraints) {
        if (c->isUnilateral()) {
          changed |= c->updateActiveSet(ctx, x);
        }
      }
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the stability of the active-set iteration must be the same on all
        // the processes, else the non linear solves would not be synchronized
        changed = isTrueOnAnyProcess(this->comm, changed);
      }
#endif /* MFEM_USE_MPI */
      if (!changed) {
        is_active_set_stable = true;
        break;
      }
      if (outer_iteration + 1 == maximum_active_set_iterations) {
        break;
      }
      if (!this->buildConstraintData()) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    if (!is_active_set_stable) {
      std::ignore = ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::Mult: the active sets of the unilateral "
          "constraints did not stabilize");
      this->converged = false;
      this->final_iter = 0;
      this->final_norm = std::numeric_limits<real>::max();
    }
  }  // end of Mult

  void ConstrainedNewtonSolver::computeResidual(mfem::Vector& r,
                                                const mfem::Vector& u) const {
    NonLinearSolverBase::computeResidual(r, u);
    // r <- r + M^T (lambda + (M u - d_M)), the augmented multiplier part of
    // the KKT residual: it prevents the residual monitored by the Newton
    // iterations from vanishing at an estimate of the solution which
    // satisfies the equilibrium equations without satisfying the multiplier
    // constraints, see the documentation of the class
    const auto& M = this->enforcement.multiplier_matrix;
    if (M.Height() != 0) {
      M.Mult(u, this->work_multiplier_rows);
      for (int row = 0; row != M.Height(); ++row) {
        const auto v = this->enforcement.multipliers[row] +
                       (this->work_multiplier_rows[row] -
                        this->enforcement.multiplier_rhs[row]);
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
      return *this->enforcement.reducedJacobianParallel(*Jh);
    }
#endif /* MFEM_USE_MPI */
    auto* Jsp = dynamic_cast<mfem::SparseMatrix*>(&J);
    MFEM_VERIFY(Jsp != nullptr,
                "ConstrainedNewtonSolver::getJacobian: the jacobian of the "
                "problem must be a sparse matrix");
    return *this->enforcement.reducedJacobian(*Jsp);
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
        this->enforcement.assembleCoupledSystem(*J_red, this->work_primary, u,
                                                *this->coupled_operator,
                                                this->coupled_rhs);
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
    // NOTE: in parallel computations, a process may own no degree of freedom
    if (this->last_solution.Size() != this->Height()) {
      return ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::getLagrangeMultipliers: no solution has "
          "been computed yet");
    }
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
    // the solution provided by the last call to `Mult`. At the solution, the
    // residual belongs to the range of `C^T`, i.e. `r = -C^T lambda`, hence,
    // block per block, `lambda_k = -B_s^{-T} r_s`, where `r_s` are the
    // components of the residual associated with the slaved degrees of
    // freedom of the block
    auto residual = mfem::Vector(this->Height());
    this->oper->Mult(this->last_solution, residual);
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
