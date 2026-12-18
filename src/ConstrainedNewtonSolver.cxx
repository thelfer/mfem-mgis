/*!
 * \file   src/ConstrainedNewtonSolver.cxx
 * \brief  This file implements the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <limits>
#include <memory>
#include <sstream>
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
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : NewtonSolverBase(p),
        problem_ptr(&p),
        is_parallel_computation(true),
        enforcement(p.getConstraintEnforcement()) {}  // end of
                                                      // ConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : NewtonSolverBase(p),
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
    const auto& fed = this->problem_ptr->getFiniteElementDiscretization();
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
      // the ties between the processes, if any, are part of the elimination
      // operator `P`; its status must be the same on all the processes, else
      // the Newton iterations would not be synchronized
      if (!this->enforcement.buildProlongation(ctx, fed, this->comm)) {
        return false;
      }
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
    this->constraint_records.clear();
    this->constraint_records.reserve(constraints.size());
    for (const auto& c : constraints) {
      this->constraint_records.push_back(
          ConstraintRecord{c.get(), c->getStrategy()});
    }
    this->constraint_data_is_built = true;
    return true;
  }  // end of buildConstraintData

  bool ConstrainedNewtonSolver::isConstraintDataUpToDate() const noexcept {
    const auto& constraints = this->problem_ptr->getConstraints();
    if (!this->constraint_data_is_built ||
        this->constraint_records.size() != constraints.size()) {
      return false;
    }
    for (std::size_t i = 0; i != constraints.size(); ++i) {
      const auto& record = this->constraint_records[i];
      if (record.constraint_ptr != constraints[i].get() ||
          record.strategy != constraints[i]->getStrategy()) {
        return false;
      }
    }
    return true;
  }  // end of isConstraintDataUpToDate

  void ConstrainedNewtonSolver::computeStiffnessScale(
      const mfem::Vector& u) const {
    if (this->enforcement.stiffness_scale > 0) {
      return;
    }
    real k = 0.0;
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the jacobian of the problem is a hypre parallel matrix: the largest
      // diagonal term owned by the process is merged with a maximum
      // reduction, so that the characteristic stiffness is the same on all
      // the processes
      auto* const J = dynamic_cast<mfem::HypreParMatrix*>(
          &(this->oper->GetGradient(u)));
      MFEM_VERIFY(J != nullptr,
                  "ConstrainedNewtonSolver::computeStiffnessScale: the "
                  "jacobian of the problem must be a hypre parallel matrix");
      auto diagonal = mfem::Vector{};
      J->GetDiag(diagonal);
      k = diagonal.Normlinf();
      MPI_Allreduce(MPI_IN_PLACE, &k, 1, mpi_type<real>, MPI_MAX,
                    this->comm);
    } else
#endif /* MFEM_USE_MPI */
    {
      const auto* const J =
          dynamic_cast<const mfem::SparseMatrix*>(&(this->oper->GetGradient(u)));
      MFEM_VERIFY(J != nullptr,
                  "ConstrainedNewtonSolver::computeStiffnessScale: the "
                  "jacobian of the problem must be a sparse matrix");
      auto diagonal = mfem::Vector{};
      J->GetDiag(diagonal);
      k = diagonal.Normlinf();
    }
    this->enforcement.stiffness_scale = k > 0 ? k : real{1};
  }  // end of computeStiffnessScale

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
    // or its enforcement strategy has been changed since the last call
    if (!this->isConstraintDataUpToDate()) {
      // the building phase synchronizes its status across the processes and
      // updates the built flag and the constraint records
      if (!this->buildConstraintData()) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    // NOTE: the Lagrange multipliers are not restored here: on this branch
    // they are warm started by the prediction and preserved by
    // `ConstraintEnforcement::build`, which is the mechanism that feeds the
    // augmented residual; restoring them from a saved copy would clobber the
    // prediction.
    // the error messages require an execution context; `Mult` may be called
    // without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    // guarding against a premature convergence: the residual of the
    // constraints enforced by Lagrange multipliers must be small enough. It is
    // converted to a force, so that it can be compared to the tolerances of the
    // solver
    auto check_multiplier_residual = [&](Context&) noexcept -> bool {
      const auto& M = this->enforcement.multiplier_matrix;
      // the early return must be the same on all the processes, else the
      // reductions below would not be synchronized: a process may own no
      // multiplier row even though another process does, e.g. when the rows
      // of a constraint are distributed over the processes
      auto has_multipliers = M.Height() != 0;
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        has_multipliers = isTrueOnAnyProcess(this->comm, has_multipliers);
      }
#endif /* MFEM_USE_MPI */
      if (!has_multipliers) {
        return true;
      }
      // relative precision on the displacements below which a violation is
      // considered as a round-off error
      constexpr auto eps = real{1e-10};
      const auto k = this->enforcement.stiffness_scale;
      // the MultiplierResidualTolerance method parameter of the constraints,
      // when present, overrides the absolute tolerance of the solver
      const auto& cs = this->problem_ptr->getConstraints();
      const auto mrt =
          cs.empty() ? -1.0
                     : getMethodMultiplierResidualTolerance(ctx, *cs.front());
      const auto tolerance =
          mrt >= 0.0 ? mrt
                     : std::max(this->abs_tol,
                                this->rel_tol * this->GetInitialNorm());
      const auto u_max = x.Normlinf();
      M.Mult(x, this->work_multiplier_rows);
      // the excess of the violation of each row, converted to a force, over
      // the largest threshold it can be compared to: the check fails as soon
      // as one row exceeds its threshold
      auto excess = -std::numeric_limits<real>::max();
      auto violation = real{};
      for (int row = 0; row != M.Height(); ++row) {
        const auto n = this->enforcement.multiplier_row_norms[row];
        const auto d = this->enforcement.multiplier_rhs[row];
        const auto row_violation =
            std::abs(this->work_multiplier_rows[row] - d) / n;
        const auto round_off = eps * (u_max + std::abs(d) / n);
        excess =
            std::max(excess,
                     k * row_violation - std::max(tolerance, k * round_off));
        violation = std::max(violation, row_violation);
      }
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the local excesses are merged with a maximum reduction, so that the
        // check fails on all the processes as soon as it fails on one of them,
        // else the convergence of the Newton iterations would not be
        // synchronized: the multiplier rows are processor-local
        MPI_Allreduce(MPI_IN_PLACE, &excess, 1, mpi_type<real>, MPI_MAX,
                      this->comm);
      }
#endif /* MFEM_USE_MPI */
      if (excess > 0.0) {
        std::ignore = ctx.registerErrorMessage(
            "ConstrainedNewtonSolver::Mult: the residual of the constraints "
            "enforced by Lagrange multipliers did not converge (violation = " +
            std::to_string(violation) + ")");
        return false;
      }
      return true;
    };  // end of check_multiplier_residual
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
      NewtonSolverBase::Mult(b, x);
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
      if (outer_iteration != 0) {
        // the contact may be the only loading. The reference norm, set by the
        // first resolution, must then take the displacements imposed by the
        // new active rows into account
        auto residual = mfem::Vector(this->Height());
        if (!this->processNewUnknownsEstimate(x)) {
          this->converged = false;
          return;
        }
        this->computeResidual(residual, x);
        const auto norm = this->Norm(residual);
        if (norm > this->global_residual_reference_norm.value_or(0)) {
          const auto set_norm = [&ctx, norm](const auto& criteria) {
            return std::all_of(
                criteria.begin(), criteria.end(), [&ctx, norm](const auto& c) {
                  return c->setGlobalResidualReferenceNorm(ctx, norm);
                });
          };
          if (!(set_norm(this->convergence_criteria) &&
                set_norm(this->additional_convergence_criteria))) {
            this->converged = false;
            return;
          }
          this->global_residual_reference_norm = norm;
        }
      }
      NewtonSolverBase::Mult(b, x);
      this->last_solution = x;
      if (!this->converged) {
        // the non linear solve failed; the failure is propagated
        return;
      }
      if (!check_multiplier_residual(ctx)) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
      // updating the active sets of the unilateral constraints. The traction
      // forces smaller than the tolerance on the residual are not significant
      auto lambda = mfem::Vector{};
      if (!this->getLagrangeMultipliers(ctx, lambda)) {
        this->converged = false;
        return;
      }
      const auto tolerance = std::max(
          this->rel_tol * this->global_residual_reference_norm.value_or(0),
          this->abs_tol);
      auto changed = false;
      auto row_offset = 0;
      for (const auto& c : constraints) {
        const auto n_rows = c->getConstraintMatrix().Height();
        if (c->isUnilateral()) {
          const auto row_multipliers =
              mfem::Vector(lambda.GetData() + row_offset, n_rows);
          changed |= c->releaseTensileRows(ctx, row_multipliers, tolerance);
          changed |= c->updateActiveSet(ctx, x);
        }
        row_offset += n_rows;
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
    // the characteristic stiffness must be computed on all the processes,
    // else the reduction inside computeStiffnessScale would not be
    // synchronized: a process may own no multiplier row even though another
    // process does, e.g. when the rows of a constraint are distributed over
    // the processes
    auto has_multiplier_rows = M.Height() != 0;
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      has_multiplier_rows = isTrueOnAnyProcess(this->comm, has_multiplier_rows);
    }
#endif /* MFEM_USE_MPI */
    if (has_multiplier_rows) {
      this->computeStiffnessScale(u);
    }
    if (M.Height() != 0) {
      M.Mult(u, this->work_multiplier_rows);
      for (int row = 0; row != M.Height(); ++row) {
        const auto v = this->enforcement.multipliers[row] +
                       this->enforcement.getMultiplierRowWeight(row) *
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
    MFEM_ASSERT(this->prec != nullptr,
                "the Solver is not set (use setLinearSolver).");
    // the linear solver used for the constrained resolution: the one
    // selected by the LinearSolver method parameter when present, the
    // elimination linear solver of the problem otherwise, else the linear
    // solver of the problem
    auto& ls = this->getCorrectionLinearSolver();
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      const auto R = this->enforcement.multiplier_matrix.Height();
      // the branch must be the same on all the processes, else the
      // collective calls of the two branches would not be synchronized: a
      // process may own no multiplier row even though another process does,
      // e.g. when the rows of a constraint are distributed over the
      // processes and a process owns no row of any constraint enforced by
      // Lagrange multipliers
      const auto has_multipliers = isTrueOnAnyProcess(this->comm, R != 0);
      if (!has_multipliers) {
        ls.SetOperator(this->getJacobian(u));
        ls.Mult(r, this->work_correction);
        // lifting the correction back to the full space: c = P c_c
        this->enforcement.lift(this->work_correction, c);
      } else {
        // solving the coupled KKT system: the multiplier unknowns are
        // interleaved with the degrees of freedom of the process owning their
        // constraint rows, see
        // ConstraintEnforcement::assembleCoupledSystemParallel. The coarse
        // stage of the elimination is bypassed: the coupled system carries
        // the multiplier rows of the constraints enforced by Lagrange
        // multipliers
        auto& J_ref = this->getJacobian(u);
        auto* J_red = dynamic_cast<mfem::HypreParMatrix*>(&J_ref);
        MFEM_VERIFY(J_red != nullptr,
                    "ConstrainedNewtonSolver::computeNewtonCorrection: the "
                    "reduced jacobian must be a hypre parallel matrix");
        auto* K = this->enforcement.assembleCoupledSystemParallel(
            *J_red, r, u, this->coupled_rhs);
        ls.SetOperator(*K);
        this->coupled_solution.SetSize(this->Height() + R);
        ls.Mult(this->coupled_rhs, this->coupled_solution);
        // updating the Lagrange multipliers and extracting the correction:
        // the caller computes x <- x − c, hence c = −P du_p
        for (int row = 0; row != R; ++row) {
          this->enforcement.multipliers[row] +=
              this->coupled_solution[this->Height() + row];
        }
        for (int i = 0; i != this->Height(); ++i) {
          this->work_correction[i] = -this->coupled_solution[i];
        }
        this->enforcement.lift(this->work_correction, c);
      }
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
    return hasConverged(ls);
  }  // end of computeNewtonCorrection

  LinearSolver& ConstrainedNewtonSolver::getCorrectionLinearSolver()
      const noexcept {
    auto* const elim = this->problem_ptr->getEliminationLinearSolver();
    // when the constraints are enforced by Lagrange multipliers, the coupled
    // KKT system is solved with the linear solver selected by the LinearSolver
    // method parameter when present, else the linear solver of the problem:
    // the coupled system is indefinite, hence the elimination linear solver,
    // which may be iterative, does not apply in this case
    if (this->enforcement.multiplier_matrix.Height() != 0) {
      return this->enforcement.getLinearSolver(*(this->prec));
    }
    // the reduced system arising from the pure elimination is solved with the
    // linear solver selected by the LinearSolver method parameter when present,
    // the elimination linear solver of the problem otherwise, else the linear
    // solver of the problem
    return this->enforcement.getLinearSolver(
        elim != nullptr ? *elim : *(this->prec));
  }  // end of getCorrectionLinearSolver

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
#ifdef MFEM_USE_MPI
    if (!this->enforcement.coarse_couplings.empty()) {
      // removing the forces associated with the coarse couplings, so that the
      // residual only contains the forces of the local constraints
      auto reduced = mfem::Vector(this->Height());
      this->enforcement.projector->MultTranspose(residual, reduced);
      for (const auto& coupling : this->enforcement.coarse_couplings) {
        auto mu = real{};
        if (coupling.slaved_dof != -1) {
          mu = -reduced[coupling.slaved_dof] / coupling.slaved_entry;
        }
        auto sum = real{};
        MPI_Allreduce(&mu, &sum, 1, mfem::MPITypeMap<real>::mpi_type, MPI_SUM,
                      this->comm);
        if (getMPIRank(this->comm) == coupling.root) {
          mu = -sum;
        }
        for (int j = 0; j != coupling.row->RowSize(0); ++j) {
          residual[coupling.row->GetRowColumns(0)[j]] +=
              mu * coupling.row->GetRowEntries(0)[j];
        }
      }
    }
#endif /* MFEM_USE_MPI */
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

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
