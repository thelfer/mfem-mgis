/*!
 * \file   src/ConstrainedNewtonSolver.cxx
 * \brief  This file implements the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mfem/linalg/constraints.hpp>
#include <mfem/linalg/densemat.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/linalg/hypre.hpp>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

  namespace {

    /*!
     * \brief maximum number of active-set iterations performed by
     * `ConstrainedNewtonSolver::Mult` for unilateral constraints
     */
    constexpr const auto max_active_set_iterations = 100;

  }  // end of anonymous namespace

#ifdef MFEM_USE_MPI

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : UnconstrainedNewtonSolver(p),
        problem_ptr(&p),
        is_parallel_computation(true) {}  // end of ConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : UnconstrainedNewtonSolver(p),
        problem_ptr(&p),
        is_parallel_computation(false) {}  // end of ConstrainedNewtonSolver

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
          "ConstrainedNewtonSolver::buildConstraintData: no "
          "multi-point constraint has been added to the problem");
    }
    const auto N = this->Height();
    //
    // resetting the data built by a previous call, so that this method can be
    // called again when the active set of a unilateral constraint changed
    this->constraint_data_is_built = false;
    this->blocks.clear();
    this->eliminators.clear();
    this->projector.reset();
    this->lifting_map.reset();
    this->lifting_map_transpose.reset();
    this->reduced_jacobian.reset();
#ifdef MFEM_USE_MPI
    this->reduced_jacobian_parallel.reset();
#endif /* MFEM_USE_MPI */
    this->primary_dofs.DeleteAll();
    this->constraint_records.clear();
    this->multiplier_constraint_matrix = mfem::SparseMatrix{0, 0};
    this->multiplier_rhs.SetSize(0);
    this->multipliers.SetSize(0);
    this->lifted_multiplier_matrix.reset();
    this->lifted_multiplier_rhs.SetSize(0);
    this->coupled_operator.reset();
    this->coupled_rhs.SetSize(0);
    this->coupled_solution.SetSize(0);
    this->work_multiplier_rows.SetSize(0);
    //
    // checking the constraint matrices and right-hand sides
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      if (B.Height() == 0) {
        // in parallel computations, a process may own no constrained degree
        // of freedom, hence an empty constraint matrix is valid; the active
        // set of a unilateral constraint may also be empty
        if (!this->is_parallel_computation && !c->isUnilateral()) {
          return error(
              "ConstrainedNewtonSolver::buildConstraintData: empty "
              "constraint matrix");
        }
        continue;
      }
      if (d.Size() != B.Height()) {
        return error(
            "ConstrainedNewtonSolver::buildConstraintData: the size "
            "of the constraint right-hand side does not match the "
            "number of constraint rows");
      }
    }
    //
    // essential degrees of freedom, which must not be involved in the
    // constraints
    const auto ess_dofs = this->problem_ptr->getEssentialDegreesOfFreedom();
    const std::set<size_type> essential_dofs{ess_dofs.begin(), ess_dofs.end()};
    //
    // splitting the constraints into independent blocks
    // each degree of freedom must belong to a single block, as required by
    // the elimination strategy, see the documentation of
    // mfem::EliminationProjection
    std::map<size_type, size_type> block_of_dof;
    auto row_offset = 0;
    auto multiplier_offset = 0;
    this->constraint_records.reserve(constraints.size());
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      this->constraint_records.push_back(
          ConstraintRecord{c.get(), c->getStrategy(), row_offset, -1});
      if (B.Height() == 0) {
        // the process owns no constrained degree of freedom or the active set
        // of a unilateral constraint is empty
        continue;
      }
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        // the exposed rows of a constraint enforced by Lagrange multipliers
        // form the rows of `multiplier_constraint_matrix`
        this->constraint_records.back().multiplier_offset = multiplier_offset;
        for (int r = 0; r != B.Height(); ++r) {
          auto has_nonzero = false;
          for (int j = 0; j != B.RowSize(r); ++j) {
            const auto col = B.GetRowColumns(r)[j];
            if (essential_dofs.find(col) != essential_dofs.end()) {
              return error(
                  "ConstrainedNewtonSolver::buildConstraintData: "
                  "constrained degrees of freedom cannot be handled by "
                  "Dirichlet boundary conditions");
            }
            has_nonzero |= std::abs(B.GetRowEntries(r)[j]) > 1.0e-12;
          }
          if (!has_nonzero) {
            return error(
                "ConstrainedNewtonSolver::buildConstraintData: "
                "degenerate constraint row");
          }
        }
        row_offset += B.Height();
        multiplier_offset += B.Height();
        continue;
      }
      const auto& row_starts = c->getRowStarts();
      if (row_starts.Size() < 2 || row_starts[0] != 0 ||
          row_starts[row_starts.Size() - 1] != B.Height()) {
        return error(
            "ConstrainedNewtonSolver::buildConstraintData: invalid "
            "row starts");
      }
      for (int k = 0; k + 1 != row_starts.Size(); ++k) {
        const int first_row = row_starts[k];
        const int last_row = row_starts[k + 1];
        if (last_row <= first_row) {
          continue;
        }
        // rows and columns involved in the block
        auto rows = mfem::Array<int>{};
        std::set<size_type> columns;
        for (int r = first_row; r != last_row; ++r) {
          rows.Append(r);
          for (int j = 0; j != B.RowSize(r); ++j) {
            columns.insert(B.GetRowColumns(r)[j]);
          }
        }
        // slaved degrees of freedom
        auto block_dofs = mfem::Array<int>{};
        for (const auto col : columns) {
          block_dofs.Append(col);
        }
        auto secondary = selectSecondaryDegreesOfFreedom(B, rows, block_dofs);
        if (secondary.Size() != rows.Size()) {
          return error("ConstrainedNewtonSolver::buildConstraintData: the "
                       "constraints of a block are not independent");
        }
        // checking that the degrees of freedom of the block belong to no
        // other block
        for (const auto col : columns) {
          const auto ob = block_of_dof.find(col);
          if (ob != block_of_dof.end()) {
            return error(
                "ConstrainedNewtonSolver::buildConstraintData: "
                "blocks of constraints must not share degrees of "
                "freedom");
          }
          block_of_dof[col] = blocks.size();
        }
        // checking that constrained degrees of freedom are not handled by
        // Dirichlet boundary conditions
        for (const auto col : columns) {
          if (essential_dofs.find(col) != essential_dofs.end()) {
            return error(
                "ConstrainedNewtonSolver::buildConstraintData: "
                "constrained degrees of freedom cannot be handled by "
                "Dirichlet boundary conditions");
          }
        }
        // primary degrees of freedom: involved columns that are not slaved
        auto primary = mfem::Array<int>{};
        for (const auto col : columns) {
          if (secondary.Find(col) == -1) {
            primary.Append(col);
          }
        }
        // computing the elimination map
        this->eliminators.push_back(std::make_unique<mfem::Eliminator>(
            B, rows, primary, secondary));
        mfem::DenseMatrix elimination_map;
        this->eliminators.back()->ExplicitAssembly(elimination_map);
        auto block = ConstraintBlock{};
        block.constraint_ptr = c.get();
        block.row_offset = row_offset;
        block.first_row = first_row;
        block.last_row = last_row;
        block.secondary_dofs = std::move(secondary);
        block.primary_dofs = std::move(primary);
        block.elimination_map = std::move(elimination_map);
        this->blocks.push_back(std::move(block));
      }
      row_offset += B.Height();
    }
    //
    // assembling the constraint matrix `M` and the right-hand side `d_M` of
    // the constraints enforced by Lagrange multipliers
    const auto R = multiplier_offset;
    if (this->is_parallel_computation && R != 0) {
      return error(
          "ConstrainedNewtonSolver::buildConstraintData: constraints "
          "enforced by Lagrange multipliers are not supported in parallel "
          "computations");
    }
    this->multiplier_constraint_matrix = mfem::SparseMatrix{R, N};
    this->multiplier_rhs.SetSize(R);
    this->multipliers.SetSize(R);
    this->multipliers = 0.0;
    this->work_multiplier_rows.SetSize(R);
    {
      auto row = 0;
      for (const auto& c : constraints) {
        if (c->getStrategy() != Strategy::LagrangeMultipliers) {
          continue;
        }
        const auto& B = c->getConstraintMatrix();
        const auto& d = c->getConstraintRHS();
        for (int r = 0; r != B.Height(); ++r) {
          for (int j = 0; j != B.RowSize(r); ++j) {
            this->multiplier_constraint_matrix.Add(
                row + r, B.GetRowColumns(r)[j], B.GetRowEntries(r)[j]);
          }
          this->multiplier_rhs[row + r] = d[r];
        }
        row += B.Height();
      }
    }
    this->multiplier_constraint_matrix.Finalize();
    if (this->is_parallel_computation) {
      //
      // parallel computations: the projection operator associated with the
      // elimination is used
      auto eliminator_ptrs = mfem::Array<mfem::Eliminator*>{};
      for (const auto& eliminator : this->eliminators) {
        eliminator_ptrs.Append(eliminator.get());
      }
      this->projector = std::make_unique<mfem::EliminationProjection>(
          *this->oper, eliminator_ptrs);
      this->work_primary.SetSize(N);
      this->work_correction.SetSize(N);
    } else {
      //
      // sequential computations: the primary degrees of freedom are all the
      // degrees of freedom that are not slaved
      this->primary_dofs.DeleteAll();
      std::set<size_type> secondary_dofs;
      for (const auto& block : this->blocks) {
        for (const auto s : block.secondary_dofs) {
          secondary_dofs.insert(s);
        }
      }
      for (int i = 0; i != N; ++i) {
        if (secondary_dofs.find(i) == secondary_dofs.end()) {
          this->primary_dofs.Append(i);
        }
      }
      const auto n_primary = this->primary_dofs.Size();
      //
      // building the lifting map `T` such that `u = T u_p` satisfies the
      // constraints
      auto T = std::make_unique<mfem::SparseMatrix>(N, n_primary);
      std::map<size_type, size_type> primary_index;
      for (int i = 0; i != n_primary; ++i) {
        const auto p = this->primary_dofs[i];
        T->Add(p, i, 1.0);
        primary_index[p] = i;
      }
      for (const auto& block : this->blocks) {
        for (int r = 0; r != block.secondary_dofs.Size(); ++r) {
          const auto s = block.secondary_dofs[r];
          for (int j = 0; j != block.primary_dofs.Size(); ++j) {
            const auto p = block.primary_dofs[j];
            const auto ip = primary_index.find(p);
            if (ip == primary_index.end()) {
              return error(
                  "ConstrainedNewtonSolver::buildConstraintData: "
                  "internal error while building the lifting map");
            }
            T->Add(s, ip->second, block.elimination_map(r, j));
          }
        }
      }
      T->Finalize();
      this->lifting_map = std::move(T);
      this->lifting_map_transpose.reset(mfem::Transpose(*this->lifting_map));
      if (R != 0) {
        // the multiplier constraints act on the primary unknowns through
        // `B = M T`
        this->lifted_multiplier_matrix.reset(
            mfem::Mult(this->multiplier_constraint_matrix,
                       *this->lifting_map));
      }
      //
      // checking that `C T = 0` for the constraints enforced by elimination
      for (const auto& c : constraints) {
        if (c->getStrategy() == Strategy::LagrangeMultipliers) {
          continue;
        }
        auto* CT = mfem::Mult(c->getConstraintMatrix(), *this->lifting_map);
        auto max_abs = 0.0;
        for (int r = 0; r != CT->Height(); ++r) {
          for (int j = 0; j != CT->RowSize(r); ++j) {
            max_abs = std::max(max_abs, std::abs(CT->GetRowEntries(r)[j]));
          }
        }
        delete CT;
        if (max_abs > 1.0e-10 * c->getConstraintMatrix().MaxNorm()) {
          return error("ConstrainedNewtonSolver::buildConstraintData: "
                       "internal error: the lifting map does not preserve "
                       "the constraints");
        }
      }
      this->work_primary.SetSize(n_primary);
      this->work_correction.SetSize(n_primary);
    }
    return true;
  }  // end of buildConstraintData

  void ConstrainedNewtonSolver::computeParticularSolution() const noexcept {
    // refreshing the right-hand side of the constraints enforced by Lagrange
    // multipliers, which may have been updated since the last time step
    {
      auto row = 0;
      for (const auto& c : this->problem_ptr->getConstraints()) {
        if (c->getStrategy() != Strategy::LagrangeMultipliers) {
          continue;
        }
        const auto& d = c->getConstraintRHS();
        for (int r = 0; r != d.Size(); ++r) {
          this->multiplier_rhs[row + r] = d[r];
        }
        row += d.Size();
      }
    }
    // computing the particular solution `g` of `C g = d`, block per block:
    // `g_s = B_s^{-1} d`
    this->particular_solution.SetSize(this->Height());
    this->particular_solution = 0.0;
    for (std::size_t k = 0; k != this->blocks.size(); ++k) {
      const auto& block = this->blocks[k];
      const auto& d = block.constraint_ptr->getConstraintRHS();
      const auto n_rows = block.last_row - block.first_row;
      auto subrhs = mfem::Vector(n_rows);
      for (int r = 0; r != n_rows; ++r) {
        subrhs[r] = d[block.first_row + r];
      }
      auto subg = mfem::Vector(n_rows);
      this->eliminators[k]->LagrangeSecondary(subrhs, subg);
      for (int r = 0; r != n_rows; ++r) {
        this->particular_solution[this->eliminators[k]->SecondaryDofs()[r]] =
            subg[r];
      }
    }
    // computing the lifted right-hand side `d = d_M − M g` of the
    // constraints enforced by Lagrange multipliers
    if (this->multiplier_constraint_matrix.Height() != 0) {
      this->multiplier_constraint_matrix.Mult(this->particular_solution,
                                              this->work_multiplier_rows);
      this->lifted_multiplier_rhs.SetSize(
          this->multiplier_constraint_matrix.Height());
      for (int row = 0; row != this->lifted_multiplier_rhs.Size(); ++row) {
        this->lifted_multiplier_rhs[row] =
            this->multiplier_rhs[row] - this->work_multiplier_rows[row];
      }
    }
  }  // end of computeParticularSolution

  void ConstrainedNewtonSolver::project(mfem::Vector& u) const noexcept {
    if (this->is_parallel_computation) {
      // u <- g + P (u - g)
      this->work_correction = u;
      this->work_correction -= this->particular_solution;
      this->projector->Mult(this->work_correction, this->work_primary);
      u = this->particular_solution;
      u += this->work_primary;
    } else {
      // u <- g + T (u - g)_p
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] =
            u[this->primary_dofs[i]] -
            this->particular_solution[this->primary_dofs[i]];
      }
      this->lifting_map->Mult(this->work_primary, u);
      u += this->particular_solution;
    }
  }  // end of project

  void ConstrainedNewtonSolver::Mult(const mfem::Vector& b,
                                     mfem::Vector& x) const {
    // the constraint data must be built again if a constraint has been added
    // since the last call
    const auto n_constraints = this->problem_ptr->getConstraints().size();
    if ((!this->constraint_data_is_built) ||
        (this->number_of_constraints != n_constraints)) {
      auto built = this->buildConstraintData();
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the status of the building phase must be the same on all the
        // processes, else the Newton iterations would not be synchronized
        built = isTrueOnAllProcesses(this->comm, built);
      }
#endif /* MFEM_USE_MPI */
      // this flag must be the same on all the processes
      this->constraint_data_is_built = built;
      this->number_of_constraints = n_constraints;
      if (!built) {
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
      if (this->multiplier_constraint_matrix.Height() == 0) {
        return true;
      }
      this->multiplier_constraint_matrix.Mult(x, this->work_multiplier_rows);
      auto violation = real{};
      auto d_max = real{};
      for (int row = 0; row != this->work_multiplier_rows.Size(); ++row) {
        violation = std::max(
            violation,
            std::abs(this->work_multiplier_rows[row] -
                     this->multiplier_rhs[row]));
        d_max = std::max(d_max, std::abs(this->multiplier_rhs[row]));
      }
      if (violation >
          std::max(this->abs_tol, this->rel_tol * std::max(real{1.0}, d_max))) {
        std::ignore = ctx.registerErrorMessage(
            "ConstrainedNewtonSolver::Mult: the residual of the constraints "
            "enforced by Lagrange multipliers did not converge (violation = " +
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
      // the right-hand side of the constraints may have been updated since
      // the last time step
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
         !is_active_set_stable && outer_iteration < max_active_set_iterations;
         ++outer_iteration) {
      // the right-hand side of the constraints may have been updated since
      // the last time step
      this->computeParticularSolution();
      this->project(x);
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
      if (outer_iteration + 1 == max_active_set_iterations) {
        break;
      }
      auto built = this->buildConstraintData();
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        built = isTrueOnAllProcesses(this->comm, built);
      }
#endif /* MFEM_USE_MPI */
      // this flag must be the same on all the processes
      this->constraint_data_is_built = built;
      if (!built) {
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
    // number of constraint rows, ordered as the constraint rows
    auto n_rows = 0;
    for (const auto& c : this->problem_ptr->getConstraints()) {
      n_rows += c->getConstraintMatrix().Height();
    }
    lambda.SetSize(n_rows);
    lambda = 0.0;
    // at the solution, the residual belongs to the range of `C^T`, i.e.
    // `r = -C^T lambda`, hence, block per block,
    // `lambda_k = -B_s^{-T} r_s`, where `r_s` are the components of the
    // residual associated with the slaved degrees of freedom of the block
    auto residual = mfem::Vector(this->Height());
    this->oper->Mult(this->last_solution, residual);
    for (std::size_t k = 0; k != this->blocks.size(); ++k) {
      const auto& block = this->blocks[k];
      const auto n_rows_k = block.last_row - block.first_row;
      auto subrhs = mfem::Vector(n_rows_k);
      for (int r = 0; r != n_rows_k; ++r) {
        subrhs[r] = residual[this->eliminators[k]->SecondaryDofs()[r]];
      }
      auto sublambda = mfem::Vector(n_rows_k);
      this->eliminators[k]->LagrangeSecondaryTranspose(subrhs, sublambda);
      for (int r = 0; r != n_rows_k; ++r) {
        lambda[block.row_offset + block.first_row + r] = -sublambda[r];
      }
    }
    // the multipliers of the constraints enforced by Lagrange multipliers are
    // the unknowns of the coupled system, they are returned as stored in the
    // solver
    for (const auto& record : this->constraint_records) {
      if (record.strategy != Strategy::LagrangeMultipliers) {
        continue;
      }
      const auto n_rows_k =
          record.constraint_ptr->getConstraintMatrix().Height();
      for (int r = 0; r != n_rows_k; ++r) {
        lambda[record.row_offset + r] =
            this->multipliers[record.multiplier_offset + r];
      }
    }
    return true;
  }  // end of getLagrangeMultipliers

  void ConstrainedNewtonSolver::computeResidual(mfem::Vector& r,
                                                const mfem::Vector& u) const {
    NonLinearSolverBase::computeResidual(r, u);
    // r <- r + M^T (lambda + (M u - d_M)), the augmented multiplier part of
    // the KKT residual: it prevents the residual monitored by the Newton
    // iterations from vanishing at an estimate of the solution which
    // satisfies the equilibrium equations without satisfying the multiplier
    // constraints, see the documentation of the class
    if (this->multiplier_constraint_matrix.Height() != 0) {
      this->multiplier_constraint_matrix.Mult(u, this->work_multiplier_rows);
      for (int row = 0; row != this->multiplier_constraint_matrix.Height();
           ++row) {
        const auto v =
            this->multipliers[row] +
            (this->work_multiplier_rows[row] - this->multiplier_rhs[row]);
        if (v == 0.0) {
          continue;
        }
        for (int j = 0; j !=
                     this->multiplier_constraint_matrix.RowSize(row); ++j) {
          r[this->multiplier_constraint_matrix.GetRowColumns(row)[j]] +=
              v * this->multiplier_constraint_matrix.GetRowEntries(row)[j];
        }
      }
    }
    if (this->is_parallel_computation) {
      // projecting the residual onto the null space of the constraints:
      // r <- P^T r
      this->projector->MultTranspose(r, this->work_primary);
      r = this->work_primary;
    } else {
      // projecting the residual onto the null space of the constraints:
      // r <- T^T r. The entries associated with the slaved degrees of
      // freedom are set to zero, so that the norm of `r` is the norm of the
      // reduced residual.
      this->lifting_map_transpose->Mult(r, this->work_primary);
      r = 0.0;
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        r[this->primary_dofs[i]] = this->work_primary[i];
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
      // reduced_jacobian <- P^T J P
      auto* P_sparse = this->projector->AssembleExact();
      mfem::HypreParMatrix P_hypre(Jh->GetComm(), Jh->GetGlobalNumRows(),
                                   Jh->GetRowStarts(), P_sparse);
      P_hypre.CopyRowStarts();
      P_hypre.CopyColStarts();
      auto* Jred = mfem::RAP(Jh, &P_hypre);
      // the rows associated with the slaved degrees of freedom are zero rows,
      // replaced by identity rows so that the system remains square and
      // nonsingular
      Jred->EliminateZeroRows();
      Jred->CopyRowStarts();
      Jred->CopyColStarts();
      delete P_sparse;
      this->reduced_jacobian_parallel.reset(Jred);
      return *this->reduced_jacobian_parallel;
    }
#endif /* MFEM_USE_MPI */
    auto* Jsp = dynamic_cast<mfem::SparseMatrix*>(&J);
    MFEM_VERIFY(Jsp != nullptr,
                "ConstrainedNewtonSolver::getJacobian: the jacobian of the "
                "problem must be a sparse matrix");
    // reduced_jacobian <- T^T J T
    auto* TtJ = mfem::TransposeMult(*this->lifting_map, *Jsp);
    auto* Jt = mfem::Mult(*TtJ, *this->lifting_map);
    delete TtJ;
    this->reduced_jacobian.reset(Jt);
    return *this->reduced_jacobian;
  }  // end of getJacobian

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
    const auto comm = this->comm;
    const auto rank = getMPIRank(comm);
    const auto size = getMPISize(comm);
    const auto N = this->Height();
    // collecting the coarse rows of the constraints
    std::vector<const mfem::SparseMatrix*> coarse_rows;
    for (const auto& constraint : this->problem_ptr->getConstraints()) {
      if (const auto* row = constraint->getCoarseRow()) {
        coarse_rows.push_back(row);
      }
    }
    if (coarse_rows.empty() || size == 1) {
      this->projector->Mult(z_f, c);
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
    this->projector->Mult(z_f, L_zf);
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
      this->projector->MultTranspose(w, wt);
      mfem::Vector Z(N);
      this->prec->Mult(wt, Z);
      mfem::Vector L(N);
      this->projector->Mult(Z, L);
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
    this->projector->Mult(z_f, c);
  }    // end of ConstrainedNewtonSolver::applyCoarseCorrection
#endif /* MFEM_USE_MPI */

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
    if (this->is_parallel_computation) {
      this->prec->SetOperator(this->getJacobian(u));
      this->prec->Mult(r, this->work_correction);
#ifdef MFEM_USE_MPI
      // enforcing the coarse couplings of the constraints, which tie degrees
      // of freedom spanning several MPI processes, and lifting the corrected
      // solution back to the full space: c = P dy_c
      this->applyCoarseCorrection(this->work_correction, u, c);
#else
      // lifting the correction back to the full space: c = P c_c
      this->projector->Mult(this->work_correction, c);
#endif
    } else {
      // extracting the primary part of the residual
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] = r[this->primary_dofs[i]];
      }
      const auto R = this->multiplier_constraint_matrix.Height();
      if (R == 0) {
        this->prec->SetOperator(this->getJacobian(u));
        this->prec->Mult(this->work_primary, this->work_correction);
        // lifting the correction back to the full space: c = T c_p
        this->lifting_map->Mult(this->work_correction, c);
      } else {
        // solving the coupled KKT system
        // [[T^T J T + B^T B, B^T], [B, 0]] [du_p; dlambda]
        // = [-r_p; d - B u_p], where r_p is the primary part of the
        // augmented residual and B = M T, d = d_M − M g, see the
        // documentation of the class
        auto& J_ref = this->getJacobian(u);
        auto* J_red = dynamic_cast<mfem::SparseMatrix*>(&J_ref);
        MFEM_VERIFY(J_red != nullptr,
                    "ConstrainedNewtonSolver::computeNewtonCorrection: the "
                    "reduced jacobian must be a sparse matrix");
        const auto Np = this->work_primary.Size();
        this->coupled_operator =
            std::make_unique<mfem::SparseMatrix>(Np + R, Np + R);
        // (1, 1) block: T^T J T
        for (int i = 0; i != Np; ++i) {
          for (int j = 0; j != J_red->RowSize(i); ++j) {
            this->coupled_operator->Add(
                i, J_red->GetRowColumns(i)[j], J_red->GetRowEntries(i)[j]);
          }
        }
        // (1, 1) block: += B^T B, (1, 2) block: B^T and (2, 1) block: B
        for (int row = 0; row != R; ++row) {
          const auto row_size =
              this->lifted_multiplier_matrix->RowSize(row);
          for (int j = 0; j != row_size; ++j) {
            const auto col =
                this->lifted_multiplier_matrix->GetRowColumns(row)[j];
            const auto v =
                this->lifted_multiplier_matrix->GetRowEntries(row)[j];
            this->coupled_operator->Add(Np + row, col, v);
            this->coupled_operator->Add(col, Np + row, v);
            for (int k = 0; k != row_size; ++k) {
              this->coupled_operator->Add(
                  col,
                  this->lifted_multiplier_matrix->GetRowColumns(row)[k],
                  v * this->lifted_multiplier_matrix->GetRowEntries(row)[k]);
            }
          }
        }
        this->coupled_operator->Finalize();
        // right-hand side
        this->coupled_rhs.SetSize(Np + R);
        for (int i = 0; i != Np; ++i) {
          this->coupled_rhs[i] = -this->work_primary[i];
        }
        // B u_p = M (u - g), hence the right-hand side of the multiplier
        // rows is d - B u_p
        for (int i = 0; i != Np; ++i) {
          this->work_correction[i] = u[this->primary_dofs[i]];
        }
        this->lifted_multiplier_matrix->Mult(this->work_correction,
                                             this->work_multiplier_rows);
        for (int row = 0; row != R; ++row) {
          this->coupled_rhs[Np + row] =
              this->lifted_multiplier_rhs[row] -
              this->work_multiplier_rows[row];
        }
        this->prec->SetOperator(*this->coupled_operator);
        this->coupled_solution.SetSize(Np + R);
        this->prec->Mult(this->coupled_rhs, this->coupled_solution);
        // updating the Lagrange multipliers and extracting the correction:
        // the caller computes x <- x − c, hence c = −T du_p
        for (int row = 0; row != R; ++row) {
          this->multipliers[row] += this->coupled_solution[Np + row];
        }
        for (int i = 0; i != Np; ++i) {
          this->work_correction[i] = -this->coupled_solution[i];
        }
        this->lifting_map->Mult(this->work_correction, c);
      }
    }
    clearHypreErrors();
    if (this->discardLinearSolverFailure) {
      return true;
    }
    return hasConverged(*(this->prec));
  }  // end of computeNewtonCorrection

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
