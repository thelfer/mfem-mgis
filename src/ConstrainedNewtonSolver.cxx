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

#ifdef MFEM_USE_MPI

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : NewtonSolver(p),
        problem_ptr(&p),
        is_parallel_computation(true) {}  // end of ConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : NewtonSolver(p),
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
    // checking the constraint matrices and right-hand sides
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      if (B.Height() == 0) {
        // in parallel computations, a process may own no constrained degree
        // of freedom, hence an empty constraint matrix is valid
        if (!this->is_parallel_computation) {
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
    this->blocks.clear();
    this->eliminators.clear();
    // each degree of freedom must belong to a single block, as required by
    // the elimination strategy, see the documentation of
    // mfem::EliminationProjection
    std::map<size_type, size_type> block_of_dof;
    auto row_offset = 0;
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      if (B.Height() == 0) {
        // the process owns no constrained degree of freedom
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
          return error(
              "ConstrainedNewtonSolver::buildConstraintData: the "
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
        this->eliminators.push_back(
            std::make_unique<mfem::Eliminator>(B, rows, primary, secondary));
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
      //
      // checking that `C T = 0`
      for (const auto& c : constraints) {
        auto* CT = mfem::Mult(c->getConstraintMatrix(), *this->lifting_map);
        auto max_abs = 0.0;
        for (int r = 0; r != CT->Height(); ++r) {
          for (int j = 0; j != CT->RowSize(r); ++j) {
            max_abs = std::max(max_abs, std::abs(CT->GetRowEntries(r)[j]));
          }
        }
        delete CT;
        if (max_abs > 1.0e-10 * c->getConstraintMatrix().MaxNorm()) {
          return error(
              "ConstrainedNewtonSolver::buildConstraintData: "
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
    // the right-hand side of the constraints may have been updated since the
    // last time step
    this->computeParticularSolution();
    this->project(x);
    NewtonSolver::Mult(b, x);
    this->last_solution = x;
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
    return true;
  }  // end of getLagrangeMultipliers

  void ConstrainedNewtonSolver::computeResidual(mfem::Vector& r,
                                                const mfem::Vector& u) const {
    NonLinearSolverBase::computeResidual(r, u);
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
    // the reduced system is solved with the linear solver provided for the
    // elimination of the constraints when it is set, else with the main
    // linear solver: reusing the main linear solver is sound when it is a
    // direct solver, see the validation performed by the problem setup
    mfem::Solver* const elim_solver =
        this->problem_ptr->getEliminationLinearSolver();
    mfem::Solver& reduced_solver =
        (elim_solver != nullptr) ? *elim_solver : *this->prec;
    if (this->is_parallel_computation) {
      reduced_solver.SetOperator(this->getJacobian(u));
      reduced_solver.Mult(r, this->work_correction);
      // lifting the correction back to the full space: c = P c_c
      this->projector->Mult(this->work_correction, c);
    } else {
      // extracting the primary part of the residual
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] = r[this->primary_dofs[i]];
      }
      reduced_solver.SetOperator(this->getJacobian(u));
      reduced_solver.Mult(this->work_primary, this->work_correction);
      // lifting the correction back to the full space: c = T c_p
      this->lifting_map->Mult(this->work_correction, c);
    }
    clearHypreErrors();
    if (this->discardLinearSolverFailure) {
      return true;
    }
    return hasConverged(reduced_solver);
  }  // end of computeNewtonCorrection

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
