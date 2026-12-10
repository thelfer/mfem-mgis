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
#include "MFEMMGIS/AbstractConstraint.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

  namespace {

    //! \brief a block of constraints that can be eliminated independently
    struct ConstraintBlock {
      //! \brief slaved (secondary) degrees of freedom, one per constraint row
      mfem::Array<int> secondary_dofs;
      //! \brief primary degrees of freedom involved in the block
      mfem::Array<int> primary_dofs;
      //! \brief elimination map `-B_s^{-1} B_p`
      mfem::DenseMatrix elimination_map;
    };  // end of struct ConstraintBlock

  }  // end of anonymous namespace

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
        return error("ConstrainedNewtonSolver::buildConstraintData: the size "
                     "of the constraint right-hand side does not match the "
                     "number of constraint rows");
      }
      for (int i = 0; i != d.Size(); ++i) {
        if (std::abs(d(i)) > 0.0) {
          return error("ConstrainedNewtonSolver::buildConstraintData: "
                       "non-zero constraint right-hand sides are not "
                       "supported for the moment");
        }
      }
    }
    //
    // essential degrees of freedom, which must not be involved in the
    // constraints
    const auto ess_dofs = this->problem_ptr->getEssentialDegreesOfFreedom();
    const std::set<size_type> essential_dofs{ess_dofs.begin(),
                                             ess_dofs.end()};
    //
    // splitting the constraints into independent blocks
    auto blocks = std::vector<ConstraintBlock>{};
    // each degree of freedom must belong to a single block, as required by
    // the elimination strategy, see the documentation of
    // mfem::EliminationProjection
    std::map<size_type, size_type> block_of_dof;
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      if (B.Height() == 0) {
        // the process owns no constrained degree of freedom
        continue;
      }
      const auto& row_starts = c->getRowStarts();
      if (row_starts.Size() < 2 || row_starts[0] != 0 ||
          row_starts[row_starts.Size() - 1] != B.Height()) {
        return error("ConstrainedNewtonSolver::buildConstraintData: invalid "
                     "row starts");
      }
      for (int k = 0; k + 1 != row_starts.Size(); ++k) {
        const int first_row = row_starts[k];
        const int last_row = row_starts[k + 1];
        if (last_row <= first_row) {
          continue;
        }
        // slaved degrees of freedom: the first nonzero of each row that has
        // not been slaved by a previous row of the same block, as done by
        // MFEM's EliminationSolver
        auto secondary = mfem::Array<int>{};
        std::set<size_type> secondary_block;
        for (int r = first_row; r != last_row; ++r) {
          int found = -1;
          for (int j = 0; j != B.RowSize(r); ++j) {
            const int col = B.GetRowColumns(r)[j];
            if (std::abs(B.GetRowEntries(r)[j]) > 1.0e-12 &&
                secondary_block.find(col) == secondary_block.end()) {
              found = col;
              break;
            }
          }
          if (found < 0) {
            return error("ConstrainedNewtonSolver::buildConstraintData: "
                         "degenerate constraint row");
          }
          secondary_block.insert(found);
          secondary.Append(found);
        }
        // columns involved in the block
        std::set<size_type> columns;
        for (int r = first_row; r != last_row; ++r) {
          for (int j = 0; j != B.RowSize(r); ++j) {
            columns.insert(B.GetRowColumns(r)[j]);
          }
        }
        // checking that the degrees of freedom of the block belong to no
        // other block
        for (const auto col : columns) {
          const auto ob = block_of_dof.find(col);
          if (ob != block_of_dof.end()) {
            return error("ConstrainedNewtonSolver::buildConstraintData: "
                         "blocks of constraints must not share degrees of "
                         "freedom");
          }
          block_of_dof[col] = blocks.size();
        }
        // checking that constrained degrees of freedom are not handled by
        // Dirichlet boundary conditions
        for (const auto col : columns) {
          if (essential_dofs.find(col) != essential_dofs.end()) {
            return error("ConstrainedNewtonSolver::buildConstraintData: "
                         "constrained degrees of freedom cannot be handled by "
                         "Dirichlet boundary conditions");
          }
        }
        // primary degrees of freedom: involved columns that are not slaved
        auto primary = mfem::Array<int>{};
        for (const auto col : columns) {
          if (secondary_block.find(col) == secondary_block.end()) {
            primary.Append(col);
          }
        }
        // computing the elimination map
        auto rows = mfem::Array<int>{};
        for (int r = first_row; r != last_row; ++r) {
          rows.Append(r);
        }
        this->eliminators.push_back(std::make_unique<mfem::Eliminator>(
            B, rows, primary, secondary));
        mfem::DenseMatrix elimination_map;
        this->eliminators.back()->ExplicitAssembly(elimination_map);
        auto block = ConstraintBlock{};
        block.secondary_dofs = std::move(secondary);
        block.primary_dofs = std::move(primary);
        block.elimination_map = std::move(elimination_map);
        blocks.push_back(std::move(block));
      }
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
      for (const auto& block : blocks) {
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
      for (const auto& block : blocks) {
        for (int r = 0; r != block.secondary_dofs.Size(); ++r) {
          const auto s = block.secondary_dofs[r];
          for (int j = 0; j != block.primary_dofs.Size(); ++j) {
            const auto p = block.primary_dofs[j];
            const auto ip = primary_index.find(p);
            if (ip == primary_index.end()) {
              return error("ConstrainedNewtonSolver::buildConstraintData: "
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
        if (max_abs > 1.0e-10) {
          return error("ConstrainedNewtonSolver::buildConstraintData: "
                       "internal error: the lifting map does not preserve "
                       "the constraints");
        }
      }
      this->work_primary.SetSize(n_primary);
      this->work_correction.SetSize(n_primary);
    }
    this->constraint_data_is_built = true;
    return true;
  }  // end of buildConstraintData

  void ConstrainedNewtonSolver::project(mfem::Vector& u) const noexcept {
    if (this->is_parallel_computation) {
      // u <- P u
      this->projector->Mult(u, this->work_correction);
      u = this->work_correction;
    } else {
      // u <- T u_p
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] = u[this->primary_dofs[i]];
      }
      this->lifting_map->Mult(this->work_primary, u);
    }
  }  // end of project

  void ConstrainedNewtonSolver::Mult(const mfem::Vector& b,
                                     mfem::Vector& x) const {
    if (!this->constraint_data_is_built) {
      auto built = this->buildConstraintData();
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the status of the building phase must be the same on all the
        // processes, else the Newton iterations would not be synchronized
        built = isTrueOnAllProcesses(this->comm, built);
      }
#endif /* MFEM_USE_MPI */
      if (!built) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    this->project(x);
    NewtonSolver::Mult(b, x);
  }  // end of Mult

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
      mfem::Vector& c, const mfem::Vector& r, const mfem::Vector& u)
      const noexcept {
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
      // lifting the correction back to the full space: c = P c_c
      this->projector->Mult(this->work_correction, c);
    } else {
      // extracting the primary part of the residual
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] = r[this->primary_dofs[i]];
      }
      this->prec->SetOperator(this->getJacobian(u));
      this->prec->Mult(this->work_primary, this->work_correction);
      // lifting the correction back to the full space: c = T c_p
      this->lifting_map->Mult(this->work_correction, c);
    }
    clearHypreErrors();
    if (this->discardLinearSolverFailure) {
      return true;
    }
    return hasConverged(*(this->prec));
  }  // end of computeNewtonCorrection

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
