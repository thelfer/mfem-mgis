/*!
 * \file   src/ConstrainedNewtonSolver.cxx
 * \brief  This file implements the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <cmath>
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
#include <TFEL/Math/General/IEEE754.hxx>
#include "MGIS/Raise.hxx"
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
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
        is_parallel_computation(true) {}  // end of ConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : NewtonSolverBase(p),
        problem_ptr(&p),
        is_parallel_computation(false) {}  // end of ConstrainedNewtonSolver

  std::vector<std::string>
  ConstrainedNewtonSolver::getSpecificParametersList() noexcept {
    return {"MaximumActiveSetIterations"};
  }  // end of getSpecificParametersList

  bool ConstrainedNewtonSolver::setSolverParameters(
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
    auto osubparams = extract(ctx, params, getSpecificParametersList());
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
        ctx, remove(params, getSpecificParametersList()));
  }  // end of ConstrainedNewtonSolver::setSolverParameters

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
    this->multiplier_row_stiffnesses.SetSize(0);
    //
    // checking the constraint matrices and right-hand sides
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      if (this->is_parallel_computation &&
          c->getStrategy() == Strategy::LagrangeMultipliers) {
        // checked whatever the number of rows, so that the error does not
        // depend on the active set of the unilateral constraints
        return error(
            "ConstrainedNewtonSolver::buildConstraintData: constraints "
            "enforced by Lagrange multipliers are not supported in parallel "
            "computations");
      }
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
    // number of blocks in which the degrees of freedom are involved. A slaved
    // degree of freedom must belong to a single block. Only the constraints
    // enforced by elimination build blocks which slave degrees of freedom;
    // the constraints enforced by Lagrange multipliers do not take part in
    // this count
    std::map<size_type, size_type> number_of_blocks;
    for (const auto& c : constraints) {
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        continue;
      }
      const auto& B = c->getConstraintMatrix();
      const auto& row_starts = c->getRowStarts();
      if (B.Height() == 0) {
        // the process may still be tied to the other ones by the coarse row
        if (const auto* const row = c->getCoarseRow(); row != nullptr) {
          for (int j = 0; j != row->RowSize(0); ++j) {
            const auto col = row->GetRowColumns(0)[j];
            if (essential_dofs.find(col) != essential_dofs.end()) {
              return error(
                  "ConstrainedNewtonSolver::buildConstraintData: "
                  "constrained degrees of freedom cannot be handled by "
                  "Dirichlet boundary conditions");
            }
            ++(number_of_blocks[col]);
          }
        }
        continue;
      }
      if (row_starts.Size() < 2 || row_starts[0] != 0 ||
          row_starts[row_starts.Size() - 1] != B.Height()) {
        return error(
            "ConstrainedNewtonSolver::buildConstraintData: invalid "
            "row starts");
      }
      for (int k = 0; k + 1 != row_starts.Size(); ++k) {
        std::set<size_type> columns;
        for (int r = row_starts[k]; r < row_starts[k + 1]; ++r) {
          for (int j = 0; j != B.RowSize(r); ++j) {
            columns.insert(B.GetRowColumns(r)[j]);
          }
        }
        for (const auto col : columns) {
          ++(number_of_blocks[col]);
        }
      }
    }
    auto row_offset = 0;
    auto multiplier_offset = 0;
    this->constraint_records.reserve(constraints.size());
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      this->constraint_records.push_back(ConstraintRecord{
          c.get(), c->getStrategy(), row_offset, -1, B.Height()});
      if (B.Height() == 0) {
        // the process owns no constrained degree of freedom or the active set
        // of a unilateral constraint is empty
        continue;
      }
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        // the exposed rows of a constraint enforced by Lagrange multipliers
        // form the rows of `multiplier_constraint_matrix`
        this->constraint_records.back().multiplier_offset = multiplier_offset;
        // the entries of the rows may be proportional to the area of the faces
        const auto minimal_entry = 1.0e-12 * B.MaxNorm();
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
            has_nonzero |= std::abs(B.GetRowEntries(r)[j]) > minimal_entry;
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
        // slaved degrees of freedom, selected among the degrees of freedom
        // which belong to no other block
        auto block_dofs = mfem::Array<int>{};
        for (const auto col : columns) {
          if (number_of_blocks[col] == 1) {
            block_dofs.Append(col);
          }
        }
        auto secondary = selectSecondaryDegreesOfFreedom(B, rows, block_dofs);
        if (secondary.Size() != rows.Size()) {
          return error(
              "ConstrainedNewtonSolver::buildConstraintData: the "
              "constraints of a block are not independent, or share their "
              "degrees of freedom with another block");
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
    //
    // assembling the constraint matrix `M` and the right-hand side `d_M` of
    // the constraints enforced by Lagrange multipliers
    const auto R = multiplier_offset;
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
    this->multiplier_row_norms.SetSize(R);
    for (int row = 0; row != R; ++row) {
      auto n = real{};
      for (int j = 0; j != this->multiplier_constraint_matrix.RowSize(row);
           ++j) {
        const auto v = this->multiplier_constraint_matrix.GetRowEntries(row)[j];
        n += v * v;
      }
      this->multiplier_row_norms[row] = std::sqrt(n);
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
      if (R != 0) {
        // the multiplier constraints act on the primary unknowns through
        // `B = M T`
        this->lifted_multiplier_matrix.reset(
            mfem::Mult(this->multiplier_constraint_matrix,
                       *this->lifting_map));
        // the coupled system is singular if a constraint only acts on the
        // degrees of freedom slaved by the constraints enforced by elimination
        for (int row = 0; row != R; ++row) {
          auto n = real{};
          for (int j = 0; j != this->lifted_multiplier_matrix->RowSize(row);
               ++j) {
            n = std::max(
                n, std::abs(
                       this->lifted_multiplier_matrix->GetRowEntries(row)[j]));
          }
          if (n < 1.0e-10 * this->multiplier_row_norms[row]) {
            return error(
                "ConstrainedNewtonSolver::buildConstraintData: a constraint "
                "enforced by Lagrange multipliers is not independent of the "
                "constraints enforced by elimination");
          }
        }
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

  bool ConstrainedNewtonSolver::isConstraintDataUpToDate() const noexcept {
    const auto& constraints = this->problem_ptr->getConstraints();
    const auto up_to_date =
        this->constraint_data_is_built &&
        std::equal(this->constraint_records.begin(),
                   this->constraint_records.end(), constraints.begin(),
                   constraints.end(), [](const auto& record, const auto& c) {
                     return (record.constraint_ptr == c.get()) &&
                            (record.strategy == c->getStrategy()) &&
                            (record.number_of_rows ==
                             c->getConstraintMatrix().Height());
                   });
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the rows of a constraint may only change on some processes
      return !isTrueOnAnyProcess(this->comm, !up_to_date);
    }
#endif /* MFEM_USE_MPI */
    return up_to_date;
  }  // end of isConstraintDataUpToDate

  void ConstrainedNewtonSolver::computeMultiplierRowStiffnesses(
      const mfem::Vector& u) const {
    const auto& M = this->multiplier_constraint_matrix;
    if (this->multiplier_row_stiffnesses.Size() == M.Height()) {
      return;
    }
    if (this->jacobian_diagonal.Size() == 0) {
      const auto* const J = dynamic_cast<const mfem::SparseMatrix*>(
          &(this->oper->GetGradient(u)));
      MFEM_VERIFY(J != nullptr,
                  "ConstrainedNewtonSolver::computeMultiplierRowStiffnesses: "
                  "the jacobian of the problem must be a sparse matrix");
      J->GetDiag(this->jacobian_diagonal);
    }
    this->multiplier_row_stiffnesses.SetSize(M.Height());
    for (int row = 0; row != M.Height(); ++row) {
      auto k = real{};
      for (int j = 0; j != M.RowSize(row); ++j) {
        k = std::max(
            k, std::abs(this->jacobian_diagonal[M.GetRowColumns(row)[j]]));
      }
      this->multiplier_row_stiffnesses[row] = k > 0 ? k : real{1};
    }
  }  // end of computeMultiplierRowStiffnesses

  real ConstrainedNewtonSolver::getMultiplierRowWeight(
      const int row) const noexcept {
    const auto n = this->multiplier_row_norms[row];
    return this->multiplier_row_stiffnesses[row] / (n * n);
  }  // end of getMultiplierRowWeight

#ifdef MFEM_USE_MPI
  bool ConstrainedNewtonSolver::buildProlongation() const noexcept {
    const auto N = this->Height();
    const auto rank = getMPIRank(this->comm);
    const auto size = getMPISize(this->comm);
    const auto fed = this->problem_ptr->getFiniteElementDiscretization();
    const auto& fespace = fed.getFiniteElementSpace<true>();
    const auto offset = fespace.GetMyTDofOffset();
    // expressions of the degrees of freedom slaved by the coarse couplings
    auto slaved = std::map<int, std::map<HYPRE_BigInt, real>>{};
    // degrees of freedom involved in the coarse couplings
    auto coupled = std::set<int>{};
    auto success = true;
    this->coarse_couplings.clear();
    for (const auto& constraint : this->problem_ptr->getConstraints()) {
      const auto* const row = constraint->getCoarseRow();
      if (row == nullptr) {
        continue;
      }
      // the quantity `b u` must take the same value on all the processes. The
      // reference process is the first one which has constrained degrees of
      // freedom. Once the local constraints are eliminated, `b u` is equal to
      // `a u`, where `a` only involves primary degrees of freedom
      const auto is_concerned = row->RowSize(0) != 0;
      const auto candidate = is_concerned ? rank : size;
      auto root = int{};
      MPI_Allreduce(&candidate, &root, 1, MPI_INT, MPI_MIN, this->comm);
      if (root == size) {
        continue;
      }
      auto b = mfem::Vector(N);
      auto a = mfem::Vector(N);
      b = 0.;
      for (int j = 0; j != row->RowSize(0); ++j) {
        b[row->GetRowColumns(0)[j]] = row->GetRowEntries(0)[j];
      }
      this->projector->MultTranspose(b, a);
      for (int i = 0; i != N; ++i) {
        if ((tfel::math::ieee754::fpclassify(a[i]) != FP_ZERO) &&
            (!coupled.insert(i).second)) {
          success = false;
        }
      }
      // expression of `b u` on the reference process
      auto dofs = std::vector<HYPRE_BigInt>{};
      auto values = std::vector<real>{};
      if (rank == root) {
        for (int i = 0; i != N; ++i) {
          if (tfel::math::ieee754::fpclassify(a[i]) != FP_ZERO) {
            dofs.push_back(offset + i);
            values.push_back(a[i]);
          }
        }
      }
      auto n = static_cast<int>(dofs.size());
      MPI_Bcast(&n, 1, MPI_INT, root, this->comm);
      dofs.resize(n);
      values.resize(n);
      MPI_Bcast(dofs.data(), n, HYPRE_MPI_BIG_INT, root, this->comm);
      MPI_Bcast(values.data(), n, mfem::MPITypeMap<real>::mpi_type, root,
                this->comm);
      auto coupling = CoarseCoupling{.row = row, .root = root};
      if ((is_concerned) && (rank != root)) {
        // slaving the degree of freedom associated with the largest entry
        int s = 0;
        for (int i = 1; i != N; ++i) {
          if (std::abs(a[i]) > std::abs(a[s])) {
            s = i;
          }
        }
        auto& expression = slaved[s];
        for (int i = 0; i != N; ++i) {
          if ((i != s) && (tfel::math::ieee754::fpclassify(a[i]) != FP_ZERO)) {
            expression[offset + i] -= a[i] / a[s];
          }
        }
        for (int i = 0; i != n; ++i) {
          expression[dofs[i]] += values[i] / a[s];
        }
        coupling.slaved_dof = s;
        coupling.slaved_entry = a[s];
      }
      this->coarse_couplings.push_back(coupling);
    }
    if (!isTrueOnAllProcesses(this->comm, success)) {
      const auto msg =
          "ConstrainedNewtonSolver::buildProlongation: the constraints which "
          "tie several processes must not share degrees of freedom";
      if (this->ctx_ptr != nullptr) {
        std::ignore = this->ctx_ptr->registerErrorMessage(msg);
      }
      return false;
    }
    // `P` is the local elimination, in which the degrees of freedom slaved by
    // the coarse couplings are replaced by their expressions
    const auto P_local =
        std::unique_ptr<mfem::SparseMatrix>{this->projector->AssembleExact()};
    auto row_offsets = std::vector<int>{0};
    auto columns = std::vector<HYPRE_BigInt>{};
    auto entries = std::vector<real>{};
    for (int i = 0; i != N; ++i) {
      auto row = std::map<HYPRE_BigInt, real>{};
      for (int j = 0; j != P_local->RowSize(i); ++j) {
        const auto column = P_local->GetRowColumns(i)[j];
        const auto v = P_local->GetRowEntries(i)[j];
        const auto p = slaved.find(column);
        if (p == slaved.end()) {
          row[offset + column] += v;
        } else {
          for (const auto& [dof, w] : p->second) {
            row[dof] += v * w;
          }
        }
      }
      for (const auto& [dof, v] : row) {
        columns.push_back(dof);
        entries.push_back(v);
      }
      row_offsets.push_back(static_cast<int>(columns.size()));
    }
    this->prolongation = std::make_unique<mfem::HypreParMatrix>(
        this->comm, N, fespace.GlobalTrueVSize(), fespace.GlobalTrueVSize(),
        row_offsets.data(), columns.data(), entries.data(),
        fespace.GetTrueDofOffsets(), fespace.GetTrueDofOffsets());
    return true;
  }  // end of buildProlongation
#endif /* MFEM_USE_MPI */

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
#ifdef MFEM_USE_MPI
      // u <- g + P (u - g)
      this->work_correction = u;
      this->work_correction -= this->particular_solution;
      this->prolongation->Mult(this->work_correction, this->work_primary);
      u = this->particular_solution;
      u += this->work_primary;
#endif /* MFEM_USE_MPI */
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

  ConstrainedNewtonSolver::MultiplierMap
  ConstrainedNewtonSolver::getMultipliersOfRows() const {
    const auto& M = this->multiplier_constraint_matrix;
    auto values = MultiplierMap{};
    for (const auto& record : this->constraint_records) {
      if (record.strategy != Strategy::LagrangeMultipliers) {
        continue;
      }
      for (int r = 0; r != record.number_of_rows; ++r) {
        const auto row = record.multiplier_offset + r;
        const auto* const columns = M.GetRowColumns(row);
        values.emplace(
            std::pair{record.constraint_ptr,
                      std::vector<int>(columns, columns + M.RowSize(row))},
            this->multipliers[row]);
      }
    }
    return values;
  }  // end of getMultipliersOfRows

  void ConstrainedNewtonSolver::setMultipliersOfRows(
      MultiplierMap values) const {
    const auto& M = this->multiplier_constraint_matrix;
    this->multipliers = 0.0;
    for (const auto& record : this->constraint_records) {
      if (record.strategy != Strategy::LagrangeMultipliers) {
        continue;
      }
      for (int r = 0; r != record.number_of_rows; ++r) {
        const auto row = record.multiplier_offset + r;
        const auto* const columns = M.GetRowColumns(row);
        // the rows which act on the same degrees of freedom are stored in the
        // order of their insertion
        const auto p = values.lower_bound(
            std::pair{record.constraint_ptr,
                      std::vector<int>(columns, columns + M.RowSize(row))});
        if ((p == values.end()) || (p->first.first != record.constraint_ptr) ||
            (!std::equal(p->first.second.begin(), p->first.second.end(),
                         columns, columns + M.RowSize(row)))) {
          continue;
        }
        this->multipliers[row] = p->second;
        values.erase(p);
      }
    }
  }  // end of setMultipliersOfRows

  bool ConstrainedNewtonSolver::updateConstraintData() const noexcept {
    auto built = this->buildConstraintData();
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the status of the building phase must be the same on all the
      // processes, else the Newton iterations would not be synchronized
      built = isTrueOnAllProcesses(this->comm, built);
      if (built) {
        // the active set changes the elimination matrix
        built = this->buildProlongation();
      }
    }
#endif /* MFEM_USE_MPI */
    this->constraint_data_is_built = built;
    return built;
  }  // end of updateConstraintData

  void ConstrainedNewtonSolver::Mult(const mfem::Vector& b,
                                     mfem::Vector& x) const {
    // the constraint data must be built again if a constraint has been added
    // or its enforcement strategy has been changed since the last call
    if (!this->isConstraintDataUpToDate()) {
      const auto built = this->updateConstraintData();
      if (!built) {
        this->converged = false;
        this->final_iter = 0;
        this->final_norm = std::numeric_limits<real>::max();
        return;
      }
    }
    // starting from the multipliers of the last converged resolution, as the
    // last resolution may have failed
    this->setMultipliersOfRows(this->last_multipliers);
    // the stiffness may have changed since the last resolution
    this->jacobian_diagonal.SetSize(0);
    this->multiplier_row_stiffnesses.SetSize(0);
    // the error messages require an execution context; `Mult` may be called
    // without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    // the residual of the constraints enforced by Lagrange multipliers must be
    // small enough. It is converted to a force, so that it can be compared to
    // the tolerances of the solver
    auto are_multiplier_constraints_satisfied = [&]() noexcept -> bool {
      if (this->multiplier_constraint_matrix.Height() == 0) {
        return true;
      }
      // relative precision on the displacements below which a violation is
      // considered as a round-off error
      constexpr auto eps = real{1e-10};
      const auto tolerance =
          std::max(this->abs_tol, this->rel_tol * this->GetInitialNorm());
      const auto u_max = x.Normlinf();
      this->multiplier_constraint_matrix.Mult(x, this->work_multiplier_rows);
      for (int row = 0; row != this->work_multiplier_rows.Size(); ++row) {
        const auto k = this->multiplier_row_stiffnesses[row];
        const auto n = this->multiplier_row_norms[row];
        const auto d = this->multiplier_rhs[row];
        const auto violation =
            std::abs(this->work_multiplier_rows[row] - d) / n;
        const auto round_off = eps * (u_max + std::abs(d) / n);
        if (k * violation > std::max(tolerance, k * round_off)) {
          return false;
        }
      }
      return true;
    };
    // the convergence criteria only check the augmented residual. The solution
    // is corrected again as long as the constraints enforced by Lagrange
    // multipliers are not satisfied, e.g. because of an iterative linear
    // solver. If `x` is accepted at once after a change of the constraint data,
    // it must also be corrected, as `project` does for the constraints enforced
    // by elimination, else the gap of a contact would never settle
    auto solve = [&](const bool has_constraint_data_changed) -> bool {
      NewtonSolverBase::Mult(b, x);
      auto correct = has_constraint_data_changed && (this->final_iter == 0) &&
                     (this->multiplier_constraint_matrix.Height() != 0);
      for (auto i = size_type{};
           this->converged &&
           (correct || !are_multiplier_constraints_satisfied());
           ++i) {
        auto r = mfem::Vector(this->Height());
        auto c = mfem::Vector(this->Height());
        this->computeResidual(r, x);
        if ((i == this->max_iter) || !this->computeNewtonCorrection(c, r, x)) {
          std::ignore = ctx.registerErrorMessage(
              "ConstrainedNewtonSolver::Mult: the residual of the constraints "
              "enforced by Lagrange multipliers did not converge");
          this->converged = false;
          this->final_iter = 0;
          this->final_norm = std::numeric_limits<real>::max();
          break;
        }
        x -= c;
        NewtonSolverBase::Mult(b, x);
        correct = false;
      }
      this->last_solution = x;
      return this->converged;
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
      if (solve(false)) {
        this->last_multipliers = this->getMultipliersOfRows();
      }
      return;
    }
    auto is_active_set_stable = false;
    for (auto outer_iteration = 0;
         !is_active_set_stable &&
         outer_iteration < this->max_active_set_iterations;
         ++outer_iteration) {
      // the right-hand side of the constraints may have been updated since
      // the last time step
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
      if (!solve(outer_iteration != 0)) {
        // the non linear solve failed; the failure is propagated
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
      auto failed = false;
      auto row_offset = 0;
      for (const auto& c : constraints) {
        const auto n_rows = c->getConstraintMatrix().Height();
        if (c->isUnilateral()) {
          const auto row_multipliers =
              mfem::Vector(lambda.GetData() + row_offset, n_rows);
          changed |= c->releaseTensileRows(ctx, row_multipliers, tolerance);
          const auto updated = c->updateActiveSet(ctx, x);
          failed |= isInvalid(updated);
          changed |= updated.value_or(false);
        }
        row_offset += n_rows;
      }
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the stability of the active-set iteration must be the same on all
        // the processes, else the non linear solves would not be synchronized
        changed = isTrueOnAnyProcess(this->comm, changed);
        failed = isTrueOnAnyProcess(this->comm, failed);
      }
#endif /* MFEM_USE_MPI */
      if (!(changed || failed)) {
        is_active_set_stable = true;
        this->last_multipliers = this->getMultipliersOfRows();
        break;
      }
      // the constraint data are rebuilt even on the last iteration or if an
      // update failed, so that a retry of the resolution starts from data
      // consistent with the last active sets. The multipliers of the rows which
      // are still active are kept: else, their forces would raise the reference
      // norm, and the precision of an iterative linear solver would be limited
      auto values = this->getMultipliersOfRows();
      const auto updated = this->updateConstraintData();
      if (updated) {
        this->setMultipliersOfRows(std::move(values));
      }
      if ((!updated) || failed) {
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
    if (!this->isConstraintDataUpToDate()) {
      return ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::getLagrangeMultipliers: the constraint "
          "data has not been built yet or the constraints have been changed "
          "since the last resolution, please call `Mult` first");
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
    // adding the forces of the constraints enforced by Lagrange multipliers,
    // which may act on the slaved degrees of freedom of the blocks
    if (this->multiplier_constraint_matrix.Height() != 0) {
      this->multiplier_constraint_matrix.AddMultTranspose(this->multipliers,
                                                          residual);
    }
#ifdef MFEM_USE_MPI
    if (!this->coarse_couplings.empty()) {
      // removing the forces associated with the coarse couplings, so that the
      // residual only contains the forces of the local constraints
      auto reduced = mfem::Vector(this->Height());
      this->projector->MultTranspose(residual, reduced);
      for (const auto& coupling : this->coarse_couplings) {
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

  bool ConstrainedNewtonSolver::areMultiPointConstraintsEnforced()
      const noexcept {
    return true;
  }  // end of areMultiPointConstraintsEnforced

  void ConstrainedNewtonSolver::computeResidual(mfem::Vector& r,
                                                const mfem::Vector& u) const {
    NonLinearSolverBase::computeResidual(r, u);
    // r <- r + M^T (lambda + W (M u - d_M)), the augmented multiplier part of
    // the KKT residual: it prevents the residual monitored by the Newton
    // iterations from vanishing at an estimate of the solution which
    // satisfies the equilibrium equations without satisfying the multiplier
    // constraints, see the documentation of the class
    if (this->multiplier_constraint_matrix.Height() != 0) {
      this->computeMultiplierRowStiffnesses(u);
      this->multiplier_constraint_matrix.Mult(u, this->work_multiplier_rows);
      for (int row = 0; row != this->multiplier_constraint_matrix.Height();
           ++row) {
        const auto v =
            this->multipliers[row] +
            this->getMultiplierRowWeight(row) *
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
#ifdef MFEM_USE_MPI
      // projecting the residual onto the null space of the constraints:
      // r <- P^T r
      this->prolongation->MultTranspose(r, this->work_primary);
      r = this->work_primary;
#endif /* MFEM_USE_MPI */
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
      auto* Jred = mfem::RAP(Jh, this->prolongation.get());
      // the rows associated with the slaved degrees of freedom are zero rows,
      // replaced by identity rows so that the system remains square and
      // nonsingular
      Jred->EliminateZeroRows();
      Jred->CopyRowStarts();
      Jred->CopyColStarts();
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
    auto& reduced_solver = this->getCorrectionLinearSolver();
    if (this->is_parallel_computation) {
      reduced_solver.SetOperator(this->getJacobian(u));
      reduced_solver.Mult(r, this->work_correction);
#ifdef MFEM_USE_MPI
      // lifting the correction back to the full space: c = P c_c
      this->prolongation->Mult(this->work_correction, c);
#endif /* MFEM_USE_MPI */
    } else {
      // extracting the primary part of the residual
      for (int i = 0; i != this->work_primary.Size(); ++i) {
        this->work_primary[i] = r[this->primary_dofs[i]];
      }
      const auto R = this->multiplier_constraint_matrix.Height();
      if (R == 0) {
        reduced_solver.SetOperator(this->getJacobian(u));
        reduced_solver.Mult(this->work_primary, this->work_correction);
        // lifting the correction back to the full space: c = T c_p
        this->lifting_map->Mult(this->work_correction, c);
      } else {
        // solving the coupled KKT system
        // [[T^T J T + B^T W B, B^T], [B, 0]] [du_p; dlambda]
        // = [-r_p; d - B u_p], where r_p is the primary part of the
        // augmented residual and B = M T, d = d_M − M g, see the
        // documentation of the class. The rows `B` are scaled to have the same
        // magnitude as the jacobian
        auto row_scales = mfem::Vector(R);
        for (int row = 0; row != R; ++row) {
          row_scales[row] = this->multiplier_row_stiffnesses[row] /
                            this->multiplier_row_norms[row];
        }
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
        // (1, 1) block: += B^T W B, (1, 2) block: B^T and (2, 1) block: B
        for (int row = 0; row != R; ++row) {
          const auto row_size =
              this->lifted_multiplier_matrix->RowSize(row);
          const auto w = this->getMultiplierRowWeight(row);
          for (int j = 0; j != row_size; ++j) {
            const auto col =
                this->lifted_multiplier_matrix->GetRowColumns(row)[j];
            const auto v =
                this->lifted_multiplier_matrix->GetRowEntries(row)[j];
            this->coupled_operator->Add(Np + row, col, row_scales[row] * v);
            this->coupled_operator->Add(col, Np + row, row_scales[row] * v);
            for (int k = 0; k != row_size; ++k) {
              this->coupled_operator->Add(
                  col,
                  this->lifted_multiplier_matrix->GetRowColumns(row)[k],
                  w * v *
                      this->lifted_multiplier_matrix->GetRowEntries(row)[k]);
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
              row_scales[row] * (this->lifted_multiplier_rhs[row] -
                                 this->work_multiplier_rows[row]);
        }
        this->prec->SetOperator(*this->coupled_operator);
        this->coupled_solution.SetSize(Np + R);
        this->prec->Mult(this->coupled_rhs, this->coupled_solution);
        // updating the Lagrange multipliers and extracting the correction:
        // the caller computes x <- x − c, hence c = −T du_p
        for (int row = 0; row != R; ++row) {
          this->multipliers[row] +=
              row_scales[row] * this->coupled_solution[Np + row];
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
    return hasConverged(reduced_solver);
  }  // end of computeNewtonCorrection

  LinearSolver& ConstrainedNewtonSolver::getCorrectionLinearSolver()
      const noexcept {
    // when the constraints are enforced by Lagrange multipliers, the coupled
    // KKT system is solved with the main linear solver: the elimination linear
    // solver applies to the reduced system arising from the pure elimination,
    // see the documentation of setEliminationLinearSolver
    if (this->multiplier_constraint_matrix.Height() != 0) {
      return *(this->prec);
    }
    // reusing the main linear solver is sound when it is a direct solver, see
    // the validation performed by the problem setup
    auto* const s = this->problem_ptr->getEliminationLinearSolver();
    return (s != nullptr) ? *s : *(this->prec);
  }  // end of getCorrectionLinearSolver

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
