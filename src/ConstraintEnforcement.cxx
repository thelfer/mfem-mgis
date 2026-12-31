/*!
 * \file   src/ConstraintEnforcement.cxx
 * \brief  This file implements the `ConstraintEnforcement` class
 * \author Thomas Helfer
 * \date   11/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>
#ifdef MFEM_USE_MPI
#include <mpi.h>
#include <mfem/linalg/hypre.hpp>
#endif /* MFEM_USE_MPI */
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/Constraints/ConstraintEnforcement.hxx"

namespace mfem_mgis {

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
   * \param[in] tolerance: relative threshold below which a pivot of the
   * elimination is considered to vanish, see the `Tolerance` method parameter
   * of the `Elimination` strategy
   */
  static mfem::Array<int> selectSecondaryDegreesOfFreedom(
      const mfem::SparseMatrix& B,
      const mfem::Array<int>& rows,
      const mfem::Array<int>& columns,
      const real tolerance) {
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
      if (!(std::abs(A(r, c)) > tolerance * scales[r])) {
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

  void ConstraintEnforcement::reset() noexcept {
    // the enforcement data are marked as not built; build clears and rebuilds
    // them. The coupled matrices and the multiplier records are invalidated
    // explicitly so that data derived from the active sets of a discarded
    // resolution cannot be reused, see the H3 audit finding
    this->built = false;
    this->multiplier_records.clear();
    // the parallel caches are cleared as well: they are rebuilt by
    // buildTieMatrices, and keeping them would leave mixed state if the
    // rebuild of synthesiseExtraRows fails, see the A13 audit finding
#ifdef MFEM_USE_MPI
    this->coupled_matrices_built = false;
    this->multiplier_matrix_parallel.reset();
    this->scaled_rows.reset();
    this->scaled_rows_transpose.reset();
    this->weighted_square.reset();
    this->scaled_stiffnesses.SetSize(0);
    this->tie_col_map.clear();
#endif /* MFEM_USE_MPI */
    this->has_remote_columns = false;
  }  // end of ConstraintEnforcement::reset

  bool ConstraintEnforcement::build(
      Context& ctx,
      const std::vector<std::unique_ptr<AbstractConstraint>>& constraints,
      const FiniteElementDiscretization& fed,
      const std::vector<size_type>& essential_dofs,
      bool par) noexcept {
    auto error = [&ctx](const std::string& msg) noexcept -> bool {
      return ctx.registerErrorMessage(msg);
    };
    if (constraints.empty()) {
      return error(
          "ConstraintEnforcement::build: no multi-point constraint "
          "has been added to the problem");
    }
    // the contact constraints are notified of the essential degrees of
    // freedom before their rows are validated: they withhold the rows
    // wholly determined by the Dirichlet boundary conditions, which the
    // enforcement rejects, see
    // ContactConstraintBase::notifyEssentialContactDofs. The notification is
    // the single entry point of all the build paths and happens before the
    // validation: the constraints rebuild their exposed data with it
    for (const auto& c : constraints) {
      if (auto* const contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        contact->notifyEssentialContactDofs(essential_dofs);
      }
    }
    // methods other than the default method of the strategy are not
    // implemented yet, see issue #543
    for (const auto& c : constraints) {
      if (c->getStrategyMethod() != defaultMethodOf(c->getStrategy())) {
        return error("ConstraintEnforcement::build: the method '" +
                     c->getStrategyMethod() + "' of the strategy '" +
                     (c->getStrategy() == Strategy::Elimination
                          ? "Elimination"
                          : "LagrangeMultipliers") +
                     "' is not implemented yet, see issue #543");
      }
    }
    // the common method parameters apply to the whole resolution and are read
    // from the first constraint. The MultiplierResidualTolerance method
    // parameter is read from the first constraint enforced by Lagrange
    // multipliers
    auto first_multiplier_constraint = true;
    for (std::size_t k = 0; k < constraints.size(); ++k) {
      const auto& mp = constraints[k]->getStrategyMethodParameters();
      for (const auto* const n :
           {"MaximumActiveSetIterations", "LinearSolver"}) {
        if ((k != 0) && contains(mp, n)) {
          return error("ConstraintEnforcement::build: the method parameter '" +
                       std::string{n} +
                       "' applies to the whole resolution and must be given by "
                       "the first multi-point constraint of the problem");
        }
      }
      if (constraints[k]->getStrategy() != Strategy::LagrangeMultipliers) {
        continue;
      }
      if ((!first_multiplier_constraint) &&
          contains(mp, "MultiplierResidualTolerance")) {
        return error(
            "ConstraintEnforcement::build: the method parameter "
            "'MultiplierResidualTolerance' applies to all the constraints "
            "enforced by Lagrange multipliers and must be given by the first "
            "of them");
      }
      first_multiplier_constraint = false;
    }
    // linear solver selected by the LinearSolver method parameter
    this->method_linear_solver.reset();
    if (const auto [name, options] =
            getMethodLinearSolver(ctx, *constraints.front());
        !name.empty()) {
      auto handler = LinearSolverHandler{};
      // a mutable copy is needed to access the finite element space
      auto mutable_fed = fed;
#ifdef MFEM_USE_MPI
      if (par) {
        handler = LinearSolverFactory<true>::getFactory().generate(
            ctx, name, mutable_fed.getFiniteElementSpace<true>(), options);
      } else
#endif /* MFEM_USE_MPI */
      {
        handler = LinearSolverFactory<false>::getFactory().generate(
            ctx, name, mutable_fed.getFiniteElementSpace<false>(), options);
      }
      if (isInvalid(handler)) {
        return error("ConstraintEnforcement::build: the linear solver '" +
                     name + "' can't be built");
      }
      if (handler.preconditioner) {
        if (auto* it = dynamic_cast<mfem::IterativeSolver*>(
                handler.linear_solver.get())) {
          it->SetPreconditioner(*(handler.preconditioner));
        }
      }
      this->method_linear_solver = std::move(handler);
    }
    this->parallel = par;
    // storing the degrees of freedom handled by the Dirichlet boundary
    // conditions: their values are preserved by `project`, as they are fixed
    // by the essential boundary conditions and lie outside the feasible set
    // of the constraints
    this->essential_dofs.DeleteAll();
    for (const auto d : essential_dofs) {
      this->essential_dofs.Append(static_cast<int>(d));
    }
    // number of extra rows owned by this process, set by synthesiseExtraRows
    // in parallel computations, see issue #572
    auto n_extra_rows = 0;
#ifdef MFEM_USE_MPI
    this->N = par ? fed.getFiniteElementSpace<true>().GetTrueVSize()
                  : fed.getFiniteElementSpace<false>().GetTrueVSize();
    if (par) {
      auto& pfes = fed.getFiniteElementSpace<true>();
      const auto nranks = pfes.GetNRanks();
      this->tie_comm = pfes.GetComm();
      // storing the true dof partitioning: the coupled KKT system of parallel
      // computations interleaves the multiplier rows with the degrees of
      // freedom of the process owning them, see
      // assembleCoupledSystemParallel. The global partitioning is built by
      // gathering the local true sizes and taking their prefix sums, since
      // the true dof offsets of the finite element space are local under the
      // assumed partitioning of hypre. This collective call is made before
      // the checks below, which may fail on some processes only
      auto local_sizes = std::vector<size_type>(nranks, 0);
      MPI_Allgather(&this->N, 1, mpi_type<size_type>, local_sizes.data(), 1,
                    mpi_type<size_type>, pfes.GetComm());
      this->true_dof_offsets.assign(nranks + 1, 0);
      for (auto p = 0; p != nranks; ++p) {
        this->true_dof_offsets[p + 1] =
            this->true_dof_offsets[p] +
            static_cast<HYPRE_BigInt>(local_sizes[p]);
      }
    }
#else
    this->N = fed.getFiniteElementSpace<false>().GetTrueVSize();
#endif /* MFEM_USE_MPI */
    // the extra rows of the constraints enforced by Lagrange multipliers:
    // the tie rows, which tie degrees of freedom of several processes and
    // are synthesised from the coarse couplings in parallel computations,
    // see issue #572, and the global rows supplied by the constraints. The
    // coarse couplings of the tie rows are not part of the elimination
    // operator but part of the coupled KKT system, as rows with global
    // columns. The synthesis is collective in parallel computations and is
    // performed here, before the checks which may fail on some processes
    // only, else the collectives would not be synchronized
    if (!this->synthesiseExtraRows(ctx, constraints)) {
      // the data of the previous call, if any, are not consistent with the
      // essential degrees of freedom nor with the extra rows anymore: they must
      // not be considered as up to date by the next resolution
      this->built = false;
      return false;
    }
    n_extra_rows =
        std::count_if(this->extra_rows.begin(), this->extra_rows.end(),
                      [](const auto& row) { return row.row != -1; });
    //
    // the multipliers of the rows which are still active are preserved, even if
    // the active sets change or if a constraint is added or removed
    auto values =
        this->built ? this->getMultipliersOfRows() : this->saved_multipliers;
    //
    // resetting the data built by a previous call, so that this method can be
    // called again when the active set of a unilateral constraint changed
    this->built = false;
    this->blocks.clear();
    this->eliminators.clear();
    this->lifting_map.reset();
    this->lifting_map_transpose.reset();
    this->projector.reset();
    this->assembled_projection.reset();
    this->reduced_jacobian.reset();
#ifdef MFEM_USE_MPI
    this->reduced_jacobian_parallel.reset();
    this->prolongation.reset();
    this->coarse_couplings.clear();
    // the cached parallel matrices of the extra rows path are built from the
    // multiplier matrix and from the prolongation, both reset above: see
    // buildTieMatrices and issue #572. The extra rows themselves are not
    // cleared here: synthesiseExtraRows owns them and is called before
    this->multiplier_matrix_parallel.reset();
    this->scaled_rows.reset();
    this->scaled_rows_transpose.reset();
    this->weighted_square.reset();
    this->scaled_stiffnesses.SetSize(0);
    this->tie_col_map.clear();
    this->coupled_matrices_built = false;
#endif /* MFEM_USE_MPI */
    this->primary_dofs.DeleteAll();
    this->multiplier_matrix = mfem::SparseMatrix{0, 0};
    this->multiplier_records.clear();
    this->multiplier_row_stiffnesses.SetSize(0);
    this->lifted_multiplier_matrix.reset();
    this->constraints_order.clear();
    for (const auto& c : constraints) {
      this->constraints_order.push_back(c.get());
    }
    //
    // checking the constraint matrices and right-hand sides and counting the
    // multiplier rows
    const std::set<size_type> essential_set{essential_dofs.begin(),
                                            essential_dofs.end()};
    auto multiplier_rows = 0;
    for (std::size_t ci = 0; ci != constraints.size(); ++ci) {
      const auto& c = constraints[ci];
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      if ((c->getStrategy() == Strategy::Elimination) &&
          (c->getGlobalRows() != nullptr)) {
        return error(
            "ConstraintEnforcement::build: the global rows of a constraint "
            "are only supported by the 'LagrangeMultipliers' strategy: the "
            "constraint at index " +
            std::to_string(ci) + " uses the 'Elimination' strategy");
      }
      if (B.Height() == 0) {
        // the active set of a unilateral constraint may be empty; in parallel
        // computations, a process may own no constrained degree of freedom;
        // a constraint may have no local row when all its rows are global
        // rows, see AbstractConstraint::getGlobalRows
        if (!par && !c->isUnilateral() && (c->getGlobalRows() == nullptr)) {
          return error("ConstraintEnforcement::build: empty constraint matrix");
        }
        continue;
      }
      if (d.Size() != B.Height()) {
        return error(
            "ConstraintEnforcement::build: the size of the constraint "
            "right-hand side does not match the number of constraint rows");
      }
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        for (int r = 0; r != B.Height(); ++r) {
          // the entries of the rows may be proportional to the area of the
          // faces: a row is tested against its own norm, so that the check
          // does not depend on the units and on the size of the elements
          // neighbouring the largest faces, see the review of PR 546. A null
          // row yields a null norm and is rejected
          auto row_norm = real{};
          for (int j = 0; j != B.RowSize(r); ++j) {
            const auto v = B.GetRowEntries(r)[j];
            row_norm += v * v;
          }
          const auto minimal_entry = 1.0e-12 * std::sqrt(row_norm);
          auto has_nonzero = false;
          for (int j = 0; j != B.RowSize(r); ++j) {
            const auto col = B.GetRowColumns(r)[j];
            if (essential_set.find(col) != essential_set.end()) {
              return error(
                  "ConstraintEnforcement::build: constrained "
                  "degrees of freedom cannot be handled by "
                  "Dirichlet boundary conditions: the constraint at "
                  "index " +
                  std::to_string(ci) + ", row " + std::to_string(r) +
                  ", acts on the degree of freedom " + std::to_string(col));
            }
            if (par && (col < 0 || col >= this->N)) {
              // the multiplier rows are interleaved with the degrees of
              // freedom of the process owning them, hence the columns of a
              // row must be processor-local: they are numbered in the true
              // degrees of freedom of the process owning the row. The remote
              // columns of the extra rows, see issue #572, are stored apart
              // from the constraint matrices and are not checked here
              return error(
                  "ConstraintEnforcement::build: the rows of the "
                  "constraints enforced by Lagrange multipliers must "
                  "be processor-local in parallel computations: the "
                  "constraint at index " +
                  std::to_string(ci) + ", row " + std::to_string(r) +
                  ", has the column " + std::to_string(col) +
                  ", which is outside the local true dof range [0, " +
                  std::to_string(this->N) + ")");
            }
            has_nonzero |= std::abs(B.GetRowEntries(r)[j]) > minimal_entry;
          }
          if (!has_nonzero) {
            return error(
                "ConstraintEnforcement::build: degenerate "
                "constraint row: the constraint at index " +
                std::to_string(ci) + ", row " + std::to_string(r) + " is zero");
          }
        }
        multiplier_rows += B.Height();
        continue;
      }
      const auto& rs = c->getRowStarts();
      if (rs.Size() < 2 || rs[0] != 0 || rs[rs.Size() - 1] != B.Height()) {
        return error(
            "ConstraintEnforcement::build: invalid constraint row "
            "starts");
      }
    }
    //
    // assembling the rows of the constraints enforced by Lagrange multipliers,
    // followed by the extra rows owned by this process, see
    // synthesiseExtraRows and issue #572: the local part of the extra rows is
    // stored in the extra row records, its remote part being numbered in the
    // global true dof numbering
    const auto extra_row_of_row = [this](const int row) noexcept -> ExtraRow* {
      for (auto& extra : this->extra_rows) {
        if (extra.row == row) {
          return &extra;
        }
      }
      return nullptr;
    };
    this->multiplier_matrix =
        mfem::SparseMatrix{multiplier_rows + n_extra_rows, this->N};
    this->multiplier_records.clear();
    {
      auto row = 0;
      for (const auto& c : constraints) {
        if (c->getStrategy() != Strategy::LagrangeMultipliers) {
          continue;
        }
        const auto& B = c->getConstraintMatrix();
        // number of extra rows of this constraint owned by this process: the
        // tie row and the global rows, see issue #572
        auto n_extra = 0;
        for (const auto& extra : this->extra_rows) {
          if ((extra.constraint == c.get()) && (extra.row != -1)) {
            ++n_extra;
          }
        }
        this->multiplier_records.push_back(
            MultiplierRecord{c.get(), row, B.Height() + n_extra});
        // the interior point friction unknowns of the constraint (issue
        // #599): the active candidate rows carrying a positive cone
        // radius. The radii are set by the constraint at the active-set
        // iterations (updateFrictionState); on the first build they are
        // infinite: the nodes stick during the first internal solve, which
        // provides the normal forces reading the cone radii
        if (const auto* const contact =
                dynamic_cast<const ContactConstraintBase*>(c.get())) {
          if (contact->hasInteriorPointFriction()) {
            auto& record = this->multiplier_records.back();
            std::vector<int> active_rows;
            std::size_t n_t = 0;
            if (contact->collectInteriorPointFrictionState(active_rows, n_t)) {
              record.ipm_active_rows = std::move(active_rows);
              record.ipm_n_t = n_t;
              record.ipm_number_of_unknowns =
                  record.ipm_active_rows.size() * n_t;
            }
          }
        }
        for (int r = 0; r != B.Height(); ++r) {
          for (int j = 0; j != B.RowSize(r); ++j) {
            this->multiplier_matrix.Add(row + r, B.GetRowColumns(r)[j],
                                        B.GetRowEntries(r)[j]);
          }
        }
        // the local part of the extra rows owned by this process
        for (const auto& extra : this->extra_rows) {
          if ((extra.constraint == c.get()) && (extra.row != -1)) {
            for (int j = 0; j != extra.local_columns.Size(); ++j) {
              this->multiplier_matrix.Add(extra.row, extra.local_columns[j],
                                          extra.local_entries[j]);
            }
          }
        }
        row += B.Height() + n_extra;
      }
    }
    this->multiplier_matrix.Finalize();
    // equilibrating the rows of the multiplier matrix: each row is divided
    // by its norm and the norms are stored, so that the coupled KKT system
    // is better conditioned when the norms of the rows vary over the mesh;
    // the multipliers of the coupled system are conjugate to the equilibrated
    // rows and divided by the stored norms when the multipliers are returned.
    // The norm of an extra row spans its remote columns, see issue #572
    this->multiplier_row_scales.SetSize(multiplier_rows + n_extra_rows);
    for (int row = 0; row != multiplier_rows + n_extra_rows; ++row) {
      auto norm = real{};
      for (int j = 0; j != this->multiplier_matrix.RowSize(row); ++j) {
        const auto v = this->multiplier_matrix.GetRowEntries(row)[j];
        norm += v * v;
      }
      if (const auto* const extra = extra_row_of_row(row); extra != nullptr) {
        for (int j = 0; j != extra->remote_entries.Size(); ++j) {
          const auto v = extra->remote_entries[j];
          norm += v * v;
        }
      }
      const auto scale = norm > 0.0 ? std::sqrt(norm) : real{1.0};
      this->multiplier_row_scales[row] = scale;
      for (int j = 0; j != this->multiplier_matrix.RowSize(row); ++j) {
        this->multiplier_matrix.GetRowEntries(row)[j] /= scale;
      }
      if (auto* const extra = extra_row_of_row(row); extra != nullptr) {
        for (int j = 0; j != extra->remote_entries.Size(); ++j) {
          extra->remote_entries[j] /= scale;
        }
      }
    }
    //
    // norms of the rows of the equilibrated `multiplier_matrix`: they weigh
    // the multiplier constraint residual in the augmented residual of the non
    // linear solver, so that it is a force whatever the units. The rows being
    // equilibrated above, these norms are one, except for the rows which were
    // null before the equilibration, and the row weights and scale factors of
    // `getMultiplierRowWeight` and `getMultiplierRowScale` reduce to the
    // characteristic stiffnesses of the rows
    this->multiplier_row_norms.SetSize(multiplier_matrix.Height());
    for (int r = 0; r != multiplier_matrix.Height(); ++r) {
      auto n = real{};
      for (int j = 0; j != multiplier_matrix.RowSize(r); ++j) {
        const auto v = multiplier_matrix.GetRowEntries(r)[j];
        n += v * v;
      }
      // extra rows: the norm spans the remote columns, which are equilibrated
      // with the local ones, see issue #572
      if (auto* const extra = extra_row_of_row(r); extra != nullptr) {
        for (int j = 0; j != extra->remote_entries.Size(); ++j) {
          const auto v = extra->remote_entries[j];
          n += v * v;
        }
      }
      multiplier_row_norms[r] = std::sqrt(n);
      // a zero row would produce infinite weights and scale factors
      // (getMultiplierRowWeight and getMultiplierRowScale divide by the norm
      // or by its square): the degeneracy of the tie rows was not checked,
      // unlike the constraint rows and the global rows, see the A15 audit
      // finding
      if (n == real{}) {
        return error(
            "ConstraintEnforcement::build: degenerate multiplier "
            "row: the row " +
            std::to_string(r) + " is zero");
      }
    }
    //
    // setting the Lagrange multipliers: the multipliers of the rows which act
    // on the same degrees of freedom are preserved, so that a prediction can
    // warm start the next resolution and the forces of a contact do not raise
    // the reference norm when the active sets change; the other ones are set
    // to zero
    this->multipliers.SetSize(multiplier_rows + n_extra_rows);
    this->setMultipliersOfRows(std::move(values));
    this->work_rows.SetSize(multiplier_rows + n_extra_rows);
    this->work_vector.SetSize(this->N);
    //
    // splitting the constraints enforced by elimination into independent
    // blocks; a slaved degree of freedom must belong to a single block. Only
    // the constraints enforced by elimination build blocks which slave
    // degrees of freedom; the constraints enforced by Lagrange multipliers do
    // not take part in this count
    std::map<size_type, size_type> number_of_blocks;
    for (const auto& c : constraints) {
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        continue;
      }
      const auto& B = c->getConstraintMatrix();
      if (B.Height() == 0) {
        // the process may still be tied to the other ones by the coarse row:
        // coarse couplings are enforced only in parallel computations, where
        // the coarse columns take part in the block count — counting them in
        // sequential computations would create phantom block memberships and
        // falsely reject shared columns — and must not be handled by
        // Dirichlet boundary conditions, see the A16 audit finding
        if (par) {
          if (const auto* const row = c->getCoarseRow().get();
              row != nullptr) {
            for (int j = 0; j != row->RowSize(0); ++j) {
              const auto col = row->GetRowColumns(0)[j];
              if (essential_set.find(col) != essential_set.end()) {
                return error(
                    "ConstraintEnforcement::build: constrained degrees of "
                    "freedom cannot be handled by Dirichlet boundary "
                    "conditions");
              }
              ++(number_of_blocks[col]);
            }
          }
        }
        continue;
      }
      const auto& rs = c->getRowStarts();
      for (int k = 0; k + 1 != rs.Size(); ++k) {
        std::set<size_type> columns;
        for (int r = rs[k]; r < rs[k + 1]; ++r) {
          for (int j = 0; j != B.RowSize(r); ++j) {
            columns.insert(B.GetRowColumns(r)[j]);
          }
        }
        for (const auto col : columns) {
          ++(number_of_blocks[col]);
        }
      }
    }
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      if (c->getStrategy() == Strategy::LagrangeMultipliers ||
          B.Height() == 0) {
        continue;
      }
      const auto& rs = c->getRowStarts();
      for (int k = 0; k + 1 != rs.Size(); ++k) {
        const int first_row = rs[k];
        const int last_row = rs[k + 1];
        if (last_row <= first_row) {
          continue;
        }
        // rows and columns involved in the block
        auto rows = mfem::Array<int>{};
        auto columns = std::set<size_type>{};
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
        auto secondary = selectSecondaryDegreesOfFreedom(
            B, rows, block_dofs, getMethodTolerance(ctx, *c));
        if (secondary.Size() != rows.Size()) {
          return error(
              "ConstraintEnforcement::build: the "
              "constraints of a block are not independent, or share "
              "their degrees of freedom with another block");
        }
        // checking that constrained degrees of freedom are not handled by
        // Dirichlet boundary conditions
        for (const auto col : columns) {
          if (essential_set.find(col) != essential_set.end()) {
            return error(
                "ConstraintEnforcement::build: constrained degrees of "
                "freedom cannot be handled by Dirichlet boundary "
                "conditions");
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
        this->blocks.push_back(Block{c.get(), first_row, last_row,
                                     std::move(secondary), std::move(primary),
                                     std::move(elimination_map)});
      }
    }
    if (par) {
      // parallel computations: the primary degrees of freedom are all the
      // degrees of freedom; the projection operator is built by
      // prepareProjector, from the operator of the caller
      for (size_type i = 0; i != this->N; ++i) {
        this->primary_dofs.Append(i);
      }
    } else {
      // sequential computations: the primary degrees of freedom are all the
      // degrees of freedom which are neither slaved by a constraint nor
      // handled by a Dirichlet boundary condition
      std::set<size_type> secondary_dofs;
      for (const auto& blk : this->blocks) {
        for (const auto s : blk.secondary) {
          secondary_dofs.insert(s);
        }
      }
      for (size_type i = 0; i != this->N; ++i) {
        if (secondary_dofs.find(i) == secondary_dofs.end() &&
            essential_set.find(i) == essential_set.end()) {
          this->primary_dofs.Append(i);
        }
      }
      // building the lifting map `T` such that `u = g + T u_p` satisfies the
      // constraints
      const auto n_primary = this->primary_dofs.Size();
      auto T = std::make_unique<mfem::SparseMatrix>(this->N, n_primary);
      std::map<size_type, size_type> primary_index;
      for (int i = 0; i != n_primary; ++i) {
        const auto p = this->primary_dofs[i];
        T->Add(p, i, 1.0);
        primary_index[p] = i;
      }
      for (const auto& blk : this->blocks) {
        for (int r = 0; r != blk.secondary.Size(); ++r) {
          const auto s = blk.secondary[r];
          for (int j = 0; j != blk.primary.Size(); ++j) {
            const auto p = blk.primary[j];
            const auto ip = primary_index.find(p);
            if (ip == primary_index.end()) {
              return error(
                  "ConstraintEnforcement::build: internal error while "
                  "building the lifting map");
            }
            T->Add(s, ip->second, blk.elimination_map(r, j));
          }
        }
      }
      T->Finalize();
      this->lifting_map = std::move(T);
      this->lifting_map_transpose.reset(mfem::Transpose(*this->lifting_map));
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
              "ConstraintEnforcement::build: internal error: the lifting "
              "map does not preserve the constraints");
        }
      }
      if (this->multiplier_matrix.Height() != 0) {
        // the multiplier constraints act on the primary unknowns through
        // `B = M T`. The multiplier matrix includes the extra rows owned by
        // this process, see issue #572
        this->lifted_multiplier_matrix.reset(
            mfem::Mult(this->multiplier_matrix, *this->lifting_map));
        // the coupled system is singular if a constraint only acts on the
        // degrees of freedom slaved by the constraints enforced by elimination
        for (int row = 0; row != this->multiplier_matrix.Height(); ++row) {
          auto n = real{};
          for (int j = 0; j != this->lifted_multiplier_matrix->RowSize(row);
               ++j) {
            n = std::max(
                n, std::abs(
                       this->lifted_multiplier_matrix->GetRowEntries(row)[j]));
          }
          if (n < 1.0e-10 * this->multiplier_row_norms[row]) {
            return error(
                "ConstraintEnforcement::build: a constraint enforced by "
                "Lagrange multipliers is not independent of the constraints "
                "enforced by elimination");
          }
        }
      }
    }
    this->particular_solution.SetSize(this->N);
    this->particular_solution = 0.0;
    this->lifted_multiplier_rhs.SetSize(multiplier_rows + n_extra_rows);
    this->lifted_multiplier_rhs = 0.0;
    this->multiplier_rhs.SetSize(multiplier_rows + n_extra_rows);
    this->multiplier_rhs = 0.0;
    this->built = true;
    return true;
  }  // end of build

  ConstraintEnforcement::MultiplierMap
  ConstraintEnforcement::getMultipliersOfRows() const {
    const auto& M = this->multiplier_matrix;
    auto values = MultiplierMap{};
    for (const auto& record : this->multiplier_records) {
      for (int r = 0; r != record.number_of_rows; ++r) {
        const auto row = record.row_offset + r;
        const auto* const columns = M.GetRowColumns(row);
        values.emplace(
            std::pair{record.constraint,
                      std::vector<int>(columns, columns + M.RowSize(row))},
            this->multipliers[row]);
      }
    }
    return values;
  }  // end of getMultipliersOfRows

  void ConstraintEnforcement::setMultipliersOfRows(MultiplierMap values) {
    const auto& M = this->multiplier_matrix;
    this->multipliers = 0.0;
    for (const auto& record : this->multiplier_records) {
      for (int r = 0; r != record.number_of_rows; ++r) {
        const auto row = record.row_offset + r;
        const auto* const columns = M.GetRowColumns(row);
        const auto key =
            std::pair{record.constraint,
                      std::vector<int>(columns, columns + M.RowSize(row))};
        // the rows which act on the same degrees of freedom are stored in the
        // order of their insertion
        const auto p = values.lower_bound(key);
        if ((p == values.end()) || (p->first != key)) {
          continue;
        }
        this->multipliers[row] = p->second;
        values.erase(p);
      }
    }
  }  // end of setMultipliersOfRows

  void ConstraintEnforcement::saveMultipliers() {
    this->saved_multipliers = this->getMultipliersOfRows();
  }  // end of saveMultipliers

  void ConstraintEnforcement::restoreMultipliers() {
    if (this->built) {
      this->setMultipliersOfRows(this->saved_multipliers);
    }
  }  // end of restoreMultipliers

  void ConstraintEnforcement::computeMultiplierRowStiffnesses(
      const mfem::Vector& diagonal) const noexcept {
    const auto& M = this->multiplier_matrix;
    this->multiplier_row_stiffnesses.SetSize(M.Height());
    for (int row = 0; row != M.Height(); ++row) {
      auto k = real{};
      for (int j = 0; j != M.RowSize(row); ++j) {
        k = std::max(k, std::abs(diagonal[M.GetRowColumns(row)[j]]));
      }
      this->multiplier_row_stiffnesses[row] = k > 0 ? k : real{1};
    }
  }  // end of computeMultiplierRowStiffnesses

#ifdef MFEM_USE_MPI
  void ConstraintEnforcement::computeMultiplierRowStiffnesses(
      Context& ctx,
      MPI_Comm comm,
      const mfem::HypreParMatrix& J) const noexcept {
    const auto& M = this->multiplier_matrix;
    // the stiffnesses are cached, as in the sequential overload: they are
    // computed once and reset by build. The gathering of the diagonal is
    // collective when some extra row has a remote column: all the processes
    // must take part in it, even the ones owning no multiplier row or whose
    // stiffnesses are already computed, else the call would not be
    // synchronized. `has_remote_columns` is the same on all the processes,
    // see synthesiseExtraRows
    auto pending = (this->multiplier_row_stiffnesses.Size() != M.Height());
    if (this->has_remote_columns) {
      pending = isTrueOnAnyProcess(comm, pending);
    }
    if (!pending) {
      return;
    }
    // the columns of the rows of the constraints are processor-local: their
    // characteristic stiffness is the largest diagonal term among their own
    // columns. The extra rows may have remote columns, numbered in the global
    // true dof numbering: their stiffness requires the diagonal values of the
    // degrees of freedom owned by the other processes, gathered with an
    // allgatherv under the same partitioning assumption as true_dof_offsets,
    // see build and assembleCoupledSystemParallel
    auto local_diag = mfem::Vector{};
    J.GetDiag(local_diag);
    // a size mismatch is reported and the method returns with the stiffnesses
    // unset, rather than aborting out of this noexcept function, see the A21
    // audit finding
    if (local_diag.Size() != this->N) {
      std::ignore = ctx.registerErrorMessage(
          "ConstraintEnforcement::computeMultiplierRowStiffnesses: the size "
          "of the diagonal of the jacobian must be the local true size of "
          "the process");
      return;
    }
    auto global_diag = mfem::Vector{};
    if (this->has_remote_columns) {
      auto rank = 0;
      auto nranks = 1;
      MPI_Comm_rank(comm, &rank);
      MPI_Comm_size(comm, &nranks);
      MFEM_VERIFY(this->true_dof_offsets.size() == nranks + 1,
                  "ConstraintEnforcement::computeMultiplierRowStiffnesses: "
                  "the true dof offsets must be set");
      auto sizes = std::vector<int>(nranks, 0);
      auto displs = std::vector<int>(nranks, 0);
      for (auto p = 0; p != nranks; ++p) {
        sizes[p] = static_cast<int>(this->true_dof_offsets[p + 1] -
                                    this->true_dof_offsets[p]);
        displs[p] = static_cast<int>(this->true_dof_offsets[p]);
      }
      global_diag.SetSize(static_cast<int>(this->true_dof_offsets[nranks]));
      MPI_Allgatherv(local_diag.GetData(), sizes[rank],
                     mfem::MPITypeMap<real>::mpi_type, global_diag.GetData(),
                     sizes.data(), displs.data(),
                     mfem::MPITypeMap<real>::mpi_type, comm);
    }
    this->multiplier_row_stiffnesses.SetSize(M.Height());
    for (int row = 0; row != M.Height(); ++row) {
      auto k = real{};
      for (int j = 0; j != M.RowSize(row); ++j) {
        k = std::max(k, std::abs(local_diag[M.GetRowColumns(row)[j]]));
      }
      this->multiplier_row_stiffnesses[row] = k;
    }
    // the remote columns of the extra rows, numbered in the global true dof
    // numbering, complete the stiffness of the rows they belong to
    for (const auto& extra : this->extra_rows) {
      if ((extra.row < 0) || (extra.remote_columns.Size() == 0)) {
        continue;
      }
      auto k = this->multiplier_row_stiffnesses[extra.row];
      for (int j = 0; j != extra.remote_columns.Size(); ++j) {
        const auto col = static_cast<int>(extra.remote_columns[j]);
        k = std::max(k, std::abs(global_diag[col]));
      }
      this->multiplier_row_stiffnesses[extra.row] = k;
    }
    for (int row = 0; row != M.Height(); ++row) {
      if (this->multiplier_row_stiffnesses[row] <= real{}) {
        this->multiplier_row_stiffnesses[row] = real{1};
      }
    }
  }  // end of computeMultiplierRowStiffnesses
#endif /* MFEM_USE_MPI */

  void ConstraintEnforcement::particularSolution(
      const std::vector<const mfem::Vector*>& rhs,
      const std::vector<const mfem::Vector*>& global_rhs,
      mfem::Vector& g) const noexcept {
    // computing the particular solution `g` of `C g = rhs`, block per block
    g = 0.0;
    for (std::size_t k = 0; k != this->blocks.size(); ++k) {
      const auto& blk = this->blocks[k];
      const auto id = [&blk, this] {
        auto i = std::size_t{};
        for (; i != this->constraints_order.size(); ++i) {
          if (this->constraints_order[i] == blk.constraint) {
            break;
          }
        }
        return i;
      }();
      // the block is built from a constraint registered in constraints_order:
      // a failed lookup would index rhs out of bounds, see the A19 audit
      // finding
      MFEM_VERIFY(id != this->constraints_order.size(),
                  "ConstraintEnforcement::particularSolution: the constraint "
                  "owning the block is not registered");
      const auto& d = *rhs[id];
      const auto n_rows = blk.last_row - blk.first_row;
      auto dd = mfem::Vector(n_rows);
      auto subg = mfem::Vector(n_rows);
      for (int r = 0; r != n_rows; ++r) {
        dd[r] = d[blk.first_row + r];
      }
      this->eliminators[k]->LagrangeSecondary(dd, subg);
      for (int r = 0; r != n_rows; ++r) {
        g[blk.secondary[r]] = subg[r];
      }
    }
    this->particular_solution = g;
    // lifted right-hand side `d~` of the multiplier constraints. Extra rows
    // path, see issue #572: the remote part of (M g) for the extra rows is
    // carried by the parallel multiplier matrix. The collectives of the extra
    // rows path are gated by has_remote_columns, which is the same on all the
    // processes, and not by the local height of the multiplier matrix, which
    // may be zero on a process owning no multiplier row
    if (this->multiplier_matrix.Height() != 0) {
      std::size_t row = 0;
      for (std::size_t i = 0; i != this->constraints_order.size(); ++i) {
        const auto* c = this->constraints_order[i];
        if (c->getStrategy() != Strategy::LagrangeMultipliers) {
          continue;
        }
        const auto& d = *rhs[i];
        for (int r = 0; r != d.Size(); ++r) {
          this->multiplier_rhs[row + r] =
              d[r] / this->multiplier_row_scales[row + r];
        }
        row += d.Size();
        // the extra rows of this constraint, owned by this process: the tie
        // rows are homogeneous, their right-hand side being zero, and the
        // global rows take their right-hand side from `global_rhs`. NOTE:
        // the structure of the global rows is fixed by `build`: a constraint
        // shall not change its global rows between two builds without being
        // added or removed again, as the coarse rows of the elimination
        // strategy
        for (const auto& extra : this->extra_rows) {
          if ((extra.constraint != c) || (extra.row == -1)) {
            continue;
          }
          if (extra.source_row >= 0) {
            const auto* const dg =
                (i < global_rhs.size()) ? global_rhs[i] : nullptr;
            if ((dg != nullptr) && (extra.source_row < dg->Size())) {
              this->multiplier_rhs[extra.row] =
                  (*dg)[extra.source_row] /
                  this->multiplier_row_scales[extra.row];
            }
          }
          ++row;
        }
      }
    }
    this->multiplierAction(g, this->work_rows);
    if (this->multiplier_matrix.Height() != 0) {
      for (int r = 0; r != this->multiplier_matrix.Height(); ++r) {
        this->lifted_multiplier_rhs[r] =
            this->multiplier_rhs[r] - this->work_rows[r];
      }
    }
  }  // end of particularSolution

  void ConstraintEnforcement::project(mfem::Vector& u) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->parallel) {
      // u <- g + P (u - g)
      // the values of the degrees of freedom handled by the Dirichlet boundary
      // conditions are preserved, as in the sequential branch: in parallel
      // computations they are primary degrees of freedom, hence they are not
      // excluded from the projection operator, which may slave them through a
      // coarse coupling and reset them to the particular solution, see the A3
      // audit finding
      mfem::Vector u_essential(this->essential_dofs.Size());
      for (int i = 0; i != this->essential_dofs.Size(); ++i) {
        u_essential[i] = u[this->essential_dofs[i]];
      }
      this->work_vector = u;
      this->work_vector -= this->particular_solution;
      auto du_p = mfem::Vector(this->N);
      this->prolongation->Mult(this->work_vector, du_p);
      u = this->particular_solution;
      u += du_p;
      for (int i = 0; i != this->essential_dofs.Size(); ++i) {
        u[this->essential_dofs[i]] = u_essential[i];
      }
    } else
#endif /* MFEM_USE_MPI */
    {
      // u <- g + T (u - g)_p
      // the values of the degrees of freedom handled by the Dirichlet
      // boundary conditions are preserved: they are fixed by the essential
      // boundary conditions, lie outside the feasible set of the constraints
      // and are excluded from the primary degrees of freedom, hence from the
      // lifting map, which would otherwise reset them to the particular
      // solution
      mfem::Vector u_essential(this->essential_dofs.Size());
      for (int i = 0; i != this->essential_dofs.Size(); ++i) {
        u_essential[i] = u[this->essential_dofs[i]];
      }
      auto du_p = mfem::Vector(this->primary_dofs.Size());
      for (int i = 0; i != this->primary_dofs.Size(); ++i) {
        du_p[i] = u[this->primary_dofs[i]] -
                  this->particular_solution[this->primary_dofs[i]];
      }
      auto du = mfem::Vector(this->N);
      this->lifting_map->Mult(du_p, du);
      u = this->particular_solution;
      u += du;
      for (int i = 0; i != this->essential_dofs.Size(); ++i) {
        u[this->essential_dofs[i]] = u_essential[i];
      }
    }
  }  // end of project

  void ConstraintEnforcement::projectTranspose(const mfem::Vector& r,
                                               mfem::Vector& w) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->parallel) {
      this->prolongation->MultTranspose(r, w);
    } else
#endif /* MFEM_USE_MPI */
    {
      this->lifting_map_transpose->Mult(r, w);
    }
  }  // end of projectTranspose

  void ConstraintEnforcement::lift(const mfem::Vector& du_p,
                                   mfem::Vector& du) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->parallel) {
      this->prolongation->Mult(du_p, du);
    } else
#endif /* MFEM_USE_MPI */
    {
      this->lifting_map->Mult(du_p, du);
    }
  }  // end of lift

  mfem::SparseMatrix* ConstraintEnforcement::reducedJacobian(
      const mfem::SparseMatrix& J) const noexcept {
    // NOTE: the reduced jacobian is not cached: it depends on the current
    // estimate of the unknowns and is computed again at each Newton
    // iteration
    auto* TtJ = mfem::TransposeMult(*this->lifting_map, J);
    auto* Jt = mfem::Mult(*TtJ, *this->lifting_map);
    delete TtJ;
    this->reduced_jacobian.reset(Jt);
    return this->reduced_jacobian.get();
  }  // end of reducedJacobian

  void ConstraintEnforcement::addToReducedJacobian(
      const mfem::SparseMatrix& J) const noexcept {
    // adding T^T J T to the reduced jacobian owned by the enforcement, in
    // place, so that contributions which are not part of the problem jacobian,
    // e.g. the consistent tangent of a friction law, do not require duplicating
    // the problem jacobian
    auto* TtJ = mfem::TransposeMult(*this->lifting_map, J);
    auto* add = mfem::Mult(*TtJ, *this->lifting_map);
    delete TtJ;
    for (int i = 0; i != add->Height(); ++i) {
      for (int j = 0; j != add->RowSize(i); ++j) {
        this->reduced_jacobian->Add(i, add->GetRowColumns(i)[j],
                                    add->GetRowEntries(i)[j]);
      }
    }
    this->reduced_jacobian->Finalize();
    delete add;
  }  // end of addToReducedJacobian

  void ConstraintEnforcement::multiplierAction(
      const mfem::Vector& u, mfem::Vector& out) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->has_remote_columns) {
      // at least one process owns an extra row with a remote column: the
      // product is carried by the parallel multiplier matrix, whose columns
      // are the global true degrees of freedom, so hypre gathers the remote
      // columns and the rows acting on degrees of freedom owned by other
      // processes are accounted for, whatever the distribution of those
      // columns, see issue #572. The matrix is built by buildTieMatrices at
      // the end of buildProlongation, which precedes every call site
      this->multiplier_matrix_parallel->Mult(u, out);
      return;
    }
#endif /* MFEM_USE_MPI */
    this->multiplier_matrix.Mult(u, out);
  }  // end of multiplierAction

  void ConstraintEnforcement::multiplierTransposeAction(
      const mfem::Vector& v, mfem::Vector& r) const noexcept {
#ifdef MFEM_USE_MPI
    if (this->has_remote_columns) {
      // see multiplierAction: hypre routes the contributions of the rows
      // owned by the other processes to the degrees of freedom they act on:
      // r <- r + M^T v
      this->multiplier_matrix_parallel->MultTranspose(1.0, v, 1.0, r);
      return;
    }
#endif /* MFEM_USE_MPI */
    this->multiplier_matrix.AddMultTranspose(v, r);
  }  // end of multiplierTransposeAction

#ifdef MFEM_USE_MPI

  mfem::HypreParMatrix* ConstraintEnforcement::reducedJacobianParallel(
      const mfem::HypreParMatrix& J,
      mfem::SparseMatrix* J_extra) const noexcept {
    // NOTE: the reduced jacobian is not cached: it depends on the current
    // estimate of the unknowns and is computed again at each Newton
    // iteration
    auto* Jred = mfem::RAP(&J, this->prolongation.get());
    if (J_extra != nullptr) {
      // adding the extra jacobian, e.g. the consistent tangent of a friction
      // law which is not part of the problem jacobian: it is reduced with
      // the same elimination operator and added to the reduced jacobian. The
      // extra jacobian is a local sparse matrix sharing the row partitioning
      // of the problem jacobian and must be finalized
      mfem::HypreParMatrix J_extra_hypre(J.GetComm(), J.GetGlobalNumRows(),
                                         J.GetRowStarts(), J_extra);
      auto* J_extra_red = mfem::RAP(&J_extra_hypre, this->prolongation.get());
      auto* sum = mfem::ParAdd(Jred, J_extra_red);
      delete J_extra_red;
      delete Jred;
      Jred = sum;
    }
    // the rows associated with the slaved degrees of freedom are zero
    // rows, replaced by identity rows so that the system remains square
    // and nonsingular
    Jred->EliminateZeroRows();
    Jred->CopyRowStarts();
    Jred->CopyColStarts();
    this->reduced_jacobian_parallel.reset(Jred);
    return this->reduced_jacobian_parallel.get();
  }  // end of reducedJacobianParallel

  void ConstraintEnforcement::prepareProjector(
      const mfem::Operator& oper) noexcept {
    mfem::Array<mfem::Eliminator*> eliminator_ptrs;
    for (const auto& e : this->eliminators) {
      eliminator_ptrs.Append(e.get());
    }
    this->projector =
        std::make_unique<mfem::EliminationProjection>(oper, eliminator_ptrs);
    // the cached projection is assembled from the projector: it is dropped
    // whenever the projector is (re)built
    this->assembled_projection.reset();
  }  // end of prepareProjector

  mfem::SparseMatrix& ConstraintEnforcement::assembledProjection()
      const noexcept {
    if (!this->assembled_projection) {
      this->assembled_projection.reset(this->projector->AssembleExact());
    }
    return *this->assembled_projection;
  }  // end of assembledProjection

  bool ConstraintEnforcement::buildProlongation(
      Context& ctx,
      const FiniteElementDiscretization& fed,
      MPI_Comm comm) noexcept {
    const auto N = this->N;
    const auto rank = getMPIRank(comm);
    const auto size = getMPISize(comm);
    const auto& fespace = fed.getFiniteElementSpace<true>();
    const auto offset = fespace.GetMyTDofOffset();
    // expressions of the degrees of freedom slaved by the coarse couplings
    auto slaved = std::map<int, std::map<HYPRE_BigInt, real>>{};
    // degrees of freedom involved in the coarse couplings
    auto coupled = std::set<int>{};
    auto success = true;
    // states if the projection of a coarse row vanished identically on some
    // process, which makes the slaved degree of freedom undetermined
    auto degenerate = false;
    this->coarse_couplings.clear();
    // the cached parallel matrices of the extra rows path are built from the
    // prolongation, rebuilt below: see buildTieMatrices and issue #572
    this->multiplier_matrix_parallel.reset();
    this->scaled_rows.reset();
    this->scaled_rows_transpose.reset();
    this->weighted_square.reset();
    this->scaled_stiffnesses.SetSize(0);
    this->coupled_matrices_built = false;
    for (const auto* const constraint : this->constraints_order) {
      const auto* const row = constraint->getCoarseRow().get();
      if (row == nullptr) {
        continue;
      }
      // constraints enforced by Lagrange multipliers tie the processes by
      // tie rows, see synthesiseExtraRows and issue #572: slaving a degree of
      // freedom would enforce the tie twice
      if (constraint->getStrategy() == Strategy::LagrangeMultipliers) {
        continue;
      }
      // the quantity `b u` must take the same value on all the processes. The
      // reference process is the first one which has constrained degrees of
      // freedom. Once the local constraints are eliminated, `b u` is equal to
      // `a u`, where `a` only involves primary degrees of freedom
      const auto is_concerned = row->RowSize(0) != 0;
      const auto candidate = is_concerned ? rank : size;
      auto root = int{};
      MPI_Allreduce(&candidate, &root, 1, MPI_INT, MPI_MIN, comm);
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
        if ((a[i] != 0.) && (!coupled.insert(i).second)) {
          success = false;
        }
      }
      // expression of `b u` on the reference process
      auto dofs = std::vector<HYPRE_BigInt>{};
      auto values = std::vector<real>{};
      if (rank == root) {
        for (int i = 0; i != N; ++i) {
          if (a[i] != 0.) {
            dofs.push_back(offset + i);
            values.push_back(a[i]);
          }
        }
      }
      auto n = static_cast<int>(dofs.size());
      MPI_Bcast(&n, 1, MPI_INT, root, comm);
      dofs.resize(n);
      values.resize(n);
      MPI_Bcast(dofs.data(), n, HYPRE_MPI_BIG_INT, root, comm);
      MPI_Bcast(values.data(), n, mfem::MPITypeMap<real>::mpi_type, root, comm);
      auto coupling = CoarseCoupling{.row = row, .root = root};
      if ((is_concerned) && (rank != root)) {
        // slaving the degree of freedom associated with the largest entry
        int s = 0;
        for (int i = 1; i != N; ++i) {
          if (std::abs(a[i]) > std::abs(a[s])) {
            s = i;
          }
        }
        if (a[s] == 0.) {
          // the projection of the coarse row vanishes identically on this
          // process: the local elimination annihilates the constraint, so no
          // degree of freedom can be slaved. Building the prolongation would
          // introduce NaN entries: the build is refused
          degenerate = true;
          success = false;
        } else {
          auto& expression = slaved[s];
          for (int i = 0; i != N; ++i) {
            if ((i != s) && (a[i] != 0.)) {
              expression[offset + i] -= a[i] / a[s];
            }
          }
          for (int i = 0; i != n; ++i) {
            expression[dofs[i]] += values[i] / a[s];
          }
          coupling.slaved_dof = s;
          coupling.slaved_entry = a[s];
        }
      }
      this->coarse_couplings.push_back(coupling);
    }
    if (!isTrueOnAllProcesses(comm, success)) {
      // the data are incomplete: they must be built again by the next
      // resolution
      this->built = false;
      // the degenerate flag must be synchronized, else the processes would
      // report different error messages
      auto any_degenerate = degenerate ? 1 : 0;
      MPI_Allreduce(MPI_IN_PLACE, &any_degenerate, 1, MPI_INT, MPI_MAX, comm);
      std::ignore = ctx.registerErrorMessage(
          any_degenerate == 0
              ? "ConstraintEnforcement::buildProlongation: the constraints "
                "which tie several processes must not share degrees of "
                "freedom"
              : "ConstraintEnforcement::buildProlongation: the projection of "
                "a constraint which ties several processes vanishes "
                "identically on one process, so the degree of freedom to "
                "slave is undetermined");
      return false;
    }
    // `P` is the local elimination, in which the degrees of freedom slaved by
    // the coarse couplings are replaced by their expressions
    auto& P_local = this->assembledProjection();
    auto row_offsets = std::vector<int>{0};
    auto columns = std::vector<HYPRE_BigInt>{};
    auto entries = std::vector<real>{};
    for (int i = 0; i != N; ++i) {
      auto row = std::map<HYPRE_BigInt, real>{};
      for (int j = 0; j != P_local.RowSize(i); ++j) {
        const auto column = P_local.GetRowColumns(i)[j];
        const auto v = P_local.GetRowEntries(i)[j];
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
    // the multiplier rows are lifted by the processor-local elimination in the
    // fast path of assembleCoupledSystemParallel. This is not sufficient if a
    // row involves a degree of freedom slaved by a coarse coupling: its lifted
    // row then acts on the degrees of freedom of the reference process. The
    // path of the extra rows, which relies on the prolongation, is used
    if (!this->has_remote_columns) {
      auto coupled_rows = false;
      const auto& M = this->multiplier_matrix;
      for (int r = 0; r != M.Height(); ++r) {
        for (int j = 0; j != M.RowSize(r); ++j) {
          const auto i = M.GetRowColumns(r)[j];
          for (int k = 0; k != P_local.RowSize(i); ++k) {
            coupled_rows |= slaved.contains(P_local.GetRowColumns(i)[k]);
          }
        }
      }
      this->has_remote_columns = isTrueOnAnyProcess(comm, coupled_rows);
    }
    this->prolongation = std::make_unique<mfem::HypreParMatrix>(
        comm, N, fespace.GlobalTrueVSize(), fespace.GlobalTrueVSize(),
        row_offsets.data(), columns.data(), entries.data(),
        fespace.GetTrueDofOffsets(), fespace.GetTrueDofOffsets());
    // the parallel multiplier matrix and the lifted rows are built now: they
    // depend on the prolongation built above and on the multiplier matrix,
    // and they are needed by the multiplier action and by the coupled KKT
    // assembly, which both follow, see issue #572. The build is collective,
    // as this method is
    if (this->has_remote_columns && !this->buildTieMatrices(comm)) {
      this->built = false;
      return false;
    }
    // the coupled system is singular if a constraint enforced by Lagrange
    // multipliers only acts on the degrees of freedom slaved by the
    // constraints enforced by elimination, see the same check in `build` for
    // the sequential computations
    auto independent = true;
    const auto R = this->multiplier_matrix.Height();
    auto lifted_norms = mfem::Vector(R);
    lifted_norms = 0.0;
    if (this->has_remote_columns) {
      const auto B = std::unique_ptr<mfem::HypreParMatrix>{mfem::ParMult(
          this->multiplier_matrix_parallel.get(), this->prolongation.get())};
      auto ones = mfem::Vector(N);
      ones = 1.0;
      B->AbsMult(1.0, ones, 0.0, lifted_norms);
    } else if (R != 0) {
      const auto B = std::unique_ptr<mfem::SparseMatrix>{
          mfem::Mult(this->multiplier_matrix, P_local)};
      for (int r = 0; r != R; ++r) {
        lifted_norms[r] = B->GetRowNorml1(r);
      }
    }
    for (int r = 0; r != R; ++r) {
      independent = independent && !(lifted_norms[r] <
                                     1.0e-10 * this->multiplier_row_norms[r]);
    }
    if (!isTrueOnAllProcesses(comm, independent)) {
      this->built = false;
      return ctx.registerErrorMessage(
          "ConstraintEnforcement::buildProlongation: a constraint enforced by "
          "Lagrange multipliers is not independent of the constraints enforced "
          "by elimination");
    }
    return true;
  }  // end of buildProlongation
  bool ConstraintEnforcement::buildTieMatrices(MPI_Comm comm) const noexcept {
    if (this->coupled_matrices_built) {
      return true;
    }
    if (this->prolongation == nullptr) {
      return false;
    }
    const auto R = this->multiplier_matrix.Height();
    auto rank = 0;
    auto nranks = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &nranks);
    // global numbering of the multiplier rows: the rows of each process are
    // contiguous in process order
    auto local_rows = std::vector<int>(nranks, 0);
    MPI_Allgather(&R, 1, mpi_type<int>, local_rows.data(), 1, mpi_type<int>,
                  comm);
    auto row_offsets = std::vector<HYPRE_BigInt>(nranks + 1, 0);
    for (auto p = 0; p != nranks; ++p) {
      row_offsets[p + 1] = row_offsets[p] + local_rows[p];
    }
    // the diagonal block is the multiplier matrix and the off-diagonal block
    // the remote columns of the extra rows, numbered in the global true dof
    // numbering and remapped by the column map, which is stored in the
    // enforcement because it is borrowed by the parallel matrix
    auto* const diag = new mfem::SparseMatrix(this->multiplier_matrix);
    auto col_set = std::set<HYPRE_BigInt>{};
    for (const auto& extra : this->extra_rows) {
      if (extra.row == -1) {
        continue;
      }
      for (int j = 0; j != extra.remote_columns.Size(); ++j) {
        col_set.insert(extra.remote_columns[j]);
      }
    }
    this->tie_col_map.assign(col_set.begin(), col_set.end());
    auto* const offd =
        new mfem::SparseMatrix(R, static_cast<int>(this->tie_col_map.size()));
    for (const auto& extra : this->extra_rows) {
      if (extra.row == -1) {
        continue;
      }
      for (int j = 0; j != extra.remote_columns.Size(); ++j) {
        const auto pos = static_cast<int>(
            std::lower_bound(this->tie_col_map.begin(), this->tie_col_map.end(),
                             extra.remote_columns[j]) -
            this->tie_col_map.begin());
        offd->Add(extra.row, pos, extra.remote_entries[j]);
      }
    }
    diag->Finalize();
    offd->Finalize();
    HYPRE_BigInt my_rows[2] = {row_offsets[rank], row_offsets[rank + 1]};
    HYPRE_BigInt my_cols[2] = {this->true_dof_offsets[rank],
                               this->true_dof_offsets[rank + 1]};
    this->multiplier_matrix_parallel.reset(new mfem::HypreParMatrix(
        comm, row_offsets[nranks], this->true_dof_offsets[nranks], my_rows,
        my_cols, diag, offd, this->tie_col_map.data(), true));
    // the scaled and weighted matrices derived from the parallel multiplier
    // matrix depend on the characteristic stiffnesses of the multiplier rows
    // and are built separately, see buildWeightedCoupledMatrices: they are
    // invalidated here, along with the stiffness snapshot
    this->scaled_rows.reset();
    this->scaled_rows_transpose.reset();
    this->weighted_square.reset();
    this->scaled_stiffnesses.SetSize(0);
    this->coupled_matrices_built = true;
    return true;
  }  // end of buildTieMatrices

  bool ConstraintEnforcement::buildWeightedCoupledMatrices(
      MPI_Comm comm) const noexcept {
    const auto R = this->multiplier_matrix.Height();
    // the matrices are rebuilt only when the characteristic stiffnesses of
    // the multiplier rows differ from the ones they were built with. The two
    // sizes are checked: std::equal reads R elements from the stiffness
    // vector without checking its own size, see the A7 audit finding. The
    // stiffnesses are the ones of the rows owned by this process: they may
    // change on some processes only, and a process owning no row never sees
    // any change. As the build is collective, the decision must be the same
    // on all the processes
    const auto up_to_date =
        (this->scaled_rows != nullptr) && (this->weighted_square != nullptr) &&
        (this->scaled_stiffnesses.Size() == R) &&
        (this->multiplier_row_stiffnesses.Size() == R) &&
        std::equal(this->scaled_stiffnesses.GetData(),
                   this->scaled_stiffnesses.GetData() + R,
                   this->multiplier_row_stiffnesses.GetData());
    if (!isTrueOnAnyProcess(comm, !up_to_date)) {
      return true;
    }
    if (this->multiplier_matrix_parallel == nullptr) {
      return false;
    }
    auto rank = 0;
    auto nranks = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &nranks);
    // global numbering of the multiplier rows: the rows of each process are
    // contiguous in process order, as in buildTieMatrices
    auto local_rows = std::vector<int>(nranks, 0);
    MPI_Allgather(&R, 1, mpi_type<int>, local_rows.data(), 1, mpi_type<int>,
                  comm);
    auto row_offsets = std::vector<HYPRE_BigInt>(nranks + 1, 0);
    for (auto p = 0; p != nranks; ++p) {
      row_offsets[p + 1] = row_offsets[p] + local_rows[p];
    }
    HYPRE_BigInt my_rows[2] = {row_offsets[rank], row_offsets[rank + 1]};
    HYPRE_BigInt my_cols[2] = {this->true_dof_offsets[rank],
                               this->true_dof_offsets[rank + 1]};
    auto csr_col = [](const hypre_CSRMatrix* csr, int k) -> HYPRE_BigInt {
      // the column array is big_j when hypre is built with big integers and j
      // otherwise: exactly one of them is non-null
      if (csr->big_j != nullptr) {
        return static_cast<HYPRE_BigInt>(csr->big_j[k]);
      }
      return static_cast<HYPRE_BigInt>(csr->j[k]);
    };
    // row-scaled copy of the parallel multiplier matrix: each process scales
    // its own rows with its own factors, so that the remote columns of a row
    // carry the scale of the process owning the row, which is what the (2, 1)
    // block of the coupled system needs, see issue #577
    auto scaled_multiplier = [&](const std::function<real(int)>& q) {
      this->multiplier_matrix_parallel->HostRead();
      auto* const par =
          static_cast<hypre_ParCSRMatrix*>(*this->multiplier_matrix_parallel);
      auto* const diag = hypre_ParCSRMatrixDiag(par);
      auto* const offd = hypre_ParCSRMatrixOffd(par);
      auto* const d_ptr =
          new mfem::SparseMatrix(R, static_cast<int>(my_cols[1] - my_cols[0]));
      for (int i = 0; i != diag->num_rows; ++i) {
        for (int k = diag->i[i]; k != diag->i[i + 1]; ++k) {
          d_ptr->Add(i, static_cast<int>(csr_col(diag, k)),
                     q(i) * diag->data[k]);
        }
      }
      d_ptr->Finalize();
      const auto ncols = static_cast<int>(this->tie_col_map.size());
      auto* const o_ptr = new mfem::SparseMatrix(R, ncols);
      if ((offd != nullptr) && (ncols != 0)) {
        for (int i = 0; i != offd->num_rows; ++i) {
          for (int k = offd->i[i]; k != offd->i[i + 1]; ++k) {
            // the columns of the off-diagonal block are indices into the
            // column map: they are copied as is
            o_ptr->Add(i, static_cast<int>(csr_col(offd, k)),
                       q(i) * offd->data[k]);
          }
        }
      }
      o_ptr->Finalize();
      // the blocks have been copied into the scaled matrix: the host access
      // on the parallel multiplier matrix is released, as it is paired with
      // the HostRead above, see the A14 audit finding
      this->multiplier_matrix_parallel->HypreRead();
      return std::unique_ptr<mfem::HypreParMatrix>(new mfem::HypreParMatrix(
          comm, row_offsets[nranks], this->true_dof_offsets[nranks], my_rows,
          my_cols, d_ptr, o_ptr, this->tie_col_map.data(), true));
    };
    // the coupling rows are scaled by the row scale factors and the square
    // by the square roots of the characteristic stiffnesses divided by the
    // row norms, so that the square reads sum_r w_r B_r B_r^T with the row
    // weights of the sequential assembly, getMultiplierRowWeight
    auto scaled = scaled_multiplier(
        [this](const int row) { return this->getMultiplierRowScale(row); });
    auto weighted = scaled_multiplier([this](const int row) {
      const auto k = this->multiplier_row_stiffnesses[row];
      const auto n = this->multiplier_row_norms[row];
      return std::sqrt(k) / n;
    });
    this->scaled_rows.reset(
        mfem::ParMult(scaled.get(), this->prolongation.get()));
    this->scaled_rows_transpose.reset(this->scaled_rows->Transpose());
    auto* const weighted_rows =
        mfem::ParMult(weighted.get(), this->prolongation.get());
    auto* const weighted_rows_transpose = weighted_rows->Transpose();
    this->weighted_square.reset(
        mfem::ParMult(weighted_rows_transpose, weighted_rows));
    delete weighted_rows_transpose;
    delete weighted_rows;
    this->scaled_stiffnesses.SetSize(R);
    for (int row = 0; row != R; ++row) {
      this->scaled_stiffnesses[row] = this->multiplier_row_stiffnesses[row];
    }
    return true;
  }  // end of buildWeightedCoupledMatrices
  OptionalReference<mfem::HypreParMatrix>
  ConstraintEnforcement::assembleCoupledSystemParallel(
      Context& ctx,
      const mfem::HypreParMatrix& reduced,
      const mfem::Vector& r_p,
      const mfem::Vector& u,
      mfem::Vector& b,
      const mfem::Vector* coupling_estimate,
      const bool with_friction) const noexcept {
    // NOTE: the coupled operator is not cached: it depends on the current
    // estimate of the unknowns and is assembled again at each call
    const auto N = static_cast<int>(r_p.Size());
    const auto R = this->multiplier_matrix.Height();
    // the interior point friction unknowns of this process (issue #599,
    // scope 1): they follow the multiplier rows of the process in the
    // interleaved ordering. The prediction excludes them, as the sequential
    // prediction uses the base coupled system
    const auto F =
        with_friction
            ? static_cast<int>(this->interiorPointFrictionUnknownCount())
            : 0;
    const auto comm = reduced.GetComm();
    const auto rank = getMPIRank(comm);
    const auto size = getMPISize(comm);

    // the multiplier rows are interleaved with the degrees of freedom of the
    // process owning them: the global row and column space of the coupled
    // system is ordered as [process 0 degrees of freedom][process 0 multiplier
    // rows][process 1 degrees of freedom][process 1 multiplier rows] ..., so
    // that each process owns a contiguous range, as required by
    // mfem::HypreParMatrix. part[p] is the first global row and column owned
    // by process p
    auto local_rows = std::vector<int>(size, 0);
    MPI_Allgather(&R, 1, mpi_type<int>, local_rows.data(), 1, mpi_type<int>,
                  comm);
    // the friction unknown counts of each process: the layout is consistent
    // even when a process carries no friction unknown (its count is zero)
    auto local_friction = std::vector<int>(size, 0);
    MPI_Allgather(&F, 1, mpi_type<int>, local_friction.data(), 1, mpi_type<int>,
                  comm);
    auto part = std::vector<HYPRE_BigInt>(size + 1, 0);
    for (int p = 0; p != size; ++p) {
      part[p + 1] = part[p] + static_cast<HYPRE_BigInt>(local_rows[p] +
                                                        local_friction[p]);
    }
    for (int p = 0; p != size; ++p) {
      part[p] += this->true_dof_offsets[p];
    }
    part[size] = reduced.GetGlobalNumRows() + part[size];
    // the matrix constructors expect the 2-element local partitioning
    HYPRE_BigInt my_part[2] = {part[rank], part[rank + 1]};
    // global numbering of the multiplier rows in the cached parallel matrices
    // of the extra rows path: the rows of each process are contiguous in
    // process order and the friction unknowns are not part of this space
    // (buildTieMatrices), so it differs from the interleaved numbering of the
    // coupled system as soon as one process carries a friction unknown
    auto row_offsets = std::vector<HYPRE_BigInt>(size + 1, 0);
    for (int p = 0; p != size; ++p) {
      row_offsets[p + 1] = row_offsets[p] + local_rows[p];
    }

    // B = M P, the multiplier constraints expressed in the primary unknowns.
    // Fast path, no remote column: P is the processor-local projection
    // operator of the elimination. The columns of the multiplier rows are
    // processor-local and P is processor-local, hence B is processor-local.
    // Extra rows path, see issue #572: the multiplier matrix carries the
    // remote columns of the extra rows, hence B is built with the global
    // prolongation, the same operator as the reduced jacobian, and cached: it
    // does not depend on the current estimate of the unknowns
    std::unique_ptr<mfem::SparseMatrix> B;
    if (!this->has_remote_columns) {
      B.reset(mfem::Mult(this->multiplier_matrix, this->assembledProjection()));
    } else {
      if (!this->buildTieMatrices(comm)) {
        return {};
      }
      if (!this->buildWeightedCoupledMatrices(comm)) {
        return {};
      }
    }

    // extracting the diagonal and off-diagonal blocks of the reduced jacobian:
    // the diagonal block is stored in the local true dof numbering and the
    // off-diagonal block in the global true dof numbering, through the column
    // map
    reduced.HostRead();
    auto* parcsr = static_cast<hypre_ParCSRMatrix*>(reduced);
    auto* diag_csr = hypre_ParCSRMatrixDiag(parcsr);
    auto* offd_csr = hypre_ParCSRMatrixOffd(parcsr);
    auto* col_map = hypre_ParCSRMatrixColMapOffd(parcsr);
    auto csr_col = [](const hypre_CSRMatrix* csr, int k) -> HYPRE_BigInt {
      // the column array is big_j when hypre is built with big integers and j
      // otherwise: exactly one of them is non-null
      if (csr->big_j != nullptr) {
        return static_cast<HYPRE_BigInt>(csr->big_j[k]);
      }
      return static_cast<HYPRE_BigInt>(csr->j[k]);
    };
    // blocks of a cached parallel matrix of the extra rows path: same
    // extraction as for the reduced jacobian
    auto blocks_of = [&](const mfem::HypreParMatrix& oper,
                         hypre_CSRMatrix*& diag, hypre_CSRMatrix*& offd,
                         HYPRE_BigInt*& cmap) noexcept {
      oper.HostRead();
      auto* const par = static_cast<hypre_ParCSRMatrix*>(oper);
      diag = hypre_ParCSRMatrixDiag(par);
      offd = hypre_ParCSRMatrixOffd(par);
      cmap = hypre_ParCSRMatrixColMapOffd(par);
    };
    // blocks of the cached parallel matrices of the extra rows path: they are
    // extracted once, the diagonal blocks feeding the local diagonal block of
    // the coupled system and the off-diagonal blocks feeding the local
    // off-diagonal block. HostRead is paired with the HypreRead calls made
    // after the off-diagonal block has been assembled
    hypre_CSRMatrix *square_diag = nullptr, *square_offd = nullptr;
    HYPRE_BigInt* square_cmap = nullptr;
    hypre_CSRMatrix *rows_diag = nullptr, *rows_offd = nullptr;
    HYPRE_BigInt* rows_cmap = nullptr;
    hypre_CSRMatrix* rows_t_offd = nullptr;
    HYPRE_BigInt* rows_t_cmap = nullptr;
    if (this->has_remote_columns) {
      blocks_of(*this->weighted_square, square_diag, square_offd, square_cmap);
      blocks_of(*this->scaled_rows, rows_diag, rows_offd, rows_cmap);
      // only the off-diagonal block of the transpose of the scaled rows is
      // used: its diagonal block is the transpose of the diagonal block of
      // the scaled rows
      hypre_CSRMatrix* rows_t_diag = nullptr;
      blocks_of(*this->scaled_rows_transpose, rows_t_diag, rows_t_offd,
                rows_t_cmap);
    }

    // the local diagonal block of the coupled system: the diagonal block of
    // the reduced jacobian, extended by the multiplier rows. D and O are
    // heap-allocated and their ownership is transferred to the coupled
    // operator (own_diag_offd = true): the 8-argument constructor deep-copies
    // nothing in that mode and skips the sync-back that would otherwise tie
    // the block memory to these local objects, which are destroyed when this
    // function returns while the coupled operator outlives it
    auto* D_ptr = new mfem::SparseMatrix(N + R + F, N + R + F);
    auto& D = *D_ptr;
    for (int i = 0; i != N; ++i) {
      for (int k = diag_csr->i[i]; k != diag_csr->i[i + 1]; ++k) {
        D.Add(i, static_cast<int>(csr_col(diag_csr, k)), diag_csr->data[k]);
      }
    }
    if (!this->has_remote_columns) {
      // (1, 1) block: += B^T W B, (1, 2) block: S B^T and (2, 1) block: S B,
      // the multiplier rows being weighted and scaled exactly as in the
      // sequential assembly (assembleCoupledSystem), so that the parallel and
      // sequential Newton directions and conditioning match
      for (int row = 0; row != R; ++row) {
        const auto w = this->getMultiplierRowWeight(row);
        const auto s = this->getMultiplierRowScale(row);
        const auto row_size = B->RowSize(row);
        for (int j = 0; j != row_size; ++j) {
          const auto col = B->GetRowColumns(row)[j];
          const auto v = B->GetRowEntries(row)[j];
          D.Add(col, N + row, s * v);
          D.Add(N + row, col, s * v);
          // direct access to the entries of the row `col`, as in the
          // sequential assembly
          D.SetColPtr(col);
          for (int k = 0; k != row_size; ++k) {
            D._Add_(B->GetRowColumns(row)[k], w * v * B->GetRowEntries(row)[k]);
          }
          D.ClearColPtr();
        }
      }
    } else {
      // (1, 1) block: += B^T W B, the diagonal block of the weighted square:
      // the square is built from the rows scaled by the square roots of the
      // characteristic stiffnesses divided by the row norms, see
      // buildWeightedCoupledMatrices
      for (int i = 0; i != N; ++i) {
        D.SetColPtr(i);
        for (int k = square_diag->i[i]; k != square_diag->i[i + 1]; ++k) {
          D._Add_(static_cast<int>(csr_col(square_diag, k)),
                  square_diag->data[k]);
        }
        D.ClearColPtr();
      }
      // (1, 2) block: S B^T and (2, 1) block: S B, the diagonal block of the
      // scaled rows: its transpose is the diagonal block of the transpose of
      // the scaled rows, hence it is not extracted again
      for (int row = 0; row != R; ++row) {
        for (int k = rows_diag->i[row]; k != rows_diag->i[row + 1]; ++k) {
          const auto col = static_cast<int>(csr_col(rows_diag, k));
          const auto v = rows_diag->data[k];
          D.Add(col, N + row, v);
          D.Add(N + row, col, v);
        }
      }
    }
    // (1, 1) block: += P^T H P, H the curvature term of the consistent
    // linearization of the constraints enforced by Lagrange multipliers, see
    // assembleCoupledSystem and assembleCurvatureHessian. The term is
    // processor-local: the rows of the constraints which provide it act on
    // the degrees of freedom of this process, hence the local projection
    // operator of the elimination reduces it. The degrees of freedom slaved
    // by a coarse coupling are excluded: their rows of the reduced jacobian
    // are identity rows, see EliminateZeroRows, and the curvature term would
    // spoil them, quasi-Newton fallback for these degrees of freedom
    // The curvature is evaluated at the coupling estimate, as the friction
    // coupling below: the prediction passes its increment, not the position
    // of the nodes, as `u`, issue #595
    if (const auto H = this->assembleCurvatureHessian(
            (coupling_estimate != nullptr) ? *coupling_estimate : u)) {
      auto slaved = std::set<int>{};
      for (const auto& coupling : this->coarse_couplings) {
        if (coupling.slaved_dof != -1) {
          slaved.insert(coupling.slaved_dof);
        }
      }
      auto& P = this->assembledProjection();
      auto* PtH = mfem::TransposeMult(P, *H);
      auto* Hr = mfem::Mult(*PtH, P);
      delete PtH;
      for (int i = 0; i != N; ++i) {
        if (slaved.count(i) != 0) {
          continue;
        }
        for (int j = 0; j != Hr->RowSize(i); ++j) {
          const auto col = Hr->GetRowColumns(i)[j];
          if (slaved.count(col) != 0) {
            continue;
          }
          D.Add(i, col, Hr->GetRowEntries(i)[j]);
        }
      }
      delete Hr;
    }
    // (1, 2) block: the coupling of the friction loads to the normal contact
    // multipliers, J_uc^f of the variant 5 linearization of R5.03.52, the
    // mirror of the sequential assembly (assembleCoupledSystem): a slipping
    // node carries the load mu P tau, P being the normal multiplier of its
    // exposed row, and the u-rows of the coupled system must see this
    // dependence, else the inner Newton iteration converges only linearly at
    // the friction front — the (1, 1) slip tangent vanishing identically in
    // two space dimensions. The entries are local: a contact row acts only on
    // the degrees of freedom owned by the process which exposes it,
    // buildNormalConstraints skipping the nodes it does not own, hence no
    // off-diagonal entry is needed, even on the extra rows path. The coupling
    // depends on the current estimate of the unknowns, the slip direction
    // being evaluated live, hence it is not cached. The lift is the local
    // projection operator of the elimination, as for the curvature term above:
    // in parallel computations all the local degrees of freedom are primary,
    // and the columns of the coupling are the degrees of freedom of the rows
    // themselves. The degrees of freedom slaved by a coarse coupling are
    // excluded, as for the curvature term: their u-rows of the coupled system
    // are identity rows. This block carries no collective call: the records,
    // the multipliers and the rows are processor-local. The coupling is
    // stripped from the essential degrees of freedom, as the friction
    // residual is (ConstrainedNewtonSolver::computeResidual) and as the
    // essential rows and columns are from the friction tangent
    // (getJacobian): in parallel computations the residual of an essential
    // degree of freedom is zeroed, else the coupled system would be
    // inconsistent with the residual at the columns fixed by the Dirichlet
    // boundary conditions. The block itself is built by
    // buildRecordFrictionCoupling and skipped when it vanishes, e.g. during
    // the compression phases, where no node slips. The slip direction is
    // evaluated at the coupling estimate, which the prediction sets to the
    // beginning-of-step state, see finding 6.1 of the audit of the
    // RigidBodyContact code
    auto essential = std::set<int>{};
    for (const auto d : this->essential_dofs) {
      essential.insert(static_cast<int>(d));
    }
    // the degrees of freedom slaved by a coarse coupling do not depend on
    // the record: the set is built once
    auto slaved = std::set<int>{};
    for (const auto& coarse : this->coarse_couplings) {
      if (coarse.slaved_dof != -1) {
        slaved.insert(coarse.slaved_dof);
      }
    }
    const auto& coupling_pt =
        (coupling_estimate != nullptr) ? *coupling_estimate : u;
    for (const auto& record : this->multiplier_records) {
      auto coupling = mfem::SparseMatrix{};
      if (!this->buildRecordFrictionCoupling(record, coupling_pt, coupling)) {
        continue;
      }
      auto& P = this->assembledProjection();
      auto* const coupling_p = mfem::Mult(coupling, P);
      for (int row = 0; row != coupling.Height(); ++row) {
        const auto s = this->getMultiplierRowScale(record.row_offset + row);
        for (int k = 0; k != coupling_p->RowSize(row); ++k) {
          const auto col = coupling_p->GetRowColumns(row)[k];
          if ((slaved.count(col) != 0) || (essential.count(col) != 0)) {
            continue;
          }
          // (1, 2) only: the law rows do not depend on the friction load
          D.Add(col, N + record.row_offset + row,
                s * coupling_p->GetRowEntries(row)[k]);
        }
      }
      delete coupling_p;
    }
    // the interior point friction blocks (issue #599, scope 1): the friction
    // unknowns follow the multiplier rows of this process, the blocks are
    // processor-local (the candidate rows of a node act on the degrees of
    // freedom of the process owning the node, and the barrier Hessian is
    // block diagonal per row), hence they add no off-diagonal entry. The
    // right-hand side is sized and zeroed here: the records whose friction
    // system cannot be built leave their blocks empty, as in the sequential
    // assembly
    b.SetSize(N + R + F);
    for (int i = N + R; i != N + R + F; ++i) {
      b[i] = 0.0;
    }
    if (F != 0) {
      auto& P = this->assembledProjection();
      auto off = N + R;
      for (const auto& record : this->multiplier_records) {
        std::ignore =
            this->assembleParallelFrictionRecord(ctx, record, u, P, off, D, b);
        off += static_cast<int>(record.ipm_number_of_unknowns);
      }
    }
    D.Finalize();

    // the local off-diagonal block: the off-diagonal entries of the reduced
    // jacobian, remapped from the natural true dof numbering to the
    // interleaved numbering of the coupled system. Fast path: the multiplier
    // rows are processor-local, hence they carry no off-diagonal entry. Extra
    // rows path, see issue #572: the lifted rows carry the remote columns of
    // the extra rows, hence the off-diagonal entries of the lifted rows, of
    // the transpose of the lifted rows and of the lifted square are collected
    // as well, the remote columns being remapped to the interleaved numbering
    // and the remote rows to the interleaved row numbering
    auto owner_of = [&](HYPRE_BigInt col) noexcept {
      // index of the process owning the true dof col, by binary search over
      // the true dof offsets
      auto lo = 0;
      auto hi = size - 1;
      while (lo < hi) {
        const auto mid = (lo + hi + 1) / 2;
        if (this->true_dof_offsets[mid] <= col) {
          lo = mid;
        } else {
          hi = mid - 1;
        }
      }
      return lo;
    };
    auto interleaved_col = [&](HYPRE_BigInt col) noexcept {
      const auto q = owner_of(col);
      return part[q] + (col - this->true_dof_offsets[q]);
    };
    // global numbering of the multiplier rows in the cached parallel matrices
    // of the extra rows path (row_offsets): the columns of the off-diagonal
    // entries of the transpose of the lifted rows are numbered in this space,
    // which does not contain the friction unknowns. They are mapped to the
    // interleaved numbering of the coupled system, in which the rows of the
    // process q follow its true degrees of freedom
    auto owner_of_row = [&](HYPRE_BigInt row) noexcept {
      auto lo = 0;
      auto hi = size - 1;
      while (lo < hi) {
        const auto mid = (lo + hi + 1) / 2;
        if (row_offsets[mid] <= row) {
          lo = mid;
        } else {
          hi = mid - 1;
        }
      }
      return lo;
    };
    auto interleaved_row = [&](HYPRE_BigInt row) noexcept {
      const auto q = owner_of_row(row);
      // the multiplier rows of the process q follow its true degrees of
      // freedom in the interleaved numbering
      const auto n_q =
          this->true_dof_offsets[q + 1] - this->true_dof_offsets[q];
      return part[q] + n_q + (row - row_offsets[q]);
    };
    // off-diagonal entries of the coupled system in the extra rows path:
    // the local row of the coupled system, the interleaved column and the
    // value. The local rows are the degrees of freedom [0, N) and the
    // multiplier rows [N, N + R)
    struct OffdEntry {
      int row;
      HYPRE_BigInt col;
      real value;
    };
    std::vector<OffdEntry> entries;
    std::vector<HYPRE_BigInt> cmap_values;
    if (!this->has_remote_columns) {
      if (col_map != nullptr) {
        cmap_values.reserve(offd_csr->num_nonzeros);
        for (int i = 0; i != N; ++i) {
          for (int k = offd_csr->i[i]; k != offd_csr->i[i + 1]; ++k) {
            cmap_values.push_back(
                interleaved_col(col_map[csr_col(offd_csr, k)]));
          }
        }
      }
    } else {
      // off-diagonal entries of the reduced jacobian: the rows are the
      // degrees of freedom
      if (col_map != nullptr) {
        for (int i = 0; i != N; ++i) {
          for (int k = offd_csr->i[i]; k != offd_csr->i[i + 1]; ++k) {
            entries.push_back({i,
                               interleaved_col(col_map[csr_col(offd_csr, k)]),
                               offd_csr->data[k]});
          }
        }
      }
      // off-diagonal entries of the scaled rows: the rows are the multiplier
      // rows, the columns the remote true degrees of freedom. The entries
      // carry the scale factor of the row owning them, see
      // buildWeightedCoupledMatrices
      for (int row = 0; row != R; ++row) {
        for (int k = rows_offd->i[row]; k != rows_offd->i[row + 1]; ++k) {
          entries.push_back({N + row,
                             interleaved_col(rows_cmap[csr_col(rows_offd, k)]),
                             rows_offd->data[k]});
        }
      }
      // off-diagonal entries of the transpose of the scaled rows: the rows
      // are the degrees of freedom, the columns the remote multiplier rows,
      // whose scale factors are carried by the entries, see
      // buildWeightedCoupledMatrices
      for (int i = 0; i != N; ++i) {
        for (int k = rows_t_offd->i[i]; k != rows_t_offd->i[i + 1]; ++k) {
          entries.push_back(
              {i, interleaved_row(rows_t_cmap[csr_col(rows_t_offd, k)]),
               rows_t_offd->data[k]});
        }
      }
      // off-diagonal entries of the weighted square: the rows are the degrees
      // of freedom, the columns the remote true degrees of freedom
      for (int i = 0; i != N; ++i) {
        for (int k = square_offd->i[i]; k != square_offd->i[i + 1]; ++k) {
          entries.push_back(
              {i, interleaved_col(square_cmap[csr_col(square_offd, k)]),
               square_offd->data[k]});
        }
      }
      for (const auto& e : entries) {
        cmap_values.push_back(e.col);
      }
    }
    std::sort(cmap_values.begin(), cmap_values.end());
    cmap_values.erase(std::unique(cmap_values.begin(), cmap_values.end()),
                      cmap_values.end());
    auto* O_ptr =
        new mfem::SparseMatrix(N + R + F, static_cast<int>(cmap_values.size()));
    auto& O = *O_ptr;
    if (!this->has_remote_columns) {
      if (col_map != nullptr) {
        for (int i = 0; i != N; ++i) {
          for (int k = offd_csr->i[i]; k != offd_csr->i[i + 1]; ++k) {
            const auto ic = interleaved_col(col_map[csr_col(offd_csr, k)]);
            const auto pos = static_cast<int>(
                std::lower_bound(cmap_values.begin(), cmap_values.end(), ic) -
                cmap_values.begin());
            O.Add(i, pos, offd_csr->data[k]);
          }
        }
      }
    } else {
      for (const auto& e : entries) {
        const auto pos = static_cast<int>(
            std::lower_bound(cmap_values.begin(), cmap_values.end(), e.col) -
            cmap_values.begin());
        O.Add(e.row, pos, e.value);
      }
      // the cached matrices have been read: their host access is released
      this->weighted_square->HypreRead();
      this->scaled_rows->HypreRead();
      this->scaled_rows_transpose->HypreRead();
    }
    O.Finalize();
    reduced.HypreRead();

    // right-hand side [-r_p; S (d_M - M u)]: the multiplier rows are violated
    // by the current estimate of the unknowns. The product M u is carried by
    // the parallel multiplier matrix when some row has remote columns, see
    // multiplierAction and issue #572. The multiplier block is scaled by the
    // row scale factor, as in the sequential assembly, so that the constraint
    // rows are well conditioned for the iterative linear solvers
    // b is sized and zeroed in the friction section above (the right-hand
    // side of the friction unknowns is written there as well)
    for (int i = 0; i != N; ++i) {
      b[i] = -r_p[i];
    }
    this->multiplierAction(u, this->work_rows);
    for (int row = 0; row != R; ++row) {
      b[N + row] = this->getMultiplierRowScale(row) *
                   (this->multiplier_rhs[row] - this->work_rows[row]);
    }

    // the column map is borrowed by the coupled operator and must outlive it:
    // it is stored in the enforcement. The previous coupled operator is
    // destroyed before the column map is replaced, so that it never references
    // a destroyed map: moving the map first would free the buffer the previous
    // operator borrows until the reset below, see the A20 audit finding
    this->coupled_operator_parallel.reset();
    this->coupled_cmap = std::move(cmap_values);
    this->coupled_operator_parallel.reset(new mfem::HypreParMatrix(
        comm, part[size], part[size], my_part, my_part, D_ptr, O_ptr,
        this->coupled_cmap.data(), true));
    return this->coupled_operator_parallel.get();
  }  // end of assembleCoupledSystemParallel

  bool ConstraintEnforcement::assembleParallelFrictionRecord(
      Context& ctx,
      const MultiplierRecord& record,
      const mfem::Vector& u,
      const mfem::SparseMatrix& projection,
      int off,
      mfem::SparseMatrix& D,
      mfem::Vector& b) const noexcept {
    if ((record.ipm_number_of_unknowns == 0) || (record.ipm_n_t == 0)) {
      return true;
    }
    const auto* const contact =
        dynamic_cast<const ContactConstraintBase*>(record.constraint);
    if ((contact == nullptr) || (!contact->hasInteriorPointFriction())) {
      return true;
    }
    const auto n_u = static_cast<int>(record.ipm_number_of_unknowns);
    const auto n_t = record.ipm_n_t;
    // the candidate rows: the barrier equations are laid out per candidate
    // row, as in the constraint state
    const auto* const candidate =
        record.constraint->getCandidateConstraintMatrix().get();
    const auto n_rows =
        (candidate != nullptr) ? candidate->Height() : record.number_of_rows;
    // the rows and the loads are indexed by the local true dof numbering:
    // this->N is the local true vsize in parallel computations
    auto rows = mfem::SparseMatrix{n_u, this->N};
    auto loads = mfem::SparseMatrix{this->N, n_u};
    auto hessian = mfem::SparseMatrix{n_u, n_u};
    auto rhs = mfem::Vector(static_cast<int>(n_rows) * static_cast<int>(n_t));
    if (!contact->buildInteriorPointFrictionSystem(ctx, u, rows, loads, hessian,
                                                   rhs)) {
      // the failure is registered by the constraint: the friction blocks
      // are left empty and the resolution fails on the residual, as in the
      // sequential assembly
      return false;
    }
    // the matrices accumulated by the constraint are finalized before being
    // read by the products
    rows.Finalize();
    loads.Finalize();
    // (3, 1): the slip rows, lifted to the primary space by the local
    // projection operator: the candidate rows of a node act on the degrees
    // of freedom of the process owning the node, hence no remote column, on
    // the fast path and on the extra rows path alike (see the header)
    auto* const rows_p = mfem::Mult(rows, projection);
    for (int j = 0; j < rows_p->Height(); ++j) {
      for (int k = 0; k < rows_p->RowSize(j); ++k) {
        D.Add(off + j, rows_p->GetRowColumns(j)[k],
              rows_p->GetRowEntries(j)[k]);
      }
    }
    delete rows_p;
    // (1, 3): the loads, lifted to the primary space: the friction forces
    // enter the residual as the loads of the structure
    auto* const loads_p = mfem::TransposeMult(projection, loads);
    for (int i = 0; i != loads_p->Height(); ++i) {
      for (int k = 0; k < loads_p->RowSize(i); ++k) {
        D.Add(i, off + loads_p->GetRowColumns(i)[k],
              loads_p->GetRowEntries(i)[k]);
      }
    }
    delete loads_p;
    // (3, 3): the barrier Hessian, symmetric positive definite at the
    // interior of the balls and block diagonal per row: the entries are
    // read row major, the zero entries of the block diagonal not being
    // stored
    hessian.Finalize();
    const auto* h_rows = hessian.GetI();
    const auto* h_cols = hessian.GetJ();
    const auto* h_vals = hessian.GetData();
    for (int j1 = 0; j1 != n_u; ++j1) {
      for (int e = h_rows[j1]; e != h_rows[j1 + 1]; ++e) {
        D.Add(off + j1, off + h_cols[e], h_vals[e]);
      }
    }
    // the friction rows of the right-hand side: -E2, in the convention of
    // the multiplier rows: the barrier equations are enforced at the
    // updated iterate. The unknown j is the block (active row, k)
    for (int j = 0; j != n_u; ++j) {
      const auto r = record.ipm_active_rows[static_cast<std::size_t>(j) / n_t];
      const auto k = static_cast<std::size_t>(j) % n_t;
      b[off + j] = -rhs[static_cast<std::size_t>(r) * n_t + k];
    }
    return true;
  }  // end of assembleParallelFrictionRecord

#endif /* MFEM_USE_MPI */

  bool ConstraintEnforcement::synthesiseExtraRows(
      Context& ctx,
      const std::vector<std::unique_ptr<AbstractConstraint>>&
          constraints) noexcept {
    this->extra_rows.clear();
    this->has_remote_columns = false;
#ifdef MFEM_USE_MPI
    const auto comm = this->tie_comm;
    auto rank = 0;
    auto size = 1;
    if (this->parallel) {
      MPI_Comm_rank(comm, &rank);
      MPI_Comm_size(comm, &size);
    }
    // offset of the local true dofs in the global true dof numbering and end
    // of the global numbering: in sequential computations, the global and
    // the local numberings are merged
    auto offset = 0LL;
    if (this->parallel) {
      offset = static_cast<long long>(this->true_dof_offsets[rank]);
    }
    const auto global_end =
        this->parallel ? static_cast<long long>(this->true_dof_offsets.back())
                       : static_cast<long long>(this->N);
#else
    const auto rank = 0;
    const auto offset = 0LL;
    const auto global_end = static_cast<long long>(this->N);
#endif /* MFEM_USE_MPI */
    // row numbering of `multiplier_matrix`: the rows of each constraint
    // enforced by Lagrange multipliers, followed by the extra rows of this
    // constraint owned by this process: the tie row, then the global rows in
    // the order in which they are emitted. `build` appends the rows in this
    // order, see issue #572
    auto row = 0;
    auto error_dofs = false;
    auto error_size = false;
    auto error_columns = false;
    auto error_degenerate = false;
    for (const auto& c : constraints) {
      if (c->getStrategy() != Strategy::LagrangeMultipliers) {
        continue;
      }
      const auto& B = c->getConstraintMatrix();
      // number of extra rows of this constraint owned by this process
      auto n_owned = 0;
#ifdef MFEM_USE_MPI
      if (this->parallel) {
        // the tie row of this constraint: it ties the coarse rows of the
        // processes together, see issue #572. All the collective calls are
        // performed even when a local check fails, else the processes which
        // fail would skip the collectives of the other ones
        const auto* const b = c->getCoarseRow().get();
        if (b != nullptr) {
          // reference process: the first one with a non-empty coarse row, the
          // same choice as `buildProlongation`
          const auto is_concerned = b->RowSize(0) != 0;
          auto candidate = is_concerned ? rank : size;
          auto root = 0;
          MPI_Allreduce(&candidate, &root, 1, MPI_INT, MPI_MIN, comm);
          if (is_concerned) {
            // the columns of the coarse row of this process must not be
            // handled by Dirichlet boundary conditions: the tie row acts on
            // them
            for (int j = 0; j != b->RowSize(0); ++j) {
              const auto col = b->GetRowColumns(0)[j];
              if (std::find(this->essential_dofs.begin(),
                            this->essential_dofs.end(),
                            col) != this->essential_dofs.end()) {
                error_dofs = true;
              }
            }
          }
          if (root != size) {
            ExtraRow tie{.constraint = c.get(), .root = root};
            // the reference process broadcasts its coarse row with local
            // column numbers, as `buildProlongation` does for the tied
            // quantities
            auto dofs = std::vector<int>{};
            auto values = std::vector<real>{};
            if (rank == root) {
              dofs.reserve(b->RowSize(0));
              values.reserve(b->RowSize(0));
              for (int j = 0; j != b->RowSize(0); ++j) {
                dofs.push_back(b->GetRowColumns(0)[j]);
                values.push_back(b->GetRowEntries(0)[j]);
              }
            }
            auto n = static_cast<int>(dofs.size());
            MPI_Bcast(&n, 1, MPI_INT, root, comm);
            dofs.resize(n);
            values.resize(n);
            MPI_Bcast(dofs.data(), n, MPI_INT, root, comm);
            MPI_Bcast(values.data(), n, mfem::MPITypeMap<real>::mpi_type, root,
                      comm);
            const auto owns_tie = is_concerned && (rank != root);
            if (owns_tie) {
              // this process owns the tie row: its local part is the coarse
              // row of this process, appended to `multiplier_matrix` by
              // `build`, and its remote part is the opposite of the coarse
              // row of the reference process, numbered in the global true dof
              // numbering
              tie.row = row + B.Height() + n_owned;
              tie.local_columns.SetSize(b->RowSize(0));
              tie.local_entries.SetSize(b->RowSize(0));
              for (int j = 0; j != b->RowSize(0); ++j) {
                tie.local_columns[j] = b->GetRowColumns(0)[j];
                tie.local_entries[j] = b->GetRowEntries(0)[j];
              }
              tie.remote_columns.SetSize(n);
              tie.remote_entries.SetSize(n);
              const auto root_offset = this->true_dof_offsets[root];
              for (int j = 0; j != n; ++j) {
                tie.remote_columns[j] = root_offset + dofs[j];
                tie.remote_entries[j] = -values[j];
              }
              ++n_owned;
            }
            this->extra_rows.push_back(std::move(tie));
          }
        }
      }
#endif /* MFEM_USE_MPI */
      // the global rows of this constraint: they are emitted on the process
      // owning them, see AbstractConstraint::getGlobalRows, and split into
      // their local and remote parts. As the ones of the local rows, their
      // columns must not be handled by Dirichlet boundary conditions: the
      // local columns are checked below, the remote ones at the end of this
      // method
      const auto* const G = c->getGlobalRows().get();
      const auto& dg = c->getGlobalRowsRHS();
      if (G != nullptr) {
        if (dg.Size() != G->Height()) {
          error_size = true;
        } else {
          for (int r = 0; r != G->Height(); ++r) {
            ExtraRow extra{.constraint = c.get(),
                           .root = rank,
                           .row = row + B.Height() + n_owned,
                           .source_row = r};
            // the entries of the rows may be proportional to the area of the
            // faces: a row is tested against its own norm, so that the check
            // does not depend on the units and on the size of the elements
            // neighbouring the largest faces, see the review of PR 546. A
            // null row yields a null norm and is rejected
            auto row_norm = real{};
            for (int j = 0; j != G->RowSize(r); ++j) {
              const auto v = G->GetRowEntries(r)[j];
              row_norm += v * v;
            }
            const auto minimal_entry = 1.0e-12 * std::sqrt(row_norm);
            auto has_nonzero = false;
            for (int j = 0; j != G->RowSize(r); ++j) {
              const auto col = G->GetRowColumns(r)[j];
              const auto v = G->GetRowEntries(r)[j];
              has_nonzero |= std::abs(v) > minimal_entry;
              const auto local = static_cast<long long>(col) - offset;
              if ((local >= 0) && (local < static_cast<long long>(this->N))) {
                // local column: the degree of freedom it acts on must not be
                // handled by Dirichlet boundary conditions
                if (std::find(this->essential_dofs.begin(),
                              this->essential_dofs.end(),
                              static_cast<int>(local)) !=
                    this->essential_dofs.end()) {
                  error_dofs = true;
                }
                extra.local_columns.Append(static_cast<int>(local));
                extra.local_entries.Append(v);
              } else if ((col >= 0) && (col < static_cast<int>(global_end))) {
                // remote column: numbered in the global true dof numbering
                extra.remote_columns.Append(col);
                extra.remote_entries.Append(v);
              } else {
                error_columns = true;
              }
            }
            if (!has_nonzero) {
              error_degenerate = true;
            }
            this->extra_rows.push_back(std::move(extra));
            ++n_owned;
          }
        }
      } else if (dg.Size() != 0) {
        error_size = true;
      }
      row += B.Height() + n_owned;
    }
#ifdef MFEM_USE_MPI
    if (this->parallel) {
      auto owns = false;
      for (const auto& extra : this->extra_rows) {
        owns |= ((extra.row != -1) && (extra.remote_columns.Size() != 0));
      }
      this->has_remote_columns = isTrueOnAnyProcess(comm, owns);
      if (this->has_remote_columns) {
        // the remote columns must not be handled by Dirichlet boundary
        // conditions either, as the local ones: the coupled system would
        // move these degrees of freedom to satisfy the row. Their status is
        // only known by the process owning them: the degrees of freedom
        // handled by Dirichlet boundary conditions are gathered, numbered in
        // the global true dof numbering
        auto local = std::vector<HYPRE_BigInt>{};
        local.reserve(this->essential_dofs.Size());
        for (const auto d : this->essential_dofs) {
          local.push_back(this->true_dof_offsets[rank] + d);
        }
        const auto n = static_cast<int>(local.size());
        auto counts = std::vector<int>(size, 0);
        MPI_Allgather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
        auto displs = std::vector<int>(size + 1, 0);
        for (auto p = 0; p != size; ++p) {
          displs[p + 1] = displs[p] + counts[p];
        }
        auto dofs = std::vector<HYPRE_BigInt>(displs[size]);
        MPI_Allgatherv(local.data(), n, HYPRE_MPI_BIG_INT, dofs.data(),
                       counts.data(), displs.data(), HYPRE_MPI_BIG_INT, comm);
        std::sort(dofs.begin(), dofs.end());
        for (const auto& extra : this->extra_rows) {
          if (extra.row == -1) {
            continue;
          }
          for (const auto col : extra.remote_columns) {
            error_dofs |= std::binary_search(dofs.begin(), dofs.end(), col);
          }
        }
      }
    } else
#endif /* MFEM_USE_MPI */
    {
      this->has_remote_columns = false;
    }
    if (error_dofs) {
      return ctx.registerErrorMessage(
          "ConstraintEnforcement::build: the coarse row or the global rows "
          "of a constraint enforced by Lagrange multipliers act on degrees "
          "of freedom handled by Dirichlet boundary conditions");
    }
    if (error_size) {
      return ctx.registerErrorMessage(
          "ConstraintEnforcement::build: the size of the right-hand side of "
          "the global rows does not match the number of global rows");
    }
    if (error_columns) {
      return ctx.registerErrorMessage(
          "ConstraintEnforcement::build: a global row of a constraint "
          "enforced by Lagrange multipliers has a column which is outside "
          "the global true dof range [0, " +
          std::to_string(global_end) + ")");
    }
    if (error_degenerate) {
      return ctx.registerErrorMessage(
          "ConstraintEnforcement::build: degenerate global row: a row of "
          "the global rows of a constraint enforced by Lagrange multipliers "
          "is zero");
    }
    return true;
  }  // end of synthesiseExtraRows

  bool ConstraintEnforcement::refreshMultiplierRows(Context& ctx) noexcept {
    // the rows of the constraints enforced by Lagrange multipliers have been
    // refreshed at the current estimate of the unknowns, e.g. by
    // RigidBodyUnilateralContact::refreshConstraintRows: the multiplier
    // matrix and the right-hand sides derived from it are synced with them,
    // so that the residual driven to zero by the Newton iteration is the
    // residual of the continuous constraint, whose tangent contains the
    // curvature term assembled by assembleCurvatureHessian. The method is
    // called by all the processes, identically: the extra rows path performs
    // collectives
    auto matrix = mfem::SparseMatrix{this->multiplier_matrix.Height(), this->N};
    // the records are validated first: the method leaves the enforcement
    // unchanged on failure
    for (const auto& record : this->multiplier_records) {
      // the record describes the rows of the constraint matrix followed by
      // the extra rows owned by this process: the rows of the constraint
      // matrix cannot span the record, else the constraint data would be
      // stale, see ConstrainedNewtonSolver::isConstraintDataUpToDate
      if (record.constraint->getConstraintMatrix().Height() >
          record.number_of_rows) {
        return ctx.registerErrorMessage(
            "ConstraintEnforcement::refreshMultiplierRows: the number of "
            "rows of a constraint enforced by Lagrange multipliers is larger "
            "than the record built from it; the constraint data must be "
            "rebuilt");
      }
    }
    for (const auto& record : this->multiplier_records) {
      const auto* const c = record.constraint;
      const auto& B = c->getConstraintMatrix();
      const auto n_rows = B.Height();
      // the entries are divided by the stored scales: the norm of a refreshed
      // row is the row scale times the norm of the unit normal of the row,
      // hence invariant under a geometry refresh, up to the dropped
      // components of the normal: the equilibration of build is kept and the
      // multipliers stay conjugate to the equilibrated rows
      for (int r = 0; r != n_rows; ++r) {
        const auto row = record.row_offset + r;
        const auto scale = this->multiplier_row_scales[row];
        for (int j = 0; j != B.RowSize(r); ++j) {
          matrix.Add(row, B.GetRowColumns(r)[j], B.GetRowEntries(r)[j] / scale);
        }
        // the right-hand side, equilibrated as in particularSolution
        this->multiplier_rhs[row] = c->getConstraintRHS()[r] / scale;
      }
    }
    // the extra rows are geometry-independent: tie rows and global rows are
    // re-copied unchanged, divided by the stored scales, as in build
    for (const auto& extra : this->extra_rows) {
      if (extra.row == -1) {
        continue;
      }
      const auto scale = this->multiplier_row_scales[extra.row];
      for (int j = 0; j != extra.local_columns.Size(); ++j) {
        matrix.Add(extra.row, extra.local_columns[j],
                   extra.local_entries[j] / scale);
      }
    }
    matrix.Finalize();
    this->multiplier_matrix = std::move(matrix);
    // lifted right-hand side `d~ = d_M − M g` of the refreshed main rows: the
    // particular solution `g` is left unchanged by the refresh of the
    // constraints enforced by Lagrange multipliers, and the main rows carry
    // local columns: the product is local, no collective is needed. The
    // entries of the extra rows are untouched: their rows and right-hand
    // sides are unchanged
    for (const auto& record : this->multiplier_records) {
      const auto n_rows = record.constraint->getConstraintMatrix().Height();
      for (int r = 0; r != n_rows; ++r) {
        const auto row = record.row_offset + r;
        auto mg = real{};
        for (int j = 0; j != this->multiplier_matrix.RowSize(row); ++j) {
          mg += this->multiplier_matrix.GetRowEntries(row)[j] *
                this->particular_solution[this->multiplier_matrix.GetRowColumns(
                    row)[j]];
        }
        this->lifted_multiplier_rhs[row] = this->multiplier_rhs[row] - mg;
      }
    }
    if (!this->parallel) {
      // lifted rows `B = M T`, as in build: they follow the refreshed rows
      this->lifted_multiplier_matrix.reset(
          mfem::Mult(this->multiplier_matrix, *this->lifting_map));
    }
#ifdef MFEM_USE_MPI
    if (this->parallel && this->has_remote_columns) {
      // the parallel multiplier matrix is used by the multiplier actions
      // until the next assembly: it is rebuilt collectively from the
      // refreshed rows. The scaled and weighted matrices are invalidated and
      // rebuilt by the next collective assembly, see
      // assembleCoupledSystemParallel
      this->multiplier_matrix_parallel.reset();
      this->scaled_rows.reset();
      this->scaled_rows_transpose.reset();
      this->weighted_square.reset();
      this->scaled_stiffnesses.SetSize(0);
      this->coupled_matrices_built = false;
      if (!this->buildTieMatrices(this->tie_comm)) {
        return ctx.registerErrorMessage(
            "ConstraintEnforcement::refreshMultiplierRows: the parallel "
            "multiplier matrix could not be rebuilt");
      }
    }
#endif /* MFEM_USE_MPI */
    return true;
  }  // end of refreshMultiplierRows

  std::unique_ptr<mfem::SparseMatrix>
  ConstraintEnforcement::assembleCurvatureHessian(
      const mfem::Vector& u) const noexcept {
    // the curvature term is assembled from the rows of the constraints
    // enforced by Lagrange multipliers: the records describe them in
    // constraint order, the rows of the constraint matrix coming first in
    // each record, the extra rows, tie rows and global rows, following them:
    // their multipliers are not exposed, see issue #572. The hook is called
    // on all the processes: the rows it acts on are the ones owned by the
    // process, hence the term is processor-local
    auto hessian = mfem::SparseMatrix{this->N, this->N};
    for (const auto& record : this->multiplier_records) {
      const auto* const c = record.constraint;
      const auto n_rows = c->getConstraintMatrix().Height();
      // the record describes the rows of the constraint matrix followed by
      // the extra rows owned by this process: the rows of the constraint
      // matrix cannot span the record, else the enforcement data would be
      // stale, see ConstrainedNewtonSolver::isConstraintDataUpToDate
      if ((n_rows == 0) || (n_rows > record.number_of_rows)) {
        continue;
      }
      auto weights = mfem::Vector(n_rows);
      for (int r = 0; r != n_rows; ++r) {
        const auto row = record.row_offset + r;
        // the multipliers are conjugate to the equilibrated rows: they are
        // divided by the stored norms, as in
        // ConstrainedNewtonSolver::getLagrangeMultipliers, so that the term
        // is assembled from the physical multipliers of the raw rows
        weights[r] = this->multipliers[row] / this->multiplier_row_scales[row];
      }
      c->accumulateCurvatureHessian(hessian, weights, u);
    }
    // the matrix is finalized: the sparse products which reduce it require
    // the compressed format, see mfem::Mult
    hessian.Finalize();
    // a constraint which does not provide the curvature of its rows leaves
    // the matrix empty: no curvature term is then assembled, which is the
    // quasi-Newton fallback, the rows of the constraint being refreshed at
    // each active-set iteration
    if (hessian.MaxNorm() == real{}) {
      return nullptr;
    }
    return std::make_unique<mfem::SparseMatrix>(std::move(hessian));
  }  // end of assembleCurvatureHessian

  bool ConstraintEnforcement::buildRecordFrictionCoupling(
      const MultiplierRecord& record,
      const mfem::Vector& u,
      mfem::SparseMatrix& coupling) const noexcept {
    const auto* const contact =
        dynamic_cast<const ContactConstraintBase*>(record.constraint);
    if ((contact == nullptr) || (!contact->hasFriction())) {
      return false;
    }
    const auto n_rows = record.constraint->getConstraintMatrix().Height();
    if ((n_rows == 0) || (n_rows > record.number_of_rows)) {
      return false;
    }
    auto forces = mfem::Vector(n_rows);
    for (int r = 0; r != n_rows; ++r) {
      forces[r] = this->multipliers[record.row_offset + r];
    }
    coupling = mfem::SparseMatrix(n_rows, this->N);
    contact->accumulateFrictionCoupling(coupling, forces, u);
    coupling.Finalize();
    // the coupling vanishes when no node slips with a positive normal force,
    // e.g. during the compression phases: the lift and the placement of the
    // block would produce nothing
    return coupling.MaxNorm() != real{};
  }  // end of buildRecordFrictionCoupling

  void ConstraintEnforcement::assembleCoupledSystem(
      const mfem::SparseMatrix& reduced,
      const mfem::Vector& r_p,
      const mfem::Vector& u,
      mfem::SparseMatrix& A,
      mfem::Vector& b,
      const mfem::Vector* coupling_estimate) const noexcept {
    const auto R = this->multiplier_matrix.Height();
    const auto Np = r_p.Size();
    A = mfem::SparseMatrix{Np + R, Np + R};
    // (1, 1) block: T^T J T
    for (int i = 0; i != Np; ++i) {
      for (int j = 0; j != reduced.RowSize(i); ++j) {
        A.Add(i, reduced.GetRowColumns(i)[j], reduced.GetRowEntries(i)[j]);
      }
    }
    // (1, 1) block: += B^T W B, (1, 2) block: B^T S and (2, 1) block: S B. The
    // multiplier rows are scaled, so that the system is well conditioned for
    // the iterative linear solvers whatever the units
    for (int row = 0; row != R; ++row) {
      const auto w = this->getMultiplierRowWeight(row);
      const auto s = this->getMultiplierRowScale(row);
      const auto row_size = this->lifted_multiplier_matrix->RowSize(row);
      for (int j = 0; j != row_size; ++j) {
        const auto col = this->lifted_multiplier_matrix->GetRowColumns(row)[j];
        const auto v = this->lifted_multiplier_matrix->GetRowEntries(row)[j];
        A.Add(Np + row, col, s * v);
        A.Add(col, Np + row, s * v);
        // direct access to the entries of the row `col`: `Add` searches the
        // row, so that the cost of a constraint acting on n degrees of
        // freedom, e.g. a mean value, would be proportional to n^3
        A.SetColPtr(col);
        for (int k = 0; k != row_size; ++k) {
          A._Add_(
              this->lifted_multiplier_matrix->GetRowColumns(row)[k],
              w * v * this->lifted_multiplier_matrix->GetRowEntries(row)[k]);
        }
        A.ClearColPtr();
      }
    }
    // (1, 1) block: += T^T H T, H the curvature term of the consistent
    // linearization of the constraints enforced by Lagrange multipliers, see
    // assembleCurvatureHessian: it makes the Newton iteration on the coupled
    // system consistent with the dependence of the constraint rows on the
    // unknowns. The term is optional: it vanishes when no constraint provides
    // the curvature of its rows, quasi-Newton fallback
    // The curvature is evaluated at the coupling estimate, as the friction
    // coupling below: the prediction passes its increment, not the position
    // of the nodes, as `u`, issue #595
    if (const auto H = this->assembleCurvatureHessian(
            (coupling_estimate != nullptr) ? *coupling_estimate : u)) {
      auto* TtH = mfem::TransposeMult(*this->lifting_map, *H);
      auto* Hr = mfem::Mult(*TtH, *this->lifting_map);
      delete TtH;
      for (int i = 0; i != Np; ++i) {
        for (int j = 0; j != Hr->RowSize(i); ++j) {
          A.Add(i, Hr->GetRowColumns(i)[j], Hr->GetRowEntries(i)[j]);
        }
      }
      delete Hr;
    }
    // (1, 2) block: the coupling of the friction loads to the normal contact
    // multipliers, J_uc^f of the variant 5 linearization of R5.03.52: a
    // slipping node carries the load mu P tau, P being the normal multiplier
    // of its exposed row, and the u-row of the coupled system must see the
    // dependence of the load on the multiplier, else the inner Newton
    // iteration converges only linearly at the friction front. The entries
    // are lifted to the primary space, as the residual r_p, and scaled by
    // the row scale: dP = S dlambda. The unsymmetric block requires a direct
    // solver, as the generalized Newton of R5.03.52 solved by MUMPS. The
    // block itself is built by buildRecordFrictionCoupling and skipped when
    // it vanishes, e.g. during the compression phases, where no node slips.
    // The slip direction is evaluated at the coupling estimate, which the
    // prediction sets to the beginning-of-step state, see finding 6.1 of the
    // audit of the RigidBodyContact code
    const auto& coupling_pt =
        (coupling_estimate != nullptr) ? *coupling_estimate : u;
    for (const auto& record : this->multiplier_records) {
      auto coupling = mfem::SparseMatrix{};
      if (!this->buildRecordFrictionCoupling(record, coupling_pt, coupling)) {
        continue;
      }
      // lift to the primary space: (coupling T)[row, i] is the derivative of
      // the residual of the primary dof i with respect to the load direction
      auto* const coupling_p = mfem::Mult(coupling, *this->lifting_map);
      for (int row = 0; row != coupling.Height(); ++row) {
        const auto s = this->getMultiplierRowScale(record.row_offset + row);
        for (int k = 0; k != coupling_p->RowSize(row); ++k) {
          // (1, 2) only: the law rows do not depend on the friction load
          A.Add(coupling_p->GetRowColumns(row)[k], Np + record.row_offset + row,
                s * coupling_p->GetRowEntries(row)[k]);
        }
      }
      delete coupling_p;
    }
    A.Finalize();
    // right-hand side [-r_p; S (d~ - B u_p)]
    b.SetSize(Np + R);
    for (int i = 0; i != Np; ++i) {
      b[i] = -r_p[i];
    }
    auto u_p = mfem::Vector(Np);
    for (int i = 0; i != Np; ++i) {
      u_p[i] = u[this->primary_dofs[i]];
    }
    this->lifted_multiplier_matrix->Mult(u_p, this->work_rows);
    for (int row = 0; row != R; ++row) {
      b[Np + row] = this->getMultiplierRowScale(row) *
                    (this->lifted_multiplier_rhs[row] - this->work_rows[row]);
    }
  }  // end of assembleCoupledSystem

  std::size_t ConstraintEnforcement::interiorPointFrictionUnknownCount()
      const noexcept {
    std::size_t total = 0;
    for (const auto& record : this->multiplier_records) {
      total += record.ipm_number_of_unknowns;
    }
    return total;
  }  // end of ConstraintEnforcement::interiorPointFrictionUnknownCount

  void ConstraintEnforcement::assembleCoupledSystemWithFriction(
      Context& ctx,
      const mfem::SparseMatrix& reduced,
      const mfem::Vector& r_p,
      const mfem::Vector& u,
      mfem::SparseMatrix& A,
      mfem::Vector& b,
      const mfem::Vector* coupling_estimate) const noexcept {
    const auto R = this->multiplier_matrix.Height();
    const auto Np = r_p.Size();
    // the friction unknowns follow the multiplier rows, in the records
    // order: the offsets and the total
    std::vector<std::size_t> offsets(this->multiplier_records.size(), 0);
    std::size_t total_n = 0;
    for (std::size_t rec = 0; rec < this->multiplier_records.size(); ++rec) {
      offsets[rec] = total_n;
      total_n += this->multiplier_records[rec].ipm_number_of_unknowns;
    }
    // the base coupled system, as in assembleCoupledSystem
    auto base = mfem::SparseMatrix{};
    auto base_b = mfem::Vector{};
    this->assembleCoupledSystem(reduced, r_p, u, base, base_b,
                                coupling_estimate);
    // the extended system: the base entries, copied
    const auto dim = static_cast<int>(Np + R + total_n);
    A = mfem::SparseMatrix{dim, dim};
    b.SetSize(dim);
    for (int i = 0; i < static_cast<int>(Np + R); ++i) {
      for (int j = 0; j < base.RowSize(i); ++j) {
        A.Add(i, base.GetRowColumns(i)[j], base.GetRowEntries(i)[j]);
      }
      b[i] = base_b[i];
    }
    // the friction blocks, per record
    for (std::size_t rec = 0; rec < this->multiplier_records.size(); ++rec) {
      const auto& record = this->multiplier_records[rec];
      if ((record.ipm_number_of_unknowns == 0) || (record.ipm_n_t == 0)) {
        continue;
      }
      const auto* const contact =
          dynamic_cast<const ContactConstraintBase*>(record.constraint);
      if ((contact == nullptr) || (!contact->hasInteriorPointFriction())) {
        continue;
      }
      const auto n_u = static_cast<int>(record.ipm_number_of_unknowns);
      const auto n_t = record.ipm_n_t;
      const auto off = Np + R + offsets[rec];
      // the candidate rows: the barrier equations are laid out per
      // candidate row, as in the constraint state
      const auto* const candidate =
          record.constraint->getCandidateConstraintMatrix().get();
      const auto n_rows =
          (candidate != nullptr) ? candidate->Height() : record.number_of_rows;
      auto rows = mfem::SparseMatrix{n_u, this->N};
      auto loads = mfem::SparseMatrix{this->N, n_u};
      auto hessian = mfem::SparseMatrix{n_u, n_u};
      auto rhs = mfem::Vector(static_cast<int>(n_rows) * static_cast<int>(n_t));
      if (!contact->buildInteriorPointFrictionSystem(ctx, u, rows, loads,
                                                     hessian, rhs)) {
        // the failure is registered by the constraint; the friction rows
        // are left empty and the resolution fails on the residual
        continue;
      }
      // the matrices accumulated by the constraint are finalized before
      // being read by the products and the linear solver
      rows.Finalize();
      loads.Finalize();
      // (3, 1): the slip rows, lifted to the primary space
      auto* const rows_p = mfem::Mult(rows, *this->lifting_map);
      for (int j = 0; j < rows_p->Height(); ++j) {
        for (int k = 0; k < rows_p->RowSize(j); ++k) {
          A.Add(off + j, rows_p->GetRowColumns(j)[k],
                rows_p->GetRowEntries(j)[k]);
        }
      }
      delete rows_p;
      // (1, 3): the loads, lifted to the primary space: the friction
      // forces enter the residual as the loads of the structure
      auto* const loads_p = mfem::TransposeMult(*this->lifting_map, loads);
      for (int i = 0; i < loads_p->Height(); ++i) {
        for (int k = 0; k < loads_p->RowSize(i); ++k) {
          A.Add(i, off + loads_p->GetRowColumns(i)[k],
                loads_p->GetRowEntries(i)[k]);
        }
      }
      delete loads_p;
      // (3, 3): the barrier Hessian, symmetric positive definite at the
      // interior of the balls: the entries are read row major, the zero
      // entries of the block diagonal not being stored
      hessian.Finalize();
      const auto* h_rows = hessian.GetI();
      const auto* h_cols = hessian.GetJ();
      const auto* h_vals = hessian.GetData();
      for (int j1 = 0; j1 < n_u; ++j1) {
        for (int e = h_rows[j1]; e < h_rows[j1 + 1]; ++e) {
          A.Add(off + j1, off + h_cols[e], h_vals[e]);
        }
      }
      // the friction rows of the right-hand side: -E2, in the convention
      // of the multiplier rows: the barrier equations are enforced at the
      // updated iterate. The unknown j is the block (active row, k)
      for (int j = 0; j < n_u; ++j) {
        const auto r =
            record.ipm_active_rows[static_cast<std::size_t>(j) / n_t];
        const auto k = static_cast<std::size_t>(j) % n_t;
        b[off + j] = -rhs[static_cast<std::size_t>(r) * n_t + k];
      }
    }
    A.Finalize();
  }  // end of ConstraintEnforcement::assembleCoupledSystemWithFriction

  void ConstraintEnforcement::scatterInteriorPointFrictionCorrections(
      Context& ctx, const mfem::Vector& coupled_solution) const noexcept {
    const auto R = this->multiplier_matrix.Height();
    const auto Np = this->primary_dofs.Size();
    auto off = static_cast<std::size_t>(Np + R);
    for (const auto& record : this->multiplier_records) {
      if (record.ipm_number_of_unknowns == 0) {
        continue;
      }
      const auto n_u = record.ipm_number_of_unknowns;
      if ((off + n_u) > coupled_solution.Size()) {
        ctx.registerErrorMessage(
            "ConstraintEnforcement::scatterInteriorPointFrictionCorrections: "
            "the coupled solution is too small for the friction unknowns");
        return;
      }
      const auto* const contact =
          dynamic_cast<const ContactConstraintBase*>(record.constraint);
      if (contact != nullptr) {
        contact->addInteriorPointFrictionCorrections(
            record.ipm_active_rows, record.ipm_n_t,
            coupled_solution.GetData() + off);
      }
      off += n_u;
    }
  }  // end of ConstraintEnforcement::scatterInteriorPointFrictionCorrections

  ConstraintEnforcement::~ConstraintEnforcement() = default;

}  // end of namespace mfem_mgis