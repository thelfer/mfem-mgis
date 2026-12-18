/*!
 * \file   src/ConstraintEnforcement.cxx
 * \brief  This file implements the `ConstraintEnforcement` class
 * \author Thomas Helfer
 * \date   11/12/2026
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
      for (int j = 1; j != m; ++j) {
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
    // the FixedMultiplier friction resolution method prescribes the
    // multipliers of the coupled system, hence it is supported only by the
    // LagrangeMultipliers strategy, see issue #547
    for (const auto& c : constraints) {
      if (const auto* contact =
              dynamic_cast<const ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction() &&
            contact->getFrictionMethod() == "FixedMultiplier" &&
            c->getStrategy() != Strategy::LagrangeMultipliers) {
          return error(
              "ConstraintEnforcement::build: the FixedMultiplier friction "
              "resolution method is supported only by the "
              "LagrangeMultipliers strategy, see issue #547");
        }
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
    // from the first constraint
    for (std::size_t k = 1; k < constraints.size(); ++k) {
      for (const auto* const n : {"MaximumActiveSetIterations", "LinearSolver",
                                  "MultiplierResidualTolerance"}) {
        if (contains(constraints[k]->getStrategyMethodParameters(), n)) {
          return error("ConstraintEnforcement::build: the method parameter '" +
                       std::string{n} +
                       "' applies to the whole resolution and must be given by "
                       "the first multi-point constraint of the problem");
        }
      }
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
#ifdef MFEM_USE_MPI
    this->N = par ? fed.getFiniteElementSpace<true>().GetTrueVSize()
                  : fed.getFiniteElementSpace<false>().GetTrueVSize();
    if (par) {
      auto& pfes = fed.getFiniteElementSpace<true>();
      const auto nranks = pfes.GetNRanks();
      // the coupled KKT system has no row tying degrees of freedom of several
      // processes: the coarse couplings would be ignored
      auto has_multipliers = false;
      auto has_coarse_couplings = false;
      for (const auto& c : constraints) {
        has_multipliers |= c->getStrategy() == Strategy::LagrangeMultipliers;
        has_coarse_couplings |=
            (c->getCoarseRow() != nullptr) && getMethodCoarseCoupling(ctx, *c);
      }
      if (nranks > 1 && has_multipliers && has_coarse_couplings) {
        return error(
            "ConstraintEnforcement::build: in parallel computations, a "
            "constraint tying degrees of freedom of several processes, such "
            "as UniformNormalDisplacement, cannot be used with constraints "
            "enforced by Lagrange multipliers");
      }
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
    //
    // resetting the data built by a previous call, so that this method can be
    // called again when the active set of a unilateral constraint changed;
    // the Lagrange multipliers are preserved, so that a prediction can warm
    // start the next resolution
    this->built = false;
    this->blocks.clear();
    this->eliminators.clear();
    this->lifting_map.reset();
    this->lifting_map_transpose.reset();
    this->projector.reset();
    this->reduced_jacobian.reset();
#ifdef MFEM_USE_MPI
    this->reduced_jacobian_parallel.reset();
    this->prolongation.reset();
    this->coarse_couplings.clear();
#endif /* MFEM_USE_MPI */
    this->primary_dofs.DeleteAll();
    this->multiplier_matrix = mfem::SparseMatrix{0, 0};
    this->lifted_multiplier_matrix.reset();
    this->constraints_order.clear();
    for (const auto& c : constraints) {
      this->constraints_order.push_back(c.get());
    }
    const auto old_multipliers = this->multipliers;
    //
    // checking the constraint matrices and right-hand sides and counting the
    // multiplier rows
    auto multiplier_rows = 0;
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      const auto& d = c->getConstraintRHS();
      if (B.Height() == 0) {
        // the active set of a unilateral constraint may be empty; in parallel
        // computations, a process may own no constrained degree of freedom
        if (!par && !c->isUnilateral()) {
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
        const real tol = getMethodTolerance(ctx, *c);
        for (int r = 0; r != B.Height(); ++r) {
          auto has_nonzero = false;
          for (int j = 0; j != B.RowSize(r); ++j) {
            const auto col = B.GetRowColumns(r)[j];
            if (std::find(essential_dofs.begin(), essential_dofs.end(), col) !=
                essential_dofs.end()) {
              return error(
                  "ConstraintEnforcement::build: constrained degrees of "
                  "freedom cannot be handled by Dirichlet boundary "
                  "conditions");
            }
            if (par && (col < 0 || col >= this->N)) {
              // the multiplier rows are interleaved with the degrees of
              // freedom of the process owning them, hence the columns of a
              // row must be processor-local: they are numbered in the true
              // degrees of freedom of the process owning the row
              return error(
                  "ConstraintEnforcement::build: the rows of the constraints "
                  "enforced by Lagrange multipliers must be processor-local in "
                  "parallel computations");
            }
            has_nonzero |= std::abs(B.GetRowEntries(r)[j]) > tol;
          }
          if (!has_nonzero) {
            return error(
                "ConstraintEnforcement::build: degenerate "
                "constraint row");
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
    // assembling the rows of the constraints enforced by Lagrange multipliers
    this->multiplier_matrix = mfem::SparseMatrix{multiplier_rows, this->N};
    {
      auto row = 0;
      for (const auto& c : constraints) {
        if (c->getStrategy() != Strategy::LagrangeMultipliers) {
          continue;
        }
        const auto& B = c->getConstraintMatrix();
        for (int r = 0; r != B.Height(); ++r) {
          for (int j = 0; j != B.RowSize(r); ++j) {
            this->multiplier_matrix.Add(row + r, B.GetRowColumns(r)[j],
                                        B.GetRowEntries(r)[j]);
          }
        }
        row += B.Height();
      }
    }
    this->multiplier_matrix.Finalize();
    // equilibrating the rows of the multiplier matrix: each row is divided
    // by its norm and the norms are stored, so that the coupled KKT system
    // is better conditioned when the norms of the rows vary over the mesh;
    // the multipliers of the coupled system are conjugate to the equilibrated
    // rows and divided by the stored norms when the multipliers are returned
    this->multiplier_row_scales.SetSize(multiplier_rows);
    for (int row = 0; row != multiplier_rows; ++row) {
      auto norm = real{};
      for (int j = 0; j != this->multiplier_matrix.RowSize(row); ++j) {
        const auto v = this->multiplier_matrix.GetRowEntries(row)[j];
        norm += v * v;
      }
      const auto scale = norm > 0.0 ? std::sqrt(norm) : real{1.0};
      this->multiplier_row_scales[row] = scale;
      for (int j = 0; j != this->multiplier_matrix.RowSize(row); ++j) {
        this->multiplier_matrix.GetRowEntries(row)[j] /= scale;
      }
    }
    //
    // norms of the rows of `multiplier_matrix`: they weigh the multiplier
    // constraint residual in the augmented residual of the non linear solver,
    // so that it is a force whatever the units
    this->multiplier_row_norms.SetSize(multiplier_matrix.Height());
    for (int r = 0; r != multiplier_matrix.Height(); ++r) {
      auto n = real{};
      for (int j = 0; j != multiplier_matrix.RowSize(r); ++j) {
        const auto v = multiplier_matrix.GetRowEntries(r)[j];
        n += v * v;
      }
      multiplier_row_norms[r] = std::sqrt(n);
    }
    //
    // the Lagrange multipliers are resized, preserving the warm started
    // values: the number of multipliers may shrink, e.g. when the stick to
    // slip transition of the FrictionForce friction resolution method removes
    // the tangential rows, hence the warm started rows are those kept by the
    // resize and the remaining ones are zeroed
    this->multipliers.SetSize(multiplier_rows);
    const auto warm_start_rows =
        std::min(multiplier_rows, static_cast<int>(old_multipliers.Size()));
    for (int r = 0; r != warm_start_rows; ++r) {
      this->multipliers[r] = old_multipliers[r];
    }
    for (int r = warm_start_rows; r != multiplier_rows; ++r) {
      this->multipliers[r] = 0.0;
    }
    this->work_rows.SetSize(multiplier_rows);
    this->work_vector.SetSize(this->N);
    //
    // splitting the constraints enforced by elimination into independent
    // blocks; a slaved degree of freedom must belong to a single block. Only
    // the constraints enforced by elimination build blocks which slave
    // degrees of freedom; the constraints enforced by Lagrange multipliers do
    // not take part in this count
    const std::set<size_type> essential_set{essential_dofs.begin(),
                                            essential_dofs.end()};
    std::map<size_type, size_type> number_of_blocks;
    for (const auto& c : constraints) {
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        continue;
      }
      const auto& B = c->getConstraintMatrix();
      if (B.Height() == 0) {
        // the process may still be tied to the other ones by the coarse row,
        // when the coarse couplings of the constraint are enforced
        const auto* const coarse_row =
            getMethodCoarseCoupling(ctx, *c) ? c->getCoarseRow() : nullptr;
        if (coarse_row != nullptr) {
          for (int j = 0; j != coarse_row->RowSize(0); ++j) {
            const auto col = coarse_row->GetRowColumns(0)[j];
            if (essential_set.find(col) != essential_set.end()) {
              return error(
                  "ConstraintEnforcement::build: constrained degrees of "
                  "freedom cannot be handled by Dirichlet boundary "
                  "conditions");
            }
            ++(number_of_blocks[col]);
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
        auto secondary =
            selectSecondaryDegreesOfFreedom(B, rows, block_dofs);
        if (secondary.Size() != rows.Size()) {
          return error("ConstraintEnforcement::build: the "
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
      if (multiplier_rows != 0) {
        // the multiplier constraints act on the primary unknowns through
        // `B = M T`
        this->lifted_multiplier_matrix.reset(
            mfem::Mult(this->multiplier_matrix, *this->lifting_map));
      }
    }
    this->particular_solution.SetSize(this->N);
    this->particular_solution = 0.0;
    this->lifted_multiplier_rhs.SetSize(multiplier_rows);
    this->lifted_multiplier_rhs = 0.0;
    this->multiplier_rhs.SetSize(multiplier_rows);
    this->multiplier_rhs = 0.0;
    this->built = true;
    return true;
  }  // end of build

  void ConstraintEnforcement::particularSolution(
      const std::vector<const mfem::Vector*>& rhs,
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
    // lifted right-hand side `d~` of the multiplier constraints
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
      }
      this->multiplier_matrix.Mult(g, this->work_rows);
      for (int r = 0; r != this->multiplier_matrix.Height(); ++r) {
        this->lifted_multiplier_rhs[r] =
            this->multiplier_rhs[r] - this->work_rows[r];
      }
    }
  }  // end of particularSolution

  void ConstraintEnforcement::project(mfem::Vector& u) const noexcept {
    if (this->parallel) {
      // u <- g + P (u - g)
      this->work_vector = u;
      this->work_vector -= this->particular_solution;
      auto du_p = mfem::Vector(this->N);
      this->prolongation->Mult(this->work_vector, du_p);
      u = this->particular_solution;
      u += du_p;
    } else {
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
    if (this->parallel) {
      this->prolongation->MultTranspose(r, w);
    } else {
      this->lifting_map_transpose->Mult(r, w);
    }
  }  // end of projectTranspose

  void ConstraintEnforcement::lift(const mfem::Vector& du_p,
                                   mfem::Vector& du) const noexcept {
    if (this->parallel) {
      this->prolongation->Mult(du_p, du);
    } else {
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
      auto* J_extra_red =
          mfem::RAP(&J_extra_hypre, this->prolongation.get());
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
  }  // end of prepareProjector

  mfem::HypreParMatrix* ConstraintEnforcement::assembleCoupledSystemParallel(
      const mfem::HypreParMatrix& reduced,
      const mfem::Vector& r_p,
      const mfem::Vector& u,
      mfem::Vector& b,
      const mfem::Array<int>* prescribed_rows,
      const mfem::Vector* prescribed_targets,
      const bool weight) const noexcept {
    // NOTE: the coupled operator is not cached: it depends on the current
    // estimate of the unknowns and is assembled again at each call
    auto is_prescribed = [prescribed_rows](int row) noexcept {
      if (prescribed_rows == nullptr) {
        return false;
      }
      for (int i = 0; i != prescribed_rows->Size(); ++i) {
        if ((*prescribed_rows)[i] == row) {
          return true;
        }
      }
      return false;
    };
    const auto N = static_cast<int>(r_p.Size());
    const auto R = this->multiplier_matrix.Height();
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
    auto part = std::vector<HYPRE_BigInt>(size + 1, 0);
    for (int p = 0; p != size; ++p) {
      part[p + 1] =
          part[p] + static_cast<HYPRE_BigInt>(local_rows[p]);
    }
    for (int p = 0; p != size; ++p) {
      part[p] += this->true_dof_offsets[p];
    }
    part[size] = reduced.GetGlobalNumRows() + part[size];
    // the matrix constructors expect the 2-element local partitioning
    HYPRE_BigInt my_part[2] = {part[rank], part[rank + 1]};

    // B = M P, the multiplier constraints expressed in the primary unknowns:
    // P is the processor-local projection operator of the elimination. The
    // columns of the multiplier rows are processor-local and P is
    // processor-local, hence B is processor-local
    const auto P_sparse =
        std::unique_ptr<mfem::SparseMatrix>(this->projector->AssembleExact());
    const auto B = std::unique_ptr<mfem::SparseMatrix>(
        mfem::Mult(this->multiplier_matrix, *P_sparse));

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

    // the local diagonal block of the coupled system: the diagonal block of
    // the reduced jacobian, extended by the multiplier rows. D and O are
    // heap-allocated and their ownership is transferred to the coupled
    // operator (own_diag_offd = true): the 8-argument constructor deep-copies
    // nothing in that mode and skips the sync-back that would otherwise tie
    // the block memory to these local objects, which are destroyed when this
    // function returns while the coupled operator outlives it
    auto* D_ptr = new mfem::SparseMatrix(N + R, N + R);
    auto& D = *D_ptr;
    for (int i = 0; i != N; ++i) {
      for (int k = diag_csr->i[i]; k != diag_csr->i[i + 1]; ++k) {
        D.Add(i, static_cast<int>(csr_col(diag_csr, k)), diag_csr->data[k]);
      }
    }
    // (1, 1) block: += B^T B, or B^T W B when `weight` is set so that the
    // coupled operator is the jacobian of the augmented residual; (1, 2)
    // block: B^T and (2, 1) block: B
    for (int row = 0; row != R; ++row) {
      const auto replaced = is_prescribed(row);
      const auto row_size = B->RowSize(row);
      const auto w = weight ? this->getMultiplierRowWeight(row) : real{1.0};
      for (int j = 0; j != row_size; ++j) {
        const auto col = B->GetRowColumns(row)[j];
        const auto v = B->GetRowEntries(row)[j];
        // (1, 2) block: the multiplier increment enters the equilibrium even
        // when the equality row is replaced, since the traction acts on the
        // nodes
        D.Add(col, N + row, v);
        if (!replaced) {
          // (1, 1) block: += B^T B and (2, 1) block: B
          D.Add(N + row, col, v);
          for (int k = 0; k != row_size; ++k) {
            D.Add(col, B->GetRowColumns(row)[k],
                  w * v * B->GetRowEntries(row)[k]);
          }
        }
      }
      if (is_prescribed(row)) {
        // the multiplier of the row is prescribed: its equality row is
        // replaced by a Dirichlet row on the multiplier increment
        D.Add(N + row, N + row, 1.0);
      }
    }
    D.Finalize();

    // the local off-diagonal block: the off-diagonal entries of the reduced
    // jacobian, remapped from the natural true dof numbering to the
    // interleaved numbering of the coupled system. The multiplier rows are
    // processor-local, hence they carry no off-diagonal entry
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
    std::vector<HYPRE_BigInt> cmap_values;
    if (col_map != nullptr) {
      cmap_values.reserve(offd_csr->num_nonzeros);
      for (int i = 0; i != N; ++i) {
        for (int k = offd_csr->i[i]; k != offd_csr->i[i + 1]; ++k) {
          cmap_values.push_back(interleaved_col(col_map[csr_col(offd_csr, k)]));
        }
      }
    }
    std::sort(cmap_values.begin(), cmap_values.end());
    cmap_values.erase(std::unique(cmap_values.begin(), cmap_values.end()),
                      cmap_values.end());
    auto* O_ptr =
        new mfem::SparseMatrix(N + R, static_cast<int>(cmap_values.size()));
    auto& O = *O_ptr;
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
    O.Finalize();
    reduced.HypreRead();

    // right-hand side [-r_p; d_M - M u]: the multiplier rows are violated by
    // the current estimate of the unknowns, the rows whose multiplier is
    // prescribed being brought to their prescribed value
    b.SetSize(N + R);
    for (int i = 0; i != N; ++i) {
      b[i] = -r_p[i];
    }
    this->multiplier_matrix.Mult(u, this->work_rows);
    for (int row = 0; row != R; ++row) {
      if (is_prescribed(row)) {
        b[N + row] = (*prescribed_targets)[row] - this->multipliers[row];
      } else {
        b[N + row] = this->multiplier_rhs[row] - this->work_rows[row];
      }
    }

    // the column map is borrowed by the coupled operator and must outlive it:
    // it is stored in the enforcement. The previous coupled operator is
    // destroyed before the column map is replaced, so that it never references
    // a destroyed map
    this->coupled_cmap = std::move(cmap_values);
    this->coupled_operator_parallel.reset(new mfem::HypreParMatrix(
        comm, part[size], part[size], my_part, my_part, D_ptr, O_ptr,
        this->coupled_cmap.data(), true));
    return this->coupled_operator_parallel.get();
  }  // end of assembleCoupledSystemParallel

  bool ConstraintEnforcement::buildProlongation(
      Context& ctx, const FiniteElementDiscretization& fed,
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
    this->coarse_couplings.clear();
    for (const auto* const constraint : this->constraints_order) {
      // the coarse couplings are enforced when the CoarseCoupling method
      // parameter of the constraint is not set to false; the constraints
      // enforced by Lagrange multipliers never enforce them in parallel
      // computations, their rows entering the coupled KKT system
      if (constraint->getStrategy() == Strategy::LagrangeMultipliers) {
        continue;
      }
      const auto* const row =
          getMethodCoarseCoupling(ctx, *constraint) ? constraint->getCoarseRow()
                                                    : nullptr;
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
      MPI_Bcast(values.data(), n, mfem::MPITypeMap<real>::mpi_type, root,
                comm);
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
      this->coarse_couplings.push_back(coupling);
    }
    if (!isTrueOnAllProcesses(comm, success)) {
      std::ignore = ctx.registerErrorMessage(
          "ConstraintEnforcement::buildProlongation: the constraints which "
          "tie several processes must not share degrees of freedom");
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
        comm, N, fespace.GlobalTrueVSize(), fespace.GlobalTrueVSize(),
        row_offsets.data(), columns.data(), entries.data(),
        fespace.GetTrueDofOffsets(), fespace.GetTrueDofOffsets());
    return true;
  }  // end of buildProlongation

#endif /* MFEM_USE_MPI */

  void ConstraintEnforcement::assembleCoupledSystem(
      const mfem::SparseMatrix& reduced,
      const mfem::Vector& r_p,
      const mfem::Vector& u,
      mfem::SparseMatrix& A,
      mfem::Vector& b,
      const mfem::Array<int>* prescribed_rows,
      const mfem::Vector* prescribed_targets,
      const bool weight) const noexcept {
    auto is_prescribed = [prescribed_rows](int row) noexcept {
      if (prescribed_rows == nullptr) {
        return false;
      }
      for (int i = 0; i != prescribed_rows->Size(); ++i) {
        if ((*prescribed_rows)[i] == row) {
          return true;
        }
      }
      return false;
    };
    const auto R = this->multiplier_matrix.Height();
    const auto Np = r_p.Size();
    A = mfem::SparseMatrix{Np + R, Np + R};
    // (1, 1) block: T^T J T
    for (int i = 0; i != Np; ++i) {
      for (int j = 0; j != reduced.RowSize(i); ++j) {
        A.Add(i, reduced.GetRowColumns(i)[j], reduced.GetRowEntries(i)[j]);
      }
    }
    // (1, 1) block: += B^T B, or B^T W B when `weight` is set so that the
    // coupled operator is the jacobian of the augmented residual; (1, 2)
    // block: B^T and (2, 1) block: B
    for (int row = 0; row != R; ++row) {
      if (is_prescribed(row)) {
        // the multiplier of the row is prescribed: its equality row is
        // replaced by a Dirichlet row on the multiplier increment, and the
        // row no longer couples the displacement increment to the
        // equilibrium
        A.Add(Np + row, Np + row, 1.0);
        continue;
      }
      const auto row_size = this->lifted_multiplier_matrix->RowSize(row);
      const auto w = weight ? this->getMultiplierRowWeight(row) : real{1.0};
      for (int j = 0; j != row_size; ++j) {
        const auto col = this->lifted_multiplier_matrix->GetRowColumns(row)[j];
        const auto v = this->lifted_multiplier_matrix->GetRowEntries(row)[j];
        A.Add(Np + row, col, v);
        A.Add(col, Np + row, v);
        for (int k = 0; k != row_size; ++k) {
          A.Add(col, this->lifted_multiplier_matrix->GetRowColumns(row)[k],
                w * v * this->lifted_multiplier_matrix->GetRowEntries(row)[k]);
        }
      }
    }
    A.Finalize();
    // right-hand side [-r_p; d~ - B u_p]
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
      if (is_prescribed(row)) {
        // the multiplier increment brings the multiplier to its prescribed
        // value
        b[Np + row] = (*prescribed_targets)[row] - this->multipliers[row];
        continue;
      }
      b[Np + row] = this->lifted_multiplier_rhs[row] - this->work_rows[row];
    }
  }  // end of assembleCoupledSystem

  ConstraintEnforcement::~ConstraintEnforcement() = default;

}  // end of namespace mfem_mgis