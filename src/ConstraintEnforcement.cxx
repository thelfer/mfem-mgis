/*!
 * \file   src/ConstraintEnforcement.cxx
 * \brief  This file implements the `ConstraintEnforcement` class
 * \author Thomas Helfer
 * \date   11/12/2026
 */

#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/AbstractConstraint.hxx"
#include "MFEMMGIS/ContactConstraintBase.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/ConstraintEnforcement.hxx"

namespace mfem_mgis {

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
    // LagrangeMultipliers strategy, see issue #547; the SemiSmoothNewton
    // method is supported on two dimensional meshes only: its Prescribed
    // treatment of the tangential multipliers prescribes the multipliers of
    // the coupled system, hence requires the LagrangeMultipliers strategy,
    // while its Eliminated treatment applies the saturated friction load as
    // an external load, which is supported by both strategies, the normal
    // force being recovered from the multiplier estimate for the
    // Elimination strategy, see issue #549
    for (const auto& c : constraints) {
      if (const auto* contact =
              dynamic_cast<const ContactConstraintBase*>(c.get())) {
        if (!contact->hasFriction()) {
          continue;
        }
        const auto& method = contact->getFrictionMethod();
        if (method == "SemiSmoothNewton" &&
            (getSpaceDimension(fed) != 2 ||
             (contact->prescribesSlipMultipliers() &&
              c->getStrategy() != Strategy::LagrangeMultipliers))) {
          return error(
              "ConstraintEnforcement::build: the SemiSmoothNewton friction "
              "resolution method is supported on two dimensional meshes only"
              " and its Prescribed treatment of the tangential multipliers "
              "requires the LagrangeMultipliers strategy, see issue #549");
        }
        if (method == "FixedMultiplier" &&
            c->getStrategy() != Strategy::LagrangeMultipliers) {
          return error(
              "ConstraintEnforcement::build: the FixedMultiplier friction "
              "resolution method is supported only by the "
              "LagrangeMultipliers strategy, see issue #547");
        }
        if (method == "AugmentedLagrangian" && par) {
          return error(
              "ConstraintEnforcement::build: the AugmentedLagrangian friction "
              "resolution method is supported in sequential computations only, "
              "see issue #552");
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
        // a constraint that exposes no row is not covered by the check
        // performed on the exposed rows: the AugmentedLagrangian friction
        // resolution method exposes no row and applies the contact reaction as
        // an external load on the degrees of freedom of its candidate rows. A
        // candidate degree of freedom handled by a Dirichlet boundary condition
        // would see its reaction removed by the projection without being
        // noticed: the degrees of freedom on which such a constraint acts are
        // collected and checked here, as for the constraints exposing rows
        if (const auto* contact =
                dynamic_cast<const ContactConstraintBase*>(c.get())) {
          auto contact_dofs = mfem::Array<int>{};
          contact->getContactDofs(contact_dofs);
          for (const auto dof : contact_dofs) {
            if (std::find(essential_dofs.begin(), essential_dofs.end(),
                          static_cast<size_type>(dof)) !=
                essential_dofs.end()) {
              return error(
                  "ConstraintEnforcement::build: constrained degrees of "
                  "freedom cannot be handled by Dirichlet boundary "
                  "conditions");
            }
          }
        }
        continue;
      }
      if (d.Size() != B.Height()) {
        return error(
            "ConstraintEnforcement::build: the size of the constraint "
            "right-hand side does not match the number of constraint rows");
      }
      if (c->getStrategy() == Strategy::LagrangeMultipliers) {
        if (par) {
          return error(
              "ConstraintEnforcement::build: constraints enforced by "
              "Lagrange multipliers are not supported in parallel "
              "computations");
        }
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
    // blocks; each degree of freedom must belong to a single block, as
    // required by the elimination strategy, see the documentation of
    // mfem::EliminationProjection
    const std::set<size_type> essential_set{essential_dofs.begin(),
                                            essential_dofs.end()};
    std::map<size_type, size_type> block_of_dof;
    for (const auto& c : constraints) {
      const auto& B = c->getConstraintMatrix();
      if (c->getStrategy() == Strategy::LagrangeMultipliers ||
          B.Height() == 0) {
        continue;
      }
      const auto& rs = c->getRowStarts();
      const real tol = getMethodTolerance(ctx, *c);
      for (int k = 0; k + 1 != rs.Size(); ++k) {
        const int first_row = rs[k];
        const int last_row = rs[k + 1];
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
            if (std::abs(B.GetRowEntries(r)[j]) > tol &&
                secondary_block.find(col) == secondary_block.end()) {
              found = col;
              break;
            }
          }
          if (found < 0) {
            return error(
                "ConstraintEnforcement::build: degenerate "
                "constraint row");
          }
          secondary_block.insert(found);
          secondary.Append(found);
        }
        // columns involved in the block
        auto columns = std::set<size_type>{};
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
            return error(
                "ConstraintEnforcement::build: blocks of constraints must "
                "not share degrees of freedom");
          }
          block_of_dof[col] = this->blocks.size();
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
          if (secondary_block.find(col) == secondary_block.end()) {
            primary.Append(col);
          }
        }
        // computing the elimination map
        auto rows = mfem::Array<int>{};
        for (int r = first_row; r != last_row; ++r) {
          rows.Append(r);
        }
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
        if (max_abs > 1.0e-10) {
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
      this->projector->Mult(this->work_vector, du_p);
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
      this->projector->MultTranspose(r, w);
    } else {
      this->lifting_map_transpose->Mult(r, w);
    }
  }  // end of projectTranspose

  void ConstraintEnforcement::lift(const mfem::Vector& du_p,
                                   mfem::Vector& du) const noexcept {
    if (this->parallel) {
      this->projector->Mult(du_p, du);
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
    auto* P_sparse = this->projector->AssembleExact();
    mfem::HypreParMatrix P_hypre(J.GetComm(), J.GetGlobalNumRows(),
                                 J.GetRowStarts(), P_sparse);
    P_hypre.CopyRowStarts();
    P_hypre.CopyColStarts();
    auto* Jred = mfem::RAP(&J, &P_hypre);
    if (J_extra != nullptr) {
      // adding the extra jacobian, e.g. the consistent tangent of a friction
      // law which is not part of the problem jacobian: it is reduced with
      // the same projection operator and added to the reduced jacobian. The
      // extra jacobian is a local sparse matrix sharing the row partitioning
      // of the problem jacobian and must be finalized
      mfem::HypreParMatrix J_extra_hypre(J.GetComm(), J.GetGlobalNumRows(),
                                         J.GetRowStarts(), J_extra);
      auto* J_extra_red = mfem::RAP(&J_extra_hypre, &P_hypre);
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
    delete P_sparse;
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

#endif /* MFEM_USE_MPI */

  void ConstraintEnforcement::assembleCoupledSystem(
      const mfem::SparseMatrix& reduced,
      const mfem::Vector& r_p,
      const mfem::Vector& u,
      mfem::SparseMatrix& A,
      mfem::Vector& b,
      const mfem::Array<int>* prescribed_rows,
      const mfem::Vector* prescribed_targets,
      const mfem::SparseMatrix* equilibrium_couplings) const noexcept {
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
    // (1, 1) block: += B^T B, (1, 2) block: B^T and (2, 1) block: B
    for (int row = 0; row != R; ++row) {
      const auto replaced = is_prescribed(row);
      const auto row_size = this->lifted_multiplier_matrix->RowSize(row);
      for (int j = 0; j != row_size; ++j) {
        const auto col = this->lifted_multiplier_matrix->GetRowColumns(row)[j];
        const auto v = this->lifted_multiplier_matrix->GetRowEntries(row)[j];
        // (1, 2) block: the multiplier increment enters the equilibrium even
        // when the equality row is replaced, since the traction acts on the
        // nodes
        A.Add(col, Np + row, v);
        if (!replaced) {
          // (1, 1) block: += B^T B and (2, 1) block: B
          A.Add(Np + row, col, v);
          for (int k = 0; k != row_size; ++k) {
            A.Add(col, this->lifted_multiplier_matrix->GetRowColumns(row)[k],
                  v * this->lifted_multiplier_matrix->GetRowEntries(row)[k]);
          }
        }
      }
      if (is_prescribed(row)) {
        // the multiplier of the row is prescribed: its equality row is
        // replaced by a Dirichlet row on the multiplier increment
        A.Add(Np + row, Np + row, 1.0);
      }
    }
    // (1, 2) block: extension by the couplings between the equilibrium
    // equations and the multipliers, e.g. the dependence of the saturated
    // friction load on the normal multiplier of the SemiSmoothNewton method
    if (equilibrium_couplings != nullptr) {
      for (int i = 0; i != equilibrium_couplings->NumRows(); ++i) {
        for (int j = 0; j != equilibrium_couplings->RowSize(i); ++j) {
          A.Add(i, Np + equilibrium_couplings->GetRowColumns(i)[j],
                equilibrium_couplings->GetRowEntries(i)[j]);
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