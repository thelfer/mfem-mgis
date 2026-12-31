/*!
 * \file   src/FrictionAccumulation.cxx
 * \brief  This file implements the shared friction accumulation helpers
 * \author Thomas Helfer
 * \date   27/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <memory>
#include <vector>
#include "MFEMMGIS/Constraints/FrictionAccumulation.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/Constraints/ConstraintEnforcement.hxx"

namespace mfem_mgis {

  namespace {

    //! \brief fill the normal contact multipliers of a contact constraint,
    //! which set the friction bound
    //! \param[in] c: contact constraint
    //! \param[in] row_offset: global row offset of the constraint in the
    //! layout of the multiplier estimate
    //! \param[out] multipliers: normal forces supported by the contacted
    //! nodes, associated with the exposed rows of the constraint
    //! \param[in] enforcement: the constraint enforcement mechanism, which
    //! provides the multipliers of the constraints enforced by Lagrange
    //! multipliers
    //! \param[in] elimination_multiplier_estimate: estimate of the Lagrange
    //! multipliers of the constraints enforced by elimination, or a null
    //! pointer
    //! \note this is the shared implementation of the friction bound fill,
    //! lifted from the constrained Newton solver, see issue #593
    void fillConstraintFrictionMultipliers(
        const AbstractConstraint& c,
        int row_offset,
        mfem::Vector& multipliers,
        const ConstraintEnforcement& enforcement,
        const mfem::Vector* elimination_multiplier_estimate) noexcept {
      const auto n_rows = c.getConstraintMatrix().Height();
      multipliers.SetSize(n_rows);
      if (c.getStrategy() == Strategy::LagrangeMultipliers) {
        // the multipliers conjugate to the exposed rows are the multipliers
        // stored in the enforcement: they are conjugate to the rows of the
        // multiplier matrix, which are the contact rows equilibrated by their
        // norm, hence they are equal to the normal forces supported by the
        // contacted nodes. The contact pressures recovered by
        // ConstrainedNewtonSolver::getLagrangeMultipliers are obtained by
        // dividing these multipliers by the row norms, see
        // ConstraintEnforcement::multiplier_row_scales
        //
        // The row offset of the constraint in the multiplier matrix is read
        // from the records of the enforcement, which carry the exact offsets:
        // the extra rows owned by the process (the tie rows and the global
        // rows, issue #572) shift the rows of the following constraints, and
        // an offset recomputed from the constraint matrix heights would read
        // the multipliers of another constraint, see the audit of the
        // RigidBodyContact code (finding 1.1). A constraint without record,
        // e.g. right after a reset of the enforcement data, sees a zero
        // bound
        const auto* const record = [&c, &enforcement]() noexcept
            -> const ConstraintEnforcement::MultiplierRecord* {
          for (const auto& r : enforcement.multiplier_records) {
            if (r.constraint == &c) {
              return &r;
            }
          }
          return nullptr;
        }();
        for (int j = 0; j != n_rows; ++j) {
          // the multipliers of the exposed rows are unavailable when the rows
          // were not yet exposed at the last build of the enforcement, e.g.
          // right after the active set of the contact constraint became active:
          // they are then zero, which keeps the friction bound at zero and the
          // friction force inactive for one internal solve
          multipliers[j] =
              (record != nullptr) &&
                      (record->row_offset + j < enforcement.multipliers.Size())
                  ? enforcement.multipliers[record->row_offset + j]
                  : real{0.0};
        }
      } else {
        // the multipliers recovered for the constraints enforced by elimination
        // are conjugate to the exposed rows, hence the normal forces supported
        // by the contacted nodes are obtained by multiplying them by the norms
        // of the exposed rows. The estimate may be unavailable, e.g. right
        // after the constraint data has been rebuilt: the bound is then zero.
        //
        // The friction bound reads this estimate, refreshed at each Newton step
        // by the NewtonStep method of the constrained Newton solver, while the
        // release criterion of the contact membership
        // (RigidBodyUnilateralContact::releaseTensileRows) reads the vector
        // back-computed by ConstrainedNewtonSolver::getLagrangeMultipliers at
        // the active-set iterations: both are back-computations of the same
        // quantity (-B_s^{-T} r_s at the slaved degrees of freedom), refreshed
        // at different cadences. The split is deliberate: the release criterion
        // needs the estimate at the active-set iteration, right after an
        // internal solve has converged, while the friction bound needs an
        // estimate self-consistent with the load it generates at the Newton
        // step. With the NewtonStep method the two are consistent at the
        // tolerance of the route; unifying them on the NewtonStep estimate is
        // a cleanup candidate, see the audit of PR #584 (finding 5.3)
        const auto& B = c.getConstraintMatrix();
        for (int j = 0; j != n_rows; ++j) {
          auto row_norm = real{0.0};
          for (int k = 0; k != B.RowSize(j); ++k) {
            const auto v = B.GetRowEntries(j)[k];
            row_norm += v * v;
          }
          row_norm = std::sqrt(row_norm);
          multipliers[j] =
              (elimination_multiplier_estimate != nullptr) &&
                      (row_offset + j < elimination_multiplier_estimate->Size())
                  ? (*elimination_multiplier_estimate)[row_offset + j] *
                        row_norm
                  : real{0.0};
        }
      }
    }  // end of fillConstraintFrictionMultipliers

  }  // end of anonymous namespace

  void backComputeMultipliers(
      const std::vector<std::unique_ptr<AbstractConstraint>>& constraints,
      const ConstraintEnforcement& enforcement,
      const mfem::Vector& residual,
      mfem::Vector& lambda) noexcept {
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
    // the components of the residual associated with the slaved degrees of
    // freedom of each block. At the solution of the constrained problem, the
    // residual belongs to the range of `C^T`, i.e. `r = -C^T lambda`, hence,
    // block per block, `lambda_k = -B_s^{-T} r_s`; at any other estimate of
    // the solution, this recovery is an estimate of the multipliers
    for (std::size_t k = 0; k != enforcement.blocks.size(); ++k) {
      const auto& block = enforcement.blocks[k];
      const auto& eliminator = enforcement.eliminators[k];
      // index of the constraint owning the block
      std::size_t ci = 0;
      for (; ci != enforcement.constraints_order.size(); ++ci) {
        if (enforcement.constraints_order[ci] == block.constraint) {
          break;
        }
      }
      if (ci == enforcement.constraints_order.size()) {
        // a failed lookup would index the offsets out of bounds: the estimate
        // is left unchanged, as the friction bound is then not significant
        continue;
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
              moff + r < enforcement.multipliers.Size()
                  ? enforcement.multipliers[moff + r] /
                        enforcement.multiplier_row_scales[moff + r]
                  : real{0.0};
        }
        moff += h;
        // the extra rows of this constraint, owned by this process: the tie
        // row and the global rows, see issue #572. They are not exposed, but
        // they shift the rows of the following constraints
        for (const auto& extra : enforcement.extra_rows) {
          if ((extra.constraint == constraints[ci].get()) &&
              (extra.row != -1)) {
            ++moff;
          }
        }
      }
    }
  }  // end of backComputeMultipliers

  bool addFrictionContributions(
      Context& ctx,
      const std::vector<std::unique_ptr<AbstractConstraint>>& constraints,
      const mfem::Vector& u,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian,
      const ConstraintEnforcement& enforcement,
      const mfem::Vector* elimination_multiplier_estimate) noexcept {
    // row offset of each constraint in the layout of the multiplier estimate:
    // the row offset of a constraint enforced by Lagrange multipliers in the
    // multiplier matrix is read from the records of the enforcement by
    // fillConstraintFrictionMultipliers, the extra rows owned by the process
    // shifting the rows of the following constraints, see finding 1.1 of the
    // audit of the RigidBodyContact code
    auto row_offset = 0;
    for (const auto& c : constraints) {
      const auto n_rows = c->getConstraintMatrix().Height();
      if (auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          auto normal_multipliers = mfem::Vector{};
          fillConstraintFrictionMultipliers(
              *c, row_offset, normal_multipliers, enforcement,
              elimination_multiplier_estimate);
          if (!contact->addFrictionContribution(ctx, u, normal_multipliers,
                                                residual, jacobian)) {
            return false;
          }
        }
      }
      row_offset += n_rows;
    }
    return true;
  }  // end of addFrictionContributions

  void finalizeFrictionTangent(mfem::SparseMatrix& jacobian,
                               const std::vector<size_type>& essential_dofs,
                               const bool parallel) noexcept {
    // the friction tangent has been added without finalizing it, see
    // addFrictionContributions
    jacobian.Finalize();
    if (parallel) {
      // the rows and the columns of the essential degrees of freedom are
      // eliminated from the jacobian of the problem, hence from the friction
      // tangent, as the friction residual is zeroed at the essential degrees
      // of freedom. In sequential computations there is nothing to strip:
      // the essential degrees of freedom are not primary degrees of freedom
      auto is_essential = std::vector<char>(jacobian.Height(), 0);
      for (const auto i : essential_dofs) {
        is_essential[i] = 1;
      }
      for (int i = 0; i != jacobian.Height(); ++i) {
        for (int k = 0; k != jacobian.RowSize(i); ++k) {
          if (is_essential[i] || is_essential[jacobian.GetRowColumns(i)[k]]) {
            jacobian.GetRowEntries(i)[k] = real{0};
          }
        }
      }
    }
  }  // end of finalizeFrictionTangent

}  // end of namespace mfem_mgis