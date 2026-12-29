/*!
 * \file   src/ConstrainedNewtonSolver.cxx
 * \brief  This file implements the `ConstrainedNewtonSolver` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <cmath>
#include <cstdlib>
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
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"
#include "MFEMMGIS/Constraints/ConstraintEnforcement.hxx"
#include "MFEMMGIS/Constraints/FrictionAccumulation.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Utilities/SolverUtilities.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementationBase.hxx"
#include "MFEMMGIS/NonLinearSolvers/AccelerationAlgorithms/AccelerationAlgorithm.hxx"
#include "MFEMMGIS/NonLinearSolvers/ConstrainedNewtonSolver.hxx"

namespace mfem_mgis {

#ifdef MFEM_USE_MPI

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<true>& p)
      : NewtonSolverBase(p),
        enforcement(p.getConstraintEnforcement()) {
  }  // end of ConstrainedNewtonSolver

#endif /* MFEM_USE_MPI */

  ConstrainedNewtonSolver::ConstrainedNewtonSolver(
      NonLinearEvolutionProblemImplementation<false>& p)
      : NewtonSolverBase(p),
        enforcement(p.getConstraintEnforcement()) {
  }  // end of ConstrainedNewtonSolver

  std::vector<std::string>
  ConstrainedNewtonSolver::getSpecificParametersList() noexcept {
    return {"MaximumActiveSetIterations", "FrozenTangent", "Acceleration"};
  }  // end of getSpecificParametersList

  bool ConstrainedNewtonSolver::setSolverParameters(
      Context& ctx, const Parameters& params) noexcept {
    // the parameters specific to this solver are extracted and validated
    // here; the other parameters are validated and consumed by the base
    // solver
    auto validator = ParametersValidator{}
        .addStrictlyPositiveIntegerCheck(
            "MaximumActiveSetIterations",
            "maximum number of active-set iterations performed for unilateral "
            "constraints")
        .add<bool>(
            "FrozenTangent",
            "activate the constant-operator solve mode: the jacobian of the "
            "internal Newton solves is assembled once and frozen during the "
            "remaining iterations of each solve")
        .add<std::string>(
            "Acceleration",
            "fixed-point acceleration of the chord iteration created by the "
            "frozen tangent");
    auto osubparams = extract(ctx, params, getSpecificParametersList());
    if (isInvalid(osubparams)) {
      return false;
    }
    if (!validator.validate(ctx, *osubparams)) {
      return false;
    }
    if (contains(*osubparams, "MaximumActiveSetIterations")) {
      const auto o = get<int>(ctx, *osubparams, "MaximumActiveSetIterations");
      if (isInvalid(o)) {
        return false;
      }
      this->max_active_set_iterations = *o;
    }
    if (contains(*osubparams, "FrozenTangent")) {
      const auto ob = get<bool>(ctx, *osubparams, "FrozenTangent");
      if (isInvalid(ob)) {
        return false;
      }
      this->frozen_tangent = *ob;
      // the frozen jacobian is valid only for the constraint data and the
      // problem state of the resolution it was assembled with: a change of
      // the mode discards it
      this->resetFrozenTangentState();
    }
    if (contains(*osubparams, "Acceleration")) {
      const auto os = get<std::string>(ctx, *osubparams, "Acceleration");
      if (isInvalid(os)) {
        return false;
      }
      const auto& acceleration_name = *os;
      // the acceleration carries the inner convergence of the chord iteration:
      // without the frozen tangent, the Newton iteration carries the exact
      // tangent and converges quadratically, there is no slow fixed-point
      // convergence to carry
      if ((acceleration_name != "None") && (!this->frozen_tangent)) {
        return ctx.registerErrorMessage(
            "the Acceleration parameter is only meaningful when the "
            "FrozenTangent parameter is true");
      }
      // the valid acceleration algorithms: the factory returns a null pointer
      // for any other value, i.e. no acceleration
      static const std::vector<std::string> valid_accelerations{
          "None",   "CrossSecant", "UAnderson",    "Steffensen",
          "Secant", "AlternateSecant", "Alternate2Delta", "AlternateDelta2",
          "CrossedDelta2", "IronsTuck", "Castem"};
      if (std::find(valid_accelerations.begin(), valid_accelerations.end(),
                    acceleration_name) == valid_accelerations.end()) {
        return ctx.registerErrorMessage("invalid Acceleration parameter '" +
                                        acceleration_name +
                                        "': expected 'None' or one of the "
                                        "acceleration algorithms");
      }
      if (acceleration_name == "None") {
        this->acceleration.reset();
      } else {
        this->acceleration =
            make_acceleration_algorithm(acceleration_name, *osubparams);
        if (this->acceleration == nullptr) {
          return ctx.registerErrorMessage("cannot create the '" +
                                          acceleration_name +
                                          "' acceleration algorithm");
        }
      }
    }
    return NonLinearSolverBase::setSolverParameters(
        ctx, remove(params, getSpecificParametersList()));
  }  // end of ConstrainedNewtonSolver::setSolverParameters

  bool ConstrainedNewtonSolver::areMultiPointConstraintsEnforced()
      const noexcept {
    return true;
  }  // end of areMultiPointConstraintsEnforced

  bool ConstrainedNewtonSolver::buildConstraintData() const noexcept {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::buildConstraintData",
                              this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    this->constraint_data_is_built = false;
    // the lifting map of the constraints enforced by elimination changes with
    // the constraint data: the frozen jacobian, reduced by the previous
    // lifting map, is discarded, see issue #594
    this->resetFrozenTangentState();
    // the enforcement registers its errors in an execution context; `Mult`
    // may be called without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    const auto& constraints = this->problem.getConstraints();
    const auto essential_dofs =
        this->problem.getEssentialDegreesOfFreedom();
    const auto& fed = this->problem.getFiniteElementDiscretization();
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
    }
#endif /* MFEM_USE_MPI */
    this->resizeWorkVectors();
    this->constraint_records.clear();
    this->constraint_records.reserve(constraints.size());
    for (const auto& c : constraints) {
      this->constraint_records.push_back(ConstraintRecord{
          c.get(), c->getStrategy(), c->getConstraintMatrix().Height(),
          c->getConstraintMatrix(),
          c->getGlobalRows() != nullptr ? *(c->getGlobalRows())
                                        : mfem::SparseMatrix{0, 0}});
    }
    this->constraint_data_is_built = true;
    return true;
  }  // end of buildConstraintData

  bool ConstrainedNewtonSolver::refreshConstraintRows(
      const mfem::Vector& u) const noexcept {
    // the enforcement registers its errors in an execution context; `Mult`
    // may be called without one, so a fallback context is created when needed
    // (same pattern as buildConstraintData)
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    const auto& constraints = this->problem.getConstraints();
    // the rows of the constraints enforced by Lagrange multipliers are
    // refreshed at the current estimate of the unknowns, without changing
    // the active set: the Newton iteration then drives the residual of the
    // continuous constraint to zero, and the consistent tangent assembled by
    // the enforcement, curvature term included, is its exact tangent. The
    // rows of the constraints enforced by elimination are left untouched:
    // they enter the lifting map, which is rebuilt only at the active-set
    // iterations
    auto ok = true;
    for (const auto& c : constraints) {
      if (c->getStrategy() != Strategy::LagrangeMultipliers) {
        continue;
      }
      // the non short-circuit update refreshes as many constraints as
      // possible: the enforcement sync below mirrors what has been refreshed,
      // a failed refresh leaving its constraint unchanged
      ok &= c->refreshConstraintRows(ctx, u);
    }
    // the enforcement data are synced with the refreshed rows: multiplier
    // matrix, right-hand sides and lifted quantities
    ok &= this->enforcement.refreshMultiplierRows(ctx);
    // the records of the solver are re-snapshotted: the enforcement data are
    // synced with the refreshed rows, so the records must not report a change
    // and trigger a full rebuild at the next `Mult`
    for (std::size_t k = 0; k != this->constraint_records.size(); ++k) {
      const auto* const c = this->constraint_records[k].constraint_ptr;
      if (c->getStrategy() != Strategy::LagrangeMultipliers) {
        continue;
      }
      this->constraint_records[k].rows = c->getConstraintMatrix();
    }
    return ok;
  }  // end of refreshConstraintRows

  void ConstrainedNewtonSolver::resizeWorkVectors() const noexcept {
    const auto n = this->is_parallel_computation
                       ? this->Height()
                       : this->enforcement.primaryDofs().Size();
    this->work_primary.SetSize(n);
    this->work_correction.SetSize(n);
    this->work_multiplier_rows.SetSize(
        this->enforcement.multiplier_matrix.Height());
  }  // end of resizeWorkVectors

  //! \return if the given (finalized) matrices have the same entries
  [[nodiscard]] static bool haveSameEntries(
      const mfem::SparseMatrix& a, const mfem::SparseMatrix& b) noexcept {
    if (a.Height() != b.Height()) {
      return false;
    }
    for (int r = 0; r != a.Height(); ++r) {
      const auto n = a.RowSize(r);
      if ((n != b.RowSize(r)) ||
          (!std::equal(a.GetRowColumns(r), a.GetRowColumns(r) + n,
                       b.GetRowColumns(r))) ||
          (!std::equal(a.GetRowEntries(r), a.GetRowEntries(r) + n,
                       b.GetRowEntries(r)))) {
        return false;
      }
    }
    return true;
  }  // end of haveSameEntries

  bool ConstrainedNewtonSolver::isConstraintDataUpToDate() const noexcept {
    const auto& constraints = this->problem.getConstraints();
    // a Dirichlet boundary condition may have been added since the last build
    const auto essential_dofs =
        this->problem.getEssentialDegreesOfFreedom();
    const auto up_to_date =
        this->constraint_data_is_built && this->enforcement.isBuilt() &&
        this->enforcement.hasEssentialDegreesOfFreedom(essential_dofs) &&
        (this->constraint_records.size() == constraints.size()) &&
        std::equal(
            this->constraint_records.begin(), this->constraint_records.end(),
            constraints.begin(), constraints.end(),
            [](const auto& record, const auto& c) {
              const auto* const G = c->getGlobalRows().get();
              return (record.constraint_ptr == c.get()) &&
                     (record.strategy == c->getStrategy()) &&
                     (record.number_of_rows ==
                      c->getConstraintMatrix().Height()) &&
                     haveSameEntries(record.rows, c->getConstraintMatrix()) &&
                     ((G == nullptr) ? (record.global_rows.Height() == 0)
                                     : haveSameEntries(record.global_rows, *G));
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
    auto& enforcement = this->enforcement;
    const auto& M = enforcement.multiplier_matrix;
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the jacobian of the problem is a hypre parallel matrix: the
      // characteristic stiffness of each row is the largest diagonal term
      // among the degrees of freedom of the row, including the remote columns
      // of the extra rows, which are gathered with an allgatherv, see
      // ConstraintEnforcement::computeMultiplierRowStiffnesses. The method is
      // called by all the processes, even the ones owning no multiplier row,
      // else the collective calls would not be synchronized
      auto* const J = dynamic_cast<mfem::HypreParMatrix*>(
          &(this->oper->GetGradient(u)));
      MFEM_VERIFY(J != nullptr,
                  "ConstrainedNewtonSolver::computeMultiplierRowStiffnesses: "
                  "the jacobian of the problem must be a hypre parallel "
                  "matrix");
      enforcement.computeMultiplierRowStiffnesses(this->comm, *J);
      return;
    }
#endif /* MFEM_USE_MPI */
    if (enforcement.multiplier_row_stiffnesses.Size() == M.Height()) {
      return;
    }
    this->computeJacobianDiagonal(u);
    this->enforcement.computeMultiplierRowStiffnesses(this->jacobian_diagonal);
  }  // end of computeMultiplierRowStiffnesses

  void ConstrainedNewtonSolver::computeJacobianDiagonal(
      const mfem::Vector& u) const {
    auto is_computed = this->jacobian_diagonal.Size() == this->Height();
#ifdef MFEM_USE_MPI
    // a process may have no degree of freedom, and the assembly is collective
    if (this->is_parallel_computation) {
      is_computed = isTrueOnAllProcesses(this->comm, is_computed);
    }
#endif /* MFEM_USE_MPI */
    if (is_computed) {
      return;
    }
    auto& J = this->oper->GetGradient(u);
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      const auto* const Jh = dynamic_cast<const mfem::HypreParMatrix*>(&J);
      MFEM_VERIFY(Jh != nullptr,
                  "ConstrainedNewtonSolver::computeJacobianDiagonal: the "
                  "jacobian of the problem must be a hypre parallel matrix");
      Jh->GetDiag(this->jacobian_diagonal);
      return;
    }
#endif /* MFEM_USE_MPI */
    const auto* const Js = dynamic_cast<const mfem::SparseMatrix*>(&J);
    MFEM_VERIFY(Js != nullptr,
                "ConstrainedNewtonSolver::computeJacobianDiagonal: the "
                "jacobian of the problem must be a sparse matrix");
    Js->GetDiag(this->jacobian_diagonal);
  }  // end of computeJacobianDiagonal

  void ConstrainedNewtonSolver::computeParticularSolution() const noexcept {
    // the right-hand side of the constraints may have been updated since the
    // last time step
    const auto& constraints = this->problem.getConstraints();
    std::vector<const mfem::Vector*> rhs;
    std::vector<const mfem::Vector*> global_rhs;
    rhs.reserve(constraints.size());
    global_rhs.reserve(constraints.size());
    for (const auto& c : constraints) {
      rhs.push_back(&c->getConstraintRHS());
      // the right-hand side of the global rows is the absolute right-hand
      // side in the nonlinear solver, see
      // ConstraintEnforcement::particularSolution
      global_rhs.push_back(&c->getGlobalRowsRHS());
    }
    auto g = mfem::Vector(this->Height());
    this->enforcement.particularSolution(rhs, global_rhs, g);
  }  // end of computeParticularSolution

  void ConstrainedNewtonSolver::project(mfem::Vector& u) const noexcept {
    this->enforcement.project(u);
  }  // end of project

  void ConstrainedNewtonSolver::markResolutionFailure() const noexcept {
    // the statistics reported through the MFEM iterative solver interface are
    // reset so that they are consistent with the converged flag: every failure
    // path of `Mult` shall call this method
    this->converged = 0;
    this->final_iter = size_type{};
    this->final_norm = std::numeric_limits<real>::max();
    this->iterations_information.clear();
  }  // end of markResolutionFailure

  void ConstrainedNewtonSolver::resetFrozenTangentState() const noexcept {
    // the frozen jacobian is discarded: it is valid only for the constraint
    // data and the problem state of the resolution it was assembled with, and
    // the linear solver may be set again between two resolutions, see the
    // FrozenTangent parameter of setSolverParameters and issue #594
    this->frozen_jacobian.reset();
#ifdef MFEM_USE_MPI
    this->frozen_jacobian_parallel.reset();
#endif /* MFEM_USE_MPI */
    this->frozen_jacobian_is_set = false;
    if (this->acceleration != nullptr) {
      this->acceleration->reset();
    }
  }  // end of resetFrozenTangentState

  bool ConstrainedNewtonSolver::postProcessUnknownsEstimate(
      mfem::Vector& x, const mfem::Vector& c, size_type update) const noexcept {
    // the acceleration is the extension point of the chord iteration created
    // by the frozen tangent: it does nothing when no acceleration is selected
    // or when the constant-operator solve mode is inactive, see the
    // Acceleration and FrozenTangent parameters of setSolverParameters
    if ((this->acceleration == nullptr) || (!this->frozen_tangent)) {
      return true;
    }
    // the updated estimate is the value of the chord iteration map at the
    // previous estimate: the previous estimate is recovered from the update
    // and the correction, x_previous = x + c
    this->acceleration_previous_estimate.SetSize(x.Size());
    for (int i = 0; i != x.Size(); ++i) {
      this->acceleration_previous_estimate[i] = x[i] + c[i];
    }
    // the iteration history is reset at the first update of each internal
    // solve: the chord iteration map changes with the active set and with the
    // constraint data, see resetFrozenTangentState
    if (update == 1) {
      this->acceleration->reset();
    }
    this->acceleration_estimate.SetSize(x.Size());
    this->acceleration->execute(this->acceleration_previous_estimate, x,
                                this->acceleration_estimate, update);
    // the accelerated estimate is an iteration parameter: a non-finite
    // extrapolation is rejected and the updated estimate is kept, the
    // integration trial of the next iteration being the guard against an
    // estimate outside the domain where the material is integrable
    auto is_finite = true;
    for (int i = 0; (i != x.Size()) && is_finite; ++i) {
      is_finite = std::isfinite(this->acceleration_estimate[i]);
    }
    if (is_finite) {
      x = this->acceleration_estimate;
    }
    return true;
  }  // end of postProcessUnknownsEstimate

  void ConstrainedNewtonSolver::diagnoseMultiplierRowDependence(
      Context& ctx) const {
    // the Gram matrix of the rows owned by this process is built and
    // decomposed: the cost grows as the cube of the number of rows, so the
    // diagnosis is skipped when a process owns more rows than this bound
    constexpr auto max_diagnosed_rows = 1024;
    const auto m = this->enforcement.multiplier_matrix.Height();
    auto can_check = (m != 0) && (m <= max_diagnosed_rows);
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the decision must be the same on all the processes: a process may own
      // no row, or more rows than the bound, while another one owns few rows
      can_check = isTrueOnAnyProcess(this->comm, can_check);
    }
#endif /* MFEM_USE_MPI */
    // the processes which cannot check the rows do not return early: the
    // synchronization of the verdict below is collective
    auto found = false;
    std::vector<int> involved;
    if (can_check) {
      const auto& M = this->enforcement.multiplier_matrix;
      // the extra row owned by this process, if any: its remote entries are
      // stored in the record, its columns being numbered in the global true dof
      // numbering
      const auto extra_of_row =
          [&](const int row) noexcept
          -> const ConstraintEnforcement::ExtraRow* {
        for (const auto& extra : this->enforcement.extra_rows) {
          if (extra.row == row) {
            return &extra;
          }
        }
        return nullptr;
      };
      // inner product of two rows owned by this process: the local entries are
      // merged, the rows being finalized hence their columns sorted, and the
      // remote entries of the extra rows are matched by their global number.
      // The inner product is exact for two rows owned by the same process: an
      // ordinary row has no remote column, and the columns of an extra row are
      // numbered either locally or globally
      const auto dot = [&](const int i, const int j) noexcept -> real {
        auto s = real{};
        const auto* const ci = M.GetRowColumns(i);
        const auto* const cj = M.GetRowColumns(j);
        const auto* const ei = M.GetRowEntries(i);
        const auto* const ej = M.GetRowEntries(j);
        auto pi = 0;
        auto pj = 0;
        while ((pi != M.RowSize(i)) && (pj != M.RowSize(j))) {
          if (ci[pi] == cj[pj]) {
            s += ei[pi] * ej[pj];
            ++pi;
            ++pj;
          } else if (ci[pi] < cj[pj]) {
            ++pi;
          } else {
            ++pj;
          }
        }
        const auto* const xi = extra_of_row(i);
        const auto* const xj = extra_of_row(j);
        if ((xi != nullptr) && (xj != nullptr)) {
          // the remote columns may be unsorted: linear search
          for (auto k = 0; k != xi->remote_columns.Size(); ++k) {
            for (auto l = 0; l != xj->remote_columns.Size(); ++l) {
              if (xi->remote_columns[k] == xj->remote_columns[l]) {
                s += xi->remote_entries[k] * xj->remote_entries[l];
                break;
              }
            }
          }
        }
        return s;
      };
      // the Gram matrix: the rows are equilibrated, hence its diagonal is one
      auto G = std::vector<real>(m * m, 0.0);
      for (auto i = 0; i != m; ++i) {
        G[i * m + i] = dot(i, i);
        for (auto j = i + 1; j != m; ++j) {
          const auto v = dot(i, j);
          G[i * m + j] = v;
          G[j * m + i] = v;
        }
      }
      // LU decomposition without pivoting: the Gram matrix is symmetric
      // positive semi-definite with a diagonal of one, so a pivot below the
      // tolerance indicates that the row is a linear combination of the
      // preceding ones
      constexpr auto pivot_tolerance = real{1e-10};
      auto zero_pivot = -1;
      for (auto k = 0; (k != m) && (zero_pivot < 0); ++k) {
        if (std::abs(G[k * m + k]) <= pivot_tolerance) {
          zero_pivot = k;
          break;
        }
        for (auto i = k + 1; i != m; ++i) {
          const auto f = G[i * m + k] / G[k * m + k];
          G[i * m + k] = f;
          for (auto j = k + 1; j != m; ++j) {
            G[i * m + j] -= f * G[k * m + j];
          }
        }
      }
      found = zero_pivot >= 0;
      if (found) {
        // the constraints involved in the dependence: a null vector of the
        // Gram matrix is computed by back substitution in U, with the free
        // variable set to one and the others above the zero pivot set to zero
        auto w = std::vector<real>(m, 0.0);
        w[zero_pivot] = 1.0;
        auto back_substitution_ok = true;
        for (auto i = zero_pivot - 1; (i >= 0) && back_substitution_ok; --i) {
          if (std::abs(G[i * m + i]) <= pivot_tolerance) {
            back_substitution_ok = false;
            break;
          }
          auto s = G[i * m + zero_pivot];
          for (auto j = i + 1; j != zero_pivot; ++j) {
            s += G[i * m + j] * w[j];
          }
          w[i] = -s / G[i * m + i];
        }
        if (back_substitution_ok) {
          auto max_w = real{};
          for (const auto v : w) {
            max_w = std::max(max_w, std::abs(v));
          }
          // the constraint of each significant row: the records give the range
          // of the rows of each constraint, in constraint order
          const auto& records = this->enforcement.multiplier_records;
          const auto& cs = this->problem.getConstraints();
          for (auto i = 0; i != m; ++i) {
            if (std::abs(w[i]) > 1e-8 * max_w) {
              for (const auto& record : records) {
                if ((i >= record.row_offset) &&
                    (i < record.row_offset + record.number_of_rows)) {
                  for (size_t c = 0; c != cs.size(); ++c) {
                    if (cs[c].get() == record.constraint) {
                      involved.push_back(static_cast<int>(c));
                      break;
                    }
                  }
                  break;
                }
              }
            }
          }
        }
      }
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the verdict is the same on all the processes and the indices of the
      // constraints involved in the dependence are gathered: the error message
      // is the same on all the processes
      found = isTrueOnAnyProcess(this->comm, found);
      if (found) {
        auto nranks = 1;
        MPI_Comm_size(this->comm, &nranks);
        const auto my_count = static_cast<int>(involved.size());
        auto all_counts = std::vector<int>(nranks, 0);
        // each process sends its own count: the counts are gathered in rank
        // order into `all_counts`
        MPI_Allgather(&my_count, 1, MPI_INT, all_counts.data(), 1, MPI_INT,
                      this->comm);
        auto displs = std::vector<int>(nranks, 0);
        auto total = 0;
        for (auto p = 0; p != nranks; ++p) {
          displs[p] = total;
          total += all_counts[p];
        }
        auto gathered = std::vector<int>(total);
        MPI_Allgatherv(involved.data(), my_count, MPI_INT, gathered.data(),
                       all_counts.data(), displs.data(), MPI_INT, this->comm);
        involved = std::move(gathered);
      }
    }
#endif /* MFEM_USE_MPI */
    if (!found) {
      // no dependence detected: the caller keeps its generic message
      return;
    }
    std::sort(involved.begin(), involved.end());
    involved.erase(std::unique(involved.begin(), involved.end()),
                   involved.end());
    if (involved.empty()) {
      std::ignore = ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::Mult: the multiplier rows are linearly "
          "dependent, which makes the coupled system singular");
      return;
    }
    auto msg = std::string{
        "ConstrainedNewtonSolver::Mult: the multiplier rows are linearly "
        "dependent, which makes the coupled system singular: the dependent "
        "rows belong to the "};
    msg +=
        involved.size() == 1 ? "constraint with index "
                             : "constraints with indices ";
    for (size_t i = 0; i != involved.size(); ++i) {
      if (i != 0) {
        msg += (i + 1 == involved.size()) ? " and " : ", ";
      }
      msg += std::to_string(involved[i]);
    }
    std::ignore = ctx.registerErrorMessage(msg);
  }  // end of diagnoseMultiplierRowDependence

  bool ConstrainedNewtonSolver::hasFrictionContacts() const noexcept {
    for (const auto& c : this->problem.getConstraints()) {
      if (const auto* const contact =
              dynamic_cast<const ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          return true;
        }
      }
    }
    return false;
  }  // end of ConstrainedNewtonSolver::hasFrictionContacts

  bool ConstrainedNewtonSolver::hasSplittingContacts() const noexcept {
    for (const auto& c : this->problem.getConstraints()) {
      if (const auto* const contact =
              dynamic_cast<const ContactConstraintBase*>(c.get())) {
        if (contact->isSplittingEnforced()) {
          return true;
        }
      }
    }
    return false;
  }  // end of ConstrainedNewtonSolver::hasSplittingContacts

  bool ConstrainedNewtonSolver::addSplittingContributions(
      const mfem::Vector& u, mfem::Vector& residual) const noexcept {
    // the error messages require an execution context; this method may be
    // called without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    for (const auto& c : this->problem.getConstraints()) {
      if (auto* const contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->isSplittingEnforced()) {
          if (!contact->addSplittingContribution(ctx, u, residual)) {
            return false;
          }
        }
      }
    }
    return true;
  }  // end of ConstrainedNewtonSolver::addSplittingContributions

  bool ConstrainedNewtonSolver::initializeSplittingStates(
      Context& ctx, const mfem::Vector& u0) const noexcept {
    auto success = true;
    for (const auto& c : this->problem.getConstraints()) {
      auto* const contact = dynamic_cast<ContactConstraintBase*>(c.get());
      if ((contact == nullptr) || (!contact->isSplittingEnforced())) {
        continue;
      }
      success = contact->initializeSplittingState(ctx, u0) && success;
    }
    return success;
  }  // end of ConstrainedNewtonSolver::initializeSplittingStates

  bool ConstrainedNewtonSolver::addFrictionContributions(
      const mfem::Vector& u,
      mfem::Vector& residual,
      mfem::SparseMatrix& jacobian) const noexcept {
    // the error messages require an execution context; this method may be
    // called without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    // the accumulation is shared with the prediction of the unknowns at the
    // beginning of a time step, see issue #593: this method supplies the
    // execution context, the constraints of the problem, the enforcement and
    // the multiplier estimate of the constraints enforced by elimination
    return mfem_mgis::addFrictionContributions(
        ctx, this->problem.getConstraints(), u, residual, jacobian,
        this->enforcement, &this->multiplier_estimate);
  }  // end of ConstrainedNewtonSolver::addFrictionContributions

  void ConstrainedNewtonSolver::finalizeFrictionTangent(
      mfem::SparseMatrix& jacobian) const noexcept {
    // finalization and stripping of the essential degrees of freedom are
    // shared with the prediction of the unknowns at the beginning of a time
    // step, see issue #593
    mfem_mgis::finalizeFrictionTangent(
        jacobian, this->problem.getEssentialDegreesOfFreedom(),
        this->is_parallel_computation);
  }  // end of ConstrainedNewtonSolver::finalizeFrictionTangent

  bool ConstrainedNewtonSolver::initializeFrictionStates(
      Context& ctx, const mfem::Vector& u0) const noexcept {
    const auto& constraints = this->problem.getConstraints();
    auto success = true;
    this->equilibrium_tolerance = this->last_residual_tolerance;
    for (const auto& c : constraints) {
      auto* const contact = dynamic_cast<ContactConstraintBase*>(c.get());
      if ((contact == nullptr) || (!contact->hasFriction())) {
        continue;
      }
      success = contact->initializeFrictionState(ctx, u0) && success;
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      success = isTrueOnAllProcesses(this->comm, success);
    }
#endif /* MFEM_USE_MPI */
    return success;
  }  // end of ConstrainedNewtonSolver::initializeFrictionStates

  bool ConstrainedNewtonSolver::updateFrictionStates(
      Context& ctx,
      const mfem::Vector& u,
      const mfem::Vector& lambda,
      const real residual_tolerance,
      bool& changed,
      bool& moved) const noexcept {
    changed = false;
    moved = false;
    auto success = true;
    auto variation = real{};
    auto slip_tolerance = u.Size() != 0 ? static_cast<real>(u.Normlinf()) : 0;
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      MPI_Allreduce(MPI_IN_PLACE, &slip_tolerance, 1,
                    mfem::MPITypeMap<real>::mpi_type, MPI_MAX, this->comm);
    }
#endif /* MFEM_USE_MPI */
    slip_tolerance *= real{1e-10};
    // the state at the beginning of the time step is in equilibrium within the
    // tolerance of the previous resolution: when the load hardly changes, the
    // slips due to this error have any direction and are not significant
    const auto tolerance =
        std::max(residual_tolerance,
                 std::min(this->equilibrium_tolerance,
                          this->rel_tol * this->internal_forces_norm));
    this->last_residual_tolerance = residual_tolerance;
    this->computeJacobianDiagonal(u);
    auto row_offset = 0;
    for (const auto& c : this->problem.getConstraints()) {
      const auto& B = c->getConstraintMatrix();
      const auto n_rows = B.Height();
      auto* const contact = dynamic_cast<ContactConstraintBase*>(c.get());
      if ((contact != nullptr) && contact->hasFriction()) {
        // normal forces supported by the contacted nodes, conjugate to the
        // exposed rows: the multipliers are physical, the rows are scaled.
        // The active set may have grown since the multipliers were recovered:
        // the rows which are not covered see a zero force, which is not used
        // by the augmented Lagrangian law
        auto forces = mfem::Vector(n_rows);
        for (int r = 0; r != n_rows; ++r) {
          const auto row = mfem::Vector(const_cast<real*>(B.GetRowEntries(r)),
                                        B.RowSize(r));
          forces[r] = row_offset + r < lambda.Size()
                          ? lambda[row_offset + r] * row.Norml2()
                          : real{0.0};
        }
        auto contact_changed = false;
        auto contact_variation = real{};
        success = contact->updateFrictionState(
                      ctx, u, forces, this->jacobian_diagonal, tolerance,
                      slip_tolerance, contact_changed, contact_variation) &&
                  success;
        changed |= contact_changed;
        variation += contact_variation;
      }
      row_offset += n_rows;
    }
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      success = isTrueOnAllProcesses(this->comm, success);
      changed = isTrueOnAnyProcess(this->comm, changed);
      MPI_Allreduce(MPI_IN_PLACE, &variation, 1,
                    mfem::MPITypeMap<real>::mpi_type, MPI_SUM, this->comm);
    }
#endif /* MFEM_USE_MPI */
    if (changed || !success) {
      return success;
    }
    // the friction state is converged if the friction forces do not move any
    // more, i.e. if their variation is smaller than the tolerance on the
    // residual
    moved = std::sqrt(variation) > tolerance;
    return true;
  }  // end of ConstrainedNewtonSolver::updateFrictionStates

  mfem::Vector ConstrainedNewtonSolver::computeFrictionForces(
      const mfem::Vector& u) const noexcept {
    auto forces = mfem::Vector(this->Height());
    forces = 0.0;
    auto jacobian = mfem::SparseMatrix(this->Height(), this->Height());
    std::ignore = this->addFrictionContributions(u, forces, jacobian);
    return forces;
  }  // end of ConstrainedNewtonSolver::computeFrictionForces

  bool ConstrainedNewtonSolver::hasEliminationFrictionContacts()
      const noexcept {
    for (const auto& c : this->problem.getConstraints()) {
      if (c->getStrategy() != Strategy::Elimination) {
        continue;
      }
      if (const auto* contact = dynamic_cast<ContactConstraintBase*>(c.get())) {
        if (contact->hasFriction()) {
          return true;
        }
      }
    }
    return false;
  }  // end of hasEliminationFrictionContacts

  void ConstrainedNewtonSolver::revert() noexcept {
    // the warm-start state of the discarded resolution is invalidated: the
    // convergence statistics are reset and last_solution is cleared, so that
    // getLagrangeMultipliers stays gated until a new resolution. The estimate
    // of the multipliers, which feeds the friction bound of the contact
    // constraints enforced by elimination, is dropped: the layout of the
    // rows may have changed. The enforcement data are reset by the problem
    // (ConstraintEnforcement::reset) and the work vectors are resized from
    // them during the next build, see the H3 audit finding
    this->markResolutionFailure();
    this->last_solution.SetSize(0);
    this->multiplier_estimate.SetSize(0);
    this->resetFrozenTangentState();
    this->splitting_fallback_requested = false;
  }  // end of ConstrainedNewtonSolver::revert

  void ConstrainedNewtonSolver::Mult(const mfem::Vector& b,
                                     mfem::Vector& x) const {
    this->splitting_fallback_requested = false;
    this->solveConstrainedProblem(b, x);
    if (this->splitting_fallback_requested) {
      // the force-as-load splitting iteration stalled: the route is disabled
      // on the contact constraints, which expose their rows again, and the
      // resolution is run again with the exact route, the true tangent and
      // the active-set loop, see issue #594. The estimate x provided by the
      // stalled iteration is a valid starting point for the exact route
      for (const auto& c : this->problem.getConstraints()) {
        if (auto* const contact =
                dynamic_cast<ContactConstraintBase*>(c.get())) {
          contact->disableSplittingEnforcement();
        }
      }
      this->splitting_fallback_requested = false;
      this->solveConstrainedProblem(b, x);
    }
    // the curvature term only makes sense during the active-set iterations
    this->elimination_curvature.reset();
    // the next resolution must not depend on a failed one, whose multipliers
    // may be meaningless
    if (this->converged) {
      this->enforcement.saveMultipliers();
    } else {
      this->enforcement.restoreMultipliers();
    }
  }  // end of Mult

  void ConstrainedNewtonSolver::solveConstrainedProblem(const mfem::Vector& b,
                                                        mfem::Vector& x) const {
    auto profiler = this->ctx_ptr != nullptr
                        ? this->ctx_ptr->startNewProfiling(
                              "CNS::Mult", this->ctx_ptr->isProfilingEnabled())
                        : mgis::ProfilingSection{};
    // the number of active-set iterations is reset at the beginning of each
    // resolution and reported through the non linear resolution output
    this->active_set_iterations = 0;
    // the frozen jacobian is valid only for the constraint data and the
    // problem state of the resolution it was assembled with: a new resolution
    // starts from the tangent of its first internal solve, see issue #594
    this->resetFrozenTangentState();
    // the constraint data must be built again if a constraint has been added
    // or its enforcement strategy has been changed since the last call
    if (!this->isConstraintDataUpToDate()) {
      // the building phase synchronizes its status across the processes and
      // updates the built flag and the constraint records
      if (!this->buildConstraintData()) {
        this->markResolutionFailure();
        return;
      }
    }
    // the prediction may have built the enforcement data again
    this->resizeWorkVectors();
    // the stiffness may have changed since the last resolution
    this->jacobian_diagonal.SetSize(0);
    this->enforcement.multiplier_row_stiffnesses.SetSize(0);
    // the error messages require an execution context; `Mult` may be called
    // without one, so a fallback context is created when needed
    auto fallback_ctx = std::unique_ptr<Context>{};
    auto& ctx = this->ctx_ptr != nullptr
                    ? *(this->ctx_ptr)
                    : *(fallback_ctx = std::make_unique<Context>());
    // the friction state is initialized at the beginning of the resolution,
    // from the solution at the beginning of the time step: the slip is the
    // tangential displacement since this state, see
    // ContactConstraintBase::initializeFrictionState. `b` is the solution at
    // the beginning of the time step when the solver is called by the
    // evolution problem; otherwise the current estimate is used
    if (this->hasFrictionContacts() &&
        !this->initializeFrictionStates(
            ctx, b.Size() == this->Height() ? b : x)) {
      this->markResolutionFailure();
      return;
    }
    // initializing the friction state rebuilds the exposed rows of the
    // friction constraints: the tangential rows of the sticking active nodes
    // are exposed with the fresh reference displacements, and the statuses
    // are reset, see ContactConstraintBase::initializeFrictionState. The
    // enforcement data are rebuilt to see them: the multipliers of the rows
    // which are still active are preserved
    if (this->hasFrictionContacts() && !this->buildConstraintData()) {
      this->markResolutionFailure();
      return;
    }
    // the residual of the constraints enforced by Lagrange multipliers must be
    // small enough. It is converted to a force, so that it can be compared to
    // the tolerances of the solver
    auto are_multiplier_constraints_satisfied = [&]() noexcept -> bool {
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
      // the MultiplierResidualTolerance method parameter of the first
      // constraint enforced by Lagrange multipliers, when present, overrides
      // the absolute tolerance of the solver
      const auto& cs = this->problem.getConstraints();
      const auto first = std::find_if(cs.begin(), cs.end(), [](const auto& c) {
        return c->getStrategy() == Strategy::LagrangeMultipliers;
      });
      const auto mrt = first == cs.end()
                           ? -1.0
                           : getMethodMultiplierResidualTolerance(ctx, **first);
      const auto tolerance =
          mrt >= 0.0
              ? mrt
              : std::max(this->abs_tol, this->rel_tol * this->GetInitialNorm());
      auto u_max = x.Normlinf();
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // the round-off guard below is relative to the largest displacement,
        // which is a global quantity: a process whose subdomain carries small
        // displacements would otherwise apply a tighter guard than the
        // sequential computation and could reject rows that the sequential
        // run accepts, see the reduced umax in RigidBodyUnilateralContact::
        // updateActiveSet
        MPI_Allreduce(MPI_IN_PLACE, &u_max, 1, mpi_type<real>, MPI_MAX,
                      this->comm);
      }
#endif /* MFEM_USE_MPI */
      // the product M x is carried by the parallel multiplier matrix when
      // some row has remote columns, see multiplierAction and issue #572. The
      // early return above is synchronized across the processes: the
      // existence of a row with remote columns implies that at least one
      // process owns a multiplier row
      this->enforcement.multiplierAction(x, this->work_multiplier_rows);
      // the excess of the violation of each row, converted to a force, over
      // the largest threshold it can be compared to: the check fails as soon
      // as one row exceeds its threshold
      auto excess = -std::numeric_limits<real>::max();
      for (int row = 0; row != M.Height(); ++row) {
        const auto k = this->enforcement.multiplier_row_stiffnesses[row];
        const auto n = this->enforcement.multiplier_row_norms[row];
        const auto d = this->enforcement.multiplier_rhs[row];
        const auto row_violation =
            std::abs(this->work_multiplier_rows[row] - d) / n;
        const auto round_off = eps * (u_max + std::abs(d) / n);
        excess =
            std::max(excess,
                     k * row_violation - std::max(tolerance, k * round_off));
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
      return excess <= 0.0;
    };  // end of are_multiplier_constraints_satisfied
    // the convergence criteria only check the augmented residual. The solution
    // is corrected again as long as the constraints enforced by Lagrange
    // multipliers are not satisfied, e.g. because of an iterative linear
    // solver. If `x` is accepted at once after a change of the constraint data,
    // it must also be corrected, as `project` does for the constraints enforced
    // by elimination, else the gap of a contact would never settle
    auto solve = [&](const bool has_constraint_data_changed) -> bool {
      NewtonSolverBase::Mult(b, x);
      // the decision to correct must be the same on all the processes, else
      // the collective calls of the correction would not be synchronized: a
      // process may own no multiplier row even though another process does,
      // e.g. when the rows of a constraint are distributed over the processes
      auto has_multiplier_rows =
          this->enforcement.multiplier_matrix.Height() != 0;
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        has_multiplier_rows =
            isTrueOnAnyProcess(this->comm, has_multiplier_rows);
      }
#endif /* MFEM_USE_MPI */
      auto correct = has_constraint_data_changed && (this->final_iter == 0) &&
                     has_multiplier_rows;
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
          this->markResolutionFailure();
          break;
        }
        x -= c;
        NewtonSolverBase::Mult(b, x);
        correct = false;
      }
      // the solution is recorded only if the resolution succeeded: else
      // `getLagrangeMultipliers` would recover the forces from a failed
      // estimate
      if (this->converged) {
        this->last_solution = x;
      } else {
        // the failure is diagnosed: dependent multiplier rows make the coupled
        // system singular and the linear solvers report a non convergence
        // without indicating the cause
        this->diagnoseMultiplierRowDependence(ctx);
      }
      return this->converged;
    };
    const auto& constraints = this->problem.getConstraints();
    // maximum number of active-set iterations: the MaximumActiveSetIterations
    // method parameter of the first constraint, when present, overrides the
    // MaximumActiveSetIterations parameter of `setSolverParameters`
    auto maximum_active_set_iterations = this->max_active_set_iterations;
    if (!constraints.empty() &&
        contains(constraints.front()->getStrategyMethodParameters(),
                 "MaximumActiveSetIterations")) {
      maximum_active_set_iterations = static_cast<int>(
          getMethodMaximumActiveSetIterations(ctx, *constraints.front()));
    }
    // force-as-load splitting route (issue #594, step 2): the frictionless
    // contact constraints enforced by the splitting route carry the normal
    // contact force as a dual variable, refreshed by a projected and
    // accelerated update, the force entering the primal solve as an explicit
    // load: no row is exposed and the active-set loop is replaced by the dual
    // iteration {primal solve; dual update}. The fixed point of the iteration
    // is the Signorini solution: the primal solve is exact at its fixed point
    // and the dual update converges to the projected force. The bound on the
    // dual iterations is the MaximumActiveSetIterations bound: it is the
    // budget of the outer iteration of the resolution
    if (this->hasSplittingContacts()) {
      // the dual variable is initialized at the beginning of the resolution:
      // the splitting iteration starts from the structure without contact
      // force, and the acceleration history is cleared
      if (!this->initializeSplittingStates(ctx, x)) {
        this->markResolutionFailure();
        return;
      }
      // the diagonal of the jacobian sets the augmentation parameter of the
      // dual update: it is computed once, at the initial estimate, the
      // augmentation being a convergence knob of the splitting iteration
      this->computeJacobianDiagonal(x);
      auto is_splitting_converged = false;
      for (auto iter = 0; iter != maximum_active_set_iterations; ++iter) {
        this->computeParticularSolution();
        this->project(x);
        if (!solve(false)) {
          // the primal solve failed; the failure is propagated
          return;
        }
        // the dual update from the solution of the primal solve: the contact
        // forces are refreshed by the projected and accelerated update, and
        // the iteration stops when they settle
        const auto force_tolerance =
            std::max(this->rel_tol *
                         this->global_residual_reference_norm.value_or(real{}),
                     this->abs_tol);
        auto moved = false;
        auto failed = false;
        for (const auto& c : constraints) {
          if (auto* const contact =
                  dynamic_cast<ContactConstraintBase*>(c.get())) {
            if (contact->isSplittingEnforced()) {
              failed |= !contact->updateSplittingState(
                  ctx, x, this->jacobian_diagonal, force_tolerance, moved);
            }
          }
        }
#ifdef MFEM_USE_MPI
        if (this->is_parallel_computation) {
          // the dual iteration must run the same number of iterations on all
          // the processes, else the collective calls of the primal solves and
          // of the dual update would not be synchronized: the decision to
          // iterate again and the failure are OR-reduced over the processes,
          // like the global-branching decisions of the active-set loop
          moved = isTrueOnAnyProcess(this->comm, moved);
          failed = isTrueOnAnyProcess(this->comm, failed);
        }
#endif /* MFEM_USE_MPI */
        if (failed) {
          this->markResolutionFailure();
          return;
        }
        if (!moved) {
          is_splitting_converged = true;
          break;
        }
      }
      if (!is_splitting_converged) {
        // the splitting iteration stalled: request the fallback to the exact
        // route, the true tangent and the active-set loop. `Mult` disables
        // the route on the contact constraints and runs the resolution again,
        // see issue #594. No error is registered here: the fallback is the
        // expected recovery, and the exact route registers its own errors if
        // it fails
        this->splitting_fallback_requested = true;
        return;
      }
      // the solution is recorded by the last primal solve and the multipliers
      // are saved or restored by `Mult` as usual
      return;
    }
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
      solve(false);
      return;
    }
    // the displacements imposed by the active rows, whether they were already
    // active at the previous time step or not, raise the reference norm to
    // their product by a stiffness. For a slender structure, this is larger
    // than the forces of the solution by orders of magnitude: a state which is
    // not in balance, or a contact in traction, would be accepted. Once the
    // active sets are stable, the solution is thus corrected until the residual
    // is small with respect to the forces which are in balance, and these
    // forces become the reference
    auto is_balance_checked = false;
    // boolean stating if a unilateral constraint has an active row
    const auto has_active_rows = [&]() -> bool {
      auto active = std::any_of(
          constraints.begin(), constraints.end(), [](const auto& c) {
            return c->isUnilateral() &&
                   (c->getConstraintMatrix().Height() != 0);
          });
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        active = isTrueOnAnyProcess(this->comm, active);
      }
#endif /* MFEM_USE_MPI */
      return active;
    };
    // the reference norm of a resolution without any contact is not modified
    auto has_contact = has_active_rows();
    const auto restore_balance = [&]() -> bool {
      // the round-off error on the residual, which is also proportional to a
      // stiffness, may exceed the tolerance. The corrections then stop when the
      // residual does not decrease any more, provided that it is small with
      // respect to the forces in balance. There is no such force if the contact
      // is lost, or if it only touches the body: the tolerance satisfied by the
      // solution before the corrections is then sufficient
      constexpr auto maximum_relative_residual = real{1e-3};
      constexpr auto null_force_ratio = real{1e-9};
      constexpr auto maximum_stagnation = 2;
      // the frozen jacobian of the last active-set iteration is discarded:
      // the balance restoration is a new internal solve, its jacobian being
      // assembled at its first correction, see issue #594
      this->resetFrozenTangentState();
      const auto previous_reference_norm =
          this->global_residual_reference_norm.value_or(0);
      const auto is_contact_lost = !has_active_rows();
      // the forces of the curvature term are not forces of the structure
      this->elimination_curvature.reset();
      auto residual = mfem::Vector(this->Height());
      auto correction = mfem::Vector(this->Height());
      auto best_norm = std::numeric_limits<real>::max();
      auto stagnation = 0;
      for (auto i = size_type{};; ++i) {
        if (!this->processNewUnknownsEstimate(x)) {
          return false;
        }
        this->computeResidual(residual, x);
        const auto residual_norm = this->Norm(residual);
        const auto norm = std::max(this->internal_forces_norm,
                                   this->getMinimalReferenceNorm());
        stagnation = residual_norm > real{0.9} * best_norm ? stagnation + 1 : 0;
        best_norm = std::min(best_norm, residual_norm);
        const auto is_sufficient =
            (is_contact_lost ||
             (norm <= null_force_ratio * previous_reference_norm)) &&
            (residual_norm <= this->rel_tol * previous_reference_norm);
        const auto is_settled =
            (residual_norm <= std::max(this->rel_tol * norm, this->abs_tol)) ||
            ((stagnation >= maximum_stagnation) &&
             (is_sufficient ||
              (residual_norm <= maximum_relative_residual * norm))) ||
            ((i == this->max_iter) && is_sufficient);
        if (is_settled) {
          // the margin covers the changes of the residual due to the round-off
          // errors if it is evaluated again
          const auto new_norm =
              std::max(norm, this->rel_tol > 0
                                 ? 2 * residual_norm / this->rel_tol
                                 : real{});
          if (new_norm <= 0) {
            // the residual is exactly null, e.g. after a complete unloading:
            // a null reference norm is not valid
            return true;
          }
          const auto set_norm = [&ctx, new_norm](const auto& criteria) {
            return std::all_of(criteria.begin(), criteria.end(),
                               [&ctx, new_norm](const auto& c) {
                                 return c->setGlobalResidualReferenceNorm(
                                     ctx, new_norm);
                               });
          };
          this->global_residual_reference_norm = new_norm;
          return set_norm(this->convergence_criteria) &&
                 set_norm(this->additional_convergence_criteria);
        }
        if ((!std::isfinite(residual_norm)) || (i == this->max_iter) ||
            (!this->computeNewtonCorrection(correction, residual, x))) {
          std::ignore = ctx.registerErrorMessage(
              "ConstrainedNewtonSolver::Mult: the forces are not in balance "
              "once the active sets of the unilateral constraints are stable");
          return false;
        }
        x -= correction;
      }
    };
    auto is_active_set_stable = false;
    for (auto outer_iteration = 0;
         !is_active_set_stable &&
         outer_iteration < maximum_active_set_iterations;
         ++outer_iteration) {
      ++this->active_set_iterations;
      this->computeParticularSolution();
      this->project(x);
      if (outer_iteration != 0) {
        // the contact may be the only loading. The reference norm, set by the
        // first resolution, must then take the displacements imposed by the
        // new active rows into account
        auto residual = mfem::Vector(this->Height());
        if (!this->processNewUnknownsEstimate(x)) {
          this->markResolutionFailure();
          return;
        }
        this->computeResidual(residual, x);
        // the norm is carried by the parallel iterative solver in parallel
        // computations, so that it is the same on all the processes: the
        // reference norms pushed to the convergence criteria must not diverge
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
            this->markResolutionFailure();
            return;
          }
          this->global_residual_reference_norm = norm;
          is_balance_checked = false;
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
        this->markResolutionFailure();
        return;
      }
      const auto tolerance = std::max(
          this->rel_tol * this->global_residual_reference_norm.value_or(0),
          this->abs_tol);
      // updating the friction states, before the contact membership: the forces
      // conjugate to the exposed rows and the contact normals are the ones of
      // the last internal solve. Updating the active sets first would expose
      // other rows, and the forces would be read for the wrong nodes
      auto friction_changed = false;
      auto friction_moved = false;
      if (this->hasFrictionContacts()) {
        if (!this->updateFrictionStates(ctx, x, lambda, tolerance,
                                        friction_changed, friction_moved)) {
          this->markResolutionFailure();
          return;
        }
      }
      // the exposed rows are the ones of the last internal solve
      this->updateEliminationCurvature(lambda, x);
      auto changed = false;
      auto failed = false;
      auto row_offset = 0;
      for (const auto& c : constraints) {
        const auto n_rows = c->getConstraintMatrix().Height();
        if (c->isUnilateral()) {
          const auto row_multipliers =
              mfem::Vector(lambda.GetData() + row_offset, n_rows);
          const auto released =
              c->releaseTensileRows(ctx, row_multipliers, tolerance);
          failed |= isInvalid(released);
          changed |= released.value_or(false);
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
      if (!(changed || failed || friction_changed || friction_moved)) {
        const auto norm = std::max(this->internal_forces_norm,
                                   this->getMinimalReferenceNorm());
        if (is_balance_checked || !has_contact ||
            (this->global_residual_reference_norm.value_or(0) <= 2 * norm)) {
          is_active_set_stable = true;
          break;
        }
        if (!restore_balance()) {
          this->markResolutionFailure();
          return;
        }
        // the active sets are checked again, the tolerance on the traction
        // forces being proportional to the reference norm
        is_balance_checked = true;
        continue;
      }
      has_contact = has_contact || has_active_rows();
      // the constraint data are rebuilt even on the last iteration or if an
      // update failed, so that a retry of the resolution starts from data
      // consistent with the last active sets. The multipliers of the rows
      // which are still active are kept by `ConstraintEnforcement::build`:
      // else, their forces would raise the reference norm, and the precision
      // of an iterative linear solver would be limited. The friction state
      // does not modify the exposed rows: it only drives another iteration
      // when it moved, the friction force being an external load
      if (changed || failed || friction_changed) {
        const auto updated = this->buildConstraintData();
        if ((!updated) || failed) {
          this->markResolutionFailure();
          return;
        }
      }
    }
    if (!is_active_set_stable) {
      std::ignore = ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::Mult: the active sets of the unilateral "
          "constraints did not stabilize");
      this->markResolutionFailure();
    }
  }  // end of solveConstrainedProblem

  real ConstrainedNewtonSolver::getMinimalReferenceNorm() const noexcept {
    constexpr auto eps = 100 * std::numeric_limits<real>::epsilon();
    return this->rel_tol > 0 ? eps * this->internal_forces_norm / this->rel_tol
                             : real{};
  }  // end of getMinimalReferenceNorm

  void ConstrainedNewtonSolver::updateEliminationCurvature(
      const mfem::Vector& lambda, const mfem::Vector& u) const {
    this->elimination_curvature.reset();
    const auto& constraints = this->problem.getConstraints();
    if (std::none_of(constraints.begin(), constraints.end(),
                     [](const auto& c) {
                       return c->isUnilateral() &&
                              (c->getStrategy() == Strategy::Elimination);
                     })) {
      return;
    }
    auto H =
        std::make_unique<mfem::SparseMatrix>(this->Height(), this->Height());
    auto row_offset = 0;
    for (const auto& c : constraints) {
      const auto n_rows = c->getConstraintMatrix().Height();
      if (c->isUnilateral() && (c->getStrategy() == Strategy::Elimination)) {
        auto weights = mfem::Vector(n_rows);
        for (int r = 0; r != n_rows; ++r) {
          // the nodes in traction are about to be released
          weights[r] = std::max(lambda[row_offset + r], real{});
        }
        c->accumulateCurvatureHessian(*H, weights, u);
      }
      row_offset += n_rows;
    }
    // the essential degrees of freedom are treated as for the friction tangent
    this->finalizeFrictionTangent(*H);
    auto has_curvature = H->MaxNorm() != real{};
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the reduction of the curvature term is collective
      has_curvature = isTrueOnAnyProcess(this->comm, has_curvature);
    }
#endif /* MFEM_USE_MPI */
    if (has_curvature) {
      this->elimination_curvature = std::move(H);
      this->elimination_curvature_origin = u;
    }
  }  // end of updateEliminationCurvature

  void ConstrainedNewtonSolver::addEliminationCurvatureForces(
      mfem::Vector& r, const mfem::Vector& u) const {
    if (this->elimination_curvature == nullptr) {
      return;
    }
    auto du = mfem::Vector(u);
    du -= this->elimination_curvature_origin;
    this->elimination_curvature->AddMult(du, r);
  }  // end of addEliminationCurvatureForces

  void ConstrainedNewtonSolver::computeResidual(mfem::Vector& r,
                                                const mfem::Vector& u) const {
    // the rows of the constraints enforced by Lagrange multipliers are
    // refreshed at the current estimate of the unknowns, so that the
    // residual is the residual of the continuous constraint: the Newton
    // iteration on the coupled system is consistent with the dependence of
    // the rows on the unknowns, the curvature term assembled by the
    // enforcement being its exact tangent, issue #582. The failures are
    // registered in the context: the enforcement data are left in a state
    // consistent with the last successful refresh
    std::ignore = this->refreshConstraintRows(u);
    NonLinearSolverBase::computeResidual(r, u);
    this->internal_forces_norm = this->Norm(r);
    this->addEliminationCurvatureForces(r, u);
    // the friction machinery is skipped entirely when no contact involves
    // friction: the friction force is an external load acting on the
    // constrained system, hence it is added to the residual before the
    // projection onto the null space of the constraints enforced by
    // elimination, and the multiplier estimate of the NewtonStep method is
    // refreshed from the raw residual
    if (this->hasFrictionContacts()) {
      // the friction bound of the contact constraints enforced by elimination
      // reads the estimate of the normal contact forces, which is refreshed
      // at each Newton step from the residual of the current iterate: the
      // bound must be self-consistent with the load it generates, a lagged
      // estimate locking the marginal nodes of the shear front into a
      // period-2 orbit. The friction
      // forces are part of the equilibrium
      if (this->hasEliminationFrictionContacts()) {
        auto residual = r;
        residual += this->computeFrictionForces(u);
        // the recovery is shared with the prediction of the unknowns at the
        // beginning of a time step, see issue #593
        backComputeMultipliers(this->problem.getConstraints(),
                               this->enforcement, residual,
                               this->multiplier_estimate);
      }
      // the consistent friction tangent is collected in a work matrix and
      // discarded here: it is added to the jacobian by getJacobian. A
      // failure is registered in the execution context and surfaced by the
      // non linear solver convergence failure
      auto friction_jacobian =
          mfem::SparseMatrix{this->Height(), this->Height()};
      std::ignore = this->addFrictionContributions(u, r, friction_jacobian);
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // in parallel computations, the essential degrees of freedom are
        // primary degrees of freedom: their residual, zeroed by the non
        // linear form, must not receive the friction forces, which the
        // essential boundary conditions balance
        for (const auto i :
             this->problem.getEssentialDegreesOfFreedom()) {
          r[i] = real{0};
        }
      }
#endif /* MFEM_USE_MPI */
    }
    // splitting: the normal contact force of the contact constraints enforced
    // by the force-as-load splitting route of issue #594 is an external load
    // acting on the constrained system, hence it is added to the residual
    // before the projection onto the null space of the constraints enforced
    // by elimination, exactly as the friction force. No tangent is added: the
    // frozen stiffness of the splitting route carries no penalty term, the
    // fixed point being exact and the rate not
    if (this->hasSplittingContacts()) {
      std::ignore = this->addSplittingContributions(u, r);
#ifdef MFEM_USE_MPI
      if (this->is_parallel_computation) {
        // in parallel computations, the essential degrees of freedom are
        // primary degrees of freedom: their residual, zeroed by the non
        // linear form, must not receive the contact forces, which the
        // essential boundary conditions balance, exactly as the friction
        // forces, see issue #594
        for (const auto i :
             this->problem.getEssentialDegreesOfFreedom()) {
          r[i] = real{0};
        }
      }
#endif /* MFEM_USE_MPI */
    }
    // r <- r + M^T (lambda + (M u - d_M)), the augmented multiplier part of
    // the KKT residual: it prevents the residual monitored by the Newton
    // iterations from vanishing at an estimate of the solution which
    // satisfies the equilibrium equations without satisfying the multiplier
    // constraints, see the documentation of the class
    const auto& M = this->enforcement.multiplier_matrix;
    // the characteristic stiffness must be computed on all the processes,
    // else the reduction inside computeMultiplierRowStiffnesses would not be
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
      this->computeMultiplierRowStiffnesses(u);
    }
    // the product M u and its transpose are carried by the parallel
    // multiplier matrix when some row has remote columns, see
    // multiplierAction and issue #572. They are called unconditionally:
    // when remote columns are present they are collective and all the
    // processes must take part, even the ones owning no multiplier row
    this->enforcement.multiplierAction(u, this->work_multiplier_rows);
    for (int row = 0; row != M.Height(); ++row) {
      const auto v = this->enforcement.multipliers[row] +
                     this->enforcement.getMultiplierRowWeight(row) *
                         (this->work_multiplier_rows[row] -
                          this->enforcement.multiplier_rhs[row]);
      // the value is stored back: the transpose product adds M^T v to the
      // residual, a row with remote columns acting on degrees of freedom
      // owned by other processes
      this->work_multiplier_rows[row] = v;
    }
    this->enforcement.multiplierTransposeAction(this->work_multiplier_rows, r);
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
    // constant-operator solve mode: the jacobian assembled at the first
    // Newton iteration of the internal solve is frozen during the remaining
    // iterations of the solve, only the right-hand side being updated, see
    // the FrozenTangent parameter of setSolverParameters and issue #594
    if (this->frozen_tangent) {
#ifdef MFEM_USE_MPI
      if (this->frozen_jacobian_parallel != nullptr) {
        return *(this->frozen_jacobian_parallel);
      }
#endif /* MFEM_USE_MPI */
      if (this->frozen_jacobian != nullptr) {
        return *(this->frozen_jacobian);
      }
    }
    auto& J = this->oper->GetGradient(u);
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      auto* Jh = dynamic_cast<mfem::HypreParMatrix*>(&J);
      MFEM_VERIFY(Jh != nullptr,
                  "ConstrainedNewtonSolver::getJacobian: the jacobian of the "
                  "problem must be a hypre parallel matrix");
      // collecting the consistent friction tangents: they are not part of
      // the problem jacobian, so they are collected in a separate local
      // sparse matrix, reduced and added to the reduced jacobian by
      // ConstraintEnforcement::reducedJacobianParallel. The friction force
      // is collected in a work residual and discarded here: it is added to
      // the residual by computeResidual. The friction machinery is skipped
      // entirely when no contact involves friction
      // The curvature term of the constraints enforced by elimination follows
      // the same path
      mfem::SparseMatrix* extra_jacobian = this->elimination_curvature.get();
      auto friction_jacobian_storage = std::unique_ptr<mfem::SparseMatrix>{};
      auto sum = std::unique_ptr<mfem::SparseMatrix>{};
      if (this->hasFrictionContacts()) {
        this->work_friction_residual.SetSize(this->Height());
        this->work_friction_residual = 0.0;
        friction_jacobian_storage = std::make_unique<mfem::SparseMatrix>(
            this->Height(), this->Height());
        const auto has_friction = this->addFrictionContributions(
            u, this->work_friction_residual, *friction_jacobian_storage);
        // the reduction and the addition of the extra jacobian in
        // reducedJacobianParallel are collective: the HypreParMatrix built
        // from the friction tangent creates its matvec communication package
        // collectively. The decision shall be the same on all the processes:
        // a process whose friction tangent vanishes, e.g. because all its
        // contacted nodes stick, used to pass a null pointer and skip them,
        // while the processes carrying a slipping node entered them: the
        // collectives mismatched and the processes deadlocked, spinning in
        // MPI. The decision is now
        // OR-reduced: when any process carries a friction tangent, all the
        // processes build and reduce it, the ones without a tangent carrying
        // an empty matrix, which contributes nothing to the sum
        auto local_tangent =
            (has_friction && (friction_jacobian_storage->MaxNorm() != real{}))
                ? 1
                : 0;
        auto any_tangent = 0;
        MPI_Allreduce(&local_tangent, &any_tangent, 1, MPI_INT, MPI_LOR,
                      this->comm);
        if (any_tangent != 0) {
          this->finalizeFrictionTangent(*friction_jacobian_storage);
          if (extra_jacobian != nullptr) {
            sum.reset(mfem::Add(*extra_jacobian, *friction_jacobian_storage));
            extra_jacobian = sum.get();
          } else {
            extra_jacobian = friction_jacobian_storage.get();
          }
        }
      }
      auto& Jred =
          *this->enforcement.reducedJacobianParallel(*Jh, extra_jacobian);
      if (this->frozen_tangent) {
        // constant-operator solve mode: the reduced jacobian is frozen. The
        // enforcement owns its reduced jacobian and recomputes it at each
        // call, so it is deep-copied to keep it alive during the internal
        // solve, only the right-hand side being updated
        this->frozen_jacobian_parallel =
            std::make_unique<mfem::HypreParMatrix>(Jred);
        return *(this->frozen_jacobian_parallel);
      }
      return Jred;
    }
#endif /* MFEM_USE_MPI */
    auto* Jsp = dynamic_cast<mfem::SparseMatrix*>(&J);
    MFEM_VERIFY(Jsp != nullptr,
                "ConstrainedNewtonSolver::getJacobian: the jacobian of the "
                "problem must be a sparse matrix");
    auto& Jred = *this->enforcement.reducedJacobian(*Jsp);
    if (this->elimination_curvature != nullptr) {
      this->enforcement.addToReducedJacobian(*(this->elimination_curvature));
    }
    // adding the consistent tangents of the friction laws to the reduced
    // jacobian: the friction tangent is not part of the problem jacobian, so
    // it is collected in a separate matrix, reduced and added in place, see
    // ConstraintEnforcement::addToReducedJacobian. The friction force is
    // collected in a work residual and discarded here: it is added to the
    // residual by computeResidual. The friction machinery is skipped
    // entirely when no contact involves friction
    if (this->hasFrictionContacts()) {
      this->work_friction_residual.SetSize(this->Height());
      this->work_friction_residual = 0.0;
      auto friction_jacobian =
          mfem::SparseMatrix{this->Height(), this->Height()};
      if (this->addFrictionContributions(u, this->work_friction_residual,
                                         friction_jacobian)) {
        this->finalizeFrictionTangent(friction_jacobian);
        this->enforcement.addToReducedJacobian(friction_jacobian);
      }
    }
    if (this->frozen_tangent) {
      // constant-operator solve mode: the reduced jacobian, the friction
      // tangent and the curvature term included, is frozen: the internal
      // solve is run with this operator, only the right-hand side moving
      this->frozen_jacobian = std::make_unique<mfem::SparseMatrix>(Jred);
      return *(this->frozen_jacobian);
    }
    return Jred;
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
    // the linear solver used for the constrained resolution: the one selected
    // by the LinearSolver method parameter when present, the elimination
    // linear solver of the problem otherwise, else the linear solver of the
    // problem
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
        auto& J = this->getJacobian(u);
        // in constant-operator solve mode, the frozen jacobian is carried by
        // the linear solver since the first Newton iteration of the internal
        // solve: SetOperator is skipped, so that the factorization of the
        // direct solvers and the setup of the preconditioners of the
        // iterative solvers are reused, only the right-hand side moving, see
        // issue #594
        if (!(this->frozen_tangent && this->frozen_jacobian_is_set)) {
          ls.SetOperator(J);
          this->frozen_jacobian_is_set = this->frozen_tangent;
        }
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
        // the reduced jacobian of a parallel problem is a hypre parallel
        // matrix: a cast failure, which a custom operator may produce, is
        // reported instead of aborting out of this noexcept function, see
        // the A21 audit finding
        if (J_red == nullptr) {
          if (this->ctx_ptr != nullptr) {
            std::ignore = this->ctx_ptr->registerErrorMessage(
                "ConstrainedNewtonSolver::computeNewtonCorrection: the "
                "reduced jacobian must be a hypre parallel matrix");
          }
          return false;
        }
        auto K = this->enforcement.assembleCoupledSystemParallel(
            *J_red, r, u, this->coupled_rhs);
        if (K == nullptr) {
          // the coupled KKT system could not be assembled: the resolution
          // fails gracefully, see the A10 audit finding
          if (this->ctx_ptr != nullptr) {
            std::ignore = this->ctx_ptr->registerErrorMessage(
                "ConstrainedNewtonSolver::computeNewtonCorrection: the "
                "coupled KKT system could not be assembled");
          }
          return false;
        }
        ls.SetOperator(*K);
        // the coupled operator is rebuilt at each Newton iteration: the
        // frozen jacobian is not the operator of the linear solver anymore
        this->frozen_jacobian_is_set = false;
        this->coupled_solution.SetSize(this->Height() + R);
        ls.Mult(this->coupled_rhs, this->coupled_solution);
        // updating the Lagrange multipliers and extracting the correction:
        // the caller computes x <- x − c, hence c = −P du_p. The multiplier
        // rows of the coupled system are scaled, so the solution of the
        // multiplier block is scaled likewise, as in the sequential branch
        for (int row = 0; row != R; ++row) {
          this->enforcement.multipliers[row] +=
              this->enforcement.getMultiplierRowScale(row) *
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
        auto& J = this->getJacobian(u);
        // in constant-operator solve mode, the frozen jacobian is carried by
        // the linear solver since the first Newton iteration of the internal
        // solve: SetOperator is skipped, so that the factorization of the
        // direct solvers and the setup of the preconditioners of the
        // iterative solvers are reused, only the right-hand side moving, see
        // issue #594
        if (!(this->frozen_tangent && this->frozen_jacobian_is_set)) {
          ls.SetOperator(J);
          this->frozen_jacobian_is_set = this->frozen_tangent;
        }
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
        // the coupled operator is rebuilt at each Newton iteration: the
        // frozen jacobian is not the operator of the linear solver anymore
        this->frozen_jacobian_is_set = false;
        this->coupled_solution.SetSize(this->work_primary.Size() + R);
        ls.Mult(this->coupled_rhs, this->coupled_solution);
        // updating the Lagrange multipliers and extracting the correction:
        // the caller computes x <- x − c, hence c = −T du_p. The multiplier
        // rows of the coupled system being scaled, the solution of the
        // multiplier block is scaled likewise
        for (int row = 0; row != R; ++row) {
          this->enforcement.multipliers[row] +=
              this->enforcement.getMultiplierRowScale(row) *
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
    // when the constraints are enforced by Lagrange multipliers, the coupled
    // KKT system is solved with the main linear solver: the elimination linear
    // solver applies to the reduced system arising from the pure elimination,
    // see the documentation of setEliminationLinearSolver. The linear solver
    // selected by the LinearSolver method parameter of the constraints, when
    // present, overrides the linear solver of the problem
    auto has_multiplier_rows =
        this->enforcement.multiplier_matrix.Height() != 0;
#ifdef MFEM_USE_MPI
    if (this->is_parallel_computation) {
      // the same linear solver must be selected on all the processes, else
      // the coupled system would be solved with different operators: a
      // process may own no multiplier row even though another process does,
      // e.g. when the rows of a constraint are distributed over the processes
      has_multiplier_rows =
          isTrueOnAnyProcess(this->comm, has_multiplier_rows);
    }
#endif /* MFEM_USE_MPI */
    if (has_multiplier_rows) {
      return this->enforcement.getLinearSolver(*(this->prec));
    }
    // reusing the main linear solver is sound when it is a direct solver, see
    // the validation performed by `AbstractNonLinearSolver::checkSetup`
    auto* const s = this->problem.getEliminationLinearSolver().get();
    return this->enforcement.getLinearSolver((s != nullptr) ? *s
                                                            : *(this->prec));
  }  // end of getCorrectionLinearSolver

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
    // the multipliers are recovered from the solution provided by the last call
    // to `Mult`: they are only meaningful if that resolution succeeded
    if (!this->converged) {
      return ctx.registerErrorMessage(
          "ConstrainedNewtonSolver::getLagrangeMultipliers: the last "
          "resolution did not converge, the Lagrange multipliers are not "
          "available");
    }
    const auto& constraints = this->problem.getConstraints();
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
    this->addEliminationCurvatureForces(residual, this->last_solution);
    // the friction loads of the slipping nodes are part of the equilibrium: on
    // a curved or an inclined surface, they act on the slaved degrees of
    // freedom of the blocks, as in computeResidual
    if (this->hasEliminationFrictionContacts()) {
      residual += this->computeFrictionForces(this->last_solution);
    }
    // adding the forces of the constraints enforced by Lagrange multipliers,
    // which may act on the slaved degrees of freedom of the blocks. The
    // product is carried by the parallel multiplier matrix when some row has
    // remote columns, see multiplierTransposeAction and issue #572; it is
    // called unconditionally, as it is collective in that case
    this->enforcement.multiplierTransposeAction(
        this->enforcement.multipliers, residual);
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
      // the block is built from a constraint registered in constraints_order:
      // a failed lookup would index offsets out of bounds, see the A19 audit
      // finding
      if (ci == this->enforcement.constraints_order.size()) {
        std::ignore = ctx.registerErrorMessage(
            "ConstrainedNewtonSolver::getLagrangeMultipliers: the constraint "
            "owning the block is not registered");
        return false;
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
        // the extra rows of this constraint, owned by this process: the tie
        // row and the global rows, see issue #572. Their multipliers are not
        // exposed, but they shift the rows of the following constraints
        for (const auto& extra : this->enforcement.extra_rows) {
          if ((extra.constraint == constraints[ci].get()) &&
              (extra.row != -1)) {
            ++moff;
          }
        }
      }
    }
    return true;
  }  // end of getLagrangeMultipliers

  size_type ConstrainedNewtonSolver::getActiveSetIterations() const noexcept {
    return this->active_set_iterations;
  }  // end of getActiveSetIterations

  ConstrainedNewtonSolver::~ConstrainedNewtonSolver() = default;

}  // end of namespace mfem_mgis
