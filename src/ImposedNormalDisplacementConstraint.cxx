/*!
 * \file   src/ImposedNormalDisplacementConstraint.cxx
 * \brief  This file implements the `ImposedNormalDisplacementConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <cmath>
#include <tuple>
#include <vector>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/linalg/constraints.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#include <mpi.h>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/ImposedNormalDisplacementConstraint.hxx"

namespace mfem_mgis {

  namespace {

    template <bool parallel>
    void checkBoundaryAttributes(const FiniteElementDiscretization& fed,
                                 const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<parallel>();
      // local presence of each attribute
      auto local_found = std::vector<int>(atts.size(), 0);
      for (size_type i = 0; i != atts.size(); ++i) {
        for (int b = 0; b != mesh.GetNBE(); ++b) {
          if (mesh.GetBdrAttribute(b) == static_cast<int>(atts[i])) {
            local_found[i] = 1;
            break;
          }
        }
      }
#ifdef MFEM_USE_MPI
      if constexpr (parallel) {
        // in parallel computations, the mesh is partitioned, hence an
        // attribute may be absent from a given process while being present
        // elsewhere. The check is therefore done globally
        auto& fespace = fed.getFiniteElementSpace<parallel>();
        const auto comm = fespace.GetComm();
        auto global_found = std::vector<int>(atts.size(), 0);
        MPI_Allreduce(local_found.data(), global_found.data(),
                      local_found.size(), MPI_INT, MPI_MAX, comm);
        local_found = std::move(global_found);
      }
#endif /* MFEM_USE_MPI */
      for (size_type i = 0; i != atts.size(); ++i) {
        if (local_found[i] == 0) {
          raise(
              "ImposedNormalDisplacementConstraint::"
              "ImposedNormalDisplacementConstraint: boundary "
              "attribute " +
              std::to_string(atts[i]) + " does not match any boundary element");
        }
      }
    }  // end of checkBoundaryAttributes

    template <bool parallel>
    std::unique_ptr<mfem::SparseMatrix> buildNormalConstraints(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        mfem::Array<int>& row_starts) {
      // NOTE: `mfem::BuildNormalConstraints` does not modify the finite
      // element space, it only reads the mesh and the dof numbering, hence
      // the const_cast
      auto& fespace = const_cast<FiniteElementSpace<parallel>&>(
          fed.getFiniteElementSpace<parallel>());
      auto constrained_atts = mfem::Array<int>{};
      for (const auto att : atts) {
        constrained_atts.Append(static_cast<int>(att));
      }
      return std::unique_ptr<mfem::SparseMatrix>{mfem::BuildNormalConstraints(
          fespace, constrained_atts, row_starts, parallel)};
    }  // end of buildNormalConstraints

    std::unique_ptr<mfem::SparseMatrix> buildNormalConstraintsDispatch(
        const FiniteElementDiscretization& fed,
        const std::vector<size_type>& atts,
        mfem::Array<int>& row_starts) {
      if (atts.empty()) {
        raise(
            "ImposedNormalDisplacementConstraint::"
            "ImposedNormalDisplacementConstraint: at least one "
            "boundary attribute is required");
      }
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        checkBoundaryAttributes<true>(fed, atts);
        return buildNormalConstraints<true>(fed, atts, row_starts);
#else  /* MFEM_USE_MPI */
        raise(
            "ImposedNormalDisplacementConstraint::"
            "ImposedNormalDisplacementConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkBoundaryAttributes<false>(fed, atts);
      return buildNormalConstraints<false>(fed, atts, row_starts);
    }  // end of buildNormalConstraintsDispatch

  }  // end of anonymous namespace

  ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        row_starts{},
        constraint_matrix(buildNormalConstraintsDispatch(
            fed, this->boundary_attributes, this->row_starts)),
        constraint_rhs(this->constraint_matrix->Height()) {
    // NOTE: members are initialized in declaration order, hence `row_starts`
    // is initialized before `constraint_matrix`, which requires it
    this->constraint_rhs = 0.0;
    // the scale factor of each constraint row is the norm of the row, i.e.
    // the local boundary element size times the norm of the unit normal
    this->row_scales.resize(this->constraint_matrix->Height());
    for (int r = 0; r != this->constraint_matrix->Height(); ++r) {
      auto norm = real{};
      for (int j = 0; j != this->constraint_matrix->RowSize(r); ++j) {
        const auto v = this->constraint_matrix->GetRowEntries(r)[j];
        norm += v * v;
      }
      this->row_scales[r] = std::sqrt(norm);
    }
  }  // end of
     // ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint

  ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes,
      std::function<real(const real)> normal_displacement)
      : ImposedNormalDisplacementConstraint(fed,
                                            std::move(boundary_attributes)) {
    this->normal_displacement = std::move(normal_displacement);
  }  // end of
     // ImposedNormalDisplacementConstraint::ImposedNormalDisplacementConstraint

  bool ImposedNormalDisplacementConstraint::updateConstraintRHS(
      Context& ctx, const real t) noexcept {
    try {
      if (this->normal_displacement) {
        const auto g = this->normal_displacement(t);
        for (std::size_t r = 0; r != this->row_scales.size(); ++r) {
          this->constraint_rhs[r] = this->row_scales[r] * g;
        }
      }
      return true;
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of updateConstraintRHS

  const mfem::SparseMatrix&
  ImposedNormalDisplacementConstraint::getConstraintMatrix() const noexcept {
    return *this->constraint_matrix;
  }  // end of getConstraintMatrix

  const mfem::Array<int>& ImposedNormalDisplacementConstraint::getRowStarts()
      const noexcept {
    return this->row_starts;
  }  // end of getRowStarts

  const mfem::Vector& ImposedNormalDisplacementConstraint::getConstraintRHS()
      const noexcept {
    return this->constraint_rhs;
  }  // end of getConstraintRHS

  ImposedNormalDisplacementConstraint::~ImposedNormalDisplacementConstraint() =
      default;

}  // end of namespace mfem_mgis
