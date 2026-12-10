/*!
 * \file   src/NormalSlidingConstraint.cxx
 * \brief  This file implements the `NormalSlidingConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <algorithm>
#include <mfem/mesh/mesh.hpp>
#include <mfem/fem/fespace.hpp>
#include <mfem/linalg/constraints.hpp>
#ifdef MFEM_USE_MPI
#include <mfem/fem/pfespace.hpp>
#endif /* MFEM_USE_MPI */
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/NormalSlidingConstraint.hxx"

namespace mfem_mgis {

  namespace {

    template <bool parallel>
    void checkBoundaryAttributes(const FiniteElementDiscretization& fed,
                                 const std::vector<size_type>& atts) {
      auto& mesh = fed.getMesh<parallel>();
      for (const auto att : atts) {
        bool found = false;
        for (int i = 0; i != mesh.GetNBE(); ++i) {
          if (mesh.GetBdrAttribute(i) == static_cast<int>(att)) {
            found = true;
            break;
          }
        }
        if (!found) {
          raise(
              "NormalSlidingConstraint::NormalSlidingConstraint: boundary "
              "attribute " +
              std::to_string(att) + " does not match any boundary element");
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
            "NormalSlidingConstraint::NormalSlidingConstraint: at least one "
            "boundary attribute is required");
      }
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        checkBoundaryAttributes<true>(fed, atts);
        return buildNormalConstraints<true>(fed, atts, row_starts);
#else  /* MFEM_USE_MPI */
        raise(
            "NormalSlidingConstraint::NormalSlidingConstraint: unsupported "
            "parallel computations");
#endif /* MFEM_USE_MPI */
      }
      checkBoundaryAttributes<false>(fed, atts);
      return buildNormalConstraints<false>(fed, atts, row_starts);
    }  // end of buildNormalConstraintsDispatch

  }  // end of anonymous namespace

  NormalSlidingConstraint::NormalSlidingConstraint(
      const FiniteElementDiscretization& fed,
      std::vector<size_type> boundary_attributes)
      : boundary_attributes(std::move(boundary_attributes)),
        constraint_matrix(buildNormalConstraintsDispatch(
            fed, this->boundary_attributes, this->row_starts)),
        constraint_rhs(this->constraint_matrix->Height()) {
    // NOTE: members are initialized in declaration order, hence `row_starts`
    // is initialized before `constraint_matrix`, which requires it
    this->constraint_rhs = 0.0;
  }  // end of NormalSlidingConstraint::NormalSlidingConstraint

  const mfem::SparseMatrix& NormalSlidingConstraint::getConstraintMatrix()
      const noexcept {
    return *this->constraint_matrix;
  }  // end of getConstraintMatrix

  const mfem::Array<int>& NormalSlidingConstraint::getRowStarts()
      const noexcept {
    return this->row_starts;
  }  // end of getRowStarts

  const mfem::Vector& NormalSlidingConstraint::getConstraintRHS()
      const noexcept {
    return this->constraint_rhs;
  }  // end of getConstraintRHS

  NormalSlidingConstraint::~NormalSlidingConstraint() = default;

}  // end of namespace mfem_mgis
