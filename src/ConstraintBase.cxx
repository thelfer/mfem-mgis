/*!
 * \file   src/ConstraintBase.cxx
 * \brief  This file implements the `ConstraintBase` class
 * \author Thomas Helfer
 * \date   12/12/2026
 */

#include "MFEMMGIS/Constraints/ConstraintBase.hxx"

namespace mfem_mgis {

  ConstraintBase::~ConstraintBase() noexcept = default;

  bool ConstraintBase::updateConstraintValue(Context&, const real) noexcept {
    return true;
  }  // end of ConstraintBase::updateConstraintValue

  const mfem::SparseMatrix* ConstraintBase::getCoarseRow()
      const noexcept {
    return nullptr;
  }  // end of ConstraintBase::getCoarseRow

  const mfem::SparseMatrix* ConstraintBase::getGlobalRows()
      const noexcept {
    return nullptr;
  }  // end of ConstraintBase::getGlobalRows

  const mfem::Vector& ConstraintBase::getGlobalRowsRHS()
      const noexcept {
    static const mfem::Vector empty{};
    return empty;
  }  // end of ConstraintBase::getGlobalRowsRHS

  bool ConstraintBase::isUnilateral() const noexcept {
    return false;
  }  // end of ConstraintBase::isUnilateral

  const mfem::SparseMatrix* ConstraintBase::getCandidateConstraintMatrix()
      const noexcept {
    return nullptr;
  }  // end of ConstraintBase::getCandidateConstraintMatrix

  std::optional<bool> ConstraintBase::updateActiveSet(
      Context&, const mfem::Vector&) noexcept {
    return false;
  }  // end of ConstraintBase::updateActiveSet

  bool ConstraintBase::releaseTensileRows(
      Context&, const mfem::Vector&, const real) noexcept {
    return false;
  }  // end of ConstraintBase::releaseTensileRows

}  // end of namespace mfem_mgis
