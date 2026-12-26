/*!
 * \file   src/ContactConstraintBase.cxx
 * \brief  This file implements the `ContactConstraintBase` class
 * \author Thomas Helfer
 * \date   26/12/2026
 */

#include <tuple>
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"

namespace mfem_mgis {

  bool ContactConstraintBase::hasFriction() const noexcept {
    return false;
  }  // end of ContactConstraintBase::hasFriction

  const std::string& ContactConstraintBase::getFrictionMethod()
      const noexcept {
    static const std::string empty_string;
    return empty_string;
  }  // end of ContactConstraintBase::getFrictionMethod

  bool ContactConstraintBase::addFrictionContribution(
      Context&, const mfem::Vector&, const mfem::Vector&, mfem::Vector&,
      mfem::SparseMatrix&) noexcept {
    return true;
  }  // end of ContactConstraintBase::addFrictionContribution

  bool ContactConstraintBase::initializeFrictionState(
      Context&, const mfem::Vector&) noexcept {
    return true;
  }  // end of ContactConstraintBase::initializeFrictionState

  bool ContactConstraintBase::updateFrictionState(
      Context&, const mfem::Vector&, const mfem::Vector&, const real,
      const real, bool& changed) noexcept {
    changed = false;
    return true;
  }  // end of ContactConstraintBase::updateFrictionState

  void ContactConstraintBase::accumulateFrictionCoupling(
      mfem::SparseMatrix& coupling,
      const mfem::Vector& row_multipliers,
      const mfem::Vector& u) const noexcept {
    std::ignore = coupling;
    std::ignore = row_multipliers;
    std::ignore = u;
  }  // end of ContactConstraintBase::accumulateFrictionCoupling

  void ContactConstraintBase::accumulateRowDirectionCoupling(
      mfem::SparseMatrix& coupling, const mfem::Vector& u) const noexcept {
    std::ignore = coupling;
    std::ignore = u;
  }  // end of ContactConstraintBase::accumulateRowDirectionCoupling

  void ContactConstraintBase::notifyEssentialContactDofs(
      const std::vector<size_type>& dofs) noexcept {
    std::ignore = dofs;
  }  // end of ContactConstraintBase::notifyEssentialContactDofs

  ContactConstraintBase::~ContactConstraintBase() noexcept = default;

}  // end of namespace mfem_mgis
