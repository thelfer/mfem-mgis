/*!
 * \file   src/ContactConstraintBase.cxx
 * \brief  This file implements the `ContactConstraintBase` class
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <tuple>
#include "MFEMMGIS/Constraints/ContactConstraintBase.hxx"

namespace mfem_mgis {

  bool ContactConstraintBase::hasFriction() const noexcept {
    return false;
  }  // end of ContactConstraintBase::hasFriction

  const std::string& ContactConstraintBase::getFrictionMethod() const noexcept {
    static const std::string empty_string;
    return empty_string;
  }  // end of ContactConstraintBase::getFrictionMethod

  bool ContactConstraintBase::addFrictionContribution(
      Context&,
      const mfem::Vector&,
      const mfem::Vector&,
      mfem::Vector&,
      mfem::SparseMatrix&) noexcept {
    return true;
  }  // end of ContactConstraintBase::addFrictionContribution

  bool ContactConstraintBase::initializeActiveSet(
      Context&, const mfem::Vector&) noexcept {
    return true;
  }  // end of ContactConstraintBase::initializeActiveSet

  bool ContactConstraintBase::initializeFrictionState(
      Context&, const mfem::Vector&) noexcept {
    return true;
  }  // end of ContactConstraintBase::initializeFrictionState

  bool ContactConstraintBase::updateFrictionState(Context&,
                                                  const mfem::Vector&,
                                                  const mfem::Vector&,
                                                  const mfem::Vector&,
                                                  const real,
                                                  const real,
                                                  bool& changed,
                                                  real& variation) noexcept {
    changed = false;
    variation = real{};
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

  void ContactConstraintBase::notifyEssentialContactDofs(
      const std::vector<size_type>& dofs) noexcept {
    std::ignore = dofs;
  }  // end of ContactConstraintBase::notifyEssentialContactDofs

  bool ContactConstraintBase::hasInteriorPointFriction() const noexcept {
    return false;
  }  // end of ContactConstraintBase::hasInteriorPointFriction

  bool ContactConstraintBase::hasInteriorPointContactResolution()
      const noexcept {
    return false;
  }  // end of ContactConstraintBase::hasInteriorPointContactResolution

  int ContactConstraintBase::getInteriorPointContactConeDimension()
      const noexcept {
    return 0;
  }  // end of ContactConstraintBase::getInteriorPointContactConeDimension

  bool ContactConstraintBase::collectInteriorPointContactCandidates(
      Context& ctx,
      const mfem::Vector&,
      const std::vector<int>&,
      InteriorPointContactCandidates&) noexcept {
    return ctx.registerErrorMessage(
        "ContactConstraintBase::collectInteriorPointContactCandidates: the "
        "contact constraint does not involve the reduced SOCCP resolution");
  }  // end of ContactConstraintBase::collectInteriorPointContactCandidates

  bool ContactConstraintBase::applyInteriorPointContactResult(
      Context& ctx,
      const mfem::Vector&,
      const InteriorPointContactResolution::Result&,
      const InteriorPointContactCandidates&,
      const InteriorPointContactCandidates::Record&) noexcept {
    return ctx.registerErrorMessage(
        "ContactConstraintBase::applyInteriorPointContactResult: the contact "
        "constraint does not involve the reduced SOCCP resolution");
  }  // end of ContactConstraintBase::applyInteriorPointContactResult

  bool ContactConstraintBase::areInteriorPointContactLawsSatisfied(
      const mfem::Vector&, const real) const noexcept {
    return true;
  }  // end of ContactConstraintBase::areInteriorPointContactLawsSatisfied

  bool ContactConstraintBase::actOnContactCandidates(
      const mfem::SparseMatrix&) const noexcept {
    return false;
  }  // end of ContactConstraintBase::actOnContactCandidates

  bool ContactConstraintBase::collectInteriorPointFrictionState(
      std::vector<int>& active_rows, std::size_t& n_t) const noexcept {
    std::ignore = active_rows;
    std::ignore = n_t;
    return false;
  }  // end of ContactConstraintBase::collectInteriorPointFrictionState

  bool ContactConstraintBase::buildInteriorPointFrictionSystem(
      Context& ctx,
      const mfem::Vector& u,
      mfem::SparseMatrix& rows,
      mfem::SparseMatrix& loads,
      mfem::SparseMatrix& hessian,
      mfem::Vector& rhs) const noexcept {
    std::ignore = ctx;
    std::ignore = u;
    std::ignore = rows;
    std::ignore = loads;
    std::ignore = hessian;
    std::ignore = rhs;
    return false;
  }  // end of ContactConstraintBase::buildInteriorPointFrictionSystem

  void ContactConstraintBase::addInteriorPointFrictionCorrections(
      const std::vector<int>& active_rows,
      const std::size_t n_t,
      const real* corrections) const noexcept {
    std::ignore = active_rows;
    std::ignore = n_t;
    std::ignore = corrections;
  }  // end of ContactConstraintBase::addInteriorPointFrictionCorrections

  InteriorPointFriction* ContactConstraintBase::interiorPointFriction()
      const noexcept {
    return nullptr;
  }  // end of ContactConstraintBase::interiorPointFriction

  void ContactConstraintBase::setTimeIncrement(const real dt) noexcept {
    this->time_increment = dt;
  }  // end of ContactConstraintBase::setTimeIncrement

  ContactConstraintBase::~ContactConstraintBase() noexcept = default;

}  // end of namespace mfem_mgis
