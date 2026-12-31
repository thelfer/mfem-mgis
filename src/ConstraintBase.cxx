/*!
 * \file   src/ConstraintBase.cxx
 * \brief  This file implements the `ConstraintBase` class
 * \author Thomas Helfer
 * \date   12/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/Constraints/ConstraintBase.hxx"

namespace mfem_mgis {

  ConstraintBase::~ConstraintBase() noexcept = default;

  bool ConstraintBase::updateConstraintValue(Context&, const real) noexcept {
    return true;
  }  // end of ConstraintBase::updateConstraintValue

  OptionalReference<const mfem::SparseMatrix> ConstraintBase::getCoarseRow()
      const noexcept {
    return nullptr;
  }  // end of ConstraintBase::getCoarseRow

  OptionalReference<const mfem::SparseMatrix> ConstraintBase::getGlobalRows()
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

  OptionalReference<const mfem::SparseMatrix>
  ConstraintBase::getCandidateConstraintMatrix() const noexcept {
    return nullptr;
  }  // end of ConstraintBase::getCandidateConstraintMatrix

  std::optional<bool> ConstraintBase::updateActiveSet(
      Context&, const mfem::Vector&) noexcept {
    return false;
  }  // end of ConstraintBase::updateActiveSet

  bool ConstraintBase::refreshConstraintRows(Context&,
                                             const mfem::Vector&) noexcept {
    return true;
  }  // end of ConstraintBase::refreshConstraintRows

  std::optional<bool> ConstraintBase::releaseTensileRows(
      Context&, const mfem::Vector&, const real) noexcept {
    return false;
  }  // end of ConstraintBase::releaseTensileRows

  void ConstraintBase::accumulateCurvatureHessian(
      mfem::SparseMatrix&, const mfem::Vector&, const mfem::Vector&)
      const noexcept {
  }  // end of ConstraintBase::accumulateCurvatureHessian

  void ConstraintBase::revert() {
  }  // end of ConstraintBase::revert

  void ConstraintBase::update() {}  // end of ConstraintBase::update

  Strategy ConstraintBase::getStrategy() const noexcept {
    return this->strategy;
  }  // end of ConstraintBase::getStrategy

  const std::string& ConstraintBase::getStrategyMethod() const noexcept {
    return this->strategy_method;
  }  // end of ConstraintBase::getStrategyMethod

  const Parameters& ConstraintBase::getStrategyMethodParameters()
      const noexcept {
    return this->strategy_method_parameters;
  }  // end of ConstraintBase::getStrategyMethodParameters

  void ConstraintBase::setStrategy(const Strategy s) noexcept {
    this->strategy = s;
    this->strategy_method = defaultMethodOf(s);
    this->strategy_method_parameters = Parameters{};
  }  // end of ConstraintBase::setStrategy

  void ConstraintBase::setStrategySpecifications(
      const StrategySpecifications& spec) noexcept {
    this->strategy = spec.strategy;
    this->strategy_method = spec.method;
    this->strategy_method_parameters = spec.method_parameters;
  }  // end of ConstraintBase::setStrategySpecifications

}  // end of namespace mfem_mgis
