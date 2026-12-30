/*!
 * \file   src/BoundaryConditionBase.cxx
 * \brief  This file implements the `BoundaryConditionBase` class
 * \author Thomas Helfer
 * \date   28/12/2026
 */

#include "MFEMMGIS/Behaviour.hxx"
#include "MFEMMGIS/BoundaryConditions/BoundaryConditionBase.hxx"

namespace mfem_mgis {

  bool BoundaryConditionBase::checkCompatibility(
      const Hypothesis h) const noexcept {
    return !isAxisymmetrical(h);
  }  // end of checkCompatibility

  BoundaryConditionBase::~BoundaryConditionBase() = default;

}  // end of namespace mfem_mgis