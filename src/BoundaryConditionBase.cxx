/*!
 * \file   src/BoundaryConditionBase.cxx
 * \brief  This file implements the `BoundaryConditionBase` class
 * \author Thomas Helfer
 * \date   28/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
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