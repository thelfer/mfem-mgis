/*!
 * \file   src/TimeIncrementComputerBase.cxx
 * \brief  This file implements the `TimeIncrementComputerBase` class
 * \date   04/12/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/TimeIncrementComputerBase.hxx"

namespace mfem_mgis {

  TimeIncrementComputerBase::TimeIncrementComputerBase() noexcept = default;

  bool TimeIncrementComputerBase::initialize(Context &) noexcept {
    return true;
  }  // end of initialize

  bool TimeIncrementComputerBase::prepareNextTimeStep(Context &) noexcept {
    return true;
  }  // end of prepareNextTimeStep

  TimeIncrementComputerBase::~TimeIncrementComputerBase() noexcept = default;

}  // end of namespace mfem_mgis
