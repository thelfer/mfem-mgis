/*!
 * \file   src/DefaultTimeIncrementComputer.cxx
 * \brief  This file implements the `DefaultTimeIncrementComputer` class
 * \date   08/12/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/DefaultTimeIncrementComputer.hxx"

namespace mfem_mgis {

  DefaultTimeIncrementComputer::DefaultTimeIncrementComputer() noexcept =
      default;

  std::optional<real> DefaultTimeIncrementComputer::getNextTimeIncrement(
      Context &, const real t, const real se) const noexcept {
    return se - t;
  }  // end of getNextTimeStep

  DefaultTimeIncrementComputer::~DefaultTimeIncrementComputer() noexcept =
      default;

}  // end of namespace mfem_mgis
