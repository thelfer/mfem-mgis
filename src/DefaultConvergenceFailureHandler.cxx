/*!
 * \file   src/DefaultConvergenceFailureHandler.cxx
 * \brief  This file implements the `DefaultConvergenceFailureHandler` class
 * \date   08/12/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/DefaultConvergenceFailureHandler.hxx"

namespace mfem_mgis {

  DefaultConvergenceFailureHandler::
      DefaultConvergenceFailureHandler() noexcept = default;

  std::optional<real> DefaultConvergenceFailureHandler::getNewTimeIncrement(
      Context &, const real dt) const noexcept {
    return dt / 2;
  }  // end of getNewTimeIncrement

  DefaultConvergenceFailureHandler::~DefaultConvergenceFailureHandler() =
      default;

}  // end of namespace mfem_mgis
