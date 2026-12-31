/*!
 * \file   src/DefaultTimeStepValidator.cxx
 * \brief  This file implements the `DefaultTimeStepValidator` class
 * \date   04/12/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/DefaultTimeStepValidator.hxx"

namespace mfem_mgis {

  DefaultTimeStepValidator::DefaultTimeStepValidator() noexcept = default;

  std::optional<AbstractTimeStepValidator::Result>
  DefaultTimeStepValidator::validate(Context &ctx) const noexcept {
    return this->callExternalValidators(ctx);
  }  // end of validate

  DefaultTimeStepValidator::~DefaultTimeStepValidator() = default;

}  // end of namespace mfem_mgis
