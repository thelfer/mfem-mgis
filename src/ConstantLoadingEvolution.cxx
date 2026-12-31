/*!
 * \file   src/ConstantLoadingEvolution.cxx
 * \brief  This file implements the `ConstantLoadingEvolution` class
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <optional>
#include "MFEMMGIS/Loading/ConstantLoadingEvolution.hxx"

namespace mfem_mgis {

  ConstantLoadingEvolution::ConstantLoadingEvolution(const real loading_value)
      : value(loading_value) {
  }  // end of ConstantLoadingEvolution::ConstantLoadingEvolution

  std::optional<real> ConstantLoadingEvolution::getValue(
      Context&, const real) const noexcept {
    return this->value;
  }  // end of ConstantLoadingEvolution::getValue

  ConstantLoadingEvolution::~ConstantLoadingEvolution() noexcept = default;

}  // end of namespace mfem_mgis
