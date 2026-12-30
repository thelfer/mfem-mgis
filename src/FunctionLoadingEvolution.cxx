/*!
 * \file   src/FunctionLoadingEvolution.cxx
 * \brief  This file implements the `FunctionLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <optional>
#include <tuple>
#include <utility>
#include "MGIS/ErrorBacktrace.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Loading/FunctionLoadingEvolution.hxx"

namespace mfem_mgis {

  FunctionLoadingEvolution::FunctionLoadingEvolution(
      std::function<real(const real)> function)
      : function(std::move(function)) {
    if (!this->function) {
      raise(
          "FunctionLoadingEvolution::FunctionLoadingEvolution: the function "
          "is empty");
    }
  }  // end of FunctionLoadingEvolution::FunctionLoadingEvolution

  std::optional<real> FunctionLoadingEvolution::getValue(
      Context& ctx, const real t) const noexcept {
    // The function may throw exceptions, which are incompatible with the
    // noexcept contract of this method and with the MGIS error handling:
    // they are caught and reported through the context.
    try {
      return this->function(t);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return {};
    }
  }  // end of getValue

  FunctionLoadingEvolution::~FunctionLoadingEvolution() noexcept = default;

}  // end of namespace mfem_mgis