/*!
 * \file   src/LoadingEvolutionManager.cxx
 * \brief  This file implements the `LoadingEvolutionManager` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include <string_view>
#include <utility>
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionManager.hxx"
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"

namespace mfem_mgis {

  LoadingEvolutionManager::LoadingEvolutionManager() noexcept = default;

  bool LoadingEvolutionManager::add(Context& ctx,
                                    std::string_view n,
                                    const Parameter& params) noexcept {
    auto loading = makeLoadingEvolution(ctx, params);
    if (isInvalid(loading)) {
      return false;
    }
    return this->add(ctx, n, loading);
  }  // end of add

  bool LoadingEvolutionManager::add(
      Context& ctx,
      std::string_view n,
      const std::shared_ptr<AbstractLoadingEvolution>& loading) noexcept {
    if (isInvalid(loading)) {
      return ctx.registerErrorMessage("invalid loading evolution '" +
                                      std::string{n} + "'");
    }
    if (this->evolutions.contains(n)) {
      return ctx.registerErrorMessage("a loading evolution named '" +
                                      std::string{n} +
                                      "' has already been registered");
    }
    this->evolutions.insert({std::string{n}, loading});
    return true;
  }  // end of add

  bool LoadingEvolutionManager::contains(std::string_view n) const noexcept {
    return this->evolutions.contains(n);
  }  // end of contains

  std::shared_ptr<AbstractLoadingEvolution> LoadingEvolutionManager::get(
      Context& ctx, std::string_view n) const noexcept {
    const auto p = this->evolutions.find(n);
    if (p == this->evolutions.end()) {
      auto msg = std::string{"no loading evolution named '"} + std::string{n} +
                 "' registered";
      if (!this->evolutions.empty()) {
        msg += ". The following loading evolutions are registered:";
        for (const auto& [name, loading] : this->evolutions) {
          static_cast<void>(loading);
          msg += "\n- '" + name + "'";
        }
      }
      return ctx.registerErrorMessage(msg);
    }
    return p->second;
  }  // end of get

  LoadingEvolutionManager::~LoadingEvolutionManager() = default;

}  // end of namespace mfem_mgis