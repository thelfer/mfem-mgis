/*!
 * \file   src/LoadingEvolutionManager.cxx
 * \brief  This file implements the `LoadingEvolutionManager` class
 * \author Thomas Helfer
 * \date   21/12/2026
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
                                    const Parameters& params) noexcept {
    const auto oargs = extractFactoryArgument(ctx, params);
    if (isInvalid(oargs)) {
      return false;
    }
    auto loading = LoadingEvolutionFactory::get().generate(ctx, oargs->first,
                                                           oargs->second);
    if (isInvalid(loading)) {
      return false;
    }
    const auto ptr =
        std::shared_ptr<AbstractLoadingEvolution>(std::move(loading));
    return this->add(ctx, n, ptr);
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