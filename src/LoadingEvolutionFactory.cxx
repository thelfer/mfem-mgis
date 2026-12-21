/*!
 * \file   src/LoadingEvolutionFactory.cxx
 * \brief  This file implements the `LoadingEvolutionFactory` class
 * \author Thomas Helfer
 * \date   21/12/2026
 */

#include <string>
#include <string_view>
#include <utility>
#include "MFEMMGIS/Loading/LoadingEvolutionFactory.hxx"
#ifdef MGIS_HAVE_TFEL
#include "MFEMMGIS/Loading/DataLoadingEvolution.hxx"
#include "MFEMMGIS/Loading/FormulaLoadingEvolution.hxx"
#endif /* MGIS_HAVE_TFEL */

namespace mfem_mgis {

  AbstractLoadingEvolutionGenerator::
      ~AbstractLoadingEvolutionGenerator() noexcept = default;

  LoadingEvolutionFactory& LoadingEvolutionFactory::get() noexcept {
    static LoadingEvolutionFactory f;
    return f;
  }

  LoadingEvolutionFactory::LoadingEvolutionFactory() noexcept {
    auto ctx = Context{};
    auto or_die = ctx.getFatalFailureHandler();
#ifdef MGIS_HAVE_TFEL
    auto gd =
        make_unique<StandardLoadingEvolutionGenerator<DataLoadingEvolution>>(
            ctx) |
        or_die;
    this->add(ctx, "Data", std::move(gd)) | or_die;
    auto gf =
        make_unique<StandardLoadingEvolutionGenerator<FormulaLoadingEvolution>>(
            ctx) |
        or_die;
    this->add(ctx, "Formula", std::move(gf)) | or_die;
#endif /* MGIS_HAVE_TFEL */
  }    // end of LoadingEvolutionFactory::LoadingEvolutionFactory

  bool LoadingEvolutionFactory::add(
      Context& ctx,
      std::string_view n,
      std::unique_ptr<AbstractLoadingEvolutionGenerator> g) noexcept {
    if (g.get() == nullptr) {
      return ctx.registerErrorMessage("invalid generator");
    }
    if (this->generators.contains(n)) {
      return ctx.registerErrorMessage("a loading evolution named '" +
                                      std::string{n} +
                                      "' has already been declared");
    }
    this->generators.insert({std::string{n}, std::move(g)});
    return true;
  }  // end of add

  bool LoadingEvolutionFactory::contains(std::string_view n) const noexcept {
    return this->generators.contains(std::string{n});
  }  // end of contains

  std::unique_ptr<AbstractLoadingEvolution> LoadingEvolutionFactory::generate(
      Context& ctx,
      std::string_view n,
      const Parameters& parameters) const noexcept {
    const auto pg = this->generators.find(n);
    if (pg == this->generators.end()) {
      return ctx.registerErrorMessage("no loading evolution named '" +
                                      std::string{n} + "' declared");
    }
    auto ptr = pg->second->operator()(ctx, parameters);
    if (isInvalid(ptr)) {
      return ctx.registerErrorMessage("generation of loading evolution '" +
                                      std::string{n} + "' failed");
    }
    return ptr;
  }  // end of generate

  LoadingEvolutionFactory::~LoadingEvolutionFactory() = default;

}  // end of namespace mfem_mgis