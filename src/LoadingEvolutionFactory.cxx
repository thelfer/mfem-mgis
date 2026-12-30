/*!
 * \file   src/LoadingEvolutionFactory.cxx
 * \brief  This file implements the `LoadingEvolutionFactory` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/Loading/ConstantLoadingEvolution.hxx"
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
  }  // end of LoadingEvolutionFactory::LoadingEvolutionFactory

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

  std::shared_ptr<AbstractLoadingEvolution> makeLoadingEvolution(
      Context& ctx, const Parameter& spec) noexcept {
    // a raw number is converted to a ConstantLoadingEvolution
    if (is<double>(spec)) {
      const auto ovalue = get<double>(ctx, spec);
      if (isInvalid(ovalue)) {
        return {};
      }
      return std::make_shared<ConstantLoadingEvolution>(*ovalue);
    }
    if (is<Parameters>(spec)) {
      const auto ops = get<Parameters>(ctx, spec);
      if (isInvalid(ops)) {
        return {};
      }
      const auto& params = *ops;
      // the FormulaLoadingEvolution accepts a single string: the
      // specification {"Formula": "t"} is a shorthand for
      // {"Formula": {"Formula": "t"}}
      if ((params.size() == 1u) && params.contains("Formula") &&
          is<std::string>(params.begin()->second)) {
        auto formula = Parameters{};
        formula.replaceOrInsert("Formula", params.begin()->second);
        auto loading =
            LoadingEvolutionFactory::get().generate(ctx, "Formula", formula);
        if (isInvalid(loading)) {
          return {};
        }
        return std::shared_ptr<AbstractLoadingEvolution>(std::move(loading));
      }
      // the ConstantLoadingEvolution is also built from the specification
      // {"Constant": value}, where "value" is a number
      if ((params.size() == 1u) && params.contains("Constant") &&
          is<double>(params.begin()->second)) {
        const auto ovalue = get<double>(ctx, params.begin()->second);
        if (isInvalid(ovalue)) {
          return {};
        }
        return std::make_shared<ConstantLoadingEvolution>(*ovalue);
      }
      const auto oargs = extractFactoryArgument(ctx, params);
      if (isInvalid(oargs)) {
        return {};
      }
      auto loading = LoadingEvolutionFactory::get().generate(ctx, oargs->first,
                                                             oargs->second);
      if (isInvalid(loading)) {
        return {};
      }
      return std::shared_ptr<AbstractLoadingEvolution>(std::move(loading));
    }
    return ctx.registerErrorMessage(
        "makeLoadingEvolution: the specification of a loading evolution "
        "shall be a number or a dictionary");
  }  // end of makeLoadingEvolution

  LoadingEvolutionFactory::~LoadingEvolutionFactory() = default;

}  // end of namespace mfem_mgis
