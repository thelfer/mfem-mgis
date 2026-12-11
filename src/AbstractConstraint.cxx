/*!
 * \file   src/AbstractConstraint.cxx
 * \brief  This file implements the `AbstractConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <string>
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Config.hxx"
#include "MFEMMGIS/Constraints/AbstractConstraint.hxx"
#include "MFEMMGIS/Parameters.hxx"

namespace mfem_mgis {

  AbstractConstraint::~AbstractConstraint() noexcept = default;

  namespace {

    std::string strategyNameOf(const Strategy s) noexcept {
      switch (s) {
        case Strategy::Elimination:
          return "Elimination";
        case Strategy::LagrangeMultipliers:
          return "LagrangeMultipliers";
      }
      return std::string{};
    }  // end of strategyNameOf

    Strategy strategyFromName(const std::string& n,
                              const attributes::Throwing& throwing) {
      if (n == "Elimination") {
        return Strategy::Elimination;
      }
      if (n == "LagrangeMultipliers") {
        return Strategy::LagrangeMultipliers;
      }
      raise("invalid enforcement strategy '" + n +
            "': expected 'Elimination' or 'LagrangeMultipliers'");
    }  // end of strategyFromName

  }  // end of anonymous namespace

  const std::string& defaultMethodOf(const Strategy s) noexcept {
    static const std::string elimination(elimination_default_method);
    static const std::string lagrange_multipliers(lagrange_multipliers_method);
    switch (s) {
      case Strategy::Elimination:
        return elimination;
      case Strategy::LagrangeMultipliers:
        return lagrange_multipliers;
    }
    return elimination;  // unreachable
  }                      // end of defaultMethodOf

  StrategySpec extractStrategySpec(const attributes::Throwing throwing,
                                   const Parameters& params) {
    if (!contains(params, "Strategy")) {
      return {Strategy::Elimination, defaultMethodOf(Strategy::Elimination),
              Parameters{}};
    }
    const auto& p = params.get(throwing, "Strategy");
    Strategy s{};
    Parameters method_parameters{};
    if (is<std::string>(p)) {
      s = strategyFromName(get<std::string>(throwing, p), throwing);
    } else if (is<Parameters>(p)) {
      const auto& m = get<Parameters>(throwing, p);
      if (m.size() != 1) {
        raise(
            "the Strategy dictionary must have a single entry, the strategy "
            "name, got " +
            std::to_string(m.size()) + " entries");
      }
      const auto& name = m.begin()->first;
      const auto& value = m.begin()->second;
      s = strategyFromName(name, throwing);
      if (!is<Parameters>(value)) {
        raise("the method parameters of the strategy '" + name +
              "' must be a dictionary");
      }
      method_parameters = get<Parameters>(throwing, value);
    } else {
      raise(
          "invalid type for the Strategy parameter: expected a string or a "
          "dictionary");
    }
    // validating the method parameters and resolving the method
    std::string method = defaultMethodOf(s);
    if (s == Strategy::LagrangeMultipliers) {
      // the Lagrange multipliers strategy has a single method and does not
      // accept method parameters
      if (!method_parameters.empty()) {
        raise(
            "the strategy 'LagrangeMultipliers' does not accept method "
            "parameters, got " +
            std::to_string(method_parameters.size()) + " entries");
      }
    } else {
      for (const auto& [name, value] : method_parameters) {
        if (name != "Method") {
          raise("unknown method parameter '" + name + "' of the strategy '" +
                strategyNameOf(s) + "': expected 'Method'");
        }
        if (!is<std::string>(value)) {
          raise("the Method parameter of the strategy '" + strategyNameOf(s) +
                "' must be a string");
        }
        method = get<std::string>(throwing, method_parameters, "Method");
        if (method != elimination_default_method &&
            method != elimination_schur_complement_method) {
          raise("invalid method '" + method +
                "' for the strategy 'Elimination"
                "': expected '" +
                std::string(elimination_default_method) + "' or '" +
                std::string(elimination_schur_complement_method) + "'");
        }
      }
    }
    return {s, method, method_parameters};
  }  // end of extractStrategySpec

  Strategy extractStrategy(const attributes::Throwing throwing,
                           const Parameters& params) {
    return extractStrategySpec(throwing, params).strategy;
  }  // end of extractStrategy

  bool extractStrategy(Context& ctx,
                       const Parameters& params,
                       Strategy& s) noexcept {
    StrategySpec spec{};
    if (!extractStrategySpec(ctx, params, spec)) {
      return false;
    }
    s = spec.strategy;
    return true;
  }  // end of extractStrategy

  bool extractStrategySpec(Context& ctx,
                           const Parameters& params,
                           StrategySpec& spec) noexcept {
    try {
      spec = extractStrategySpec(attributes::Throwing{}, params);
    } catch (...) {
      return mgis::registerExceptionInErrorBacktrace(ctx);
    }
    return true;
  }  // end of extractStrategySpec

}  // end of namespace mfem_mgis