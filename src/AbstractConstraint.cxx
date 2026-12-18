/*!
 * \file   src/AbstractConstraint.cxx
 * \brief  This file implements the `AbstractConstraint` class
 * \author Thomas Helfer
 * \date   10/12/2026
 */

#include <cmath>
#include <string>
#include <tuple>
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

  StrategySpecifications extractStrategySpecifications(
      const attributes::Throwing throwing, const Parameters& params) {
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
    // common parameters, read by the resolution from the first constraint
    if (contains(method_parameters, "MaximumActiveSetIterations")) {
      const auto& v =
          get(throwing, method_parameters, "MaximumActiveSetIterations");
      real n = 0.0;
      if (is<size_type>(v)) {
        n = static_cast<real>(get<size_type>(throwing, method_parameters,
                                             "MaximumActiveSetIterations"));
      } else if (is<real>(v)) {
        n = get<real>(throwing, method_parameters,
                      "MaximumActiveSetIterations");
      } else {
        raise("the MaximumActiveSetIterations parameter must be an integer");
      }
      if (n < 1.0 || n != std::floor(n)) {
        raise(
            "the MaximumActiveSetIterations parameter must be an integer "
            "greater than or equal to one");
      }
      method_parameters.replaceOrInsert("MaximumActiveSetIterations",
                                        size_type{static_cast<size_type>(n)});
    }
    if (contains(method_parameters, "LinearSolver")) {
      const auto& v = get(throwing, method_parameters, "LinearSolver");
      if (is<Parameters>(v)) {
        // a dictionary whose single key is the name of the linear solver and
        // whose value is a dictionary of options
        std::ignore =
            extractFactoryArgument(throwing, get<Parameters>(throwing, v));
      } else if (!is<std::string>(v)) {
        raise("the LinearSolver parameter must be a string or a dictionary");
      } else if (get<std::string>(throwing, v).empty()) {
        raise("the LinearSolver parameter must be a non-empty string");
      }
    }
    if (s == Strategy::LagrangeMultipliers) {
      // the Lagrange multipliers strategy has a single method: the Method
      // parameter does not make sense and the resolution parameters are
      // accepted
      for (const auto& [name, value] : method_parameters) {
        if (name != "MaximumActiveSetIterations" && name != "LinearSolver" &&
            name != "MultiplierResidualTolerance") {
          raise("unknown method parameter '" + name +
                "' of the strategy 'LagrangeMultipliers': expected "
                "'MaximumActiveSetIterations', 'LinearSolver' or "
                "'MultiplierResidualTolerance'");
        }
      }
      if (contains(method_parameters, "MultiplierResidualTolerance")) {
        const auto& v =
            get(throwing, method_parameters, "MultiplierResidualTolerance");
        if (!is<real>(v)) {
          raise("the MultiplierResidualTolerance parameter must be a real");
        }
        if (get<real>(throwing, method_parameters,
                      "MultiplierResidualTolerance") < 0.0) {
          raise(
              "the MultiplierResidualTolerance parameter must not be "
              "negative");
        }
      }
    } else {
      for (const auto& [name, value] : method_parameters) {
        if (name == "Method") {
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
        } else if (name == "Tolerance") {
          if (!is<real>(value)) {
            raise("the Tolerance parameter of the strategy '" +
                  strategyNameOf(s) + "' must be a real");
          }
          if (get<real>(throwing, method_parameters, "Tolerance") <= 0.0) {
            raise("the Tolerance parameter of the strategy '" +
                  strategyNameOf(s) + "' must be greater than zero");
          }
        } else if (name == "CoarseCoupling") {
          if (!is<bool>(value)) {
            raise("the CoarseCoupling parameter of the strategy '" +
                  strategyNameOf(s) + "' must be a boolean");
          }
        } else if (name == "MultiplierEstimate") {
          if (!is<std::string>(value)) {
            raise("the MultiplierEstimate parameter of the strategy '" +
                  strategyNameOf(s) + "' must be a string");
          }
          const auto& estimate = get<std::string>(throwing, method_parameters,
                                                  "MultiplierEstimate");
          if (estimate != multiplier_estimate_lagged &&
              estimate != multiplier_estimate_newton_step) {
            raise("invalid estimate '" + estimate +
                  "' for the MultiplierEstimate parameter of the strategy '" +
                  strategyNameOf(s) + "': expected '" +
                  std::string(multiplier_estimate_lagged) + "' or '" +
                  std::string(multiplier_estimate_newton_step) + "'");
          }
        } else if (name == "MaximumActiveSetIterations" ||
                   name == "LinearSolver") {
          // common parameters, validated above
        } else {
          raise("unknown method parameter '" + name + "' of the strategy '" +
                strategyNameOf(s) +
                "': expected 'Method', 'Tolerance', 'CoarseCoupling', "
                "'MultiplierEstimate', 'MaximumActiveSetIterations' or "
                "'LinearSolver'");
        }
      }
    }
    return {s, method, method_parameters};
  }  // end of extractStrategySpecifications

  real getMethodTolerance(Context& ctx, const AbstractConstraint& c) noexcept {
    const auto& mp = c.getStrategyMethodParameters();
    if (!contains(mp, "Tolerance")) {
      return 1e-12;
    }
    auto o = get<real>(ctx, mp, "Tolerance");
    return isInvalid(o) ? 1e-12 : *o;
  }  // end of getMethodTolerance

  bool getMethodCoarseCoupling(Context& ctx,
                               const AbstractConstraint& c) noexcept {
    const auto& mp = c.getStrategyMethodParameters();
    if (!contains(mp, "CoarseCoupling")) {
      return true;
    }
    auto o = get<bool>(ctx, mp, "CoarseCoupling");
    return isInvalid(o) ? true : *o;
  }  // end of getMethodCoarseCoupling

  size_type getMethodMaximumActiveSetIterations(
      Context& ctx, const AbstractConstraint& c) noexcept {
    const auto& mp = c.getStrategyMethodParameters();
    if (!contains(mp, "MaximumActiveSetIterations")) {
      return 100;
    }
    auto o = get<size_type>(ctx, mp, "MaximumActiveSetIterations");
    return isInvalid(o) ? 100 : *o;
  }  // end of getMethodMaximumActiveSetIterations

  std::pair<std::string, Parameters> getMethodLinearSolver(
      Context& ctx, const AbstractConstraint& c) noexcept {
    const auto& mp = c.getStrategyMethodParameters();
    if (!contains(mp, "LinearSolver")) {
      return {};
    }
    const auto p = mp.get(ctx, "LinearSolver");
    if (isInvalid(p)) {
      return {};
    }
    if (is<std::string>(*p)) {
      return {get<std::string>(may_throw, *p), Parameters{}};
    }
    auto o = extractFactoryArgument(ctx, get<Parameters>(may_throw, *p));
    return isInvalid(o) ? std::pair<std::string, Parameters>{} : *o;
  }  // end of getMethodLinearSolver

  std::string getMethodMultiplierEstimate(
      Context& ctx, const AbstractConstraint& c) noexcept {
    const auto& mp = c.getStrategyMethodParameters();
    if (!contains(mp, "MultiplierEstimate")) {
      return multiplier_estimate_lagged;
    }
    auto o = get<std::string>(ctx, mp, "MultiplierEstimate");
    return isInvalid(o) ? std::string(multiplier_estimate_lagged) : *o;
  }  // end of getMethodMultiplierEstimate

  real getMethodMultiplierResidualTolerance(
      Context& ctx, const AbstractConstraint& c) noexcept {
    const auto& mp = c.getStrategyMethodParameters();
    if (!contains(mp, "MultiplierResidualTolerance")) {
      return -1.0;
    }
    auto o = get<real>(ctx, mp, "MultiplierResidualTolerance");
    return isInvalid(o) ? -1.0 : *o;
  }  // end of getMethodMultiplierResidualTolerance

  Strategy extractStrategy(const attributes::Throwing throwing,
                           const Parameters& params) {
    return extractStrategySpecifications(throwing, params).strategy;
  }  // end of extractStrategy

  bool extractStrategy(Context& ctx,
                       const Parameters& params,
                       Strategy& s) noexcept {
    StrategySpecifications spec{};
    if (!extractStrategySpecifications(ctx, params, spec)) {
      return false;
    }
    s = spec.strategy;
    return true;
  }  // end of extractStrategy

  bool extractStrategySpecifications(Context& ctx,
                                     const Parameters& params,
                                     StrategySpecifications& spec) noexcept {
    try {
      spec = extractStrategySpecifications(attributes::Throwing{}, params);
    } catch (...) {
      return mgis::registerExceptionInErrorBacktrace(ctx);
    }
    return true;
  }  // end of extractStrategySpecifications

}  // end of namespace mfem_mgis