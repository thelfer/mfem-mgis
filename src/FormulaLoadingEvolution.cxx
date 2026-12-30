/*!
 * \file   src/FormulaLoadingEvolution.cxx
 * \brief  This file implements the `FormulaLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <optional>
#include <string>
#include <tuple>
#include <vector>
#include "TFEL/Math/Evaluator.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/Loading/FormulaLoadingEvolution.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  FormulaLoadingEvolution::FormulaLoadingEvolution(const Parameters& params) {
    const auto validator =
        ParametersValidator{}
            .add<std::string>(
                "Formula",
                "formula defining the evolution of the loading. The time is "
                "available through the variable 't'",
                {.required = true})
            .add<Parameters>(
                "Parameters",
                "dictionary associating the names of the additional variables "
                "used by the formula to their values. The name 't' is "
                "reserved for the time");
    validator.validate(may_throw, params);
    const auto& formula = get<std::string>(may_throw, params, "Formula");
    // collecting the variables: the time is always available through 't' and
    // the additional variables are given by the 'Parameters' parameter
    std::vector<std::string> variables{"t"};
    std::vector<std::pair<std::string, real>> additional_variables;
    if (contains(params, "Parameters")) {
      const auto& additional = get<Parameters>(may_throw, params, "Parameters");
      additional_variables.reserve(additional.size());
      for (const auto& [name, value] : additional) {
        if (name == "t") {
          raise(
              "FormulaLoadingEvolution::FormulaLoadingEvolution: the name "
              "'t' is reserved for the time and cannot be used in parameter "
              "'Parameters'");
        }
        variables.push_back(name);
        additional_variables.emplace_back(name, get<real>(may_throw, value));
      }
    }
    // parsing the formula: an exception is thrown if the formula is invalid or
    // if it uses a variable which is neither 't' nor an additional variable
    this->evaluator.setFunction(variables, formula);
    // setting the values of the additional variables
    for (const auto& [name, value] : additional_variables) {
      this->evaluator.setVariableValue(name, value);
    }
  }  // end of FormulaLoadingEvolution::FormulaLoadingEvolution

  std::optional<real> FormulaLoadingEvolution::getValue(
      Context& ctx, const real t) const noexcept {
    // The evaluation of the formula may throw exceptions, which are
    // incompatible with the noexcept contract of this method and with the
    // MGIS error handling: they are caught and reported through the
    // context.
    try {
      this->evaluator.setVariableValue("t", t);
      return this->evaluator.getValue();
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return {};
    }
  }  // end of getValue

  FormulaLoadingEvolution::~FormulaLoadingEvolution() noexcept = default;

}  // end of namespace mfem_mgis