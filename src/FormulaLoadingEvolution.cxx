/*!
 * \file   src/FormulaLoadingEvolution.cxx
 * \brief  This file implements the `FormulaLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 */

#include <optional>
#include <string>
#include <tuple>
#include <vector>
#include "TFEL/Math/Evaluator.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MFEMMGIS/FormulaLoadingEvolution.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  FormulaLoadingEvolution::FormulaLoadingEvolution(const Parameters& params) {
    const auto validator = ParametersValidator{}.add<std::string>(
        "Formula",
        "formula defining the evolution of the loading. The time is available "
        "through the variable 't'",
        {.required = true});
    validator.validate(may_throw, params);
    const auto& formula = get<std::string>(may_throw, params, "Formula");
    this->evaluator.setFunction(std::vector<std::string>{"t"}, formula);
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