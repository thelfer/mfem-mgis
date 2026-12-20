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

  Strategy extractStrategy(attributes::Throwing, const Parameters& params) {
    if (!contains(params, "Strategy")) {
      return Strategy::Elimination;
    }
    const auto s = get<std::string>(throwing, params, "Strategy");
    if (s == "Elimination") {
      return Strategy::Elimination;
    }
    if (s == "LagrangeMultipliers") {
      return Strategy::LagrangeMultipliers;
    }
    raise("invalid enforcement strategy '" + s +
          "': expected 'Elimination' "
          "or 'LagrangeMultipliers'");
  }  // end of extractStrategy

  bool extractStrategy(Context& ctx,
                       const Parameters& params,
                       Strategy& s) noexcept {
    try {
      s = extractStrategy(throwing, params);
    } catch (...) {
      return mgis::registerExceptionInErrorBacktrace(ctx);
    }
    return true;
  }  // end of extractStrategy

}  // end of namespace mfem_mgis
