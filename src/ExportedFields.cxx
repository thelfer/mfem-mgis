/*!
 * \file   src/ExportedFields.cxx
 * \brief  This file implements the `getExportedFields` and
 * `checkExportedFields` functions
 * \author Thomas Helfer
 * \date   23/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include "MFEMMGIS/ExportedFields.hxx"

namespace mfem_mgis {

  std::optional<std::vector<ExportedField>> checkExportedFields(
      Context& ctx, std::vector<ExportedField> fields) noexcept {
    for (auto& field : fields) {
      for (const auto& f : field.functions) {
        const auto location =
            f.getPartialQuadratureSpace().getLocationName();
        if (!field.locations.insert(location).second) {
          return ctx.registerErrorMessage(
              "several functions named '" + field.name + "' are defined on " +
              location);
        }
      }
    }
    for (const auto& field : fields) {
      if (field.locations != fields.front().locations) {
        return ctx.registerErrorMessage(
            "the fields '" + fields.front().name + "' and '" + field.name +
            "' are not defined on the same materials or boundaries");
      }
    }
    return fields;
  }  // end of checkExportedFields

  std::optional<std::vector<ExportedField>> getExportedFields(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>&
          fcts) noexcept {
    auto fields = std::vector<ExportedField>{};
    for (const auto& f : fcts) {
      const auto oname = f.getName(ctx);
      if (isInvalid(oname)) {
        return {};
      }
      auto p = std::find_if(
          fields.begin(), fields.end(),
          [&oname](const ExportedField& e) { return e.name == *oname; });
      if (p == fields.end()) {
        p = fields.insert(
            fields.end(),
            ExportedField{.name = *oname, .functions = {}, .locations = {}});
      }
      p->functions.push_back(f);
    }
    return checkExportedFields(ctx, std::move(fields));
  }  // end of getExportedFields

}  // end of namespace mfem_mgis