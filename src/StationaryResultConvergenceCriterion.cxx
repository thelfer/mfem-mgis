/*!
 * \file   src/StationaryResultConvergenceCriterion.cxx
 * \brief  This file implements the
 * `StationaryResultConvergenceCriterion` class
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "MFEMMGIS/ComputeNextStateOutput.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/StationaryResultConvergenceCriterion.hxx"
#include "MFEMMGIS/TimeStep.hxx"

namespace mfem_mgis {

  const char *const StationaryResultConvergenceCriterion::ToleranceParameter =
      "Tolerance";
  const char *const StationaryResultConvergenceCriterion::ItemParameter =
      "Item";
  const char *const StationaryResultConvergenceCriterion::KeyParameter =
      "Key";

  std::string
  StationaryResultConvergenceCriterion::getDescription() noexcept {
    return "a convergence criterion which checks that the values provided by "
           "the coupling items are stationary";
  }  // end of getDescription

  std::map<std::string, std::string>
  StationaryResultConvergenceCriterion::getParametersDescription() noexcept {
    return {
        {"Tolerance",
         "maximum accepted absolute difference between the values provided at "
         "two consecutive iterations"},
        {"Item",
         "name of the coupling item providing the compared values; all the "
         "items providing the key are compared if this parameter is not "
         "set"},
        {"Key",
         "key holding the compared values in the output of the coupling items "
         "(Field by default)"}};
  }  // end of getParametersDescription

  StationaryResultConvergenceCriterion::StationaryResultConvergenceCriterion(
      Context &, const Parameters &parameters) {
    this->tolerance = get<real>(throwing, parameters, ToleranceParameter);
    // this comparison also rejects NaN
    if (!((this->tolerance >= 0) && std::isfinite(this->tolerance))) {
      raise(
          "the parameter 'Tolerance' must be a finite positive or null number");
    }
    this->key = "Field";
    if (contains(parameters, ItemParameter)) {
      this->item_name = get<std::string>(throwing, parameters, ItemParameter);
    }
    if (contains(parameters, KeyParameter)) {
      this->key = get<std::string>(throwing, parameters, KeyParameter);
    }
    checkParameters(throwing,
                    parameters,
                    std::vector<std::string>{ToleranceParameter,
                                             ItemParameter,
                                             KeyParameter});
  }  // end of StationaryResultConvergenceCriterion

  bool StationaryResultConvergenceCriterion::
      performInitializationTasksAtTheBeginningOfTheTimeStep(
          Context &, const TimeStep &) noexcept {
    // the first iteration of a time step initializes the comparison
    this->previous_values.clear();
    return true;
  }  // end of performInitializationTasksAtTheBeginningOfTheTimeStep

  std::optional<bool> StationaryResultConvergenceCriterion::check(
      Context &ctx, const ComputeNextStateOutput &o) const noexcept {
    const auto oitems = get<std::vector<Parameter>>(ctx, o, "ItemsOutputs");
    if (isInvalid(oitems)) {
      return {};
    }
    auto converged = true;
    auto matched = 0;
    // the values are associated with the index of the item: several items may
    // have the same name
    auto item_index = size_type{};
    for (const auto &item : *oitems) {
      const auto index = item_index;
      ++item_index;
      const auto oitem = get<Parameters>(ctx, item);
      if (!oitem) {
        std::ignore =
            ctx.registerErrorMessage("invalid item output in the output of "
                                     "the coupling scheme");
        return {};
      }
      const auto oname = get<std::string>(ctx, *oitem, "Name");
      if (isInvalid(oname)) {
        std::ignore = ctx.registerErrorMessage(
            "the output of a coupling item has no name");
        return {};
      }
      if (this->item_name && (*this->item_name != *oname)) {
        continue;
      }
      const auto oout = get<Parameters>(ctx, *oitem, "Output");
      if (!oout || !contains(*oout, this->key)) {
        // the item does not provide the compared values
        continue;
      }
      const auto ovalues = get<std::vector<Parameter>>(ctx, *oout, this->key);
      if (isInvalid(ovalues)) {
        std::ignore = ctx.registerErrorMessage(
            "invalid values provided by the coupling item '" + *oname + "'");
        return {};
      }
      auto values = std::vector<real>{};
      values.reserve(ovalues->size());
      for (const auto &v : *ovalues) {
        const auto &variant = v.as_std_variant();
        if (!std::holds_alternative<real>(variant)) {
          std::ignore = ctx.registerErrorMessage(
              "the values provided by the coupling item '" + *oname +
              "' are not real numbers");
          return {};
        }
        values.push_back(std::get<real>(variant));
      }
      ++matched;
      const auto oprev = this->previous_values.find(index);
      if (oprev == this->previous_values.end()) {
        // the first iteration initializes the comparison
        this->previous_values.emplace(index, std::move(values));
        converged = false;
        continue;
      }
      if (oprev->second.size() != values.size()) {
        std::ignore = ctx.registerErrorMessage(
            "the number of values provided by the coupling item '" + *oname +
            "' changed from an iteration to the next one");
        return {};
      }
      for (size_type i = 0; i != values.size(); ++i) {
        // this comparison is false if one of the values is not finite: such
        // values are never stationary, so that the time step fails and can be
        // computed again with a lower time increment
        if (!(std::abs(values[i] - oprev->second[i]) <= this->tolerance)) {
          converged = false;
        }
      }
      this->previous_values[index] = std::move(values);
    }
    if (matched == 0) {
      std::ignore = ctx.registerErrorMessage(
          "no coupling item provides the key '" + this->key + "'");
      return {};
    }
    return converged;
  }  // end of check

  bool StationaryResultConvergenceCriterion::update(Context &) noexcept {
    return true;
  }

  bool StationaryResultConvergenceCriterion::revert(Context &) noexcept {
    // the first iteration of the restarted time step initializes the
    // comparison
    this->previous_values.clear();
    return true;
  }

  StationaryResultConvergenceCriterion::
      ~StationaryResultConvergenceCriterion() noexcept = default;

}  // end of namespace mfem_mgis