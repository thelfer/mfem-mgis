/*!
 * \file   src/DataLoadingEvolution.cxx
 * \brief  This file implements the `DataLoadingEvolution` class
 * \author Thomas Helfer
 * \date   21/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <charconv>
#include <cmath>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>
#include "TFEL/Math/CubicSpline.hxx"
#include "TFEL/Math/LinearInterpolation.hxx"
#include "MGIS/ErrorBacktrace.hxx"
#include "MGIS/Raise.hxx"
#include "MFEMMGIS/Loading/DataLoadingEvolution.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  DataLoadingEvolution::DataLoadingEvolution(Context& ctx,
                                             const Parameters& params) {
    auto or_raise = ctx.getThrowingFailureHandler();
    const auto validator =
        ParametersValidator{}
            .add<Parameters, std::vector<Parameter>>(
                "Values",
                "dictionary associating times, written as strings, to the "
                "value of the loading at this time, or list of values "
                "associated with the times given by the 'Times' parameter",
                {.required = true})
            .add<std::vector<Parameter>>(
                "Times",
                "times at which the value of the loading is given. When this "
                "parameter is set, the 'Values' parameter shall be a list of "
                "values associated with these times")
            .add<std::string>(
                "Interpolation",
                "interpolation scheme used between two consecutive times: "
                "'Linear' (default) or 'CubicSpline'")
            .add<std::string>(
                "Extrapolation",
                "extrapolation scheme used outside the range of the provided "
                "times: 'Bounded' (default), 'Constant' or 'Linear'");
    validator.validate(ctx, params) | or_raise;
    // parsing the time/value pairs
    std::vector<std::pair<real, real>> data;
    const auto has_times = contains(params, "Times");
    if (has_times != is<std::vector<Parameter>>(may_throw, params, "Values")) {
      raise(
          "DataLoadingEvolution::DataLoadingEvolution: parameter 'Values' "
          "must be a list if parameter 'Times' is given, and a dictionary "
          "otherwise");
    }
    if (has_times) {
      const auto& given_times =
          get<std::vector<Parameter>>(may_throw, params, "Times");
      const auto& given_values =
          get<std::vector<Parameter>>(may_throw, params, "Values");
      if (given_times.size() != given_values.size()) {
        raise(
            "DataLoadingEvolution::DataLoadingEvolution: parameters 'Times' "
            "and 'Values' must have the same size");
      }
      data.reserve(given_times.size());
      for (std::size_t i = 0u; i != given_times.size(); ++i) {
        if ((!is<real>(given_times[i])) || (!is<real>(given_values[i]))) {
          raise(
              "DataLoadingEvolution::DataLoadingEvolution: parameters "
              "'Times' and 'Values' must hold real values: the value at "
              "index " +
              std::to_string(i) + " is invalid");
        }
        data.emplace_back(get<real>(may_throw, given_times[i]),
                          get<real>(may_throw, given_values[i]));
      }
    } else {
      const auto& values_dict = get<Parameters>(may_throw, params, "Values");
      data.reserve(values_dict.size());
      for (const auto& [time_as_string, value] : values_dict) {
        auto t = real{};
        const auto* const first = time_as_string.data();
        const auto* const last = first + time_as_string.size();
        const auto [ptr, ec] = std::from_chars(first, last, t);
        if ((ec != std::errc{}) || (ptr != last) || (!std::isfinite(t))) {
          raise("DataLoadingEvolution::DataLoadingEvolution: invalid time '" +
                time_as_string + "' in parameter 'Values'");
        }
        data.emplace_back(t, get<real>(may_throw, value));
      }
    }
    if (data.empty()) {
      raise(
          "DataLoadingEvolution::DataLoadingEvolution: parameter 'Values' "
          "must not be empty");
    }
    for (const auto& [t, v] : data) {
      if ((!std::isfinite(t)) || (!std::isfinite(v))) {
        raise(
            "DataLoadingEvolution::DataLoadingEvolution: the times and the "
            "values must be finite");
      }
    }
    std::sort(data.begin(), data.end());
    for (std::size_t i = 1u; i != data.size(); ++i) {
      if (!(data[i].first > data[i - 1].first)) {
        raise(
            "DataLoadingEvolution::DataLoadingEvolution: times must be "
            "strictly increasing in parameter 'Values'");
      }
    }
    this->times.reserve(data.size());
    this->values.reserve(data.size());
    for (const auto& [t, v] : data) {
      this->times.push_back(t);
      this->values.push_back(v);
    }
    // interpolation scheme
    this->use_cubic_spline = false;
    if (contains(params, "Interpolation")) {
      const auto& interpolation =
          get<std::string>(may_throw, params, "Interpolation");
      if (interpolation == "CubicSpline") {
        this->use_cubic_spline = true;
      } else if (interpolation != "Linear") {
        raise(
            "DataLoadingEvolution::DataLoadingEvolution: invalid "
            "interpolation scheme '" +
            interpolation + "' (expected 'Linear' or 'CubicSpline')");
      }
    }
    // extrapolation scheme
    this->linear_extrapolation = false;
    if (contains(params, "Extrapolation")) {
      const auto& extrapolation =
          get<std::string>(may_throw, params, "Extrapolation");
      if (extrapolation == "Linear") {
        this->linear_extrapolation = true;
      } else if ((extrapolation != "Bounded") &&
                 (extrapolation != "Constant")) {
        raise(
            "DataLoadingEvolution::DataLoadingEvolution: invalid "
            "extrapolation scheme '" +
            extrapolation + "' (expected 'Bounded', 'Constant' or 'Linear')");
      }
    }
    // building the cubic spline, if required
    if (this->use_cubic_spline) {
      this->cubic_spline = tfel::math::CubicSpline<real>{};
      this->cubic_spline->setCollocationPoints(this->times, this->values);
    }
  }  // end of DataLoadingEvolution::DataLoadingEvolution

  std::optional<real> DataLoadingEvolution::getValue(
      Context& ctx, const real t) const noexcept {
    // The functions of TFEL/Math used to interpolate the values report the
    // violation of their contracts by aborting the process, unless a
    // contract violation handler has been set, and they may throw
    // exceptions. Both behaviours are incompatible with the MGIS error
    // handling, which requires to report the errors through the context:
    // the contracts required by these functions are therefore checked
    // before calling them and any exception is caught.
    if (this->times.empty() || (this->times.size() != this->values.size())) {
      return ctx.registerErrorMessage(
          "the time/value pairs of the loading evolution are not valid");
    }
    if (this->use_cubic_spline && isInvalid(this->cubic_spline)) {
      return ctx.registerErrorMessage(
          "the cubic spline of the loading evolution is not initialized");
    }
    try {
      if (this->use_cubic_spline) {
        const auto& points = this->cubic_spline->getCollocationPoints();
        if (this->linear_extrapolation) {
          return tfel::math::computeCubicSplineInterpolation<true>(points, t);
        }
        return tfel::math::computeCubicSplineInterpolation<false>(points, t);
      }
      if (this->linear_extrapolation) {
        return tfel::math::computeLinearInterpolation<true>(this->times,
                                                            this->values, t);
      }
      return tfel::math::computeLinearInterpolation<false>(this->times,
                                                           this->values, t);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return {};
    }
  }  // end of getValue

  DataLoadingEvolution::~DataLoadingEvolution() noexcept = default;

}  // end of namespace mfem_mgis