/*!
 * \file   ParameterCasters.cxx
 * \brief  this file implements the pybind11 type casters used to expose the
 * `Parameter` and `Parameters` classes to python
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <type_traits>
#include <utility>
#include <variant>

#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include "MFEMMGIS/ParameterCasters.hxx"

namespace mfem_mgis::python::detail {

  /*!
   * \brief builds a `Parameter` holding the given value
   * \tparam T: type of the value
   * \param[in] v: value
   * \return the built parameter
   * \note the underlying variant is assigned directly so that the correct
   * alternative is selected without any ambiguity, the `std::function`
   * alternative never being produced.
   */
  template <typename T>
  static Parameter make_parameter(T&& v) {
    Parameter p;
    p.as_std_variant() = std::forward<T>(v);
    return p;
  }  // end of make_parameter

  /*!
   * \brief convert a python integer to a parameter
   * \param[in] src: python integer
   * \return the parameter, or nothing if the integer is too large, in which
   * case the caller reports the associated key or index
   */
  static std::optional<Parameter> integer_from_python(
      const pybind11::handle& src) {
    auto caster = pybind11::detail::make_caster<size_type>{};
    if (!caster.load(src, true)) {
      return std::nullopt;
    }
    return make_parameter(pybind11::detail::cast_op<size_type>(caster));
  }  // end of integer_from_python

  std::optional<Parameter> parameter_from_python(const pybind11::handle& src,
                                                 bool convert) {
    if (!src) {
      return std::nullopt;
    }
    // bool must be checked before int: bool is a subclass of int in python
    if (pybind11::isinstance<pybind11::bool_>(src)) {
      return make_parameter(src.cast<bool>());
    }
    if (pybind11::isinstance<pybind11::int_>(src)) {
      return integer_from_python(src);
    }
    if (pybind11::isinstance<pybind11::float_>(src)) {
      return make_parameter(src.cast<real>());
    }
    if (pybind11::isinstance<pybind11::str>(src)) {
      return make_parameter(src.cast<std::string>());
    }
    // lists and tuples are converted to a vector of parameters: the index of
    // the invalid value is reported when the conversion fails
    if (pybind11::isinstance<pybind11::list>(src) ||
        pybind11::isinstance<pybind11::tuple>(src)) {
      const pybind11::sequence seq =
          pybind11::reinterpret_borrow<pybind11::sequence>(src);
      std::vector<Parameter> values;
      values.reserve(seq.size());
      for (std::size_t i = 0; i != seq.size(); ++i) {
        auto p = parameter_from_python(seq[i], convert);
        if (!p) {
          if (convert) {
            throw pybind11::type_error("cannot convert the value at index " +
                                       std::to_string(i) +
                                       " of the list to a parameter");
          }
          return std::nullopt;
        }
        values.push_back(std::move(*p));
      }
      return make_parameter(std::move(values));
    }
    // numpy arrays are converted through their python representation, which
    // preserves the data types as python bools, ints and floats
    if (pybind11::isinstance<pybind11::array>(src)) {
      return parameter_from_python(src.attr("tolist")(), convert);
    }
    // numpy scalars, such as `numpy.float32` or `numpy.bool_`: `item` returns
    // the python equivalent, or the same object if there is none
    if (pybind11::hasattr(src, "dtype") && pybind11::hasattr(src, "item")) {
      const pybind11::object v = src.attr("item")();
      if (!pybind11::type::handle_of(v).is(pybind11::type::handle_of(src))) {
        return parameter_from_python(v, convert);
      }
    }
    // objects implementing the index protocol
    if (pybind11::hasattr(src, "__index__")) {
      return integer_from_python(src.attr("__index__")());
    }
    if (pybind11::isinstance<pybind11::dict>(src)) {
      auto params = parameters_from_python(src, convert);
      if (!params) {
        return std::nullopt;
      }
      return make_parameter(std::move(*params));
    }
    return std::nullopt;
  }  // end of parameter_from_python

  std::optional<Parameters> parameters_from_python(const pybind11::handle& src,
                                                   bool convert) {
    if (!pybind11::isinstance<pybind11::dict>(src)) {
      return std::nullopt;
    }
    Parameters params;
    const pybind11::dict d = pybind11::reinterpret_borrow<pybind11::dict>(src);
    for (const auto& [key, value] : d) {
      if (!pybind11::isinstance<pybind11::str>(key)) {
        if (convert) {
          throw pybind11::type_error(
              "the keys of a dictionary of parameters shall be strings: '" +
              pybind11::str(key).cast<std::string>() + "' is not a string");
        }
        return std::nullopt;
      }
      auto p = parameter_from_python(value, convert);
      if (!p) {
        if (convert) {
          throw pybind11::type_error(
              "cannot convert the value associated with the key '" +
              key.cast<std::string>() + "' to a parameter");
        }
        return std::nullopt;
      }
      params.replaceOrInsert(key.cast<std::string>(), std::move(*p));
    }
    return params;
  }  // end of parameters_from_python

  pybind11::object parameter_to_python(const Parameter& src) {
    const ParameterVariant& variant = src.as_std_variant();
    return std::visit(
        [](const auto& arg) -> pybind11::object {
          using Type = std::decay_t<decltype(arg)>;
          if constexpr (std::is_same_v<Type, std::monostate>) {
            return pybind11::none();
          } else if constexpr (std::is_same_v<Type, bool> ||
                               std::is_same_v<Type, size_type> ||
                               std::is_same_v<Type, real> ||
                               std::is_same_v<Type, std::string>) {
            return pybind11::cast(arg);
          } else if constexpr (std::is_same_v<Type, Parameters>) {
            return parameters_to_python(arg);
          } else if constexpr (std::is_same_v<Type, std::vector<Parameter>>) {
            pybind11::list result;
            for (const auto& element : arg) {
              result.append(parameter_to_python(element));
            }
            return result;
          } else {
            // std::function<real(const real)> is not exposed to python
            throw pybind11::type_error(
                "a parameter holding a function cannot be converted to python");
          }
        },
        variant);
  }  // end of parameter_to_python

  pybind11::dict parameters_to_python(const Parameters& src) {
    pybind11::dict result;
    for (const auto& [name, value] : src) {
      result[pybind11::str(name)] = parameter_to_python(value);
    }
    return result;
  }  // end of parameters_to_python

  Parameters convertKwargsToParameters(const pybind11::kwargs& kwargs) {
    // the conversion reports the key associated with the invalid value
    auto params = parameters_from_python(kwargs, true);
    if (!params) {
      throw pybind11::type_error("cannot convert keyword arguments to parameters");
    }
    return std::move(*params);
  }  // end of convertKwargsToParameters

}  // end of namespace mfem_mgis::python::detail

namespace pybind11::detail {

bool type_caster<mfem_mgis::Parameter>::load(handle src, bool convert) {
  auto p = mfem_mgis::python::detail::parameter_from_python(src, convert);
  if (!p) {
    return false;
  }
  value = std::move(*p);
  return true;
}  // end of load

handle type_caster<mfem_mgis::Parameter>::cast(
    const mfem_mgis::Parameter& src,
    return_value_policy /* policy */,
    handle /* parent */) {
  return mfem_mgis::python::detail::parameter_to_python(src).release();
}  // end of cast

bool type_caster<mfem_mgis::Parameters>::load(handle src, bool convert) {
  auto p = mfem_mgis::python::detail::parameters_from_python(src, convert);
  if (!p) {
    return false;
  }
  value = std::move(*p);
  return true;
}  // end of load

handle type_caster<mfem_mgis::Parameters>::cast(
    const mfem_mgis::Parameters& src,
    return_value_policy /* policy */,
    handle /* parent */) {
  return mfem_mgis::python::detail::parameters_to_python(src).release();
}  // end of cast

}  // end of namespace pybind11::detail