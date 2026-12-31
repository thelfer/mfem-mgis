/*!
 * \file   MFEMMGIS/ParameterCasters.hxx
 * \brief  this file declares the pybind11 type casters used to expose the
 * `Parameter` and `Parameters` classes to python.
 *
 * Neither `Parameter` nor `Parameters` is exposed as a python class. They are
 * transparently converted at the boundary of the bound functions:
 * - a `Parameter` is converted from and to the python types `bool`, `int`,
 *   `float`, `str`, `list` and `dict`. The `std::function` alternative of the
 *   variant is not exposed;
 * - a `Parameters` is converted from and to a python `dict`.
 *
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PYTHON_PARAMETERCASTERS_HXX
#define LIB_MFEM_MGIS_PYTHON_PARAMETERCASTERS_HXX

#include <optional>

#include <pybind11/pybind11.h>

#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"

namespace mfem_mgis::python::detail {

  /*!
   * \brief converts a python object to a `Parameter`
   * \param[in] src: python object
   * \param[in] convert: whether implicit conversions are allowed
   * \return the converted parameter, or `std::nullopt` if the object cannot be
   * converted. The `std::function` alternative is never produced.
   */
  [[nodiscard]] std::optional<Parameter> parameter_from_python(
      const pybind11::handle& src,
      bool convert);

  /*!
   * \brief converts a python mapping to `Parameters`
   * \param[in] src: python dictionary
   * \param[in] convert: whether implicit conversions are allowed
   * \return the converted parameters, or `std::nullopt` if the object is not a
   * dictionary or if one of its values cannot be converted
   */
  [[nodiscard]] std::optional<Parameters> parameters_from_python(
      const pybind11::handle& src,
      bool convert);

  //! \brief converts a `Parameter` to a python object
  [[nodiscard]] pybind11::object parameter_to_python(const Parameter& src);

  //! \brief converts `Parameters` to a python dictionary
  [[nodiscard]] pybind11::dict parameters_to_python(const Parameters& src);

  /*!
   * \brief converts python keyword arguments to `Parameters`
   * \param[in] kwargs: keyword arguments
   * \return the converted parameters
   */
  [[nodiscard]] Parameters convertKwargsToParameters(
      const pybind11::kwargs& kwargs);

}  // end of namespace mfem_mgis::python::detail

namespace pybind11::detail {

//! \brief type caster of the `Parameter` class
template <>
struct type_caster<mfem_mgis::Parameter> {
  //! \cond
  PYBIND11_TYPE_CASTER(mfem_mgis::Parameter, const_name("Parameter"));
  //! \endcond

  /*!
   * \brief convert a python object
   * \param[in] src: python object
   * \param[in] convert: whether implicit conversions are allowed
   * \return true on success
   */
  bool load(handle src, bool convert);

  /*!
   * \brief convert to a python object
   * \param[in] src: object to be converted
   * \param[in] policy: return value policy, unused
   * \param[in] parent: parent object, unused
   * \return the python object
   */
  static handle cast(const mfem_mgis::Parameter& src,
                     return_value_policy policy,
                     handle parent);
};

//! \brief type caster of the `Parameters` class
template <>
struct type_caster<mfem_mgis::Parameters> {
  //! \cond
  PYBIND11_TYPE_CASTER(mfem_mgis::Parameters, const_name("Parameters"));
  //! \endcond

  /*!
   * \brief convert a python object
   * \param[in] src: python object
   * \param[in] convert: whether implicit conversions are allowed
   * \return true on success
   */
  bool load(handle src, bool convert);

  /*!
   * \brief convert to a python object
   * \param[in] src: object to be converted
   * \param[in] policy: return value policy, unused
   * \param[in] parent: parent object, unused
   * \return the python object
   */
  static handle cast(const mfem_mgis::Parameters& src,
                     return_value_policy policy,
                     handle parent);
};

}  // end of namespace pybind11::detail

#endif /* LIB_MFEM_MGIS_PYTHON_PARAMETERCASTERS_HXX */