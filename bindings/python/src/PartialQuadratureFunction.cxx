/*!
 * \file   PartialQuadratureFunction.cxx
 * \brief  this file declares the python bindings of the
 * `PartialQuadratureFunction` class
 *
 * The values of a partial quadrature function are handled through numpy
 * arrays.
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <string>
#include <string_view>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declarePartialQuadratureFunction(py::module_& m) {
    py::class_<PartialQuadratureFunction> pqf{m, "PartialQuadratureFunction"};
    pqf.doc() =
        "a function defined on the integration points of a partial "
        "quadrature space.\n"
        "\n"
        "Instances of this class are returned by the functions declared in "
        "`MFEMMGIS/MechanicalPostProcessings.hxx`. The values of the "
        "function are handled through numpy arrays.";
    pqf.def_property_readonly(
        "n_components",
        [](const PartialQuadratureFunction& self) {
          return self.getNumberOfComponents();
        },
        "returns the number of components of the function");
    pqf.def(
        "asNumpy",
        [](PartialQuadratureFunction& self) {
          const auto nc = self.getNumberOfComponents();
          const auto stride = self.getDataStride();
          const auto offset = self.getDataOffset();
          const auto npts = getSpaceSize(self.getPartialQuadratureSpace());
          const auto values = self.getValues();
          // a function with a single component is returned as a
          // one-dimensional array
          if (nc == 1) {
            return py::array_t<real>(
                std::vector<py::ssize_t>{npts},
                std::vector<py::ssize_t>{
                    static_cast<py::ssize_t>(stride) *
                    static_cast<py::ssize_t>(sizeof(real))},
                values.data() + offset,
                // without a base object, the values would be copied
                py::cast(&self));
          }
          return py::array_t<real>(
              std::vector<py::ssize_t>{npts, nc},
              std::vector<py::ssize_t>{
                  static_cast<py::ssize_t>(stride) *
                      static_cast<py::ssize_t>(sizeof(real)),
                  static_cast<py::ssize_t>(sizeof(real))},
              values.data() + offset,
              // without a base object, the values would be copied
              py::cast(&self));
        },
        "returns the values of the function as a numpy array whose rows are "
        "the integration points and whose columns are the components of the "
        "function. The array is one-dimensional for a function with a single "
        "component. The returned array shares its memory with the function.");
    // the name of the function is held by the function itself: it is set by
    // the getters of Material.hxx and can be set or read through these methods
    def(pqf, "setName",
        static_cast<bool (PartialQuadratureFunction::*)(mgis::Context&,
                                                        std::string_view)>(
            &PartialQuadratureFunction::setName),
        py::arg("name"),
        "sets the name of the function.\n"
        "\n"
        "The name shall be a valid identifier, optionally followed by an "
        "index between square brackets. An exception is raised if "
        "the given name is not valid. A function which already has a name "
        "can be renamed.");
    def(pqf, "getName",
        static_cast<OptionalReference<const std::string> (
            PartialQuadratureFunction::*)(mgis::Context&) const>(
            &PartialQuadratureFunction::getName),
        "returns the name of the function.\n"
        "\n"
        "An exception is raised if the function has no name.");
  }  // end of declarePartialQuadratureFunction

}  // end of namespace mfem_mgis::python