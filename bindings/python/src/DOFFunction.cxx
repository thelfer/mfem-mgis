/*!
 * \file   DOFFunction.cxx
 * \brief  this file declares the python bindings of the `DOFFunction` class
 *
 * The values of a dof function are handled through numpy arrays sharing
 * their memory with the function.
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "MFEMMGIS/DOFFunction.hxx"
#include "MFEMMGIS/FiniteElementSpacesManager.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareDOFFunction(py::module_& m) {
    py::class_<DOFFunction> cls{m, "DOFFunction"};
    cls.doc() =
        "a function defined on the degrees of freedom located on a material "
        "or on a boundary.\n"
        "\n"
        "Instances of this class are built from the finite element spaces "
        "manager of a physical system, see "
        "`PhysicalSystem.getFiniteElementSpacesManager`. The values of the "
        "function are handled through numpy arrays.";
    cls.def(py::init([](const FiniteElementSpacesManager& manager,
                        const Parameters& params) {
              mgis::Context ctx;
              return std::make_unique<DOFFunction>(ctx, manager, params);
            }),
            py::arg("manager"), py::arg("params"),
            "initializes the function from a finite element spaces manager "
            "and a dictionary of parameters.\n"
            "\n"
            "The parameters must contain exactly one of the `Material` or "
            "`Boundary` keys, whose value is the identifier or the name of "
            "the material or of the boundary, and may contain the "
            "`NumberOfComponents` key, which defaults to 1: it gives the "
            "vectorial dimension of the finite element space on which the "
            "function is built. The `Name` key may be used to set the name of "
            "the function: see `setName`.");
    cls.def(py::init([](mgis::Context& ctx,
                        const FiniteElementSpacesManager& manager,
                        const Parameters& params) {
              return std::make_unique<DOFFunction>(ctx, manager, params);
            }),
            py::arg("ctx"), py::arg("manager"), py::arg("params"),
            "initializes the function from a finite element spaces manager, "
            "a dictionary of parameters and an explicit context");
    cls.def_property_readonly(
        "n_components",
        [](const DOFFunction& self) {
          return self.getNumberOfComponents();
        },
        "returns the number of components of the function");
    // the name of the function is held by the function itself: it is used to
    // name the field it defines when the function is exported: see
    // `exportToVTK`
    def(cls, "setName",
        static_cast<bool (DOFFunction::*)(mgis::Context&, std::string_view)>(
            &DOFFunction::setName),
        py::arg("name"),
        "sets the name of the function.\n"
        "\n"
        "The name shall be a valid identifier, optionally followed by an "
        "index between square brackets. An exception is raised if "
        "the given name is not valid. A function which already has a name "
        "can be renamed.");
    def(cls, "getName",
        static_cast<OptionalReference<const std::string> (
            DOFFunction::*)(mgis::Context&) const>(
            &DOFFunction::getName),
        "returns the name of the function.\n"
        "\n"
        "An exception is raised if the function has no name.");
    cls.def(
        "asNumpy",
        [](DOFFunction& self) {
          const auto nc = self.getNumberOfComponents();
          const auto npts = self.getSpaceSize();
          auto* const data = self.getValues().data();
          // a function with a single component is returned as a
          // one-dimensional array
          if (nc == 1) {
            return py::array_t<real>(
                std::vector<py::ssize_t>{npts},
                std::vector<py::ssize_t>{
                    static_cast<py::ssize_t>(sizeof(real))},
                data,
                // without a base object, the values would be copied
                py::cast(&self));
          }
          return py::array_t<real>(
              std::vector<py::ssize_t>{npts, nc},
              std::vector<py::ssize_t>{
                  static_cast<py::ssize_t>(nc * sizeof(real)),
                  static_cast<py::ssize_t>(sizeof(real))},
              data,
              // without a base object, the values would be copied
              py::cast(&self));
        },
        "returns the values of the function as a numpy array whose rows are "
        "the points of the dof space and whose columns are the components of "
        "the function. The array is one-dimensional for a function with a "
        "single component. The returned array shares its memory with the "
        "function.");
  }  // end of declareDOFFunction

}  // end of namespace mfem_mgis::python