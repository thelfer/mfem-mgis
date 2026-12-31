/*!
 * \file   PartialQuadratureFunction.cxx
 * \brief  this file declares the python bindings of the
 * `PartialQuadratureFunction` and `PartialQuadratureSpace` classes
 *
 * The values of a partial quadrature function are handled through numpy
 * arrays.
 * \author Thomas Helfer
 * \date   22/12/2026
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

#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declarePartialQuadratureFunction(py::module_& m) {
    // the partial quadrature space: an opaque type identified by its size,
    // i.e. the number of its integration points. It is returned by the
    // `getPartialQuadratureSpace` method of the materials and passed to the
    // constructor of the partial quadrature functions and to the
    // `getCoordinates` function
    py::class_<PartialQuadratureSpace> space{m, "PartialQuadratureSpace"};
    space.doc() =
        "the space defined on the integration points of a partial "
        "quadrature space.\n"
        "\n"
        "Instances of this class are returned by the "
        "`getPartialQuadratureSpace` method of the materials. They are "
        "passed to the constructor of the partial quadrature functions and "
        "to the `getCoordinates` function.";
    space.def("__len__",
              [](const PartialQuadratureSpace& self) {
                return getSpaceSize(self);
              },
              "returns the number of integration points of the space");

    // the partial quadrature functions are held by shared pointers: the
    // materials may share ownership of the functions built on their
    // quadrature space, e.g. for the rotation matrix of an orthotropic
    // material
    py::class_<PartialQuadratureFunction,
               std::shared_ptr<PartialQuadratureFunction>> pqf{
        m, "PartialQuadratureFunction"};
    pqf.doc() =
        "a function defined on the integration points of a partial "
        "quadrature space.\n"
        "\n"
        "Instances of this class are returned by the functions declared in "
        "`MFEMMGIS/MechanicalPostProcessings.hxx` or built on a partial "
        "quadrature space returned by the `getPartialQuadratureSpace` method "
        "of a material. The values of the function are handled through numpy "
        "arrays.";
    pqf.def(py::init<const PartialQuadratureSpace&, size_type>(),
            py::arg("space"), py::arg("n_components") = 1,
            "constructor\n"
            "\n"
            "The function is built on the given partial quadrature space and "
            "stores `n_components` values per integration point. The values "
            "are uninitialized: they shall be set through the array returned "
            "by the `asNumpy` method, which shares its memory with the "
            "function.");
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

    // the coordinates of the integration points of a partial quadrature
    // space: the result is not monadic, so the context is created internally
    // and the function is bound as a simple lambda
    m.def("getCoordinates",
          [](const PartialQuadratureSpace& s) {
            mgis::Context ctx;
            return mfem_mgis::getCoordinates(ctx, s);
          },
          py::arg("space"),
          // the returned function refers to the quadrature space
          py::keep_alive<0, 1>(),
          "returns the coordinates of the integration points of a partial "
          "quadrature space as a partial quadrature function.\n"
          "\n"
          "The number of components of the returned function is the space "
          "dimension of the mesh: the k-th component of the values at an "
          "integration point is the k-th physical coordinate of this point. "
          "Parallel computations are not supported.");
  }  // end of declarePartialQuadratureFunction

}  // end of namespace mfem_mgis::python