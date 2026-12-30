/*!
 * \file   UnknownsFunction.cxx
 * \brief  this file declares the python bindings of the `UnknownsFunction` class
 *
 * The unknowns of a non linear evolution problem are handled through numpy
 * arrays sharing their memory with the problem.
 * \author Thomas Helfer
 * \date   29/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <stdexcept>
#include <string>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "MFEMMGIS/PythonBindings.hxx"
#include "MFEMMGIS/UnknownsFunction.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareUnknownsFunction(py::module_& m) {
    py::class_<UnknownsFunction> cls{m, "UnknownsFunction"};
    cls.doc() =
        "a view of the unknowns of a non linear evolution problem.\n"
        "\n"
        "Instances of this class are returned by the `getUnknowns` method of "
        "`NonLinearEvolutionProblem`. They wrap the `mfem::Vector` holding the "
        "unknowns, which is not exposed to python: the values of the unknowns "
        "are handled through numpy arrays.";
    cls.def(
        "asNumpy",
        [](UnknownsFunction& self) {
          const auto nc = self.n_components;
          const auto size = self.unknowns->Size();
          if (size % nc != 0) {
            throw std::runtime_error(
                "asNumpy: the number of unknowns (" + std::to_string(size) +
                ") is not a multiple of the number of components (" +
                std::to_string(nc) + ")");
          }
          const auto npts = static_cast<py::ssize_t>(size / nc);
          auto* const data = self.unknowns->GetData();
          // a field with a single component is returned as a one-dimensional
          // array
          if (nc == 1) {
            return py::array_t<real>(
                std::vector<py::ssize_t>{npts},
                std::vector<py::ssize_t>{
                    static_cast<py::ssize_t>(sizeof(real))},
                data,
                // without a base object, the values would be copied
                py::cast(&self));
          }
          // the degrees of freedom are ordered by nodes when the ordering of
          // the finite element space is `byNODES`: the values of the first
          // component come first, then the values of the second component,
          // etc.; otherwise they are ordered by component: all the components
          // of the first node come first, then all the components of the
          // second node, etc. In both cases the index is the first argument
          // of the array and the component the second one
          const auto by_nodes = self.ordering == mfem::Ordering::byNODES;
          const auto s0 = by_nodes
                              ? static_cast<py::ssize_t>(sizeof(real))
                              : static_cast<py::ssize_t>(nc * sizeof(real));
          const auto s1 = by_nodes
                              ? static_cast<py::ssize_t>(npts * sizeof(real))
                              : static_cast<py::ssize_t>(sizeof(real));
          return py::array_t<real>(
              std::vector<py::ssize_t>{npts, nc},
              std::vector<py::ssize_t>{s0, s1}, data,
              // without a base object, the values would be copied
              py::cast(&self));
        },
        "returns the unknowns as a numpy array sharing its memory with the "
        "problem.\n"
        "\n"
        "The array is one-dimensional for a field with a single component and "
        "two-dimensional otherwise: its first axis is the index of the "
        "unknown, i.e. the node of the mesh, and its second axis is the "
        "component. The ordering of the degrees of freedom (`byNODES` or "
        "`byVDIM`) is taken into account by the strides of the array, so that "
        "the index is always the first argument and the component the second "
        "one. Modifying the array modifies the unknowns of the problem.");
  }  // end of declareUnknownsFunction

}  // end of namespace mfem_mgis::python