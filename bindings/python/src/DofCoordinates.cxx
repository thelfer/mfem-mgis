/*!
 * \file   DofCoordinates.cxx
 * \brief  this file declares the python bindings of the `DofCoordinates` class
 *
 * The coordinates of the degrees of freedom are handled through numpy arrays
 * sharing their memory with the returned object.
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

#include "MFEMMGIS/DofCoordinates.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareDofCoordinates(py::module_& m) {
    py::class_<DofCoordinates> cls{m, "DofCoordinates"};
    cls.doc() =
        "the coordinates of the degrees of freedom of a non linear evolution "
        "problem or of a physical system.\n"
        "\n"
        "Instances of this class are returned by the `getUnknownsCoordinates` "
        "methods of `NonLinearEvolutionProblem` and `PhysicalSystem`. They "
        "own a copy of the coordinates of the degrees of freedom: the finite "
        "element order determines how many degrees of freedom each element "
        "carries.\n"
        "\n"
        "The coordinates are handled through numpy arrays: see `asNumpy`.";
    cls.def(
        "asNumpy",
        [](DofCoordinates& self) {
          const auto dim = self.spatial_dim;
          const auto size = self.coordinates.Size();
          if (dim < 1 || size % dim != 0) {
            throw std::runtime_error(
                "asNumpy: the number of stored values (" +
                std::to_string(size) +
                ") is not a multiple of the spatial dimension (" +
                std::to_string(dim) + ")");
          }
          const auto npts = static_cast<py::ssize_t>(size / dim);
          // the coordinates are stored component-major: the j-th coordinate
          // of the i-th degree of freedom is stored at the position
          // j * npts + i. The index is the first argument of the array and
          // the coordinate the second one
          return py::array_t<real>(
              std::vector<py::ssize_t>{npts, dim},
              std::vector<py::ssize_t>{
                  static_cast<py::ssize_t>(sizeof(real)),
                  npts * static_cast<py::ssize_t>(sizeof(real))},
              self.coordinates.GetData(),
              // without a base object, the values would be copied
              py::cast(&self));
        },
        "returns the coordinates as a numpy array sharing its memory with "
        "the returned object.\n"
        "\n"
        "The array is two-dimensional: its first axis is the index of the "
        "degree of freedom, i.e. the node of the mesh, and its second axis "
        "is the spatial coordinate: `coordinates[i, j]` is the j-th "
        "coordinate of the i-th degree of freedom. The index space is the "
        "same as the one of the unknowns returned by `getUnknowns`, but the "
        "second axis spans the spatial dimensions instead of the components "
        "of the unknowns.\n"
        "\n"
        "The array is a view of the coordinates owned by the returned "
        "object: it remains valid after the problem has been destroyed. "
        "Modifying it does not modify the mesh.");
  }  // end of declareDofCoordinates

}  // end of namespace mfem_mgis::python