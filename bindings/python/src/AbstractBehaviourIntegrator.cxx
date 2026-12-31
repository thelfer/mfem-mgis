/*!
 * \file   AbstractBehaviourIntegrator.cxx
 * \brief  this file declares the python bindings of the
 * `AbstractBehaviourIntegrator` class
 *
 * Only the `hasMaterial` and `getMaterial` methods are exposed. The
 * `Material` class, which is the return type of the `getMaterial` method,
 * is exposed as an opaque type.
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <array>
#include <algorithm>
#include <memory>
#include <stdexcept>

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/PythonBindings.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareAbstractBehaviourIntegrator(py::module_& m) {
    // the material returned by the getMaterial method: the states of the
    // material are exposed as MGIS `MaterialStateManager` objects, so that
    // the functions of the `mgis.behaviour` module, such as
    // `setExternalStateVariable` or `setMaterialProperty`, can be used to set
    // the external state variables and the material properties. Nothing is
    // duplicated here: the state types and the functions manipulating them
    // are already exposed by the `mgis` module.
    py::class_<Material> material{m, "Material"};
    material.doc() =
        "a simple structure describing a material and the "
        "associated data.\n"
        "\n"
        "The attributes `s0` and `s1` give access to the states of the "
        "material at the beginning and at the end of the time step. They are "
        "`mgis.behaviour.MaterialStateManager` objects, which can be passed "
        "to the functions of the `mgis.behaviour` module, e.g. "
        "`setExternalStateVariable` or `setMaterialProperty`.";
    material
        .def_property_readonly(
            "s0",
            [](Material& self) -> mgis::behaviour::MaterialStateManager& {
              return self.s0;
            },
            py::return_value_policy::reference_internal,
            "state of the material at the beginning of the time step")
        .def_property_readonly(
            "s1",
            [](Material& self) -> mgis::behaviour::MaterialStateManager& {
              return self.s1;
            },
            py::return_value_policy::reference_internal,
            "state of the material at the end of the time step")
        .def(
            "getPartialQuadratureSpace",
            [](Material& self) -> const PartialQuadratureSpace& {
              return self.getPartialQuadratureSpace();
            },
            py::return_value_policy::reference_internal,
            "returns the partial quadrature space on which the behaviour "
            "integrators of the material are defined.\n"
            "\n"
            "The returned space is kept alive by the material. It is passed "
            "to the constructor of the partial quadrature functions and to "
            "the `getCoordinates` function.");
    material
        .def(
            "setRotationMatrix",
            [](Material& self,
               const py::array_t<real, py::array::c_style |
                                           py::array::forcecast>& values) {
              if ((values.ndim() != 2) || (values.shape(0) != 3) ||
                  (values.shape(1) != 3)) {
                throw std::invalid_argument(
                    "setRotationMatrix: a matrix of shape (3, 3) is expected");
              }
              auto r = std::array<real, 9u>{};
              std::copy(values.data(), values.data() + 9, r.begin());
              if (mgis::behaviour::getSpaceDimension(self.b.hypothesis) == 2u) {
                self.setRotationMatrix(RotationMatrix2D{r});
              } else {
                self.setRotationMatrix(RotationMatrix3D{r});
              }
            },
            py::arg("matrix"),
            "sets the rotation matrix of an orthotropic material.\n"
            "\n"
            "The columns of the matrix, of shape (3, 3), are the directions of "
            "orthotropy of the material in the global frame. The matrix is the "
            "same at each integration point. It must be set before the first "
            "resolution.");
    // the rotation matrix of a 2D material can also be defined by the first
    // material axis, given as a field over the quadrature space of the
    // material: the second material axis is then the orthogonal of the first
    // one. The material shares ownership of the field with the caller, so
    // the field can be filled after being passed to this method
    material.def(
        "setRotationMatrix",
        [](Material& self,
           const std::shared_ptr<PartialQuadratureFunction>& field) {
          if (mgis::behaviour::getSpaceDimension(self.b.hypothesis) != 2u) {
            throw std::invalid_argument(
                "setRotationMatrix: a partial quadrature function field is "
                "only supported for two-dimensional hypotheses");
          }
          if (field->getNumberOfComponents() != 2) {
            throw std::invalid_argument(
                "setRotationMatrix: the field must have two components: the "
                "coordinates of the first material axis");
          }
          self.setRotationMatrix(RotationMatrix2D{field});
        },
        py::arg("field"),
        "sets the rotation matrix of a 2D orthotropic material from the "
        "first material axis.\n"
        "\n"
        "The argument is a partial quadrature function built on the "
        "quadrature space of the material, with two components: the values "
        "at an integration point are the coordinates of the first material "
        "axis in the local frame. The second material axis is the orthogonal "
        "of the first one. The material shares ownership of the field with "
        "the caller: the field can be filled after being passed to this "
        "method. It must be set before the first resolution.");
    // in three dimensions, the rotation matrix of an orthotropic material can
    // also be defined by its two first material axes, each of them given
    // either as a fixed direction (numpy array of shape (3,)) or as a field
    // over the quadrature space of the material (partial quadrature function
    // with three components): the third material axis is their vector cross
    // product. This supports position-dependent material axes, e.g. axes
    // aligned with the cylindrical directions in a tridimensional cylinder
    material.def(
        "setRotationMatrix",
        [](Material& self, py::object axis1, py::object axis2) {
          if (mgis::behaviour::getSpaceDimension(self.b.hypothesis) != 3u) {
            throw std::invalid_argument(
                "setRotationMatrix: two material axes are only supported for "
                "three-dimensional hypotheses");
          }
          auto to_axis = [](py::handle o) -> MaterialAxis3D {
            if (py::isinstance<py::array_t<real>>(o)) {
              auto arr = o.cast<py::array_t<real,
                                            py::array::c_style |
                                                py::array::forcecast>>();
              if ((arr.ndim() != 1) || (arr.shape(0) != 3)) {
                throw std::invalid_argument(
                    "setRotationMatrix: a material axis given as an array "
                    "must have shape (3,)");
              }
              std::array<real, 3u> a = {static_cast<real>(arr.data()[0]),
                                        static_cast<real>(arr.data()[1]),
                                        static_cast<real>(arr.data()[2])};
              return a;
            }
            if (py::isinstance<PartialQuadratureFunction>(o)) {
              auto f = o.cast<std::shared_ptr<PartialQuadratureFunction>>();
              if (f->getNumberOfComponents() != 3) {
                throw std::invalid_argument(
                    "setRotationMatrix: a material axis given as a field "
                    "must have three components");
              }
              return f;
            }
            throw std::invalid_argument(
                "setRotationMatrix: a material axis must be an array of "
                "shape (3,) or a partial quadrature function with three "
                "components");
          };
          std::array<MaterialAxis3D, 2u> axes = {to_axis(axis1),
                                                 to_axis(axis2)};
          self.setRotationMatrix(RotationMatrix3D{axes});
        },
        py::arg("axis1"), py::arg("axis2"),
        "sets the rotation matrix of a 3D orthotropic material from its two "
        "first material axes.\n"
        "\n"
        "Each argument is either a numpy array of shape (3,), a fixed "
        "direction, or a partial quadrature function built on the "
        "quadrature space of the material with three components, a field. "
        "The values of a field at an integration point are the coordinates "
        "of the material axis in the global frame at that integration point. "
        "The third material axis is the vector cross product of the two "
        "given axes. The material shares ownership of the fields with the "
        "caller: the fields can be filled after being passed to this method. "
        "It must be set before the first resolution.");

    py::class_<AbstractBehaviourIntegrator> cls{m,
                                                "AbstractBehaviourIntegrator"};
    cls.doc() =
        "abstract class for all behaviour integrators.\n"
        "\n"
        "Only the `hasMaterial` and `getMaterial` methods are "
        "exposed.";
    cls.def("hasMaterial", &AbstractBehaviourIntegrator::hasMaterial,
            "returns true if the call to getMaterial is valid, i.e. if the "
            "behaviour integrator is associated with a material. This has "
            "been introduced to be able to build behaviour integrators not "
            "built on MGIS and MFront.");
    // two overloads are exposed: one without context and one with context.
    // In both cases an exception is raised if the behaviour integrator is
    // not associated with a material.
    def(cls, "getMaterial",
        static_cast<OptionalReference<Material> (
            AbstractBehaviourIntegrator::*)(mgis::Context&)>(
            &AbstractBehaviourIntegrator::getMaterial),
        "returns the underlying material.\n"
        "\n"
        "An exception is raised if the behaviour integrator is not "
        "associated with a material, which can be checked with the "
        "hasMaterial method.");
  }  // end of declareAbstractBehaviourIntegrator

}  // end of namespace mfem_mgis::python