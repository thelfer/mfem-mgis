/*!
 * \file   Material.cxx
 * \brief  this file declares the python bindings of the material related
 * classes and functions of the MFEM/MGIS and MGIS libraries
 *
 * The `Material` class and the `mgis::behaviour::MaterialStateManager` class
 * are exposed so that material properties and external state variables can be
 * set from python, once a behaviour integrator has been added to a problem
 * with the `addBehaviourIntegrator` method. The
 * `mgis::behaviour::setMaterialProperty` and
 * `mgis::behaviour::setExternalStateVariable` functions are exposed through
 * the usual machinery: two overloads are available, one without context and
 * one with context.
 * \author Thomas Helfer
 * \date   25/12/2026
 */

#include "MFEMMGIS/PythonBindings.hxx"

#include <functional>
#include <string_view>
#include <utility>

#include <pybind11/pybind11.h>

#include "MGIS/Behaviour/MaterialStateManager.hxx"
#include "MFEMMGIS/Material.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareMaterial(py::module_& m) {
    // the material state manager is exposed as an opaque class: its only role
    // is to be passed to the setMaterialProperty and setExternalStateVariable
    // functions
    py::class_<mgis::behaviour::MaterialStateManager> msm{
        m, "MaterialStateManager"};
    msm.doc() =
        "class managing the state of a material, as exposed by the MGIS "
        "library.\n"
        "\n"
        "This class is opaque: it is only used to set material properties and "
        "external state variables through the `setMaterialProperty` and "
        "`setExternalStateVariable` functions. Instances are obtained through "
        "the `s0` and `s1` members of a `Material` object.";

    py::class_<mfem_mgis::Material> material{m, "Material"};
    material.doc() =
        "class describing a material and the data associated with the "
        "behaviour integrators assigned to it.\n"
        "\n"
        "Instances are obtained through the `getMaterial` method of a "
        "`NonLinearEvolutionProblem`. The `s0` and `s1` members give access to "
        "the state of the material at the beginning and at the end of the "
        "time step.";
    material.def_property_readonly(
        "s0",
        [](mfem_mgis::Material& self
        ) -> mgis::behaviour::MaterialStateManager& { return self.s0; },
        py::return_value_policy::reference_internal,
        "state of the material at the beginning of the time step");
    material.def_property_readonly(
        "s1",
        [](mfem_mgis::Material& self
        ) -> mgis::behaviour::MaterialStateManager& { return self.s1; },
        py::return_value_policy::reference_internal,
        "state of the material at the end of the time step");

    // mgis::behaviour::setMaterialProperty has several overloads: only the
    // one taking a context and a scalar value is exposed, the update policy
    // being left to its default value
    def(m, "setMaterialProperty",
        std::function<bool(mgis::Context&,
                           mgis::behaviour::MaterialStateManager&,
                           std::string_view, real)>{
            [](mgis::Context& ctx,
               mgis::behaviour::MaterialStateManager& msm,
               std::string_view n, real v) {
              return mgis::behaviour::setMaterialProperty(ctx, msm, n, v);
            }},
        py::arg("msm"), py::arg("name"), py::arg("value"),
        "sets the given material property to the given value");

    // same remark for mgis::behaviour::setExternalStateVariable
    def(m, "setExternalStateVariable",
        std::function<bool(mgis::Context&,
                           mgis::behaviour::MaterialStateManager&,
                           std::string_view, real)>{
            [](mgis::Context& ctx,
               mgis::behaviour::MaterialStateManager& msm,
               std::string_view n, real v) {
              return mgis::behaviour::setExternalStateVariable(ctx, msm, n, v);
            }},
        py::arg("msm"), py::arg("name"), py::arg("value"),
        "sets the given external state variable to the given value");

  }  // end of declareMaterial

}  // end of namespace mfem_mgis::python