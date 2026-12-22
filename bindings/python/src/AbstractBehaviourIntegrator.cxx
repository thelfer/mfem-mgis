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
 */

#include <pybind11/pybind11.h>

#include "MFEMMGIS/PythonBindings.hxx"

#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/Material.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareAbstractBehaviourIntegrator(py::module_& m) {
    // the material returned by the getMaterial method must be exposed, even
    // if no method is bound to it
    py::class_<Material> material{m, "Material"};
    material.doc() =
        "a simple structure describing a material and the "
        "associated data";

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