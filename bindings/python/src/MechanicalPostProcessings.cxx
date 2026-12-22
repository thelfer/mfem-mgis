/*!
 * \file   MechanicalPostProcessings.cxx
 * \brief  this file declares the python bindings of the functions declared in
 * `MFEMMGIS/MechanicalPostProcessings.hxx`, of the `PartialQuadratureFunction`
 * class returned by these functions and of the `TimeStepStage` enumeration
 *
 * The values of a partial quadrature function are handled through numpy
 * arrays. The functions manipulating material states are not duplicated:
 * they belong to the `mgis.behaviour` module.
 * \author Thomas Helfer
 * \date   22/12/2026
 */

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <optional>
#include <vector>

#include "MFEMMGIS/PythonBindings.hxx"

#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/MechanicalPostProcessings.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  void declareMechanicalPostProcessings(py::module_& m) {
    py::enum_<TimeStepStage>(m, "TimeStepStage")
        .value("BEGINNING_OF_TIME_STEP", TimeStepStage::BEGINNING_OF_TIME_STEP)
        .value("END_OF_TIME_STEP", TimeStepStage::END_OF_TIME_STEP);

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
        "get_values",
        [](PartialQuadratureFunction& self) {
          const auto nc = self.getNumberOfComponents();
          const auto stride = self.getDataStride();
          const auto offset = self.getDataOffset();
          const auto npts = getSpaceSize(self.getPartialQuadratureSpace());
          const auto values = self.getValues();
          return py::array_t<real>(
              std::vector<py::ssize_t>{npts, nc},
              std::vector<py::ssize_t>{
                  static_cast<py::ssize_t>(stride) *
                      static_cast<py::ssize_t>(sizeof(real)),
                  static_cast<py::ssize_t>(sizeof(real))},
              values.data() + offset);
        },
        py::keep_alive<0, 1>(),
        "returns the values of the function as a two-dimensional numpy array "
        "whose rows are the integration points and whose columns are the "
        "components of the function. The returned array shares its memory "
        "with the function.");

#ifdef MGIS_FUNCTION_SUPPORT
    // the optional versions of the functions are exposed: an exception is
    // raised if the computation fails. The out parameter versions are not
    // exposed, as a partial quadrature function cannot be created from
    // python.
    def(m, "computeVonMisesEquivalentStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeVonMisesEquivalentStress),
        py::arg("material"), py::arg("state"),
        "computes the von Mises equivalent stress. For finite strain "
        "behaviours, the von Mises equivalent stress of the Cauchy stress is "
        "returned. This function currently does not work in plane stress for "
        "finite strain behaviours.");
    def(m, "computeEigenStresses",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeEigenStresses),
        py::arg("material"), py::arg("state"),
        "computes the eigenvalues of the stress. For finite strain "
        "behaviours, the eigenvalues of the Cauchy stress are returned. This "
        "function currently does not work in plane stress for finite strain "
        "behaviours.");
    def(m, "computeFirstEigenStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeFirstEigenStress),
        py::arg("material"), py::arg("state"),
        "computes the first (maximum) eigenvalue of the stress. For finite "
        "strain behaviours, the first eigenvalue of the Cauchy stress is "
        "returned. This function currently does not work in plane stress for "
        "finite strain behaviours.");
    def(m, "computeStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeStressInGlobalFrame),
        py::arg("material"), py::arg("state"),
        "computes the stress in the global frame. For finite strain "
        "behaviours, the first Piola-Kirchhoff stress is returned. This "
        "function is only valid for orthotropic behaviours.");
    def(m, "computeCauchyStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeCauchyStressInGlobalFrame),
        py::arg("material"), py::arg("state"),
        "computes the Cauchy stress in the global frame. This function is "
        "only valid for orthotropic finite strain behaviours and currently "
        "does not work in plane stress.");
    def(m, "computeCauchyStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeCauchyStress),
        py::arg("material"), py::arg("state"),
        "computes the Cauchy stress. This function is only valid for finite "
        "strain behaviours and currently does not work in plane stress.");
#endif /* MGIS_FUNCTION_SUPPORT */
  }  // end of declareMechanicalPostProcessings

}  // end of namespace mfem_mgis::python