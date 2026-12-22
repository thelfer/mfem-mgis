/*!
 * \file   MechanicalPostProcessings.cxx
 * \brief  this file declares the python bindings of the partial quadrature
 * functions: the functions declared in
 * `MFEMMGIS/MechanicalPostProcessings.hxx`, the `getGradient`,
 * `getThermodynamicForce` and `getInternalStateVariable` functions declared in
 * `MFEMMGIS/Material.hxx`, the `PartialQuadratureFunction` class returned by
 * these functions, the `TimeStepStage` enumeration, the `bts` and `ets`
 * constants and the `exportToVTK` function declared in
 * `MFEMMGIS/VTKExport.hxx`
 *
 * The values of a partial quadrature function are handled through numpy
 * arrays. The functions manipulating material states are not duplicated:
 * they belong to the `mgis.behaviour` module.
 * \author Thomas Helfer
 * \date   22/12/2026
 */

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "MFEMMGIS/PythonBindings.hxx"

#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/MechanicalPostProcessings.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/PartialQuadratureSpace.hxx"
#include "MFEMMGIS/VTKExport.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  namespace {
    // wrapper adapting the python-side arguments of exportToVTK: the
    // functions are move-only: they are borrowed by reference, never
    // copied. The names of the exported fields are held by the functions
    // and the name of the output file is given by the FileName parameter.
    bool exportToVTK_wrapper(
        mgis::Context& ctx,
        const std::vector<PartialQuadratureFunction*>& fcts,
        const Parameters& params) {
      auto views = std::vector<ImmutablePartialQuadratureFunctionView>{};
      views.reserve(fcts.size());
      for (const auto* const f : fcts) {
        if (f == nullptr) {
          return ctx.registerErrorMessage(
              "exportToVTK: invalid function (None)");
        }
        views.push_back(*f);
      }
      return mfem_mgis::exportToVTK(ctx, views, params);
    }
  }  // namespace

  /*!
   * \brief bind a function returning a partial quadrature function
   *
   * The returned function refers to the quadrature space of the object from
   * which it is built (a material or a behaviour integrator) and, for the
   * getters, to its values. This object, which is thus kept alive, is the first
   * argument of the overload without context and the second argument of the
   * overload with context.
   * \param[in, out] m: python module
   * \param[in] n: name of the function in python
   * \param[in] f: function to bind
   * \param[in] annotations: annotations passed to pybind11's `def` method
   */
  template <typename... Args, typename... Annotations>
  static void defPartialQuadratureFunction(
      py::module_& m,
      const char* const n,
      std::optional<PartialQuadratureFunction> (*f)(mgis::Context&, Args...),
      Annotations&&... annotations) {
    def(m, n, f, py::keep_alive<0, 1>(), py::keep_alive<0, 2>(),
        std::forward<Annotations>(annotations)...);
  }  // end of defPartialQuadratureFunction

  void declareMechanicalPostProcessings(py::module_& m) {
    py::enum_<TimeStepStage>(m, "TimeStepStage")
        .value("BEGINNING_OF_TIME_STEP", TimeStepStage::BEGINNING_OF_TIME_STEP)
        .value("END_OF_TIME_STEP", TimeStepStage::END_OF_TIME_STEP);

    // bts and ets are aliases for the beginning and the end of the time step
    m.attr("bts") = py::cast(TimeStepStage::BEGINNING_OF_TIME_STEP);
    m.attr("ets") = py::cast(TimeStepStage::END_OF_TIME_STEP);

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
              values.data() + offset,
              // without a base object, the values would be copied
              py::cast(&self));
        },
        "returns the values of the function as a two-dimensional numpy array "
        "whose rows are the integration points and whose columns are the "
        "components of the function. The returned array shares its memory "
        "with the function.");
    // the name of the function is held by the function itself: it is set by
    // the getters of Material.hxx and can be set or read through these methods
    def(pqf, "set_name",
        static_cast<bool (PartialQuadratureFunction::*)(mgis::Context&,
                                                        std::string_view)>(
            &PartialQuadratureFunction::setName),
        py::arg("name"),
        "sets the name of the function.\n"
        "\n"
        "The name shall be a valid identifier, optionally followed by an "
        "index between square brackets. An exception is raised if "
        "the function already has a name or if the given name is not valid.");
    def(pqf, "get_name",
        static_cast<OptionalReference<const std::string> (
            PartialQuadratureFunction::*)(mgis::Context&) const>(
            &PartialQuadratureFunction::getName),
        "returns the name of the function.\n"
        "\n"
        "An exception is raised if the function has no name.");

    // getGradient, getThermodynamicForce and getInternalStateVariable: the
    // versions returning a partial quadrature function are exposed. The view
    // versions, which borrow the values of the material state, are not
    // exposed. The state defaults to the end of the time step.
    defPartialQuadratureFunction(
        m, "getGradient",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, Material&, std::string_view,
            Material::StateSelection)>(&getGradient),
        py::arg("material"), py::arg("name"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "returns a partial quadrature function for the gradient of the "
        "material whose name is `name`.\n"
        "\n"
        "The state considered defaults to the end of the time step. An "
        "exception is raised if the behaviour declares no such gradient.");
    defPartialQuadratureFunction(
        m, "getGradient",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, AbstractBehaviourIntegrator&, std::string_view,
            TimeStepStage)>(&getGradient),
        py::arg("behaviour_integrator"), py::arg("name"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "getThermodynamicForce",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, Material&, std::string_view,
            Material::StateSelection)>(&getThermodynamicForce),
        py::arg("material"), py::arg("name"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "returns a partial quadrature function for the thermodynamic force "
        "of the material whose name is `name`.\n"
        "\n"
        "The state considered defaults to the end of the time step. An "
        "exception is raised if the behaviour declares no such thermodynamic "
        "force.");
    defPartialQuadratureFunction(
        m, "getThermodynamicForce",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, AbstractBehaviourIntegrator&, std::string_view,
            TimeStepStage)>(&getThermodynamicForce),
        py::arg("behaviour_integrator"), py::arg("name"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "getInternalStateVariable",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, Material&, std::string_view,
            Material::StateSelection)>(&getInternalStateVariable),
        py::arg("material"), py::arg("name"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "returns a partial quadrature function for the internal state "
        "variable of the material whose name is `name`.\n"
        "\n"
        "The state considered defaults to the end of the time step. An "
        "exception is raised if the behaviour declares no such internal "
        "state variable.");
    defPartialQuadratureFunction(
        m, "getInternalStateVariable",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, AbstractBehaviourIntegrator&, std::string_view,
            TimeStepStage)>(&getInternalStateVariable),
        py::arg("behaviour_integrator"), py::arg("name"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");

#ifdef MGIS_FUNCTION_SUPPORT
    // the optional versions of the functions are exposed: an exception is
    // raised if the computation fails. The out parameter versions are not
    // exposed, as a partial quadrature function cannot be created from
    // python.
    defPartialQuadratureFunction(
        m, "computeVonMisesEquivalentStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeVonMisesEquivalentStress),
        py::arg("material"), py::arg("state"),
        "computes the von Mises equivalent stress. For finite strain "
        "behaviours, the von Mises equivalent stress of the Cauchy stress is "
        "returned. This function currently does not work in plane stress for "
        "finite strain behaviours.");
    defPartialQuadratureFunction(
        m, "computeVonMisesEquivalentStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeVonMisesEquivalentStress),
        py::arg("behaviour_integrator"), py::arg("state"),
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeEigenStresses",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeEigenStresses),
        py::arg("material"), py::arg("state"),
        "computes the eigenvalues of the stress. For finite strain "
        "behaviours, the eigenvalues of the Cauchy stress are returned. This "
        "function currently does not work in plane stress for finite strain "
        "behaviours.");
    defPartialQuadratureFunction(
        m, "computeEigenStresses",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeEigenStresses),
        py::arg("behaviour_integrator"), py::arg("state"),
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeFirstEigenStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeFirstEigenStress),
        py::arg("material"), py::arg("state"),
        "computes the first (maximum) eigenvalue of the stress. For finite "
        "strain behaviours, the first eigenvalue of the Cauchy stress is "
        "returned. This function currently does not work in plane stress for "
        "finite strain behaviours.");
    defPartialQuadratureFunction(
        m, "computeFirstEigenStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeFirstEigenStress),
        py::arg("behaviour_integrator"), py::arg("state"),
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeStressInGlobalFrame),
        py::arg("material"), py::arg("state"),
        "computes the stress in the global frame. For finite strain "
        "behaviours, the first Piola-Kirchhoff stress is returned. This "
        "function is only valid for orthotropic behaviours.");
    defPartialQuadratureFunction(
        m, "computeStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeStressInGlobalFrame),
        py::arg("behaviour_integrator"), py::arg("state"),
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeCauchyStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeCauchyStressInGlobalFrame),
        py::arg("material"), py::arg("state"),
        "computes the Cauchy stress in the global frame. This function is "
        "only valid for orthotropic finite strain behaviours and currently "
        "does not work in plane stress.");
    defPartialQuadratureFunction(
        m, "computeCauchyStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeCauchyStressInGlobalFrame),
        py::arg("behaviour_integrator"), py::arg("state"),
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeCauchyStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeCauchyStress),
        py::arg("material"), py::arg("state"),
        "computes the Cauchy stress. This function is only valid for finite "
        "strain behaviours and currently does not work in plane stress.");
    defPartialQuadratureFunction(
        m, "computeCauchyStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeCauchyStress),
        py::arg("behaviour_integrator"), py::arg("state"),
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
#endif /* MGIS_FUNCTION_SUPPORT */

    // exports partial quadrature functions to VTK: the names of the exported
    // fields are held by the functions and the export options are passed
    // through the parameters
    def(m, "exportToVTK", &exportToVTK_wrapper, py::arg("functions"),
        py::arg("params"),
        "exports the given partial quadrature functions to VTK.\n"
        "\n"
        "Each field is named after the functions defining it: an exception "
        "is raised if a function has no name. The functions sharing the same "
        "name, which shall be defined on distinct materials, define a unique "
        "field. The "
        "name of the output file is given by the required `FileName` "
        "parameter. The functions are mapped onto the nodes of the mesh using "
        "the strategy given by the `Method` parameter: `AveragingAtNodes` "
        "(default), where the functions are interpolated at the nodes of each "
        "element without solving any linear system, using the same strategy "
        "as `ParaviewExportIntegrationPointResultsAtNodes`, or "
        "`L2Projection`, where the functions are projected on the nodes of "
        "the mesh by a continuous L2 projection. The linear solver used by "
        "the L2 projection is selected by the `LinearSolver` parameter and "
        "driven by the `LinearSolverParameters` parameter. The time and the "
        "index of the exported cycle are given by the `Time` and `Cycle` "
        "parameters. By default, a new collection is written, which refers to "
        "the data of the current call only; set the `Append` parameter to "
        "true to append the exported cycle to the existing collection: the "
        "`Time` and `Cycle` parameters are then required and an exception is "
        "raised if MFEM's condition on the cycles is not satisfied. All the "
        "fields shall be defined on the same materials.");
  }  // end of declareMechanicalPostProcessings

}  // end of namespace mfem_mgis::python