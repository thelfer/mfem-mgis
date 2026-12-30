/*!
 * \file   MechanicalPostProcessings.cxx
 * \brief  this file declares the python bindings of the functions computing
 * partial quadrature functions: the functions declared in
 * `MFEMMGIS/MechanicalPostProcessings.hxx`, the `getGradient`,
 * `getThermodynamicForce` and `getInternalStateVariable` functions declared in
 * `MFEMMGIS/Material.hxx` and the `exportToVTK` function declared in
 * `MFEMMGIS/VTKExport.hxx`
 *
 * The `PartialQuadratureFunction` class returned by these functions is
 * declared in `PartialQuadratureFunction.cxx`, the `TimeStepStage` enumeration
 * and the `bts` and `ets` constants in `TimeStepStage.cxx`. The functions
 * manipulating material states are not duplicated: they belong to the
 * `mgis.behaviour` module.
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <optional>
#include <string_view>
#include <utility>
#include <vector>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "MFEMMGIS/AbstractBehaviourIntegrator.hxx"
#include "MFEMMGIS/DOFFunction.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/MechanicalPostProcessings.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/PythonBindings.hxx"
#include "MFEMMGIS/TimeStepStage.hxx"
#include "MFEMMGIS/VTKExport.hxx"

namespace py = pybind11;

namespace mfem_mgis::python {

  // wrapper adapting the python-side arguments of exportToVTK: the
  // functions are move-only: they are borrowed by reference, never
  // copied. The names of the exported fields are held by the functions
  // and the name of the output directory is given by the OutputDirectory
  // parameter.
  static bool exportToVTK_wrapper(
      mgis::Context& ctx,
      const std::vector<PartialQuadratureFunction*>& fcts,
      const Parameters& params) {
    auto views = std::vector<ImmutablePartialQuadratureFunctionView>{};
    views.reserve(fcts.size());
    for (const auto* const f : fcts) {
      if (f == nullptr) {
        return ctx.registerErrorMessage("exportToVTK: invalid function (None)");
      }
      views.push_back(*f);
    }
    return mfem_mgis::exportToVTK(ctx, views, params);
  }  // end of exportToVTK_wrapper

  // wrapper adapting the python-side arguments of exportToVTK for dof
  // functions: the functions are move-only: they are borrowed by reference
  // and copied into a vector, which is passed to the library. The values of
  // a dof function are the values at the degrees of freedom: for an H1
  // discretization they are the values at the nodes of the mesh, hence no
  // projection is performed. The names of the exported fields are held by
  // the functions and the name of the output directory is given by the
  // OutputDirectory parameter.
  static bool exportToVTK_dof_wrapper(
      mgis::Context& ctx,
      const std::vector<DOFFunction*>& fcts,
      const Parameters& params) {
    auto dofs = std::vector<DOFFunction>{};
    dofs.reserve(fcts.size());
    for (const auto* const f : fcts) {
      if (f == nullptr) {
        return ctx.registerErrorMessage("exportToVTK: invalid function (None)");
      }
      dofs.push_back(*f);
    }
    return mfem_mgis::exportToVTK(ctx, dofs, params);
  }  // end of exportToVTK_dof_wrapper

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
    // python. The returned functions are named after the computed quantity
    // and the state defaults to the end of the time step.
    defPartialQuadratureFunction(
        m, "computeVonMisesEquivalentStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeVonMisesEquivalentStress),
        py::arg("material"), py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "computes the von Mises equivalent stress. For finite strain "
        "behaviours, the von Mises equivalent stress of the Cauchy stress is "
        "returned. This function currently does not work in plane stress for "
        "finite strain behaviours.");
    defPartialQuadratureFunction(
        m, "computeVonMisesEquivalentStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeVonMisesEquivalentStress),
        py::arg("behaviour_integrator"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeEigenStresses",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeEigenStresses),
        py::arg("material"), py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "computes the eigenvalues of the stress. For finite strain "
        "behaviours, the eigenvalues of the Cauchy stress are returned. This "
        "function currently does not work in plane stress for finite strain "
        "behaviours.");
    defPartialQuadratureFunction(
        m, "computeEigenStresses",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeEigenStresses),
        py::arg("behaviour_integrator"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeFirstEigenStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeFirstEigenStress),
        py::arg("material"), py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "computes the first (maximum) eigenvalue of the stress. For finite "
        "strain behaviours, the first eigenvalue of the Cauchy stress is "
        "returned. This function currently does not work in plane stress for "
        "finite strain behaviours.");
    defPartialQuadratureFunction(
        m, "computeFirstEigenStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeFirstEigenStress),
        py::arg("behaviour_integrator"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeStressInGlobalFrame),
        py::arg("material"), py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "computes the stress in the global frame. For finite strain "
        "behaviours, the first Piola-Kirchhoff stress is returned. This "
        "function is only valid for orthotropic behaviours.");
    defPartialQuadratureFunction(
        m, "computeStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeStressInGlobalFrame),
        py::arg("behaviour_integrator"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeCauchyStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeCauchyStressInGlobalFrame),
        py::arg("material"), py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "computes the Cauchy stress in the global frame. This function is "
        "only valid for orthotropic finite strain behaviours and currently "
        "does not work in plane stress.");
    defPartialQuadratureFunction(
        m, "computeCauchyStressInGlobalFrame",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeCauchyStressInGlobalFrame),
        py::arg("behaviour_integrator"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "same as the overload above: the material is resolved from the "
        "behaviour integrator. An exception is raised if the behaviour "
        "integrator is not associated with a material.");
    defPartialQuadratureFunction(
        m, "computeCauchyStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const Material&, TimeStepStage)>(
            &computeCauchyStress),
        py::arg("material"), py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
        "computes the Cauchy stress. This function is only valid for finite "
        "strain behaviours and currently does not work in plane stress.");
    defPartialQuadratureFunction(
        m, "computeCauchyStress",
        static_cast<std::optional<PartialQuadratureFunction> (*)(
            mgis::Context&, const AbstractBehaviourIntegrator&, TimeStepStage)>(
            &computeCauchyStress),
        py::arg("behaviour_integrator"),
        py::arg("state") = TimeStepStage::END_OF_TIME_STEP,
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
        "name of the output directory is given by the required "
        "`OutputDirectory` parameter. The functions are mapped onto the nodes "
        "of the mesh using "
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
    // exports dof functions to VTK: this overload is the dof counterpart of
    // the overload above. The values of a dof function are the values at the
    // degrees of freedom: for an H1 discretization they are the values at the
    // nodes of the mesh, hence no projection is performed and the `Method`,
    // `LinearSolver` and `LinearSolverParameters` parameters have no effect.
    // Functions defined on materials are exported on the whole mesh; functions
    // defined on boundaries are exported on a submesh made of the exported
    // boundaries and require a first-order discretization.
    def(m, "exportToVTK", &exportToVTK_dof_wrapper, py::arg("functions"),
        py::arg("params"),
        "exports the given dof functions to VTK.\n"
        "\n"
        "Each field is named after the functions defining it: an exception "
        "is raised if a function has no name, see `DOFFunction.setName`. The "
        "functions sharing the same name, which shall be defined on distinct "
        "materials, define a unique field. The name of the output directory is "
        "given by the required `OutputDirectory` parameter. The values of a "
        "dof function are the values at the degrees of freedom: for an H1 "
        "discretization they are the values at the nodes of the mesh, hence no "
        "projection is performed and the `Method`, `LinearSolver` and "
        "`LinearSolverParameters` parameters have no effect. The degrees of "
        "freedom which are not covered by the functions are exported as zero. "
        "Functions defined on materials are exported on the whole mesh. "
        "Functions defined on boundaries are exported on a submesh made of "
        "the exported boundaries: since the values of a boundary-anchored dof "
        "function are the values at the boundary true degrees of freedom, "
        "which are the boundary vertices for a first-order discretization, "
        "exporting such functions requires a first-order discretization. "
        "Functions defined on materials and on boundaries cannot be mixed in "
        "a single call. The time and the index of the exported "
        "cycle are given by the `Time` and `Cycle` parameters. By default, a "
        "new collection is written, which refers to the data of the current "
        "call only; set the `Append` parameter to true to append the exported "
        "cycle to the existing collection: the `Time` and `Cycle` parameters "
        "are then required. All the fields shall be defined on the same "
        "materials or boundaries.");
  }  // end of declareMechanicalPostProcessings

}  // end of namespace mfem_mgis::python