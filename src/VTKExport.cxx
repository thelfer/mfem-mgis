/*!
 * \file   src/VTKExport.cxx
 * \brief  This file implements the `exportToVTK` function
 * \author Thomas Helfer
 * \date   22/12/2026
 */

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <optional>
#include <regex>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>
#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/VTKExport.hxx"

namespace mfem_mgis {

  // names of the supported parameters
  static constexpr std::string_view filename_parameter_name = "FileName";
  static constexpr std::string_view method_parameter_name = "Method";
  static constexpr std::string_view linear_solver_parameter_name =
      "LinearSolver";
  static constexpr std::string_view linear_solver_parameters_parameter_name =
      "LinearSolverParameters";
  static constexpr std::string_view time_parameter_name = "Time";
  static constexpr std::string_view cycle_parameter_name = "Cycle";
  static constexpr std::string_view append_parameter_name = "Append";

  // supported export strategies
  static constexpr std::string_view l2_projection_method_name = "L2Projection";
  static constexpr std::string_view averaging_at_nodes_method_name =
      "AveragingAtNodes";

  // default values
  static constexpr std::string_view default_linear_solver_name = "CGSolver";

  /*!
   * \brief field to be exported, made of all the functions sharing the same
   * name, which are defined on distinct materials (or boundaries)
   */
  struct ExportedField {
    //! \brief name of the field
    std::string name;
    //! \brief functions defining the field
    std::vector<ImmutablePartialQuadratureFunctionView> functions;
    //! \brief names of the materials (or boundaries) on which the field is
    //! defined
    std::set<std::string> locations;
  };

  /*!
   * \brief gather the given functions by name
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions to be exported
   * \return the fields to be exported, in the order in which their names appear
   * \note a data collection holds a unique mesh: all the fields shall be
   * defined on the same materials (or boundaries).
   */
  [[nodiscard]] static std::optional<std::vector<ExportedField>>
  getExportedFields(Context& ctx,
                    const std::vector<ImmutablePartialQuadratureFunctionView>&
                        fcts) noexcept {
    auto fields = std::vector<ExportedField>{};
    for (const auto& f : fcts) {
      const auto oname = f.getName(ctx);
      if (isInvalid(oname)) {
        return {};
      }
      auto p = std::find_if(
          fields.begin(), fields.end(),
          [&oname](const ExportedField& e) { return e.name == *oname; });
      if (p == fields.end()) {
        p = fields.insert(
            fields.end(),
            ExportedField{.name = *oname, .functions = {}, .locations = {}});
      }
      const auto location = f.getPartialQuadratureSpace().getLocationName();
      if (!p->locations.insert(location).second) {
        return ctx.registerErrorMessage(
            "exportToVTK: several functions named '" + p->name +
            "' are defined on " + location);
      }
      p->functions.push_back(f);
    }
    for (const auto& f : fields) {
      if (f.locations != fields.front().locations) {
        return ctx.registerErrorMessage(
            "exportToVTK: the fields '" + fields.front().name + "' and '" +
            f.name + "' are not defined on the same materials or boundaries");
      }
    }
    return fields;
  }  // end of getExportedFields

  /*!
   * \brief check that the given cycle can be appended to an existing collection
   * \param[in, out] ctx: execution context
   * \param[in] filename: name of the output file
   * \param[in] t: time of the exported cycle
   * \param[in] cycle: index of the exported cycle
   * \return true on success
   * \note MFEM verifies, when appending to an existing collection, that the
   * cycles of the existing data are smaller than the cycle to be saved. This
   * verification aborts the process, so it is performed here beforehand.
   */
  [[nodiscard]] static bool checkAppendedCycle(Context& ctx,
                                               const std::string& filename,
                                               const real t,
                                               const size_type cycle) {
    const auto collection_path = std::filesystem::path{filename};
    const auto pvd_path =
        collection_path / (collection_path.filename().string() + ".pvd");
    std::ifstream pvd_in{pvd_path};
    const std::regex entry_regex(
        "timestep=\"([^[:space:]]+)\".*file=\"Cycle(\\d+)");
    std::smatch match;
    std::string line;
    while (std::getline(pvd_in, line)) {
      if (!std::regex_search(line, match, entry_regex)) {
        continue;
      }
      if (std::stod(match[1]) >= t) {
        break;
      }
      const auto cvalue = std::stoi(match[2]);
      if (cvalue >= static_cast<int>(cycle)) {
        return ctx.registerErrorMessage(
            "exportToVTK: the cycle " + std::to_string(cycle) +
            " is too small for append mode: the existing data at cycle " +
            std::to_string(cvalue) + " would be overwritten");
      }
    }
    return true;
  }  // end of checkAppendedCycle

  template <bool parallel>
  [[nodiscard]] static bool exportToVTK_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::string& filename,
      std::string_view method,
      std::string_view solver_name,
      const Parameters& solver_params,
      const real t,
      const size_type cycle,
      const bool append) {
    const auto use_l2_projection = method == l2_projection_method_name;
    if ((!use_l2_projection) && (method != averaging_at_nodes_method_name)) {
      return ctx.registerErrorMessage(
          "exportToVTK: unsupported export method '" + std::string{method} +
          "'");
    }
    const auto ofields = getExportedFields(ctx, fcts);
    if (isInvalid(ofields)) {
      return false;
    }
    auto fed =
        fcts.at(0).getPartialQuadratureSpace().getFiniteElementDiscretization();
    if (append) {
      // the collection is described by a file which is only written by the main
      // process
      const auto success = (!isMPIMainProcess(fed)) ||
                           checkAppendedCycle(ctx, filename, t, cycle);
      if (!isTrueOnAllProcesses(fed, success)) {
        return success ? ctx.registerErrorMessage(
                             "exportToVTK: the main process can not append the "
                             "given cycle to the existing collection")
                       : false;
      }
    }
    mfem::ParaViewDataCollection exporter{filename};
    exporter.SetDataFormat(mfem::VTKFormat::BINARY);
    /* the fields are registered by pointer in the data collection: they are
     * kept alive until the end of the function */
    auto results = std::vector<L2ProjectionResult<parallel>>{};
    results.reserve(ofields->size());
    for (const auto& field : *ofields) {
      /* allocate a grid function defined on the whole mesh or on a submesh if
       * the field is not defined on all the materials */
      auto oresult = createL2ProjectionResult<parallel>(ctx, field.functions);
      if (isInvalid(oresult)) {
        return false;
      }
      auto& r = results.emplace_back(std::move(*oresult));
      if (use_l2_projection) {
        auto solver = LinearSolverFactory<parallel>::getFactory().generate(
            ctx, solver_name, getFiniteElementSpace(*(r.result)),
            solver_params);
        if (isInvalid(solver)) {
          return false;
        }
        if (!updateL2Projection<parallel>(ctx, r, solver, field.functions)) {
          return false;
        }
      } else if (!updateGridFunction<parallel>(ctx, *(r.result),
                                               field.functions)) {
        return false;
      }
      if (results.size() == 1u) {
        exporter.SetMesh(r.submesh ? r.submesh.get()
                                   : &fed.template getMesh<parallel>());
      }
      exporter.RegisterField(field.name, r.result.get());
    }
    exporter.SetCycle(cycle);
    exporter.SetTime(t);
    exporter.UseRestartMode(append);
    exporter.Save();
    if (!isTrueOnAllProcesses(
            fed, exporter.Error() == mfem::DataCollection::No_Error)) {
      return ctx.registerErrorMessage(
          "exportToVTK: unable to write the output directory '" + filename +
          "'");
    }
    return true;
  }  // end of exportToVTK_impl

  bool exportToVTK(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Parameters& params) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("exportToVTK: no function to export");
    }
    const auto validator =
        ParametersValidator{}
            .add<std::string>(std::string{filename_parameter_name},
                              "name of the output file, without extension",
                              {.required = true})
            .add<std::string>(std::string{method_parameter_name},
                              "export strategy")
            .add<std::string>(std::string{linear_solver_parameter_name},
                              "linear solver used by the L2 projection")
            .add<Parameters>(
                std::string{linear_solver_parameters_parameter_name},
                "parameters of the linear solver")
            .add<real>(std::string{time_parameter_name},
                       "time associated with the exported cycle")
            .add<size_type>(std::string{cycle_parameter_name},
                            "index of the exported cycle")
            .add<bool>(std::string{append_parameter_name},
                       "append the exported cycle to the existing collection");
    if (!validator.validate(ctx, params)) {
      return false;
    }
    const auto ofilename =
        get<std::string>(ctx, params, filename_parameter_name);
    if (isInvalid(ofilename)) {
      return false;  // the error has been registered
    }
    const auto omethod =
        get_if<std::string>(ctx, params, method_parameter_name,
                            std::string{averaging_at_nodes_method_name});
    const auto osolver_name =
        get_if<std::string>(ctx, params, linear_solver_parameter_name,
                            std::string{default_linear_solver_name});
    // default parameters of the linear solver used by the L2 projection:
    // MFEM's solvers do not converge when their tolerances are left to the
    // MFEM defaults, which are zero
    const auto osolver_params =
        get_if<Parameters>(ctx, params, linear_solver_parameters_parameter_name,
                           Parameters{{"RelativeTolerance", 1e-12},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 1000}});
    const auto ot = get_if<real>(ctx, params, time_parameter_name, real{});
    const auto ocycle =
        get_if<size_type>(ctx, params, cycle_parameter_name, size_type{0});
    const auto oappend =
        get_if<bool>(ctx, params, append_parameter_name, false);
    if (isInvalid(omethod) || isInvalid(osolver_name) ||
        isInvalid(osolver_params) || isInvalid(ot) || isInvalid(ocycle) ||
        isInvalid(oappend)) {
      return false;  // the error has been registered
    }
    if (*oappend && !(params.contains(time_parameter_name) &&
                      params.contains(cycle_parameter_name))) {
      return ctx.registerErrorMessage(
          "exportToVTK: the parameters 'Time' and 'Cycle' are required to "
          "append a cycle to an existing collection");
    }
    try {
      const auto& fed = fcts.at(0)
                            .getPartialQuadratureSpace()
                            .getFiniteElementDiscretization();
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return exportToVTK_impl<true>(ctx, fcts, *ofilename, *omethod,
                                      *osolver_name, *osolver_params, *ot,
                                      *ocycle, *oappend);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return exportToVTK_impl<false>(ctx, fcts, *ofilename, *omethod,
                                     *osolver_name, *osolver_params, *ot,
                                     *ocycle, *oappend);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of exportToVTK

}  // end of namespace mfem_mgis
