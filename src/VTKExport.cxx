/*!
 * \file   src/VTKExport.cxx
 * \brief  This file implements the `exportToVTK` function
 * \author Thomas Helfer
 * \date   22/12/2026
 */

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <regex>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>
#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/VTKExport.hxx"

namespace mfem_mgis {

  namespace {
    // names of the supported parameters
    constexpr std::string_view filename_parameter_name = "FileName";
    constexpr std::string_view method_parameter_name = "Method";
    constexpr std::string_view linear_solver_parameter_name = "LinearSolver";
    constexpr std::string_view linear_solver_parameters_parameter_name =
        "LinearSolverParameters";
    constexpr std::string_view time_parameter_name = "Time";
    constexpr std::string_view cycle_parameter_name = "Cycle";
    constexpr std::string_view append_parameter_name = "Append";

    // supported export strategies
    constexpr std::string_view l2_projection_method_name = "L2Projection";
    constexpr std::string_view averaging_at_nodes_method_name =
        "AveragingAtNodes";

    // default values
    constexpr std::string_view default_linear_solver_name = "CGSolver";

    template <bool parallel>
    [[nodiscard]] bool exportToVTK_impl(
        Context& ctx,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        std::string_view filename,
        std::string_view method,
        std::string_view solver_name,
        const Parameters& solver_params,
        const real t,
        const size_type cycle,
        const bool append) {
      /* the names of the exported fields are held by the functions: the
       * export fails if a function has no name */
      std::vector<std::string> names;
      names.reserve(fcts.size());
      for (const auto& f : fcts) {
        const auto oname = f.getName(ctx);
        if (isInvalid(oname)) {
          return false;  // the error has been registered by getName
        }
        names.push_back(*oname);
      }
      auto fed = fcts.at(0)
                     .getPartialQuadratureSpace()
                     .getFiniteElementDiscretization();
      mfem::ParaViewDataCollection exporter{std::string{filename}};
      exporter.SetDataFormat(mfem::VTKFormat::BINARY);
      /* the functions mapped onto the nodes of the mesh are kept alive until
       * the end of the function: the fields are registered by pointer in the
       * data collection */
      std::vector<L2ProjectionResult<parallel>> projections;
      std::vector<std::unique_ptr<GridFunction<parallel>>> grid_functions;
      if (method == l2_projection_method_name) {
        projections.reserve(fcts.size());
        auto& lsf = LinearSolverFactory<parallel>::getFactory();
        for (std::size_t i = 0; i != fcts.size(); ++i) {
          const std::vector<ImmutablePartialQuadratureFunctionView> f{fcts[i]};
          auto projection = createL2ProjectionResult<parallel>(ctx, f);
          if (isInvalid(projection)) {
            return false;  // the error has been registered
          }
          auto solver = lsf.generate(ctx, solver_name,
                                     getFiniteElementSpace(*projection->result),
                                     solver_params);
          if (isInvalid(solver)) {
            return false;  // the error has been registered by the factory
          }
          if (!updateL2Projection<parallel>(ctx, *projection, solver, f)) {
            return false;  // the error has been registered
          }
          if (projections.empty()) {
            exporter.SetMesh(projection->submesh ? projection->submesh.get()
                                                 : &fed.getMesh<parallel>());
          }
          exporter.RegisterField(names[i].c_str(), projection->result.get());
          projections.push_back(std::move(*projection));
        }
      } else if (method == averaging_at_nodes_method_name) {
        grid_functions.reserve(fcts.size());
        for (std::size_t i = 0; i != fcts.size(); ++i) {
          const std::vector<ImmutablePartialQuadratureFunctionView> f{fcts[i]};
          auto grid_function = makeGridFunction<parallel>(ctx, f);
          if (isInvalid(grid_function)) {
            return false;  // the error has been registered
          }
          if (!updateGridFunction<parallel>(ctx, *grid_function, f)) {
            return false;  // the error has been registered
          }
          if (grid_functions.empty()) {
            exporter.SetMesh(&fed.getMesh<parallel>());
          }
          exporter.RegisterField(names[i].c_str(), grid_function.get());
          grid_functions.push_back(std::move(grid_function));
        }
      } else {
        return ctx.registerErrorMessage(
            "exportToVTK: unsupported export "
            "method '" +
            std::string{method} + "'");
      }
      exporter.SetCycle(cycle);
      exporter.SetTime(t);
      if (append) {
        exporter.UseRestartMode(true);
        /* MFEM verifies, when appending to an existing collection, that the
         * cycles of the existing data are smaller than the cycle to be
         * saved. This verification aborts the process, so it is performed
         * here beforehand and the failure is reported as a clean error */
        const std::filesystem::path collection_path{std::string{filename}};
        const auto pvd_path =
            collection_path / (collection_path.filename().string() + ".pvd");
        std::ifstream pvd_in{pvd_path};
        if (pvd_in.good()) {
          const std::regex entry_regex(
              "timestep=\"([^[:space:]]+)\".*file=\"Cycle(\\d+)");
          std::smatch match;
          std::string line;
          while (std::getline(pvd_in, line)) {
            if (std::regex_search(line, match, entry_regex)) {
              const auto tvalue = std::stod(match[1]);
              const auto cvalue = std::stoi(match[2]);
              if (tvalue >= t) {
                break;
              }
              if (cvalue >= static_cast<int>(cycle)) {
                return ctx.registerErrorMessage(
                    "exportToVTK: the cycle " + std::to_string(cycle) +
                    " is too small for append mode: the existing data at "
                    "cycle " +
                    std::to_string(cvalue) + " would be overwritten");
              }
            }
          }
        }
      } else {
        /* the output directory is erased: it contains the data of the
         * current call only. In parallel computations, the erase is
         * performed by the main process only: the other processes are
         * synchronized by the broadcast achieved when the collection
         * directory is created by the data collection */
        std::error_code ec{};
        bool do_erase = true;
        if constexpr (parallel) {
          do_erase = fed.getMesh<parallel>().GetMyRank() == 0;
        }
        if (do_erase) {
          std::filesystem::remove_all(
              std::filesystem::path{std::string{filename}}, ec);
          if (ec) {
            return ctx.registerErrorMessage(
                "exportToVTK: unable to erase the output directory '" +
                std::string{filename} + "': " + ec.message());
          }
        }
      }
      exporter.Save();
      return true;
    }  // end of exportToVTK_impl
  }  // namespace

  bool exportToVTK(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const Parameters& params) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("exportToVTK: no function to export");
    }
    // the name of the output file is required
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