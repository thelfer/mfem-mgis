/*!
 * \file   src/VTKExport.cxx
 * \brief  This file implements the `exportToVTK` function
 * \author Thomas Helfer
 * \date   22/12/2026
 */

#include <cstddef>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>
#include "mfem/fem/datacollection.hpp"
#include "MFEMMGIS/AbstractNonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/VTKExport.hxx"

namespace mfem_mgis {

  namespace {
    template <bool parallel>
    [[nodiscard]] bool exportToVTK_impl(
        Context& ctx,
        AbstractNonLinearEvolutionProblem& p,
        const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
        const std::vector<std::string>& names,
        std::string_view filename,
        const real t,
        const size_type cycle) {
      auto fed = p.getFiniteElementDiscretization();
      auto& fespace = fed.getFiniteElementSpace<parallel>();
      auto& lsf = LinearSolverFactory<parallel>::getFactory();
      auto solver =
          lsf.generate(ctx, "CGSolver", fespace,
                       Parameters{{"RelativeTolerance", 1e-12},
                                  {"AbsoluteTolerance", 0.},
                                  {"MaximumNumberOfIterations", 1000}});
      if (isInvalid(solver)) {
        return false;  // the error has been registered by the factory
      }
      mfem::ParaViewDataCollection exporter{std::string{filename}};
      exporter.SetDataFormat(mfem::VTKFormat::BINARY);
      /* the projected functions are kept alive here: the fields are
       * registered by pointer in the data collection */
      std::vector<L2ProjectionResult<parallel>> projections;
      projections.reserve(fcts.size());
      for (std::size_t i = 0; i != fcts.size(); ++i) {
        const std::vector<ImmutablePartialQuadratureFunctionView> f{fcts[i]};
        auto projection = computeL2Projection<parallel>(ctx, solver, f);
        if (isInvalid(projection)) {
          return false;  // the error has been registered
        }
        if (projections.empty()) {
          exporter.SetMesh(projection->submesh ? projection->submesh.get()
                                               : &fed.getMesh<parallel>());
        }
        exporter.RegisterField(names[i].c_str(), projection->result.get());
        projections.push_back(std::move(*projection));
      }
      exporter.SetCycle(cycle);
      exporter.SetTime(t);
      exporter.Save();
      return true;
    }  // end of exportToVTK_impl
  }  // namespace

  bool exportToVTK(
      Context& ctx,
      AbstractNonLinearEvolutionProblem& p,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::vector<std::string>& names,
      std::string_view filename,
      const real t,
      const size_type cycle) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("exportToVTK: no function to export");
    }
    if (fcts.size() != names.size()) {
      return ctx.registerErrorMessage(
          "exportToVTK: the number of functions and the number of field "
          "names differ");
    }
    try {
      if (p.getFiniteElementDiscretization().describesAParallelComputation()) {
        return exportToVTK_impl<true>(ctx, p, fcts, names, filename, t, cycle);
      }
      return exportToVTK_impl<false>(ctx, p, fcts, names, filename, t, cycle);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of exportToVTK

}  // end of namespace mfem_mgis