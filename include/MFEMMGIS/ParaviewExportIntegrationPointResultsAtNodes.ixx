/*!
 * \file   include/MFEMMGIS/ParaviewExportIntegrationPointResultsAtNodes.ixx
 * \brief  This file implements the class templates declared in
 * `MFEMMGIS/ParaviewExportIntegrationPointResultsAtNodes.hxx`
 * \author Thomas Helfer
 * \date   18/08/2021
 */

#ifndef LIB_MFEMMGIS_PARAVIEWEXPORTINTEGRATIONPOINTRESULTSATNODES_IXX
#define LIB_MFEMMGIS_PARAVIEWEXPORTINTEGRATIONPOINTRESULTSATNODES_IXX

#include "mfem/mesh/submesh/submesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/submesh/psubmesh.hpp"
#endif /* MFEM_USE_MPI */

#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"

namespace mfem_mgis {

  template <bool parallel>
  ParaviewExportIntegrationPointResultsAtNodesImplementation<parallel>::
      ParaviewExportIntegrationPointResultsAtNodesImplementation(
          Context& ctx,
          NonLinearEvolutionProblemImplementation<parallel>& p,
          const Parameters& params)
      : ParaviewExportIntegrationPointResultsAtNodesBase(
            get<std::string>(throwing, params, "OutputFileName"),
            p.getFiniteElementDiscretization()),
        shallExecuteInitialPostProcessing(get_if<bool>(
            throwing, params, "ExecuteInitialPostProcessing", true)) {
    auto or_raise = ctx.getThrowingFailureHandler();
    checkParameters(throwing, params,
                    {"OutputFileName", "Materials", "Results",
                     "ExecuteInitialPostProcessing", "HighOrderOutput"});
    if (contains(params, "HighOrderOutput")) {
      this->exporter.SetHighOrderOutput(
          get<bool>(throwing, params, "HighOrderOutput"));
    }
    // if Materials exists, use it, otherwise, take all materials
    this->materials_identifiers = getMaterialsIdentifiers(throwing, p, params);
    //
    if (!contains(params, "Results")) {
      raise(
          "ParaviewExportIntegrationPointResultsAtNodesImplementation::"
          "ParaviewExportIntegrationPointResultsAtNodesImplementation: "
          "no results to export declared");
    }
    //
    auto add_result = [this, &p, &ctx, or_raise](const std::string& rn) {
      auto r = MaterialIntegrationPointResult{};
      r.name = rn;
      this->getResultDescription(throwing, r, p);
      const auto fcts =
          this->getPartialQuadratureFunctionViews(ctx, r) | or_raise;
      /* the first result decides whether the fields are defined on the whole
       * mesh or on a submesh: the same submesh is shared by all the fields,
       * since the collection holds a unique mesh */
      const auto is_first = this->results.empty();
      auto oresult =
          is_first
              ? createL2ProjectionResult<parallel>(ctx, fcts)
              : createL2ProjectionResult<parallel>(ctx, fcts,
                                                   this->submesh);
      if (isInvalid(oresult)) {
        raise(ctx.getErrorMessage());
      }
      if (is_first) {
        if (oresult->submesh != nullptr) {
          this->submesh = oresult->submesh;
          this->exporter.SetMesh(*(this->submesh));
        } else {
          this->exporter.SetMesh(p.getMesh());
        }
      }
      r.f = std::move(oresult->result);
      // registring
      this->exporter.RegisterField(r.name, *(r.f));
      // saving
      this->results.push_back(std::move(r));
    };
    if (is<std::string>(throwing, params, "Results")) {
      add_result(get<std::string>(throwing, params, "Results"));
    } else {
      for (const auto& rn :
           get<std::vector<Parameter>>(throwing, params, "Results")) {
        add_result(get<std::string>(throwing, rn));
      }
    }
    if (this->results.empty()) {
      // an empty list of results is rejected: the mesh of the collection
      // would not be defined
      raise(
          "ParaviewExportIntegrationPointResultsAtNodesImplementation::"
          "ParaviewExportIntegrationPointResultsAtNodesImplementation: "
          "no results to export declared");
    }
  }  // end of ParaviewExportIntegrationPointResultsAtNodesImplementation

  template <bool parallel>
  ParaviewExportIntegrationPointResultsAtNodesImplementation<parallel>::
      ParaviewExportIntegrationPointResultsAtNodesImplementation(
          Context& ctx,
          NonLinearEvolutionProblemImplementation<parallel>& p,
          const ExportedFunctionsDescription& d,
          const std::string& n)
      : ParaviewExportIntegrationPointResultsAtNodesImplementation(
            ctx, p, std::vector<ExportedFunctionsDescription>(1, d), n) {
  }  // end of ParaviewExportIntegrationPointResultsAtNodesImplementation

  template <bool parallel>
  ParaviewExportIntegrationPointResultsAtNodesImplementation<parallel>::
      ParaviewExportIntegrationPointResultsAtNodesImplementation(
          Context& ctx,
          NonLinearEvolutionProblemImplementation<parallel>& p,
          const std::vector<ExportedFunctionsDescription>& ds,
          const std::string& n)
      : ParaviewExportIntegrationPointResultsAtNodesBase(
            n, p.getFiniteElementDiscretization()),
        shallExecuteInitialPostProcessing(true) {
    if (ds.empty()) {
      raise("no functions given");
    }
    // the given descriptions are checked: the functions of a field are defined
    // on distinct materials (or boundaries) and all the fields are defined on
    // the same materials (or boundaries)
    auto ofields = checkExportedFields(ctx, ds);
    if (isInvalid(ofields)) {
      raise(ctx.getErrorMessage());
    }
    for (auto& field : *ofields) {
      /* the first field decides whether the fields are defined on the whole
       * mesh or on a submesh: the same submesh is shared by all the fields,
       * since the collection holds a unique mesh */
      const auto is_first = this->exported_functions.empty();
      auto oresult =
          is_first
              ? createL2ProjectionResult<parallel>(ctx, field.functions)
              : createL2ProjectionResult<parallel>(ctx, field.functions,
                                                   this->submesh);
      if (isInvalid(oresult)) {
        raise(ctx.getErrorMessage());
      }
      if (is_first) {
        if (oresult->submesh != nullptr) {
          this->submesh = oresult->submesh;
          this->exporter.SetMesh(*(this->submesh));
        } else {
          this->exporter.SetMesh(p.getMesh());
        }
      }
      auto exported = std::make_unique<ExportedFunctions>();
      exported->name = field.name;
      exported->functions = std::move(field.functions);
      exported->grid_function = std::move(oresult->result);
      // registring
      this->exporter.RegisterField(exported->name, *(exported->grid_function));
      this->exported_functions.push_back(std::move(exported));
    }
  }  // end of ParaviewExportIntegrationPointResultsAtNodesImplementation

  template <bool parallel>
  bool ParaviewExportIntegrationPointResultsAtNodesImplementation<parallel>::
      executeInitialPostProcessing(
          Context& ctx,
          NonLinearEvolutionProblemImplementation<parallel>& p,
          const real t) noexcept {
    if (!NonLinearEvolutionProblemPostProcessingBase<
            parallel>::executeInitialPostProcessing(ctx, p, t)) {
      return false;
    }  // end of executeInitialPostProcessing
    if (this->shallExecuteInitialPostProcessing) {
      if (!this->exportResults(ctx, t, bts)) {
        return false;
      }
    }
    return true;
  }  // end of executeInitialPostProcessing

  template <bool parallel>
  bool
  ParaviewExportIntegrationPointResultsAtNodesImplementation<parallel>::execute(
      Context& ctx,
      NonLinearEvolutionProblemImplementation<parallel>&,
      const real t,
      const real dt) noexcept {
    return this->exportResults(ctx, t + dt, ets);
  }  // end of execute

  template <bool parallel>
  bool ParaviewExportIntegrationPointResultsAtNodesImplementation<
      parallel>::exportResults(Context& ctx,
                               const real t,
                               const TimeStepStage s) noexcept {
    // updating grid functions
    if (!this->results.empty()) {
      for (const auto& r : this->results) {
        const auto ofcts = this->getPartialQuadratureFunctionViews(ctx, r, s);
        if (isInvalid(ofcts)) {
          return false;
        }
        if (!updateGridFunction<parallel>(ctx, *(r.f), *(ofcts))) {
          return false;
        }
      }
    } else {
      for (const auto& fcts : this->exported_functions) {
        if (!updateGridFunction<parallel>(ctx, *(fcts->grid_function),
                                          fcts->functions)) {
          return false;
        }
      }
    }
    if (!this->exporter.Save(ctx, t, this->cycle)) {
      return false;
    }
    ++(this->cycle);
    return true;
  }  // end of exportResults

  template <bool parallel>
  ParaviewExportIntegrationPointResultsAtNodesImplementation<
      parallel>::~ParaviewExportIntegrationPointResultsAtNodesImplementation() =
      default;

#ifdef MGIS_FUNCTION_SUPPORT

  template <bool parallel>
  ParaviewExportIntegrationPointPostProcessingsResultsAtNodes<parallel>::
      ParaviewExportIntegrationPointPostProcessingsResultsAtNodes(
          Context& ctx,
          NonLinearEvolutionProblemImplementation<parallel>& p,
          std::string_view n,
          const std::vector<size_type> mids,
          const size_type nc,
          std::function<bool(Context&, PartialQuadratureFunction&)> f,
          std::string_view d)
      : functions(buildPartialQuadratureFunctionsSet(ctx, p, mids, nc) |
                  ctx.getThrowingFailureHandler()),
        update_function(f),
        exporter(ctx,
                 p,
                 makeExportedFunctionsDescription(n, this->functions),
                 std::string{d}) {
  }  // end of
     // ParaviewExportIntegrationPointPostProcessingsResultsAtNodes

  template <bool parallel>
  bool ParaviewExportIntegrationPointPostProcessingsResultsAtNodes<parallel>::
      executeInitialPostProcessing(
          Context&,
          NonLinearEvolutionProblemImplementation<parallel>&,
          const real) noexcept {
    return true;
  }  // end of executeInitialPostProcessing

  template <bool parallel>
  bool ParaviewExportIntegrationPointPostProcessingsResultsAtNodes<
      parallel>::execute(Context& ctx,
                         NonLinearEvolutionProblemImplementation<parallel>& p,
                         const real t,
                         const real dt) noexcept {
    if (!this->functions.update(ctx, this->update_function)) {
      return false;
    }
    return this->exporter.execute(ctx, p, t, dt);
  }  // end of execute

#endif /* MGIS_FUNCTION_SUPPORT */

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_PARAVIEWEXPORTINTEGRATIONPOINTRESULTSATNODES_IXX */
