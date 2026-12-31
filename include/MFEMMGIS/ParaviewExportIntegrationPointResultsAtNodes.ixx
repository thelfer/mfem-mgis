/*!
 * \file   include/MFEMMGIS/ParaviewExportIntegrationPointResultsAtNodes.ixx
 * \brief  This file implements the class templates declared in
 * `MFEMMGIS/ParaviewExportIntegrationPointResultsAtNodes.hxx`
 * \author Thomas Helfer
 * \date   18/08/2021
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#ifndef LIB_MFEM_MGIS_PARAVIEWEXPORTINTEGRATIONPOINTRESULTSATNODES_IXX
#define LIB_MFEM_MGIS_PARAVIEWEXPORTINTEGRATIONPOINTRESULTSATNODES_IXX

#include "mfem/mesh/submesh/submesh.hpp"
#ifdef MFEM_USE_MPI
#include "mfem/mesh/submesh/psubmesh.hpp"
#endif /* LIB_MFEM_MGIS_PARAVIEWEXPORTINTEGRATIONPOINTRESULTSATNODES_IXX */

#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblemImplementation.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  //! \brief validate the parameters and return them: this allows the
  //! constructors to validate the parameters before those are consumed by the
  //! member initializers
  template <typename AllowedKeys>
  static const Parameters& validatedParaviewExportIntegrationPointParameters(
      attributes::Throwing may_throw, const Parameters& params,
      const AllowedKeys& allowed) {
    auto validator = ParametersValidator{};
    if constexpr (requires { allowed.begin()->second; }) {
      for (const auto& [k, d] : allowed) {
        validator.add(k, d);
      }
    } else {
      for (const auto& k : allowed) {
        validator.add(k);
      }
    }
    validator.validate(may_throw, params);
    return params;
  }  // end of validatedParaviewExportIntegrationPointParameters

  //! \brief the parameters accepted by the Paraview export post-processing
  static const std::vector<std::string>& paraviewExportIntegrationPointAllowedParameters() {
    static const std::vector<std::string> allowed{
        "OutputFileName", "Materials",            "Results",
        "ExecuteInitialPostProcessing", "HighOrderOutput", "Method",
        "LinearSolver", "LinearSolverParameters"};
    return allowed;
  }  // end of paraviewExportIntegrationPointAllowedParameters

  /*!
   * \brief parse the `Method` parameter of the post-processing
   * \param[in] throwing: dummy attribute to indicate that this function may
   * throw an exception
   * \param[in] params: parameters passed to the post-processing
   * \return true if the L2 projection method is required
   * \throws std::runtime_error if the given method is not supported
   */
  static bool parse_export_method(attributes::Throwing throwing,
                                  const Parameters& params) {
    const auto method = get_if<std::string>(
        throwing, params, "Method", std::string{"AveragingAtNodes"});
    if (method == "L2Projection") {
      return true;
    }
    if (method != "AveragingAtNodes") {
      raise("ParaviewExportIntegrationPointResultsAtNodesImplementation::"
            "parse_export_method: unsupported export method '" +
            method + "'");
    }
    return false;
  }  // end of parse_export_method

  template <bool parallel>
  ParaviewExportIntegrationPointResultsAtNodesImplementation<parallel>::
      ParaviewExportIntegrationPointResultsAtNodesImplementation(
          Context& ctx,
          NonLinearEvolutionProblemImplementation<parallel>& p,
          const Parameters& params)
      : ParaviewExportIntegrationPointResultsAtNodesBase(
            get<std::string>(throwing,
                             validatedParaviewExportIntegrationPointParameters(throwing, params,
                                                 paraviewExportIntegrationPointAllowedParameters()),
                             "OutputFileName"),
            p.getFiniteElementDiscretization()),
        shallExecuteInitialPostProcessing(
            get_if<bool>(throwing,
                         validatedParaviewExportIntegrationPointParameters(throwing, params,
                                             paraviewExportIntegrationPointAllowedParameters()),
                         "ExecuteInitialPostProcessing", true)),
        use_l2_projection(
            parse_export_method(throwing,
                                validatedParaviewExportIntegrationPointParameters(throwing, params,
                                                    paraviewExportIntegrationPointAllowedParameters()))) {
    auto or_raise = ctx.getThrowingFailureHandler();
    if (contains(params, "HighOrderOutput")) {
      this->exporter.SetHighOrderOutput(
          get<bool>(throwing, params, "HighOrderOutput"));
    }
    // the linear solver used by the L2 projection: MFEM's solvers do not
    // converge when their tolerances are left to the MFEM defaults, which are
    // zero
    const auto solver_name = get_if<std::string>(
        throwing, params, "LinearSolver", std::string{"CGSolver"});
    const auto solver_params =
        get_if<Parameters>(throwing, params, "LinearSolverParameters",
                           Parameters{{"RelativeTolerance", 1e-12},
                                      {"AbsoluteTolerance", 0.},
                                      {"MaximumNumberOfIterations", 1000}});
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
    auto add_result = [this, &p, &ctx, or_raise, &solver_name,
                       &solver_params](const std::string& rn) {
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
      r.projection = std::move(*oresult);
      if (this->use_l2_projection) {
        /* the linear solver is generated once: it acts on the finite element
         * space of the grid function exporting the result */
        auto solver = LinearSolverFactory<parallel>::getFactory().generate(
            ctx, solver_name, getFiniteElementSpace(*(r.projection.result)),
            solver_params);
        if (isInvalid(solver)) {
          raise(ctx.getErrorMessage());
        }
        r.solver = std::move(solver);
      }
      // registering
      this->exporter.RegisterField(r.name, *(r.projection.result));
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
        shallExecuteInitialPostProcessing(true), use_l2_projection(false) {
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
      // registering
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
      for (auto& r : this->results) {
        const auto ofcts = this->getPartialQuadratureFunctionViews(ctx, r, s);
        if (isInvalid(ofcts)) {
          return false;
        }
        if (this->use_l2_projection) {
          if (!updateL2Projection<parallel>(ctx, r.projection, r.solver,
                                            *(ofcts))) {
            return false;
          }
        } else if (!updateGridFunction<parallel>(ctx, *(r.projection.result),
                                                 *(ofcts))) {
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
