/*!
 * \file   src/VTKExport.cxx
 * \brief  This file implements the `exportToVTK` function
 * \author Thomas Helfer
 * \date   22/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <regex>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>
#include "mfem/mesh/submesh/submesh.hpp"
#include "MFEMMGIS/DOFFunction.hxx"
#include "MFEMMGIS/ExportedFields.hxx"
#include "MFEMMGIS/FiniteElementDiscretization.hxx"
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/PartialQuadratureFunction.hxx"
#include "MFEMMGIS/ParaviewCollection.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"
#include "MFEMMGIS/VTKExport.hxx"

namespace mfem_mgis {

  // names of the supported parameters
  static constexpr std::string_view output_directory_parameter_name =
      "OutputDirectory";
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
   * \brief check that the given cycle can be appended to an existing collection
   * \param[in, out] ctx: execution context
   * \param[in] directory: name of the output directory
   * \param[in] t: time of the exported cycle
   * \param[in] cycle: index of the exported cycle
   * \return true on success
   * \note MFEM verifies, when appending to an existing collection, that the
   * cycles of the existing data are smaller than the cycle to be saved. This
   * verification aborts the process, so it is performed here beforehand.
   */
  [[nodiscard]] static bool checkAppendedCycle(Context& ctx,
                                               const std::string& directory,
                                               const real t,
                                               const size_type cycle) {
    const auto collection_path = std::filesystem::path{directory};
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

  //! \brief parameters driving the export
  struct ExportParameters {
    //! \brief name of the output directory
    std::string directory;
    //! \brief export strategy
    std::string method;
    //! \brief name of the linear solver used by the L2 projection
    std::string solver_name;
    //! \brief parameters of the linear solver
    Parameters solver_params;
    //! \brief time associated with the exported cycle
    real t;
    //! \brief index of the exported cycle
    size_type cycle;
    //! \brief append the exported cycle to the existing collection
    bool append;
  };

  /*!
   * \brief parse and validate the parameters driving the export
   * \param[in, out] ctx: execution context
   * \param[in] params: parameters
   * \return the parsed parameters, or nothing on failure
   * \note the `Method` parameter is only validated by the callers: each
   * export path supports its own set of strategies
   */
  [[nodiscard]] static std::optional<ExportParameters> parseExportParameters(
      Context& ctx, const Parameters& params) noexcept {
    const auto validator =
        ParametersValidator{}
            .add<std::string>(std::string{output_directory_parameter_name},
                              "name of the output directory",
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
      return {};
    }
    const auto odirectory =
        get<std::string>(ctx, params, output_directory_parameter_name);
    if (isInvalid(odirectory)) {
      return {};  // the error has been registered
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
      return {};  // the error has been registered
    }
    if (*oappend && !(params.contains(time_parameter_name) &&
                      params.contains(cycle_parameter_name))) {
      return ctx.registerErrorMessage(
          "exportToVTK: the parameters 'Time' and 'Cycle' are required to "
          "append a cycle to an existing collection");
    }
    return ExportParameters{.directory = *odirectory,
                            .method = *omethod,
                            .solver_name = *osolver_name,
                            .solver_params = *osolver_params,
                            .t = *ot,
                            .cycle = *ocycle,
                            .append = *oappend};
  }  // end of parseExportParameters

  template <bool parallel>
  [[nodiscard]] static bool exportToVTK_impl(
      Context& ctx,
      const std::vector<ImmutablePartialQuadratureFunctionView>& fcts,
      const std::string& directory,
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
                           checkAppendedCycle(ctx, directory, t, cycle);
      if (!isTrueOnAllProcesses(fed, success)) {
        return success ? ctx.registerErrorMessage(
                             "exportToVTK: the main process can not append the "
                             "given cycle to the existing collection")
                       : false;
      }
    }
    ParaviewCollection exporter{directory, fed};
    /* the fields are registered by pointer in the data collection: they are
     * kept alive until the end of the function */
    auto results = std::vector<L2ProjectionResult<parallel>>{};
    results.reserve(ofields->size());
    for (const auto& field : *ofields) {
      /* the first field decides whether the fields are defined on the whole
       * mesh or on a submesh: the same submesh is shared by all the fields,
       * since the collection holds a unique mesh */
      auto oresult =
          results.empty()
              ? createL2ProjectionResult<parallel>(ctx, field.functions)
              : createL2ProjectionResult<parallel>(ctx, field.functions,
                                                   results.front().submesh);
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
        exporter.SetMesh(r.submesh ? static_cast<mfem::Mesh&>(*r.submesh)
                                   : fed.template getMesh<parallel>());
      }
      exporter.RegisterField(field.name, *(r.result));
    }
    exporter.UseRestartMode(append);
    if (!exporter.Save(ctx, t, cycle)) {
      return false;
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
    const auto oparams = parseExportParameters(ctx, params);
    if (isInvalid(oparams)) {
      return false;  // the error has been registered
    }
    try {
      const auto& fed = fcts.at(0)
                            .getPartialQuadratureSpace()
                            .getFiniteElementDiscretization();
      if (fed.describesAParallelComputation()) {
#ifdef MFEM_USE_MPI
        return exportToVTK_impl<true>(ctx, fcts, oparams->directory,
                                      oparams->method, oparams->solver_name,
                                      oparams->solver_params, oparams->t,
                                      oparams->cycle, oparams->append);
#else  /* MFEM_USE_MPI */
        reportUnsupportedParallelComputations();
#endif /* MFEM_USE_MPI */
      }
      return exportToVTK_impl<false>(ctx, fcts, oparams->directory,
                                     oparams->method, oparams->solver_name,
                                     oparams->solver_params, oparams->t,
                                     oparams->cycle, oparams->append);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of exportToVTK

  //! \brief a field made of the dof functions sharing the same name
  struct DOFExportedField {
    //! \brief name of the field
    std::string name;
    //! \brief functions defining the field
    std::vector<const DOFFunction*> functions;
    /*!
     * \brief identifiers of the materials or boundaries on which the field is
     * defined
     */
    std::set<size_type> locations;
  };

  /*!
   * \brief gather the given dof functions by name and check their consistency
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions to be exported
   * \return the fields to be exported, or nothing on failure
   * \note this function mirrors `getExportedFields`: the functions sharing
   * the same name define a unique field and shall be defined on distinct
   * materials or boundaries, and all the fields shall be defined on the same
   * materials or boundaries
   */
  [[nodiscard]] static std::optional<std::vector<DOFExportedField>>
  getDOFExportedFields(Context& ctx,
                       const std::vector<DOFFunction>& fcts) noexcept {
    auto fields = std::vector<DOFExportedField>{};
    for (const auto& f : fcts) {
      const auto oname = f.getName(ctx);
      if (isInvalid(oname)) {
        return {};
      }
      const auto& l = f.getSpace().getLocationIdentifier();
      const auto on_boundary = isValid(l.boundary_identifier);
      const auto id = on_boundary ? l.boundary_identifier->id
                                  : l.material_identifier->id;
      auto p = std::find_if(
          fields.begin(), fields.end(),
          [&oname](const DOFExportedField& e) { return e.name == *oname; });
      if (p == fields.end()) {
        p = fields.insert(fields.end(),
                          DOFExportedField{.name = *oname,
                                           .functions = {},
                                           .locations = {}});
      }
      if (!p->locations.insert(id).second) {
        return ctx.registerErrorMessage(
            "exportToVTK: several functions named '" + *oname +
            "' are defined on the " +
            (on_boundary ? "boundary " : "material ") + std::to_string(id));
      }
      p->functions.push_back(&f);
    }
    // all the fields shall be defined on the same materials or boundaries
    for (const auto& field : fields) {
      if (field.locations != fields.front().locations) {
        return ctx.registerErrorMessage(
            "exportToVTK: the fields '" + fields.front().name + "' and '" +
            field.name +
            "' are not defined on the same materials or boundaries");
      }
    }
    return fields;
  }  // end of getDOFExportedFields

  /*!
   * \brief fill a grid function with the values of the given dof functions
   * \param[in, out] ctx: execution context
   * \param[out] gf: grid function to be filled
   * \param[in] field: field to be exported
   * \param[in] nc: number of components of the exported functions
   * \return true on success
   * \note the values of a dof function are the values at the degrees of
   * freedom: for an H1 discretization the degrees of freedom are the nodes of
   * the mesh, hence the values are written at the nodes without any
   * projection. The degrees of freedom shared by several functions are
   * averaged and the degrees of freedom which are not covered by the
   * functions are left to zero.
   */
  [[nodiscard]] static bool fillGridFunctionFromDOFFunctions(
      Context& ctx, GridFunction<false>& gf, const DOFExportedField& field,
      const size_type nc) {
    auto& fespace = getFiniteElementSpace(gf);
    const auto ndofs = static_cast<size_type>(fespace.GetNDofs());
    const auto vdim = static_cast<size_type>(fespace.GetVDim());
    const auto by_nodes = (fespace.GetOrdering() == mfem::Ordering::byNODES);
    std::vector<real> sums(fespace.GetVSize(), real{0});
    std::vector<size_type> counts(fespace.GetVSize(), 0);
    for (const auto* const f : field.functions) {
      const auto& space = f->getSpace();
      for (size_type c = 0; c != space.getNumberOfCells(); ++c) {
        const auto points = space.getCellPoints(c);
        for (size_type p = 0; p != points.size(); ++p) {
          const auto d = points[p];
          if (d >= ndofs) {
            return ctx.registerErrorMessage(
                "exportToVTK: the degree of freedom (" +
                std::to_string(d) +
                ") is out of the range of the exported grid function");
          }
          const auto values = (*f)(c, p);
          for (size_type k = 0; k != nc; ++k) {
            // the degrees of freedom are ordered by nodes when the ordering
            // of the finite element space is `byNODES`, otherwise by component
            const auto idx = by_nodes ? k * ndofs + d : d * vdim + k;
            sums[idx] += values[k];
            ++counts[idx];
          }
        }
      }
    }
    auto* const data = gf.GetData();
    for (size_type i = 0; i != sums.size(); ++i) {
      if (counts[i] != 0) {
        data[i] = sums[i] / static_cast<real>(counts[i]);
      }
    }
    return true;
  }  // end of fillGridFunctionFromDOFFunctions

  /*!
   * \brief fill a grid function defined on a boundary submesh with the values
   * of the given boundary-anchored dof functions
   * \param[in, out] ctx: execution context
   * \param[out] gf: grid function defined on the boundary submesh
   * \param[in] submesh: boundary submesh on which the grid function is defined
   * \param[in] field: field to be exported
   * \param[in] nc: number of components of the exported functions
   * \param[in] n_volume_dofs: number of degrees of freedom of the volume
   * finite element space
   * \return true on success
   * \note the points of a space defined on a boundary are the scalar true
   * degrees of freedom of this boundary: for a first-order
   * discretization they are the indices of the boundary vertices in the volume
   * mesh. The surface degrees of freedom of a first-order discretization are
   * the vertices of the submesh: the surface degree of freedom \p s is the
   * surface vertex \p s, whose parent in the volume mesh is
   * `submesh.GetParentVertexIDMap()[s]`. The values gathered at a volume
   * boundary vertex shared by several exported boundaries are averaged.
   */
  [[nodiscard]] static bool fillGridFunctionFromBoundaryDOFFunctions(
      Context& ctx, GridFunction<false>& gf, const SubMesh<false>& submesh,
      const DOFExportedField& field, const size_type nc,
      const size_type n_volume_dofs) {
    auto& sfespace = getFiniteElementSpace(gf);
    const auto ndofs = static_cast<size_type>(sfespace.GetNDofs());
    const auto vdim = static_cast<size_type>(sfespace.GetVDim());
    const auto by_nodes = (sfespace.GetOrdering() == mfem::Ordering::byNODES);
    const auto& parent_vertices = submesh.GetParentVertexIDMap();
    // gather the values at the boundary vertices of the volume mesh
    std::vector<real> sums(n_volume_dofs * nc, real{0});
    std::vector<size_type> counts(n_volume_dofs, 0);
    for (const auto* const f : field.functions) {
      const auto& space = f->getSpace();
      // a space defined on a boundary is made of a single cell
      const auto points = space.getCellPoints(0);
      for (size_type p = 0; p != points.size(); ++p) {
        const auto t = points[p];
        if (t >= n_volume_dofs) {
          return ctx.registerErrorMessage(
              "exportToVTK: the degree of freedom (" + std::to_string(t) +
              ") is out of the range of the volume mesh");
        }
        const auto values = (*f)(0, p);
        for (size_type k = 0; k != nc; ++k) {
          sums[t * nc + k] += values[k];
        }
        ++counts[t];
      }
    }
    // write the values at the surface degrees of freedom
    auto* const data = gf.GetData();
    for (size_type s = 0; s != ndofs; ++s) {
      const auto v = parent_vertices[s];
      if ((v < 0) || (static_cast<size_type>(v) >= n_volume_dofs)) {
        continue;
      }
      if (counts[v] == 0) {
        // the vertex does not belong to the exported boundaries
        continue;
      }
      for (size_type k = 0; k != nc; ++k) {
        // the surface degrees of freedom are ordered by nodes when the
        // ordering of the finite element space is `byNODES`, otherwise by
        // component
        const auto idx = by_nodes ? k * ndofs + s : s * vdim + k;
        data[idx] = sums[v * nc + k] / static_cast<real>(counts[v]);
      }
    }
    return true;
  }  // end of fillGridFunctionFromBoundaryDOFFunctions

  /*!
   * \brief export the given dof functions to VTK
   * \param[in, out] ctx: execution context
   * \param[in] fcts: functions to be exported
   * \param[in] params: parameters driving the export
   * \return true on success
   * \note parallel computations are not supported
   */
  [[nodiscard]] static bool exportDOFFunctionsToVTK(
      Context& ctx, const std::vector<DOFFunction>& fcts,
      const ExportParameters& params) {
    if ((params.method != l2_projection_method_name) &&
        (params.method != averaging_at_nodes_method_name)) {
      return ctx.registerErrorMessage(
          "exportToVTK: unsupported export method '" + params.method + "'");
    }
    const auto ofields = getDOFExportedFields(ctx, fcts);
    if (isInvalid(ofields)) {
      return false;
    }
    // the functions shall be defined on the same mesh discretization and
    // have the same number of components
    auto fed = fcts.at(0).getSpace().getFiniteElementDiscretization();
    const auto nc = fcts.at(0).getNumberOfComponents();
    for (const auto& f : fcts) {
      const auto& fed_f = f.getSpace().getFiniteElementDiscretization();
      if (static_cast<const MeshDiscretization&>(fed_f) !=
          static_cast<const MeshDiscretization&>(fed)) {
        return ctx.registerErrorMessage(
            "exportToVTK: unmatched mesh discretization");
      }
      if (f.getNumberOfComponents() != nc) {
        return ctx.registerErrorMessage(
            "exportToVTK: functions with different numbers of components "
            "given");
      }
    }
    // the functions shall be defined on materials or on boundaries, but not
    // on both
    const auto on_boundaries = fcts.at(0).getSpace().isDefinedOnABoundary();
    for (const auto& f : fcts) {
      if (f.getSpace().isDefinedOnABoundary() != on_boundaries) {
        return ctx.registerErrorMessage(
            "exportToVTK: dof functions defined on materials and on "
            "boundaries cannot be mixed");
      }
    }
    // the materials or boundaries on which the fields are defined shall be
    // mesh attributes
    const auto& mesh = fed.getMesh<false>();
    const auto& attributes =
        on_boundaries ? mesh.bdr_attributes : mesh.attributes;
    for (const auto& field : *ofields) {
      for (const auto id : field.locations) {
        if (attributes.Find(id) == -1) {
          return ctx.registerErrorMessage(
              "exportToVTK: " +
              std::string{on_boundaries ? "boundary" : "material"} + " id '" +
              std::to_string(id) + "' is not a " +
              (on_boundaries ? "boundary " : "element ") + "attribute");
        }
      }
    }
    if (params.append) {
      if (!checkAppendedCycle(ctx, params.directory, params.t,
                              params.cycle)) {
        return false;
      }
    }
    ParaviewCollection exporter{params.directory, fed};
    /* the fields are registered by pointer in the data collection: they are
     * kept alive until the end of the function */
    auto results = std::vector<std::unique_ptr<GridFunction<false>>>{};
    results.reserve(ofields->size());
    if (on_boundaries) {
      /* the values of a boundary-anchored dof function are exported on a
       * submesh made of the exported boundaries: the surface degrees of
       * freedom of a first-order discretization are the vertices of the
       * submesh, which correspond to the boundary vertices of the volume
       * mesh */
      const auto& volume_fespace = fed.getFiniteElementSpace<false>();
      if (volume_fespace.GetMaxElementOrder() != 1) {
        return ctx.registerErrorMessage(
            "exportToVTK: exporting dof functions defined on a boundary "
            "requires a first-order discretization");
      }
      std::set<size_type> bids;
      for (const auto& field : *ofields) {
        for (const auto bid : field.locations) {
          bids.insert(bid);
        }
      }
      auto submesh = fed.getMutableSubMeshPointer<false>(
          ctx, Parameter::from(bids),
          MeshDiscretization::Location::ON_BOUNDARIES);
      if (isInvalid(submesh)) {
        return false;
      }
      auto sfespace = fed.getFiniteElementSpacesManager()
                          .getFiniteElementSpace<false>(ctx, *submesh, nc);
      if (isInvalid(sfespace)) {
        return false;
      }
      const auto n_volume_dofs =
          static_cast<size_type>(volume_fespace.GetNDofs());
      for (const auto& field : *ofields) {
        auto gf = std::make_unique<GridFunction<false>>(sfespace.get());
        *gf = real{};
        if (!fillGridFunctionFromBoundaryDOFFunctions(
                ctx, *gf, *submesh, field, nc, n_volume_dofs)) {
          return false;
        }
        results.emplace_back(std::move(gf));
        if (results.size() == 1u) {
          exporter.SetMesh(*submesh);
        }
        exporter.RegisterField(field.name, *results.back());
      }
    } else {
      for (const auto& field : *ofields) {
        auto fespace = fed.getFiniteElementSpacesManager()
                           .getFiniteElementSpace<false>(ctx, nc);
        if (isInvalid(fespace)) {
          return false;
        }
        auto gf = std::make_unique<GridFunction<false>>(fespace.get());
        *gf = real{};
        if (!fillGridFunctionFromDOFFunctions(ctx, *gf, field, nc)) {
          return false;
        }
        results.emplace_back(std::move(gf));
        if (results.size() == 1u) {
          exporter.SetMesh(fed.getMesh<false>());
        }
        exporter.RegisterField(field.name, *results.back());
      }
    }
    exporter.UseRestartMode(params.append);
    return exporter.Save(ctx, params.t, params.cycle);
  }  // end of exportDOFFunctionsToVTK

  bool exportToVTK(Context& ctx, const std::vector<DOFFunction>& fcts,
                   const Parameters& params) noexcept {
    if (fcts.empty()) {
      return ctx.registerErrorMessage("exportToVTK: no function to export");
    }
    const auto oparams = parseExportParameters(ctx, params);
    if (isInvalid(oparams)) {
      return false;  // the error has been registered
    }
    try {
      const auto& fed = fcts.at(0).getSpace().getFiniteElementDiscretization();
      if (fed.describesAParallelComputation()) {
        reportUnsupportedParallelComputations();
      }
      return exportDOFFunctionsToVTK(ctx, fcts, *oparams);
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
  }  // end of exportToVTK

}  // end of namespace mfem_mgis
