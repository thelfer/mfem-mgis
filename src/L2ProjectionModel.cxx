/*!
 * \file   src/L2ProjectionModel.cxx
 * \brief  This file implements the `L2ProjectionModel` class
 * \author Thomas Helfer
 * \date   26/12/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "MGIS/Behaviour/MaterialStateManager.hxx"
#include "MFEMMGIS/GridFunctionUtilities.hxx"
#include "MFEMMGIS/L2Projection.hxx"
#include "MFEMMGIS/L2ProjectionModel.hxx"
#include "MFEMMGIS/LinearSolverFactory.hxx"
#include "MFEMMGIS/Material.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/Parameter.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/TimeStep.hxx"

namespace mfem_mgis {

  const char *const L2ProjectionModel::MaterialParameter = "Material";
  const char *const L2ProjectionModel::SourceVariableParameter =
      "SourceVariable";
  const char *const L2ProjectionModel::TargetVariableParameter =
      "TargetVariable";
  const char *const L2ProjectionModel::CharacteristicLengthParameter =
      "CharacteristicLength";
  const char *const L2ProjectionModel::LinearSolverParameter = "LinearSolver";
  const char *const L2ProjectionModel::LinearSolverParametersParameter =
      "LinearSolverParameters";

  std::map<std::string, std::string>
  L2ProjectionModel::getParametersDescription() noexcept {
    return {
        {"Material",
         "name or identifier of the material owning the source internal state "
         "variable and the target external state variable"},
        {"SourceVariable",
         "name of the internal state variable to be projected"},
        {"TargetVariable",
         "name of the external state variable receiving the projected field"},
        {"CharacteristicLength",
         "characteristic length of the implicit gradient regularization; if "
         "this parameter is not set, a plain L2 projection is computed"},
        {"LinearSolver",
         "name of the linear solver used by the projection (CGSolver by "
         "default)"},
        {"LinearSolverParameters",
         "parameters passed to the linear solver"}};
  }  // end of getParametersDescription

  /*!
   * \return the problem
   * \param[in] p: pointer to the problem
   * \throws std::runtime_error if the pointer is null
   */
  [[nodiscard]] static NonLinearEvolutionProblem &checkProblem(
      const std::shared_ptr<NonLinearEvolutionProblem> &p) {
    if (p.get() == nullptr) {
      raise("L2ProjectionModel: invalid problem");
    }
    return *p;
  }  // end of checkProblem

  L2ProjectionModel::L2ProjectionModel(
      Context &ctx,
      std::shared_ptr<NonLinearEvolutionProblem> p,
      const Parameters &parameters)
      : ModelBase(ctx,
                  checkProblem(p)
                      .getFiniteElementDiscretization()
                      .getFiniteElementSpacesManager()),
        problem(p) {
    this->material_name =
        get<std::string>(throwing, parameters, MaterialParameter);
    this->source_variable =
        get<std::string>(throwing, parameters, SourceVariableParameter);
    this->target_variable =
        get<std::string>(throwing, parameters, TargetVariableParameter);
    if (contains(parameters, CharacteristicLengthParameter)) {
      this->characteristic_length =
          get<real>(throwing, parameters, CharacteristicLengthParameter);
    }
    this->linear_solver_name = "CGSolver";
    if (contains(parameters, LinearSolverParameter)) {
      this->linear_solver_name =
          get<std::string>(throwing, parameters, LinearSolverParameter);
    }
    if (contains(parameters, LinearSolverParametersParameter)) {
      this->linear_solver_parameters =
          get<Parameters>(throwing, parameters, LinearSolverParametersParameter);
    } else if (this->linear_solver_name == "CGSolver") {
      // the default tolerances of the iterative solvers of MFEM are null
      this->linear_solver_parameters =
          Parameters{{"RelativeTolerance", 1e-12},
                     {"AbsoluteTolerance", 0.},
                     {"MaximumNumberOfIterations", 1000}};
    }
    checkParameters(throwing,
                    parameters,
                    std::vector<std::string>{
                        MaterialParameter,
                        SourceVariableParameter,
                        TargetVariableParameter,
                        CharacteristicLengthParameter,
                        LinearSolverParameter,
                        LinearSolverParametersParameter});
  }  // end of L2ProjectionModel::L2ProjectionModel

  std::string L2ProjectionModel::getName() const noexcept {
    return this->name.value_or("L2ProjectionModel");
  }  // end of getName

  bool L2ProjectionModel::performInitializationTasksAtTheBeginningOfTheTimeStep(
      Context &ctx, const TimeStep &) noexcept {
    const auto om =
        this->problem->getMaterial(ctx, Parameter(this->material_name), 0);
    if (isInvalid(om)) {
      std::ignore = ctx.registerErrorMessage(
          "unable to resolve material '" + this->material_name + "'");
      return false;
    }
    if (!this->registerTargetExternalStateVariable(ctx, *om)) {
      std::ignore = ctx.registerErrorMessage(
          "unable to register the external state variable '" +
          this->target_variable + "' of material '" + this->material_name +
          "'");
      return false;
    }
    return true;
  }  // end of performInitializationTasksAtTheBeginningOfTheTimeStep

  bool L2ProjectionModel::registerTargetExternalStateVariable(
      Context &ctx, Material &m) noexcept {
    using namespace mgis::behaviour;
    const auto &qspace = m.getPartialQuadratureSpace();
    const auto npts = qspace.getNumberOfIntegrationPoints();
    if (this->esvg_values.size() != npts) {
      this->esvg_values.resize(npts);
    }
    const auto &values = std::span<real>(this->esvg_values);
    // the values are copied: the material may outlive this model
    for (const auto s : {Material::BEGINNING_OF_TIME_STEP,
                         Material::END_OF_TIME_STEP}) {
      auto &sm = getStateManager(m, s);
      if (!setExternalStateVariable(ctx, sm, this->target_variable, values,
                                    MaterialStateManager::LOCAL_STORAGE,
                                    MaterialStateManager::NOUPDATE)) {
        return false;
      }
    }
    return true;
  }  // end of registerTargetExternalStateVariable

  std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
  L2ProjectionModel::computeNextState(
      Context &ctx, const TimeStep &) noexcept {
    auto profiler = ctx.startNewProfiling(
        "L2ProjectionModel::computeNextState", ctx.isProfilingEnabled());
    const auto om =
        this->problem->getMaterial(ctx, Parameter(this->material_name), 0);
    if (isInvalid(om)) {
      std::ignore = ctx.registerErrorMessage(
          "unable to resolve material '" + this->material_name + "'");
      return {ExitStatus::recoverableError, {}};
    }
    auto &m = *om;
    const auto &qspace = m.getPartialQuadratureSpace();
    const auto &fed = qspace.getFiniteElementDiscretization();
    if (fed.describesAParallelComputation()) {
      std::ignore = ctx.registerErrorMessage(
          "parallel computations are not supported yet by L2ProjectionModel");
      return {ExitStatus::recoverableError, {}};
    }
    if (!this->registerTargetExternalStateVariable(ctx, m)) {
      std::ignore = ctx.registerErrorMessage(
          "unable to register the external state variable '" +
          this->target_variable + "' of material '" + this->material_name +
          "'");
      return {ExitStatus::recoverableError, {}};
    }
    const auto ofct = getInternalStateVariable(
        ctx, static_cast<const Material &>(m), this->source_variable);
    if (isInvalid(ofct)) {
      std::ignore = ctx.registerErrorMessage(
          "unable to read the internal state variable '" +
          this->source_variable + "' of material '" + this->material_name +
          "'");
      return {ExitStatus::recoverableError, {}};
    }
    const auto &source = *ofct;
    if (!this->projection_result) {
      auto orr = createL2ProjectionResult<false>(ctx, {source});
      if (isInvalid(orr)) {
        std::ignore = ctx.registerErrorMessage(
            "unable to allocate the L2 projection");
        return {ExitStatus::recoverableError, {}};
      }
      this->projection_result = std::move(*orr);
      auto os = LinearSolverFactory<false>::getFactory().generate(
          ctx,
          this->linear_solver_name,
          getFiniteElementSpace(*(this->projection_result->result)),
          this->linear_solver_parameters);
      if (isInvalid(os)) {
        std::ignore = ctx.registerErrorMessage("unable to create the linear "
                                               "solver '" +
                                               this->linear_solver_name + "'");
        return {ExitStatus::recoverableError, {}};
      }
      this->linear_solver = std::move(os);
    }
    const auto fcts = std::vector<ImmutablePartialQuadratureFunctionView>{
        source};
    const auto success =
        this->characteristic_length
            ? updateImplicitGradientRegularization<false>(
                  ctx,
                  *(this->projection_result),
                  *(this->linear_solver),
                  fcts,
                  *(this->characteristic_length))
            : updateL2Projection<false>(
                  ctx, *(this->projection_result), *(this->linear_solver), fcts);
    if (!success) {
      std::ignore = ctx.registerErrorMessage(
          "unable to compute the L2 projection");
      return {ExitStatus::recoverableError, {}};
    }
    PartialQuadratureFunctionView dest(
        qspace,
        std::span<real>(this->esvg_values),
        ViewSpecifications{.data_begin = 0, .data_size = 1, .data_stride = 1});
    if ((!mfem_mgis::update(ctx, dest, *(this->projection_result->result))) ||
        (!this->registerTargetExternalStateVariable(ctx, m))) {
      std::ignore = ctx.registerErrorMessage(
          "unable to write the projected field into the external state "
          "variable '" +
          this->target_variable + "'");
      return {ExitStatus::recoverableError, {}};
    }
    auto output = ComputeNextStateOutput{};
    output.replaceOrInsert("Field", Parameter::from(this->esvg_values));
    return {ExitStatus::success, output};
  }  // end of L2ProjectionModel::computeNextState

  L2ProjectionModel::~L2ProjectionModel() noexcept = default;

}  // end of namespace mfem_mgis