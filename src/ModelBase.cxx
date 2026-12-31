/*!
 * \file   src/ModelBase.cxx
 * \brief  This file implements the `ModelBase` class
 * \date   15/11/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Parameters.hxx"
#include "MFEMMGIS/ModelBase.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  std::map<std::string, std::string>
  ModelBase::getParametersDescription() noexcept {
    return getCouplingItemParametersDescription();
  }  // end of getParametersDescription

  ModelBase::ModelBase(Context &,
                       const FiniteElementSpacesManager &m) noexcept
      : fespaces_manager(m) {}  // end of ModelBase

  ModelBase::ModelBase(Context &ctx,
                       const FiniteElementSpacesManager &m,
                       const Parameters &parameters)
      : fespaces_manager(m) {
    auto validator = ParametersValidator{};
    for (const auto& [k, d] : ModelBase::getParametersDescription()) {
      validator.add(k, d);
    }
    validator.validate(throwing, parameters);


    auto or_raise = ctx.getThrowingFailureHandler();
    handleCouplingItemParameters(ctx, *this, parameters) | or_raise;
  }  // end of ModelBase

  MeshDiscretization ModelBase::getMeshDiscretization() const {
    return this->fespaces_manager.getMeshDiscretization();
  }  // end of getMeshDiscretization

  FiniteElementSpacesManager
  ModelBase::getFiniteElementSpacesManager() const {
    return this->fespaces_manager;
  }  // end of getFiniteElementSpacesManager

  bool ModelBase::checkCompatibility(
      Context& ctx, const FiniteElementSpacesManager& manager) const noexcept {
    // models based on finite element spaces of different orders can be coupled
    if (this->getMeshDiscretization() != manager.getMeshDiscretization()) {
      return ctx.registerErrorMessage(
          "the model is not based on the mesh of the given finite element "
          "spaces manager");
    }
    return true;
  }  // end of checkCompatibility

  std::string ModelBase::getIdentifier() const noexcept {
    return this->getName();
  }  // end of getIdentifier

  void ModelBase::setName(std::string_view n) noexcept { this->name = n; }

  std::optional<std::string> ModelBase::describe(
      Context &ctx, const bool b, const Parameters &parameters) const noexcept {
    const auto options = std::map<std::string, std::string>{
        {"HelpOptions", "return the options of the describe method"},  //
        {"ShortDescription", "short description"},
        {"DetailedDescription", "detailed description"},
        {"UnknownFields", "list of unknown fields"},
        {"StateVariables", "list of state variables"},
        {"Dependencies", "list of dependencies"}};
    auto validator = ParametersValidator{};
    for (const auto& [k, d] : options) {
      validator.add(k, d);
    }
    if (!validator.validate(ctx, parameters)) {
      return {};
    }
    const auto oho = get_if<bool>(ctx, parameters, "HelpOptions", false);
    if (isInvalid(oho)) {
      return {};
    }
    if (*oho) {
      auto d = std::string{};
      for (auto first = true; const auto &[k, o] : options) {
        if (k == "HelpOptions") {
          continue;
        }
        if (!first) {
          d += '\n';
        }
        d += "- " + k + ": " + o;
        first = false;
      }
      return d;
    }
    const auto osd = get_if<bool>(ctx, parameters, "ShortDescription", true);
    const auto odd = get_if<bool>(ctx, parameters, "DetailedDescription", b);
    const auto oufs = get_if<bool>(ctx, parameters, "UnknownFields", b);
    const auto osvs = get_if<bool>(ctx, parameters, "StateVariables", b);
    const auto odeps = get_if<bool>(ctx, parameters, "Dependencies", b);
    if (areInvalid(osd, odd, oufs, osvs, odeps)) {
      return {};
    }
    auto d = std::string{};
    auto add = [&d](const bool ab, const std::string &o) {
      if ((!ab) || (o.empty())) {
        return;
      }
      if (!d.empty()) {
        d += "\n\n";
      }
      d += o;
    };
    add(*osd, "The " + this->getName() + " model");
    add(*odd, this->getDetailedDescription());
    add(*oufs, this->getUnknownFieldsDescription());
    add(*osvs, this->getStateVariablesDescription());
    add(*odeps, this->getDependenciesDescription());
    return d;
  }  // end of describe

  std::string ModelBase::getDetailedDescription() const noexcept {
    return "";
  }  // end of getDetailedDescription

  std::string ModelBase::getUnknownFieldsDescription() const noexcept {
    return "";
  }  // end of getUnknownFieldsDescription

  std::string ModelBase::getStateVariablesDescription() const noexcept {
    auto d = std::string{"This model has no state variable."};
    return d;
  }  // end of getStateVariablesDescription

  std::string ModelBase::getDependenciesDescription() const noexcept {
    return "";
  }  // end of getDependenciesDescription

  bool ModelBase::analyseDependency(Context &,
                                    DependenciesManager &,
                                    const QPDependency &,
                                    const TimeStepStage) const noexcept {
    return true;
  }  // end of analyseDependency

  bool ModelBase::resolveDependency(Context &ctx,
                                    QPEvaluatorsFactory &,
                                    const QPDependency &d,
                                    const TimeStepStage) const noexcept {
    return Provider::reportInvalidResolveDependencyCall(ctx, d);
  }  // end of resolveDependency

  VerbosityLevel ModelBase::getVerbosityLevel() const noexcept {
    if (isValid(this->verbosityLevel)) {
      return *(this->verbosityLevel);
    }
    return mgis::getDefaultVerbosityLevel();
  }  // end of getVerbosityLevel

  void ModelBase::setVerbosityLevel(const VerbosityLevel l) noexcept {
    this->verbosityLevel = l;
  }  // end of setVerbosityLevel

  void ModelBase::setLogStream(std::shared_ptr<std::ostream> l) noexcept {
    this->logStream = l;
  }  // end of setLogStream

  std::shared_ptr<std::ostream> ModelBase::getLogStreamPointer() noexcept {
    return this->logStream;
  }  // end of getLogStreamPointer

  std::vector<std::string> ModelBase::getLocations() const noexcept {
    return std::vector<std::string>{};
  }  // end of getLocations

  bool ModelBase::executeInitialPostProcessingTasks(Context &,
                                                    const real) noexcept {
    return true;
  }  // end of executeInitialPostProcessingTasks

  bool ModelBase::performInitializationTasksAtTheBeginningOfTheTimeStep(
      Context &, const TimeStep &) noexcept {
    return true;
  }  // end of performInitializationTasksAtTheBeginningOfTheTimeStep

  std::optional<real> ModelBase::getNextTimeIncrement(
      Context &ctx, const real t, const real te) const noexcept {
    auto odt = [this, &ctx, t, te]() -> std::optional<real> {
      auto dt = te - t;
      return dt;
    }();
    auto b = isValid(odt);
    if (!b) {
      return {};
    }
    auto dt = *odt;
#ifdef MFEM_USE_MPI
    MPI_Allreduce(MPI_IN_PLACE, &dt, 1, mpi_type<real>, MPI_MIN,
                  getMPICommunicator(
                      this->fespaces_manager.getMeshDiscretization()));
#endif /*MFEM_USE_MPI*/
    //
    return dt;
  }  // end of getNextTimeIncrement

  std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
  ModelBase::computeNextState(Context &, const TimeStep &) noexcept {
    return {ExitStatus::success, ComputeNextStateOutput{}};
  }  // end of computeNextState

  bool ModelBase::executePostProcessingTasks(Context &ctx,
                                             const TimeStep &,
                                             const bool b) noexcept {
    auto r = true;
    for (auto &p : this->postProcessings) {
      if (!p(ctx, b)) {
        r = false;
      }
    }
    return r;
  }  // end of executePostProcessingTasks

  bool ModelBase::update(Context &) noexcept { return true; }  // end update

  bool ModelBase::revert(Context &) noexcept { return true; }  // end revert

  std::vector<std::string> ModelBase::getAvailablePostProcessings()
      const noexcept {
    return {};
  }  // end of getAvailablePostProcessings

  bool ModelBase::addPostProcessing(Context &ctx,
                                    std::string_view n,
                                    const Parameters &) noexcept {
    const auto post_processings = this->getAvailablePostProcessings();
    auto msg = "no post-processing named '" + std::string{n} + "' available";
    msg += ". Available post-processings are:";
    if (!post_processings.empty()) {
      for (const auto &p : post_processings) {
        msg += "\n- " + p;
      }
    }
    return ctx.registerErrorMessage(msg);
  }

  void ModelBase::addPostProcessing(
      std::function<bool(Context &, bool)> p) noexcept {
    this->postProcessings.push_back(p);
  }

  ModelBase::~ModelBase() noexcept = default;

}  // end of namespace mfem_mgis
