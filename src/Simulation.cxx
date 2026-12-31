/*!
 * \file   src/Simulation.cxx
 * \brief  This file implements the methods of the Simulation class.
 * \date   15/05/2023
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include <cmath>
#include <limits>
#include <type_traits>
#include <mfem/general/communication.hpp>
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/TimeStep.hxx"
#include "MFEMMGIS/PhysicalSystem.hxx"
#include "MFEMMGIS/AbstractSimulationMonitor.hxx"
#include "MFEMMGIS/NonLinearEvolutionProblem.hxx"
#include "MFEMMGIS/DefaultTimeStepValidator.hxx"
#include "MFEMMGIS/DefaultTimeIncrementComputer.hxx"
#include "MFEMMGIS/DefaultConvergenceFailureHandler.hxx"
#include "MFEMMGIS/Simulation.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  SimulationOutput::SimulationOutput() noexcept = default;
  SimulationOutput::SimulationOutput(SimulationOutput &&) noexcept = default;
  SimulationOutput::SimulationOutput(const SimulationOutput &) noexcept =
      default;
  SimulationOutput &SimulationOutput::operator=(SimulationOutput &&) noexcept =
      default;
  SimulationOutput &SimulationOutput::operator=(
      const SimulationOutput &) noexcept = default;
  SimulationOutput::~SimulationOutput() noexcept = default;

  Simulation::TimesDescription::TimesDescription(const real tb, const real te)
      : TimesDescription(tb, te, 1) {}  // end of TimesDescription

  Simulation::TimesDescription::TimesDescription(const real tb,
                                                 const real te,
                                                 const size_type n) {
    if (tb > te) {
      raise("invalid time sequence between times '" + std::to_string(tb) +
            "' and '" + std::to_string(te) + "'");
    }
    if (n < 1) {
      raise("invalid number of temporal sequences (" + std::to_string(n) + ")");
    }
    const auto dt = (te - tb) / n;
    if (std::fpclassify((tb + dt) - tb) == FP_ZERO) {
      raise("time increment too small (" + std::to_string(dt) + ")");
    }
    this->push_back(tb);
    auto t = tb + dt;
    for (size_type i = 0; i != n - 1; ++i) {
      this->push_back(t);
      t += dt;
    }
    this->push_back(te);
  }  // end of TimesDescription

  Simulation::TimesDescription::TimesDescription(std::span<const real> times) {
    if (times.size() < 2) {
      raise("invalid number of times");
    }
    auto p_bts = times.begin();
    auto p_ets = std::next(p_bts);
    auto pe = times.end();
    while (p_ets != pe) {
      if (*p_ets - *p_bts < 0) {
        raise("negative time increment between times '" +
              std::to_string(*p_bts) + "' and '" + std::to_string(*p_ets) +
              "'");
      }
      if (std::fpclassify(*p_ets - *p_bts) == FP_ZERO) {
        raise("invalid time increment at time '" + std::to_string(*p_bts) +
              "'");
      }
      ++p_bts;
      ++p_ets;
    }
    std::vector<real>::insert(this->end(), times.begin(), times.end());
  }

  std::map<std::string, std::string>
  Simulation::getParametersDescription() noexcept {
    auto d = std::map<std::string, std::string>{};
    d.insert({"Times", "list of times defining the temporal sequences"});
    d.insert({"Monitors",
              "monitors are not supported yet: passing this parameter raises "
              "an error"});
    d.insert({"KeepOutputs", "keep the simulation outputs for all time steps"});
    d.insert({"AllowSubStepping",
              "boolean stating if sub stepping in case of convergence failure "
              "is allowed"});
    d.insert({"StopOnPostProcessingFailure",
              "boolean stating if the simulation stops when a post-processing "
              "fails. Otherwise, the failure is reported as a warning"});
    d.insert({"IndependentTemporalSequences",
              "boolean stating if the temporal sequences are independent. "
              "Currently, this boolean only choose if the last time "
              "increment of the previous temporal sequence is taken into "
              "account to bound the first time increment of the "
              "current temporal sequence (bounding occurs if this boolean is "
              "false)"});
    d.insert({"MinimalTimeIncrement", "minimal time increment"});
    d.insert({"MaximalTimeIncrement", "maximal time increment"});
    d.insert({"MaximumNumberOfFailuresPerTemporalSequence",
              "maximum number of failures or time step rejections allowed "
              "within each temporal sequence"});
    d.insert({"TimeStepValidator",
              "time step validation strategy: only the default validator is "
              "currently supported"});
    d.insert({"TimeIncrementComputer",
              "time increment strategy: only the default time increment "
              "computer is currently supported"});
    d.insert(
        {"LimitTimeIncrementIncrease",
         "boolean stating if the current estimate of the next time step can "
         "be greater than the previous time increment "
         "multiplied by the 'MaximalTimeIncrementRelativeIncrease' parameter"});
    d.insert({"MaximalTimeIncrementRelativeIncrease",
              "coefficient used to determined the maximum ratio between the "
              "next time step "
              "and the previous one"});
    d.insert({"LimitTimeIncrementDecrease",
              "boolean stating if the current estimate of the next time step "
              "can be lower "
              "than the previous time increment multiplied by the "
              "'maximalTimeIncrementRelativeDecrease' parameter"});
    d.insert({"MaximalTimeIncrementRelativeDecrease",
              "coefficient used to determined the minimum ratio between the "
              "next time step "
              "and the previous one"});
    d.insert({"TimeIncrementBalancer",
              "strategy used to balance the time increments to avoid small "
              "time increments "
              "at the end of the temporal sequence"});
    d.insert({"BalanceTimeIncrement",
              "boolean stating if the time steps must be balanced to avoid "
              "small time increments "
              "at the end of the temporal sequence"});
    d.insert({"ConvergenceFailureHandler",
              "convergence failure handling strategy: only the default "
              "handler is currently supported"});
    d.insert({"MaximumNumberOfTimeSteps",
              "the maximum number of time steps allowed per call to the run "
              "method"});
    d.insert({"NumberOfTimeStepsBetweenPostProcessings",
              "the number of time steps between two post-processings marked as "
              "'explicitly requested by the user'. Every time a "
              "post-processing is called, it recieves a boolean stating if the "
              "post-processing time as been 'explicitly "
              "requested by the user'. Lightweight post-processings (`Curves` "
              "for instance) may ignore this boolean. This "
              "boolean is mostly important for heavy post-processsings in "
              "terms of memory, disk usage or computations, such "
              "as the `VTKExport` post-processing. Note that the each end of a "
              "temporal sequence is always flaged as 'explicitly "
              "requested by the user', independently of the "
              "`numberOfTimeStepsBetweenPostProcessings` parameter. Note also "
              "that the "
              "number of "
              "computed time steps is reset at each call of the `run` method. "
              "The parameter `numberOfTimeStepsBetweenPostProcessings` "
              "thus has no effect if it is greated than "
              "`maximumNumberOfTimeSteps` parameter."});
    d.insert({"TimeBetweenPostProcessings",
              "the time between two post-processings marked as 'explicitly "
              "requested by the user'. Every time a "
              "post-processing is called, it recieves a boolean stating if the "
              "post-processing time as been 'explicitly "
              "requested by the user'. Lightweight post-processings (`Curves` "
              "for instance) may ignore this boolean. This "
              "boolean is mostly important for heavy post-processsings in "
              "terms of memory, disk usage or computations, such "
              "as the `VTKExport` post-processing. Note that the each end of a "
              "temporal sequence is always flaged as 'explicitly "
              "requested by the user', independently of the "
              "`timeBetweenPostProcessings` parameter. Note also that the time "
              "since the beginning of the simulation is reset at each call of "
              "the `run` method."});
    return d;
  }  // end of getParametersDescription

  Simulation::TimesDescription::TimesDescription(TimesDescription &&) noexcept =
      default;
  Simulation::TimesDescription::TimesDescription(
      const TimesDescription &) noexcept = default;
  Simulation::TimesDescription &Simulation::TimesDescription::operator=(
      TimesDescription &&) noexcept = default;
  Simulation::TimesDescription &Simulation::TimesDescription::operator=(
      const TimesDescription &) noexcept = default;

  Simulation::TimesDescription::~TimesDescription() noexcept = default;

  [[nodiscard]] static std::vector<real> getTimes(
      attributes::Throwing, const Parameters &parameters) {
    auto r = std::vector<real>{};
    const auto times =
        get<std::vector<Parameter>>(throwing, parameters, "Times");
    r.reserve(times.size());
    for (const auto &v : times) {
      r.push_back(get<real>(throwing, v));
    }
    return r;
  }

  Simulation::Simulation(Context &ctx,
                         NonLinearEvolutionProblem &p,
                         const Parameters &parameters)
      : nonlinearEvolutionProblem(&p),
        timesDescription(::mfem_mgis::getTimes(throwing, parameters)),
        keepOutputs(get_if(throwing, parameters, "KeepOutputs", false)) {
    this->treatParameters(ctx, parameters);
    this->completeInitialization();
  }  // end of Simulation

  Simulation::Simulation(Context &,
                         NonLinearEvolutionProblem &p,
                         const TimesDescription &times)
      : nonlinearEvolutionProblem(&p),
        timesDescription(times),
        keepOutputs(false) {
    this->completeInitialization();
  }  // end of Simulation

  Simulation::Simulation(Context &,
                         NonLinearEvolutionProblem &p,
                         const std::initializer_list<real> &times)
      : nonlinearEvolutionProblem(&p),
        timesDescription(times),
        keepOutputs(false) {
    this->completeInitialization();
  }  // end of Simulation

  Simulation::Simulation(Context &ctx,
                         PhysicalSystem &ps,
                         const Parameters &parameters)
      : physicalSystem(&ps),
        timesDescription(::mfem_mgis::getTimes(throwing, parameters)),
        keepOutputs(get_if(throwing, parameters, "KeepOutputs", false)) {
    this->treatParameters(ctx, parameters);
    this->completeInitialization();
  }  // end of Simulation

  Simulation::Simulation(Context &,
                         PhysicalSystem &ps,
                         const TimesDescription &times)
      : physicalSystem(&ps), timesDescription(times), keepOutputs(false) {
    this->completeInitialization();
  }  // end of Simulation

  Simulation::Simulation(Context &,
                         PhysicalSystem &ps,
                         const std::initializer_list<real> &times)
      : physicalSystem(&ps), timesDescription(times), keepOutputs(false) {
    this->completeInitialization();
  }  // end of Simulation

  void Simulation::treatParameters(Context &ctx, const Parameters &parameters) {
    auto validator = ParametersValidator{};
    for (const auto& [k, d] : Simulation::getParametersDescription()) {
      validator.add(k, d);
    }
    validator.validate(throwing, parameters);
    this->allowSubstepping =
        get_if<bool>(throwing, parameters, "AllowSubStepping", true);
    this->stopOnPostProcessingFailure = get_if<bool>(
        throwing, parameters, "StopOnPostProcessingFailure", false);
    this->independentTemporalSequences = get_if<bool>(
        throwing, parameters, "IndependentTemporalSequences", true);
    if (contains(parameters, "MinimalTimeIncrement")) {
      this->minimalTimeIncrement =
          get<real>(throwing, parameters, "MinimalTimeIncrement");
      if ((*(this->minimalTimeIncrement) < 0) ||
          (std::fpclassify(*(this->minimalTimeIncrement)) == FP_ZERO)) {
        raise("null or negative minimal time increment (" +
              std::to_string(*(this->minimalTimeIncrement)) + ")");
      }
    }
    if (contains(parameters, "MaximalTimeIncrement")) {
      this->maximalTimeIncrement =
          get<real>(throwing, parameters, "MaximalTimeIncrement");
      if ((*(this->maximalTimeIncrement) < 0) ||
          (std::fpclassify(*(this->maximalTimeIncrement)) == FP_ZERO)) {
        raise("negative maximal time increment (" +
              std::to_string(*(this->maximalTimeIncrement)) + ")");
      }
    }
    if ((isValid(this->minimalTimeIncrement)) &&
        (isValid(this->maximalTimeIncrement))) {
      if (*(this->minimalTimeIncrement) > *(this->maximalTimeIncrement)) {
        raise("minimal time increment (" +
              std::to_string(*(this->minimalTimeIncrement)) +
              ") is greater than maximal time increment (" +
              std::to_string(*(this->maximalTimeIncrement)) + ")");
      }
    }
    if (isValid(this->minimalTimeIncrement)) {
      const auto pe = this->timesDescription.end();
      auto p_bts = this->timesDescription.begin();
      auto p_ets = std::next(p_bts);
      while (p_ets != pe) {
        if (*p_ets - *p_bts < *(this->minimalTimeIncrement)) {
          raise("time sequence (" + std::to_string(*p_bts) + ", " +
                std::to_string(*p_ets) +
                ") is not compatible with the minimal time increment (" +
                std::to_string(*(this->minimalTimeIncrement)) + ")");
        }
        ++p_bts;
        ++p_ets;
      }
    }
    if (contains(parameters, "MaximumNumberOfFailuresPerTemporalSequence")) {
      this->maximumNumberOfFailuresPerTemporalSequence = get<size_type>(
          throwing, parameters, "MaximumNumberOfFailuresPerTemporalSequence");
      if (this->maximumNumberOfFailuresPerTemporalSequence < 1) {
        raise("invalid number of failures per temporal sequence (" +
              std::to_string(this->maximumNumberOfFailuresPerTemporalSequence) +
              ")");
      }
    }
    this->limitTimeIncrementIncrease =
        get_if<bool>(throwing, parameters, "LimitTimeIncrementIncrease", true);
    if (contains(parameters, "MaximalTimeIncrementRelativeIncrease")) {
      if (!this->limitTimeIncrementIncrease) {
        raise(
            "defining the 'MaximalTimeIncrementRelativeIncrease' parameter is "
            "meaningless if the 'LimitTimeIncrementIncrease' "
            "parameter is set to false");
      }
      this->maximalTimeIncrementRelativeIncrease = get<real>(
          throwing, parameters, "MaximalTimeIncrementRelativeIncrease");
      if (this->maximalTimeIncrementRelativeIncrease < 1) {
        raise(
            "the 'maximalTimeIncrementRelativeIncrease' parameter must be "
            "greater than 1");
      }
    }
    this->limitTimeIncrementDecrease =
        get_if<bool>(throwing, parameters, "LimitTimeIncrementDecrease", true);
    if (contains(parameters, "MaximalTimeIncrementRelativeDecrease")) {
      if (!this->limitTimeIncrementDecrease) {
        raise(
            "defining the 'MaximalTimeIncrementRelativeDecrease' parameter is "
            "meaningless if the 'LimitTimeIncrementDecrease' "
            "parameter is set to false");
      }
      this->maximalTimeIncrementRelativeDecrease = get<real>(
          throwing, parameters, "MaximalTimeIncrementRelativeDecrease");
      if (this->maximalTimeIncrementRelativeDecrease > 1) {
        raise(
            "the 'maximalTimeIncrementRelativeDecrease' parameter must be "
            "lower than 1");
      }
    }
    if (contains(parameters, "BalanceTimeIncrement")) {
      this->balanceTimeIncrements =
          get<bool>(throwing, parameters, "BalanceTimeIncrement");
    }
    if (contains(parameters, "TimeIncrementBalancer")) {
      if (!this->balanceTimeIncrements) {
        raise(
            "specifying a time increment balancer is meaningless if time "
            "increment balancing is disabled");
      }
      const auto [n, tbparams] = extractFactoryArgument(
          throwing,
          get<Parameters>(throwing, parameters, "TimeIncrementBalancer"));
      if (n != "Default") {
        raise("unsupported time increment balancer '" + n + "'");
      }
      auto validParameters = std::map<std::string, std::string>{
          {"MinimalRelativeRemainder",
           "value used to check if the rest of the time sequence is exactly "
           "the product of the proposed time step by an integer"},
          {"MaximalRelativeRemainder",
           "value used to decide if it is worth to balance the time steps"}};
      auto validator = ParametersValidator{}.add(validParameters);
      validator.validate(throwing, tbparams);
      if (contains(tbparams, "MinimalRelativeRemainder")) {
        this->minimalRelativeRemainder =
            get<real>(throwing, tbparams, "MinimalRelativeRemainder");
      }
      if (contains(tbparams, "MaximalRelativeRemainder")) {
        this->maximalRelativeRemainder =
            get<real>(throwing, tbparams, "MaximalRelativeRemainder");
      }
      auto checkBounds = [](const real r, const auto *const rn) {
        if (r >= 0.99999) {
          raise("the '" + std::string{rn} +
                "' relative remainder must be lower than 0.99999");
        }
        if (r <= 1.e-6) {
          raise("the '" + std::string{rn} +
                "' relative remainder must be greater than 1.e-6");
        }
      };
      checkBounds(this->minimalRelativeRemainder, "minimal");
      checkBounds(this->maximalRelativeRemainder, "maximal");
      if (this->maximalRelativeRemainder < this->minimalRelativeRemainder) {
        raise(
            "maximal relative remainder must be greater than the minimal one");
      }
    }
    if (contains(parameters, "TimeStepValidator")) {
      const auto [n, tsv] = extractFactoryArgument(
          throwing, get<Parameters>(throwing, parameters, "TimeStepValidator"));
      if (n != "Default") {
        raise("unsupported time validator '" + n + "'");
      }
      if (!tsv.empty()) {
        raise("no parameters expected for time validator '" + n + "'");
      }
    }
    if (contains(parameters, "TimeIncrementComputer")) {
      const auto [n, tic] = extractFactoryArgument(
          throwing,
          get<Parameters>(throwing, parameters, "TimeIncrementComputer"));
      if (n != "Default") {
        raise("unsupported time increment computer '" + n + "'");
      }
      if (!tic.empty()) {
        raise("no parameters expected for time increment computer '" + n + "'");
      }
    }
    if (contains(parameters, "ConvergenceFailureHandler")) {
      const auto [n, tic] = extractFactoryArgument(
          throwing,
          get<Parameters>(throwing, parameters, "ConvergenceFailureHandler"));
      if (n != "Default") {
        raise("unsupported convergence failure handler '" + n + "'");
      }
      if (!tic.empty()) {
        raise("no parameters expected for convergence failure handler '" + n +
              "'");
      }
    }
    if (contains(parameters, "MaximumNumberOfTimeSteps")) {
      this->maximumNumberOfTimeSteps =
          get<size_type>(throwing, parameters, "MaximumNumberOfTimeSteps");
      if (*(this->maximumNumberOfTimeSteps) < 1) {
        raise("invalid maximum number of time steps (" +
              std::to_string(*(this->maximumNumberOfTimeSteps)) + ")");
      }
    }
    if (contains(parameters, "NumberOfTimeStepsBetweenPostProcessings")) {
      this->numberOfTimeStepsBetweenPostProcessings = get<size_type>(
          throwing, parameters, "NumberOfTimeStepsBetweenPostProcessings");
      if (*(this->numberOfTimeStepsBetweenPostProcessings) < 1) {
        raise("invalid number of time steps between post-processings (" +
              std::to_string(*(this->numberOfTimeStepsBetweenPostProcessings)) +
              ")");
      }
    }
    if (contains(parameters, "TimeBetweenPostProcessings")) {
      this->timeBetweenPostProcessings =
          get<real>(throwing, parameters, "TimeBetweenPostProcessings");
      if (*(this->timeBetweenPostProcessings) <
          std::numeric_limits<real>::min()) {
        raise("invalid time between post-processings " +
              std::to_string(*(this->timeBetweenPostProcessings)));
      }
    }
    if (contains(parameters, "Monitors")) {
      for (const auto &m :
           get<std::vector<Parameter>>(throwing, parameters, "Monitors")) {
        const auto [n, mparams] =
            extractFactoryArgument(throwing, get<Parameters>(throwing, m));
        if (!this->addMonitor(ctx, n, mparams)) {
          raise(ctx.getErrorMessage());
        }
      }
    }
  }  // end of treatParameters

  void Simulation::completeInitialization() {
    if (this->timeStepValidator == nullptr) {
      this->timeStepValidator = std::make_shared<DefaultTimeStepValidator>();
    }
    if (this->timeIncrementComputers.empty()) {
      auto computer = std::make_shared<DefaultTimeIncrementComputer>();
      this->timeIncrementComputers.push_back(computer);
    }
    if (this->convergenceFailureHandler == nullptr) {
      this->convergenceFailureHandler =
          std::make_shared<DefaultConvergenceFailureHandler>();
    }
  }  // end of completeInitialization

  void Simulation::addInitializationTask(const InitializationTask &t) noexcept {
    this->addInitializationTask(
        std::to_string(this->initializationTasks.size()), t);
  }  // end of addInitializationTask

  void Simulation::addInitializationTask(const std::string &n,
                                         const InitializationTask &t) noexcept {
    this->initializationTasks.push_back({n, t});
  }  // end of addInitializationTask

  void Simulation::addPostProcessingTask(const PostProcessingTask &t) noexcept {
    this->addPostProcessingTask(
        std::to_string(this->postProcessingTasks.size()), t);
  }  // end of addPostProcessingTask

  void Simulation::addPostProcessingTask(const std::string &n,
                                         const PostProcessingTask &t) noexcept {
    this->postProcessingTasks.push_back({n, t});
  }  // end of addPostProcessingTask

  void Simulation::addTimeStepValidator(
      const ExternalTimeStepValidator &v) noexcept {
    this->timeStepValidator->addValidator(v);
  }  // end of addTimeStepValidator

  void Simulation::addTimeStepValidator(
      const std::string &n, const ExternalTimeStepValidator &v) noexcept {
    this->timeStepValidator->addValidator(n, v);
  }  // end of addTimeStepValidator

  bool Simulation::addMonitor(
      Context &ctx,
      const std::shared_ptr<AbstractSimulationMonitor> &m) noexcept {
    if (m.get() == nullptr) {
      return ctx.registerErrorMessage("invalid monitor");
    }
    this->monitors.push_back(m);
    return true;
  }  // end of addMonitor

  bool Simulation::addMonitor(Context &ctx,
                              std::string_view n,
                              const Parameters & /* params*/) noexcept {
    //     const auto &f = SimulationMonitorFactory::get();
    //     return this->addMonitor(
    //         ctx, f.create(ctx, std::string{n}, this->physicalSystem,
    //         params));
    return ctx.registerErrorMessage("unable to create monitor '" +
                                    std::string{n} + "'");
  }  // end of addMonitor

  bool Simulation::addTimeIncrementComputer(
      Context &ctx,
      const std::shared_ptr<AbstractTimeIncrementComputer> &m) noexcept {
    if (m.get() == nullptr) {
      return ctx.registerErrorMessage("invalid time increment computer");
    }
    this->timeIncrementComputers.push_back(m);
    return true;
  }  // end of addTimeIncrementComputer

  //   bool Simulation::addTimeIncrementComputer(Context &ctx,
  //                                             std::string_view n,
  //                                             const Parameters &params)
  //                                             noexcept {
  //     const auto &f = TimeIncrementComputerFactory::get();
  //     return this->addTimeIncrementComputer(
  //         ctx, f.create(ctx, std::string{n}, this->physicalSystem, params));
  //   }  // end of addTimeIncrementComputer

  std::pair<ExitStatus, std::optional<SimulationOutput>> Simulation::run(
      Context &ctx) noexcept {
    if (this->timesDescription.size() < 2) {
      std::ignore = ctx.registerErrorMessage(
          "invalid number of times defined for running a simulation");
      return {ExitStatus::unrecoverableError, {}};
    }
    auto s = ExitStatus{};
    auto state = SimulationRunState{};
    //
    auto updateAndSynchronize = [this, &s](const auto o) {
      s.update(o);
#ifdef MFEM_USE_MPI
      if (isValid(this->nonlinearEvolutionProblem)) {
        s = synchronize(s,
                        getMPICommunicator(*(this->nonlinearEvolutionProblem)));
      } else {
        s = synchronize(s, getMPICommunicator(*(this->physicalSystem)));
      }
#endif /* MFEM_USE_MPI */
    };
    //
    // see the synchronizeVerdict lambda of simulateOverATemporalSequence: a
    // verdict taken by a user callback may differ across processes and must
    // be reduced on every process before the branch is taken, else the
    // failing process desynchronises the collective sequence, see the A2
    // audit finding
    auto synchronizeVerdict = [this](auto& value) {
#ifdef MFEM_USE_MPI
      MPI_Comm comm = MPI_COMM_NULL;
      if (isValid(this->nonlinearEvolutionProblem)) {
        comm = getMPICommunicator(*(this->nonlinearEvolutionProblem));
      } else {
        comm = getMPICommunicator(*(this->physicalSystem));
      }
      if constexpr (std::is_same_v<std::decay_t<decltype(value)>, bool>) {
        value = isTrueOnAllProcesses(comm, value);
      } else {
        MPI_Allreduce(MPI_IN_PLACE, &value, 1,
                      mfem::MPITypeMap<real>::mpi_type, MPI_MIN, comm);
      }
#endif /* MFEM_USE_MPI */
    };
    // the time increment computers are initialized before the start of the
    // simulation, as documented by AbstractTimeIncrementComputer::initialize:
    // this hook was dead, see the A27 audit finding. All the computers are
    // initialized, even if one of them failed, and the verdict is synchronized
    // before the branch is taken: the failure may be local to a process
    auto initialized = true;
    for (auto& c : this->timeIncrementComputers) {
      if (!c->initialize(ctx)) {
        std::ignore = ctx.registerErrorMessage(
            "the initialization of a time increment computer failed");
        initialized = false;
      }
    }
    synchronizeVerdict(initialized);
    if (!initialized) {
      return {ExitStatus::unrecoverableError, {}};
    }
    //
    auto p_bts = this->timesDescription.begin();
    auto p_ets = std::next(p_bts);
    //
    // a task may add tasks: the loop is performed on a copy
    const auto tasks = this->initializationTasks;
    for (const auto &[n, t] : tasks) {
      updateAndSynchronize(invoke(ctx, t));
      if (!s.shallContinue()) {
        std::ignore =
            ctx.registerErrorMessage("initialization task '" + n + "' failed");
        return {s, {}};
      }
    }
    // the initial post-processings may fail on some processes only: the
    // failure is reduced on every process before the branch is taken, else
    // the failing process would desynchronise the collective sequence of the
    // time loop, see the A2 audit finding
    auto initialPostProcessingsSucceeded = true;
    if (isValid(this->nonlinearEvolutionProblem)) {
      if (!this->nonlinearEvolutionProblem->executeInitialPostProcessings(
              ctx, *p_bts)) {
        initialPostProcessingsSucceeded = false;
      }
    }
    if (isValid(this->physicalSystem)) {
      if (!this->physicalSystem->executeInitialPostProcessingTasks(ctx,
                                                                   *p_bts)) {
        initialPostProcessingsSucceeded = false;
      }
    }
    synchronizeVerdict(initialPostProcessingsSucceeded);
    if (!initialPostProcessingsSucceeded) {
      s = ExitStatus::unrecoverableError;
      return {s, {}};
    }
    // loop over the time sequences
    auto pdt = std::optional<real>{};
    auto pe = this->timesDescription.end();
    auto output = SimulationOutput{};
    if (this->keepOutputs) {
      output.replaceOrInsert("NumberOfTimeSteps", 0);
      output.replaceOrInsert("NumberOfSubSteps", 0);
      output.replaceOrInsert("TimeStepOutputs", std::vector<Parameter>{});
    }
    while (p_ets != pe) {
      if (this->independentTemporalSequences) {
        pdt = std::optional<real>{};
      }
      // if the simulation failed, t shall be equal to the the time at the
      // beginning of the failed time step
      auto t = real{*p_bts};
      // duration of the temporal sequence, used to detect its end
      const auto sdt = *p_ets - *p_bts;
      this->simulateOverATemporalSequence(ctx, s, output, state, t, pdt, *p_bts,
                                          *p_ets, std::next(p_ets) == pe);
      updateAndSynchronize(s);
      if (!s.shallContinue()) {
        // something went wrong, meaning that the last time step failed, we
        // update p_bts so that if the simulation is restarted, it does not
        // restart the whole temporal sequence
        *p_bts = t;
        return {s, {}};
      }
      // now we known that the last time step is successful,
      // but we don't known if we reached the end of the temporal sequence or if
      // we stopped because we reach the maximum number of time steps and we
      // must treat the corner case where the maximum of number of time steps
      // has been reached exactly when the temporal sequence was completed.
      //
      // on success, pdt shall have a value, so the next test is paranoïac
      ctx.assertOrTerminate(isValid(pdt),
                            "the last time increment has not been updated");
      // same criterion as in simulateOverATemporalSequence
      const auto completed = std::abs(*p_ets - t) <
                             sdt * 10 * std::numeric_limits<real>::epsilon();
      if (completed) {
        p_bts = this->timesDescription.erase(p_bts);
        p_ets = std::next(p_bts);
        pe = this->timesDescription.end();
      } else {
        // this case shall only happen if we reached the maximum number of time
        // steps
        ctx.assertOrTerminate(state.maximumNumberOfTimeStepsReached,
                              "internal error");
        *p_bts = t;
      }
      if (state.maximumNumberOfTimeStepsReached) {
        break;
      }
    }
    if (s.shallStop()) {
      return {s, {}};
    }
    return {s, output};
  }  // end of run

  std::optional<real> Simulation::getEndOfNextTimeStep(
      Context &ctx,
      const real,
      const real se,
      const real t,
      const std::optional<real> pdt) noexcept {
    // the time increment computers and the physical system are user callbacks:
    // they are run on every process, whatever the outcome, and their combined
    // status is synchronized, else a failing process would return while the
    // others continue into the collective reduction of the time increment,
    // see the A5 audit finding
    auto computersSucceeded = true;
    auto odt = std::optional<real>{};
    for (auto &c : this->timeIncrementComputers) {
      const auto nodt = c->getNextTimeIncrement(ctx, t, se);
      if (isInvalid(nodt)) {
        computersSucceeded = false;
        continue;
      }
      odt = isValid(odt) ? std::min(*odt, *nodt) : nodt;
    }
    auto physicalSystemSucceeded = true;
    if (isValid(this->physicalSystem)) {
      const auto odt2 = this->physicalSystem->getNextTimeIncrement(ctx, t, se);
      if (isInvalid(odt2)) {
        physicalSystemSucceeded = false;
      } else {
        odt = isValid(odt) ? std::min(*odt, *odt2) : odt2;
      }
    }
#ifdef MFEM_USE_MPI
    MPI_Comm comm = MPI_COMM_NULL;
    if (isValid(this->nonlinearEvolutionProblem)) {
      comm = getMPICommunicator(*(this->nonlinearEvolutionProblem));
    } else {
      comm = getMPICommunicator(*(this->physicalSystem));
    }
    computersSucceeded = isTrueOnAllProcesses(comm, computersSucceeded);
    physicalSystemSucceeded =
        isTrueOnAllProcesses(comm, physicalSystemSucceeded);
    if (computersSucceeded && physicalSystemSucceeded && isValid(odt)) {
      // the proposals may differ across processes, whereas the time step shall
      // be the same everywhere: the most conservative proposal is retained,
      // see the A5 audit finding
      auto dt = *odt;
      MPI_Allreduce(MPI_IN_PLACE, &dt, 1, mfem::MPITypeMap<real>::mpi_type,
                    MPI_MIN, comm);
      odt = dt;
    }
#endif /* MFEM_USE_MPI */
    if ((!computersSucceeded) || (!physicalSystemSucceeded) || isInvalid(odt)) {
      return {};
    }
    const auto dt_max = se - t;
    auto dt = std::min(*odt, dt_max);
    //
    if (isValid(pdt)) {
      if (this->limitTimeIncrementIncrease) {
        if (dt > *pdt) {
          const auto bound =
              (this->maximalTimeIncrementRelativeIncrease) * (*pdt);
          dt = std::min(dt, bound);
        }
      }
      if (this->limitTimeIncrementDecrease) {
        if (dt < *pdt) {
          const auto bound =
              (this->maximalTimeIncrementRelativeDecrease) * (*pdt);
          dt = std::min(std::max(dt, bound), dt_max);
        }
      }
    }
    //
    if (isValid(this->minimalTimeIncrement)) {
      if (dt < *(this->minimalTimeIncrement)) {
        return ctx.registerErrorMessage(
            "proposed time increment is lower than the minimal one "
            "(" +
            std::to_string(dt) + " < " +
            std::to_string(*(this->minimalTimeIncrement)) + ")");
      }
    }
    if (isValid(this->maximalTimeIncrement)) {
      if (dt > *(this->maximalTimeIncrement)) {
        dt = *(this->maximalTimeIncrement);
      }
    }
    // balance time increment
    if (this->balanceTimeIncrements) {
      const auto q = std::floor(dt_max / (dt));
      if (std::isfinite(q)) {
        const auto r = dt_max / (dt)-q;
        if (r < this->minimalRelativeRemainder) {
          // the remainder is very small, so we replace
          // the proposed time increment by dt_max / q
          if (q > std::numeric_limits<real>::min()) {
            dt = dt_max / q;
            // the maximal time increment shall not be exceeded, see the A12
            // audit finding: an additional time step is then used. An excess
            // due to round-off errors is accepted: truncating the time
            // increment would leave a spurious time step, whose size is a
            // round-off error, at the end of the temporal sequence
            const auto round_off = 10 * std::numeric_limits<real>::epsilon() *
                                   std::max(std::abs(t), std::abs(se));
            if (isValid(this->maximalTimeIncrement) &&
                (dt > *(this->maximalTimeIncrement) * (1 + real{1e-8}) +
                          round_off)) {
              dt = dt_max / (q + 1);
            }
          }
        } else if (r < this->maximalRelativeRemainder) {
          // we choose to balance the time increment
          dt = dt_max / (q + 1);
        } else {
          // the remainder is large enought so that
          // the last time step would be ok
        }
      }
    }
    // balancing may produce an increment lower than the bound applied above:
    // it is applied again, the user limits taking precedence over the
    // balancing, see the A12 audit finding
    if (isValid(pdt) && this->limitTimeIncrementDecrease && (dt < *pdt)) {
      const auto bound =
          (this->maximalTimeIncrementRelativeDecrease) * (*pdt);
      dt = std::min(std::max(dt, bound), dt_max);
    }
    if (std::fpclassify((t + dt) - t) == FP_ZERO) {
      return ctx.registerErrorMessage("proposed time increment is so small (" +
                                      std::to_string(dt) +
                                      ") that one can not distinguish "
                                      "the time at the end of the time step (" +
                                      std::to_string(t + dt) +
                                      ") and the time at the beginning of "
                                      "the time step (" +
                                      std::to_string(t) + ")");
    }
    //
    return t + dt;
  }  // end of getEndOfNextTimeStep

  void Simulation::simulateOverATemporalSequence(
      Context &ctx,
      ExitStatus &s,
      SimulationOutput &output,
      SimulationRunState &state,
      real &t,
      std::optional<real> &pdt,
      const real sb,
      const real se,
      const bool lastTemporalSequence) noexcept {
    // status of the last successful time step
    auto previousStatus = s;
    //
    auto updateAndSynchronize = [this, &s](const auto o) {
      s.update(o);
#ifdef MFEM_USE_MPI
      if (isValid(this->nonlinearEvolutionProblem)) {
        s = synchronize(s,
                        getMPICommunicator(*(this->nonlinearEvolutionProblem)));
      } else {
        s = synchronize(s, getMPICommunicator(*(this->physicalSystem)));
      }
#endif /* MFEM_USE_MPI */
    };
    //
    // the time step validator calls user lambdas, which may return different
    // verdicts on different processes, and the post-processing tasks may fail
    // on some processes only: these verdicts must be synchronized, else a
    // process rejecting the time step or failing to post-process would substep,
    // abort or warn while the others continue into collective solver calls,
    // see the M3 and M4 audit findings. Boolean values are reduced with a
    // logical and, real values with a minimum, so that the most conservative
    // recommendation is retained
    auto synchronizeVerdict = [this](auto& value) {
#ifdef MFEM_USE_MPI
      MPI_Comm comm = MPI_COMM_NULL;
      if (isValid(this->nonlinearEvolutionProblem)) {
        comm = getMPICommunicator(*(this->nonlinearEvolutionProblem));
      } else {
        comm = getMPICommunicator(*(this->physicalSystem));
      }
      if constexpr (std::is_same_v<std::decay_t<decltype(value)>, bool>) {
        value = isTrueOnAllProcesses(comm, value);
      } else {
        MPI_Allreduce(MPI_IN_PLACE, &value, 1,
                      mfem::MPITypeMap<real>::mpi_type, MPI_MIN, comm);
      }
#endif /* MFEM_USE_MPI */
    };
    //
    if (ctx.getVerbosityLevel() >= VerbosityLevel::verboseLevel1) {
      ctx.log() << "Computing time sequence from " << sb << " to " << se
                << std::endl;
    }
    // number of substeps
    auto nFailures = size_type{};
    // duration of the temporal sequence
    const auto sdt = se - sb;
    // beginning of the current time step
    t = sb;
    // end of the current time step
    auto ote = this->getEndOfNextTimeStep(ctx, sb, se, t, pdt);
    // the time increment computers are user callbacks: the failure is reduced
    // on every process before the branch is taken, else the failing process
    // would desynchronise the collective sequence, see the A2 audit finding
    auto oteIsValid = isValid(ote);
    synchronizeVerdict(oteIsValid);
    if (!oteIsValid) {
      s = ExitStatus::unrecoverableError;
      return;
    }
    //
    auto getTemporalSequenceDescription = [&sb, &se] {
      return "time sequence from " + std::to_string(sb) + " to " +
             std::to_string(se);
    };
    auto getTimeStepDescription = [&getTemporalSequenceDescription, &t, &ote] {
      return "time step from " + std::to_string(t) + " to " +
             std::to_string(*ote) + " in " + getTemporalSequenceDescription();
    };
    //
    auto prepareSubStepping = [this, &ctx, &s, &t, &ote, &updateAndSynchronize,
                               &previousStatus](const real dte) -> bool {
      //
      if (isInvalid(ote)) {
        s = ExitStatus::unrecoverableError;
        return ctx.registerErrorMessage("internal error");
      }
      if (!this->allowSubstepping) {
        s = ExitStatus::recoverableError;
        return ctx.registerErrorMessage("sub-stepping is not allowed");
      }
      if ((dte < 0) || (std::fpclassify(dte) == FP_ZERO)) {
        s = ExitStatus::recoverableError;
        return ctx.registerErrorMessage("invalid time increment proposal (" +
                                        std::to_string(dte) + ")");
      }
      if (t + dte > *ote) {
        s = ExitStatus::recoverableError;
        return ctx.registerErrorMessage(
            "new time increment proposal is greater than the previous "
            "one (" +
            std::to_string(dte) + " vs " + std::to_string(*ote - t) + ")");
      }
      //
      // the sub-step is floored at the relative-decrease bound only when the
      // bound is active, as in getEndOfNextTimeStep: flooring it unconditionally
      // could force a sub-step larger than the (synchronized) recommendation,
      // see the A22 audit finding
      auto dt = dte;
      if (this->limitTimeIncrementDecrease) {
        dt = std::max(dt,
                      (this->maximalTimeIncrementRelativeDecrease) * (*ote - t));
      }
      //
      if (isValid(this->minimalTimeIncrement)) {
        if (*(this->minimalTimeIncrement) > dt) {
          s = ExitStatus::recoverableError;
          return ctx.registerErrorMessage(
              "proposed time increment is lower than the minimal one (" +
              std::to_string(dt) + " < " +
              std::to_string(*(this->minimalTimeIncrement)) + ")");
        }
      }
      ote = t + dt;
      // restoring the previous status
      s = previousStatus;
      //
      if (isValid(this->nonlinearEvolutionProblem)) {
        updateAndSynchronize(this->nonlinearEvolutionProblem->revert(ctx));
        return s.shallContinue() ? true : false;
      }
      if (isValid(this->physicalSystem)) {
        updateAndSynchronize(this->physicalSystem->revert(ctx));
        return s.shallContinue() ? true : false;
      }
      return true;
    };
    //
    auto reportMaximumFailureReached = [&ctx, &s, &t,
                                        getTemporalSequenceDescription]() {
      s = ctx.registerErrorMessage(
          "maximum number of failures or time step rejections "
          "reached at "
          "time " +
          std::to_string(t) + " in " + getTemporalSequenceDescription());
    };
    // loop until the end of the temporal sequence
    auto stop = false;
    while (!stop) {
      // saving the previous status
      previousStatus = s;
      if (!((std::abs(sb - t) <
             sdt * 10 * std::numeric_limits<real>::epsilon()) &&
            (std::abs(se - *ote) <
             sdt * 10 * std::numeric_limits<real>::epsilon()))) {
        // the time step does not convert the whole temporal sequence
        if (ctx.getVerbosityLevel() >= VerbosityLevel::verboseLevel1) {
          ctx.log() << "Computing " << getTimeStepDescription() << std::endl;
        }
      }
      auto ts = TimeStep{.begin = t, .end = *ote, .dt = *ote - t};
      updateAndSynchronize(this->simulateOverATimeStep(ctx, output, state, ts));
      if (s == ExitStatus::unrecoverableError) {
        std::ignore = ctx.registerErrorMessage(
            "unrecoverable error returned, no substepping");
        return;
      }
      // resolution did not succeed, calling the convergence failure
      // handler
      if (s == ExitStatus::recoverableError) {
        if (this->keepOutputs) {
          const auto onumberOfSubSteps =
              get<size_type>(ctx, output, "NumberOfSubSteps");
          updateAndSynchronize(isValid(onumberOfSubSteps));
          if (s == ExitStatus::unrecoverableError) {
            return;
          }
          output.replaceOrInsert("NumberOfSubSteps", *onumberOfSubSteps + 1);
        }
        ++nFailures;
        if (nFailures == this->maximumNumberOfFailuresPerTemporalSequence) {
          reportMaximumFailureReached();
          return;
        }
        // description of the failed time step, before the sub stepping
        // changes its end
        const auto failed_time_step = getTimeStepDescription();
        auto odt =
            this->convergenceFailureHandler->getNewTimeIncrement(ctx, *ote - t);
        // the convergence failure handler is a user callback: its failure is
        // reduced on every process before the branch is taken, else the
        // failing process would desynchronise the collective sequence, see
        // the A2 audit finding
        auto odtIsValid = isValid(odt);
        synchronizeVerdict(odtIsValid);
        if (!odtIsValid) {
          s = ctx.registerErrorMessage(
              "computation of the new time increment by the convergence "
              "failure handler failed");
          return;
        }
        if (!prepareSubStepping(*odt)) {
          s = ctx.registerErrorMessage(
              "operations performed to prepare a sub stepping failed");
          return;
        }
        // flushing the error message
        std::ignore = ctx.registerErrorMessage(
            "The coupling scheme did not converge for the " + failed_time_step);
        const auto msg = ctx.getErrorMessage();
        if (ctx.getVerbosityLevel() >= VerbosityLevel::verboseLevel1) {
          ctx.log() << msg << std::endl;
        }
        // restoring the previous status
        s = previousStatus;
        continue;
      }
      // validate the time step: the verdicts of the external validators are
      // user callbacks and may differ across processes, see
      // synchronizeVerdict
      auto r = this->timeStepValidator->validate(ctx);
      auto validCall = isValid(r);
      synchronizeVerdict(validCall);
      if (!validCall) {
        s = ctx.registerErrorMessage("The time step validator failed for the " +
                                     getTimeStepDescription());
        return;
      }
      // the validity of the time step and its recommended increment are
      // synchronized: a time step rejected on one process shall be rejected
      // everywhere, with the most conservative recommended increment
      synchronizeVerdict(r->isValid);
      synchronizeVerdict(r->recommendedTimeIncrement);
      if (!r->isValid) {
        ++nFailures;
        if (nFailures == this->maximumNumberOfFailuresPerTemporalSequence) {
          reportMaximumFailureReached();
          return;
        }
        // flushing the error message
        if (ctx.getVerbosityLevel() >= VerbosityLevel::verboseLevel1) {
          ctx.log() << "The coupling scheme converged for the "
                    << getTimeStepDescription()
                    << ", but this solution was rejected ";
          if (r->reasons.empty()) {
            ctx.log() << "(unspecified reason)";
          } else if (r->reasons.size() == 1) {
            ctx.log() << "for the following reason: " << r->reasons[0];
          } else {
            ctx.log() << "for the following reasons:";
            for (const auto &reason : r->reasons) {
              ctx.log() << "\n- " << reason;
            }
          }
          ctx.log() << std::endl;
        }
        // an external validator may reject the time step without recommending
        // a time increment: the default value (real::max()) is ignored, as
        // well as a recommendation greater than the failed time step, and the
        // time step is halved, see the M5 audit finding
        auto dte = r->recommendedTimeIncrement;
        if ((!(dte > real{})) || (dte >= *ote - t)) {
          dte = (*ote - t) / real{2};
        }
        if (!prepareSubStepping(dte)) {
          return;
        }
        // restoring the previous status
        s = previousStatus;
        continue;
      }
      // the time step if valid:
      ++(state.numberOfTimeSteps);
      if (isValid(this->maximumNumberOfTimeSteps)) {
        state.maximumNumberOfTimeStepsReached =
            (state.numberOfTimeSteps >= *(this->maximumNumberOfTimeSteps));
      }
      // - here we test if we are at the end of the temporal sequence
      state.timeSinceLastPostProcessing += *ote - t;
      stop =
          std::abs(se - *ote) < sdt * 10 * std::numeric_limits<real>::epsilon();
      auto explicitMarkedPostProcessingTime = stop;
      if (isValid(this->numberOfTimeStepsBetweenPostProcessings)) {
        explicitMarkedPostProcessingTime =
            explicitMarkedPostProcessingTime ||
            ((state.numberOfTimeSteps %
              (*(this->numberOfTimeStepsBetweenPostProcessings))) == 0);
      }
      if (isValid(this->timeBetweenPostProcessings)) {
        if (state.timeSinceLastPostProcessing >
            *(this->timeBetweenPostProcessings)) {
          explicitMarkedPostProcessingTime = true;
          state.timeSinceLastPostProcessing = real{};
        }
      }
      // executing post-processing tasks
      auto postProcessingsSucceeded = true;
      if (isValid(this->nonlinearEvolutionProblem)) {
        if (!this->nonlinearEvolutionProblem->executePostProcessings(
                ctx, t, *ote - t)) {
          postProcessingsSucceeded = false;
        }
      }
      if (isValid(this->physicalSystem)) {
        if (!this->physicalSystem->executePostProcessingTasks(
                ctx, ts, explicitMarkedPostProcessingTime)) {
          postProcessingsSucceeded = false;
        }
      }
      // the post-processing tasks may fail on some processes only, e.g. on an
      // I/O failure: the verdict is synchronized, else the failing process
      // would stop or warn while the others continue, see the M4 audit finding
      synchronizeVerdict(postProcessingsSucceeded);
      if (!postProcessingsSucceeded) {
        if (this->stopOnPostProcessingFailure) {
          s = ctx.registerErrorMessage(
              "The post-processing tasks failed for the " +
              getTimeStepDescription());
          return;
        }
        ctx.warning("The post-processing tasks failed for the ",
                    getTimeStepDescription(), ": ", ctx.getErrorMessage());
      }
      // a task may add tasks: the loop is performed on a copy
      const auto tasks = this->postProcessingTasks;
      for (const auto &[n, pt] : tasks) {
        updateAndSynchronize(invoke(ctx, pt));
        if (!s.shallContinue()) {
          std::ignore = ctx.registerErrorMessage("post-processing task '" + n +
                                                 "' failed");
          return;
        }
      }
      // executing monitors
      for (auto &m : this->monitors) {
        updateAndSynchronize(m->execute(ctx, output, lastTemporalSequence));
        if (!s.shallContinue()) {
          std::ignore = ctx.registerErrorMessage("calling a monitor failed");
          s = ExitStatus::unrecoverableError;
          return;
        }
      }
      // updating the nonlinear evolution problem and the physical system
      if (isValid(this->nonlinearEvolutionProblem)) {
        updateAndSynchronize(this->nonlinearEvolutionProblem->update(ctx));
        if (!s.shallContinue()) {
          return;
        }
      }
      if (isValid(this->physicalSystem)) {
        updateAndSynchronize(this->physicalSystem->update(ctx));
        if (!s.shallContinue()) {
          return;
        }
      }
      // updating the previous status
      previousStatus = s;
      // updating the current time and compute the next time step, if required
      pdt = *ote - t;
      t = *ote;
      if (state.maximumNumberOfTimeStepsReached) {
        return;
      }
      if (!stop) {
        ote = this->getEndOfNextTimeStep(ctx, sb, se, t, pdt);
        // see the first call to getEndOfNextTimeStep above: the failure is
        // reduced on every process before the branch is taken, see the A2
        // audit finding
        auto oteIsValid = isValid(ote);
        synchronizeVerdict(oteIsValid);
        if (!oteIsValid) {
          s = ExitStatus::unrecoverableError;
          return;
        }
      }
    }
  }  // end of simulateOverATemporalSequence

  ExitStatus Simulation::simulateOverATimeStep(Context &ctx,
                                               SimulationOutput &output,
                                               SimulationRunState &,
                                               const TimeStep &ts) noexcept {
    //
    auto s = ExitStatus{};
    auto updateAndSynchronize = [this, &s](const auto o) {
      s.update(o);
#ifdef MFEM_USE_MPI
      if (isValid(this->nonlinearEvolutionProblem)) {
        s = synchronize(s,
                        getMPICommunicator(*(this->nonlinearEvolutionProblem)));
      } else {
        s = synchronize(s, getMPICommunicator(*(this->physicalSystem)));
      }
#endif /* MFEM_USE_MPI */
    };
    //
    if (ctx.getVerbosityLevel() >= VerbosityLevel::verboseLevel0) {
      ctx.log() << "Computing next state from time " << ts.begin << " to "
                << ts.end << std::endl;
    }
    if (isValid(this->physicalSystem)) {
      updateAndSynchronize(
          this->physicalSystem->updateLoadingsAtTheBeginningOfTheTimeStep(ctx,
                                                                          ts));
      if (!s.shallContinue()) {
        std::ignore = ctx.registerErrorMessage(
            "updating loading at the beginning of the time step failed");
        return s;
      }
      updateAndSynchronize(
          this->physicalSystem
              ->performInitializationTasksAtTheBeginningOfTheTimeStep(ctx, ts));
      if (!s.shallContinue()) {
        std::ignore = ctx.registerErrorMessage(
            "performing initialization tasks at the beginning of the time step "
            "failed");
        return s;
      }
    }
    // computing the next time step
    const auto r = [this, &ctx, &ts]()
        -> std::pair<ExitStatus, std::optional<ComputeNextStateOutput>> {
      if (isValid(this->nonlinearEvolutionProblem)) {
        const auto routput =
            this->nonlinearEvolutionProblem->solve(ctx, ts.begin, ts.dt);
        if (isInvalid(routput)) {
          /* a failure that does not stem from a convergence issue cannot be
           * recovered by reducing the time increment */
          const auto failure = routput.convergenceFailure
                                   ? ExitStatus::recoverableError
                                   : ExitStatus::unrecoverableError;
          return {failure, {}};
        }
        return {ExitStatus::success, convertToComputeNextStateOutput(routput)};
      }
      if (isValid(this->physicalSystem)) {
        return this->physicalSystem->computeNextState(ctx, ts);
      }
      return {ExitStatus::success, ComputeNextStateOutput{}};
    }();
    updateAndSynchronize(r.first);
    if (!s.shallContinue()) {
      if (isValid(this->physicalSystem)) {
        std::ignore = ctx.registerErrorMessage(
            "finding the next state of the physical system failed");
      } else {
        std::ignore = ctx.registerErrorMessage(
            "resolution of the non linear problem failed");
      }
      return s;
    }
    for (auto &c : this->timeIncrementComputers) {
      if (!c->prepareNextTimeStep(ctx)) {
        return ExitStatus::unrecoverableError;
      }
    }
    if (this->keepOutputs) {
      auto timeStepOutput = Parameters{};
      timeStepOutput.replaceOrInsert("BeginningOfTimeStep", ts.begin);
      timeStepOutput.replaceOrInsert("EndOfTimeStep", ts.end);
      if (isValid(r.second)) {
        timeStepOutput.replaceOrInsert("ComputeNextStateOutput", *(r.second));
      }
      const auto onumberOfTimeSteps =
          get<size_type>(ctx, output, "NumberOfTimeSteps");
      auto ots = [&output, &ctx]() -> std::optional<std::vector<Parameter>> {
        const auto oout =
            get<std::vector<Parameter>>(ctx, output, "TimeStepOutputs");
        if (isInvalid(oout)) {
          return {};
        }
        return *oout;
      }();
      updateAndSynchronize(isValid(onumberOfTimeSteps) && isValid(ots));
      if (!s.shallContinue()) {
        std::ignore = ctx.registerErrorMessage(
            "internal error, can't retrieve the number of time steps or the "
            "time step outputs in the outputs");
        return s;
      }
      ots->push_back(timeStepOutput);
      output.replaceOrInsert("NumberOfTimeSteps", *onumberOfTimeSteps + 1);
      output.replaceOrInsert("TimeStepOutputs", *ots);
    }
    return s;
  }  // end of simulateOverATimeStep

  bool Simulation::setMaximumNumberOfTimeSteps(Context &ctx,
                                               const size_type n) noexcept {
    if (n < 1) {
      return ctx.registerErrorMessage("invalid maximum number of time step (" +
                                      std::to_string(n) + ")");
    }
    this->maximumNumberOfTimeSteps = n;
    return true;
  }  // end of setMaximumNumberOfTimeSteps

  void Simulation::unsetMaximumNumberOfTimeSteps() noexcept {
    this->maximumNumberOfTimeSteps.reset();
  }

  bool Simulation::setNumberOfTimeStepsBetweenPostProcessings(
      Context &ctx, const size_type n) noexcept {
    if (n < 1) {
      return ctx.registerErrorMessage("invalid post-processing periodicity (" +
                                      std::to_string(n) + ")");
    }
    this->numberOfTimeStepsBetweenPostProcessings = n;
    return true;
  }  // end of setNumberOfTimeStepsBetweenPostProcessings

  void Simulation::unsetNumberOfTimeStepsBetweenPostProcessings() noexcept {
    this->numberOfTimeStepsBetweenPostProcessings.reset();
  }

  bool Simulation::setTimeBetweenPostProcessings(Context &ctx,
                                                 const real dt) noexcept {
    if (dt < std::numeric_limits<real>::min()) {
      return ctx.registerErrorMessage("invalid time between post-processing (" +
                                      std::to_string(dt) + ")");
    }
    this->timeBetweenPostProcessings = dt;
    return true;
  }  // end of setTimeBetweenPostProcessings

  void Simulation::unsetTimeBetweenPostProcessings() noexcept {
    this->timeBetweenPostProcessings.reset();
  }

  const Simulation::TimesDescription &Simulation::getTimes() const noexcept {
    return this->timesDescription;
  }

  // static std::pair<size_type, const ResourcesUsageReport *>
  // findSimulationReport(const size_type depth, const
  // std::vector<ResourcesUsageReport> &profilings) noexcept
  // {
  //   for (const auto &p : profilings) {
  //     if (p.getLabel() == "simulation::run") {
  //       return {depth, &p};
  //     }
  //   }
  //   auto mindepth   = depth;
  //   auto *profiling = static_cast<const ResourcesUsageReport *>(nullptr);
  //   for (const auto &p : profilings) {
  //     const auto [d, ptr] = findSimulationReport(depth + 1, p.profilings);
  //     if (ptr != nullptr) {
  //       if (profiling == nullptr) {
  //         mindepth  = d;
  //         profiling = ptr;
  //       }
  //       else if (d < mindepth) {
  //         mindepth  = d;
  //         profiling = ptr;
  //       }
  //     }
  //   }
  //   return {mindepth, profiling};
  // }    // end of findSimulationReport
  //
  // std::optional<const ResourcesUsageReport *> findSimulationReport(const
  // std::vector<ResourcesUsageReport> &profilings) noexcept
  // {
  //   const auto r = findSimulationReport(0, profilings);
  //   if (r.second == nullptr) {
  //     return {};
  //   }
  //   return r.second;
  // }    // end of findSimulationReport

}  // end of namespace mfem_mgis
