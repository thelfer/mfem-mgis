/*!
 * \file   src/CouplingSchemeBase.cxx
 * \brief  This file implements the `CouplingSchemeBase` class
 * \date   05/12/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/AbstractModel.hxx"
#include "MFEMMGIS/NonLinearModel.hxx"
#include "MFEMMGIS/CouplingSchemeBase.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  std::map<std::string, std::string>
  CouplingSchemeBase::getParametersDescription() noexcept {
    return getCouplingItemParametersDescription();
  }  // end of getParametersDescription

  CouplingSchemeBase::ContextState CouplingSchemeBase::update(
      Context &ctx, AbstractCouplingItem &m) noexcept {
    ContextState s;
    s.verbosity_level = ctx.getVerbosityLevel();
    s.log_stream = ctx.getLogStreamPointer();
    auto log = m.getLogStreamPointer();
    if (log.get() != nullptr) {
      ctx.setLogStream(log);
    }
    const auto l = m.getVerbosityLevel();
    // only update the verbosity if the coupling item is more verbose
    if (l >= ctx.getVerbosityLevel()) {
      ctx.setVerbosityLevel(l);
    }
    return s;
  }  // end of update

  void CouplingSchemeBase::restore(Context &ctx,
                                   const ContextState &s) noexcept {
    ctx.setVerbosityLevel(s.verbosity_level);
    ctx.setLogStream(s.log_stream);
  }  // end of restore

  CouplingSchemeBase::CouplingSchemeBase(Context &,
                                         const FiniteElementSpacesManager &m)
      noexcept
      : fespaces_manager(m) {}

  CouplingSchemeBase::CouplingSchemeBase(Context &ctx,
                                         const FiniteElementSpacesManager &m,
                                         const Parameters &parameters)
      : fespaces_manager(m) {
    auto or_raise = ctx.getThrowingFailureHandler();
    auto validator = ParametersValidator{};
    for (const auto& [k, d] : CouplingSchemeBase::getParametersDescription()) {
      validator.add(k, d);
    }
    validator.validate(ctx, parameters) | or_raise;

    handleCouplingItemParameters(ctx, *this, parameters) | or_raise;
  }  // end of CouplingSchemeBase

  MeshDiscretization CouplingSchemeBase::getMeshDiscretization() const {
    return this->fespaces_manager.getMeshDiscretization();
  }  // end of getMeshDiscretization

  FiniteElementSpacesManager CouplingSchemeBase::getFiniteElementSpacesManager()
      const {
    return this->fespaces_manager;
  }  // end of getFiniteElementSpacesManager

  void CouplingSchemeBase::setName(std::string_view n) noexcept {
    this->name = n;
  }

  std::vector<std::string> CouplingSchemeBase::getLocations() const noexcept {
    return {};
  }  // end of getMeshSetsNames

  VerbosityLevel CouplingSchemeBase::getVerbosityLevel() const noexcept {
    if (isValid(this->verbosity_level)) {
      return *(this->verbosity_level);
    }
    return ::mfem_mgis::getDefaultVerbosityLevel();
  }  // end of getVerbosityLevel

  void CouplingSchemeBase::setVerbosityLevel(const VerbosityLevel l) noexcept {
    this->verbosity_level = l;
  }  // end of setVerbosityLevel

  void CouplingSchemeBase::setLogStream(
      std::shared_ptr<std::ostream> l) noexcept {
    this->log_stream = l;
  }  // end of setLogStream

  std::shared_ptr<std::ostream>
  CouplingSchemeBase::getLogStreamPointer() noexcept {
    return this->log_stream;
  }  // end of getLogStreamPointer

  std::vector<const Provider *> CouplingSchemeBase::getProviders() noexcept {
    std::vector<const Provider *> providers;
    for (const auto &i : this->items) {
      if (auto p = std::dynamic_pointer_cast<Provider>(i); isValid(p)) {
        providers.push_back(p.get());
      }
      if (auto p = std::dynamic_pointer_cast<AbstractCouplingScheme>(i);
          isValid(p)) {
        const auto nproviders = p->getProviders();
        providers.insert(providers.end(), nproviders.begin(), nproviders.end());
      }
    }
    return providers;
  }  // end of getProviders

  bool CouplingSchemeBase::addCouplingItem(
      Context &ctx, std::shared_ptr<AbstractCouplingItem> i) noexcept {
    if (i.get() == nullptr) {
      return ctx.registerErrorMessage("invalid coupling item");
    }
    /* getMeshDiscretization is not noexcept: a python override may raise.
     * The exception is registered in the context instead of crossing the
     * noexcept boundary, which would terminate the process */
    try {
      if (i->getMeshDiscretization() !=
          this->fespaces_manager.getMeshDiscretization()) {
        return ctx.registerErrorMessage("inconsistent meshes");
      }
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(ctx);
      return false;
    }
    this->items.push_back(i);
    return true;
  }

  bool CouplingSchemeBase::addModel(Context &ctx,
                                    std::shared_ptr<AbstractModel> m) noexcept {
    if (m.get() == nullptr) {
      return ctx.registerErrorMessage("invalid model");
    }
    return this->addCouplingItem(ctx, m);
  }  // end of addModel

  bool CouplingSchemeBase::addModel(
      Context &ctx, std::shared_ptr<NonLinearEvolutionProblem> m) noexcept {
    if (m.get() == nullptr) {
      return ctx.registerErrorMessage("invalid non linear evolution problem");
    }
    auto wrapper = make_shared<NonLinearModel>(ctx, m);
    return this->addCouplingItem(ctx, wrapper);
  }  // end of addModel

  bool CouplingSchemeBase::checkCompatibility(
      Context &ctx, const FiniteElementSpacesManager &manager) const noexcept {
    for (const auto &i : this->items) {
      if (!i->checkCompatibility(ctx, manager)) {
        return false;
      }
    }
    return true;
  }  // end of checkCompatibility

  bool CouplingSchemeBase::performInitializationTasksAtTheBeginningOfTheTimeStep(
      Context &ctx, const TimeStep &ts) noexcept {
    auto profiler =
        ctx.startNewProfiling("CouplingSchemeBase::performInitializationTasks",
                              ctx.isProfilingEnabled());

    for (const auto &i : this->items) {
      auto cs = update(ctx, *i);
      ctx.log(verboseLevel2,
              "* calling performInitializationTasksAtTheBeginningOfTheTimeStep "
              "for '" +
                  getShortDescription(*i) + "'");
      const auto s =
          i->performInitializationTasksAtTheBeginningOfTheTimeStep(ctx, ts);
      restore(ctx, cs);
      if (!s) {
        ctx.debug(
            "* performInitializationTasksAtTheBeginningOfTheTimeStep failed for "
            "'" +
            getShortDescription(*i) + "'");
        return false;
      }
    }
    return true;
  }  // end of performInitializationTasksAtTheBeginningOfTheTimeStep

  bool CouplingSchemeBase::executeInitialPostProcessingTasks(
      Context &ctx, const real t) noexcept {
    auto success = true;
    for (const auto &i : this->items) {
      auto cs = update(ctx, *i);
      ctx.log(verboseLevel2,
              "* calling executeInitialPostProcessingTasks for '" +
                  getShortDescription(*i) + "'");
      auto r = i->executeInitialPostProcessingTasks(ctx, t);
      restore(ctx, cs);
      if (!r) {
        ctx.debug("* executeInitialPostProcessingTasks failed for '" +
                  getShortDescription(*i) + "'");
        success = false;
      }
    }
    return success;
  }  // end of executeInitialPostProcessingTasks

  std::optional<real> CouplingSchemeBase::getNextTimeIncrement(
      Context &ctx, const real t, const real te) const noexcept {
    auto dt = te - t;
    for (const auto &i : this->items) {
      auto cs = update(ctx, *i);
      const auto odt = i->getNextTimeIncrement(ctx, t, te);
      restore(ctx, cs);
      if (isInvalid(odt)) {
        ctx.debug("* computing the next time increment failed for '" +
                  getShortDescription(*i) + "'");
        return {};
      }
      dt = std::min(dt, *odt);
    }
    return dt;
  }  // end of getNextTimeIncrement

  bool CouplingSchemeBase::executePostProcessingTasks(Context &ctx,
                                                      const TimeStep &ts,
                                                      const bool b) noexcept {
    auto success = true;
    for (const auto &i : this->items) {
      auto cs = update(ctx, *i);
      ctx.log(verboseLevel2, "* calling executePostProcessingTasks for '" +
                                 getShortDescription(*i) + "'");
      auto r = i->executePostProcessingTasks(ctx, ts, b);
      restore(ctx, cs);
      if (!r) {
        ctx.debug("* executePostProcessingTasks failed for '" +
                  getShortDescription(*i) + "'");
        success = false;
      }
    }
    return success;
  }  // end of executePostProcessingTasks

  bool CouplingSchemeBase::update(Context &ctx) noexcept {
    for (const auto &i : this->items) {
      auto cs = update(ctx, *i);
      const auto r = i->update(ctx);
      restore(ctx, cs);
      if (!r) {
        return false;
      }
    }
    return true;
  }  // end of update

  bool CouplingSchemeBase::revert(Context &ctx) noexcept {
    for (const auto &i : this->items) {
      auto cs = update(ctx, *i);
      const auto r = i->revert(ctx);
      restore(ctx, cs);
      if (!r) {
        return false;
      }
    }
    return true;
  }  // end of revert

  std::string CouplingSchemeBase::getCouplingItemsDescription() const noexcept {
    if (this->items.empty()) {
      return {};
    }
    auto d =
        std::string{"This coupling scheme contains the following items:\n"};
    for (const auto &i : this->items) {
      Context ctx;
      const auto od = i->describe(ctx, false, {});
      if (isInvalid(od)) {
        d += "\n- invalid description";
      } else {
        d += "\n- " + *od;
      }
    }
    return d;
  }  // end of getCouplingItemsDescription

  CouplingSchemeBase::~CouplingSchemeBase() noexcept = default;

}  // namespace mfem_mgis
