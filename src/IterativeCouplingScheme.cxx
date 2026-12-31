/*!
 * \file   src/IterativeCouplingScheme.cxx
 * \brief  This file implements the `IterativeCouplingScheme` class
 * \date   05/12/2022
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MGIS/Profiling.hxx"
#include "MFEMMGIS/MPI.hxx"
#include "MFEMMGIS/Profiler.hxx"
#include "MFEMMGIS/MeshDiscretization.hxx"
#include "MFEMMGIS/AbstractCouplingSchemeConvergenceCriterion.hxx"
#include "MFEMMGIS/IterativeCouplingScheme.hxx"
#include "MFEMMGIS/Utilities/ParametersValidator.hxx"

namespace mfem_mgis {

  std::string IterativeCouplingScheme::getDescription() noexcept {
    return {
        "A coupling scheme which calls each coupling items "
        "until some convergence criteria are satisfied"};
  }  // end of  getDescription

  std::map<std::string, std::string>
  IterativeCouplingScheme::getParametersDescription() noexcept {
    auto d = CouplingSchemeBase::getParametersDescription();
    return {};
  }  // end of getParametersDescription

  IterativeCouplingScheme::IterativeCouplingScheme(
      Context &ctx, const FiniteElementSpacesManager &m)
      : CouplingSchemeBase(ctx, m) {}  // end of IterativeCouplingScheme

  bool IterativeCouplingScheme::setMaximumNumberOfIterations(
      Context &ctx, const size_type n) noexcept {
    if (n < 1) {
      return ctx.registerErrorMessage("invalid number of iterations");
    }
    this->maximum_number_of_iterations = n;
    return true;
  }  // end of setMaximumNumberOfIterations

  bool IterativeCouplingScheme::addConvergenceCriterion(
      Context &ctx,
      std::shared_ptr<AbstractCouplingSchemeConvergenceCriterion> c) noexcept {
    if (c.get() == nullptr) {
      return ctx.registerErrorMessage("invalid criteria");
    }
    this->convergence_criteria.push_back(c);
    return true;
  }  // end of addConvergenceCriterion

  std::string IterativeCouplingScheme::getName() const noexcept {
    return this->name.value_or("IterativeCouplingScheme");
  }  // end of getName

  std::optional<std::string> IterativeCouplingScheme::describe(
      Context &ctx, const bool b, const Parameters &parameters) const noexcept {
    auto validator = ParametersValidator{}
                         .add("ShortDescription", "short description")
                         .add("NumericalParameters",
                              "list of numerical parameters")
                         .add("CouplingItems", "list of coupling items");
    if (!validator.validate(ctx, parameters)) {
      return {};
    }
    const auto osd = get_if<bool>(ctx, parameters, "ShortDescription", true);
    const auto onps = get_if<bool>(ctx, parameters, "NumericalParameters", b);
    const auto ocis = get_if<bool>(ctx, parameters, "CouplingItems", b);
    if (isInvalid(osd) || isInvalid(onps) || isInvalid(ocis)) {
      return {};
    }
    auto d = std::string{};
    if (*osd) {
      d += "The '" + this->getName() + "' coupling scheme: ";
      d += IterativeCouplingScheme::getDescription();
    }
    if (*onps) {
      if (!d.empty()) {
        d += "\n\n";
      }
      d += "The maximum number of iterations per call has been fixed to ";
      d += std::to_string(this->maximum_number_of_iterations) + ".";
    }
    if (*ocis) {
      const auto cid = this->getCouplingItemsDescription();
      if (!cid.empty()) {
        if (!d.empty()) {
          d += "\n\n";
        }
        d += cid;
      }
    }
    return d;
  }  // end of describe

  bool
  IterativeCouplingScheme::performInitializationTasksAtTheBeginningOfTheTimeStep(
      Context &ctx, const TimeStep &ts) noexcept {
    const auto r = CouplingSchemeBase::
        performInitializationTasksAtTheBeginningOfTheTimeStep(ctx, ts);
    if (!r) {
      return false;
    }
    for (const auto &c : this->convergence_criteria) {
      const auto r2 =
          c->performInitializationTasksAtTheBeginningOfTheTimeStep(ctx, ts);
      if (!r2) {
        ctx.debug(
            "* performInitializationTasksAtTheBeginningOfTheTimeStep failed for "
            "convergence criterion");
        return false;
      }
    }
    return true;
  }

  std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
  IterativeCouplingScheme::computeNextState(Context &ctx,
                                            const TimeStep &ts) noexcept {
    auto profiler_global = ctx.startNewProfiling(
        "IterativeCouplingScheme::computeNextState", ctx.isProfilingEnabled());

    if (this->convergence_criteria.empty()) {
      std::ignore =
          ctx.registerErrorMessage("no convergence criterion defined");
      return {ExitStatus::unrecoverableError, {}};
    }
    if (this->maximum_number_of_iterations <= 0) {
      std::ignore =
          ctx.registerErrorMessage("invalid maximum number of iterations");
      return {ExitStatus::unrecoverableError, {}};
    }
    const auto mesh = this->getMeshDiscretization();
    auto status = ExitStatus{};
    auto iterationsOutputs = std::vector<Parameter>{};
    for (size_type i = 0; i != this->maximum_number_of_iterations; ++i) {
      status = ExitStatus{};  // only the last iteration matters
      auto iterationOutputs = std::vector<Parameter>{};
      ctx.log(verboseLevel2, "* iteration " + std::to_string(i) +
                                 " of the iterative coupling scheme");
      for (const auto &m : this->items) {
        auto profiler_item =
            ctx.startNewProfiling(m->getName(), ctx.isProfilingEnabled());
        ctx.log(verboseLevel2, "* calling computeNextState for '" +
                                   getShortDescription(*m) + "'");
        auto cs = CouplingSchemeBase::update(ctx, *m);
        const auto o = m->computeNextState(ctx, ts);
        restore(ctx, cs);
        status.update(o.first);
#ifdef MFEM_USE_MPI
        // an item may fail on some processes only: the decision to call the
        // next item, which may be collective, is the same on every process
        if (mesh.describesAParallelComputation()) {
          status = synchronize(status, getMPICommunicator(mesh));
        }
#endif /* MFEM_USE_MPI */
        if (status.shallStop()) {
          ctx.debug("* computeNextState failed for '" +
                    getShortDescription(*m) + "'");
          std::ignore =
              ctx.registerErrorMessage("computing the next state of model '" +
                                       getShortDescription(*m) + "' failed");
          return {status, {}};
        }
        auto itemOutput = Parameters{};
        itemOutput.replaceOrInsert("Name", m->getName());
        itemOutput.replaceOrInsert("Description", getShortDescription(*m));
        if (isValid(o.second)) {
          itemOutput.replaceOrInsert("Output", *(o.second));
        }
        iterationOutputs.push_back(itemOutput);
      }  // end of loop on coupling items
      iterationsOutputs.push_back(iterationOutputs);
      // preparing the output of the coupling scheme. The outputs of the
      // previous iterations are only added after convergence: they may hold the
      // values of a field, copying them at each iteration would be quadratic
      auto output = ComputeNextStateOutput{};
      output.replaceOrInsert("NumberOfIterations", i + 1);
      output.replaceOrInsert("ItemsOutputs", iterationOutputs);
      //
      auto converged = true;
      for (const auto &c : this->convergence_criteria) {
        const auto ob = c->check(ctx, output);
        // a criterion may compare values which are local to the process
        if (!isValidOnAllProcesses(mesh, ob)) {
          return {ExitStatus::unrecoverableError, {}};
        }
        if (!(*ob)) {
          converged = false;
        }
      }
      if (isTrueOnAllProcesses(mesh, converged)) {
        ctx.log(verboseLevel2, "* iterative coupling scheme '" +
                                   this->getName() + "' converged after " +
                                   std::to_string(i + 1) + " iterations");
        output.replaceOrInsert("IterationsOutputs", iterationsOutputs);
        return {status, output};
      }
    }
    ctx.log(verboseLevel2,
            "* iterative coupling scheme '" + this->getName() +
                "' did not converge after " +
                std::to_string(this->maximum_number_of_iterations) +
                " iterations");
    std::ignore = ctx.registerErrorMessage(
        "the iterative coupling scheme '" + this->getName() +
        "' did not converge after " +
        std::to_string(this->maximum_number_of_iterations) + " iterations");
    return {ExitStatus::recoverableError, {}};
  }  // end of computeNextState

  bool IterativeCouplingScheme::update(Context &ctx) noexcept {
    if (!CouplingSchemeBase::update(ctx)) {
      return false;
    }
    for (const auto &c : this->convergence_criteria) {
      const auto s = c->update(ctx);
      if (!s) {
        ctx.debug("* update failed for convergence criterion");
        return false;
      }
    }
    return true;
  }  // end of update

  bool IterativeCouplingScheme::revert(Context &ctx) noexcept {
    if (!CouplingSchemeBase::revert(ctx)) {
      return false;
    }
    for (const auto &c : this->convergence_criteria) {
      const auto s = c->revert(ctx);
      if (!s) {
        ctx.debug("* revert failed for convergence criterion");
        return false;
      }
    }
    return true;
  }  // end of revert

  IterativeCouplingScheme::~IterativeCouplingScheme() noexcept = default;

}  // namespace mfem_mgis
