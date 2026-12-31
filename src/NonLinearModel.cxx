/*!
 * \file   src/NonLinearModel.cxx
 * \brief  This file implements the `NonLinearModel` class
 * \author Thomas Helfer
 * \date   05/03/2026
 * \copyright Copyright (C) 2020-present CEA.
 * Use, modification and distribution are subject to the GNU Lesser General
 * Public License (LGPL), Version 3.0. (See accompanying file LICENSE)
 */

#include "MFEMMGIS/TimeStep.hxx"
#include "MFEMMGIS/NonLinearModel.hxx"

namespace mfem_mgis {

  /*!
   * \return the given problem
   * \param[in] p: non linear evolution problem
   * \throws std::runtime_error if the problem is null
   */
  static NonLinearEvolutionProblem &checkProblem(
      const std::shared_ptr<NonLinearEvolutionProblem> &p) {
    if (p.get() == nullptr) {
      raise("invalid problem");
    }
    return *p;
  }  // end of checkProblem

  NonLinearModel::NonLinearModel(Context &ctx,
                                 std::shared_ptr<NonLinearEvolutionProblem> p)
      : ModelBase(ctx, checkProblem(p)
                           .getFiniteElementDiscretization()
                           .getFiniteElementSpacesManager()),
        problem(p) {}  // end of NonLinearModel

  NonLinearEvolutionProblem &NonLinearModel::getProblem() noexcept {
    return *(this->problem);
  }  // end of getProblem

  std::shared_ptr<NonLinearEvolutionProblem>
  NonLinearModel::getProblemPointer() noexcept {
    return this->problem;
  }  // end of getProblemPointer

  const NonLinearEvolutionProblem &NonLinearModel::getProblem() const noexcept {
    return *(this->problem);
  }  // end of getProblem

  std::string NonLinearModel::getName() const noexcept {
    return this->name.value_or("NonLinearModel");
  }  // end of getName

  bool NonLinearModel::executeInitialPostProcessingTasks(
      Context &ctx, const real t) noexcept {
    auto success = ModelBase::executeInitialPostProcessingTasks(ctx, t);
    if (!this->problem->executeInitialPostProcessings(ctx, t)) {
      success = false;
    }
    return success;
  }  // end of executeInitialPostProcessingTasks

  bool NonLinearModel::performInitializationTasksAtTheBeginningOfTheTimeStep(
      Context &ctx, const TimeStep &ts) noexcept {
    if (!ModelBase::performInitializationTasksAtTheBeginningOfTheTimeStep(ctx,
                                                                         ts)) {
      return false;
    }
    return true;
  }  // end of performInitializationTasksAtTheBeginningOfTheTimeStep

  bool NonLinearModel::executePostProcessingTasks(Context &ctx,
                                                  const TimeStep &ts,
                                                  const bool b) noexcept {
    auto success = ModelBase::executePostProcessingTasks(ctx, ts, b);
    if (b) {
      if (!this->problem->executePostProcessings(ctx, ts.begin, ts.dt)) {
        success = false;
      }
    }
    return success;
  }

  std::pair<ExitStatus, std::optional<ComputeNextStateOutput>>
  NonLinearModel::computeNextState(Context &ctx, const TimeStep &ts) noexcept {
    const auto r = ModelBase::computeNextState(ctx, ts);
    if (r.first.shallStop()) {
      return {r.first, {}};
    }
    const auto r2 = this->problem->solve(ctx, ts.begin, ts.dt);
    if (isInvalid(r2)) {
      return {ExitStatus::recoverableError, {}};
    }
    return {ExitStatus::success, convertToComputeNextStateOutput(r2)};
  }  // end of NonLinearModel

  bool NonLinearModel::update(Context &ctx) noexcept {
    if (!ModelBase::update(ctx)) {
      return false;
    }
    return this->problem->update(ctx);
  }  // end of update

  bool NonLinearModel::revert(Context &ctx) noexcept {
    if (!ModelBase::revert(ctx)) {
      return false;
    }
    return this->problem->revert(ctx);
  }  // end of revert

  NonLinearModel::~NonLinearModel() noexcept = default;

}  // end of namespace mfem_mgis
